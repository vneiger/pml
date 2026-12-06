/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include <flint/nmod.h>
#include <flint/nmod_mat.h>
#include "nmod_mat_extra/krylov_impl.h"

/*
    Elimination engine of the Krylov basis algorithms, see krylov_impl.h
    for the interface.

    The span of the rows appended so far is kept as a basis W in reduced
    row echelon form, stored with permuted columns: the first r columns of
    the permutation are the pivot columns, so that W = [I_r | Wf]. A chunk X
    of rows (in the permuted column order) is reduced as Xf - Xpiv * Wf,
    where Xpiv and Xf are the pivot and free columns of X, then echelonized
    by _nmod_mat_rref_rows, which gives which rows are independent and the
    reduced row echelon form Y of the new rows, with pivots Q among the free
    columns; then Wf is updated as Wf - Wf[:, Q] * Y, Y is appended, and the
    columns Q are moved to the front of the free columns.

    If G is requested, the transformation W = G B is maintained (B being
    the basis rows, that is, the independent rows of the chunks): the chunk
    is echelonized with the identity matrix appended to it, which gives
    Y = H X - H Xpiv W = H X - H Xpiv G B for some H, supported on the
    independent rows of the chunk.

    In the row echelon mode (LU mode, _nmod_mat_krylov_elim_init_lu), the
    basis is W = [U | Wf] with U upper triangular, and its rows are never
    updated: a chunk is reduced as Xf - (Xpiv U^-1) Wf, by a triangular solve
    with the matrix on the right and one product, then decomposed by
    nmod_mat_ple, whose echelon rows are appended to W. The multipliers
    Xpiv U^-1 of the independent rows, followed by the unit lower triangular
    factor of the chunk, form the new rows of L, so that B[:, piv] = Pi^T L U
    for a row permutation Pi (given by bpos).

    The reduction of a chunk only writes in Xp and in the description of
    the chunk (k, kk, Q, Pc, Qc, L, bidx); the basis is changed by the
    append only.
*/

/* gather the columns cols[0..c) of A (rows 0..r) into the r x c matrix G */
static void
_gather_cols(nmod_mat_t G, const nmod_mat_t A, const slong * cols, slong r, slong c)
{
    slong u, t;

    for (u = 0; u < r; u++)
    {
        nn_srcptr a = nmod_mat_entry_ptr(A, u, 0);
        nn_ptr g = nmod_mat_entry_ptr(G, u, 0);
        for (t = 0; t < c; t++)
            g[t] = a[cols[t]];
    }
}

static void
_krylov_elim_init(_nmod_mat_krylov_elim_t E, slong D, nmod_t mod,
        slong chunk, int lumode, nmod_mat_struct * G, nmod_mat_struct * LU,
        slong * bpos)
{
    slong t;

    FLINT_ASSERT(chunk >= 1 && D >= 0);
    FLINT_ASSERT(G == NULL || (G->r >= D && G->c >= D));
    FLINT_ASSERT(LU == NULL || (LU->r >= D && LU->c >= D && bpos != NULL));

    E->D = D;
    E->mod = mod;
    E->chunk = chunk;
    E->lumode = lumode;
    E->r = 0;
    E->G = G;
    E->LU = LU;
    E->bpos = bpos;
    E->k = 0;
    E->kk = 0;
    E->pending = 0;

    /* number of columns appended to the chunk to record row operations */
    E->aug = (G != NULL) ? chunk : 0;

    E->Q = flint_malloc((2 * chunk + 3 * D + 1) * sizeof(slong));
    E->L = E->Q + chunk;
    E->colperm = E->L + chunk;
    E->orig_at = E->colperm + D;
    E->cur_of = E->orig_at + D;

    /* LU mode: PLE of the chunks, the pivot rows and the multipliers */
    E->Pc = E->Qc = E->bidx = NULL;
    if (lumode)
    {
        E->Pc = flint_malloc((2 * chunk + D + 1) * sizeof(slong));
        E->Qc = E->Pc + chunk;
        E->bidx = E->Qc + D;
    }

    for (t = 0; t < D; t++)
        E->colperm[t] = t;

    nmod_mat_init(E->Xp, chunk, D + E->aug, mod.n);
    nmod_mat_init(E->W, D, D, mod.n);
}

void
_nmod_mat_krylov_elim_init_rref(_nmod_mat_krylov_elim_t E, slong D,
        nmod_t mod, slong chunk, nmod_mat_t G)
{
    _krylov_elim_init(E, D, mod, chunk, 0, G, NULL, NULL);
}

void
_nmod_mat_krylov_elim_init_lu(_nmod_mat_krylov_elim_t E, slong D,
        nmod_t mod, slong chunk, nmod_mat_t LU, slong * bpos)
{
    _krylov_elim_init(E, D, mod, chunk, 1, NULL, LU, bpos);
}

void
_nmod_mat_krylov_elim_clear(_nmod_mat_krylov_elim_t E)
{
    nmod_mat_clear(E->Xp);
    nmod_mat_clear(E->W);
    flint_free(E->Q);
    if (E->Pc != NULL)
        flint_free(E->Pc);
}

slong
_nmod_mat_krylov_elim_reduce(char * indep, _nmod_mat_krylov_elim_t E,
        const nmod_mat_t X)
{
    slong k = X->r, D = E->D, r = E->r, nf = D - r, aug = E->aug;
    slong a, t, kk, rb;
    const slong * colperm = E->colperm;
    nmod_mat_struct * Xp = E->Xp;
    nmod_mat_t Xpiv, Xf, Wf, Xa;

    FLINT_ASSERT(k <= E->chunk && X->c == D);
    FLINT_ASSERT(r <= D);

    /* ---------------------------------------------------------------- */
    /* reduce by the basis, in the permuted column order                */
    /* ---------------------------------------------------------------- */
    for (a = 0; a < k; a++)
    {
        nn_srcptr v = nmod_mat_entry_ptr(X, a, 0);
        nn_ptr w = nmod_mat_entry_ptr(Xp, a, 0);
        for (t = 0; t < D; t++)
            w[t] = v[colperm[t]];
        if (aug)
        {
            for (t = 0; t < k; t++)
                w[D + t] = 0;
            w[D + a] = 1;
        }
    }

    nmod_mat_window_init(Xpiv, Xp, 0, 0, k, r);

    if (r > 0)
    {
        nmod_mat_window_init(Xf, Xp, 0, r, k, D);
        nmod_mat_window_init(Wf, E->W, 0, r, r, D);
        if (E->lumode)
        {
            /* W = [U | Wf], U upper triangular: Xpiv <- Xpiv U^-1,
               the coefficients of the chunk rows on the rows of W */
            nmod_mat_t Uw;
            nmod_mat_window_init(Uw, E->W, 0, 0, r, r);
            nmod_mat_solve_triu_right(Xpiv, Uw, Xpiv, 0);
            nmod_mat_window_clear(Uw);
        }
        nmod_mat_submul(Xf, Xf, Xpiv, Wf);
        nmod_mat_window_clear(Xf);
        nmod_mat_window_clear(Wf);
    }

    nmod_mat_window_clear(Xpiv);

    /* ---------------------------------------------------------------- */
    /* echelonize the chunk                                             */
    /* ---------------------------------------------------------------- */
    if (E->lumode)
    {
        nmod_mat_window_init(Xa, Xp, 0, r, k, D);
        kk = nmod_mat_ple(E->Pc, E->Qc, Xa, 0);
        nmod_mat_window_clear(Xa);
        memset(indep, 0, k);
        for (t = 0; t < kk; t++)
        {
            indep[E->Pc[t]] = 1;
            E->Q[t] = E->Qc[t];
        }
    }
    else
    {
        nmod_mat_window_init(Xa, Xp, 0, r, k, D + (aug ? k : 0));
        kk = _nmod_mat_rref_rows(Xa, nf, E->Q, indep);
        nmod_mat_window_clear(Xa);
    }

    /* the independent rows: chunk positions, and indices in B */
    rb = 0;
    for (a = 0; a < k; a++)
    {
        if (indep[a])
        {
            E->L[rb] = a;
            if (E->bidx != NULL)
                E->bidx[a] = r + rb;
            rb++;
        }
    }

    FLINT_ASSERT(rb == kk && kk <= k && r + kk <= D);

    E->k = k;
    E->kk = kk;
    E->pending = 1;

    return kk;
}

void
_nmod_mat_krylov_elim_append(_nmod_mat_krylov_elim_t E)
{
    slong k = E->k, kk = E->kk, r = E->r, D = E->D, nf = D - r, t, u;
    slong * Q = E->Q, * L = E->L, * colperm = E->colperm;
    slong * orig_at = E->orig_at, * cur_of = E->cur_of;
    nmod_mat_struct * Xp = E->Xp, * W = E->W, * G = E->G, * LU = E->LU;
    nmod_mat_t Xpiv, Y, Wq, Wf;

    /* once after each reduction */
    FLINT_ASSERT(E->pending);
    FLINT_ASSERT(kk <= k && r + kk <= D);
    E->pending = 0;

    if (kk == 0)
        return;

    if (E->lumode)
    {
        const slong * Pc = E->Pc, * Qc = E->Qc;

        /* new rows of W: the echelon form of the chunk (zero before the
           pivot, where the PLE output holds multipliers); new rows of
           the multipliers: those on the old rows of W (Xpiv, whose rows
           the PLE did not move) and the unit lower triangular factor
           of the chunk */
        for (t = 0; t < kk; t++)
        {
            nn_ptr w = nmod_mat_entry_ptr(W, r + t, 0);
            nn_srcptr x = nmod_mat_entry_ptr(Xp, t, 0);

            for (u = 0; u < r; u++)
                w[u] = 0;
            for (u = 0; u < nf; u++)
                w[r + u] = (u >= Qc[t]) ? x[r + u] : 0;

            if (LU != NULL)
            {
                nn_ptr l = nmod_mat_entry_ptr(LU, r + t, 0);
                memcpy(l, nmod_mat_entry_ptr(Xp, Pc[t], 0), r * sizeof(ulong));
                for (u = 0; u < t; u++)
                    l[r + u] = x[r + u];
                E->bpos[r + t] = E->bidx[Pc[t]];
            }
        }
    }
    else
    {
        nmod_mat_window_init(Xpiv, Xp, 0, 0, k, r);
        nmod_mat_window_init(Y, Xp, 0, r, kk, D);
        nmod_mat_init(Wq, r, kk, E->mod.n);

        if (r > 0)
        {
            nmod_mat_window_init(Wf, W, 0, r, r, D);
            _gather_cols(Wq, Wf, Q, r, kk);
        }

        if (G != NULL)
        {
            /* coefficients of the new rows Y: on the chunk rows,
               H = Xp[0:kk, D:D+k], restricted to the independent rows
               L[0..kk), and on the old basis rows, -H Xpiv G */
            nmod_mat_t Hc, Hv, Yg, Gw, Gw2;
            slong t2;

            nmod_mat_window_init(Gw, G, r, r, r + kk, r + kk);
            for (t = 0; t < kk; t++)
                for (t2 = 0; t2 < kk; t2++)
                    nmod_mat_entry(Gw, t, t2) = nmod_mat_entry(Xp, t, D + L[t2]);

            if (r > 0)
            {
                nmod_mat_window_init(Hc, Xp, 0, D, kk, D + k);
                nmod_mat_init(Hv, kk, r, E->mod.n);
                nmod_mat_mul(Hv, Hc, Xpiv);
                nmod_mat_window_clear(Hc);

                nmod_mat_init(Yg, kk, r, E->mod.n);
                nmod_mat_window_init(Gw2, G, 0, 0, r, r);
                nmod_mat_mul(Yg, Hv, Gw2);
                nmod_mat_neg(Yg, Yg);
                nmod_mat_clear(Hv);

                /* old rows: G[0:r, 0:r] -= Wq Yg,
                   G[0:r, r:r+kk] = -Wq Gw */
                nmod_mat_submul(Gw2, Gw2, Wq, Yg);
                nmod_mat_window_clear(Gw2);

                nmod_mat_window_init(Gw2, G, 0, r, r, r + kk);
                nmod_mat_mul(Gw2, Wq, Gw);
                nmod_mat_neg(Gw2, Gw2);
                nmod_mat_window_clear(Gw2);

                /* new rows: G[r:r+kk, 0:r] = Yg */
                nmod_mat_window_init(Gw2, G, r, 0, r + kk, r);
                nmod_mat_set(Gw2, Yg);
                nmod_mat_window_clear(Gw2);
                nmod_mat_clear(Yg);
            }

            nmod_mat_window_clear(Gw);
        }

        if (r > 0)
        {
            /* Wf = Wf - Wf[:, Q] * Y */
            nmod_mat_submul(Wf, Wf, Wq, Y);
            nmod_mat_window_clear(Wf);
        }

        nmod_mat_clear(Wq);

        for (t = 0; t < kk; t++)
            memcpy(nmod_mat_entry_ptr(W, r + t, r),
                   nmod_mat_entry_ptr(Y, t, 0), nf * sizeof(ulong));

        nmod_mat_window_clear(Y);
        nmod_mat_window_clear(Xpiv);
    }

    /* move the free columns Q[0], ..., Q[kk-1] to the front */
    for (t = 0; t < nf; t++)
    {
        orig_at[t] = t;
        cur_of[t] = t;
    }

    for (t = 0; t < kk; t++)
    {
        slong pt = cur_of[Q[t]], o;

        if (pt != t)
        {
            for (u = 0; u < r + kk; u++)
            {
                nn_ptr w = nmod_mat_entry_ptr(W, u, r);
                ulong tmp = w[t];
                w[t] = w[pt];
                w[pt] = tmp;
            }

            o = colperm[r + t];
            colperm[r + t] = colperm[r + pt];
            colperm[r + pt] = o;

            o = orig_at[t];
            orig_at[t] = Q[t];
            orig_at[pt] = o;
            cur_of[o] = pt;
            cur_of[Q[t]] = t;
        }
    }

    E->r = r + kk;
}

/*
    With C = B[:, piv] (piv = colperm[0..r), C is invertible) and T in the
    row space of B: T = T[:, piv] C^-1 B, so that R = T[:, piv] C^-1. In the
    reduced mode, C^-1 = G[0:r, 0:r] and R is one product; in the LU mode,
    C = Pi^T L U and R Pi^T = T[:, piv] U^-1 L^-1 is obtained by two
    triangular solves with the matrix on the right, U being read in W (the
    leading block of LU only holds L, until _nmod_mat_krylov_elim_export).
*/
void
_nmod_mat_krylov_elim_relations(nmod_mat_t R,
        const _nmod_mat_krylov_elim_t E, const nmod_mat_t T)
{
    slong n = T->r, r = E->r, i, t;
    nmod_mat_t Tp, Gw;

    if (r == 0)
        return;

    FLINT_ASSERT(T->c == E->D && R->r == n && R->c >= r);
    FLINT_ASSERT((E->lumode ? E->LU : E->G) != NULL);
    FLINT_ASSERT(!E->lumode || E->bpos != NULL);

    nmod_mat_init(Tp, n, r, E->mod.n);
    _gather_cols(Tp, T, E->colperm, n, r);

    if (E->lumode)
    {
        nmod_mat_t Uw;

        /* x[bpos[t]] = (T[:, piv] U^-1 L^-1)[t] */
        nmod_mat_window_init(Uw, E->W, 0, 0, r, r);
        nmod_mat_window_init(Gw, E->LU, 0, 0, r, r);
        nmod_mat_solve_triu_right(Tp, Uw, Tp, 0);
        nmod_mat_solve_tril_right(Tp, Gw, Tp, 1);
        nmod_mat_window_clear(Uw);

        for (i = 0; i < n; i++)
        {
            nn_srcptr y = nmod_mat_entry_ptr(Tp, i, 0);
            nn_ptr z = nmod_mat_entry_ptr(R, i, 0);
            for (t = 0; t < r; t++)
                z[E->bpos[t]] = y[t];
        }
    }
    else
    {
        nmod_mat_t Rw;

        nmod_mat_window_init(Gw, E->G, 0, 0, r, r);
        nmod_mat_window_init(Rw, R, 0, 0, n, r);
        nmod_mat_mul(Rw, Tp, Gw);
        nmod_mat_window_clear(Rw);
    }

    nmod_mat_window_clear(Gw);
    nmod_mat_clear(Tp);
}

void
_nmod_mat_krylov_elim_export(slong * piv, _nmod_mat_krylov_elim_t E)
{
    slong r = E->r, t;

    if (piv != NULL)
        for (t = 0; t < r; t++)
            piv[t] = E->colperm[t];

    /* U: the leading r x r block of W, upper triangular */
    if (E->lumode && E->LU != NULL)
        for (t = 0; t < r; t++)
            memcpy(nmod_mat_entry_ptr(E->LU, t, t), nmod_mat_entry_ptr(E->W, t, t),
                   (r - t) * sizeof(ulong));
}
