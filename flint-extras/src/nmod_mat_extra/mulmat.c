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
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include "nmod_mat_extra/multi_krylov_impl.h"

/*
    Multiplication matrices in a monomial basis (see nmod_mat_extra.h,
    group MulMat): the type, the operators, the randomized commutation
    check, and the top rows from a reduced Groebner basis by the border
    recurrence (_nmod_mat_mulmat_set_staircase, then
    _nmod_mat_mulmat_set_border).
*/

/* states of the entries of the tables of this file */
#define MS_UNSEEN 0     /* not yet a candidate (fields zero) */
#define MS_READY 1      /* all its divisors X^e / X_k are standard */
#define MS_BASIS 2      /* standard monomial (row: its index) */
#define MS_GEN 3        /* one of the given generators, not yet reached */
#define MS_CORNER 4     /* one of the given generators, reached */
#define MS_BORDER 5     /* in the border, not standard (row: its index) */

/* ------------------------------------------------------------------ */
/* type                                                               */
/* ------------------------------------------------------------------ */

void
nmod_mat_mulmat_init(nmod_mat_mulmat_t Q)
{
    Q->nvars = Q->m = Q->D = 0;
    Q->exp = Q->pos = Q->nchains = Q->sizes = Q->perm = NULL;
    Q->Mtop = NULL;
    nmod_mat_init(Q->F, 0, 0, 2);
}

void
nmod_mat_mulmat_clear(nmod_mat_mulmat_t Q)
{
    slong k;

    for (k = 0; k < Q->nvars; k++)
        nmod_mat_clear(Q->Mtop + k);
    flint_free(Q->Mtop);
    flint_free(Q->exp);
    flint_free(Q->pos);
    flint_free(Q->nchains);
    flint_free(Q->sizes);
    flint_free(Q->perm);
    nmod_mat_clear(Q->F);
}

int
nmod_mat_mulmat_equal(const nmod_mat_mulmat_t Q1, const nmod_mat_mulmat_t Q2)
{
    slong k, r = Q1->nvars, D = Q1->D;

    if (Q1->nvars != Q2->nvars || Q1->m != Q2->m || D != Q2->D
            || Q1->F->mod.n != Q2->F->mod.n || !nmod_mat_equal(Q1->F, Q2->F))
        return 0;
    if (r == 0)
        return 1;
    if (memcmp(Q1->exp, Q2->exp, D * r * sizeof(slong))
            || memcmp(Q1->pos, Q2->pos, D * sizeof(slong))
            || memcmp(Q1->nchains, Q2->nchains, r * sizeof(slong)))
        return 0;
    for (k = 0; k < r; k++)
        if (memcmp(Q1->sizes + k * D, Q2->sizes + k * D, Q1->nchains[k] * sizeof(slong))
                || memcmp(Q1->perm + k * D, Q2->perm + k * D, D * sizeof(slong))
                || !nmod_mat_equal(Q1->Mtop + k, Q2->Mtop + k))
            return 0;

    return 1;
}

/*
    Q for nvars variables, m positions, D basis monomials: the arrays
    allocated (not filled), the top rows 0 x 0 (set with the chains), F
    zero m x D for the modulus n.
*/
static void
_mulmat_fit(nmod_mat_mulmat_t Q, slong nvars, slong m, slong D, ulong n)
{
    slong k;

    for (k = 0; k < Q->nvars; k++)
        nmod_mat_clear(Q->Mtop + k);

    Q->nvars = nvars;
    Q->m = m;
    Q->D = D;
    Q->exp = flint_realloc(Q->exp, (D * nvars + 1) * sizeof(slong));
    Q->pos = flint_realloc(Q->pos, (D + 1) * sizeof(slong));
    Q->nchains = flint_realloc(Q->nchains, (nvars + 1) * sizeof(slong));
    Q->sizes = flint_realloc(Q->sizes, (nvars * D + 1) * sizeof(slong));
    Q->perm = flint_realloc(Q->perm, (nvars * D + 1) * sizeof(slong));
    Q->Mtop = flint_realloc(Q->Mtop, (nvars + 1) * sizeof(nmod_mat_struct));
    for (k = 0; k < nvars; k++)
        nmod_mat_init(Q->Mtop + k, 0, 0, n);
    nmod_mat_clear(Q->F);
    nmod_mat_init(Q->F, m, D, n);
}

/*
    The chains of each variable in the basis Q->exp, Q->pos (closed under
    division, the basis monomials being the entries of T with state
    MS_BASIS and row their index), and the top rows set to zero matrices
    nchains[k] x D; e: workspace (r entries).
*/
static void
_mulmat_chains(nmod_mat_mulmat_t Q, const _nmod_mat_multi_krylov_table_t T,
        slong * e)
{
    slong r = Q->nvars, D = Q->D, k, t;
    ulong n = Q->F->mod.n;

    for (k = 0; k < r; k++)
    {
        slong nch = 0, l = 0, * perm = Q->perm + k * D, * sizes = Q->sizes + k * D;

        for (t = 0; t < D; t++)
        {
            slong y = t, s = 0;

            if (Q->exp[t * r + k] != 0)
                continue;

            memcpy(e, Q->exp + t * r, r * sizeof(slong));
            while (y >= 0)
            {
                slong x;

                perm[l++] = y;
                s++;
                e[k]++;
                x = _nmod_mat_multi_krylov_table_find(T, e, Q->pos[t]);
                y = (x >= 0 && T->state[x] == MS_BASIS) ? T->row[x] : -1;
            }
            sizes[nch++] = s;
        }

        FLINT_ASSERT(l == D);
        Q->nchains[k] = nch;
        nmod_mat_clear(Q->Mtop + k);
        nmod_mat_init(Q->Mtop + k, nch, D, n);
    }
}

/* table T with the basis monomials of Q (state MS_BASIS, row: index) */
static void
_mulmat_basis_table(_nmod_mat_multi_krylov_table_t T, const nmod_mat_mulmat_t Q)
{
    slong t, x;

    _nmod_mat_multi_krylov_table_init(T, Q->nvars);
    for (t = 0; t < Q->D; t++)
    {
        x = _nmod_mat_multi_krylov_table_insert(T, Q->exp + t * Q->nvars, Q->pos[t]);
        T->state[x] = MS_BASIS;
        T->row[x] = t;
    }
}

void
_nmod_mat_mulmat_ops_init(_nmod_mat_krylov_op_struct * ops,
        const nmod_mat_mulmat_t Q)
{
    slong k, D = Q->D;

    for (k = 0; k < Q->nvars; k++)
        _nmod_mat_krylov_op_init_mosaic_companion(ops + k, Q->Mtop + k,
                Q->sizes + k * D, Q->nchains[k], Q->perm + k * D);
}

void
nmod_mat_mulmat_get_dense(nmod_mat_struct * M, const nmod_mat_mulmat_t Q)
{
    slong k, r = Q->nvars;
    _nmod_mat_krylov_op_struct * ops;

    for (k = 0; k < r; k++)
        if (M[k].r != Q->D || M[k].c != Q->D)
            flint_throw(FLINT_ERROR, "nmod_mat_mulmat_get_dense: "
                        "incompatible dimensions\n");

    ops = flint_malloc((r + 1) * sizeof(_nmod_mat_krylov_op_struct));
    _nmod_mat_mulmat_ops_init(ops, Q);
    for (k = 0; k < r; k++)
    {
        _nmod_mat_krylov_op_get_dense(M + k, ops + k);
        _nmod_mat_krylov_op_clear(ops + k);
    }
    flint_free(ops);
}

/*
    One random row v (uniform entries), w_k = v M_k for all k, then
    w_k M_l against w_l M_k for k < l: r^2 products of a row by an
    operator of the mosaic companion kind.
*/
int
nmod_mat_mulmat_probably_commute(const nmod_mat_mulmat_t Q, flint_rand_t state)
{
    slong r = Q->nvars, D = Q->D, k, l;
    int ret = 1;
    nn_ptr v, w, a, b;
    _nmod_mat_krylov_op_struct * ops;

    if (r <= 1 || D == 0)
        return 1;

    ops = flint_malloc(r * sizeof(_nmod_mat_krylov_op_struct));
    _nmod_mat_mulmat_ops_init(ops, Q);
    v = _nmod_vec_init((r + 3) * D);
    w = v + D;
    a = w + r * D;
    b = a + D;

    _nmod_vec_rand(v, state, D, Q->F->mod);
    for (k = 0; k < r; k++)
        _nmod_mat_krylov_op_apply_vec(w + k * D, v, ops + k);

    for (k = 0; k < r && ret; k++)
        for (l = k + 1; l < r && ret; l++)
        {
            _nmod_mat_krylov_op_apply_vec(a, w + k * D, ops + l);
            _nmod_mat_krylov_op_apply_vec(b, w + l * D, ops + k);
            ret = _nmod_vec_equal(a, b, D);
        }

    for (k = 0; k < r; k++)
        _nmod_mat_krylov_op_clear(ops + k);
    flint_free(ops);
    _nmod_vec_clear(v);

    return ret;
}

/*
    F: row i is the unit vector of eps_i if it is in the basis (entry of
    T with state MS_BASIS), and otherwise the row of N of the generator
    eps_i among the n given (lexp, lpos), which then exists.
*/
static void
_mulmat_set_F(nmod_mat_mulmat_t Q, const _nmod_mat_multi_krylov_table_t T,
        const slong * lexp, const slong * lpos, slong n, const nmod_mat_t N,
        slong * e)
{
    slong r = Q->nvars, D = Q->D, i, j, k, x;

    for (k = 0; k < r; k++)
        e[k] = 0;

    nmod_mat_zero(Q->F);
    for (i = 0; i < Q->m; i++)
    {
        x = _nmod_mat_multi_krylov_table_find(T, e, i);
        if (x >= 0 && T->state[x] == MS_BASIS)
        {
            nmod_mat_entry(Q->F, i, T->row[x]) = 1;
            continue;
        }

        for (j = 0; j < n; j++)
        {
            if (lpos[j] != i)
                continue;
            for (k = 0; k < r && lexp[j * r + k] == 0; k++)
                ;
            if (k == r)
                break;
        }

        FLINT_ASSERT(j < n);
        if (D > 0)
            _nmod_vec_set(nmod_mat_entry_ptr(Q->F, i, 0), nmod_mat_entry_ptr(N, j, 0), D);
    }
}

/* ------------------------------------------------------------------ */
/* from the leading monomials of a Groebner basis                     */
/* ------------------------------------------------------------------ */

static slong
_npar(const slong * e, slong r)
{
    slong k, c = 0;
    for (k = 0; k < r; k++)
        c += (e[k] > 0);
    return c;
}

int
_nmod_mat_mulmat_set_staircase(nmod_mat_mulmat_t Q,
        const slong * lexp, const slong * lpos, slong n,
        const _nmod_mat_multi_krylov_order_t O, nmod_t mod)
{
    slong r = O->nvars, m = O->m, i, j, k, x, D, ncorners, len, alloc;
    slong * e, * sb;
    char * pure;
    int ret = 1;
    _nmod_mat_multi_krylov_table_t T;
    _nmod_mat_multi_krylov_heap_t H;

    /* finite dimension: for each position and variable, some X_k^a eps_i */
    pure = flint_calloc(m * r + 1, 1);
    for (j = 0; j < n; j++)
    {
        slong nz = 0, kz = 0;

        if (lpos[j] < 0 || lpos[j] >= m)
            flint_throw(FLINT_ERROR, "_nmod_mat_mulmat_set_staircase: "
                        "position out of range\n");

        for (k = 0; k < r; k++)
        {
            if (lexp[j * r + k] < 0)
                flint_throw(FLINT_ERROR, "_nmod_mat_mulmat_set_staircase: "
                            "negative exponent\n");
            if (lexp[j * r + k] > 0)
            {
                nz++;
                kz = k;
            }
        }

        if (nz == 0)
            for (k = 0; k < r; k++)
                pure[lpos[j] * r + k] = 1;
        else if (nz == 1)
            pure[lpos[j] * r + kz] = 1;
    }
    for (i = 0; i < m * r; i++)
        if (!pure[i])
            ret = 0;
    flint_free(pure);
    if (ret == 0)
        return 0;

    e = flint_malloc((r + 1) * sizeof(slong));
    _nmod_mat_multi_krylov_table_init(T, r);
    _nmod_mat_multi_krylov_heap_init(H);

    /* the generators, distinct */
    for (j = 0; j < n && ret == 1; j++)
    {
        x = _nmod_mat_multi_krylov_table_insert(T, lexp + j * r, lpos[j]);
        if (T->state[x] == MS_GEN)
            ret = -1;
        T->state[x] = MS_GEN;
    }

    /* standard monomials in increasing order: a candidate is taken once
       all its divisors are standard; it is then standard, or a corner of
       the staircase if it is a generator */
    len = alloc = 0;
    sb = NULL;
    ncorners = 0;
    for (k = 0; k < r; k++)
        e[k] = 0;
    for (i = 0; i < m && ret == 1; i++)
    {
        x = _nmod_mat_multi_krylov_table_insert(T, e, i);
        if (T->state[x] == MS_GEN)
        {
            T->state[x] = MS_CORNER;
            ncorners++;
        }
        else
        {
            T->state[x] = MS_READY;
            _nmod_mat_multi_krylov_heap_push(H, x, T, O);
        }
    }

    while (H->len > 0 && ret == 1)
    {
        slong posx;

        x = _nmod_mat_multi_krylov_heap_pop(H, T, O);
        T->state[x] = MS_BASIS;
        T->row[x] = len;
        if (len == alloc)
        {
            alloc = FLINT_MAX(64, 2 * alloc);
            sb = flint_realloc(sb, alloc * sizeof(slong));
        }
        sb[len++] = x;
        posx = T->pos[x];

        for (k = 0; k < r; k++)
        {
            slong c;

            memcpy(e, T->exp + x * r, r * sizeof(slong));
            e[k]++;
            c = _nmod_mat_multi_krylov_table_insert(T, e, posx);
            T->cnt[c]++;
            if (T->cnt[c] < _npar(e, r))
                continue;
            if (T->state[c] == MS_GEN)
            {
                T->state[c] = MS_CORNER;
                ncorners++;
            }
            else
            {
                FLINT_ASSERT(T->state[c] == MS_UNSEEN);
                T->state[c] = MS_READY;
                _nmod_mat_multi_krylov_heap_push(H, c, T, O);
            }
        }
    }

    /* a generator not reached is a strict multiple of another one */
    if (ret == 1 && ncorners != n)
        ret = -1;

    if (ret == 1)
    {
        D = len;
        _mulmat_fit(Q, r, m, D, mod.n);
        for (i = 0; i < D; i++)
        {
            memcpy(Q->exp + i * r, T->exp + sb[i] * r, r * sizeof(slong));
            Q->pos[i] = T->pos[sb[i]];
        }
        _mulmat_chains(Q, T, e);
    }

    _nmod_mat_multi_krylov_heap_clear(H);
    _nmod_mat_multi_krylov_table_clear(T);
    flint_free(sb);
    flint_free(e);

    return ret;
}

/*
    Border recurrence (first step of the FGLM algorithm). The targets are
    the pairs (k, b), b a chain of X_k,
    numbered from toff[k]; the monomial of the target is X_k t, t the top
    of b. Each monomial c of the border (row: its index a) has a list of
    targets (thead[a], tnext), its normal form being written in the rows
    of all of them; home[a] is the first one, from which it is read.
*/
void
_nmod_mat_mulmat_set_border(nmod_mat_mulmat_t Q,
        const slong * lexp, const slong * lpos, slong n, const nmod_mat_t N,
        const _nmod_mat_multi_krylov_order_t O)
{
    slong r = Q->nvars, D = Q->D, j, k, a, b, o, x, ntg, nbd;
    slong * e, * toff, * tvar, * tch, * thead, * tnext, * home, * blist, * lmof;
    _nmod_mat_multi_krylov_table_t T;
    _nmod_mat_krylov_op_struct * ops;

    FLINT_ASSERT(O->nvars == r && O->m == Q->m);
    FLINT_ASSERT(N->r == n && N->c == D);

    e = flint_malloc((r + 1) * sizeof(slong));
    toff = flint_malloc((r + 1) * sizeof(slong));
    toff[0] = 0;
    for (k = 0; k < r; k++)
        toff[k + 1] = toff[k] + Q->nchains[k];
    ntg = toff[r];

    /* the border monomials have at most r D targets */
    tvar = flint_malloc((3 * ntg + 1) * sizeof(slong));
    tch = tvar + ntg;
    tnext = tch + ntg;
    thead = flint_malloc((4 * ntg + 1) * sizeof(slong));
    home = thead + ntg;
    blist = home + ntg;
    lmof = blist + ntg;

    _mulmat_basis_table(T, Q);

    /* border monomials and their targets */
    nbd = 0;
    for (k = 0; k < r; k++)
        for (b = 0, o = 0; b < Q->nchains[k]; b++)
        {
            slong t, g = toff[k] + b;

            o += Q->sizes[k * D + b];
            t = Q->perm[k * D + o - 1];
            memcpy(e, Q->exp + t * r, r * sizeof(slong));
            e[k]++;
            x = _nmod_mat_multi_krylov_table_insert(T, e, Q->pos[t]);
            FLINT_ASSERT(T->state[x] != MS_BASIS);
            if (T->state[x] != MS_BORDER)
            {
                T->state[x] = MS_BORDER;
                T->row[x] = nbd;
                blist[nbd] = x;
                thead[nbd] = -1;
                home[nbd] = g;
                lmof[nbd] = -1;
                nbd++;
            }
            tvar[g] = k;
            tch[g] = b;
            tnext[g] = thead[T->row[x]];
            thead[T->row[x]] = g;
        }

    /* the leading monomials (those of degree 0 are not in the border) */
    for (j = 0; j < n; j++)
    {
        x = _nmod_mat_multi_krylov_table_find(T, lexp + j * r, lpos[j]);
        if (x >= 0 && T->state[x] == MS_BORDER)
            lmof[T->row[x]] = j;
    }

    /* increasing order; blist[a] then holds the table entry of the a-th
       smallest monomial of the border, whose index is T->row */
    _nmod_mat_multi_krylov_sort(blist, nbd, T->exp, T->pos, O);

    ops = flint_malloc((r + 1) * sizeof(_nmod_mat_krylov_op_struct));
    _nmod_mat_mulmat_ops_init(ops, Q);

    for (a = 0; a < nbd; a++)
    {
        slong c = blist[a], ic = T->row[c], g;
        nn_ptr dst = nmod_mat_entry_ptr(Q->Mtop + tvar[home[ic]], tch[home[ic]], 0);

        if (lmof[ic] >= 0)
        {
            if (D > 0)
                _nmod_vec_set(dst, nmod_mat_entry_ptr(N, lmof[ic], 0), D);
        }
        else
        {
            /* c = X_l y with y in the border (cheapest product) */
            slong l, bl = -1, y, by = -1;

            for (l = 0; l < r; l++)
            {
                if (T->exp[c * r + l] == 0)
                    continue;
                y = _nmod_mat_multi_krylov_table_parent(T, c, l);
                if (y < 0 || T->state[y] != MS_BORDER)
                    continue;
                if (bl < 0 || Q->nchains[l] < Q->nchains[bl])
                {
                    bl = l;
                    by = y;
                }
            }

            if (bl < 0)
                flint_throw(FLINT_ERROR, "_nmod_mat_mulmat_set_border: "
                            "a monomial of the border is neither a leading "
                            "monomial nor a multiple of the border\n");

            g = home[T->row[by]];
            _nmod_mat_krylov_op_apply_vec(dst,
                    nmod_mat_entry_ptr(Q->Mtop + tvar[g], tch[g], 0), ops + bl);
        }

        for (g = thead[ic]; g >= 0; g = tnext[g])
            if (g != home[ic] && D > 0)
                _nmod_vec_set(nmod_mat_entry_ptr(Q->Mtop + tvar[g], tch[g], 0), dst, D);
    }

    for (k = 0; k < r; k++)
        _nmod_mat_krylov_op_clear(ops + k);
    flint_free(ops);

    /* F: eps_i standard, or a generator of degree 0 */
    _mulmat_set_F(Q, T, lexp, lpos, n, N, e);

    _nmod_mat_multi_krylov_table_clear(T);
    flint_free(e);
    flint_free(toff);
    flint_free(tvar);
    flint_free(thead);
}
