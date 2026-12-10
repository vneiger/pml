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
#include <flint/nmod_mat.h>
#include "nmod_mat_extra/multi_krylov_impl.h"

/*
    References for the tests, see multi_krylov_impl.h. Both use the order
    code of multi_krylov_order.c; the tests also compare them with an
    oracle which has its own order code.
*/

/* R (nl x nb) with R B = T, for B of full rank nb: R = T[:, piv] B[:, piv]^-1
   by one nmod_mat_solve (transposed), piv the pivot columns of B */
static void
_solve_relations(nmod_mat_t R, const nmod_mat_t T, const nmod_mat_t B)
{
    slong nb = B->r, nl = T->r, D = B->c, a, t;
    slong * P, * Q;
    nmod_mat_t Bc, Bp, X, Tp;

    if (nb == 0 || nl == 0)
        return;

    P = flint_malloc((nb + 1) * sizeof(slong));
    Q = flint_malloc((D + 1) * sizeof(slong));
    nmod_mat_init_set(Bc, B);
    if (nmod_mat_ple(P, Q, Bc, 0) != nb)
        flint_throw(FLINT_ERROR, "_nmod_mat_multi_krylov: basis rows not independent\n");
    nmod_mat_clear(Bc);

    nmod_mat_init(Bp, nb, nb, B->mod.n);
    nmod_mat_init(X, nb, nl, B->mod.n);
    nmod_mat_init(Tp, nb, nl, B->mod.n);
    for (a = 0; a < nb; a++)
        for (t = 0; t < nb; t++)
            nmod_mat_entry(Bp, t, a) = nmod_mat_entry(B, a, Q[t]);
    for (a = 0; a < nl; a++)
        for (t = 0; t < nb; t++)
            nmod_mat_entry(Tp, t, a) = nmod_mat_entry(T, a, Q[t]);
    if (!nmod_mat_solve(X, Bp, Tp))
        flint_throw(FLINT_ERROR, "_nmod_mat_multi_krylov: singular pivot block\n");
    nmod_mat_transpose(R, X);

    nmod_mat_clear(Bp);
    nmod_mat_clear(X);
    nmod_mat_clear(Tp);
    flint_free(P);
    flint_free(Q);
}

typedef struct
{
    const _nmod_mat_multi_krylov_order_struct * O;
    const slong * exp, * pos;
}
_ref_sort_struct;

static int
_ref_cmp(const void * x, const void * y, void * data)
{
    const _ref_sort_struct * c = data;
    slong a = *(const slong *) x, b = *(const slong *) y, r = c->O->nvars;

    return _nmod_mat_multi_krylov_order_cmp(c->O, c->exp + a * r, c->pos[a],
                                            c->exp + b * r, c->pos[b]);
}

void
_nmod_mat_multi_krylov_naive(nmod_mat_multi_krylov_t res,
        const nmod_mat_t F, const _nmod_mat_krylov_op_struct * ops,
        const _nmod_mat_multi_krylov_order_t O)
{
    slong r = O->nvars, m = F->r, D = F->c, N, d, lo, hi, x, k, a, j, nb, nl, c;
    slong * par, * var, * perm, * e;
    char * indep;
    nmod_mat_t K, Ks, Kc, Tm;
    _nmod_mat_multi_krylov_table_t T;
    _ref_sort_struct sc;

#if FLINT_WANT_ASSERT
    for (k = 0; k < r; k++)
        FLINT_ASSERT(ops[k].D == D && ops[k].mod.n == F->mod.n);
#endif

    _nmod_mat_multi_krylov_table_init(T, r);
    e = flint_malloc((r + 1) * sizeof(slong));

    /* the monomials of total degree <= D, by degree: each one from its
       divisor by its last variable */
    for (k = 0; k < r; k++)
        e[k] = 0;
    for (a = 0; a < m; a++)
        _nmod_mat_multi_krylov_table_insert(T, e, a);
    lo = 0;
    hi = T->len;
    for (d = 0; d < D; d++)
    {
        for (x = lo; x < hi; x++)
        {
            slong last = 0;
            for (k = 0; k < r; k++)
                if (T->exp[x * r + k] > 0)
                    last = k;
            for (k = last; k < r; k++)
            {
                memcpy(e, T->exp + x * r, r * sizeof(slong));
                e[k]++;
                _nmod_mat_multi_krylov_table_insert(T, e, T->pos[x]);
            }
        }
        lo = hi;
        hi = T->len;
    }
    N = T->len;

    /* rows: one batch per degree and variable */
    par = flint_malloc(2 * (N + 1) * sizeof(slong));
    var = par + N + 1;
    nmod_mat_init(K, N, D, F->mod.n);
    for (x = 0; x < N; x++)
    {
        slong last = -1;
        for (k = 0; k < r; k++)
            if (T->exp[x * r + k] > 0)
                last = k;
        var[x] = last;
        par[x] = (last < 0) ? -1 : _nmod_mat_multi_krylov_table_parent(T, x, last);
        if (last < 0 && D > 0)
            memcpy(nmod_mat_entry_ptr(K, x, 0), nmod_mat_entry_ptr(F, T->pos[x], 0),
                   D * sizeof(ulong));
    }
    /* parents are inserted before their children */
    for (x = 0, lo = 0; lo < N; lo = hi)
    {
        slong deg = 0;
        for (k = 0; k < r; k++)
            deg += T->exp[lo * r + k];
        for (hi = lo; hi < N; hi++)
        {
            slong dh = 0;
            for (k = 0; k < r; k++)
                dh += T->exp[hi * r + k];
            if (dh != deg)
                break;
        }
        if (deg == 0)
            continue;
        for (k = 0; k < r; k++)
        {
            nmod_mat_t S, Ou;
            c = 0;
            for (x = lo; x < hi; x++)
                c += (var[x] == k);
            if (c == 0)
                continue;
            nmod_mat_init(S, c, D, F->mod.n);
            nmod_mat_init(Ou, c, D, F->mod.n);
            for (x = lo, j = 0; x < hi; x++)
                if (var[x] == k && D > 0)
                    memcpy(nmod_mat_entry_ptr(S, j++, 0), nmod_mat_entry_ptr(K, par[x], 0),
                           D * sizeof(ulong));
            _nmod_mat_krylov_op_apply(Ou, S, ops + k);
            for (x = lo, j = 0; x < hi; x++)
                if (var[x] == k && D > 0)
                    memcpy(nmod_mat_entry_ptr(K, x, 0), nmod_mat_entry_ptr(Ou, j++, 0),
                           D * sizeof(ulong));
            nmod_mat_clear(S);
            nmod_mat_clear(Ou);
        }
    }

    /* row rank profile in increasing order */
    perm = flint_malloc((N + 1) * sizeof(slong));
    for (x = 0; x < N; x++)
        perm[x] = x;
    sc.O = O;
    sc.exp = T->exp;
    sc.pos = T->pos;
    flint_sort(perm, N, sizeof(slong), _ref_cmp, &sc);

    nmod_mat_init(Ks, N, D, F->mod.n);
    for (a = 0; a < N; a++)
        if (D > 0)
            memcpy(nmod_mat_entry_ptr(Ks, a, 0), nmod_mat_entry_ptr(K, perm[a], 0),
                   D * sizeof(ulong));
    nmod_mat_init_set(Kc, Ks);
    indep = flint_malloc(N + 1);
    _nmod_mat_row_rank_profile(indep, Kc);
    nmod_mat_clear(Kc);

    nb = 0;
    for (a = 0; a < N; a++)
        if (indep[a])
        {
            T->state[perm[a]] = 1;
            nb++;
        }

    /* minimal monomials: dependent, all divisors in the basis */
    nl = 0;
    for (a = 0; a < N; a++)
    {
        int ok = !indep[a];
        x = perm[a];
        for (k = 0; k < r && ok; k++)
        {
            slong y;
            if (T->exp[x * r + k] == 0)
                continue;
            y = _nmod_mat_multi_krylov_table_parent(T, x, k);
            ok = (y >= 0 && T->state[y] == 1);
        }
        T->aux[x] = ok;
        nl += ok;
    }

    _nmod_mat_multi_krylov_fit(res, F->mod.n, r, m, D, nb, nl, 1);
    nmod_mat_init(Tm, nl, D, F->mod.n);
    for (a = 0, j = 0, c = 0; a < N; a++)
    {
        x = perm[a];
        if (indep[a])
        {
            memcpy(res->bexp + j * r, T->exp + x * r, r * sizeof(slong));
            res->bpos[j] = T->pos[x];
            if (D > 0)
                memcpy(nmod_mat_entry_ptr(res->B, j, 0), nmod_mat_entry_ptr(Ks, a, 0),
                       D * sizeof(ulong));
            j++;
        }
        else if (T->aux[x])
        {
            memcpy(res->lexp + c * r, T->exp + x * r, r * sizeof(slong));
            res->lpos[c] = T->pos[x];
            if (D > 0)
                memcpy(nmod_mat_entry_ptr(Tm, c, 0), nmod_mat_entry_ptr(Ks, a, 0),
                       D * sizeof(ulong));
            c++;
        }
    }
    _solve_relations(res->R, Tm, res->B);

    nmod_mat_clear(Tm);
    nmod_mat_clear(K);
    nmod_mat_clear(Ks);
    flint_free(par);
    flint_free(perm);
    flint_free(indep);
    flint_free(e);
    _nmod_mat_multi_krylov_table_clear(T);
}

/*
    Neiger-Schost: MonomialBasis, for each variable X_k, doubles the
    exponents in X_k: from the basis rows B of the current monomial set S
    (sorted), the rows B P of S X_k^q (P = M_k^q) are merged with B in
    increasing order, the row rank profile of the merged 2 |S| x D matrix
    gives the new S, and P is squared, until S does not change. Then
    SyzygyModuleBasis: the minimal monomials are the eps_i not in S and the
    X_k b, b in S, not in S whose divisors are all in S (each from its
    first variable), their rows by one product per variable, and R by a
    solve. (The last squaring of each variable is skipped, its result
    being unused.)
*/
void
_nmod_mat_multi_krylov_doubling(nmod_mat_multi_krylov_t res,
        const nmod_mat_t F, const _nmod_mat_krylov_op_struct * ops,
        const _nmod_mat_multi_krylov_order_t O, int rev)
{
    slong r = O->nvars, m = F->r, D = F->c, k, kk0, a, nb, cap, nl, j;
    ulong p = F->mod.n;
    slong * E, * I, * E2, * I2, * perm, * src, * e;
    char * indep;
    nmod_mat_t Bc, Mg, Mc, Nw, P;
    _ref_sort_struct sc;

#if FLINT_WANT_ASSERT
    for (k = 0; k < r; k++)
        FLINT_ASSERT(ops[k].D == D && ops[k].mod.n == p);
#endif

    cap = FLINT_MAX(m, 2 * D) + 1;
    E = flint_malloc(cap * r * sizeof(slong));
    I = flint_malloc(cap * sizeof(slong));
    E2 = flint_malloc(cap * r * sizeof(slong));
    I2 = flint_malloc(cap * sizeof(slong));
    perm = flint_malloc(cap * sizeof(slong));
    src = flint_malloc(cap * sizeof(slong));
    indep = flint_malloc(cap);
    e = flint_malloc((r + 1) * sizeof(slong));

    /* the eps_i, sorted, and their rank profile */
    for (a = 0; a < m; a++)
    {
        for (k = 0; k < r; k++)
            E2[a * r + k] = 0;
        I2[a] = a;
        perm[a] = a;
    }
    sc.O = O;
    sc.exp = E2;
    sc.pos = I2;
    flint_sort(perm, m, sizeof(slong), _ref_cmp, &sc);
    nmod_mat_init(Mg, m, D, p);
    for (a = 0; a < m; a++)
        if (D > 0)
            memcpy(nmod_mat_entry_ptr(Mg, a, 0), nmod_mat_entry_ptr(F, perm[a], 0),
                   D * sizeof(ulong));
    nmod_mat_init_set(Mc, Mg);
    _nmod_mat_row_rank_profile(indep, Mc);
    nmod_mat_clear(Mc);
    nb = 0;
    for (a = 0; a < m; a++)
        nb += indep[a];
    nmod_mat_init(Bc, nb, D, p);
    for (a = 0, nb = 0; a < m; a++)
        if (indep[a])
        {
            for (k = 0; k < r; k++)
                E[nb * r + k] = 0;
            I[nb] = perm[a];
            if (D > 0)
                memcpy(nmod_mat_entry_ptr(Bc, nb, 0), nmod_mat_entry_ptr(Mg, a, 0),
                       D * sizeof(ulong));
            nb++;
        }
    nmod_mat_clear(Mg);

    for (kk0 = 0; kk0 < r; kk0++)
    {
        slong pw = 1;

        k = rev ? r - 1 - kk0 : kk0;
        nmod_mat_init(P, D, D, p);
        _nmod_mat_krylov_op_get_dense(P, ops + k);

        while (nb > 0)
        {
            slong d = nb, i1, i2, n2, cnt;
            int changed;

            nmod_mat_init(Nw, d, D, p);
            nmod_mat_mul(Nw, Bc, P);

            /* merge (S, S X_k^pw) */
            for (a = 0; a < d; a++)
            {
                memcpy(E2 + a * r, E + a * r, r * sizeof(slong));
                E2[a * r + k] += pw;
            }
            i1 = i2 = n2 = 0;
            while (i1 < d || i2 < d)
            {
                int take1;
                if (i1 == d)
                    take1 = 0;
                else if (i2 == d)
                    take1 = 1;
                else
                    take1 = _nmod_mat_multi_krylov_order_cmp(O, E + i1 * r, I[i1],
                                E2 + i2 * r, I[i2]) < 0;
                src[n2++] = take1 ? i1++ : d + i2++;
            }
            nmod_mat_init(Mg, 2 * d, D, p);
            for (a = 0; a < 2 * d; a++)
                if (D > 0)
                    memcpy(nmod_mat_entry_ptr(Mg, a, 0),
                           (src[a] < d) ? nmod_mat_entry_ptr(Bc, src[a], 0)
                                        : nmod_mat_entry_ptr(Nw, src[a] - d, 0),
                           D * sizeof(ulong));
            nmod_mat_init_set(Mc, Mg);
            _nmod_mat_row_rank_profile(indep, Mc);
            nmod_mat_clear(Mc);

            cnt = 0;
            changed = 0;
            for (a = 0; a < 2 * d; a++)
                if (indep[a])
                {
                    cnt++;
                    changed |= (src[a] >= d);
                }
            changed |= (cnt != d);

            if (changed)
            {
                slong * Et = flint_malloc((cnt * r + 1) * sizeof(slong));
                slong * It = flint_malloc((cnt + 1) * sizeof(slong));

                nmod_mat_clear(Bc);
                nmod_mat_init(Bc, cnt, D, p);
                for (a = 0, nb = 0; a < 2 * d; a++)
                    if (indep[a])
                    {
                        slong s = src[a];
                        if (D > 0)
                            memcpy(nmod_mat_entry_ptr(Bc, nb, 0),
                                   nmod_mat_entry_ptr(Mg, a, 0), D * sizeof(ulong));
                        memcpy(Et + nb * r, (s < d) ? E + s * r : E2 + (s - d) * r,
                               r * sizeof(slong));
                        It[nb] = I[(s < d) ? s : s - d];
                        nb++;
                    }
                memcpy(E, Et, nb * r * sizeof(slong));
                memcpy(I, It, nb * sizeof(slong));
                flint_free(Et);
                flint_free(It);
            }
            nmod_mat_clear(Mg);
            nmod_mat_clear(Nw);

            if (!changed)
                break;

            {
                nmod_mat_t P2;
                nmod_mat_init(P2, D, D, p);
                nmod_mat_mul(P2, P, P);
                nmod_mat_swap(P, P2);
                nmod_mat_clear(P2);
            }
            pw *= 2;
        }
        nmod_mat_clear(P);
    }

    /* SyzygyModuleBasis */
    {
        _nmod_mat_multi_krylov_table_t Tb;
        slong * lE, * lI, * lpar, * lvar;
        nmod_mat_t Tq;

        _nmod_mat_multi_krylov_table_init(Tb, r);
        for (a = 0; a < nb; a++)
            _nmod_mat_multi_krylov_table_insert(Tb, E + a * r, I[a]);

        lE = flint_malloc(((r * nb + m) * r + 1) * sizeof(slong));
        lI = flint_malloc((r * nb + m + 1) * sizeof(slong));
        lpar = flint_malloc((r * nb + m + 1) * sizeof(slong));
        lvar = flint_malloc((r * nb + m + 1) * sizeof(slong));
        nl = 0;
        for (k = 0; k < r; k++)
            for (a = 0; a < nb; a++)
            {
                slong l, first = -1;
                int ok = 1;

                memcpy(e, E + a * r, r * sizeof(slong));
                e[k]++;
                if (_nmod_mat_multi_krylov_table_find(Tb, e, I[a]) >= 0)
                    continue;
                for (l = 0; l < r && ok; l++)
                {
                    if (e[l] == 0)
                        continue;
                    if (first < 0)
                        first = l;
                    e[l]--;
                    ok = (_nmod_mat_multi_krylov_table_find(Tb, e, I[a]) >= 0);
                    e[l]++;
                }
                if (!ok || first != k)
                    continue;
                memcpy(lE + nl * r, e, r * sizeof(slong));
                lI[nl] = I[a];
                lpar[nl] = a;
                lvar[nl] = k;
                nl++;
            }
        for (k = 0; k < r; k++)
            e[k] = 0;
        for (a = 0; a < m; a++)
            if (_nmod_mat_multi_krylov_table_find(Tb, e, a) < 0)
            {
                memcpy(lE + nl * r, e, r * sizeof(slong));
                lI[nl] = a;
                lpar[nl] = -1;
                lvar[nl] = -1;
                nl++;
            }
        _nmod_mat_multi_krylov_table_clear(Tb);

        /* rows: one product per variable */
        nmod_mat_init(Tq, nl, D, p);
        for (k = 0, j = 0; k < r; k++)
        {
            slong s = j, c;
            nmod_mat_t S, Ou;

            while (j < nl && lvar[j] == k)
                j++;
            c = j - s;
            if (c == 0)
                continue;
            nmod_mat_init(S, c, D, p);
            nmod_mat_init(Ou, c, D, p);
            for (a = 0; a < c; a++)
                if (D > 0)
                    memcpy(nmod_mat_entry_ptr(S, a, 0), nmod_mat_entry_ptr(Bc, lpar[s + a], 0),
                           D * sizeof(ulong));
            _nmod_mat_krylov_op_apply(Ou, S, ops + k);
            for (a = 0; a < c; a++)
                if (D > 0)
                    memcpy(nmod_mat_entry_ptr(Tq, s + a, 0), nmod_mat_entry_ptr(Ou, a, 0),
                           D * sizeof(ulong));
            nmod_mat_clear(S);
            nmod_mat_clear(Ou);
        }
        for (; j < nl; j++)
            if (D > 0)
                memcpy(nmod_mat_entry_ptr(Tq, j, 0), nmod_mat_entry_ptr(F, lI[j], 0),
                       D * sizeof(ulong));

        _nmod_mat_multi_krylov_fit(res, F->mod.n, r, m, D, nb, nl, 1);
        memcpy(res->bexp, E, nb * r * sizeof(slong));
        memcpy(res->bpos, I, nb * sizeof(slong));
        nmod_mat_set(res->B, Bc);
        memcpy(res->lexp, lE, nl * r * sizeof(slong));
        memcpy(res->lpos, lI, nl * sizeof(slong));
        _solve_relations(res->R, Tq, res->B);
        _nmod_mat_multi_krylov_sort_lm(res, O);

        nmod_mat_clear(Tq);
        flint_free(lE);
        flint_free(lI);
        flint_free(lpar);
        flint_free(lvar);
    }

    nmod_mat_clear(Bc);
    flint_free(E);
    flint_free(I);
    flint_free(E2);
    flint_free(I2);
    flint_free(perm);
    flint_free(src);
    flint_free(indep);
    flint_free(e);
}
