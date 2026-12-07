/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_MAT_EXTRA_KRYLOV_TEST_UTILS_H
#define NMOD_MAT_EXTRA_KRYLOV_TEST_UTILS_H

/*
    Helpers shared by the tests of the multivariate Krylov functions
    (moved from t-multi_krylov.c): random commuting matrices of seven
    families, degeneracies, random primes and orders, dense operators,
    comparison of results, the sort keys of the oracle, the structural
    certificate; and from t-krylov_basis.c, random Jordan descriptions.
*/

#include <string.h>
#include <flint/ulong_extras.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include <flint/mpoly.h>
#include "nmod_mat_extra/multi_krylov_impl.h"

/* ------------------------------------------------------------------ */
/* inputs (families of the prototype)                                 */
/* ------------------------------------------------------------------ */

#define MKT_A 0      /* cyclic: polynomials in one random matrix */
#define MKT_B 1      /* points */
#define MKT_BG 2     /* points with few distinct X_0 coordinates */
#define MKT_C 3      /* box K[X]/(X_k^d_k), as is */
#define MKT_CQ 4     /* box, conjugated */
#define MKT_EA 5     /* I_2 (x) N, N cyclic */
#define MKT_EB 6     /* I_2 (x) N, N points */
#define MKT_NFAM 7

static void
_mkt_rand_mat(nmod_mat_t A, flint_rand_t st)
{
    slong i, j;
    for (i = 0; i < A->r; i++)
        for (j = 0; j < A->c; j++)
            nmod_mat_entry(A, i, j) = n_randint(st, A->mod.n);
}

/* random invertible Q and its inverse (D >= 1) */
static void
_mkt_rand_inv(nmod_mat_t Q, nmod_mat_t Qi, flint_rand_t st)
{
    do
        _mkt_rand_mat(Q, st);
    while (!nmod_mat_inv(Qi, Q));
}

static void
_mkt_cyclic(nmod_mat_struct * M, slong D, slong r, ulong p, flint_rand_t st)
{
    slong k, j;
    nmod_mat_struct * Pw = flint_malloc((r + 2) * sizeof(nmod_mat_struct));

    nmod_mat_init(Pw + 0, D, D, p);
    nmod_mat_one(Pw + 0);
    nmod_mat_init(Pw + 1, D, D, p);
    _mkt_rand_mat(Pw + 1, st);
    for (j = 2; j <= r; j++)
    {
        nmod_mat_init(Pw + j, D, D, p);
        nmod_mat_mul(Pw + j, Pw + j - 1, Pw + 1);
    }
    /* M_k = A^(k+1) + sum_{j <= k} c_j A^j */
    for (k = 0; k < r; k++)
    {
        nmod_mat_set(M + k, Pw + k + 1);
        if (k > 0)
            for (j = 0; j <= k; j++)
            {
                nmod_mat_t T;
                nmod_mat_init(T, D, D, p);
                nmod_mat_scalar_mul(T, Pw + j, n_randint(st, p));
                nmod_mat_add(M + k, M + k, T);
                nmod_mat_clear(T);
            }
    }
    for (j = 0; j <= r; j++)
        nmod_mat_clear(Pw + j);
    flint_free(Pw);
}

static void
_mkt_points(nmod_mat_struct * M, slong D, slong r, ulong p, int grid, flint_rand_t st)
{
    nmod_mat_t Q, Qi, T;
    slong k, i, j, g = 1;

    if (D == 0)
        return;
    nmod_mat_init(Q, D, D, p);
    nmod_mat_init(Qi, D, D, p);
    nmod_mat_init(T, D, D, p);
    _mkt_rand_inv(Q, Qi, st);
    while (g * g < D)
        g++;
    g = FLINT_MAX(g, 2);
    for (k = 0; k < r; k++)
    {
        for (i = 0; i < D; i++)
        {
            ulong x = (grid && k == 0) ? n_randint(st, FLINT_MIN((ulong) g, p))
                                       : n_randint(st, p);
            for (j = 0; j < D; j++)
                nmod_mat_entry(T, i, j) = nmod_mul(x, nmod_mat_entry(Q, i, j), Q->mod);
        }
        nmod_mat_mul(M + k, Qi, T);
    }
    nmod_mat_clear(Q);
    nmod_mat_clear(Qi);
    nmod_mat_clear(T);
}

/* balanced factorization d_0 ... d_{r-1} of D */
static void
_mkt_box_dims(slong * d, slong D, slong r)
{
    slong f[64], nf = 0, x = D, q, k, i;

    for (q = 2; q * q <= x; q++)
        while (x % q == 0)
        {
            f[nf++] = q;
            x /= q;
        }
    if (x > 1)
        f[nf++] = x;
    for (k = 0; k < r; k++)
        d[k] = 1;
    for (i = nf - 1; i >= 0; i--)
    {
        slong b = 0;
        for (k = 1; k < r; k++)
            if (d[k] < d[b])
                b = k;
        d[b] *= f[i];
    }
}

static void
_mkt_box(nmod_mat_struct * M, slong D, slong r, ulong p, int conj, flint_rand_t st)
{
    slong d[64], stride[64], k, idx;

    _mkt_box_dims(d, D, r);
    stride[0] = 1;
    for (k = 1; k < r; k++)
        stride[k] = stride[k - 1] * d[k - 1];
    for (k = 0; k < r; k++)
    {
        nmod_mat_zero(M + k);
        for (idx = 0; idx < D; idx++)
            if ((idx / stride[k]) % d[k] + 1 < d[k])
                nmod_mat_entry(M + k, idx, idx + stride[k]) = 1;
    }
    if (conj && D > 0)
    {
        nmod_mat_t Q, Qi, T;
        nmod_mat_init(Q, D, D, p);
        nmod_mat_init(Qi, D, D, p);
        nmod_mat_init(T, D, D, p);
        _mkt_rand_inv(Q, Qi, st);
        for (k = 0; k < r; k++)
        {
            nmod_mat_mul(T, Qi, M + k);
            nmod_mat_mul(M + k, T, Q);
        }
        nmod_mat_clear(Q);
        nmod_mat_clear(Qi);
        nmod_mat_clear(T);
    }
}

static void
_mkt_gen(nmod_mat_struct * M, nmod_mat_t F, int fam, slong D, slong r, ulong p,
        flint_rand_t st)
{
    slong k;

    _mkt_rand_mat(F, st);
    switch (fam)
    {
        case MKT_A: _mkt_cyclic(M, D, r, p, st); break;
        case MKT_B: _mkt_points(M, D, r, p, 0, st); break;
        case MKT_BG: _mkt_points(M, D, r, p, 1, st); break;
        case MKT_C: _mkt_box(M, D, r, p, 0, st); break;
        case MKT_CQ: _mkt_box(M, D, r, p, 1, st); break;
        default:
        {
            slong h = D / 2, i, j;
            nmod_mat_struct * N = flint_malloc(r * sizeof(nmod_mat_struct));
            for (k = 0; k < r; k++)
                nmod_mat_init(N + k, h, h, p);
            if (h > 0)
            {
                if (fam == MKT_EA)
                    _mkt_cyclic(N, h, r, p, st);
                else
                    _mkt_points(N, h, r, p, 0, st);
            }
            for (k = 0; k < r; k++)
            {
                nmod_mat_zero(M + k);
                for (i = 0; i < h; i++)
                    for (j = 0; j < h; j++)
                    {
                        nmod_mat_entry(M + k, i, j) = nmod_mat_entry(N + k, i, j);
                        nmod_mat_entry(M + k, h + i, h + j) = nmod_mat_entry(N + k, i, j);
                    }
                if (D % 2)
                    nmod_mat_entry(M + k, D - 1, D - 1) = n_randint(st, p);
                nmod_mat_clear(N + k);
            }
            flint_free(N);
        }
    }
}

/* degeneracies: a zero row of F, a row of F combination of two others,
   some M_k = 0, some M_k = I (all commute) */
static void
_mkt_degenerate(nmod_mat_struct * M, nmod_mat_t F, slong r, flint_rand_t st)
{
    slong m = F->r, D = F->c, j;

    if (m > 0 && n_randint(st, 2))
        for (j = 0; j < D; j++)
            nmod_mat_entry(F, n_randint(st, m), j) = 0;
    if (m > 2 && n_randint(st, 2))
    {
        ulong c1 = n_randint(st, F->mod.n), c2 = n_randint(st, F->mod.n);
        for (j = 0; j < D; j++)
            nmod_mat_entry(F, m - 1, j) = nmod_add(
                nmod_mul(c1, nmod_mat_entry(F, 0, j), F->mod),
                nmod_mul(c2, nmod_mat_entry(F, 1, j), F->mod), F->mod);
    }
    if (n_randint(st, 3) == 0)
        nmod_mat_zero(M + n_randint(st, r));
    if (n_randint(st, 3) == 0)
        nmod_mat_one(M + n_randint(st, r));
}

static int
_mkt_commute(const nmod_mat_struct * M, slong r)
{
    slong j, k, D = M->r;
    int ok = 1;
    nmod_mat_t A, B;

    nmod_mat_init(A, D, D, M->mod.n);
    nmod_mat_init(B, D, D, M->mod.n);
    for (j = 0; j < r && ok; j++)
        for (k = j + 1; k < r && ok; k++)
        {
            nmod_mat_mul(A, M + j, M + k);
            nmod_mat_mul(B, M + k, M + j);
            ok = nmod_mat_equal(A, B);
        }
    nmod_mat_clear(A);
    nmod_mat_clear(B);
    return ok;
}

static ulong
_mkt_prime(flint_rand_t st)
{
    switch (n_randint(st, 8))
    {
        case 0: return n_randint(st, 2) ? 2 : 3;
        case 1: return 7;
        case 2: return 101;
        case 3: return n_randprime(st, 30, 1);
        case 4: return n_randprime(st, 50, 1);
        case 5: return n_randprime(st, 60 + n_randint(st, 4), 1);
        case 6: return n_randprime(st, 64, 1);
        default: return n_randtest_prime(st, 0);
    }
}

/* 0 if equal (with R only if both have it) */
static int
_mkt_cmp(const nmod_mat_multi_krylov_t a, const nmod_mat_multi_krylov_t b, int withR)
{
    slong r = a->nvars;

    if (a->rank != b->rank || a->nlm != b->nlm)
        return 1;
    if (memcmp(a->bexp, b->bexp, a->rank * r * sizeof(slong))
            || memcmp(a->bpos, b->bpos, a->rank * sizeof(slong)))
        return 2;
    if (!nmod_mat_equal(a->B, b->B))
        return 3;
    if (memcmp(a->lexp, b->lexp, a->nlm * r * sizeof(slong))
            || memcmp(a->lpos, b->lpos, a->nlm * sizeof(slong)))
        return 4;
    if (withR && !nmod_mat_equal(a->R, b->R))
        return 5;
    return 0;
}

/* ------------------------------------------------------------------ */
/* helpers                                                            */
/* ------------------------------------------------------------------ */

static void
_mkt_ops_dense(_nmod_mat_krylov_op_struct * ops, const nmod_mat_struct * M, slong r)
{
    slong k;
    for (k = 0; k < r; k++)
        _nmod_mat_krylov_op_init_dense(ops + k, M + k);
}

static void
_mkt_ops_clear(_nmod_mat_krylov_op_struct * ops, slong r)
{
    slong k;
    for (k = 0; k < r; k++)
        _nmod_mat_krylov_op_clear(ops + k);
}

/* random order: base, TOP (shift in [0,3]^r for about 40%) or POT */
static void
_mkt_rand_order(ordering_t * ord, module_ordering_t * mord, slong ** shift,
        slong r, slong m, flint_rand_t st)
{
    slong i;
    int o = n_randint(st, 3);

    *ord = (o == 0) ? ORD_LEX : (o == 1) ? ORD_DEGLEX : ORD_DEGREVLEX;
    *mord = n_randint(st, 2) ? MOD_ORD_POT : MOD_ORD_TOP;
    *shift = NULL;
    if (*mord == MOD_ORD_TOP && n_randint(st, 5) < 2 && m > 0)
    {
        *shift = flint_malloc(m * r * sizeof(slong));
        for (i = 0; i < m * r; i++)
            (*shift)[i] = n_randint(st, 4);
    }
}

/* ------------------------------------------------------------------ */
/* sort keys (oracle of t-multi_krylov.c)                             */
/* ------------------------------------------------------------------ */

/* key of X^e eps_i: the order is the lexicographic order of the keys */
static void
_mkt_key(slong * key, ordering_t ord, module_ordering_t mord,
        const slong * shift, slong r, const slong * e, slong i)
{
    slong k, j = 0, deg = 0, a[64];

    for (k = 0; k < r; k++)
        a[k] = e[k] + ((mord == MOD_ORD_TOP && shift) ? shift[i * r + k] : 0);
    if (mord == MOD_ORD_POT)
        key[j++] = i;
    for (k = 0; k < r; k++)
        deg += a[k];
    if (ord != ORD_LEX)
        key[j++] = deg;
    if (ord == ORD_DEGREVLEX)
        for (k = r - 1; k >= 0; k--)
            key[j++] = -a[k];
    else
        for (k = 0; k < r; k++)
            key[j++] = a[k];
    key[j++] = mord == MOD_ORD_POT ? 0 : i;
}

/* ------------------------------------------------------------------ */
/* structural certificate                                             */
/* ------------------------------------------------------------------ */

/*
    0 if: the basis is strictly increasing, closed under division, of
    full rank, with rows f_i or (row of the divisor by its first variable)
    times M_k; the minimal monomials are increasing and exactly the
    minimal monomials not in the basis; their rows, computed from the
    basis rows, are R B; R is zero on the basis monomials larger than the
    minimal one. These imply that the output is the monomial basis and
    the reduced Groebner basis.
*/
static int
_mkt_verify(const nmod_mat_multi_krylov_t res, const _nmod_mat_multi_krylov_order_t O,
        const nmod_mat_struct * M, const nmod_mat_t F)
{
    slong r = res->nvars, m = res->m, D = res->D, nb = res->rank, nl = res->nlm;
    slong t, j, k, l, y, ncand = 0;
    slong * e = flint_malloc((r + 1) * sizeof(slong));
    int ret = 0;
    _nmod_mat_multi_krylov_table_t Tb, Tl;
    nmod_mat_t Rows, Pr, Bc;

    _nmod_mat_multi_krylov_table_init(Tb, r);
    _nmod_mat_multi_krylov_table_init(Tl, r);
    nmod_mat_init(Rows, nb + nl, D, F->mod.n);

    if (nb > D)
        ret = 1;
    for (t = 0; t < nb && !ret; t++)
    {
        if (t > 0 && _nmod_mat_multi_krylov_order_cmp(O, res->bexp + (t - 1) * r,
                    res->bpos[t - 1], res->bexp + t * r, res->bpos[t]) >= 0)
            ret = 2;
        y = _nmod_mat_multi_krylov_table_insert(Tb, res->bexp + t * r, res->bpos[t]);
        Tb->row[y] = t;
    }
    nmod_mat_init_set(Bc, res->B);
    if (!ret && nb > 0 && nmod_mat_rank(Bc) != nb)
        ret = 3;
    nmod_mat_clear(Bc);

    /* rows of the basis and of the minimal monomials from their divisor
       by the first variable */
    for (t = 0; t < nb + nl && !ret; t++)
    {
        const slong * ex = (t < nb) ? res->bexp + t * r : res->lexp + (t - nb) * r;
        slong pos = (t < nb) ? res->bpos[t] : res->lpos[t - nb], f = -1;

        for (k = 0; k < r; k++)
            if (ex[k] > 0)
            {
                f = k;
                break;
            }
        if (f < 0)
            _nmod_vec_set(nmod_mat_entry_ptr(Rows, t, 0), nmod_mat_entry_ptr(F, pos, 0), D);
        else
        {
            nmod_mat_t S, Ou;
            memcpy(e, ex, r * sizeof(slong));
            e[f]--;
            y = _nmod_mat_multi_krylov_table_find(Tb, e, pos);
            if (y < 0)
            {
                ret = 4;
                break;
            }
            nmod_mat_init(S, 1, D, F->mod.n);
            nmod_mat_init(Ou, 1, D, F->mod.n);
            _nmod_vec_set(nmod_mat_entry_ptr(S, 0, 0),
                          nmod_mat_entry_ptr(res->B, Tb->row[y], 0), D);
            nmod_mat_mul(Ou, S, M + f);
            _nmod_vec_set(nmod_mat_entry_ptr(Rows, t, 0), nmod_mat_entry_ptr(Ou, 0, 0), D);
            nmod_mat_clear(S);
            nmod_mat_clear(Ou);
        }
        if (t < nb && !_nmod_vec_equal(nmod_mat_entry_ptr(Rows, t, 0),
                                       nmod_mat_entry_ptr(res->B, t, 0), D))
            ret = 5;
    }

    /* closed under division; minimal monomials */
    for (t = 0; t < nb && !ret; t++)
        for (k = 0; k < r && !ret; k++)
        {
            memcpy(e, res->bexp + t * r, r * sizeof(slong));
            if (e[k] == 0)
                continue;
            e[k]--;
            if (_nmod_mat_multi_krylov_table_find(Tb, e, res->bpos[t]) < 0)
                ret = 6;
        }
    for (j = 0; j < nl && !ret; j++)
    {
        if (j > 0 && _nmod_mat_multi_krylov_order_cmp(O, res->lexp + (j - 1) * r,
                    res->lpos[j - 1], res->lexp + j * r, res->lpos[j]) >= 0)
            ret = 7;
        if (_nmod_mat_multi_krylov_table_find(Tb, res->lexp + j * r, res->lpos[j]) >= 0)
            ret = 8;
        _nmod_mat_multi_krylov_table_insert(Tl, res->lexp + j * r, res->lpos[j]);
    }
    for (k = 0; k < r; k++)
        e[k] = 0;
    for (j = 0; j < m && !ret; j++)
        if (_nmod_mat_multi_krylov_table_find(Tb, e, j) < 0)
        {
            ncand++;
            if (_nmod_mat_multi_krylov_table_find(Tl, e, j) < 0)
                ret = 9;
        }
    {
        _nmod_mat_multi_krylov_table_t Tc;
        _nmod_mat_multi_krylov_table_init(Tc, r);
        for (t = 0; t < nb && !ret; t++)
            for (k = 0; k < r && !ret; k++)
            {
                int ok = 1;
                memcpy(e, res->bexp + t * r, r * sizeof(slong));
                e[k]++;
                if (_nmod_mat_multi_krylov_table_find(Tb, e, res->bpos[t]) >= 0
                        || _nmod_mat_multi_krylov_table_find(Tc, e, res->bpos[t]) >= 0)
                    continue;
                for (l = 0; l < r && ok; l++)
                {
                    if (e[l] == 0)
                        continue;
                    e[l]--;
                    ok = (_nmod_mat_multi_krylov_table_find(Tb, e, res->bpos[t]) >= 0);
                    e[l]++;
                }
                if (!ok)
                    continue;
                _nmod_mat_multi_krylov_table_insert(Tc, e, res->bpos[t]);
                ncand++;
                if (_nmod_mat_multi_krylov_table_find(Tl, e, res->bpos[t]) < 0)
                    ret = 10;
            }
        _nmod_mat_multi_krylov_table_clear(Tc);
    }
    if (!ret && ncand != nl)
        ret = 11;

    /* R B = rows of the minimal monomials, R zero on larger monomials */
    if (!ret && nl > 0)
    {
        nmod_mat_t Tw;
        nmod_mat_init(Pr, nl, D, F->mod.n);
        if (nb > 0)
            nmod_mat_mul(Pr, res->R, res->B);
        nmod_mat_window_init(Tw, Rows, nb, 0, nb + nl, D);
        if (!nmod_mat_equal(Pr, Tw))
            ret = 12;
        nmod_mat_window_clear(Tw);
        nmod_mat_clear(Pr);
        for (j = 0; j < nl && !ret; j++)
            for (t = 0; t < nb; t++)
                if (nmod_mat_entry(res->R, j, t) != 0
                        && _nmod_mat_multi_krylov_order_cmp(O, res->bexp + t * r,
                            res->bpos[t], res->lexp + j * r, res->lpos[j]) > 0)
                    ret = 13;
    }

    _nmod_mat_multi_krylov_table_clear(Tb);
    _nmod_mat_multi_krylov_table_clear(Tl);
    nmod_mat_clear(Rows);
    flint_free(e);
    return ret;
}

/* ------------------------------------------------------------------ */
/* Jordan descriptions (univariate tests, t-krylov_basis.c)           */
/* ------------------------------------------------------------------ */

/* random Jordan matrix description with few distinct eigenvalues */
static slong
_rand_jordan(ulong * eig, slong * sizes, slong D, int kind,
        flint_rand_t state, ulong p)
{
    slong nb = 0, left = D;
    ulong vals[3];
    slong t;

    for (t = 0; t < 3; t++)
        vals[t] = n_randint(state, p);

    while (left > 0)
    {
        slong sz;

        if (kind == 2)  /* diagonal */
            sz = 1;
        else
        {
            /* now and then blocks of 16 entries or more, on which FLINT's
               vector functions run their SIMD kernels */
            slong lim = 1 + n_randint(state, n_randint(state, 4) ? 6 : 40);
            lim = FLINT_MIN(left, lim);
            sz = 1 + n_randint(state, lim);
        }

        sizes[nb] = sz;
        if (kind == 1)  /* nilpotent */
            eig[nb] = 0;
        else
            eig[nb] = vals[n_randint(state, 3)];
        left -= sz;
        nb++;
    }

    return nb;
}

#endif
