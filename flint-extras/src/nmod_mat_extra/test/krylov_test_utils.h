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
    comparison of results.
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

#endif
