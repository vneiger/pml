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
    certificate; matrices which do not commute, with what the tests on
    them need (expected exceptions, copy and shape of a result); and from
    t-krylov_basis.c, random Jordan descriptions.
*/

#include <setjmp.h>
#include <stdarg.h>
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
/* many variables                                                     */
/* ------------------------------------------------------------------ */

/* a number of variables around one or two words: FLINT_BITS - 1,
   FLINT_BITS, FLINT_BITS + 1, or 100 to 130 */
static slong
_mkt_many_nvars(flint_rand_t st)
{
    switch (n_randint(st, 4))
    {
        case 0: return FLINT_BITS - 1;
        case 1: return FLINT_BITS;
        case 2: return FLINT_BITS + 1;
        default: return 100 + n_randint(st, 31);
    }
}

/* s increasing indices in [0, r) (s <= r), uniform, the last one set to
   r - 1 half of the time */
static void
_mkt_rand_indices(slong * idx, slong s, slong r, flint_rand_t st)
{
    slong k, t;

    for (k = 0, t = 0; t < s; k++)
        if ((slong) n_randint(st, r - k) < s - t)
            idx[t++] = k;
    if (n_randint(st, 2))
        idx[s - 1] = r - 1;
}

/*
    The output expected for r = O->nvars variables from small, the output
    with relations for s = small->nvars variables, when the variable t of
    small is X_idx[t] (idx increasing) and the other variables X_j act as
    c[j] I (row of X_j b: c[j] times the row of b), the shift being zero at
    them: the basis of small (exponents embedded), and as minimal
    monomials those of small and the X_j eps_i for eps_i in the basis, with
    relation c[j] eps_i, sorted for O.
*/
static void
_mkt_embed(nmod_mat_multi_krylov_t res, const nmod_mat_multi_krylov_t small,
        const slong * idx, const ulong * c, const _nmod_mat_multi_krylov_order_t O)
{
    slong r = O->nvars, s = small->nvars, nb = small->rank, nl = small->nlm;
    slong t, j, k, l, n0 = 0;
    char * act = flint_calloc(r + 1, 1);

    for (k = 0; k < s; k++)
        act[idx[k]] = 1;
    for (t = 0; t < nb; t++)
    {
        for (k = 0; k < s && small->bexp[t * s + k] == 0; k++)
            ;
        n0 += (k == s);
    }

    _nmod_mat_multi_krylov_fit(res, small->B->mod.n, r, small->m, small->D, nb,
                               nl + (r - s) * n0, 1);
    for (t = 0; t < nb; t++)
    {
        for (l = 0; l < r; l++)
            res->bexp[t * r + l] = 0;
        for (k = 0; k < s; k++)
            res->bexp[t * r + idx[k]] = small->bexp[t * s + k];
        res->bpos[t] = small->bpos[t];
    }
    nmod_mat_set(res->B, small->B);

    for (j = 0; j < res->nlm; j++)
        for (l = 0; l < r; l++)
            res->lexp[j * r + l] = 0;
    for (j = 0; j < nl; j++)
    {
        for (k = 0; k < s; k++)
            res->lexp[j * r + idx[k]] = small->lexp[j * s + k];
        res->lpos[j] = small->lpos[j];
        for (t = 0; t < nb; t++)
            nmod_mat_entry(res->R, j, t) = nmod_mat_entry(small->R, j, t);
    }
    for (t = 0, j = nl; t < nb; t++)
    {
        for (k = 0; k < s && small->bexp[t * s + k] == 0; k++)
            ;
        if (k < s)
            continue;
        for (l = 0; l < r; l++)
            if (!act[l])
            {
                res->lexp[j * r + l] = 1;
                res->lpos[j] = small->bpos[t];
                nmod_mat_entry(res->R, j, t) = c[l];
                j++;
            }
    }

    _nmod_mat_multi_krylov_sort_lm(res, O);
    flint_free(act);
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
/* matrices which do not commute                                      */
/* ------------------------------------------------------------------ */

/*
    Expected exceptions: flint_throw calls the handler installed by
    flint_set_throw, which may jump back with longjmp (see FLINT's
    documentation of flint_set_throw). _mkt_throw does so when armed by
    _MKT_CATCH, recording the kind and the message of the exception, and
    otherwise prints the message and aborts, as the default handler does;
    it is installed by the tests which expect exceptions (FLINT cannot
    restore its default handler).
*/
static jmp_buf _mkt_env;
static int _mkt_armed = 0;
static flint_err_t _mkt_exc;
static char _mkt_msg[256];

static void
_mkt_throw(flint_err_t exc, const char * msg, va_list ap)
{
    if (!_mkt_armed)
    {
        flint_printf("FLINT exception:\n    ");
        flint_vprintf(msg, ap);
        va_end(ap);
        flint_abort();
    }
    _mkt_armed = 0;
    _mkt_exc = exc;
    flint_vsnprintf(_mkt_msg, sizeof(_mkt_msg), msg, ap);
    va_end(ap);
    longjmp(_mkt_env, 1);
}

/* runs the statement stmt; thrown is set to 1 if it raised an exception,
   to 0 otherwise */
#define _MKT_CATCH(thrown, stmt)                \
    do                                          \
    {                                           \
        _mkt_armed = 1;                         \
        if (setjmp(_mkt_env) == 0)              \
        {                                       \
            stmt;                               \
            _mkt_armed = 0;                     \
            (thrown) = 0;                       \
        }                                       \
        else                                    \
            (thrown) = 1;                       \
    }                                           \
    while (0)

/* whether the exception caught is that of matrices which do not commute */
static int
_mkt_commute_exception(void)
{
    return _mkt_exc == FLINT_ERROR && strstr(_mkt_msg, "do not commute") != NULL;
}

/* a = b, all fields (R with its dimensions) */
static void
_mkt_set(nmod_mat_multi_krylov_t a, const nmod_mat_multi_krylov_t b)
{
    slong r = b->nvars;

    _nmod_mat_multi_krylov_fit(a, b->B->mod.n, r, b->m, b->D, b->rank, b->nlm, 0);
    if (b->rank > 0)
    {
        memcpy(a->bexp, b->bexp, b->rank * r * sizeof(slong));
        memcpy(a->bpos, b->bpos, b->rank * sizeof(slong));
    }
    if (b->nlm > 0)
    {
        memcpy(a->lexp, b->lexp, b->nlm * r * sizeof(slong));
        memcpy(a->lpos, b->lpos, b->nlm * sizeof(slong));
    }
    nmod_mat_set(a->B, b->B);
    nmod_mat_clear(a->R);
    nmod_mat_init_set(a->R, b->R);
}

/* whether a and b are equal, all fields (R with its dimensions) */
static int
_mkt_same(const nmod_mat_multi_krylov_t a, const nmod_mat_multi_krylov_t b)
{
    slong r = a->nvars;

    if (a->nvars != b->nvars || a->m != b->m || a->D != b->D
            || a->rank != b->rank || a->nlm != b->nlm
            || a->B->mod.n != b->B->mod.n || a->R->mod.n != b->R->mod.n
            || a->R->r != b->R->r || a->R->c != b->R->c
            || !nmod_mat_equal(a->B, b->B) || !nmod_mat_equal(a->R, b->R))
        return 0;
    if (a->rank > 0 && (memcmp(a->bexp, b->bexp, a->rank * r * sizeof(slong))
                        || memcmp(a->bpos, b->bpos, a->rank * sizeof(slong))))
        return 0;
    if (a->nlm > 0 && (memcmp(a->lexp, b->lexp, a->nlm * r * sizeof(slong))
                       || memcmp(a->lpos, b->lpos, a->nlm * sizeof(slong))))
        return 0;
    return 1;
}

/*
    0 if res has the shape of an output of the iteration for any operators
    (commuting or not) for the order O, the dimension D and the modulus n,
    with R if relations: at most D basis monomials, in increasing order,
    their rows B (rank x D) of full rank, R (nlm x rank, or 0 x 0), the
    minimal monomials in increasing order and the minimal generators of
    the monomials outside the basis, which is a staircase (closed under
    division): _nmod_mat_mulmat_set_staircase on them gives the basis.
*/
static int
_mkt_check_shape(const nmod_mat_multi_krylov_t res,
        const _nmod_mat_multi_krylov_order_t O, slong D, ulong n, int relations)
{
    slong r = O->nvars, nb = res->rank, nl = res->nlm, t;
    int ret = 0;
    nmod_t mod;
    nmod_mat_t Bc;
    nmod_mat_mulmat_t Q;

    if (res->nvars != r || res->m != O->m || res->D != D || nb < 0 || nb > D
            || nl < 0 || nl > r * nb + O->m)
        return 1;
    if (res->B->r != nb || res->B->c != D || res->B->mod.n != n || res->R->mod.n != n)
        return 2;
    if (relations ? (res->R->r != nl || res->R->c != nb)
                  : (res->R->r != 0 || res->R->c != 0))
        return 3;
    for (t = 1; t < nb; t++)
        if (_nmod_mat_multi_krylov_order_cmp(O, res->bexp + (t - 1) * r, res->bpos[t - 1],
                    res->bexp + t * r, res->bpos[t]) >= 0)
            return 4;
    for (t = 1; t < nl; t++)
        if (_nmod_mat_multi_krylov_order_cmp(O, res->lexp + (t - 1) * r, res->lpos[t - 1],
                    res->lexp + t * r, res->lpos[t]) >= 0)
            return 5;

    nmod_mat_init_set(Bc, res->B);
    if (nb > 0 && nmod_mat_rank(Bc) != nb)
        ret = 6;
    nmod_mat_clear(Bc);

    nmod_init(&mod, n);
    nmod_mat_mulmat_init(Q);
    if (!ret && (_nmod_mat_mulmat_set_staircase(Q, res->lexp, res->lpos, nl, O, mod) != 1
                 || Q->D != nb
                 || (nb > 0 && (memcmp(Q->exp, res->bexp, nb * r * sizeof(slong))
                                || memcmp(Q->pos, res->bpos, nb * sizeof(slong))))))
        ret = 7;
    nmod_mat_mulmat_clear(Q);

    return ret;
}

/*
    The iteration on the operators ops (r = O->nvars, dimension D, modulus
    p) and F for the chunk sizes 1, 2, 3, 5, the default one and m + D + 5,
    with and without speculation: the kernel in both methods and the basis
    alone return the same value, 0 only if comm is zero, with speculation
    and a chunk size of at least 2, and exactly then if pattern is nonzero;
    res unchanged if 0 is returned; otherwise the same output for the
    three (R for the kernels only), with the shape of _mkt_check_shape.
    Adds the number of values 0 to nzero, and of values 1 if comm is zero
    to none. Returns 0 if these hold, otherwise a code, the chunk size
    being written in bad_chunk and the speculation in bad_spec.
*/
static int
_mkt_check_iter(slong * nzero, slong * none, slong * bad_chunk, int * bad_spec,
        const nmod_mat_t F, const _nmod_mat_krylov_op_struct * ops,
        const _nmod_mat_multi_krylov_order_t O, int comm, int pattern)
{
    slong m = F->r, D = F->c, chunks[6], ch, eff;
    ulong p = F->mod.n;
    int spec, c, s[3], ret = 0;
    nmod_mat_multi_krylov_t res[3], old;

    chunks[0] = 1;
    chunks[1] = 2;
    chunks[2] = 3;
    chunks[3] = 5;
    chunks[4] = 0;
    chunks[5] = m + D + 5;
    for (c = 0; c < 3; c++)
        nmod_mat_multi_krylov_init(res[c]);
    nmod_mat_multi_krylov_init(old);

    for (ch = 0; ch < 6 && !ret; ch++)
        for (spec = 0; spec < 2 && !ret; spec++)
        {
            eff = _nmod_mat_krylov_chunk(chunks[ch], m, D);
            *bad_chunk = chunks[ch];
            *bad_spec = spec;

            /* kernel LU, kernel TRACK, basis; res[c] holds the previous
               output, or is empty */
            for (c = 0; c < 3 && !ret; c++)
            {
                _mkt_set(old, res[c]);
                s[c] = _nmod_mat_multi_krylov_iter(res[c], F, ops, O, c < 2,
                        (c == 1) ? _NMOD_MAT_KRYLOV_KERNEL_TRACK : _NMOD_MAT_KRYLOV_KERNEL_LU,
                        chunks[ch], spec, NULL);
                if (s[c] == 0 && !_mkt_same(res[c], old))
                    ret = 1;
            }
            if (!ret && (s[0] != s[1] || s[0] != s[2] || (s[0] != 0 && s[0] != 1)))
                ret = 2;
            if (!ret && s[0] == 0 && (comm || !spec || eff < 2))
                ret = 3;
            if (!ret && pattern && s[0] != !(spec && eff >= 2))
                ret = 4;
            if (!ret && s[0] == 1 && (_mkt_cmp(res[0], res[1], 1) || _mkt_cmp(res[0], res[2], 0)))
                ret = 5;
            if (!ret && s[0] == 1 && (_mkt_check_shape(res[0], O, D, p, 1)
                                      || _mkt_check_shape(res[2], O, D, p, 0)))
                ret = 6;
            if (!ret)
            {
                *nzero += (s[0] == 0);
                *none += (s[0] == 1 && !comm);
            }
        }

    for (c = 0; c < 3; c++)
        nmod_mat_multi_krylov_clear(res[c]);
    nmod_mat_multi_krylov_clear(old);

    return ret;
}

/*
    Pattern of r >= 2 matrices D x D (D >= 5) which do not commute, and F
    (m x D), up to nonzero scalars: e_0 M_1 = e_1, e_1 M_1 = e_2,
    e_0 M_0 = e_3, e_2 M_0 = e_4, the other rows zero (and M_k = 0 for
    k >= 2), F = (e_0, 0, ..., 0). The row of X_0 X_1 is zero (from both
    divisors), and that of X_0 X_1^2 is e_4 from X_1^2, zero from X_0 X_1.
    For ORD_LEX (TOP or POT), with speculation and a chunk size of at least
    2, the chunks of eps_0 are [1], then [X_k] for k = r - 1, ..., 1 (the
    candidates X_k^2 being too deep, and the multiples of X_k, k >= 2, not
    ready), [X_1^2, X_1^3], [X_0], and [X_0 X_1, X_0 X_1^2]: X_0 X_1 is
    found dependent and X_0 X_1^2, computed from X_1^2 in the basis,
    independent, which is impossible for commuting matrices, so that the
    iteration returns 0; with a chunk size of 1 or without speculation, it
    returns 1. If conj is nonzero, the matrices are conjugated by a random
    invertible matrix P, and F replaced by F P (the rows are multiplied by
    P, which keeps which ones are independent).
*/
static void
_mkt_noncommuting_pattern(nmod_mat_struct * M, nmod_mat_t F, slong r, int conj,
        flint_rand_t st)
{
    slong D = F->c, k;
    ulong p = F->mod.n;

    for (k = 0; k < r; k++)
        nmod_mat_zero(M + k);
    nmod_mat_zero(F);
    nmod_mat_entry(M + 1, 0, 1) = 1 + n_randint(st, p - 1);
    nmod_mat_entry(M + 1, 1, 2) = 1 + n_randint(st, p - 1);
    nmod_mat_entry(M + 0, 0, 3) = 1 + n_randint(st, p - 1);
    nmod_mat_entry(M + 0, 2, 4) = 1 + n_randint(st, p - 1);
    nmod_mat_entry(F, 0, 0) = 1 + n_randint(st, p - 1);

    if (conj)
    {
        nmod_mat_t P, Pi, T, G;

        nmod_mat_init(P, D, D, p);
        nmod_mat_init(Pi, D, D, p);
        nmod_mat_init(T, D, D, p);
        nmod_mat_init(G, F->r, D, p);
        _mkt_rand_inv(P, Pi, st);
        for (k = 0; k < r; k++)
        {
            nmod_mat_mul(T, Pi, M + k);
            nmod_mat_mul(M + k, T, P);
        }
        nmod_mat_mul(G, F, P);
        nmod_mat_set(F, G);
        nmod_mat_clear(P);
        nmod_mat_clear(Pi);
        nmod_mat_clear(T);
        nmod_mat_clear(G);
    }
}

/*
    r matrices D x D and F (m x D) for the tests on matrices which may not
    commute: kind 0, random (a third of the time, about three quarters of
    the entries zero); kind 1, a family of _mkt_gen (sometimes degenerate)
    with one entry of one matrix changed; kind 2, the pattern above (r >= 2,
    D >= 5), conjugated half of the time; kind 3, a family of _mkt_gen
    (commuting).
*/
static void
_mkt_gen_noncommuting(nmod_mat_struct * M, nmod_mat_t F, int kind, slong r,
        flint_rand_t st)
{
    slong D = F->c, k, i, j;
    ulong p = F->mod.n;

    if (kind == 0)
    {
        int sparse = (n_randint(st, 3) == 0);

        _mkt_rand_mat(F, st);
        for (k = 0; k < r; k++)
            for (i = 0; i < D; i++)
                for (j = 0; j < D; j++)
                    nmod_mat_entry(M + k, i, j) = (sparse && n_randint(st, 4))
                                                  ? 0 : n_randint(st, p);
    }
    else if (kind == 2)
    {
        _mkt_noncommuting_pattern(M, F, r, n_randint(st, 2), st);
    }
    else
    {
        _mkt_gen(M, F, n_randint(st, MKT_NFAM), D, r, p, st);
        if (n_randint(st, 3) == 0)
            _mkt_degenerate(M, F, r, st);
        if (kind == 1 && D > 0)
        {
            k = n_randint(st, r);
            i = n_randint(st, D);
            j = n_randint(st, D);
            nmod_mat_entry(M + k, i, j) = nmod_add(nmod_mat_entry(M + k, i, j),
                    1 + n_randint(st, p - 1), F->mod);
        }
    }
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
