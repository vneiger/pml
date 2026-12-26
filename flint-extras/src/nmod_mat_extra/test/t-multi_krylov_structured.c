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
#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>
#include <flint/fmpz.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include "nmod_mat_extra/multi_krylov_impl.h"
#include "krylov_test_utils.h"

/*
    Tests of the multivariate Krylov kernels for structured matrices. They
    use the helpers of krylov_test_utils.h (_mkt_*: random primes,
    matrices and orders, the sort keys of the oracle, the comparison of two
    results and the structural certificate).
*/

/* ------------------------------------------------------------------ */
/* inputs                                                             */
/* ------------------------------------------------------------------ */

/* random points, columns of pts (r x D): uniform, on a small grid, taken
   in a small pool (repeated points), or with many zero coordinates */
static void
_mks_rand_points(nmod_mat_t pts, flint_rand_t st)
{
    slong r = pts->r, D = pts->c, i, j, k;
    ulong p = pts->mod.n;
    int kind = n_randint(st, 4);
    slong pool = 1 + n_randint(st, FLINT_MAX(D / 2, 1));

    for (j = 0; j < D; j++)
        for (k = 0; k < r; k++)
        {
            ulong x;
            if (kind == 1)
                x = n_randint(st, FLINT_MIN(p, 3));
            else if (kind == 3)
                x = n_randint(st, 3) ? 0 : n_randint(st, p);
            else
                x = n_randint(st, p);
            nmod_mat_entry(pts, k, j) = x;
        }

    if (kind == 2)
        for (j = pool; j < D; j++)
        {
            i = n_randint(st, pool);
            for (k = 0; k < r; k++)
                nmod_mat_entry(pts, k, j) = nmod_mat_entry(pts, k, i);
        }
}

/* index of e (r entries) among the t exponents of exps, or -1 */
static slong
_mks_find(const slong * exps, slong t, const slong * e, slong r)
{
    slong j;

    for (j = 0; j < t; j++)
        if (!memcmp(exps + j * r, e, r * sizeof(slong)))
            return j;

    return -1;
}

/*
    random staircase of t >= 1 exponents in r variables, in random order,
    written in exps (t r entries): grown from 0 by adding s + e_k whose
    divisors are all present, with k in a random subset of the variables
*/
static void
_mks_rand_staircase(slong * exps, slong t, slong r, flint_rand_t st)
{
    slong n = 1, k, l, j, tries;
    slong e[64];
    ulong vars = 0;

    while (vars == 0)
        vars = n_randint(st, UWORD(1) << r);

    memset(exps, 0, t * r * sizeof(slong));

    while (n < t)
    {
        int ok = 0;

        for (tries = 0; tries < 50 && !ok; tries++)
        {
            j = n_randint(st, n);
            k = n_randint(st, r);
            if (!((vars >> k) & 1))
                continue;
            memcpy(e, exps + j * r, r * sizeof(slong));
            e[k]++;
            if (_mks_find(exps, n, e, r) >= 0)
                continue;
            ok = 1;
            for (l = 0; l < r && ok; l++)
            {
                if (e[l] == 0)
                    continue;
                e[l]--;
                ok = (_mks_find(exps, n, e, r) >= 0);
                e[l]++;
            }
        }

        if (!ok)
        {
            /* X_k^(a+1) with X_k^a the largest power of X_k present */
            for (k = 0; !((vars >> k) & 1); k++)
                ;
            memset(e, 0, r * sizeof(slong));
            while (_mks_find(exps, n, e, r) >= 0)
                e[k]++;
        }

        memcpy(exps + n * r, e, r * sizeof(slong));
        n++;
    }

    /* random order */
    for (j = t - 1; j > 0; j--)
    {
        l = n_randint(st, j + 1);
        memcpy(e, exps + j * r, r * sizeof(slong));
        memcpy(exps + j * r, exps + l * r, r * sizeof(slong));
        memcpy(exps + l * r, e, r * sizeof(slong));
    }
}

/*
    dense matrices of the local operators: M_k is block diagonal, its block
    b being alpha_{b,k} I (pts == NULL: zero) plus ones at (j, j') with
    exponent(j') = exponent(j) + e_k (sizes == NULL: all one, exps ==
    NULL: all zero)
*/
static void
_mks_local_dense(nmod_mat_struct * M, slong r, const nmod_mat_struct * pts,
        const slong * exps, const slong * sizes, slong nblocks)
{
    slong k, b, o = 0, j, jj, l;

    for (k = 0; k < r; k++)
        nmod_mat_zero(M + k);

    for (b = 0; b < nblocks; b++)
    {
        slong t = (sizes == NULL) ? 1 : sizes[b];

        for (j = o; j < o + t; j++)
            for (k = 0; k < r; k++)
            {
                nmod_mat_entry(M + k, j, j) = (pts == NULL) ? 0 : nmod_mat_entry(pts, k, b);
                if (exps == NULL)
                    continue;
                for (jj = o; jj < o + t; jj++)
                {
                    int ok = 1;
                    for (l = 0; l < r && ok; l++)
                        ok = (exps[jj * r + l] == exps[j * r + l] + (l == k));
                    if (ok)
                        nmod_mat_entry(M + k, j, jj) = 1;
                }
            }

        o += t;
    }
}

/* random F (m x D), sometimes with a zero row or a row combination of two
   others */
static void
_mks_rand_F(nmod_mat_t F, flint_rand_t st)
{
    slong m = F->r, D = F->c, j;

    _mkt_rand_mat(F, st);
    if (m > 0 && n_randint(st, 4) == 0)
    {
        slong i = n_randint(st, m);
        for (j = 0; j < D; j++)
            nmod_mat_entry(F, i, j) = 0;
    }
    if (m > 2 && n_randint(st, 4) == 0)
    {
        ulong c1 = n_randint(st, F->mod.n), c2 = n_randint(st, F->mod.n);
        for (j = 0; j < D; j++)
            nmod_mat_entry(F, m - 1, j) = nmod_add(
                nmod_mul(c1, nmod_mat_entry(F, 0, j), F->mod),
                nmod_mul(c2, nmod_mat_entry(F, 1, j), F->mod), F->mod);
    }
}

/* ------------------------------------------------------------------ */
/* Buchberger-Moeller (Marinari-Moeller-Mora for multiplicities)      */
/* ------------------------------------------------------------------ */

/*
    value of the functional "coefficient of (X - alpha)^s" at X^e:
    prod_k binomial(e_k, s_k) alpha_k^(e_k - s_k) (alpha = column b of
    pts)
*/
static ulong
_mks_functional(const slong * e, const slong * s, const nmod_mat_t pts,
        slong b, slong r)
{
    slong k;
    ulong v = 1;
    fmpz_t c;

    fmpz_init(c);
    for (k = 0; k < r && v != 0; k++)
    {
        if (e[k] < s[k])
            v = 0;
        else
        {
            fmpz_bin_uiui(c, e[k], s[k]);
            v = nmod_mul(v, fmpz_fdiv_ui(c, pts->mod.n), pts->mod);
            v = nmod_mul(v, nmod_pow_ui(nmod_mat_entry(pts, k, b),
                                        e[k] - s[k], pts->mod), pts->mod);
        }
    }
    fmpz_clear(c);

    return v;
}

/*
    The reduced Groebner basis for ord of the ideal of the polynomials p
    with L_{b,s}(p) = 0 for all blocks b and s in S_b (exps, sizes as for
    the local operators), by the algorithm of Buchberger and Moeller as
    generalized by Marinari, Moeller and Mora: candidate monomials in
    increasing order (sort keys of the oracle of t-multi_krylov.c), the
    multiples of a leading monomial skipped, the vector of the values of
    the functionals at the candidate reduced by an echelon basis which
    tracks the coefficients on the normal set. res: normal set (bexp), its
    vectors (B), leading monomials (lexp) and R.
*/
static void
_mks_bm(nmod_mat_multi_krylov_t res, const nmod_mat_t pts, const slong * exps,
        const slong * sizes, slong nblocks, ordering_t ord)
{
    slong r = pts->r, D = 0, b, j, k, t, l, nc = 0, cal = 64, nn = 0, nl = 0;
    slong klen = r + 3, * cand, * key, * nexp, * lexp, * s, * blk, * e, * piv;
    nmod_t mod = pts->mod;
    ulong * ech, * coef, * v, * c, * rel, * bvec;

    for (b = 0; b < nblocks; b++)
        D += (sizes == NULL) ? 1 : sizes[b];

    s = flint_calloc(D * r + 1, sizeof(slong));
    if (exps != NULL)
        memcpy(s, exps, D * r * sizeof(slong));
    blk = flint_malloc((D + 1) * sizeof(slong));
    for (b = 0, j = 0; b < nblocks; b++)
        for (l = 0; l < ((sizes == NULL) ? 1 : sizes[b]); l++)
            blk[j++] = b;

    cand = flint_malloc(cal * r * sizeof(slong));
    /* zero: the keys of an order have a fixed length, at most klen */
    key = flint_calloc(2 * klen, sizeof(slong));
    nexp = flint_malloc((D * r + 1) * sizeof(slong));
    lexp = flint_malloc(((r * D + 1) * r + 1) * sizeof(slong));
    e = flint_malloc((r + 1) * sizeof(slong));
    piv = flint_malloc((D + 1) * sizeof(slong));
    ech = flint_calloc(D * D + 1, sizeof(ulong));
    coef = flint_calloc(D * D + 1, sizeof(ulong));
    bvec = flint_calloc(D * D + 1, sizeof(ulong));
    rel = flint_calloc((r * D + 1) * D + 1, sizeof(ulong));
    v = flint_malloc((D + 1) * sizeof(ulong));
    c = flint_malloc((D + 1) * sizeof(ulong));

    memset(cand, 0, r * sizeof(slong));
    nc = 1;

    while (nc > 0)
    {
        slong best = 0, a;
        int skip = 0;

        /* smallest candidate */
        for (a = 1; a < nc; a++)
        {
            _mkt_key(key, ord, MOD_ORD_TOP, NULL, r, cand + a * r, 0);
            _mkt_key(key + klen, ord, MOD_ORD_TOP, NULL, r, cand + best * r, 0);
            for (k = 0; k < klen && key[k] == key[klen + k]; k++)
                ;
            if (k < klen && key[k] < key[klen + k])
                best = a;
        }
        memcpy(e, cand + best * r, r * sizeof(slong));
        memmove(cand + best * r, cand + (best + 1) * r, (nc - best - 1) * r * sizeof(slong));
        nc--;

        /* already processed, or multiple of a leading monomial */
        if (_mks_find(nexp, nn, e, r) >= 0)
            continue;
        for (l = 0; l < nl && !skip; l++)
        {
            skip = 1;
            for (k = 0; k < r && skip; k++)
                skip = (lexp[l * r + k] <= e[k]);
        }
        if (skip)
            continue;

        for (j = 0; j < D; j++)
            v[j] = _mks_functional(e, s + j * r, pts, blk[j], r);

        _nmod_vec_zero(c, D);
        for (j = 0; j < nn; j++)
        {
            ulong x = v[piv[j]];
            if (x == 0)
                continue;
            for (t = 0; t < D; t++)
                v[t] = nmod_sub(v[t], nmod_mul(x, ech[j * D + t], mod), mod);
            for (t = 0; t < nn; t++)
                c[t] = nmod_add(c[t], nmod_mul(x, coef[j * D + t], mod), mod);
        }
        for (t = 0; t < D && v[t] == 0; t++)
            ;

        if (t == D)
        {
            /* e = sum_t c[t] (normal monomial t) on the functionals */
            memcpy(lexp + nl * r, e, r * sizeof(slong));
            _nmod_vec_set(rel + nl * D, c, nn);
            nl++;
        }
        else
        {
            ulong inv = nmod_inv(v[t], mod);

            for (j = 0; j < D; j++)
                bvec[nn * D + j] = _mks_functional(e, s + j * r, pts, blk[j], r);
            piv[nn] = t;
            for (j = 0; j < D; j++)
                ech[nn * D + j] = nmod_mul(v[j], inv, mod);
            for (j = 0; j < nn; j++)
                coef[nn * D + j] = nmod_mul(nmod_neg(c[j], mod), inv, mod);
            coef[nn * D + nn] = inv;
            memcpy(nexp + nn * r, e, r * sizeof(slong));
            nn++;

            for (k = 0; k < r; k++)
            {
                if (nc == cal)
                {
                    cal *= 2;
                    cand = flint_realloc(cand, cal * r * sizeof(slong));
                }
                memcpy(cand + nc * r, e, r * sizeof(slong));
                cand[nc * r + k]++;
                nc++;
            }
        }
    }

    _nmod_mat_multi_krylov_fit(res, mod.n, r, 1, D, nn, nl, 1);
    memcpy(res->bexp, nexp, nn * r * sizeof(slong));
    memcpy(res->lexp, lexp, nl * r * sizeof(slong));
    for (t = 0; t < nn; t++)
    {
        res->bpos[t] = 0;
        _nmod_vec_set(nmod_mat_entry_ptr(res->B, t, 0), bvec + t * D, D);
    }
    for (l = 0; l < nl; l++)
    {
        res->lpos[l] = 0;
        _nmod_vec_set(nmod_mat_entry_ptr(res->R, l, 0), rel + l * D, nn);
    }

    flint_free(s);
    flint_free(blk);
    flint_free(cand);
    flint_free(key);
    flint_free(nexp);
    flint_free(lexp);
    flint_free(e);
    flint_free(piv);
    flint_free(ech);
    flint_free(coef);
    flint_free(bvec);
    flint_free(rel);
    flint_free(v);
    flint_free(c);
}

/* ------------------------------------------------------------------ */
/* operators                                                          */
/* ------------------------------------------------------------------ */

/* apply_vec, the batch apply on windows (rows on 64 bytes, stride larger
   than D) and on a matrix with stride D, and get_dense, against the dense
   matrix Md of the operator; the degree of the minimal polynomial (a
   bound on it if mpbound is nonzero) */
static int
_mks_check_op(const _nmod_mat_krylov_op_struct * op, const nmod_mat_t Md,
        int mpbound, flint_rand_t st)
{
    slong D = Md->r, c = n_randint(st, 6), a;
    ulong p = Md->mod.n;
    int ret = 0;
    nmod_mat_t In, Out, Ref, W, Wraw, Wi, Wo, G;
    nmod_poly_t mp;

    if (op->D != D)
        return 1;

    nmod_mat_init(In, c, D, p);
    nmod_mat_init(Out, c, D, p);
    nmod_mat_init(Ref, c, D, p);
    _mkt_rand_mat(In, st);
    nmod_mat_mul(Ref, In, Md);

    for (a = 0; a < c && !ret; a++)
    {
        _nmod_mat_krylov_op_apply_vec(nmod_mat_entry_ptr(Out, a, 0),
                                      nmod_mat_entry_ptr(In, a, 0), op);
        if (!_nmod_vec_equal(nmod_mat_entry_ptr(Out, a, 0),
                             nmod_mat_entry_ptr(Ref, a, 0), D))
            ret = 2;
    }

    nmod_mat_zero(Out);
    _nmod_mat_krylov_op_apply(Out, In, op);
    if (!ret && !nmod_mat_equal(Out, Ref))
        ret = 3;

    _nmod_mat_krylov_work_init(W, Wraw, 2 * c, D, Md->mod);
    nmod_mat_window_init(Wi, W, 0, 0, c, D);
    nmod_mat_window_init(Wo, W, c, 0, 2 * c, D);
    nmod_mat_set(Wi, In);
    _nmod_mat_krylov_op_apply(Wo, Wi, op);
    if (!ret && !nmod_mat_equal(Wo, Ref))
        ret = 4;
    nmod_mat_window_clear(Wi);
    nmod_mat_window_clear(Wo);
    _nmod_mat_krylov_work_clear(W, Wraw);

    nmod_mat_init(G, D, D, p);
    _nmod_mat_krylov_op_get_dense(G, op);
    if (!ret && !nmod_mat_equal(G, Md))
        ret = 5;
    nmod_mat_clear(G);

    nmod_poly_init(mp, p);
    nmod_mat_minpoly(mp, Md);
    if (!ret && !(D == 0 && op->mpdeg == 0)
            && (mpbound ? nmod_poly_degree(mp) > op->mpdeg
                        : nmod_poly_degree(mp) != op->mpdeg))
        ret = 6;
    nmod_poly_clear(mp);

    nmod_mat_clear(In);
    nmod_mat_clear(Out);
    nmod_mat_clear(Ref);
    return ret;
}

TEST_FUNCTION_START(nmod_mat_multi_krylov_structured_operators, state)
{
    slong iter;

    /* local operators: random blocks, points and staircases */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), nb = n_randint(state, 6), b, k, D, c;
        ulong p = _mkt_prime(state);
        slong * sizes = flint_malloc((nb + 1) * sizeof(slong)), * exps;
        nmod_mat_t pts;
        nmod_mat_struct M[4];
        _nmod_mat_krylov_op_struct ops[4];

        D = 0;
        for (b = 0; b < nb; b++)
        {
            sizes[b] = 1 + n_randint(state, n_randint(state, 3) ? 6 : 24);
            D += sizes[b];
        }
        exps = flint_malloc((D * r + 1) * sizeof(slong));
        for (b = 0, c = 0; b < nb; c += sizes[b], b++)
            _mks_rand_staircase(exps + c * r, sizes[b], r, state);
        nmod_mat_init(pts, r, nb, p);
        _mks_rand_points(pts, state);
        if (n_randint(state, 4) == 0)
            nmod_mat_zero(pts);

        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        _mks_local_dense(M, r, pts, exps, sizes, nb);
        if (!_mkt_commute(M, r))
            TEST_FUNCTION_FAIL("local: dense matrices do not commute\n");

        if (_nmod_mat_multi_krylov_ops_init_local(ops, r, pts, exps, sizes, nb, pts->mod) != D)
            TEST_FUNCTION_FAIL("local: dimension\n");
        for (k = 0; k < r; k++)
            if ((c = _mks_check_op(ops + k, M + k, 0, state)))
                TEST_FUNCTION_FAIL("local operator (%wd), r %wd, D %wd, p %wu\n", c, r, D, p);
        for (k = 0; k < r; k++)
            _nmod_mat_krylov_op_clear(ops + k);

        /* points: sizes and exponents NULL; staircase: pts NULL */
        for (k = 0; k < r; k++)
        {
            nmod_mat_clear(M + k);
            nmod_mat_init(M + k, nb, nb, p);
        }
        _mks_local_dense(M, r, pts, NULL, NULL, nb);
        _nmod_mat_multi_krylov_ops_init_local(ops, r, pts, NULL, NULL, nb, pts->mod);
        for (k = 0; k < r; k++)
        {
            if ((c = _mks_check_op(ops + k, M + k, 0, state)))
                TEST_FUNCTION_FAIL("points operator (%wd)\n", c);
            _nmod_mat_krylov_op_clear(ops + k);
        }
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        if (nb > 0)
        {
            for (k = 0; k < r; k++)
                nmod_mat_init(M + k, sizes[0], sizes[0], p);
            _mks_local_dense(M, r, NULL, exps, sizes, 1);
            _nmod_mat_multi_krylov_ops_init_local(ops, r, NULL, exps, sizes, 1, pts->mod);
            for (k = 0; k < r; k++)
            {
                if ((c = _mks_check_op(ops + k, M + k, 0, state)))
                    TEST_FUNCTION_FAIL("staircase operator (%wd)\n", c);
                _nmod_mat_krylov_op_clear(ops + k);
                nmod_mat_clear(M + k);
            }
        }

        nmod_mat_clear(pts);
        flint_free(sizes);
        flint_free(exps);
    }

    TEST_FUNCTION_END(state);
}

/* ------------------------------------------------------------------ */
/* points                                                             */
/* ------------------------------------------------------------------ */

TEST_FUNCTION_START(nmod_mat_multi_krylov_points, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), D, m, k, j, c;
        ulong p = _mkt_prime(state);
        ordering_t ord;
        module_ordering_t mord;
        slong * shift;
        nmod_mat_t pts, F;
        nmod_mat_struct M[4];
        _nmod_mat_multi_krylov_order_t O;
        nmod_mat_multi_krylov_t ref, res;

        D = n_randint(state, (r == 1) ? 30 : 25);
        m = 1 + n_randint(state, 4);
        nmod_mat_init(pts, r, D, p);
        nmod_mat_init(F, m, D, p);
        _mks_rand_points(pts, state);
        _mks_rand_F(F, state);
        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        _mks_local_dense(M, r, pts, NULL, NULL, D);

        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res);

        /* against the dense matrices */
        nmod_mat_multi_krylov_kernel(ref, F, M, r, ord, mord, shift);
        nmod_mat_multi_krylov_kernel_points(res, F, pts, ord, mord, shift);
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("points: kernel against dense (%wd), r %wd D %wd m %wd p %wu\n",
                               c, r, D, m, p);
        if ((c = _mkt_verify(res, O, M, F)))
            TEST_FUNCTION_FAIL("points: certificate (%wd)\n", c);

        /* vanishing ideal: against Buchberger-Moeller and the dense
           matrices with F = (1, ..., 1) */
        nmod_mat_multi_krylov_ideal_points(res, pts, ord);
        _mks_bm(ref, pts, NULL, NULL, D, ord);
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("points: ideal against Buchberger-Moeller (%wd), r %wd D %wd p %wu\n",
                               c, r, D, p);
        {
            nmod_mat_t F1;
            nmod_mat_init(F1, 1, D, p);
            for (j = 0; j < D; j++)
                nmod_mat_entry(F1, 0, j) = 1;
            nmod_mat_multi_krylov_kernel(ref, F1, M, r, ord, MOD_ORD_TOP, NULL);
            if ((c = _mkt_cmp(res, ref, 1)))
                TEST_FUNCTION_FAIL("points: ideal against dense (%wd)\n", c);
            nmod_mat_clear(F1);
        }

        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res);
        _nmod_mat_multi_krylov_order_clear(O);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(pts);
        nmod_mat_clear(F);
        flint_free(shift);
    }

    TEST_FUNCTION_END(state);
}

/*
    Many variables (r as in nmod_mat_multi_krylov_many_variables), D <= 20
    points: the ideal and the kernel for random F and a random order, with
    their certificates for the dense diagonal matrices; for points whose
    coordinates vary only at s <= 3 variables idx[0] < ... < idx[s-1], the
    coordinate j being c_j at the others, also against Buchberger-Moeller
    (ideal) and the dense kernel (kernel) for the s varying coordinates,
    embedded by _mkt_embed.
*/
TEST_FUNCTION_START(nmod_mat_multi_krylov_points_many_variables, state)
{
    slong iter;

    for (iter = 0; iter < 30 * flint_test_multiplier(); iter++)
    {
        slong r = _mkt_many_nvars(state), s = 1 + n_randint(state, 3), D, m, i, j, k, t;
        slong idx[3], * sh = NULL, * shift = NULL;
        int redundant = n_randint(state, 2), c;
        ulong p = _mkt_prime(state);
        ulong * cst = flint_malloc(r * sizeof(ulong));
        ordering_t ord;
        module_ordering_t mord;
        nmod_mat_t pts, spts, F, F1;
        nmod_mat_struct Ms[3], * M = flint_malloc(r * sizeof(nmod_mat_struct));
        _nmod_mat_multi_krylov_order_t O, O1;
        nmod_mat_multi_krylov_t sref, ref, res;

        D = 1 + n_randint(state, 20);
        m = 1 + n_randint(state, 3);
        nmod_mat_init(pts, r, D, p);
        nmod_mat_init(spts, s, D, p);
        _mks_rand_points(pts, state);
        _mks_rand_points(spts, state);
        _mkt_rand_indices(idx, s, r, state);
        nmod_mat_init(F, m, D, p);
        _mks_rand_F(F, state);
        nmod_mat_init(F1, 1, D, p);
        for (j = 0; j < D; j++)
            nmod_mat_entry(F1, 0, j) = 1;

        if (redundant)
        {
            for (k = 0; k < r; k++)
            {
                cst[k] = n_randint(state, 4) ? n_randint(state, p) : 0;
                for (j = 0; j < D; j++)
                    nmod_mat_entry(pts, k, j) = cst[k];
            }
            for (t = 0; t < s; t++)
                for (j = 0; j < D; j++)
                    nmod_mat_entry(pts, idx[t], j) = nmod_mat_entry(spts, t, j);
            _mkt_rand_order(&ord, &mord, &sh, s, m, state);
            if (sh != NULL)
            {
                shift = flint_calloc(m * r, sizeof(slong));
                for (i = 0; i < m; i++)
                    for (t = 0; t < s; t++)
                        shift[i * r + idx[t]] = sh[i * s + t];
            }
        }
        else
            _mkt_rand_order(&ord, &mord, &shift, r, m, state);

        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        _mks_local_dense(M, r, pts, NULL, NULL, D);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);
        _nmod_mat_multi_krylov_order_init(O1, ord, r, 1, MOD_ORD_TOP, NULL);
        nmod_mat_multi_krylov_init(sref);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res);

        nmod_mat_multi_krylov_ideal_points(res, pts, ord);
        if ((c = _mkt_verify(res, O1, M, F1)))
            TEST_FUNCTION_FAIL("points, many variables: ideal, certificate (%d): r %wd "
                    "D %wd p %wu ord %d redundant %d\n", c, r, D, p, (int) ord, redundant);
        if (redundant)
        {
            _mks_bm(sref, spts, NULL, NULL, D, ord);
            _mkt_embed(ref, sref, idx, cst, O1);
            if ((c = _mkt_cmp(res, ref, 1)))
                TEST_FUNCTION_FAIL("points, many variables: ideal against "
                        "Buchberger-Moeller (%d): r %wd s %wd D %wd p %wu ord %d\n",
                        c, r, s, D, p, (int) ord);
        }

        nmod_mat_multi_krylov_kernel_points(res, F, pts, ord, mord, shift);
        if ((c = _mkt_verify(res, O, M, F)))
            TEST_FUNCTION_FAIL("points, many variables: kernel, certificate (%d): r %wd "
                    "D %wd m %wd p %wu ord %d mord %d redundant %d\n", c, r, D, m, p,
                    (int) ord, (int) mord, redundant);
        if (redundant)
        {
            for (t = 0; t < s; t++)
                nmod_mat_init(Ms + t, D, D, p);
            _mks_local_dense(Ms, s, spts, NULL, NULL, D);
            nmod_mat_multi_krylov_kernel(sref, F, Ms, s, ord, mord, sh);
            _mkt_embed(ref, sref, idx, cst, O);
            if ((c = _mkt_cmp(res, ref, 1)))
                TEST_FUNCTION_FAIL("points, many variables: kernel against %wd "
                        "variables (%d)\n", s, c);
            for (t = 0; t < s; t++)
                nmod_mat_clear(Ms + t);
        }

        nmod_mat_multi_krylov_clear(sref);
        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res);
        _nmod_mat_multi_krylov_order_clear(O);
        _nmod_mat_multi_krylov_order_clear(O1);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        flint_free(M);
        nmod_mat_clear(pts);
        nmod_mat_clear(spts);
        nmod_mat_clear(F);
        nmod_mat_clear(F1);
        flint_free(cst);
        flint_free(sh);
        flint_free(shift);
    }

    TEST_FUNCTION_END(state);
}

/* ------------------------------------------------------------------ */
/* staircases                                                         */
/* ------------------------------------------------------------------ */

static int
_mks_lex_cmp(const slong * a, const slong * b, slong r)
{
    slong k;

    for (k = 0; k < r; k++)
        if (a[k] != b[k])
            return (a[k] < b[k]) ? -1 : 1;

    return 0;
}

/* whether e is a multiple of one of the ngens rows of gens */
static int
_mks_in_ideal(const slong * e, const slong * gens, slong ngens, slong r)
{
    slong g, k;

    for (g = 0; g < ngens; g++)
    {
        for (k = 0; k < r && gens[g * r + k] <= e[k]; k++)
            ;
        if (k == r)
            return 1;
    }

    return 0;
}

/*
    0 if the n rows of exps are strictly increasing for LEX and are the
    staircase of the monomial ideal generated by gens: none in the ideal,
    0 present unless 1 is in the ideal, closed under division, and each
    s + e_k not in the list in the ideal (then a minimal element outside
    the list and outside the ideal cannot exist)
*/
static int
_mks_check_staircase(const slong * exps, slong n, const slong * gens,
        slong ngens, slong r)
{
    slong j, k, e[64];

    for (k = 0; k < r; k++)
        e[k] = 0;
    if (n == 0)
        return _mks_in_ideal(e, gens, ngens, r) ? 0 : 1;
    if (_mks_find(exps, n, e, r) < 0)
        return 2;

    for (j = 0; j < n; j++)
    {
        if (j > 0 && _mks_lex_cmp(exps + (j - 1) * r, exps + j * r, r) >= 0)
            return 3;
        if (_mks_in_ideal(exps + j * r, gens, ngens, r))
            return 4;
        for (k = 0; k < r; k++)
        {
            memcpy(e, exps + j * r, r * sizeof(slong));
            if (e[k] > 0)
            {
                e[k]--;
                if (_mks_find(exps, n, e, r) < 0)
                    return 5;
                e[k]++;
            }
            e[k]++;
            if (_mks_find(exps, n, e, r) < 0 && !_mks_in_ideal(e, gens, ngens, r))
                return 6;
        }
    }

    return 0;
}

/*
    0 if each element nu_j - sum_t R[j,t] b_t of the Groebner basis of res
    is a syzygy of the polynomials f_i = sum_l F[i,l] X^(s_l) modulo the
    monomial ideal of the staircase exps (s_l: row l), by products of
    polynomials on the staircase
*/
static int
_mks_check_hermite_pade(const nmod_mat_multi_krylov_t res, const nmod_mat_t F,
        const slong * exps)
{
    slong r = res->nvars, D = F->c, j, t, l, k, x, e[64];
    nmod_t mod = F->mod;
    ulong * h = flint_malloc((D + 1) * sizeof(ulong));
    int ret = 0;

    for (j = 0; j < res->nlm && !ret; j++)
    {
        _nmod_vec_zero(h, D);
        for (t = -1; t < res->rank; t++)
        {
            ulong c = (t < 0) ? 1 : nmod_neg(nmod_mat_entry(res->R, j, t), mod);
            const slong * a = (t < 0) ? res->lexp + j * r : res->bexp + t * r;
            slong i = (t < 0) ? res->lpos[j] : res->bpos[t];

            if (c == 0)
                continue;
            for (l = 0; l < D; l++)
            {
                ulong f = nmod_mat_entry(F, i, l);
                if (f == 0)
                    continue;
                for (k = 0; k < r; k++)
                    e[k] = a[k] + exps[l * r + k];
                x = _mks_find(exps, D, e, r);
                if (x >= 0)
                    h[x] = nmod_add(h[x], nmod_mul(c, f, mod), mod);
            }
        }
        if (!_nmod_vec_is_zero(h, D))
            ret = 1;
    }

    flint_free(h);
    return ret;
}

TEST_FUNCTION_START(nmod_mat_multi_krylov_staircase, state)
{
    slong iter;

    /* helpers */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), k, g, n, n2, ng, deg, c;
        slong dims[4], gens[4 * 40];
        slong * exps, * exps2;
        ulong bin;

        /* box, and the ideal of the powers X_k^dims[k] */
        n = 1;
        for (k = 0; k < r; k++)
        {
            dims[k] = n_randint(state, 5);
            n *= dims[k];
        }
        if (nmod_mat_multi_krylov_staircase_box(NULL, dims, r) != n)
            TEST_FUNCTION_FAIL("box: count\n");
        exps = flint_malloc((n * r + 1) * sizeof(slong));
        exps2 = flint_malloc((n * r + 1) * sizeof(slong));
        if (nmod_mat_multi_krylov_staircase_box(exps, dims, r) != n)
            TEST_FUNCTION_FAIL("box: count with the exponents\n");
        memset(gens, 0, r * r * sizeof(slong));
        for (k = 0; k < r; k++)
            gens[k * r + k] = dims[k];
        if ((c = _mks_check_staircase(exps, n, gens, r, r)))
            TEST_FUNCTION_FAIL("box: staircase (%wd)\n", c);
        if (nmod_mat_multi_krylov_staircase_gens(exps2, gens, r, r) != n
                || memcmp(exps, exps2, n * r * sizeof(slong)))
            TEST_FUNCTION_FAIL("box: against the ideal of the powers\n");
        flint_free(exps);
        flint_free(exps2);

        /* degree, and the ideal of the monomials of degree deg + 1 */
        deg = (slong) n_randint(state, 6) - 1;
        bin = 0;
        if (deg >= 0)
        {
            fmpz_t b;
            fmpz_init(b);
            fmpz_bin_uiui(b, deg + r, r);
            bin = fmpz_get_ui(b);
            fmpz_clear(b);
        }
        n = nmod_mat_multi_krylov_staircase_degree(NULL, deg, r);
        if (n != (slong) bin)
            TEST_FUNCTION_FAIL("degree: count\n");
        n2 = nmod_mat_multi_krylov_staircase_degree(NULL, deg + 1, r);
        exps = flint_malloc((n2 * r + 1) * sizeof(slong));
        exps2 = flint_malloc((n2 * r + 1) * sizeof(slong));
        nmod_mat_multi_krylov_staircase_degree(exps2, deg + 1, r);
        ng = 0;
        for (g = 0; g < n2; g++)
        {
            slong d = 0;
            for (k = 0; k < r; k++)
                d += exps2[g * r + k];
            if (d == deg + 1)
            {
                memcpy(exps2 + ng * r, exps2 + g * r, r * sizeof(slong));
                ng++;
            }
        }
        if (nmod_mat_multi_krylov_staircase_degree(exps, deg, r) != n)
            TEST_FUNCTION_FAIL("degree: count with the exponents\n");
        if ((c = _mks_check_staircase(exps, n, exps2, ng, r)))
            TEST_FUNCTION_FAIL("degree: staircase (%wd)\n", c);
        flint_free(exps);
        flint_free(exps2);

        /* random monomial ideal containing a power of each variable */
        ng = 0;
        for (k = 0; k < r; k++)
        {
            memset(gens + ng * r, 0, r * sizeof(slong));
            gens[ng * r + k] = 1 + n_randint(state, 4);
            ng++;
        }
        for (g = n_randint(state, 4); g > 0; g--)
        {
            for (k = 0; k < r; k++)
                gens[ng * r + k] = n_randint(state, 4);
            ng++;
        }
        /* random order of the generators */
        for (g = ng - 1; g > 0; g--)
        {
            slong h = n_randint(state, g + 1), tmp[4];
            memcpy(tmp, gens + g * r, r * sizeof(slong));
            memcpy(gens + g * r, gens + h * r, r * sizeof(slong));
            memcpy(gens + h * r, tmp, r * sizeof(slong));
        }
        n = nmod_mat_multi_krylov_staircase_gens(NULL, gens, ng, r);
        if (n < 0)
            TEST_FUNCTION_FAIL("ideal: zero-dimensional ideal found infinite\n");
        exps = flint_malloc((n * r + 1) * sizeof(slong));
        if (nmod_mat_multi_krylov_staircase_gens(exps, gens, ng, r) != n)
            TEST_FUNCTION_FAIL("ideal: count with the exponents\n");
        if ((c = _mks_check_staircase(exps, n, gens, ng, r)))
            TEST_FUNCTION_FAIL("ideal: staircase (%wd)\n", c);
        flint_free(exps);

        /* no power of X_0 (generators with X_0 and another variable, or
           without X_0): infinite */
        ng = 0;
        for (g = n_randint(state, 5); g > 0; g--)
        {
            for (k = 0; k < r; k++)
                gens[ng * r + k] = n_randint(state, 3);
            if (r > 1 && gens[ng * r] > 0)
                gens[ng * r + 1 + n_randint(state, r - 1)] += 1;
            if (r == 1)
                gens[ng * r] = 0;
            for (k = 0; k < r && gens[ng * r + k] == 0; k++)
                ;
            if (k < r)
                ng++;
        }
        if (nmod_mat_multi_krylov_staircase_gens(NULL, gens, ng, r) != -1)
            TEST_FUNCTION_FAIL("ideal: infinite staircase not detected\n");
    }

    /* kernels against the dense matrices */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), D, m, k, c, maxD;
        ulong p = _mkt_prime(state);
        /* 0: random, 1: box, 2: degree, 3: ideal, 4: {0}, 5: empty */
        int src = n_randint(state, 12);
        ordering_t ord;
        module_ordering_t mord;
        slong * shift, * exps = NULL;
        nmod_mat_t F;
        nmod_mat_struct M[4];
        _nmod_mat_multi_krylov_order_t O;
        nmod_mat_multi_krylov_t ref, res;

        src = (src < 5) ? 0 : (src < 11) ? 1 + (src - 5) / 2 : 4 + n_randint(state, 2);
        maxD = (r == 1) ? 30 : (r == 2) ? 25 : 20;
        D = -1;
        if (src == 1 || src == 2 || src == 3)
        {
            slong dims[4], gens[4 * 8], ng = 0, g;

            for (k = 0; k < r; k++)
                dims[k] = 1 + n_randint(state, 5);
            if (src == 1)
                D = nmod_mat_multi_krylov_staircase_box(NULL, dims, r);
            else if (src == 2)
                D = nmod_mat_multi_krylov_staircase_degree(NULL, dims[0], r);
            else
            {
                for (k = 0; k < r; k++)
                {
                    memset(gens + ng * r, 0, r * sizeof(slong));
                    gens[ng * r + k] = dims[k];
                    ng++;
                }
                for (g = n_randint(state, 4); g > 0; g--, ng++)
                    for (k = 0; k < r; k++)
                        gens[ng * r + k] = n_randint(state, 3);
                D = nmod_mat_multi_krylov_staircase_gens(NULL, gens, ng, r);
            }
            if (D > maxD)
                D = -1;
            else
            {
                exps = flint_malloc((D * r + 1) * sizeof(slong));
                if (src == 1)
                    nmod_mat_multi_krylov_staircase_box(exps, dims, r);
                else if (src == 2)
                    nmod_mat_multi_krylov_staircase_degree(exps, dims[0], r);
                else
                    nmod_mat_multi_krylov_staircase_gens(exps, gens, ng, r);
            }
        }
        if (D < 0)
        {
            /* random staircase in random order, or {0}, or empty */
            D = (src == 4) ? 1 : (src == 5) ? 0 : 1 + n_randint(state, maxD);
            exps = flint_malloc((D * r + 1) * sizeof(slong));
            if (D > 0)
                _mks_rand_staircase(exps, D, r, state);
        }

        m = 1 + n_randint(state, 4);
        nmod_mat_init(F, m, D, p);
        _mks_rand_F(F, state);
        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        _mks_local_dense(M, r, NULL, exps, &D, (D > 0) ? 1 : 0);

        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res);

        nmod_mat_multi_krylov_kernel(ref, F, M, r, ord, mord, shift);
        nmod_mat_multi_krylov_kernel_staircase(res, F, exps, r, ord, mord, shift);
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("staircase: kernel against dense (%wd), r %wd D %wd m %wd p %wu src %d\n",
                               c, r, D, m, p, src);
        if ((c = _mkt_verify(res, O, M, F)))
            TEST_FUNCTION_FAIL("staircase: certificate (%wd)\n", c);
        if (D <= 12 && _mks_check_hermite_pade(res, F, exps))
            TEST_FUNCTION_FAIL("staircase: not a syzygy of the truncated polynomials\n");

        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res);
        _nmod_mat_multi_krylov_order_clear(O);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(F);
        flint_free(shift);
        flint_free(exps);
    }

    TEST_FUNCTION_END(state);
}

/* ------------------------------------------------------------------ */
/* points with multiplicities                                         */
/* ------------------------------------------------------------------ */

/*
    For r = 1, the univariate Jordan functions are the reference; the
    random Jordan descriptions are those of the univariate tests
    (_rand_jordan, moved from t-krylov_basis.c to krylov_test_utils.h).
*/
TEST_FUNCTION_START(nmod_mat_multi_krylov_jordan, state)
{
    slong iter;

    /* random blocks */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), nb, D, m, k, b, c, j, o, maxD;
        ulong p = _mkt_prime(state);
        ordering_t ord;
        module_ordering_t mord;
        slong * shift, * sizes, * exps;
        nmod_mat_t pts, F, F1;
        nmod_mat_struct M[4];
        _nmod_mat_multi_krylov_order_t O;
        nmod_mat_multi_krylov_t ref, res;

        maxD = (r == 1) ? 30 : (r == 2) ? 25 : 20;
        nb = n_randint(state, 7);
        sizes = flint_malloc((nb + 1) * sizeof(slong));
        D = 0;
        for (b = 0; b < nb; b++)
        {
            sizes[b] = 1 + n_randint(state, n_randint(state, 3) ? 4 : 12);
            if (D + sizes[b] > maxD)
                break;
            D += sizes[b];
        }
        nb = b;
        exps = flint_malloc((D * r + 1) * sizeof(slong));
        for (b = 0, o = 0; b < nb; o += sizes[b], b++)
            _mks_rand_staircase(exps + o * r, sizes[b], r, state);
        nmod_mat_init(pts, r, nb, p);
        _mks_rand_points(pts, state);

        m = 1 + n_randint(state, 4);
        nmod_mat_init(F, m, D, p);
        _mks_rand_F(F, state);
        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        _mks_local_dense(M, r, pts, exps, sizes, nb);

        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res);

        nmod_mat_multi_krylov_kernel(ref, F, M, r, ord, mord, shift);
        nmod_mat_multi_krylov_kernel_jordan(res, F, pts, exps, sizes, ord, mord, shift);
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("jordan: kernel against dense (%wd), r %wd D %wd nb %wd m %wd p %wu\n",
                               c, r, D, nb, m, p);
        if ((c = _mkt_verify(res, O, M, F)))
            TEST_FUNCTION_FAIL("jordan: certificate (%wd)\n", c);

        /* vanishing ideal with multiplicities: against Marinari-Moeller-Mora
           and the dense matrices */
        nmod_mat_multi_krylov_ideal_jordan(res, pts, exps, sizes, ord);
        _mks_bm(ref, pts, exps, sizes, nb, ord);
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("jordan: ideal against Marinari-Moeller-Mora (%wd), r %wd D %wd nb %wd p %wu\n",
                               c, r, D, nb, p);
        nmod_mat_init(F1, 1, D, p);
        for (j = 0; j < D; j++)
        {
            for (k = 0; k < r && exps[j * r + k] == 0; k++)
                ;
            nmod_mat_entry(F1, 0, j) = (k == r);
        }
        nmod_mat_multi_krylov_kernel(ref, F1, M, r, ord, MOD_ORD_TOP, NULL);
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("jordan: ideal against dense (%wd)\n", c);
        nmod_mat_clear(F1);

        /* sizes NULL: the points; one block at 0: the staircase */
        if (nb > 0)
        {
            nmod_mat_t Fp, P0;

            nmod_mat_init(Fp, m, nb, p);
            _mks_rand_F(Fp, state);
            nmod_mat_multi_krylov_kernel_jordan(res, Fp, pts, NULL, NULL, ord, mord, shift);
            nmod_mat_multi_krylov_kernel_points(ref, Fp, pts, ord, mord, shift);
            if ((c = _mkt_cmp(res, ref, 1)))
                TEST_FUNCTION_FAIL("jordan: sizes NULL against points (%wd)\n", c);
            nmod_mat_clear(Fp);

            nmod_mat_init(Fp, m, sizes[0], p);
            nmod_mat_init(P0, r, 1, p);
            _mks_rand_F(Fp, state);
            nmod_mat_multi_krylov_kernel_jordan(res, Fp, P0, exps, sizes, ord, mord, shift);
            nmod_mat_multi_krylov_kernel_staircase(ref, Fp, exps, r, ord, mord, shift);
            if ((c = _mkt_cmp(res, ref, 1)))
                TEST_FUNCTION_FAIL("jordan: one block at 0 against staircase (%wd)\n", c);
            nmod_mat_clear(Fp);
            nmod_mat_clear(P0);
        }

        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res);
        _nmod_mat_multi_krylov_order_clear(O);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(pts);
        nmod_mat_clear(F);
        flint_free(shift);
        flint_free(sizes);
        flint_free(exps);
    }

    /* r = 1: against the univariate Jordan functions, and the local
       operator in the univariate algorithms against the Jordan operator */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong D = n_randint(state, 60), m = 1 + n_randint(state, 4), nb, b, l, o, i, j, t, rk, r1, r2;
        ulong p = _mkt_prime(state);
        module_ordering_t mord = n_randint(state, 2) ? MOD_ORD_POT : MOD_ORD_TOP;
        ulong * eig = flint_malloc((D + 1) * sizeof(ulong));
        slong * sizes = flint_malloc((D + 1) * sizeof(slong));
        slong * exps = flint_malloc((D + 1) * sizeof(slong));
        slong * shift = flint_malloc(m * sizeof(slong)), * ush = flint_malloc(m * sizeof(slong));
        slong * rows = flint_malloc((D + 1) * sizeof(slong)), * rexp = flint_malloc((D + 1) * sizeof(slong));
        slong * rows2 = flint_malloc((D + 1) * sizeof(slong)), * rexp2 = flint_malloc((D + 1) * sizeof(slong));
        slong * deltas = flint_malloc(m * sizeof(slong)), * deltas2 = flint_malloc(m * sizeof(slong));
        int ok1, ok2, method = n_randint(state, 3);
        nmod_mat_t pts, F, R, R2, B;
        nmod_mat_multi_krylov_t res;
        _nmod_mat_krylov_op_t opj, opl;

        nb = _rand_jordan(eig, sizes, D, n_randint(state, 3), state, p);
        nmod_mat_init(pts, 1, nb, p);
        for (b = 0; b < nb; b++)
            nmod_mat_entry(pts, 0, b) = eig[b];
        for (b = 0, o = 0; b < nb; o += sizes[b], b++)
            for (l = 0; l < sizes[b]; l++)
                exps[o + l] = l;
        nmod_mat_init(F, m, D, p);
        _mks_rand_F(F, state);
        nmod_mat_init(R, m, D, p);
        nmod_mat_init(R2, m, D, p);
        nmod_mat_init(B, D, D, p);
        for (i = 0; i < m; i++)
        {
            shift[i] = n_randint(state, 4) ? n_randint(state, D + 2) : 0;
            ush[i] = (mord == MOD_ORD_POT) ? i * (D + 1) : shift[i];
        }

        nmod_mat_multi_krylov_init(res);
        nmod_mat_multi_krylov_kernel_jordan(res, F, pts, exps, sizes,
                n_randint(state, 2) ? ORD_LEX : ORD_DEGREVLEX, mord,
                (mord == MOD_ORD_POT) ? NULL : shift);
        rk = nmod_mat_krylov_kernel_jordan(R, rows, rexp, deltas, F, eig, sizes, nb, ush, NULL);

        if (rk != res->rank || res->nlm != m)
            TEST_FUNCTION_FAIL("jordan, r = 1: rank or number of minimal monomials\n");
        for (t = 0; t < rk; t++)
            if (res->bpos[t] != rows[t] || res->bexp[t] != rexp[t])
                TEST_FUNCTION_FAIL("jordan, r = 1: profile\n");
        for (j = 0; j < m; j++)
        {
            i = res->lpos[j];
            if (res->lexp[j] != deltas[i])
                TEST_FUNCTION_FAIL("jordan, r = 1: minimal degrees\n");
            for (t = 0; t < rk; t++)
                if (nmod_mat_entry(res->R, j, t) != nmod_mat_entry(R, i, t))
                    TEST_FUNCTION_FAIL("jordan, r = 1: relations\n");
        }
        if (nmod_mat_krylov_basis_jordan(B, rows, rexp, F, eig, sizes, nb, ush, NULL) != rk)
            TEST_FUNCTION_FAIL("jordan, r = 1: basis rank\n");
        for (t = 0; t < rk; t++)
            if (!_nmod_vec_equal(nmod_mat_entry_ptr(B, t, 0), nmod_mat_entry_ptr(res->B, t, 0), D))
                TEST_FUNCTION_FAIL("jordan, r = 1: basis rows\n");

        /* univariate algorithms on the local operator */
        _nmod_mat_krylov_op_init_jordan(opj, eig, sizes, nb, F->mod);
        _nmod_mat_multi_krylov_ops_init_local(opl, 1, pts, exps, sizes, nb, F->mod);
        if (opl->mpdeg != opj->mpdeg)
            TEST_FUNCTION_FAIL("jordan, r = 1: degree of the minimal polynomial\n");
        r1 = _nmod_mat_krylov_kernel(R, rows, rexp, deltas, F, opj, ush, NULL,
                n_randint(state, 2) ? 0 : 1 + n_randint(state, 8), method);
        r2 = _nmod_mat_krylov_kernel(R2, rows2, rexp2, deltas2, F, opl, ush, NULL,
                n_randint(state, 2) ? 0 : 1 + n_randint(state, 8), method);
        if (r1 != r2 || memcmp(rows, rows2, r1 * sizeof(slong))
                || memcmp(rexp, rexp2, r1 * sizeof(slong))
                || memcmp(deltas, deltas2, m * sizeof(slong)))
            TEST_FUNCTION_FAIL("jordan, r = 1: univariate kernel, local operator\n");
        for (i = 0; i < m; i++)
            if (!_nmod_vec_equal(nmod_mat_entry_ptr(R, i, 0), nmod_mat_entry_ptr(R2, i, 0), r1))
                TEST_FUNCTION_FAIL("jordan, r = 1: univariate relations, local operator\n");
        r1 = _nmod_mat_krylov_basis_doubling(B, rows, rexp, NULL, &ok1, F, opj, ush, NULL);
        r2 = _nmod_mat_krylov_basis_doubling(B, rows2, rexp2, NULL, &ok2, F, opl, ush, NULL);
        if (r1 != r2 || ok1 != ok2 || memcmp(rows, rows2, r1 * sizeof(slong))
                || memcmp(rexp, rexp2, r1 * sizeof(slong)))
            TEST_FUNCTION_FAIL("jordan, r = 1: doubling, local operator\n");

        /* with degree bounds, valid or not: same kernel (or -1 for both),
           same basis, deltas and flag */
        {
            slong * deg = flint_malloc(m * sizeof(slong));
            slong ch = n_randint(state, 2) ? 0 : 1 + n_randint(state, 8);
            nmod_mat_t B2;

            for (i = 0; i < m; i++)
                deg[i] = n_randint(state, D + 3);
            r1 = _nmod_mat_krylov_kernel(R, rows, rexp, deltas, F, opj, ush, deg, ch, method);
            r2 = _nmod_mat_krylov_kernel(R2, rows2, rexp2, deltas2, F, opl, ush, deg, ch, method);
            if (r1 != r2 || (r1 >= 0 && (memcmp(rows, rows2, r1 * sizeof(slong))
                    || memcmp(rexp, rexp2, r1 * sizeof(slong))
                    || memcmp(deltas, deltas2, m * sizeof(slong)))))
                TEST_FUNCTION_FAIL("jordan, r = 1: univariate kernel with degree bounds\n");
            nmod_mat_init(B2, D, D, p);
            r1 = _nmod_mat_krylov_basis_iter(B, rows, rexp, deltas, NULL, NULL, NULL, &ok1,
                                             F, opj, ush, deg, ch);
            r2 = _nmod_mat_krylov_basis_iter(B2, rows2, rexp2, deltas2, NULL, NULL, NULL, &ok2,
                                             F, opl, ush, deg, ch);
            if (r1 != r2 || ok1 != ok2 || memcmp(rows, rows2, r1 * sizeof(slong))
                    || memcmp(rexp, rexp2, r1 * sizeof(slong))
                    || memcmp(deltas, deltas2, m * sizeof(slong)))
                TEST_FUNCTION_FAIL("jordan, r = 1: univariate basis with degree bounds\n");
            for (t = 0; t < r1; t++)
                if (!_nmod_vec_equal(nmod_mat_entry_ptr(B, t, 0), nmod_mat_entry_ptr(B2, t, 0), D))
                    TEST_FUNCTION_FAIL("jordan, r = 1: univariate basis rows\n");
            nmod_mat_clear(B2);
            flint_free(deg);
        }

        _nmod_mat_krylov_op_clear(opj);
        _nmod_mat_krylov_op_clear(opl);

        nmod_mat_multi_krylov_clear(res);
        nmod_mat_clear(pts);
        nmod_mat_clear(F);
        nmod_mat_clear(R);
        nmod_mat_clear(R2);
        nmod_mat_clear(B);
        flint_free(eig);
        flint_free(sizes);
        flint_free(exps);
        flint_free(shift);
        flint_free(ush);
        flint_free(rows);
        flint_free(rexp);
        flint_free(rows2);
        flint_free(rexp2);
        flint_free(deltas);
        flint_free(deltas2);
    }

    TEST_FUNCTION_END(state);
}

/* ------------------------------------------------------------------ */
/* Kronecker products                                                 */
/* ------------------------------------------------------------------ */

/* M = I_d (x) N: M[a d + b, a d + c] = N[b, c] */
static void
_mks_kron_dense(nmod_mat_t M, const nmod_mat_t N)
{
    slong d = N->r, a, b, c;

    nmod_mat_zero(M);
    for (a = 0; a < d; a++)
        for (b = 0; b < d; b++)
            for (c = 0; c < d; c++)
                nmod_mat_entry(M, a * d + b, a * d + c) = nmod_mat_entry(N, b, c);
}

/* P = N_0^e_0 ... N_{r-1}^e_{r-1} */
static void
_mks_mat_monomial(nmod_mat_t P, const nmod_mat_struct * N, const slong * e, slong r)
{
    slong k;
    nmod_mat_t Q, T;

    nmod_mat_init(Q, P->r, P->c, P->mod.n);
    nmod_mat_init(T, P->r, P->c, P->mod.n);
    nmod_mat_one(P);
    for (k = 0; k < r; k++)
    {
        nmod_mat_pow(Q, N + k, e[k]);
        nmod_mat_mul(T, P, Q);
        nmod_mat_swap(T, P);
    }
    nmod_mat_clear(Q);
    nmod_mat_clear(T);
}

TEST_FUNCTION_START(nmod_mat_multi_krylov_kronecker, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), d, D, m, k, c, j, t, a;
        ulong p = _mkt_prime(state);
        int fam = n_randint(state, MKT_NFAM);
        ordering_t ord;
        module_ordering_t mord;
        slong * shift;
        nmod_mat_t F, F1, P, S, T;
        nmod_mat_struct N[4], M[4];
        _nmod_mat_krylov_op_struct ops[4];
        _nmod_mat_multi_krylov_order_t O;
        nmod_mat_multi_krylov_t ref, res;

        d = n_randint(state, (r <= 2) ? 7 : 6);
        if (n_randint(state, 10) == 0)
            d = 1;
        D = d * d;
        m = 1 + n_randint(state, 4);

        /* commuting N_k: the families of t-multi_krylov.c, sometimes with
           some N_k = 0 or I */
        for (k = 0; k < r; k++)
            nmod_mat_init(N + k, d, d, p);
        nmod_mat_init(F, 1, d, p);
        _mkt_gen(N, F, fam, d, r, p, state);
        nmod_mat_clear(F);
        if (n_randint(state, 4) == 0)
            nmod_mat_zero(N + n_randint(state, r));
        if (n_randint(state, 4) == 0)
            nmod_mat_one(N + n_randint(state, r));
        if (!_mkt_commute(N, r))
            TEST_FUNCTION_FAIL("kronecker: generated matrices do not commute\n");

        for (k = 0; k < r; k++)
        {
            nmod_mat_init(M + k, D, D, p);
            _mks_kron_dense(M + k, N + k);
            _nmod_mat_krylov_op_init_kronecker(ops + k, N + k);
            c = 0;
            if (ops[k].mpdeg != d || (c = _mks_check_op(ops + k, M + k, 1, state)))
                TEST_FUNCTION_FAIL("kronecker operator (%wd), d %wd p %wu\n", c, d, p);
        }

        nmod_mat_init(F, m, D, p);
        _mks_rand_F(F, state);
        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res);

        nmod_mat_multi_krylov_kernel(ref, F, M, r, ord, mord, shift);
        nmod_mat_multi_krylov_kernel_kronecker(res, F, N, r, ord, mord, shift);
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("kronecker: kernel against dense (%wd), r %wd d %wd m %wd fam %d p %wu\n",
                               c, r, d, m, fam, p);
        if ((c = _mkt_verify(res, O, M, F)))
            TEST_FUNCTION_FAIL("kronecker: certificate (%wd)\n", c);

        /* ideal of the relations: against the dense matrices with F =
           vec(I_d); B holds the N^b, and p(N) = 0 for the Groebner basis */
        nmod_mat_multi_krylov_ideal_kronecker(res, N, r, ord);
        nmod_mat_init(F1, 1, D, p);
        for (a = 0; a < d; a++)
            nmod_mat_entry(F1, 0, a * d + a) = 1;
        nmod_mat_multi_krylov_kernel(ref, F1, M, r, ord, MOD_ORD_TOP, NULL);
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("kronecker: ideal against dense (%wd)\n", c);
        nmod_mat_clear(F1);

        nmod_mat_init(P, d, d, p);
        nmod_mat_init(S, d, d, p);
        nmod_mat_init(T, d, d, p);
        for (t = 0; t < res->rank; t++)
        {
            _mks_mat_monomial(P, N, res->bexp + t * r, r);
            for (a = 0; a < d; a++)
                if (!_nmod_vec_equal(nmod_mat_entry_ptr(P, a, 0),
                                     nmod_mat_entry_ptr(res->B, t, a * d), d))
                    TEST_FUNCTION_FAIL("kronecker: basis rows are not the N^b\n");
        }
        for (j = 0; j < res->nlm; j++)
        {
            _mks_mat_monomial(S, N, res->lexp + j * r, r);
            for (t = 0; t < res->rank; t++)
            {
                _mks_mat_monomial(P, N, res->bexp + t * r, r);
                nmod_mat_scalar_mul(T, P, nmod_mat_entry(res->R, j, t));
                nmod_mat_sub(S, S, T);
            }
            if (!nmod_mat_is_zero(S))
                TEST_FUNCTION_FAIL("kronecker: p(N) != 0 for an element of the Groebner basis\n");
        }
        nmod_mat_clear(P);
        nmod_mat_clear(S);
        nmod_mat_clear(T);

        /* r = 1: the univariate algorithms, Kronecker against dense */
        if (r == 1)
        {
            slong * rows = flint_malloc((D + 1) * sizeof(slong)), * ex = flint_malloc((D + 1) * sizeof(slong));
            slong * rows2 = flint_malloc((D + 1) * sizeof(slong)), * ex2 = flint_malloc((D + 1) * sizeof(slong));
            slong * del = flint_malloc(m * sizeof(slong)), * del2 = flint_malloc(m * sizeof(slong));
            slong * ush = flint_malloc(m * sizeof(slong)), r1, r2, i;
            int method = n_randint(state, 3), ok1, ok2;
            nmod_mat_t R1, R2, B;
            _nmod_mat_krylov_op_t opd;

            for (i = 0; i < m; i++)
                ush[i] = n_randint(state, D + 2);
            nmod_mat_init(R1, m, D, p);
            nmod_mat_init(R2, m, D, p);
            nmod_mat_init(B, D, D, p);
            _nmod_mat_krylov_op_init_dense(opd, M);
            r1 = _nmod_mat_krylov_kernel(R1, rows, ex, del, F, opd, ush, NULL,
                    n_randint(state, 2) ? 0 : 1 + n_randint(state, 8), method);
            r2 = _nmod_mat_krylov_kernel(R2, rows2, ex2, del2, F, ops, ush, NULL,
                    n_randint(state, 2) ? 0 : 1 + n_randint(state, 8), method);
            if (r1 != r2 || memcmp(rows, rows2, r1 * sizeof(slong))
                    || memcmp(ex, ex2, r1 * sizeof(slong))
                    || memcmp(del, del2, m * sizeof(slong)))
                TEST_FUNCTION_FAIL("kronecker, r = 1: univariate kernel\n");
            for (i = 0; i < m; i++)
                if (!_nmod_vec_equal(nmod_mat_entry_ptr(R1, i, 0), nmod_mat_entry_ptr(R2, i, 0), r1))
                    TEST_FUNCTION_FAIL("kronecker, r = 1: univariate relations\n");
            r1 = _nmod_mat_krylov_basis_doubling(B, rows, ex, NULL, &ok1, F, opd, ush, NULL);
            r2 = _nmod_mat_krylov_basis_doubling(B, rows2, ex2, NULL, &ok2, F, ops, ush, NULL);
            if (r1 != r2 || ok1 != ok2 || memcmp(rows, rows2, r1 * sizeof(slong))
                    || memcmp(ex, ex2, r1 * sizeof(slong)))
                TEST_FUNCTION_FAIL("kronecker, r = 1: doubling\n");
            _nmod_mat_krylov_op_clear(opd);
            nmod_mat_clear(R1);
            nmod_mat_clear(R2);
            nmod_mat_clear(B);
            flint_free(rows);
            flint_free(ex);
            flint_free(rows2);
            flint_free(ex2);
            flint_free(del);
            flint_free(del2);
            flint_free(ush);
        }

        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res);
        _nmod_mat_multi_krylov_order_clear(O);
        for (k = 0; k < r; k++)
        {
            _nmod_mat_krylov_op_clear(ops + k);
            nmod_mat_clear(M + k);
            nmod_mat_clear(N + k);
        }
        nmod_mat_clear(F);
        flint_free(shift);
    }

    TEST_FUNCTION_END(state);
}

/* ------------------------------------------------------------------ */
/* medium sizes, blocked algorithm with explicit chunks               */
/* ------------------------------------------------------------------ */

/*
    Each kind at D about 50 to 250 against the same matrices given dense;
    the blocked algorithm called directly with small or large chunks, both
    elimination methods, speculation on and off, kernel and basis only
    (several batches per product at the full rank, and products of one
    row and of several rows by the operators)
*/
TEST_FUNCTION_START(nmod_mat_multi_krylov_structured_medium, state)
{
    slong iter;

    for (iter = 0; iter < 8 * flint_test_multiplier(); iter++)
    {
        int kind = iter % 4, v;
        slong r = 1 + n_randint(state, 3), m = 1 + n_randint(state, 3);
        slong D = 0, nb = 0, k, b, o, c, d = 0;
        ulong p = n_randint(state, 2) ? n_randprime(state, 30, 1) : n_randprime(state, 60, 1);
        slong * sizes = NULL, * exps = NULL, * shift;
        ordering_t ord;
        module_ordering_t mord;
        nmod_mat_t pts, F;
        nmod_mat_struct M[3], N[3];
        _nmod_mat_krylov_op_struct opd[3], ops[3];
        _nmod_mat_multi_krylov_order_t O;
        nmod_mat_multi_krylov_t ref, res;

        nmod_mat_init(pts, r, 0, p);
        if (kind == 0)
        {
            /* points */
            nb = D = 50 + n_randint(state, 200);
            nmod_mat_clear(pts);
            nmod_mat_init(pts, r, nb, p);
            if (n_randint(state, 4))
                _mkt_rand_mat(pts, state);
            else
                _mks_rand_points(pts, state);
        }
        else if (kind == 1 || kind == 2)
        {
            /* one block at 0 (staircase), or several blocks */
            slong target = 50 + n_randint(state, 150);
            sizes = flint_malloc((target + 1) * sizeof(slong));
            while (D < target)
            {
                sizes[nb] = (kind == 1) ? target
                            : 1 + n_randint(state, FLINT_MIN(30, target - D));
                D += sizes[nb++];
            }
            exps = flint_malloc((D * r + 1) * sizeof(slong));
            for (b = 0, o = 0; b < nb; o += sizes[b], b++)
                _mks_rand_staircase(exps + o * r, sizes[b], r, state);
            nmod_mat_clear(pts);
            nmod_mat_init(pts, r, nb, p);
            if (kind == 2 && n_randint(state, 4))
                _mkt_rand_mat(pts, state);
            else if (kind == 2)
                _mks_rand_points(pts, state);
        }
        else
        {
            nmod_mat_t Ft;
            d = 8 + n_randint(state, 7);
            D = d * d;
            for (k = 0; k < r; k++)
                nmod_mat_init(N + k, d, d, p);
            nmod_mat_init(Ft, 1, d, p);
            _mkt_gen(N, Ft, n_randint(state, MKT_NFAM), d, r, p, state);
            nmod_mat_clear(Ft);
        }

        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        if (kind == 3)
            for (k = 0; k < r; k++)
            {
                _mks_kron_dense(M + k, N + k);
                _nmod_mat_krylov_op_init_kronecker(ops + k, N + k);
            }
        else
        {
            _mks_local_dense(M, r, pts, exps, sizes, nb);
            _nmod_mat_multi_krylov_ops_init_local(ops, r, pts, exps, sizes, nb, pts->mod);
        }
        for (k = 0; k < r; k++)
            _nmod_mat_krylov_op_init_dense(opd + k, M + k);

        nmod_mat_init(F, m, D, p);
        _mkt_rand_mat(F, state);
        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res);

        _nmod_mat_multi_krylov_iter(ref, F, opd, O, 1, _NMOD_MAT_KRYLOV_KERNEL_LU, 0, 1, NULL);
        if ((c = _mkt_verify(ref, O, M, F)))
            TEST_FUNCTION_FAIL("medium: certificate (%wd)\n", c);

        for (v = 0; v < 3; v++)
        {
            slong chunk = (v == 0) ? 1 + n_randint(state, 8) : (v == 1) ? 0 : 32;
            int method = n_randint(state, 2) ? _NMOD_MAT_KRYLOV_KERNEL_LU
                                             : _NMOD_MAT_KRYLOV_KERNEL_TRACK;
            int spec = n_randint(state, 2);

            _nmod_mat_multi_krylov_iter(res, F, ops, O, 1, method, chunk, spec, NULL);
            if ((c = _mkt_cmp(res, ref, 1)))
                TEST_FUNCTION_FAIL("medium: kind %d against dense (%wd), r %wd D %wd m %wd "
                                   "chunk %wd method %d spec %d\n",
                                   kind, c, r, D, m, chunk, method, spec);
            _nmod_mat_multi_krylov_iter(res, F, ops, O, 0, method, chunk, spec, NULL);
            if ((c = _mkt_cmp(res, ref, 0)))
                TEST_FUNCTION_FAIL("medium: kind %d, basis only (%wd)\n", kind, c);
        }

        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res);
        _nmod_mat_multi_krylov_order_clear(O);
        for (k = 0; k < r; k++)
        {
            _nmod_mat_krylov_op_clear(ops + k);
            _nmod_mat_krylov_op_clear(opd + k);
            nmod_mat_clear(M + k);
            if (kind == 3)
                nmod_mat_clear(N + k);
        }
        nmod_mat_clear(pts);
        nmod_mat_clear(F);
        flint_free(shift);
        flint_free(sizes);
        flint_free(exps);
    }

    TEST_FUNCTION_END(state);
}

/*
    Kronecker products I_d (x) N_k for N_k which may not commute
    (_mkt_gen_noncommuting with D = d: random, a commuting family with one
    entry changed, the pattern, or commuting); F random (m x d^2), or for
    the pattern the matrix whose row 0 is that of its F (so that the rows
    are those of the pattern, mostly for ORD_LEX). The iteration on the
    Kronecker operators as in _mkt_check_iter; kernel_kronecker and
    ideal_kronecker raise the exception of matrices which do not commute
    exactly when the iteration with their parameters (F, or vec(I_d) with
    TOP and no shift for the ideal) returns 0, always for the pattern with
    ORD_LEX for kernel_kronecker, with res unchanged, and otherwise give
    the output of the iteration. Coverage required: both outcomes for
    kernel_kronecker and the iteration, and an exception of
    ideal_kronecker, on matrices which do not commute.
*/
TEST_FUNCTION_START(nmod_mat_multi_krylov_kronecker_noncommuting, state)
{
    slong iter, nzero = 0, none = 0, nthrown = 0, nret = 0, nideal = 0;

    flint_set_throw(_mkt_throw);

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r, d, D, m, k, a, j, bch;
        int kind, comm, pattern, sd, si, thrown, c, bspec;
        ulong p;
        ordering_t ord;
        module_ordering_t mord;
        slong * shift;
        nmod_mat_struct N[4];
        nmod_mat_t F, Fd, F1;
        _nmod_mat_krylov_op_struct ops[4];
        _nmod_mat_multi_krylov_order_t O, O1;
        nmod_mat_multi_krylov_t res, old, ref;

        kind = n_randint(state, 4);
        r = (kind == 2) ? 2 + n_randint(state, 3) : 1 + n_randint(state, 4);
        d = (kind == 2) ? 5 + n_randint(state, 3) : 1 + n_randint(state, (r <= 2) ? 6 : 5);
        D = d * d;
        m = 1 + n_randint(state, 3);
        p = _mkt_prime(state);

        for (k = 0; k < r; k++)
            nmod_mat_init(N + k, d, d, p);
        nmod_mat_init(Fd, m, d, p);
        _mkt_gen_noncommuting(N, Fd, kind, r, state);
        comm = _mkt_commute(N, r);
        nmod_mat_init(F, m, D, p);
        if (kind == 2)
        {
            /* row 0 of the matrix of F_0 is the row 0 of Fd */
            for (j = 0; j < d; j++)
                nmod_mat_entry(F, 0, j) = nmod_mat_entry(Fd, 0, j);
        }
        else
            _mks_rand_F(F, state);
        nmod_mat_init(F1, 1, D, p);
        for (a = 0; a < d; a++)
            nmod_mat_entry(F1, 0, a * d + a) = 1;

        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        if (kind == 2 && n_randint(state, 4) != 0)
        {
            ord = ORD_LEX;
            flint_free(shift);
            shift = NULL;
        }
        pattern = (kind == 2 && ord == ORD_LEX && shift == NULL);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);
        _nmod_mat_multi_krylov_order_init(O1, ord, r, 1, MOD_ORD_TOP, NULL);
        for (k = 0; k < r; k++)
            _nmod_mat_krylov_op_init_kronecker(ops + k, N + k);
        nmod_mat_multi_krylov_init(res);
        nmod_mat_multi_krylov_init(old);
        nmod_mat_multi_krylov_init(ref);

        if ((c = _mkt_check_iter(&nzero, &none, &bch, &bspec, F, ops, O, comm, pattern)))
            TEST_FUNCTION_FAIL("iteration (%d): kind %d r %wd d %wd m %wd p %wu chunk %wd "
                    "spec %d\n", c, kind, r, d, m, p, bch, bspec);

        /* kernel_kronecker */
        sd = _nmod_mat_multi_krylov_iter(ref, F, ops, O, 1, _NMOD_MAT_KRYLOV_KERNEL_LU,
                                         0, 1, NULL);
        if (pattern && sd != 0)
            TEST_FUNCTION_FAIL("pattern not detected with the default parameters\n");
        _mkt_set(old, res);
        _MKT_CATCH(thrown, nmod_mat_multi_krylov_kernel_kronecker(res, F, N, r, ord, mord, shift));
        if (thrown != !sd || (thrown && (!_mkt_commute_exception() || !_mkt_same(res, old)))
                || (!thrown && _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("kernel_kronecker: exception %d, iteration %d\n", thrown, sd);
        nthrown += thrown;
        nret += (!thrown && !comm);

        /* ideal_kronecker */
        si = _nmod_mat_multi_krylov_iter(ref, F1, ops, O1, 1, _NMOD_MAT_KRYLOV_KERNEL_LU,
                                         0, 1, NULL);
        _mkt_set(old, res);
        _MKT_CATCH(thrown, nmod_mat_multi_krylov_ideal_kronecker(res, N, r, ord));
        if (thrown != !si || (thrown && (!_mkt_commute_exception() || !_mkt_same(res, old)))
                || (!thrown && _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("ideal_kronecker: exception %d, iteration %d\n", thrown, si);
        if (thrown && comm)
            TEST_FUNCTION_FAIL("ideal_kronecker: exception for matrices which commute\n");
        nideal += thrown;

        _mkt_ops_clear(ops, r);
        _nmod_mat_multi_krylov_order_clear(O);
        _nmod_mat_multi_krylov_order_clear(O1);
        nmod_mat_multi_krylov_clear(res);
        nmod_mat_multi_krylov_clear(old);
        nmod_mat_multi_krylov_clear(ref);
        for (k = 0; k < r; k++)
            nmod_mat_clear(N + k);
        nmod_mat_clear(F);
        nmod_mat_clear(Fd);
        nmod_mat_clear(F1);
        flint_free(shift);
    }

    if (nzero == 0 || none == 0 || nthrown == 0 || nret == 0 || nideal == 0)
        TEST_FUNCTION_FAIL("coverage: iteration 0/1 %wd/%wd, kernel_kronecker "
                "exception/return %wd/%wd, ideal_kronecker exception %wd\n",
                nzero, none, nthrown, nret, nideal);

    TEST_FUNCTION_END(state);
}
