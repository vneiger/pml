/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>
#include <flint/perm.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include "nmod_mat_extra/krylov_impl.h"
#include "nmod_poly_mat_relation_basis.h"

static ulong
_comp_rand_prime(flint_rand_t state)
{
    switch (n_randint(state, 6))
    {
        case 0: return n_nth_prime(1 + n_randint(state, 4));   /* 2, 3, 5, 7 */
        case 1: return n_randprime(state, 30, 1);
        case 2: return n_randprime(state, 50, 1);
        case 3: return n_randprime(state, 60 + n_randint(state, 4), 1);
        case 4: return n_randprime(state, 64, 1);
        default: return n_randtest_prime(state, 0);
    }
}

/* random chains: t chains of positive sizes summing to D (t = D, t = 1,
   or random), positions contiguous (perm NULL or the identity) or a
   random permutation (use_perm: 0 NULL, 1 identity, 2 random); returns t */
static slong
_comp_rand_chains(slong * sizes, slong * perm, int * use_perm, slong D,
        flint_rand_t state)
{
    slong t, b, k;

    if (D == 0)
        t = 0;
    else if (n_randint(state, 5) == 0)
        t = D;
    else if (n_randint(state, 4) == 0)
        t = 1;
    else
        t = 1 + n_randint(state, D);

    /* sizes: t - 1 cut points among D - 1 */
    for (b = 0; b < t; b++)
        sizes[b] = 1;
    for (k = t; k < D; k++)
        sizes[n_randint(state, t)]++;

    *use_perm = n_randint(state, 3);
    for (k = 0; k < D; k++)
        perm[k] = k;
    if (*use_perm == 2)
        _perm_randtest(perm, D, state);

    return t;
}

static void
_comp_rand_R(nmod_mat_t R, flint_rand_t state)
{
    slong i, j;

    switch (n_randint(state, 4))
    {
        case 0:
            nmod_mat_zero(R);
            break;
        case 1:
            /* sparse */
            nmod_mat_zero(R);
            for (i = 0; i < R->r; i++)
                for (j = 0; j < R->c; j++)
                    if (n_randint(state, 8) == 0)
                        nmod_mat_entry(R, i, j) = n_randint(state, R->mod.n);
            break;
        case 2:
            nmod_mat_randtest(R, state);
            break;
        default:
            nmod_mat_randfull(R, state);
            break;
    }
}

static void
_comp_rand_shift(slong * s, slong m, slong D, flint_rand_t state)
{
    slong i;
    int mode = n_randint(state, 5);

    for (i = 0; i < m; i++)
    {
        if (mode == 0)
            s[i] = 0;
        else if (mode == 1)
            s[i] = (slong) n_randint(state, 5) - 2;
        else if (mode == 2)
            s[i] = i * (D + 1);
        else if (mode == 3)
            s[i] = (m - i) * (D + 1);
        else
            s[i] = (slong) n_randint(state, 2000000) - 1000000;
    }
}

static void
_comp_rand_V(nmod_mat_t V, flint_rand_t state)
{
    slong i, m = V->r, D = V->c;

    switch (n_randint(state, 4))
    {
        case 0:
            nmod_mat_randtest(V, state);
            break;
        case 1:
            if (m > 0 && D > 0)
            {
                nmod_mat_randrank(V, state, n_randint(state, FLINT_MIN(m, D) + 1));
                nmod_mat_randops(V, state, n_randint(state, 2 * m * D + 1));
            }
            break;
        case 2:
            nmod_mat_zero(V);
            for (i = 0; i < m && D > 0; i++)
                nmod_mat_entry(V, i, n_randint(state, D)) = 1;
            break;
        default:
            nmod_mat_randfull(V, state);
            break;
    }
}

static int
_comp_sl_equal(const slong * a, const slong * b, slong n)
{
    slong i;
    for (i = 0; i < n; i++)
        if (a[i] != b[i])
            return 0;
    return 1;
}

static int
_comp_mat_equal_block(const nmod_mat_t A, const nmod_mat_t B, slong r, slong c)
{
    slong i, j;
    for (i = 0; i < r; i++)
        for (j = 0; j < c; j++)
            if (nmod_mat_entry(A, i, j) != nmod_mat_entry(B, i, j))
                return 0;
    return 1;
}

TEST_FUNCTION_START(nmod_mat_krylov_mosaic_companion, state)
{
    slong iter;

    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
    {
        slong D, m, t, b, e, k, i, j, c, chunk;
        ulong p;
        int use_perm, mode;
        slong * sizes, * perm, * shift, * degrees;
        nmod_mat_t R, M, V;
        _nmod_mat_krylov_op_t op, opd;

        D = n_randint(state, 25);
        if (n_randint(state, 8) == 0)
            D = n_randint(state, 70);
        p = _comp_rand_prime(state);

        sizes = flint_malloc((D + 1) * sizeof(slong));
        perm = flint_malloc((D + 1) * sizeof(slong));
        t = _comp_rand_chains(sizes, perm, &use_perm, D, state);
        nmod_mat_init(R, t, D, p);
        _comp_rand_R(R, state);

        _nmod_mat_krylov_op_init_mosaic_companion(op, R,
                (n_randint(state, 2) || t != D) ? sizes : NULL, t,
                (use_perm == 0) ? NULL : perm);

        if (op->kind != _NMOD_MAT_KRYLOV_MOSAIC_COMPANION || op->D != D
                || op->nblocks != t || op->mpdeg != D)
            TEST_FUNCTION_FAIL("init\n");
        /* detection of the contiguous case */
        {
            int ident = 1;
            for (k = 0; k < D; k++)
                ident = ident && (perm[k] == k);
            if ((op->upos == NULL) != ident)
                TEST_FUNCTION_FAIL("contiguous case not detected\n");
        }

        /* the dense matrix, against the definition, row by row */
        nmod_mat_init(M, D, D, p);
        _nmod_mat_krylov_op_get_dense(M, op);
        for (b = 0, k = 0; b < t; b++)
        {
            for (e = 0; e < sizes[b]; e++, k++)
            {
                slong pos = perm[k];

                for (j = 0; j < D; j++)
                {
                    ulong want;

                    if (e + 1 < sizes[b])
                        want = (j == perm[k + 1]);
                    else
                        want = nmod_mat_entry(R, b, j);

                    if (nmod_mat_entry(M, pos, j) != want)
                        TEST_FUNCTION_FAIL("get_dense: row %wd, chain %wd, level %wd\n",
                                pos, b, e);
                }
            }
        }

        /* batch apply against the dense product and against apply_vec,
           in windows of larger matrices */
        {
            nmod_mat_t In, Out, Ref, BigI, BigO, Iw, Ow;
            slong c2 = n_randint(state, 12);

            nmod_mat_init(In, c2, D, p);
            nmod_mat_init(Ref, c2, D, p);
            nmod_mat_init(BigI, c2 + 2, D + 3, p);
            nmod_mat_init(BigO, c2 + 2, D + 3, p);
            nmod_mat_randtest(In, state);
            nmod_mat_randtest(BigO, state);
            nmod_mat_window_init(Iw, BigI, 1, 2, c2 + 1, D + 2);
            nmod_mat_window_init(Ow, BigO, 1, 1, c2 + 1, D + 1);
            nmod_mat_set(Iw, In);
            _nmod_mat_krylov_op_apply(Ow, Iw, op);
            nmod_mat_mul(Ref, In, M);
            if (!_comp_mat_equal_block(Ow, Ref, c2, D))
                TEST_FUNCTION_FAIL("batch apply (D %wd, t %wd, c %wd, p %wu)\n", D, t, c2, p);
            nmod_mat_init(Out, 1, D, p);
            for (i = 0; i < c2; i++)
            {
                _nmod_mat_krylov_op_apply_vec(nmod_mat_entry_ptr(Out, 0, 0),
                        nmod_mat_entry_ptr(In, i, 0), op);
                for (j = 0; j < D; j++)
                    if (nmod_mat_entry(Out, 0, j) != nmod_mat_entry(Ref, i, j))
                        TEST_FUNCTION_FAIL("apply_vec\n");
            }
            nmod_mat_window_clear(Iw);
            nmod_mat_window_clear(Ow);
            nmod_mat_clear(In);
            nmod_mat_clear(Out);
            nmod_mat_clear(Ref);
            nmod_mat_clear(BigI);
            nmod_mat_clear(BigO);
        }

        /* all functions: mosaic companion operator against the dense matrix
           (logpow 0 for the dense operator, so that the chunks are the
           same and all outputs, including piv, G, L U, coincide) */
        _nmod_mat_krylov_op_init_dense(opd, M);
        opd->logpow = 0;

        m = n_randint(state, 8);
        if (n_randint(state, 4) == 0)
            m = n_randint(state, D + 5);
        nmod_mat_init(V, m, D, p);
        _comp_rand_V(V, state);
        shift = flint_malloc((m + 1) * sizeof(slong));
        degrees = flint_malloc((m + 1) * sizeof(slong));
        _comp_rand_shift(shift, m, D, state);
        mode = n_randint(state, 3);
        for (i = 0; i < m; i++)
            degrees[i] = n_randint(state, D + 3);

        for (c = 0; c < 4; c++)
        {
            const slong * sh = n_randint(state, 4) ? shift : NULL;
            const slong * dg = (mode == 0) ? NULL : degrees;
            slong r1, r2, * rows1, * rows2, * exps1, * exps2, * dl1, * dl2;
            slong * piv1, * piv2, * bp1, * bp2;
            int ok1, ok2, lu = n_randint(state, 2);
            nmod_mat_t B1, B2, T1, T2, G1, G2, R1, R2;

            op->predict = opd->predict = n_randint(state, 3);
            chunk = (c == 0) ? 0 : 1 + n_randint(state, m + D + 3);

            rows1 = flint_malloc(6 * (D + m + 1) * sizeof(slong));
            rows2 = rows1 + (D + m + 1);
            exps1 = rows2 + (D + m + 1);
            exps2 = exps1 + (D + m + 1);
            dl1 = exps2 + (D + m + 1);
            dl2 = dl1 + (D + m + 1);
            piv1 = flint_malloc(4 * (D + 1) * sizeof(slong));
            piv2 = piv1 + D + 1;
            bp1 = piv2 + D + 1;
            bp2 = bp1 + D + 1;
            nmod_mat_init(B1, D, D, p);
            nmod_mat_init(B2, D, D, p);
            nmod_mat_init(T1, m, D, p);
            nmod_mat_init(T2, m, D, p);
            nmod_mat_init(G1, D, D, p);
            nmod_mat_init(G2, D, D, p);
            nmod_mat_init(R1, m, D, p);
            nmod_mat_init(R2, m, D, p);

            /* basis, both modes, with all optional outputs */
            if (lu)
            {
                r1 = _nmod_mat_krylov_basis_iter_lu(B1, rows1, exps1, dl1, T1, G1, bp1,
                        piv1, &ok1, V, op, sh, dg, chunk);
                r2 = _nmod_mat_krylov_basis_iter_lu(B2, rows2, exps2, dl2, T2, G2, bp2,
                        piv2, &ok2, V, opd, sh, dg, chunk);
            }
            else
            {
                r1 = _nmod_mat_krylov_basis_iter(B1, rows1, exps1, dl1, T1, G1, piv1,
                        &ok1, V, op, sh, dg, chunk);
                r2 = _nmod_mat_krylov_basis_iter(B2, rows2, exps2, dl2, T2, G2, piv2,
                        &ok2, V, opd, sh, dg, chunk);
            }

            if (r1 != r2 || ok1 != ok2 || !_comp_sl_equal(rows1, rows2, r1)
                    || !_comp_sl_equal(exps1, exps2, r1) || !_comp_sl_equal(dl1, dl2, m)
                    || !_comp_sl_equal(piv1, piv2, r1)
                    || !_comp_mat_equal_block(B1, B2, r1, D)
                    || !_comp_mat_equal_block(G1, G2, r1, r1)
                    || (lu && !_comp_sl_equal(bp1, bp2, r1)))
                TEST_FUNCTION_FAIL("basis (lu %d, chunk %wd, D %wd, t %wd, m %wd)\n",
                        lu, chunk, D, t, m);
            /* T: rows defined when ok, or for indices not exhausted */
            for (i = 0; i < m; i++)
                if ((ok1 || dl1[i] <= FLINT_MIN(dg == NULL ? D : dg[i], D))
                        && !_nmod_vec_equal(nmod_mat_entry_ptr(T1, i, 0),
                                            nmod_mat_entry_ptr(T2, i, 0), D))
                    TEST_FUNCTION_FAIL("basis: target rows\n");

            /* kernel, three methods */
            for (k = 0; k < 3; k++)
            {
                r1 = _nmod_mat_krylov_kernel(R1, rows1, exps1, dl1, V, op, sh, dg, chunk, k);
                r2 = _nmod_mat_krylov_kernel(R2, rows2, exps2, dl2, V, opd, sh, dg, chunk, k);
                if (r1 != r2)
                    TEST_FUNCTION_FAIL("kernel (method %wd): rank\n", k);
                if (r1 >= 0 && (!_comp_sl_equal(rows1, rows2, r1)
                            || !_comp_sl_equal(exps1, exps2, r1)
                            || !_comp_sl_equal(dl1, dl2, m)
                            || !_comp_mat_equal_block(R1, R2, m, r1)))
                    TEST_FUNCTION_FAIL("kernel (method %wd)\n", k);
            }

            /* naive and doubling */
            r1 = _nmod_mat_krylov_basis_naive(B1, rows1, exps1, V, op, sh, dg);
            r2 = _nmod_mat_krylov_basis_naive(B2, rows2, exps2, V, opd, sh, dg);
            if (r1 != r2 || !_comp_sl_equal(rows1, rows2, r1)
                    || !_comp_sl_equal(exps1, exps2, r1)
                    || !_comp_mat_equal_block(B1, B2, r1, D))
                TEST_FUNCTION_FAIL("naive\n");
            r1 = _nmod_mat_krylov_basis_doubling(B1, rows1, exps1, dl1, &ok1, V, op, sh, dg);
            r2 = _nmod_mat_krylov_basis_doubling(B2, rows2, exps2, dl2, &ok2, V, opd, sh, dg);
            if (r1 != r2 || ok1 != ok2 || !_comp_sl_equal(rows1, rows2, r1)
                    || !_comp_sl_equal(exps1, exps2, r1) || !_comp_sl_equal(dl1, dl2, m)
                    || !_comp_mat_equal_block(B1, B2, r1, D))
                TEST_FUNCTION_FAIL("doubling\n");

            nmod_mat_clear(B1); nmod_mat_clear(B2);
            nmod_mat_clear(T1); nmod_mat_clear(T2);
            nmod_mat_clear(G1); nmod_mat_clear(G2);
            nmod_mat_clear(R1); nmod_mat_clear(R2);
            flint_free(rows1);
            flint_free(piv1);
        }

        /* public functions, against the internal ones */
        {
            slong N, r1, r2, * dg = flint_malloc((m + 1) * sizeof(slong));
            slong * rw = flint_malloc(4 * (D + m + 1) * sizeof(slong));
            nmod_mat_t K1, K2, B1, B2;
            const slong * pp = (use_perm == 0) ? NULL : perm;

            for (i = 0; i < m; i++)
                dg[i] = n_randint(state, 3);
            N = _nmod_mat_krylov_nrows(m, dg);
            nmod_mat_init(K1, N, D, p);
            nmod_mat_init(K2, N, D, p);
            nmod_mat_krylov_matrix_mosaic_companion(K1, V, R, sizes, t, pp, shift, dg);
            _nmod_mat_krylov_matrix(K2, NULL, NULL, V, opd, shift, dg);
            if (!nmod_mat_equal(K1, K2))
                TEST_FUNCTION_FAIL("public krylov_matrix\n");
            nmod_mat_clear(K1);
            nmod_mat_clear(K2);

            nmod_mat_init(B1, D, D, p);
            nmod_mat_init(B2, D, D, p);
            r1 = nmod_mat_krylov_basis_mosaic_companion(B1, rw, rw + D, V, R, sizes, t,
                    pp, shift, NULL);
            r2 = nmod_mat_krylov_basis(B2, rw + 2 * D, rw + 3 * D, V, M, shift, NULL);
            if (r1 != r2 || !_comp_sl_equal(rw, rw + 2 * D, r1)
                    || !_comp_sl_equal(rw + D, rw + 3 * D, r1)
                    || !_comp_mat_equal_block(B1, B2, r1, D))
                TEST_FUNCTION_FAIL("public basis\n");
            nmod_mat_clear(B1);
            nmod_mat_clear(B2);

            nmod_mat_init(K1, m, D, p);
            nmod_mat_init(K2, m, D, p);
            r1 = nmod_mat_krylov_kernel_mosaic_companion(K1, rw, rw + D, dg, V, R, sizes,
                    t, pp, shift, NULL);
            r2 = nmod_mat_krylov_kernel(K2, rw + 2 * D, rw + 3 * D, degrees, V, M,
                    shift, NULL);
            if (r1 != r2 || !_comp_sl_equal(dg, degrees, m)
                    || !_comp_mat_equal_block(K1, K2, m, r1))
                TEST_FUNCTION_FAIL("public kernel\n");
            nmod_mat_clear(K1);
            nmod_mat_clear(K2);
            flint_free(dg);
            flint_free(rw);
        }

        /* Krylov matrix, small degree bounds */
        {
            slong N, * dg = flint_malloc((m + 1) * sizeof(slong));
            nmod_mat_t K1, K2;

            for (i = 0; i < m; i++)
                dg[i] = n_randint(state, 4);
            N = _nmod_mat_krylov_nrows(m, dg);
            nmod_mat_init(K1, N, D, p);
            nmod_mat_init(K2, N, D, p);
            _nmod_mat_krylov_matrix(K1, NULL, NULL, V, op, shift, dg);
            _nmod_mat_krylov_matrix(K2, NULL, NULL, V, opd, shift, dg);
            if (!nmod_mat_equal(K1, K2))
                TEST_FUNCTION_FAIL("krylov_matrix\n");
            nmod_mat_clear(K1);
            nmod_mat_clear(K2);
            flint_free(dg);
        }

        /*
            Polynomial check: with P = diag(x^d_b) - R(x), R(x)[b][a] =
            sum_e R[b, p(o_a + e)] x^e, the kernel of the unit vectors at the
            bottoms, with shift -d, has minimal degrees d and relations the
            rows of R: P is the relation basis.
        */
        if (t > 0)
        {
            nmod_mat_t U, Rr;
            slong * s2 = flint_malloc(t * sizeof(slong));
            slong * rw = flint_malloc(D * sizeof(slong));
            slong * ex = flint_malloc(D * sizeof(slong));
            slong * dl = flint_malloc(t * sizeof(slong));
            slong * off = flint_malloc((t + 1) * sizeof(slong)), r;

            nmod_mat_init(U, t, D, p);
            nmod_mat_init(Rr, t, D, p);
            off[0] = 0;
            for (b = 0; b < t; b++)
            {
                off[b + 1] = off[b] + sizes[b];
                nmod_mat_entry(U, b, perm[off[b]]) = 1;
                s2[b] = -sizes[b];
            }

            r = _nmod_mat_krylov_kernel(Rr, rw, ex, dl, U, op, s2, NULL,
                    n_randint(state, D + 2), n_randint(state, 3));
            if (r != D || !_comp_sl_equal(dl, sizes, t))
                TEST_FUNCTION_FAIL("polynomial check: rank or minimal degrees\n");
            for (b = 0; b < t; b++)
                for (k = 0; k < D; k++)
                    if (nmod_mat_entry(Rr, b, k)
                            != nmod_mat_entry(R, b, perm[off[rw[k]] + ex[k]]))
                        TEST_FUNCTION_FAIL("polynomial check: relations\n");

            /* as a polynomial matrix, through the public interface */
            {
                nmod_poly_mat_t P, Q;
                slong a;

                nmod_poly_mat_init(P, t, t, p);
                nmod_poly_mat_init(Q, t, t, p);
                for (b = 0; b < t; b++)
                    for (a = 0; a < t; a++)
                    {
                        nmod_poly_struct * f = nmod_poly_mat_entry(Q, b, a);
                        for (e = 0; e < sizes[a]; e++)
                            nmod_poly_set_coeff_ui(f, e, nmod_neg(
                                nmod_mat_entry(R, b, perm[off[a] + e]), R->mod));
                        if (a == b)
                            nmod_poly_set_coeff_ui(f, sizes[b], 1);
                    }
                if (!nmod_poly_mat_krylov_kernel_basis_mosaic_companion(P, U, R, sizes, t,
                            (use_perm == 0) ? NULL : perm, s2, NULL)
                        || !nmod_poly_mat_equal(P, Q))
                    TEST_FUNCTION_FAIL("polynomial check: kernel basis\n");
                nmod_poly_mat_clear(P);
                nmod_poly_mat_clear(Q);
            }

            nmod_mat_clear(U);
            nmod_mat_clear(Rr);
            flint_free(s2);
            flint_free(rw);
            flint_free(ex);
            flint_free(dl);
            flint_free(off);
        }

        _nmod_mat_krylov_op_clear(opd);
        _nmod_mat_krylov_op_clear(op);
        nmod_mat_clear(M);
        nmod_mat_clear(R);
        nmod_mat_clear(V);
        flint_free(sizes);
        flint_free(perm);
        flint_free(shift);
        flint_free(degrees);
    }

    /* zero R and contiguous chains: the SHIFT kind of the same blocks
       (canonical outputs: mpdeg, hence the chunks, differ) */
    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        slong D = n_randint(state, 30), t, m, k, r1, r2, i;
        slong * sizes = flint_malloc((D + 1) * sizeof(slong));
        slong * perm = flint_malloc((D + 1) * sizeof(slong));
        slong * shift, * rows1, * rows2, * exps1, * exps2, * dl1, * dl2;
        ulong p = _comp_rand_prime(state);
        int use_perm;
        nmod_mat_t R, V, B1, B2, K1, K2;
        _nmod_mat_krylov_op_t op, ops;

        t = _comp_rand_chains(sizes, perm, &use_perm, D, state);
        nmod_mat_init(R, t, D, p);
        _nmod_mat_krylov_op_init_mosaic_companion(op, R, sizes, t, NULL);
        _nmod_mat_krylov_op_init_jordan(ops, NULL, sizes, t, R->mod);
        if (ops->kind != _NMOD_MAT_KRYLOV_SHIFT && D > 0)
            TEST_FUNCTION_FAIL("shift kind expected\n");

        m = n_randint(state, 8);
        nmod_mat_init(V, m, D, p);
        _comp_rand_V(V, state);
        shift = flint_malloc((m + 1) * sizeof(slong));
        _comp_rand_shift(shift, m, D, state);
        rows1 = flint_malloc(6 * (D + m + 1) * sizeof(slong));
        rows2 = rows1 + (D + m + 1);
        exps1 = rows2 + (D + m + 1);
        exps2 = exps1 + (D + m + 1);
        dl1 = exps2 + (D + m + 1);
        dl2 = dl1 + (D + m + 1);
        nmod_mat_init(B1, D, D, p);
        nmod_mat_init(B2, D, D, p);
        nmod_mat_init(K1, m, D, p);
        nmod_mat_init(K2, m, D, p);

        r1 = _nmod_mat_krylov_basis_iter_lu(B1, rows1, exps1, dl1, NULL, NULL, NULL,
                NULL, NULL, V, op, shift, NULL, 0);
        r2 = _nmod_mat_krylov_basis_iter_lu(B2, rows2, exps2, dl2, NULL, NULL, NULL,
                NULL, NULL, V, ops, shift, NULL, 0);
        if (r1 != r2 || !_comp_sl_equal(rows1, rows2, r1)
                || !_comp_sl_equal(exps1, exps2, r1) || !_comp_sl_equal(dl1, dl2, m)
                || !_comp_mat_equal_block(B1, B2, r1, D))
            TEST_FUNCTION_FAIL("mosaic companion with zero R against shift: basis\n");

        for (k = 0; k < 3; k++)
        {
            r1 = _nmod_mat_krylov_kernel(K1, rows1, exps1, dl1, V, op, shift, NULL, 0, k);
            r2 = _nmod_mat_krylov_kernel(K2, rows2, exps2, dl2, V, ops, shift, NULL, 0, k);
            if (r1 != r2 || !_comp_sl_equal(rows1, rows2, r1)
                    || !_comp_sl_equal(exps1, exps2, r1) || !_comp_sl_equal(dl1, dl2, m)
                    || !_comp_mat_equal_block(K1, K2, m, r1))
                TEST_FUNCTION_FAIL("mosaic companion with zero R against shift: kernel\n");
        }

        /* batch apply of the Jordan kinds against their dense matrix */
        {
            ulong * eig = flint_malloc((t + 1) * sizeof(ulong));
            _nmod_mat_krylov_op_t oj;
            nmod_mat_t M, In, Out, Ref;
            slong c2 = n_randint(state, 6);

            for (i = 0; i < t; i++)
                eig[i] = n_randint(state, 3) ? n_randint(state, p) : 0;
            _nmod_mat_krylov_op_init_jordan(oj, n_randint(state, 4) ? eig : NULL,
                    n_randint(state, 3) ? sizes : NULL, t, R->mod);
            nmod_mat_init(M, oj->D, oj->D, p);
            nmod_mat_init(In, c2, oj->D, p);
            nmod_mat_init(Out, c2, oj->D, p);
            nmod_mat_init(Ref, c2, oj->D, p);
            _nmod_mat_krylov_op_get_dense(M, oj);
            /* the Jordan matrix, entry by entry */
            for (i = 0; i < oj->nblocks; i++)
            {
                slong o = oj->off[i], s = oj->off[i + 1] - o, u, v;
                for (u = 0; u < s; u++)
                    for (v = 0; v < oj->D; v++)
                    {
                        ulong want = (v == o + u) ? (oj->eig == NULL ? 0 : oj->eig[i])
                                   : (v == o + u + 1 && u + 1 < s);
                        if (nmod_mat_entry(M, o + u, v) != want)
                            TEST_FUNCTION_FAIL("get_dense, Jordan kind\n");
                    }
            }
            nmod_mat_randtest(In, state);
            _nmod_mat_krylov_op_apply(Out, In, oj);
            nmod_mat_mul(Ref, In, M);
            if (!nmod_mat_equal(Out, Ref))
                TEST_FUNCTION_FAIL("batch apply, Jordan kind\n");
            _nmod_mat_krylov_op_clear(oj);

            /* dense kind */
            _nmod_mat_krylov_op_init_dense(oj, M);
            _nmod_mat_krylov_op_apply(Out, In, oj);
            if (!nmod_mat_equal(Out, Ref))
                TEST_FUNCTION_FAIL("batch apply, dense kind\n");
            _nmod_mat_krylov_op_clear(oj);

            nmod_mat_clear(M);
            nmod_mat_clear(In);
            nmod_mat_clear(Out);
            nmod_mat_clear(Ref);
            flint_free(eig);
        }

        _nmod_mat_krylov_op_clear(op);
        _nmod_mat_krylov_op_clear(ops);
        nmod_mat_clear(R);
        nmod_mat_clear(V);
        nmod_mat_clear(B1);
        nmod_mat_clear(B2);
        nmod_mat_clear(K1);
        nmod_mat_clear(K2);
        flint_free(sizes);
        flint_free(perm);
        flint_free(shift);
        flint_free(rows1);
    }

    TEST_FUNCTION_END(state);
}
