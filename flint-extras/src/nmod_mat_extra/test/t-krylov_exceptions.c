/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/*
    Exceptions of the Krylov functions: invalid calls for each condition
    which the documentation of nmod_mat_extra.h says is checked. The message
    of the exception is looked at, so that another check cannot hide a missing one.
*/

#include <flint/test_helpers.h>
#include <flint/nmod_mat.h>
#include <flint/mpoly.h>
#include "nmod_mat_extra.h"
#include "exception_test_utils.h"

/* V is m x D, m = 2, D = 4 */
TEST_FUNCTION_START(nmod_mat_krylov_exceptions, state)
{
    const ulong p = 97;
    const slong m = 2, D = 4;
    slong rows[8], exps[8], delta[8];
    slong neg[2] = {1, -1};
    nmod_mat_t V, M, M3, B, R, K, Mtop, rect, small;

    flint_set_throw(_mkt_throw);

    nmod_mat_init(V, m, D, p);
    nmod_mat_init(M, D, D, p);
    nmod_mat_init(M3, D - 1, D - 1, p);
    nmod_mat_init(B, D, D, p);
    nmod_mat_init(R, m, D, p);
    nmod_mat_init(K, 2 * D + m, D, p);
    nmod_mat_init(Mtop, 2, D, p);
    nmod_mat_init(rect, D, D + 1, p);
    nmod_mat_init(small, m, 2, p);
    /* the rows V_0 M^e, 0 <= e < D, are independent */
    nmod_mat_entry(V, 0, 0) = 1;
    for (slong j = 0; j < D; j++)
        nmod_mat_entry(V, 1, j) = 1 + j;
    for (slong j = 0; j < D - 1; j++)
        nmod_mat_entry(M, j, j + 1) = 1;

    /* one matrix, dense */
    _MKT_CHECK_THROWS_LEAKS(nmod_mat_krylov_matrix(K, V, M, NULL, neg),
            "negative degree bound");
    _MKT_CHECK_THROWS_LEAKS(nmod_mat_krylov_basis(B, rows, exps, V, M, NULL, neg),
            "negative degree bound");
    _MKT_CHECK_THROWS_LEAKS(nmod_mat_krylov_kernel(R, rows, exps, delta, V, M, NULL, neg),
            "negative degree bound");
    _MKT_CHECK_THROWS(nmod_mat_krylov_matrix(K, V, rect, NULL, NULL), "dimensions");
    _MKT_CHECK_THROWS(nmod_mat_krylov_basis(B, rows, exps, V, rect, NULL, NULL),
            "dimensions");
    _MKT_CHECK_THROWS(nmod_mat_krylov_kernel(R, rows, exps, delta, V, rect, NULL, NULL),
            "dimensions");
    _MKT_CHECK_THROWS(nmod_mat_krylov_basis(B, rows, exps, V, M3, NULL, NULL),
            "dimensions");
    _MKT_CHECK_THROWS_LEAKS(nmod_mat_krylov_matrix(B, V, M, NULL, NULL), "K must have");
    _MKT_CHECK_THROWS_LEAKS(nmod_mat_krylov_basis(rect, rows, exps, V, M, NULL, NULL),
            "B must have");
    _MKT_CHECK_THROWS_LEAKS(nmod_mat_krylov_basis(R, rows, exps, V, M, NULL, NULL),
            "B must have");
    _MKT_CHECK_THROWS(nmod_mat_krylov_kernel(B, rows, exps, delta, V, M, NULL, NULL),
            "R must have");
    _MKT_CHECK_THROWS_LEAKS(nmod_mat_krylov_kernel(small, rows, exps, delta, V, M, NULL,
            NULL), "too few columns");

    /* one matrix, structured: sizes which are not positive, or whose sum is
       not D, and a negative number of blocks */
    {
        const ulong eig[4] = {1, 2, 3, 4};
        slong s22[2] = {2, 2}, s23[2] = {2, 3}, s40[2] = {4, 0}, s5m[2] = {5, -1};

        _MKT_CHECK_THROWS(nmod_mat_krylov_basis_jordan(B, rows, exps, V, eig, s40, 2, NULL,
                NULL), "must be positive");
        _MKT_CHECK_THROWS(nmod_mat_krylov_kernel_jordan(R, rows, exps, delta, V, eig, s5m,
                2, NULL, NULL), "must be positive");
        _MKT_CHECK_THROWS(nmod_mat_krylov_matrix_jordan(K, V, eig, s23, 2, NULL, NULL),
                "dimensions");
        _MKT_CHECK_THROWS(nmod_mat_krylov_basis_jordan(B, rows, exps, V, eig, s23, 2, NULL,
                NULL), "dimensions");
        _MKT_CHECK_THROWS(nmod_mat_krylov_kernel_jordan(R, rows, exps, delta, V, eig, s23,
                2, NULL, NULL), "dimensions");
        _MKT_CHECK_THROWS(nmod_mat_krylov_basis_jordan(B, rows, exps, V, eig, s22, -1, NULL,
                NULL), "nonnegative");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_krylov_basis_jordan(B, rows, exps, V, eig, s22, 2,
                NULL, neg), "negative degree bound");

        _MKT_CHECK_THROWS(nmod_mat_krylov_matrix_diag_companion(K, V, eig, s23, 2, NULL,
                NULL), "dimensions");
        _MKT_CHECK_THROWS(nmod_mat_krylov_basis_diag_companion(B, rows, exps, V, NULL, s40,
                2, NULL, NULL), "must be positive");
        _MKT_CHECK_THROWS(nmod_mat_krylov_basis_diag_companion(B, rows, exps, V, NULL, s23,
                2, NULL, NULL), "dimensions");
        _MKT_CHECK_THROWS(nmod_mat_krylov_kernel_diag_companion(R, rows, exps, delta, V,
                NULL, s23, 2, NULL, NULL), "dimensions");
        _MKT_CHECK_THROWS(nmod_mat_krylov_kernel_diag_companion(R, rows, exps, delta, V,
                NULL, s22, -2, NULL, NULL), "nonnegative");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_krylov_kernel_diag_companion(R, rows, exps, delta,
                V, eig, s22, 2, NULL, neg), "negative degree bound");

        /* also top rows of wrong dimensions, and vectors which are not a
           permutation: repeated entry, entry too large, negative entry */
        slong rep[4] = {0, 1, 1, 2}, large[4] = {0, 1, 2, 4}, negp[4] = {0, -1, 2, 3};
        _MKT_CHECK_THROWS(nmod_mat_krylov_basis_mosaic_companion(B, rows, exps, V, Mtop,
                s40, 2, NULL, NULL, NULL), "must be positive");
        _MKT_CHECK_THROWS(nmod_mat_krylov_basis_mosaic_companion(B, rows, exps, V, Mtop,
                s23, 2, NULL, NULL, NULL), "one row per chain");
        _MKT_CHECK_THROWS(nmod_mat_krylov_basis_mosaic_companion(B, rows, exps, V, M, s22,
                2, NULL, NULL, NULL), "one row per chain");
        _MKT_CHECK_THROWS(nmod_mat_krylov_basis_mosaic_companion(B, rows, exps, V, Mtop,
                s22, 2, rep, NULL, NULL), "permutation");
        _MKT_CHECK_THROWS(nmod_mat_krylov_kernel_mosaic_companion(R, rows, exps, delta, V,
                Mtop, s22, 2, large, NULL, NULL), "permutation");
        _MKT_CHECK_THROWS(nmod_mat_krylov_matrix_mosaic_companion(K, V, Mtop, s22, 2, negp,
                NULL, NULL), "permutation");
        _MKT_CHECK_THROWS(nmod_mat_krylov_matrix_mosaic_companion(K, small, Mtop, s22, 2,
                NULL, NULL, NULL), "dimensions");
        _MKT_CHECK_THROWS(nmod_mat_krylov_basis_mosaic_companion(B, rows, exps, small, Mtop,
                s22, 2, NULL, NULL, NULL), "dimensions");
        _MKT_CHECK_THROWS(nmod_mat_krylov_kernel_mosaic_companion(R, rows, exps, delta,
                small, Mtop, s22, 2, NULL, NULL, NULL), "dimensions");
        _MKT_CHECK_THROWS(nmod_mat_krylov_basis_mosaic_companion(B, rows, exps, V, Mtop,
                s22, -1, NULL, NULL, NULL), "nonnegative");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_krylov_basis_mosaic_companion(B, rows, exps, V,
                Mtop, s22, 2, NULL, NULL, neg), "negative degree bound");
    }

    nmod_mat_clear(V);
    nmod_mat_clear(M);
    nmod_mat_clear(M3);
    nmod_mat_clear(B);
    nmod_mat_clear(R);
    nmod_mat_clear(K);
    nmod_mat_clear(Mtop);
    nmod_mat_clear(rect);
    nmod_mat_clear(small);

    TEST_FUNCTION_END(state);
}

/* F is m x D, m = 2, D = 4; two variables, except where stated */
TEST_FUNCTION_START(nmod_mat_multi_krylov_exceptions, state)
{
    const ulong p = 97;
    const slong m = 2, D = 4;
    nmod_mat_t F, pts, pts0, ptsq;
    nmod_mat_struct M[2], Mrect[2], T[2], N[2], Nrect[2], N3[1], Nq[2];
    nmod_mat_multi_krylov_t res;
    nmod_mat_mulmat_t Q;

    flint_set_throw(_mkt_throw);

    nmod_mat_init(F, m, D, p);
    for (slong i = 0; i < m; i++)
        for (slong j = 0; j < D; j++)
            nmod_mat_entry(F, i, j) = 1 + i * j + j * j;
    nmod_mat_init(pts, 2, 2, p);
    nmod_mat_init(pts0, 0, D, p);
    nmod_mat_init(ptsq, 2, D, 101);
    nmod_mat_init(N3, 3, 3, p);
    for (slong k = 0; k < 2; k++)
    {
        nmod_mat_init(M + k, D, D, p);
        nmod_mat_init(Mrect + k, D, D + k, p);     /* the second one is not square */
        nmod_mat_init(T + k, 2, D, p);
        nmod_mat_init(N + k, 2, 2, p);
        nmod_mat_init(Nrect + k, 2, 2 + k, p);
        nmod_mat_init(Nq + k, 2, 2, k ? 101 : p);
    }
    nmod_mat_multi_krylov_init(res);
    nmod_mat_mulmat_init(Q);

    /* the number of variables, the order, the shift */
    {
        slong zero[4] = {0, 0, 0, 0}, negs[4] = {0, 0, 0, -1};
        slong large[4] = {0, 0, WORD_MAX / 2, 1}, huge[4] = {WORD_MAX, 1, 0, 0};
        const ordering_t bad = (ordering_t) 9;
        const module_ordering_t badm = (module_ordering_t) 9;

        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_basis(res, F, M, 0, ORD_LEX, MOD_ORD_TOP,
                NULL), "nvars");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel(res, F, M, -1, ORD_LEX, MOD_ORD_TOP,
                NULL), "nvars");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_basis(res, F, M, 2, bad, MOD_ORD_TOP, NULL),
                "monomial order");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel(res, F, M, 2, ORD_LEX, badm, NULL),
                "mord");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel(res, F, M, 2, ORD_LEX, MOD_ORD_TOP,
                negs), "negative shift");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_basis(res, F, M, 2, ORD_LEX, MOD_ORD_TOP,
                large), "too large");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_basis(res, F, M, 2, ORD_LEX, MOD_ORD_TOP,
                huge), "too large");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel(res, F, M, 2, ORD_LEX, MOD_ORD_POT,
                zero), "no shift");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_border(res, Q, F, M, 2, ORD_LEX,
                MOD_ORD_POT, zero), "no shift");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_basis(res, F, Mrect, 2, ORD_LEX,
                MOD_ORD_TOP, NULL), "dimensions");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel(res, F, N, 2, ORD_LEX, MOD_ORD_TOP,
                NULL), "dimensions");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_border(res, Q, F, Mrect, 2, ORD_LEX,
                MOD_ORD_TOP, NULL), "dimensions");

        /* the same checks for the structured matrices */
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_mosaic_companion(res, Q, F, T, NULL,
                NULL, NULL, 0, ORD_LEX, MOD_ORD_TOP, NULL), "nvars");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_staircase(res, F, NULL, 0, ORD_LEX,
                MOD_ORD_TOP, NULL), "nvars");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_points(res, F, pts0, ORD_LEX,
                MOD_ORD_TOP, NULL), "nvars");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_ideal_points(res, pts0, ORD_LEX),
                "nvars");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_ideal_kronecker(res, N, 0, ORD_LEX),
                "nvars");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_kronecker(res, F, N, 2, ORD_LEX,
                MOD_ORD_TOP, negs), "negative shift");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_jordan(res, F, pts, NULL, NULL,
                ORD_LEX, MOD_ORD_POT, zero), "no shift");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_ideal_points(res, pts, bad),
                "monomial order");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_ideal_jordan(res, pts, NULL, NULL,
                bad), "monomial order");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_ideal_kronecker(res, N, 2, bad),
                "monomial order");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_mulmat(res, NULL, Q, ORD_LEX,
                MOD_ORD_TOP, NULL), "nvars");
    }

    /* mosaic companion matrices */
    {
        slong nch[2] = {2, 2}, nch3[2] = {2, 3}, nch5[2] = {2, 5};
        slong sz[8] = {2, 2, 0, 0, 2, 2, 0, 0}, sz5[8] = {2, 2, 0, 0, 2, 3, 0, 0};
        slong sz0[8] = {2, 2, 0, 0, 4, 0, 0, 0};
        slong perm[8] = {0, 1, 2, 3, 0, 1, 2, 3}, rep[8] = {0, 1, 2, 3, 0, 1, 1, 3};

        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_kernel_mosaic_companion(res, Q, F, T,
                sz5, nch, perm, 2, ORD_LEX, MOD_ORD_TOP, NULL), "one row per chain");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_kernel_mosaic_companion(res, Q, F, T,
                sz0, nch, perm, 2, ORD_LEX, MOD_ORD_TOP, NULL), "must be positive");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_kernel_mosaic_companion(res, Q, F, T,
                sz, nch, rep, 2, ORD_LEX, MOD_ORD_TOP, NULL), "permutation");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_mosaic_companion(res, Q, F, T, sz,
                nch3, perm, 2, ORD_LEX, MOD_ORD_TOP, NULL), "dimensions");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_mosaic_companion(res, Q, F, T, sz,
                nch5, perm, 2, ORD_LEX, MOD_ORD_TOP, NULL), "dimensions");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_kernel_mosaic_companion(res, Q, F, T,
                NULL, nch, perm, 2, ORD_LEX, MOD_ORD_TOP, NULL), "one row per chain");
    }

    /* staircases, points with multiplicities */
    {
        slong s22[2] = {2, 2}, s40[2] = {4, 0}, s23[2] = {2, 3};
        slong valid[8] = {0, 0, 1, 0, 0, 0, 0, 1};     /* for the sizes 2, 2 */
        slong nege[8] = {0, 0, 1, 0, 0, 1, 0, -1};
        slong rep[8] = {0, 0, 1, 0, 1, 0, 0, 1};
        slong hole[8] = {0, 0, 1, 0, 0, 1, 2, 1};
        slong norig[8] = {0, 0, 1, 0, 1, 0, 0, 1};     /* no exponent 0 in the second block */

        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_kernel_staircase(res, F, nege, 2,
                ORD_LEX, MOD_ORD_TOP, NULL), "negative exponent");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_kernel_staircase(res, F, rep, 2,
                ORD_LEX, MOD_ORD_TOP, NULL), "repeated exponent");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_kernel_staircase(res, F, hole, 2,
                ORD_LEX, MOD_ORD_TOP, NULL), "closed under division");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_kernel_staircase(res, F, NULL, 2,
                ORD_LEX, MOD_ORD_TOP, NULL), "must be given");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_jordan(res, F, pts, NULL, NULL,
                ORD_LEX, MOD_ORD_TOP, NULL), "one column per functional");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_jordan(res, F, pts, valid, s23,
                ORD_LEX, MOD_ORD_TOP, NULL), "one column per functional");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_jordan(res, F, pts, valid, s40,
                ORD_LEX, MOD_ORD_TOP, NULL), "must be positive");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_kernel_jordan(res, F, pts, NULL, s22,
                ORD_LEX, MOD_ORD_TOP, NULL), "must be given");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_kernel_jordan(res, F, pts, norig, s22,
                ORD_LEX, MOD_ORD_TOP, NULL), "closed under division");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_points(res, F, pts, ORD_LEX,
                MOD_ORD_TOP, NULL), "number of columns");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_points(res, F, ptsq, ORD_LEX,
                MOD_ORD_TOP, NULL), "same modulus");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_ideal_jordan(res, pts, valid, s40, ORD_LEX),
                "must be positive");
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_multi_krylov_ideal_jordan(res, pts, NULL, s22,
                ORD_LEX), "must be given");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_ideal_jordan(res, pts, norig, s22, ORD_LEX),
                "closed under division");

        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_staircase_box(NULL, s22, 0), "nvars");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_staircase_degree(NULL, 3, 0), "nvars");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_staircase_gens(NULL, s22, 1, 0), "nvars");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_staircase_gens(NULL, s22, -1, 2),
                "nonnegative");
        _MKT_CHECK_THROWS(nmod_mat_multi_krylov_staircase_gens(NULL, nege + 6, 1, 2),
                "negative exponent");
    }

    /* Kronecker products */
    _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_kronecker(res, F, Nrect, 2, ORD_LEX,
            MOD_ORD_TOP, NULL), "square");
    _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_kronecker(res, F, Nq, 2, ORD_LEX,
            MOD_ORD_TOP, NULL), "same modulus");
    _MKT_CHECK_THROWS(nmod_mat_multi_krylov_kernel_kronecker(res, F, N3, 1, ORD_LEX,
            MOD_ORD_TOP, NULL), "d^2");
    _MKT_CHECK_THROWS(nmod_mat_multi_krylov_ideal_kronecker(res, Nrect, 2, ORD_LEX),
            "square");

    /* nothing was written */
    if (res->rank != 0 || res->nlm != 0 || Q->nvars != 0)
        TEST_FUNCTION_FAIL("output modified\n");

    /* dense matrices of wrong dimensions, for Q computed by a valid call
       (the matrices M are zero, hence D = rank(F)) */
    nmod_mat_multi_krylov_kernel_border(res, Q, F, M, 2, ORD_LEX, MOD_ORD_TOP, NULL);
    _MKT_CHECK_THROWS(nmod_mat_mulmat_get_dense(M, Q), "dimensions");

    nmod_mat_clear(F);
    nmod_mat_clear(pts);
    nmod_mat_clear(pts0);
    nmod_mat_clear(ptsq);
    nmod_mat_clear(N3);
    for (slong k = 0; k < 2; k++)
    {
        nmod_mat_clear(M + k);
        nmod_mat_clear(Mrect + k);
        nmod_mat_clear(T + k);
        nmod_mat_clear(N + k);
        nmod_mat_clear(Nrect + k);
        nmod_mat_clear(Nq + k);
    }
    nmod_mat_multi_krylov_clear(res);
    nmod_mat_mulmat_clear(Q);

    TEST_FUNCTION_END(state);
}
