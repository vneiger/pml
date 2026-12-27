/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* nmod_poly_mat_reduce and nmod_poly_mat_reduce_with_pivots: the examples of
 * the documentation of SageMath's reduce (over GF(7)), then random matrices
 * of any shape and rank (random, low rank, Popov, weak Popov, unimodular
 * multiple of a Popov form, zero rows and columns), for random shifts and
 * both row-wise orientations. The normal form is compared with a reference
 * computed in this file from the Popov form (schoolbook reduction of the
 * largest reducible term), and with the normal forms for U B (U unimodular)
 * and for the transposes (column-wise orientations). */

#include <flint/test_helpers.h>

#include "nmod_poly_mat_division.h"
#include "division_test_utils.h"
#include "hermite_test_utils.h"  /* for _htest_rand_unimodular */

/*------------------------------------------------------------*/
/* reference                                                  */
/*------------------------------------------------------------*/

/* P (m x n) receives the shift-Popov form of B (orient row-wise) in its
 * first r rows, r the rank, returned; piv and pdeg its pivot index and
 * degree; computed with the weak Popov form algorithm and
 * nmod_poly_mat_popov_from_weak_popov */
static slong _rtest_popov(nmod_poly_mat_t P, slong * piv, slong * pdeg,
                          const nmod_poly_mat_t B, const slong * shift, orientation_t orient)
{
    nmod_poly_mat_set(P, B);
    if (B->r == 0 || B->c == 0)
        return 0;
    const slong r = nmod_poly_mat_weak_popov_iter(P, shift, NULL, piv, NULL, orient);
    nmod_poly_mat_t Pt;
    nmod_poly_mat_window_init(Pt, P, 0, 0, r, B->c);
    nmod_poly_mat_popov_from_weak_popov(Pt, shift, NULL, piv, orient);
    nmod_poly_mat_window_clear(Pt);
    for (slong i = 0; i < r; i++)
        pdeg[i] = nmod_poly_degree(nmod_poly_mat_entry(P, i, piv[i]));
    return r;
}

/* R = normal form of A modulo the rows of P (first r rows, shift-Popov with
 * pivots piv and pivot degrees pdeg), by repeatedly cancelling the largest
 * reducible term of each row (a term x^t e_j with j = piv[l] and t >=
 * pdeg[l]) for the term over position order given by the shift and the
 * orientation, using row l of P (monic pivot) */
static void _rtest_normal_form(nmod_poly_mat_t R, const nmod_poly_mat_t A,
                               const nmod_poly_mat_t P, slong r,
                               const slong * piv, const slong * pdeg,
                               const slong * shift, orientation_t orient)
{
    nmod_poly_t t;
    nmod_poly_init(t, A->modulus);
    nmod_poly_mat_set(R, A);
    for (slong i = 0; i < A->r; i++)
    {
        while (1)
        {
            slong best = -1, bkey = 0;
            for (slong l = 0; l < r; l++)
            {
                const slong d = nmod_poly_degree(nmod_poly_mat_entry(R, i, piv[l]));
                if (d < pdeg[l])
                    continue;
                const slong key = d + (shift ? shift[piv[l]] : 0);
                if (best < 0 || key > bkey
                    || (key == bkey && ((orient == ROW_LOWER) ? (piv[l] > piv[best])
                                                              : (piv[l] < piv[best]))))
                {
                    best = l;
                    bkey = key;
                }
            }
            if (best < 0)
                break;
            const nmod_poly_struct * f = nmod_poly_mat_entry(R, i, piv[best]);
            const ulong c = f->coeffs[f->length - 1];
            const slong e = f->length - 1 - pdeg[best];
            for (slong j = 0; j < A->c; j++)
            {
                nmod_poly_scalar_mul_nmod(t, nmod_poly_mat_entry(P, best, j), c);
                nmod_poly_shift_left(t, t, e);
                nmod_poly_sub(nmod_poly_mat_entry(R, i, j), nmod_poly_mat_entry(R, i, j), t);
            }
        }
    }
    nmod_poly_clear(t);
}

/*------------------------------------------------------------*/
/* SageMath examples                                          */
/*------------------------------------------------------------*/

static int _rtest_sage_examples(void)
{
    int res = 1;
    const char * sB[] = {
        "6*x+4",       "5*x^3+5*x",       "6*x^2+2*x+2",
        "4*x^2+5*x+2", "x^4+5*x^2+2*x+4", "4*x^3+6*x^2+6*x+5"};
    const char * sA[] = {
        "3*x^4+3*x^3+4*x^2+5*x+1", "x^4+x^3+5*x^2+4*x+4", "4*x^4+2*x^3+x"};
    const char * sR[] = {"3*x^4 + 3*x^3 + 4*x + 3", "2*x + 2", "2*x + 6"};
    const char * sRs[] = {"3*x^4 + 3*x^3 + 6*x + 2", "4*x^3 + 5*x", "0"};
    const slong shift[] = {0, 2, 4};
    nmod_poly_mat_t A, B, Q, R, Re, P;
    slong piv[2], pdeg[2];

    _dtest_init_str(A, 1, 3, 7, sA);
    _dtest_init_str(B, 2, 3, 7, sB);
    _dtest_init_str(Q, 1, 2, 7, NULL);
    _dtest_init_str(R, 1, 3, 7, NULL);
    _dtest_init_str(Re, 1, 3, 7, sR);
    _dtest_init_str(P, 2, 3, 7, NULL);

    /* unshifted: R, and pivots [1, 2] with degrees [2, 2] */
    if (nmod_poly_mat_reduce(R, Q, A, B, NULL, ROW_LOWER) != 2
        || !nmod_poly_mat_equal(R, Re) || !_dtest_check_identity(A, Q, B, R))
    {
        flint_printf("FAIL (SageMath example reduce, unshifted)\n");
        res = 0;
    }
    if (_rtest_popov(P, piv, pdeg, B, NULL, ROW_LOWER) != 2
        || piv[0] != 1 || piv[1] != 2 || pdeg[0] != 2 || pdeg[1] != 2)
    {
        flint_printf("FAIL (SageMath example reduce, Popov form)\n");
        res = 0;
    }
    /* A.reduce(P) == R */
    if (nmod_poly_mat_reduce(R, NULL, A, P, NULL, ROW_LOWER) != 2 || !nmod_poly_mat_equal(R, Re))
    {
        flint_printf("FAIL (SageMath example reduce, by the Popov form)\n");
        res = 0;
    }

    /* shift [0, 2, 4]: Rs, and pivots [1, 2] with degrees [4, 0] */
    _dtest_set_str(Re, sRs);
    if (nmod_poly_mat_reduce(R, Q, A, B, shift, ROW_LOWER) != 2
        || !nmod_poly_mat_equal(R, Re) || !_dtest_check_identity(A, Q, B, R))
    {
        flint_printf("FAIL (SageMath example reduce, shifted)\n");
        res = 0;
    }
    if (_rtest_popov(P, piv, pdeg, B, shift, ROW_LOWER) != 2
        || piv[0] != 1 || piv[1] != 2 || pdeg[0] != 4 || pdeg[1] != 0)
    {
        flint_printf("FAIL (SageMath example reduce, shifted Popov form)\n");
        res = 0;
    }
    if (nmod_poly_mat_reduce(R, NULL, A, P, shift, ROW_LOWER) != 2 || !nmod_poly_mat_equal(R, Re))
    {
        flint_printf("FAIL (SageMath example reduce, by the shifted Popov form)\n");
        res = 0;
    }

    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(R);
    nmod_poly_mat_clear(Re);
    nmod_poly_mat_clear(P);

    /* column-wise (COL_UPPER): A = B Q + R, B has rank 2 (column-wise Popov
     * form [[x + 2, 6, 0], [0, 1, 0]], with a zero column) */
    {
        const char * sA2[] = {
            "5*x^3 + 2*x^2 + 4*x + 1", "x^3 + 4*x + 4",
            "2*x^3 + 5*x^2 + 2*x + 4", "2*x^3 + 3*x + 2"};
        const char * sR2[] = {"0", "3", "0", "0"};
        const char * sP2[] = {"x + 2", "6", "0", "0", "1", "0"};
        nmod_poly_mat_t BQ, P2;
        _dtest_init_str(A, 2, 2, 7, sA2);
        _dtest_init_str(Q, 3, 2, 7, NULL);
        _dtest_init_str(R, 2, 2, 7, NULL);
        _dtest_init_str(Re, 2, 2, 7, sR2);
        _dtest_init_str(P2, 2, 3, 7, sP2);
        nmod_poly_mat_init(BQ, 2, 2, 7);
        if (nmod_poly_mat_reduce(R, Q, A, B, NULL, COL_UPPER) != 2 || !nmod_poly_mat_equal(R, Re))
        {
            flint_printf("FAIL (SageMath example reduce, column-wise)\n");
            res = 0;
        }
        nmod_poly_mat_mul(BQ, B, Q);
        nmod_poly_mat_add(BQ, BQ, R);
        if (!nmod_poly_mat_equal(BQ, A))
        {
            flint_printf("FAIL (SageMath example reduce, column-wise quotient)\n");
            res = 0;
        }
        /* by the column-wise Popov form printed by SageMath */
        if (nmod_poly_mat_reduce(R, NULL, A, P2, NULL, COL_UPPER) != 2 || !nmod_poly_mat_equal(R, Re))
        {
            flint_printf("FAIL (SageMath example reduce, column-wise, by the Popov form)\n");
            res = 0;
        }
        nmod_poly_mat_clear(A);
        nmod_poly_mat_clear(Q);
        nmod_poly_mat_clear(R);
        nmod_poly_mat_clear(Re);
        nmod_poly_mat_clear(P2);
        nmod_poly_mat_clear(BQ);
    }

    nmod_poly_mat_clear(B);
    return res;
}

/*------------------------------------------------------------*/
/* random instances                                           */
/*------------------------------------------------------------*/

/* ROW_LOWER -> ROW_UPPER: rows and columns reversed */
static void _rtest_mirror(nmod_poly_mat_t B)
{
    nmod_poly_mat_invert_rows(B, NULL);
    nmod_poly_mat_invert_columns(B, NULL);
}

/* random B (m x n) of type:
 *  0: random, possibly with zero rows; 1: rank at most min(m,n) - 1 (or 0)
 *  2: shift-Popov for orient (m <= n), with random pivots and degrees
 *  3: U P with P as in 2 and U unimodular
 *  4: weak Popov form computed by the iterative algorithm on a random matrix
 *  5: random with zero rows and columns */
static void _rtest_rand_basis(nmod_poly_mat_t B, int type, slong D, const slong * shift,
                              orientation_t orient, flint_rand_t state)
{
    const slong m = B->r, n = B->c;
    if ((type == 2 || type == 3) && m > n)
        type = 0;
    if (type == 0 || type == 5)
    {
        _dtest_rand_matrix(B, D + 1, state);
        if (type == 5)
            for (slong i = 0; i < m; i++)
                for (slong j = 0; j < n; j++)
                    if (n_randint(state, 3) == 0)
                        nmod_poly_zero(nmod_poly_mat_entry(B, (n_randint(state, 2) ? i : 0), j));
    }
    else if (type == 1)
        _dtest_rand_low_rank(B, FLINT_MAX(FLINT_MIN(m, n) - 1, 0), D + 1, state);
    else if (type == 2 || type == 3)
    {
        /* ROW_LOWER Popov for the shift (reversed for ROW_UPPER), mirrored
         * for ROW_UPPER */
        slong * piv = flint_malloc((2 * FLINT_MAX(m, 1) + FLINT_MAX(n, 1)) * sizeof(slong));
        slong * pdeg = piv + FLINT_MAX(m, 1);
        slong * sh = pdeg + FLINT_MAX(m, 1);
        for (slong i = 0, j = 0; i < m; j++)
            if ((slong) n_randint(state, n - j) < m - i)
                piv[i++] = j;
        for (slong i = 0; i < m; i++)
            pdeg[i] = (n_randint(state, 4) == 0) ? (slong) n_randint(state, 3 * D + 1)
                                                 : (slong) n_randint(state, D + 1);
        for (slong j = 0; j < n; j++)
            sh[j] = (shift == NULL) ? 0 : (orient == ROW_LOWER) ? shift[j] : shift[n - 1 - j];
        nmod_poly_mat_rand_popov(B, state, piv, pdeg, sh, ROW_LOWER);
        if (orient == ROW_UPPER)
            _rtest_mirror(B);
        if (type == 3 && m > 0)
        {
            nmod_poly_mat_t U;
            nmod_poly_mat_init(U, m, m, B->modulus);
            _htest_rand_unimodular(U, 1 + n_randint(state, 3), state);
            nmod_poly_mat_mul(B, U, B);
            nmod_poly_mat_clear(U);
        }
        flint_free(piv);
    }
    else
    {
        slong * piv = flint_malloc(FLINT_MAX(m, 1) * sizeof(slong));
        _dtest_rand_matrix(B, D + 1, state);
        if (m > 0 && n > 0)
            nmod_poly_mat_weak_popov_iter(B, shift, NULL, piv, NULL, orient);
        flint_free(piv);
    }
}

static int _rtest_random(flint_rand_t state)
{
    const ulong p = _dtest_rand_prime(state);
    const slong m = n_randint(state, 7);
    const slong n = n_randint(state, 7);
    const slong k = n_randint(state, 5);
    const slong D = n_randint(state, 7);
    const int type = n_randint(state, 6);
    const orientation_t orient = n_randint(state, 2) ? ROW_LOWER : ROW_UPPER;
    const int shkind = n_randint(state, 4);
    slong * buf = flint_malloc((FLINT_MAX(n, 1) + 2 * FLINT_MAX(m, 1)) * sizeof(slong));
    slong * shift = buf;
    slong * piv = buf + FLINT_MAX(n, 1);
    slong * pdeg = piv + FLINT_MAX(m, 1);
    const slong * sh = (shkind == 0) ? NULL : shift;
    for (slong j = 0; j < n; j++)
    {
        if (shkind == 1)
            shift[j] = (slong) n_randint(state, 2 * D + 1) - D;
        else if (shkind == 2)
            shift[j] = (slong) n_randint(state, 6 * D + 1) - 3 * D;
        else
            shift[j] = j * (D + 1);
    }
    nmod_poly_mat_t A, B, Q, R, P, Rref, Q2, R2;
    int res = 1;

    nmod_poly_mat_init(A, k, n, p);
    nmod_poly_mat_init(B, m, n, p);
    nmod_poly_mat_init(Q, k, m, p);
    nmod_poly_mat_init(R, k, n, p);
    nmod_poly_mat_init(P, m, n, p);
    nmod_poly_mat_init(Rref, k, n, p);
    nmod_poly_mat_init(Q2, k, m, p);
    nmod_poly_mat_init(R2, k, n, p);
    _rtest_rand_basis(B, type, D, sh, orient, state);
    _dtest_rand_matrix(A, 1 + n_randint(state, 3 * D + 4), state);

    const slong rk = nmod_poly_mat_reduce(R, Q, A, B, sh, orient);
    const slong rk_exp = (m == 0 || n == 0) ? 0 : nmod_poly_mat_rank(B);
    if (rk != rk_exp)
    {
        flint_printf("FAIL: rank %wd, expected %wd\n", rk, rk_exp);
        res = 0;
    }
    if (res && !_dtest_check_identity(A, Q, B, R))
    {
        flint_printf("FAIL: A != Q B + R\n");
        res = 0;
    }

    /* reference: Popov form, pivot degrees, schoolbook normal form */
    const slong r = _rtest_popov(P, piv, pdeg, B, sh, orient);
    if (res)
    {
        _rtest_normal_form(Rref, A, P, r, piv, pdeg, sh, orient);
        if (!nmod_poly_mat_equal(R, Rref))
        {
            flint_printf("FAIL: normal form differs from the reference\n");
            res = 0;
        }
        for (slong i = 0; i < k && res; i++)
            for (slong l = 0; l < r && res; l++)
                if (nmod_poly_degree(nmod_poly_mat_entry(R, i, piv[l])) >= pdeg[l])
                {
                    flint_printf("FAIL: degree in a pivot column\n");
                    res = 0;
                }
    }

    /* direct method on the Popov form */
    if (res)
    {
        nmod_poly_mat_t Pt, Q3;
        nmod_poly_mat_window_init(Pt, P, 0, 0, r, n);
        nmod_poly_mat_init(Q3, k, r, p);
        if (!nmod_poly_mat_reduce_with_pivots(R2, Q3, A, Pt, piv, pdeg)
            || !nmod_poly_mat_equal(R2, R) || !_dtest_check_identity(A, Q3, Pt, R2))
        {
            flint_printf("FAIL: reduce_with_pivots on the Popov form\n");
            res = 0;
        }
        nmod_poly_mat_clear(Q3);
        nmod_poly_mat_window_clear(Pt);
    }

    /* reduce_popov on the Popov form, reduce_weak_popov on a weak Popov
     * form (and reduce_popov on it, which may refuse it), both
     * orientations; then pivots which are not distinct, and zero rows */
    if (res && r > 0)
    {
        nmod_poly_mat_t Pt, W, Wt, Q3, At, Rt, Qt, Xt, PQ;
        slong * wpiv = flint_malloc(FLINT_MAX(m, 1) * sizeof(slong));
        nmod_poly_mat_window_init(Pt, P, 0, 0, r, n);
        nmod_poly_mat_init_set(W, B);
        nmod_poly_mat_weak_popov_iter(W, sh, NULL, wpiv, NULL, orient);
        nmod_poly_mat_window_init(Wt, W, 0, 0, r, n);
        nmod_poly_mat_init(Q3, k, r, p);
        _dtest_init_transpose(At, A);
        nmod_poly_mat_init(Rt, n, k, p);
        nmod_poly_mat_init(Qt, r, k, p);
        nmod_poly_mat_init(PQ, n, k, p);
        const orientation_t corient = (orient == ROW_LOWER) ? COL_UPPER : COL_LOWER;
        for (int which = 0; which < 3 && res; which++)
        {
            /* 0: popov on P, 1: weak_popov on W, 2: popov on W */
            const nmod_poly_mat_struct * M = (which == 0) ? Pt : Wt;
            int ok3 = (which == 1) ? nmod_poly_mat_reduce_weak_popov(R2, Q3, A, M, sh, orient)
                                   : nmod_poly_mat_reduce_popov(R2, Q3, A, M, sh, orient);
            if ((which < 2 && !ok3)
                || (ok3 && (!nmod_poly_mat_equal(R2, R) || !_dtest_check_identity(A, Q3, M, R2))))
            {
                flint_printf("FAIL: reduce_popov / reduce_weak_popov (%d)\n", which);
                res = 0;
            }
            /* column-wise, on the transposes */
            if (res && which < 2)
            {
                _dtest_init_transpose(Xt, M);
                ok3 = (which == 1) ? nmod_poly_mat_reduce_weak_popov(Rt, Qt, At, Xt, sh, corient)
                                   : nmod_poly_mat_reduce_popov(Rt, Qt, At, Xt, sh, corient);
                nmod_poly_mat_mul(PQ, Xt, Qt);
                nmod_poly_mat_add(PQ, PQ, Rt);
                nmod_poly_mat_t RtT;
                _dtest_init_transpose(RtT, Rt);
                if (!ok3 || !nmod_poly_mat_equal(RtT, R) || !nmod_poly_mat_equal(PQ, At))
                {
                    flint_printf("FAIL: reduce_popov / reduce_weak_popov column-wise (%d)\n", which);
                    res = 0;
                }
                nmod_poly_mat_clear(RtT);
                nmod_poly_mat_clear(Xt);
            }
        }
        if (res)
        {
            /* the first row of P repeated (r + 1 rows), then with a zero row */
            nmod_poly_mat_t P2;
            nmod_poly_mat_init(P2, r + 1, n, p);
            for (slong i = 0; i <= r; i++)
                for (slong j = 0; j < n; j++)
                    nmod_poly_set(nmod_poly_mat_entry(P2, i, j), nmod_poly_mat_entry(P, (i < r) ? i : 0, j));
            nmod_poly_mat_t Q4;
            nmod_poly_mat_init(Q4, k, r + 1, p);
            if (nmod_poly_mat_reduce_popov(R2, Q4, A, P2, sh, orient)
                || nmod_poly_mat_reduce_weak_popov(R2, Q4, A, P2, sh, orient))
                res = 0;
            for (slong j = 0; j < n; j++)
                nmod_poly_zero(nmod_poly_mat_entry(P2, r, j));
            if (nmod_poly_mat_reduce_popov(R2, Q4, A, P2, sh, orient)
                || nmod_poly_mat_reduce_weak_popov(R2, Q4, A, P2, sh, orient))
                res = 0;
            if (!res)
                flint_printf("FAIL: reduce_popov / reduce_weak_popov, invalid input accepted\n");
            nmod_poly_mat_clear(Q4);
            nmod_poly_mat_clear(P2);
        }
        nmod_poly_mat_clear(PQ);
        nmod_poly_mat_clear(Qt);
        nmod_poly_mat_clear(Rt);
        nmod_poly_mat_clear(At);
        nmod_poly_mat_clear(Q3);
        nmod_poly_mat_window_clear(Wt);
        nmod_poly_mat_window_clear(Pt);
        nmod_poly_mat_clear(W);
        flint_free(wpiv);
    }

    /* other options, Q only, R only, R aliasing A */
    if (res)
    {
        nmod_poly_mat_t T;
        nmod_poly_mat_init_set(T, A);
        for (slong o = 0; o < DTEST_NB_OPTIONS && res; o++)
            if (_nmod_poly_mat_reduce(R2, Q2, A, B, sh, orient, _dtest_options[o][0],
                                      _dtest_options[o][1]) != rk
                || !nmod_poly_mat_equal(R2, R) || !nmod_poly_mat_equal(Q2, Q))
            {
                flint_printf("FAIL: options (%d, %d)\n", _dtest_options[o][0], _dtest_options[o][1]);
                res = 0;
            }
        if (res && (nmod_poly_mat_reduce(NULL, Q2, A, B, sh, orient) != rk
            || !nmod_poly_mat_equal(Q2, Q)
            || nmod_poly_mat_reduce(R2, NULL, A, B, sh, orient) != rk
            || !nmod_poly_mat_equal(R2, R)
            || nmod_poly_mat_reduce(T, Q2, T, B, sh, orient) != rk
            || !nmod_poly_mat_equal(T, R) || !nmod_poly_mat_equal(Q2, Q)
            || nmod_poly_mat_reduce(NULL, NULL, A, B, sh, orient) != rk))
        {
            flint_printf("FAIL: variants (NULL outputs, aliasing)\n");
            res = 0;
        }
        if (res && m == n)
        {
            nmod_poly_mat_set(T, A);
            if (nmod_poly_mat_reduce(R2, T, T, B, sh, orient) != rk
                || !nmod_poly_mat_equal(R2, R) || !nmod_poly_mat_equal(T, Q))
            {
                flint_printf("FAIL: Q aliasing A\n");
                res = 0;
            }
        }
        nmod_poly_mat_clear(T);
    }

    /* same row space: U B */
    if (res && m > 0)
    {
        nmod_poly_mat_t U, UB;
        nmod_poly_mat_init(U, m, m, p);
        nmod_poly_mat_init(UB, m, n, p);
        _htest_rand_unimodular(U, 1 + n_randint(state, 3), state);
        nmod_poly_mat_mul(UB, U, B);
        if (nmod_poly_mat_reduce(R2, Q2, A, UB, sh, orient) != rk
            || !nmod_poly_mat_equal(R2, R) || !_dtest_check_identity(A, Q2, UB, R2))
        {
            flint_printf("FAIL: normal form modulo U B\n");
            res = 0;
        }
        nmod_poly_mat_clear(U);
        nmod_poly_mat_clear(UB);
    }

    /* column-wise orientation on the transposes */
    if (res)
    {
        nmod_poly_mat_t At, Bt, Rt, Qt, RtT, BQ;
        _dtest_init_transpose(At, A);
        _dtest_init_transpose(Bt, B);
        nmod_poly_mat_init(Rt, n, k, p);
        nmod_poly_mat_init(Qt, m, k, p);
        nmod_poly_mat_init(BQ, n, k, p);
        const orientation_t corient = (orient == ROW_LOWER) ? COL_UPPER : COL_LOWER;
        if (nmod_poly_mat_reduce(Rt, Qt, At, Bt, sh, corient) != rk)
            res = 0;
        else
        {
            _dtest_init_transpose(RtT, Rt);
            nmod_poly_mat_mul(BQ, Bt, Qt);
            nmod_poly_mat_add(BQ, BQ, Rt);
            res = nmod_poly_mat_equal(RtT, R) && nmod_poly_mat_equal(BQ, At);
            nmod_poly_mat_clear(RtT);
        }
        if (!res)
            flint_printf("FAIL: column-wise orientation\n");
        nmod_poly_mat_clear(At);
        nmod_poly_mat_clear(Bt);
        nmod_poly_mat_clear(Rt);
        nmod_poly_mat_clear(Qt);
        nmod_poly_mat_clear(BQ);
    }

    if (!res)
    {
        flint_printf("p = %wu, m = %wd, n = %wd, k = %wd, D = %wd, type = %d, orient = %d, "
                     "shift kind = %d\nB =\n", p, m, n, k, D, type, (int) orient, shkind);
        nmod_poly_mat_print_pretty(B, "x");
        flint_printf("A =\n");
        nmod_poly_mat_print_pretty(A, "x");
        if (sh != NULL)
        {
            flint_printf("shift = ");
            for (slong j = 0; j < n; j++)
                flint_printf("%wd ", shift[j]);
            flint_printf("\n");
        }
    }

    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(R);
    nmod_poly_mat_clear(P);
    nmod_poly_mat_clear(Rref);
    nmod_poly_mat_clear(Q2);
    nmod_poly_mat_clear(R2);
    flint_free(buf);
    return res;
}

TEST_FUNCTION_START(nmod_poly_mat_reduce, state)
{
    if (!_rtest_sage_examples())
        TEST_FUNCTION_FAIL("SageMath examples\n");

    for (slong iter = 0; iter < 500 * flint_test_multiplier(); iter++)
        if (!_rtest_random(state))
            TEST_FUNCTION_FAIL("iteration %wd\n", iter);

    /* reduce_with_pivots: singular leading matrix, and degree above the
     * pivot degree, are detected */
    {
        nmod_poly_mat_t A, B, R;
        const char * sA[] = {"x^3", "x^2", "1"};
        const char * sB[] = {"x", "x", "0", "x", "x", "1"};
        const slong piv[] = {0, 1};
        const slong pdeg[] = {1, 1};
        const slong pdeg2[] = {0, 1};
        _dtest_init_str(A, 1, 3, 7, sA);
        _dtest_init_str(B, 2, 3, 7, sB);
        _dtest_init_str(R, 1, 3, 7, NULL);
        if (nmod_poly_mat_reduce_with_pivots(R, NULL, A, B, piv, pdeg))
            TEST_FUNCTION_FAIL("reduce_with_pivots, singular leading matrix\n");
        if (nmod_poly_mat_reduce_with_pivots(R, NULL, A, B, piv, pdeg2))
            TEST_FUNCTION_FAIL("reduce_with_pivots, degree above the pivot degree\n");
        nmod_poly_mat_clear(A);
        nmod_poly_mat_clear(B);
        nmod_poly_mat_clear(R);
    }

    TEST_FUNCTION_END(state);
}
