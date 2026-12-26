/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* nmod_poly_mat_divrem_right_shifts, nmod_poly_mat_divrem_right,
 * nmod_poly_mat_divrem_left: the examples of the documentation of
 * SageMath's left_quo_rem, right_quo_rem, _right_quo_rem_reduced and
 * _right_quo_rem_solve (over GF(7)), with their expected output when the
 * division is specified uniquely; then random square matrices with given
 * shifts (column reduced, row reduced, shifted), Popov, non-reduced
 * nonsingular, singular, and rectangular matrices. */

#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/test_helpers.h>

#include "nmod_poly_mat_arith.h"  /* for nmod_poly_mat_mul_left_nmod_mat */
#include "nmod_poly_mat_division.h"
#include "division_test_utils.h"
#include "hermite_test_utils.h"  /* for _htest_rand_unimodular */

/*------------------------------------------------------------*/
/* SageMath examples                                          */
/*------------------------------------------------------------*/

/* (Q, R) is a valid right division of A by B (left: A = B Q + R, with
 * rdeg(R) < rdeg(B)) */
static int _dtest_sage_valid(int left, const nmod_poly_mat_t A, const nmod_poly_mat_t Q,
                             const nmod_poly_mat_t B, const nmod_poly_mat_t R)
{
    if (!left)
        return _dtest_check_identity(A, Q, B, R) && _dtest_check_degrees(R, B);
    nmod_poly_mat_t At, Bt, Qt, Rt;
    _dtest_init_transpose(At, A);
    _dtest_init_transpose(Bt, B);
    _dtest_init_transpose(Qt, Q);
    _dtest_init_transpose(Rt, R);
    const int valid = _dtest_check_identity(At, Qt, Bt, Rt) && _dtest_check_degrees(Rt, Bt);
    nmod_poly_mat_clear(At);
    nmod_poly_mat_clear(Bt);
    nmod_poly_mat_clear(Qt);
    nmod_poly_mat_clear(Rt);
    return valid;
}

/* A, B given; if Qs and Rs are given, the expected output (they may be
 * NULL); expected return value ok_exp; if exact, (Q, R) must be (Qs, Rs),
 * otherwise only checked to be a valid division (as well as Qs, Rs).
 * left: left division A = B Q + R. Returns 1 on success. */
static int _dtest_sage_case(const char * name, int left,
                            slong ra, slong ca, const char ** sA,
                            slong rb, slong cb, const char ** sB,
                            const char ** sQ, const char ** sR,
                            int ok_exp, int exact)
{
    const ulong p = 7;
    nmod_poly_mat_t A, B, Q, R, Qs, Rs;
    _dtest_init_str(A, ra, ca, p, sA);
    _dtest_init_str(B, rb, cb, p, sB);
    const slong rq = left ? cb : ra;
    const slong cq = left ? ca : rb;
    _dtest_init_str(Q, rq, cq, p, NULL);
    _dtest_init_str(R, ra, ca, p, NULL);
    _dtest_init_str(Qs, rq, cq, p, (sQ != NULL && rq * cq > 0) ? sQ : NULL);
    _dtest_init_str(Rs, ra, ca, p, (sR != NULL && ra * ca > 0) ? sR : NULL);

    int res = 1;
    const int ok = left ? nmod_poly_mat_divrem_left(Q, R, A, B)
                        : nmod_poly_mat_divrem_right(Q, R, A, B);
    if (ok != ok_exp)
    {
        flint_printf("FAIL (SageMath example %s): returned %d, expected %d\n", name, ok, ok_exp);
        res = 0;
    }
    else if (ok)
    {
        if (!_dtest_sage_valid(left, A, Q, B, R))
        {
            flint_printf("FAIL (SageMath example %s): invalid division\n", name);
            res = 0;
        }
        if (sQ != NULL && !_dtest_sage_valid(left, A, Qs, B, Rs))
        {
            flint_printf("FAIL (SageMath example %s): SageMath's output is not valid "
                         "(transcription?)\n", name);
            res = 0;
        }
        if (exact && !(nmod_poly_mat_equal(Q, Qs) && nmod_poly_mat_equal(R, Rs)))
        {
            flint_printf("FAIL (SageMath example %s): output differs from SageMath's\n", name);
            res = 0;
        }
        if (!res)
        {
            flint_printf("Q =\n");
            nmod_poly_mat_print_pretty(Q, "x");
            flint_printf("R =\n");
            nmod_poly_mat_print_pretty(R, "x");
        }
    }

    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(R);
    nmod_poly_mat_clear(Qs);
    nmod_poly_mat_clear(Rs);
    return res;
}

static int _dtest_sage_examples(void)
{
    int res = 1;

    /* right_quo_rem, _right_quo_rem_reduced, _right_quo_rem_solve */
    const char * A[] = {
        "3*x^3 + 3*x", "3*x^3 + 6*x + 5",   "2*x^3 + 2*x + 6",
        "2*x^3 + 4",   "6*x^3 + 5*x^2 + 1", "3*x^2 + 2*x + 2"};
    /* column reduced, uniform column degree */
    const char * B1[] = {
        "4*x^2 + 3*x + 3", "3*x^2 + 3*x + 1", "4*x^2 + x + 4",
        "6*x^2 + 2*x + 3", "4*x^2 + 3*x",     "3*x^2 + 4*x",
        "5*x^2 + 3*x + 6", "6*x^2 + x + 4",   "3*x^2 + 3*x + 2"};
    const char * Q1[] = {
        "4*x",     "x + 2", "6*x + 1",
        "4*x + 3", "x + 6", "3*x + 4"};
    const char * R1[] = {
        "x + 2",   "6*x + 1", "5*x + 4",
        "4*x + 2", "2*x + 3", "4*x + 3"};
    /* column reduced, column degree (1, 3, 2) (as written in the docstring
     * of _right_quo_rem_reduced, "4*x + 3*x + 3" is 3 and "6*x + 2*x + 3"
     * is x + 3) */
    const char * B2[] = {
        "3",     "3*x^3 + 3*x + 1", "4*x^2 + x + 4",
        "x + 3", "4*x^2 + 3*x",     "3*x^2 + 4*x",
        "6",     "6*x^3 + x + 4",   "3*x^2 + 3*x + 2"};
    const char * B2b[] = {
        "4*x + 3*x + 3", "3*x^3 + 3*x + 1", "4*x^2 + x + 4",
        "6*x + 2*x + 3", "4*x^2 + 3*x",     "3*x^2 + 4*x",
        "6",             "6*x^3 + x + 4",   "3*x^2 + 3*x + 2"};
    const char * Q2[] = {
        "2*x^2 + 4*x + 6", "3*x^2 + 5*x",   "6*x^2 + 3*x",
        "6*x^2 + 4*x + 1", "2*x^2 + x + 5", "4*x^2 + 6*x + 1"};
    const char * R2[] = {
        "3", "6",               "2*x + 3",
        "1", "5*x^2 + 2*x + 3", "6*x + 3"};
    /* nonsingular, not reduced */
    const char * B3[] = {
        "5",               "0",               "2*x + 6",
        "4*x",             "3*x^2 + 4*x + 5", "x + 1",
        "3*x^2 + 5*x + 2", "6*x^3 + 4*x + 6", "3"};
    const char * Q3[] = {
        "6*x^2 + 3*x",   "4*x^2 + 3*x + 1", "5*x + 1",
        "x^2 + 5*x + 5", "5*x^2 + 3*x + 5", "x + 2"};
    const char * R3[] = {
        "4*x + 5", "x^2 + 2*x + 1", "2",
        "6*x + 3", "5*x^2 + 6",     "3"};
    /* C = B3 stacked with B3[1,:] + B3[2,:] (4 x 3, full column rank) */
    const char * C3[] = {
        "5",                "0",                      "2*x + 6",
        "4*x",              "3*x^2 + 4*x + 5",        "x + 1",
        "3*x^2 + 5*x + 2",  "6*x^3 + 4*x + 6",        "3",
        "3*x^2 + 9*x + 2",  "6*x^3 + 3*x^2 + 8*x + 11", "x + 4"};
    const char * QC3[] = {
        "6*x^2 + 3*x",   "4*x^2 + 3*x + 1", "5*x + 1", "0",
        "x^2 + 5*x + 5", "5*x^2 + 3*x + 5", "x + 2",   "0"};
    /* D = B3 with last row B3[0,:] + B3[1,:] (singular) */
    const char * D3[] = {
        "5",       "0",               "2*x + 6",
        "4*x",     "3*x^2 + 4*x + 5", "x + 1",
        "4*x + 5", "3*x^2 + 4*x + 5", "3*x + 7"};
    /* B = [[x, x]], A = [[x, x + 2]] */
    const char * A4[] = {"x", "x + 2"};
    const char * B4[] = {"x", "x"};
    const char * Q4[] = {"1"};
    const char * R4[] = {"0", "2"};

    res &= _dtest_sage_case("right_quo_rem B1", 0, 2, 3, A, 3, 3, B1, Q1, R1, 1, 1);
    res &= _dtest_sage_case("right_quo_rem B2", 0, 2, 3, A, 3, 3, B2, Q2, R2, 1, 1);
    res &= _dtest_sage_case("_right_quo_rem_reduced B2", 0, 2, 3, A, 3, 3, B2b, Q2, R2, 1, 1);
    /* nonsingular B: the polynomial part of A B^{-1}, as in SageMath */
    res &= _dtest_sage_case("right_quo_rem B3", 0, 2, 3, A, 3, 3, B3, Q3, R3, 1, 1);
    /* full column rank, more rows than columns: SageMath solves X C = A;
     * here, normal form: valid, compared below */
    res &= _dtest_sage_case("right_quo_rem C3", 0, 2, 3, A, 4, 3, C3, QC3, R3, 1, 0);
    /* B3[:2,:] (full row rank, 2 x 3) and D3 (singular): no division */
    res &= _dtest_sage_case("right_quo_rem B3[:2,:]", 0, 2, 3, A, 2, 3, B3, NULL, NULL, 0, 0);
    res &= _dtest_sage_case("right_quo_rem D3", 0, 2, 3, A, 3, 3, D3, NULL, NULL, 0, 0);
    /* 1 x 2: normal form */
    res &= _dtest_sage_case("right_quo_rem [x, x]", 0, 1, 2, A4, 1, 2, B4, Q4, R4, 1, 1);

    /* the other valid division for B3 given in SageMath's documentation */
    {
        const char * Q3b[] = {
            "6*x^2 + 3*x + 1", "4*x^2 + 3*x + 6", "5*x + 1",
            "x^2 + 5*x + 3",   "5*x^2 + 3*x + 2", "x + 2"};
        const char * R3b[] = {
            "5*x",     "3*x + 4", "5",
            "4*x + 6", "5*x",     "4"};
        nmod_poly_mat_t AA, BB, QQ, RR;
        _dtest_init_str(AA, 2, 3, 7, A);
        _dtest_init_str(BB, 3, 3, 7, B3);
        _dtest_init_str(QQ, 2, 3, 7, Q3b);
        _dtest_init_str(RR, 2, 3, 7, R3b);
        if (!_dtest_check_identity(AA, QQ, BB, RR) || !_dtest_check_degrees(RR, BB)
            || _dtest_check_strictly_proper(RR, BB) != 0)
        {
            flint_printf("FAIL (SageMath example B3, second division): should be valid, "
                         "and R B^{-1} should not be strictly proper\n");
            res = 0;
        }
        nmod_poly_mat_clear(AA);
        nmod_poly_mat_clear(BB);
        nmod_poly_mat_clear(QQ);
        nmod_poly_mat_clear(RR);
    }

    /* left_quo_rem: A (3 x 2) = B Q + R, B row reduced (B^T = B2) */
    {
        const char * AL[] = {
            "3*x^3 + 3*x",     "2*x^3 + 4",
            "3*x^3 + 6*x + 5", "6*x^3 + 5*x^2 + 1",
            "2*x^3 + 2*x + 6", "3*x^2 + 2*x + 2"};
        const char * BL[] = {
            "3",               "x + 3",       "6",
            "3*x^3 + 3*x + 1", "4*x^2 + 3*x", "6*x^3 + x + 4",
            "4*x^2 + x + 4",   "3*x^2 + 4*x", "3*x^2 + 3*x + 2"};
        const char * QL[] = {
            "2*x^2 + 4*x + 6", "6*x^2 + 4*x + 1",
            "3*x^2 + 5*x",     "2*x^2 + x + 5",
            "6*x^2 + 3*x",     "4*x^2 + 6*x + 1"};
        const char * RL[] = {
            "3",       "1",
            "6",       "5*x^2 + 2*x + 3",
            "2*x + 3", "6*x + 3"};
        /* A[:2,:] by B[:2,:] (2 x 3): SageMath's quotient (one of several) */
        const char * QL2[] = {
            "3*x + 3",     "2*x + 1",
            "3*x^2 + 5*x", "2*x^2 + x + 5",
            "0",           "0"};
        const char * RL2[] = {
            "5",             "0",
            "4*x^2 + x + 2", "4*x^2 + x"};
        /* B[:,:2] (3 x 2) */
        const char * BL3[] = {
            "3",               "x + 3",
            "3*x^3 + 3*x + 1", "4*x^2 + 3*x",
            "4*x^2 + x + 4",   "3*x^2 + 4*x"};
        res &= _dtest_sage_case("left_quo_rem", 1, 3, 2, AL, 3, 3, BL, QL, RL, 1, 1);
        res &= _dtest_sage_case("left_quo_rem A[:2,:], B[:2,:]", 1, 2, 2, AL, 2, 3, BL, QL2, RL2, 1, 0);
        res &= _dtest_sage_case("left_quo_rem B[:,:2]", 1, 3, 2, AL, 3, 2, BL3, NULL, NULL, 0, 0);
    }

    /* TESTS of right_quo_rem: degenerate dimensions */
    {
        const char * I3[] = {"1", "0", "0", "0", "1", "0", "0", "0", "1"};
        const char * O43[] = {"1", "1", "1", "1", "1", "1", "1", "1", "1", "1", "1", "1"};
        res &= _dtest_sage_case("TESTS 0x3 by 0x3", 0, 0, 3, NULL, 0, 3, NULL, NULL, NULL, 1, 1);
        res &= _dtest_sage_case("TESTS 0x3 by I3", 0, 0, 3, NULL, 3, 3, I3, NULL, NULL, 1, 1);
        res &= _dtest_sage_case("TESTS 0x3 by ones 4x3", 0, 0, 3, NULL, 4, 3, O43, NULL, NULL, 1, 1);
        res &= _dtest_sage_case("TESTS 3x0 by 4x0", 0, 3, 0, NULL, 4, 0, NULL, NULL, NULL, 1, 1);
        res &= _dtest_sage_case("TESTS 0x0 by 0x0", 0, 0, 0, NULL, 0, 0, NULL, NULL, NULL, 1, 1);
    }

    return res;
}

/*------------------------------------------------------------*/
/* random instances                                           */
/*------------------------------------------------------------*/

/* checks the outputs of the variants against (Q, R) = divrem_right(A, B)
 * with return value ok: other options (full product, no grouping), Q or R
 * only, aliasing of A, left division of the transposes; Q and R are not
 * modified on failure */
static int _dtest_variants(const nmod_poly_mat_t A, const nmod_poly_mat_t B,
                           const nmod_poly_mat_t Q, const nmod_poly_mat_t R, int ok,
                           flint_rand_t state)
{
    const slong k = A->r, n = A->c, m = B->r;
    const ulong p = A->modulus;
    nmod_poly_mat_t Q2, R2, Z, T, At, Bt, Ql, Rl;
    int res = 1;
    nmod_poly_mat_init(Q2, k, m, p);
    nmod_poly_mat_init(R2, k, n, p);
    nmod_poly_mat_init(Z, k, m, p);

    /* other options */
    for (slong o = 0; o < DTEST_NB_OPTIONS && res; o++)
    {
        nmod_poly_mat_randtest(Q2, state, 3);
        nmod_poly_mat_randtest(R2, state, 3);
        nmod_poly_mat_set(Z, Q2);
        nmod_poly_mat_init_set(T, R2);
        if (_nmod_poly_mat_divrem_right(Q2, R2, A, B, _dtest_options[o][0], _dtest_options[o][1], 1, NULL) != ok)
            res = 0;
        else if (ok && !(nmod_poly_mat_equal(Q2, Q) && nmod_poly_mat_equal(R2, R)))
            res = 0;
        else if (!ok && !(nmod_poly_mat_equal(Q2, Z) && nmod_poly_mat_equal(R2, T)))
            res = 0;  /* modified on failure */
        nmod_poly_mat_clear(T);
        if (!res)
            flint_printf("FAIL: options (%d, %d), or outputs modified on failure\n",
                         _dtest_options[o][0], _dtest_options[o][1]);
    }

    /* Q only, R only */
    if (res && ok)
    {
        if (!nmod_poly_mat_divrem_right(Q2, NULL, A, B) || !nmod_poly_mat_equal(Q2, Q)
            || !nmod_poly_mat_divrem_right(NULL, R2, A, B) || !nmod_poly_mat_equal(R2, R))
        {
            flint_printf("FAIL: Q only or R only\n");
            res = 0;
        }
    }

    /* aliasing: R and A, Q and A (square case) */
    if (res && ok)
    {
        nmod_poly_mat_init_set(T, A);
        if (!nmod_poly_mat_divrem_right(Q2, T, T, B) || !nmod_poly_mat_equal(T, R)
            || !nmod_poly_mat_equal(Q2, Q))
        {
            flint_printf("FAIL: R aliasing A\n");
            res = 0;
        }
        if (res && m == n)
        {
            nmod_poly_mat_set(T, A);
            if (!nmod_poly_mat_divrem_right(T, R2, T, B) || !nmod_poly_mat_equal(T, Q)
                || !nmod_poly_mat_equal(R2, R))
            {
                flint_printf("FAIL: Q aliasing A\n");
                res = 0;
            }
        }
        nmod_poly_mat_clear(T);
    }

    /* left division of the transposes */
    if (res)
    {
        _dtest_init_transpose(At, A);
        _dtest_init_transpose(Bt, B);
        nmod_poly_mat_init(Ql, m, k, p);
        nmod_poly_mat_init(Rl, n, k, p);
        const int okl = nmod_poly_mat_divrem_left(Ql, Rl, At, Bt);
        if (okl != ok)
            res = 0;
        else if (ok)
        {
            nmod_poly_mat_t QlT, RlT;
            _dtest_init_transpose(QlT, Ql);
            _dtest_init_transpose(RlT, Rl);
            res = nmod_poly_mat_equal(QlT, Q) && nmod_poly_mat_equal(RlT, R);
            nmod_poly_mat_clear(QlT);
            nmod_poly_mat_clear(RlT);
        }
        if (!res)
            flint_printf("FAIL: left division of the transposes\n");
        nmod_poly_mat_clear(At);
        nmod_poly_mat_clear(Bt);
        nmod_poly_mat_clear(Ql);
        nmod_poly_mat_clear(Rl);
    }

    nmod_poly_mat_clear(Q2);
    nmod_poly_mat_clear(R2);
    nmod_poly_mat_clear(Z);
    return res;
}

/* A (k x n) = C B + R0, with C random and R0 random such that
 * deg(R0[:,j]) < cdeg(B)[j] (R0[:,j] zero if B[:,j] is zero): a division
 * with remainder of A by B exists */
static void _dtest_rand_divisible(nmod_poly_mat_t A, const nmod_poly_mat_t B, slong len,
                                  flint_rand_t state)
{
    const slong n = B->c;
    slong * clen = flint_malloc(FLINT_MAX(n, 1) * sizeof(slong));
    nmod_poly_mat_column_degree(clen, B, NULL);
    for (slong j = 0; j < n; j++)
        clen[j] = FLINT_MAX(clen[j], 0);
    nmod_poly_mat_t C, R0;
    nmod_poly_mat_init(C, A->r, B->r, A->modulus);
    nmod_poly_mat_init(R0, A->r, n, A->modulus);
    _dtest_rand_matrix(C, len, state);
    nmod_poly_mat_rand_column_degree(R0, state, clen);
    nmod_poly_mat_mul(A, C, B);
    nmod_poly_mat_add(A, A, R0);
    nmod_poly_mat_clear(C);
    nmod_poly_mat_clear(R0);
    flint_free(clen);
}

/* random m x m matrix B, of type:
 *  0: column reduced, shifts rs = 0, cs >= 0 possibly unbalanced
 *  1: general shifts rs, cs, or row reduced (cs = 0)
 *  2: Popov (ROW_LOWER), random shift (in sh), shifts rs = 0, cs = pivdeg
 *  3: U B0, 4: B0 V, with B0 of type 0 or 1 and U, V random unimodular
 *  5: singular (rank < m), possibly with zero rows or columns
 *  6: FLINT's randtest (random lengths)
 * returns 1 if rs, cs are shifts for which B was generated (types 0, 1, 2);
 * sets *popov to 1 for type 2 */
static int _dtest_rand_square(nmod_poly_mat_t B, slong * rs, slong * cs, slong * sh,
                              int * popov, slong D, int type, flint_rand_t state)
{
    const slong m = B->r;
    int shifts = 0;
    *popov = 0;
    if (type <= 1)
    {
        _dtest_rand_shift_vectors(rs, cs, m, D, (type == 0) ? 1 : 2 * n_randint(state, 2), state);
        _dtest_rand_shifted(B, rs, cs, state);
        shifts = 1;
    }
    else if (type == 2)
    {
        for (slong j = 0; j < m; j++)
        {
            rs[j] = 0;
            cs[j] = (n_randint(state, 4) == 0) ? (slong) n_randint(state, 4 * D + 1)
                                                : (slong) n_randint(state, D + 1);
            sh[j] = (slong) n_randint(state, 4 * D + 1) - 2 * D;
        }
        nmod_poly_mat_rand_popov(B, state, NULL, cs, sh, ROW_LOWER);
        shifts = 1;
        *popov = 1;
    }
    else if (type <= 4)
    {
        nmod_poly_mat_t U;
        nmod_poly_mat_init(U, m, m, B->modulus);
        _dtest_rand_shift_vectors(rs, cs, m, D, n_randint(state, 3), state);
        _dtest_rand_shifted(B, rs, cs, state);
        _htest_rand_unimodular(U, 1 + n_randint(state, 3), state);
        if (type == 3)
            nmod_poly_mat_mul(B, U, B);
        else
            nmod_poly_mat_mul(B, B, U);
        nmod_poly_mat_clear(U);
    }
    else if (type == 5)
    {
        if (m > 0)
        {
            _dtest_rand_low_rank(B, n_randint(state, m), D + 1, state);
            if (n_randint(state, 3) == 0)
            {
                const slong l = n_randint(state, m);
                for (slong i = 0; i < m; i++)
                    nmod_poly_zero(n_randint(state, 2) ? nmod_poly_mat_entry(B, l, i)
                                                       : nmod_poly_mat_entry(B, i, l));
            }
        }
    }
    else
        nmod_poly_mat_randtest(B, state, D + 1);
    return shifts;
}

static int _dtest_square(flint_rand_t state)
{
    const ulong p = _dtest_rand_prime(state);
    const slong m = n_randint(state, 7);
    const slong k = n_randint(state, 6);
    const slong D = n_randint(state, 7);
    const int type = n_randint(state, 7);
    slong * buf = flint_malloc((3 * FLINT_MAX(m, 1)) * sizeof(slong));
    slong * rs = buf, * cs = buf + FLINT_MAX(m, 1), * sh = buf + 2 * FLINT_MAX(m, 1);
    nmod_poly_mat_t A, B, Q, R, Qw, Rw, Q2, R2;
    int popov, res = 1;

    nmod_poly_mat_init(B, m, m, p);
    nmod_poly_mat_init(A, k, m, p);
    nmod_poly_mat_init(Q, k, m, p);
    nmod_poly_mat_init(R, k, m, p);
    nmod_poly_mat_init(Qw, k, m, p);
    nmod_poly_mat_init(Rw, k, m, p);
    nmod_poly_mat_init(Q2, k, m, p);
    nmod_poly_mat_init(R2, k, m, p);
    const int shifts = _dtest_rand_square(B, rs, cs, sh, &popov, D, type, state);
    const slong dB = nmod_poly_mat_degree(B);
    if (n_randint(state, 4) == 0)
        _dtest_rand_divisible(A, B, 1 + n_randint(state, 2 * D + 3), state);
    else
        _dtest_rand_matrix(A, 1 + n_randint(state, FLINT_MAX(dB, 0) + 2 * D + 3), state);

    const int nonsing = _dtest_is_nonsingular(B);

    /* shifts, and for Popov B also its shifted row degree */
    int okw = 0;
    if (shifts)
    {
        const int valid = _dtest_shifts_valid(B, rs, cs);
        nmod_poly_mat_randtest(Qw, state, 3);
        nmod_poly_mat_randtest(Rw, state, 3);
        nmod_poly_mat_set(Q2, Qw);
        nmod_poly_mat_set(R2, Rw);
        okw = nmod_poly_mat_divrem_right_shifts(Qw, Rw, A, B, rs, cs);
        if (okw != valid)
        {
            flint_printf("FAIL: divrem_right_shifts returned %d, expected %d\n", okw, valid);
            res = 0;
        }
        else if (!okw && !(nmod_poly_mat_equal(Qw, Q2) && nmod_poly_mat_equal(Rw, R2)))
        {
            flint_printf("FAIL: divrem_right_shifts, outputs modified on failure\n");
            res = 0;
        }
        else if (okw && !(_dtest_check_identity(A, Qw, B, Rw) && _dtest_check_degrees(Rw, B)
                          && _dtest_check_strictly_proper(Rw, B) == 1))
        {
            flint_printf("FAIL: divrem_right_shifts, invalid output\n");
            res = 0;
        }
        /* remainder by full product, Q only, R only, R or Q aliasing A */
        if (res && okw)
        {
            nmod_poly_mat_t T;
            nmod_poly_mat_init_set(T, A);
            if (!_nmod_poly_mat_divrem_right_shifts(Q2, R2, A, B, rs, cs, -1, 0)
                || !nmod_poly_mat_equal(Q2, Qw) || !nmod_poly_mat_equal(R2, Rw)
                || !nmod_poly_mat_divrem_right_shifts(Q2, NULL, A, B, rs, cs)
                || !nmod_poly_mat_equal(Q2, Qw)
                || !nmod_poly_mat_divrem_right_shifts(NULL, T, T, B, rs, cs)
                || !nmod_poly_mat_equal(T, Rw)
                || (nmod_poly_mat_set(T, A), !_nmod_poly_mat_divrem_right_shifts(T, R2, T, B, rs, cs, n_randint(state, 3), -1))
                || !nmod_poly_mat_equal(T, Qw) || !nmod_poly_mat_equal(R2, Rw))
            {
                flint_printf("FAIL: divrem_right_shifts variants\n");
                res = 0;
            }
            nmod_poly_mat_clear(T);
        }
        /* same result for the shifts rs + v, cs - v (including constant
         * nonzero rs), with all methods */
        if (res && okw)
        {
            const slong v = (slong) n_randint(state, 11) - 5;
            for (slong i = 0; i < m; i++)
            {
                rs[i] += v;
                cs[i] -= v;
            }
            for (int method = -1; method <= 2 && res; method++)
                if (!_nmod_poly_mat_divrem_right_shifts(Q2, R2, A, B, rs, cs, method, -1)
                    || !nmod_poly_mat_equal(Q2, Qw) || !nmod_poly_mat_equal(R2, Rw)
                    || !_nmod_poly_mat_divrem_right_shifts(Q2, NULL, A, B, rs, cs, method, -1)
                    || !nmod_poly_mat_equal(Q2, Qw))
                {
                    flint_printf("FAIL: divrem_right_shifts, shifts translated by %wd, method %d\n",
                                 v, method);
                    res = 0;
                }
            for (slong i = 0; i < m; i++)
            {
                rs[i] -= v;
                cs[i] += v;
            }
        }
        if (res && popov)
        {
            /* B is sh-Popov: shifts rdeg_sh(B), -sh */
            slong * rs2 = flint_malloc(2 * FLINT_MAX(m, 1) * sizeof(slong));
            slong * cs2 = rs2 + FLINT_MAX(m, 1);
            nmod_poly_mat_row_degree(rs2, B, sh);
            for (slong j = 0; j < m; j++)
                cs2[j] = -sh[j];
            if (!nmod_poly_mat_divrem_right_shifts(Q2, R2, A, B, rs2, cs2)
                || !nmod_poly_mat_equal(Q2, Qw) || !nmod_poly_mat_equal(R2, Rw))
            {
                flint_printf("FAIL: divrem_right_shifts for the shifted row degree of Popov B\n");
                res = 0;
            }
            flint_free(rs2);
        }
    }

    /* right division */
    const int ok = nmod_poly_mat_divrem_right(Q, R, A, B);
    if (res && nonsing && !ok)
    {
        flint_printf("FAIL: divrem_right failed for nonsingular B\n");
        res = 0;
    }
    if (res && ok && !(_dtest_check_identity(A, Q, B, R) && _dtest_check_degrees(R, B)))
    {
        flint_printf("FAIL: divrem_right, invalid output\n");
        res = 0;
    }
    if (res && nonsing && _dtest_check_strictly_proper(R, B) != 1)
    {
        flint_printf("FAIL: divrem_right, R B^{-1} not strictly proper\n");
        res = 0;
    }
    if (res && okw && !(nmod_poly_mat_equal(Q, Qw) && nmod_poly_mat_equal(R, Rw)))
    {
        flint_printf("FAIL: divrem_right and divrem_right_shifts differ\n");
        res = 0;
    }

    /* nonsingular: A + C B gives Q + C and R; singular: C B + R0 with R0
     * reduced must succeed */
    if (res && m > 0)
    {
        nmod_poly_mat_t C, A2;
        nmod_poly_mat_init(C, k, m, p);
        nmod_poly_mat_init(A2, k, m, p);
        if (nonsing)
        {
            _dtest_rand_matrix(C, 1 + n_randint(state, 4), state);
            nmod_poly_mat_mul(A2, C, B);
            nmod_poly_mat_add(A2, A2, A);
            nmod_poly_mat_add(C, C, Q);
            if (!nmod_poly_mat_divrem_right(Q2, R2, A2, B)
                || !nmod_poly_mat_equal(Q2, C) || !nmod_poly_mat_equal(R2, R))
            {
                flint_printf("FAIL: divrem_right of A + C B\n");
                res = 0;
            }
        }
        else
        {
            _dtest_rand_divisible(A2, B, 1 + n_randint(state, 4), state);
            if (!nmod_poly_mat_divrem_right(Q2, R2, A2, B)
                || !_dtest_check_identity(A2, Q2, B, R2) || !_dtest_check_degrees(R2, B))
            {
                flint_printf("FAIL: divrem_right, singular B, divisible A\n");
                res = 0;
            }
        }
        nmod_poly_mat_clear(C);
        nmod_poly_mat_clear(A2);
    }

    if (res)
        res = _dtest_variants(A, B, Q, R, ok, state);

    if (!res)
    {
        flint_printf("p = %wu, m = %wd, k = %wd, D = %wd, type = %d\nB =\n", p, m, k, D, type);
        nmod_poly_mat_print_pretty(B, "x");
        flint_printf("A =\n");
        nmod_poly_mat_print_pretty(A, "x");
    }

    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(R);
    nmod_poly_mat_clear(Qw);
    nmod_poly_mat_clear(Rw);
    nmod_poly_mat_clear(Q2);
    nmod_poly_mat_clear(R2);
    flint_free(buf);
    return res;
}

/* rectangular B (m x n), of type: 0 random, 1 low rank, 2 Popov (ROW_LOWER,
 * if m <= n), 3 random with zero columns */
static int _dtest_rectangular(flint_rand_t state)
{
    const ulong p = _dtest_rand_prime(state);
    const slong m = n_randint(state, 7);
    const slong n = n_randint(state, 7);
    const slong k = n_randint(state, 6);
    const slong D = n_randint(state, 7);
    int type = n_randint(state, 4);
    nmod_poly_mat_t A, B, Q, R;
    int res = 1;

    nmod_poly_mat_init(B, m, n, p);
    nmod_poly_mat_init(A, k, n, p);
    nmod_poly_mat_init(Q, k, m, p);
    nmod_poly_mat_init(R, k, n, p);

    if (type == 2 && m > n)
        type = 0;
    if (type == 0 || type == 3)
    {
        _dtest_rand_matrix(B, D + 1, state);
        if (type == 3)
            for (slong j = 0; j < n; j++)
                if (n_randint(state, 3) == 0)
                    for (slong i = 0; i < m; i++)
                        nmod_poly_zero(nmod_poly_mat_entry(B, i, j));
    }
    else if (type == 1)
        _dtest_rand_low_rank(B, n_randint(state, FLINT_MIN(m, n) + 1), D + 1, state);
    else
    {
        /* m <= n distinct increasing pivots, random degrees and shift */
        slong * piv = flint_malloc((2 * FLINT_MAX(m, 1) + FLINT_MAX(n, 1)) * sizeof(slong));
        slong * pdeg = piv + FLINT_MAX(m, 1);
        slong * sh = pdeg + FLINT_MAX(m, 1);
        for (slong i = 0, j = 0; i < m; j++)
            if ((slong) n_randint(state, n - j) < m - i)
                piv[i++] = j;
        for (slong i = 0; i < m; i++)
            pdeg[i] = n_randint(state, D + 1);
        for (slong j = 0; j < n; j++)
            sh[j] = (slong) n_randint(state, 2 * D + 1) - D;
        nmod_poly_mat_rand_popov(B, state, piv, pdeg, sh, ROW_LOWER);
        flint_free(piv);
    }

    const int divisible = n_randint(state, 2);
    if (divisible)
        _dtest_rand_divisible(A, B, 1 + n_randint(state, 2 * D + 3), state);
    else
        _dtest_rand_matrix(A, 1 + n_randint(state, 3 * D + 3), state);

    const int ok = nmod_poly_mat_divrem_right(Q, R, A, B);
    if (divisible && !ok)
    {
        flint_printf("FAIL: divrem_right failed while a division exists\n");
        res = 0;
    }
    if (res && ok && !(_dtest_check_identity(A, Q, B, R) && _dtest_check_degrees(R, B)))
    {
        flint_printf("FAIL: divrem_right, invalid output\n");
        res = 0;
    }
    if (res)
        res = _dtest_variants(A, B, Q, R, ok, state);

    if (!res)
    {
        flint_printf("p = %wu, m = %wd, n = %wd, k = %wd, D = %wd, type = %d\nB =\n",
                     p, m, n, k, D, type);
        nmod_poly_mat_print_pretty(B, "x");
        flint_printf("A =\n");
        nmod_poly_mat_print_pretty(A, "x");
    }

    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(R);
    return res;
}

/* strongly unbalanced degrees: lengths in classes far apart, beyond the
 * constant 32 below which the rows and columns are not split into groups */
static slong _dtest_rand_class_length(flint_rand_t state)
{
    switch (n_randint(state, 5))
    {
        case 0: return 0;
        case 1: return 1 + n_randint(state, 8);
        case 2: return 30 + n_randint(state, 16);
        case 3: return 60 + n_randint(state, 31);
        default: return 130 + n_randint(state, 71);
    }
}

/* several groups of rows of A (quotient lengths) and of columns of B
 * (column degrees): the computation by groups (options (0, 2), the default)
 * must give the same output as without groups, with one low product or with
 * full products; for divrem_right_shifts, divrem_right and reduce_with_pivots
 * (with columns outside the pivots) */
static int _dtest_grouped(flint_rand_t state)
{
    const ulong p = _dtest_rand_prime(state);
    const slong m = 1 + n_randint(state, 4);
    const slong k = 1 + n_randint(state, 5);
    const slong e = n_randint(state, 3);  /* columns outside the pivots */
    const int colred = n_randint(state, 2);
    slong * buf = flint_malloc((4 * m + k + e) * sizeof(slong));
    slong * rs = buf, * cs = buf + m, * piv = buf + 2 * m;
    slong * rlen = buf + 3 * m;
    slong * sh = rlen + k;  /* m + e entries */
    nmod_poly_mat_t A, B, Q, R, Q2, R2;
    int res = 1;

    for (slong j = 0; j < m; j++)
    {
        cs[j] = _dtest_rand_class_length(state);
        rs[j] = colred ? 0 : (slong) n_randint(state, 7) - 3;
        if (rs[j] + cs[j] < 0)
            cs[j] = -rs[j];
    }
    if (colred && m > 1 && n_randint(state, 3) == 0)
    {
        /* Hermite-like: (0, ..., 0, D) */
        for (slong j = 0; j < m - 1; j++)
            cs[j] = 0;
        cs[m - 1] = 60 * m + n_randint(state, 40);
    }
    for (slong i = 0; i < k; i++)
        rlen[i] = _dtest_rand_class_length(state);

    nmod_poly_mat_init(B, m, m, p);
    nmod_poly_mat_init(A, k, m, p);
    nmod_poly_mat_init(Q, k, m, p);
    nmod_poly_mat_init(R, k, m, p);
    nmod_poly_mat_init(Q2, k, m, p);
    nmod_poly_mat_init(R2, k, m, p);
    _dtest_rand_shifted(B, rs, cs, state);
    /* deg(A[i,j]) about rlen[i] + cs[j] + min(rs), so that the quotient
     * length of row i is about rlen[i] */
    {
        slong minrw = rs[0];
        for (slong j = 1; j < m; j++)
            minrw = FLINT_MIN(minrw, rs[j]);
        for (slong i = 0; i < k; i++)
            for (slong j = 0; j < m; j++)
            {
                const slong len = rlen[i] + cs[j] + minrw;
                if (len > 0)
                    nmod_poly_rand(nmod_poly_mat_entry(A, i, j), state, len);
            }
    }

    /* divrem_right_shifts; the outputs are filled with garbage before each call,
     * to detect entries which are not written */
    nmod_poly_mat_randtest(Q, state, 3);
    nmod_poly_mat_randtest(R, state, 3);
    const int ok = _nmod_poly_mat_divrem_right_shifts(Q, R, A, B, rs, cs, 0, 2);
    if (ok != _dtest_shifts_valid(B, rs, cs))
    {
        flint_printf("FAIL: grouped divrem_right_shifts, return value\n");
        res = 0;
    }
    if (res && ok && !(_dtest_check_identity(A, Q, B, R) && _dtest_check_degrees(R, B)))
    {
        flint_printf("FAIL: grouped divrem_right_shifts, invalid output\n");
        res = 0;
    }
    for (slong o = 0; o < DTEST_NB_OPTIONS && res; o++)
    {
        nmod_poly_mat_randtest(Q2, state, 3);
        nmod_poly_mat_randtest(R2, state, 3);
        if (_nmod_poly_mat_divrem_right_shifts(Q2, R2, A, B, rs, cs, _dtest_options[o][0],
                                          _dtest_options[o][1]) != ok
            || (ok && !(nmod_poly_mat_equal(Q2, Q) && nmod_poly_mat_equal(R2, R))))
        {
            flint_printf("FAIL: grouped divrem_right_shifts, options (%d, %d)\n",
                         _dtest_options[o][0], _dtest_options[o][1]);
            res = 0;
        }
    }

    /* divrem_right: same result when B is nonsingular */
    if (res && ok)
    {
        nmod_poly_mat_randtest(R2, state, 3);
        for (slong o = 0; o < DTEST_NB_OPTIONS && res; o++)
            if (!_nmod_poly_mat_divrem_right(Q2, R2, A, B, _dtest_options[o][0], _dtest_options[o][1], 1, NULL)
                || !nmod_poly_mat_equal(Q2, Q) || !nmod_poly_mat_equal(R2, R))
            {
                flint_printf("FAIL: grouped divrem_right, options (%d, %d)\n",
                             _dtest_options[o][0], _dtest_options[o][1]);
                res = 0;
            }
        if (res && (!nmod_poly_mat_divrem_right(Q2, R2, A, B)
                    || !nmod_poly_mat_equal(Q2, Q) || !nmod_poly_mat_equal(R2, R)))
        {
            flint_printf("FAIL: grouped divrem_right\n");
            res = 0;
        }
    }

    /* reduce_with_pivots: B in the columns piv of an m x (m + e) matrix, the
     * other columns random (rs = 0 only); the pivot columns of R are those
     * of the division, the other ones A - Q Bx */
    if (res && ok && colred)
    {
        const slong n = m + e;
        nmod_poly_mat_t Bx, Ax, Rx, Rx2, Qx;
        nmod_poly_mat_init(Bx, m, n, p);
        nmod_poly_mat_init(Ax, k, n, p);
        nmod_poly_mat_init(Rx, k, n, p);
        nmod_poly_mat_init(Rx2, k, n, p);
        nmod_poly_mat_init(Qx, k, m, p);
        for (slong j = 0; j < n; j++)
            sh[j] = j;
        for (slong j = 0; j < n; j++)
        {
            const slong t = j + n_randint(state, n - j);
            FLINT_SWAP(slong, sh[j], sh[t]);
        }
        for (slong l = 0; l < m; l++)
            piv[l] = sh[l];
        _dtest_rand_matrix(Bx, 1 + _dtest_rand_class_length(state), state);
        _dtest_rand_matrix(Ax, 1 + _dtest_rand_class_length(state), state);
        for (slong l = 0; l < m; l++)
            for (slong i = 0; i < m; i++)
                nmod_poly_set(nmod_poly_mat_entry(Bx, i, piv[l]), nmod_poly_mat_entry(B, i, l));
        for (slong l = 0; l < m; l++)
            for (slong i = 0; i < k; i++)
                nmod_poly_set(nmod_poly_mat_entry(Ax, i, piv[l]), nmod_poly_mat_entry(A, i, l));
        nmod_poly_mat_randtest(Rx, state, 3);
        nmod_poly_mat_randtest(Rx2, state, 3);
        if (!_nmod_poly_mat_reduce_with_pivots(Rx, Qx, Ax, Bx, piv, cs, 0, 2)
            || !nmod_poly_mat_equal(Qx, Q) || !_dtest_check_identity(Ax, Qx, Bx, Rx))
        {
            flint_printf("FAIL: grouped reduce_with_pivots\n");
            res = 0;
        }
        for (slong l = 0; l < m && res; l++)
            for (slong i = 0; i < k && res; i++)
                if (!nmod_poly_equal(nmod_poly_mat_entry(Rx, i, piv[l]), nmod_poly_mat_entry(R, i, l)))
                {
                    flint_printf("FAIL: grouped reduce_with_pivots, pivot columns\n");
                    res = 0;
                }
        for (slong o = 0; o < DTEST_NB_OPTIONS && res; o++)
            if (!_nmod_poly_mat_reduce_with_pivots(Rx2, Q2, Ax, Bx, piv, cs, _dtest_options[o][0],
                                                   _dtest_options[o][1])
                || !nmod_poly_mat_equal(Rx2, Rx) || !nmod_poly_mat_equal(Q2, Qx))
            {
                flint_printf("FAIL: grouped reduce_with_pivots, options (%d, %d)\n",
                             _dtest_options[o][0], _dtest_options[o][1]);
                res = 0;
            }
        nmod_poly_mat_clear(Bx);
        nmod_poly_mat_clear(Ax);
        nmod_poly_mat_clear(Rx);
        nmod_poly_mat_clear(Rx2);
        nmod_poly_mat_clear(Qx);
    }

    if (!res)
    {
        flint_printf("p = %wu, m = %wd, k = %wd, e = %wd, colred = %d\nrw = ", p, m, k, e, colred);
        for (slong j = 0; j < m; j++)
            flint_printf("%wd ", rs[j]);
        flint_printf("\ncw = ");
        for (slong j = 0; j < m; j++)
            flint_printf("%wd ", cs[j]);
        flint_printf("\nrow lengths = ");
        for (slong i = 0; i < k; i++)
            flint_printf("%wd ", rlen[i]);
        flint_printf("\n");
    }

    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(R);
    nmod_poly_mat_clear(Q2);
    nmod_poly_mat_clear(R2);
    flint_free(buf);
    return res;
}

/* schoolbook (method 2) against the series solution (methods 0 and 1) and
 * the default rule, on the same inputs, for rs = 0: B (m x m) with column
 * degrees c (zero ones included) placed in the columns J of an m x n matrix
 * Bx whose other columns are random (reduce_with_pivots), A[:,J] = A;
 * moduli 2 and 3 often (singular leading matrices then occur, and must be
 * detected by all methods); sizes on both sides of the rule */
static int _dtest_methods(flint_rand_t state)
{
    const ulong p = n_randint(state, 2) ? (n_randint(state, 2) ? 2 : 3) : _dtest_rand_prime(state);
    const slong m = n_randint(state, 6);
    const slong k = n_randint(state, 6);
    const slong e = n_randint(state, 3);
    const slong n = m + e;
    const slong D = (n_randint(state, 4) == 0) ? 20 + n_randint(state, 41) : n_randint(state, 7);
    const slong S = (n_randint(state, 4) == 0) ? 20 + n_randint(state, 61) : 1 + n_randint(state, 8);
    slong * buf = flint_malloc((2 * FLINT_MAX(m, 1) + FLINT_MAX(n, 1) + 1) * sizeof(slong));
    slong * rs = buf, * c = buf + FLINT_MAX(m, 1), * J = c + FLINT_MAX(m, 1);
    nmod_poly_mat_t B, Bx, Ax, Q, R, Q2, R2, T;
    int res = 1;

    /* J: m random distinct columns of n */
    for (slong j = 0; j < n; j++)
        J[j] = j;
    for (slong j = 0; j < n; j++)
    {
        const slong t = j + n_randint(state, n - j);
        FLINT_SWAP(slong, J[j], J[t]);
    }
    for (slong l = 0; l < m; l++)
    {
        rs[l] = 0;
        c[l] = (n_randint(state, 3) == 0) ? 0 : (slong) n_randint(state, D + 1);
    }

    nmod_poly_mat_init(B, m, m, p);
    nmod_poly_mat_init(Bx, m, n, p);
    nmod_poly_mat_init(Ax, k, n, p);
    nmod_poly_mat_init(Q, k, m, p);
    nmod_poly_mat_init(R, k, n, p);
    nmod_poly_mat_init(Q2, k, m, p);
    nmod_poly_mat_init(R2, k, n, p);
    _dtest_rand_shifted(B, rs, c, state);
    _dtest_rand_matrix(Bx, 1 + n_randint(state, D + 2), state);
    _dtest_rand_matrix(Ax, 1 + n_randint(state, D + S + 1), state);
    for (slong l = 0; l < m; l++)
        for (slong i = 0; i < m; i++)
            nmod_poly_set(nmod_poly_mat_entry(Bx, i, J[l]), nmod_poly_mat_entry(B, i, l));
    for (slong i = 0; i < k; i++)
    {
        const slong si = (n_randint(state, 3) == 0) ? 0 : (slong) n_randint(state, S + 1);
        for (slong l = 0; l < m; l++)
            nmod_poly_rand(nmod_poly_mat_entry(Ax, i, J[l]), state, c[l] + si);
    }
    const int valid = _dtest_shifts_valid(B, rs, c);

    /* reduce_with_pivots: default (rule), then each method; garbage in the
     * outputs beforehand, unchanged on failure */
    nmod_poly_mat_randtest(Q, state, 3);
    nmod_poly_mat_randtest(R, state, 3);
    nmod_poly_mat_init_set(T, R);
    const int ok = nmod_poly_mat_reduce_with_pivots(R, Q, Ax, Bx, J, c);
    if (ok != valid || (!ok && !nmod_poly_mat_equal(R, T)))
    {
        flint_printf("FAIL: reduce_with_pivots, return value %d (expected %d) "
                     "or output modified on failure\n", ok, valid);
        res = 0;
    }
    nmod_poly_mat_clear(T);
    if (res && ok)
    {
        if (!_dtest_check_identity(Ax, Q, Bx, R))
            res = 0;
        for (slong l = 0; l < m && res; l++)
            for (slong i = 0; i < k && res; i++)
                if (nmod_poly_degree(nmod_poly_mat_entry(R, i, J[l])) >= c[l])
                    res = 0;
        if (!res)
            flint_printf("FAIL: reduce_with_pivots, invalid output\n");
    }
    for (int method = 0; method <= 2 && res; method++)
    {
        nmod_poly_mat_randtest(Q2, state, 3);
        nmod_poly_mat_randtest(R2, state, 3);
        nmod_poly_mat_init_set(T, R2);
        const int ok2 = _nmod_poly_mat_reduce_with_pivots(R2, Q2, Ax, Bx, J, c, method, -1);
        if (ok2 != ok || (ok && !(nmod_poly_mat_equal(Q2, Q) && nmod_poly_mat_equal(R2, R)))
            || (!ok && !nmod_poly_mat_equal(R2, T)))
        {
            flint_printf("FAIL: reduce_with_pivots, method %d\n", method);
            res = 0;
        }
        nmod_poly_mat_clear(T);
    }

    /* schoolbook: Q only, R only, R aliasing A */
    if (res && ok)
    {
        nmod_poly_mat_init_set(T, Ax);
        if (!_nmod_poly_mat_reduce_with_pivots(NULL, Q2, Ax, Bx, J, c, 2, -1)
            || !nmod_poly_mat_equal(Q2, Q)
            || !_nmod_poly_mat_reduce_with_pivots(R2, NULL, Ax, Bx, J, c, 2, -1)
            || !nmod_poly_mat_equal(R2, R)
            || !_nmod_poly_mat_reduce_with_pivots(T, Q2, T, Bx, J, c, 2, -1)
            || !nmod_poly_mat_equal(T, R) || !nmod_poly_mat_equal(Q2, Q))
        {
            flint_printf("FAIL: schoolbook, NULL outputs or aliasing\n");
            res = 0;
        }
        nmod_poly_mat_clear(T);
    }

    /* divrem_right_shifts and divrem_right on the square part */
    if (res)
    {
        nmod_poly_mat_t A, Rs, Rs2;
        nmod_poly_mat_init(A, k, m, p);
        nmod_poly_mat_init(Rs, k, m, p);
        nmod_poly_mat_init(Rs2, k, m, p);
        for (slong l = 0; l < m; l++)
            for (slong i = 0; i < k; i++)
                nmod_poly_set(nmod_poly_mat_entry(A, i, l), nmod_poly_mat_entry(Ax, i, J[l]));
        const int okw = nmod_poly_mat_divrem_right_shifts(Q2, Rs, A, B, (n_randint(state, 2) ? NULL : rs), c);
        if (okw != valid || (ok && !nmod_poly_mat_equal(Q2, Q)))
            res = 0;
        for (int method = 0; method <= 2 && res; method++)
            if (_nmod_poly_mat_divrem_right_shifts(Q2, Rs2, A, B, rs, c, method, -1) != okw
                || (okw && !(nmod_poly_mat_equal(Q2, Q) && nmod_poly_mat_equal(Rs2, Rs))))
                res = 0;
        if (res && okw)
            for (int method = 0; method <= 2 && res; method++)
                if (!_nmod_poly_mat_divrem_right(Q2, Rs2, A, B, method, -1, 1, NULL)
                    || !nmod_poly_mat_equal(Q2, Q) || !nmod_poly_mat_equal(Rs2, Rs))
                    res = 0;
        if (!res)
            flint_printf("FAIL: divrem_right_shifts / divrem_right, methods\n");
        nmod_poly_mat_clear(A);
        nmod_poly_mat_clear(Rs);
        nmod_poly_mat_clear(Rs2);
    }

    if (!res)
    {
        flint_printf("p = %wu, m = %wd, n = %wd, k = %wd, D = %wd, S = %wd\nc = ", p, m, n, k, D, S);
        for (slong l = 0; l < m; l++)
            flint_printf("%wd ", c[l]);
        flint_printf("\nBx =\n");
        nmod_poly_mat_print_pretty(Bx, "x");
        flint_printf("Ax =\n");
        nmod_poly_mat_print_pretty(Ax, "x");
    }

    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(Bx);
    nmod_poly_mat_clear(Ax);
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(R);
    nmod_poly_mat_clear(Q2);
    nmod_poly_mat_clear(R2);
    flint_free(buf);
    return res;
}

/* divrem_right_row_reduced: B (m x n, m <= n) of full row rank and
 * shift-row reduced, either in shift-Popov form, or not in shift-weak Popov
 * form (a Popov form whose rows have the same shifted degree, times a random
 * invertible constant matrix, so that the pivots collide); checks A = Q B + R, the strict properness of R[:,J]
 * B[:,J]^{-1}, the options, and for m = n the equality with divrem_right;
 * then a non-reduced and a rank deficient matrix are rejected */
static int _dtest_row_reduced(flint_rand_t state)
{
    const ulong p = _dtest_rand_prime(state);
    const slong m = n_randint(state, 6);
    const slong n = m + ((n_randint(state, 2) == 0) ? 0 : n_randint(state, 3));
    const slong k = n_randint(state, 5);
    const slong D = n_randint(state, 6);
    slong * buf = flint_malloc((3 * m + n + 1) * sizeof(slong));
    slong * piv = buf, * pdeg = buf + m, * J = buf + 2 * m, * shift = buf + 3 * m;
    nmod_poly_mat_t A, B, Q, R, Q2, R2;
    int res = 1;

    for (slong j = 0; j < n; j++)
        shift[j] = (slong) n_randint(state, 2 * D + 1) - D;
    const slong * sh = n_randint(state, 3) ? shift : NULL;
    for (slong i = 0, j = 0; i < m; j++)
        if ((slong) n_randint(state, n - j) < m - i)
            piv[i++] = j;
    /* mixed: all rows of the Popov form with the same shifted degree C,
     * then multiplied by an invertible constant matrix (still reduced) */
    const int mixed = n_randint(state, 2);
    slong C = 0;
    for (slong i = 0; i < m; i++)
        C = FLINT_MAX(C, sh ? sh[piv[i]] : 0);
    C += n_randint(state, D + 1);
    for (slong i = 0; i < m; i++)
        pdeg[i] = mixed ? C - (sh ? sh[piv[i]] : 0) : (slong) n_randint(state, D + 1);

    nmod_poly_mat_init(A, k, n, p);
    nmod_poly_mat_init(B, m, n, p);
    nmod_poly_mat_init(Q, k, m, p);
    nmod_poly_mat_init(R, k, n, p);
    nmod_poly_mat_init(Q2, k, m, p);
    nmod_poly_mat_init(R2, k, n, p);
    nmod_poly_mat_rand_popov(B, state, piv, pdeg, sh, ROW_LOWER);
    if (mixed)
    {
        nmod_mat_t T;
        nmod_mat_init(T, m, m, p);
        do
            nmod_mat_randtest(T, state);
        while (nmod_mat_rank(T) < m);
        nmod_poly_mat_mul_left_nmod_mat(B, T, B);
        nmod_mat_clear(T);
    }
    _dtest_rand_matrix(A, 1 + n_randint(state, 3 * D + 4), state);

    if (!_nmod_poly_mat_divrem_right_row_reduced(Q, R, J, A, B, sh, -1, -1))
    {
        flint_printf("FAIL: row_reduced, reduced input rejected\n");
        res = 0;
    }
    if (res && !_dtest_check_identity(A, Q, B, R))
    {
        flint_printf("FAIL: row_reduced, A != Q B + R\n");
        res = 0;
    }
    if (res)
    {
        nmod_poly_mat_t RJ, BJ;
        nmod_poly_mat_init(RJ, k, m, p);
        nmod_poly_mat_init(BJ, m, m, p);
        for (slong l = 0; l < m; l++)
        {
            for (slong i = 0; i < k; i++)
                nmod_poly_set(nmod_poly_mat_entry(RJ, i, l), nmod_poly_mat_entry(R, i, J[l]));
            for (slong i = 0; i < m; i++)
                nmod_poly_set(nmod_poly_mat_entry(BJ, i, l), nmod_poly_mat_entry(B, i, J[l]));
        }
        if (_dtest_check_strictly_proper(RJ, BJ) != 1)
        {
            flint_printf("FAIL: row_reduced, R[:,J] B[:,J]^{-1} not strictly proper\n");
            res = 0;
        }
        nmod_poly_mat_clear(RJ);
        nmod_poly_mat_clear(BJ);
    }
    for (slong o = 0; o < DTEST_NB_OPTIONS && res; o++)
        if (!_nmod_poly_mat_divrem_right_row_reduced(Q2, R2, NULL, A, B, sh, _dtest_options[o][0],
                                                     _dtest_options[o][1])
            || !nmod_poly_mat_equal(Q2, Q) || !nmod_poly_mat_equal(R2, R))
        {
            flint_printf("FAIL: row_reduced, options (%d, %d)\n",
                         _dtest_options[o][0], _dtest_options[o][1]);
            res = 0;
        }
    if (res && (!nmod_poly_mat_divrem_right_row_reduced(Q2, NULL, A, B, sh)
                || !nmod_poly_mat_equal(Q2, Q)
                || !nmod_poly_mat_divrem_right_row_reduced(NULL, R2, A, B, sh)
                || !nmod_poly_mat_equal(R2, R)))
    {
        flint_printf("FAIL: row_reduced, Q only or R only\n");
        res = 0;
    }
    if (res && m == n)
    {
        nmod_poly_mat_t T;
        nmod_poly_mat_init_set(T, A);
        if (!_nmod_poly_mat_divrem_right_row_reduced(T, R2, NULL, T, B, sh, n_randint(state, 3), -1)
            || !nmod_poly_mat_equal(T, Q) || !nmod_poly_mat_equal(R2, R))
        {
            flint_printf("FAIL: row_reduced, Q aliasing A\n");
            res = 0;
        }
        nmod_poly_mat_clear(T);
    }
    if (res && m == n && (!nmod_poly_mat_divrem_right(Q2, R2, A, B)
                          || !nmod_poly_mat_equal(Q2, Q) || !nmod_poly_mat_equal(R2, R)))
    {
        flint_printf("FAIL: row_reduced, square, differs from divrem_right\n");
        res = 0;
    }

    /* not reduced: B[0,:] replaced by x^(D+1) B[1,:] + B[0,:] (if m >= 2);
     * rank deficient: B[0,:] replaced by B[1,:] */
    if (res && m >= 2)
    {
        nmod_poly_t t;
        nmod_poly_init(t, p);
        for (slong j = 0; j < n; j++)
        {
            nmod_poly_shift_left(t, nmod_poly_mat_entry(B, 1, j), D + 1 + 4 * D);
            nmod_poly_add(nmod_poly_mat_entry(B, 0, j), nmod_poly_mat_entry(B, 0, j), t);
        }
        nmod_poly_mat_set(Q2, Q);
        nmod_poly_mat_set(R2, R);
        if (nmod_poly_mat_divrem_right_row_reduced(Q2, R2, A, B, sh)
            || !nmod_poly_mat_equal(Q2, Q) || !nmod_poly_mat_equal(R2, R))
        {
            flint_printf("FAIL: row_reduced, non-reduced input accepted, or outputs modified\n");
            res = 0;
        }
        for (slong j = 0; j < n; j++)
            nmod_poly_set(nmod_poly_mat_entry(B, 0, j), nmod_poly_mat_entry(B, 1, j));
        if (res && nmod_poly_mat_divrem_right_row_reduced(Q2, R2, A, B, sh))
        {
            flint_printf("FAIL: row_reduced, rank deficient input accepted\n");
            res = 0;
        }
        nmod_poly_clear(t);
    }

    if (!res)
    {
        flint_printf("p = %wu, m = %wd, n = %wd, k = %wd, D = %wd\nB =\n", p, m, n, k, D);
        nmod_poly_mat_print_pretty(B, "x");
    }
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(R);
    nmod_poly_mat_clear(Q2);
    nmod_poly_mat_clear(R2);
    flint_free(buf);
    return res;
}

/* divrem_right on generic matrices with a random degree pattern (random
 * degree matrix, some zero entries) over a large prime field: they are
 * generically neither column nor row reduced, and the shifts from the
 * potentials of the assignment problem must apply (the bound on the degree
 * of the determinant is reached generically); the result must be the same
 * as with the column reduction */
static int _dtest_potentials(flint_rand_t state, slong * count)
{
    const ulong p = n_randprime(state, 40 + n_randint(state, 24), 1);
    const slong m = 2 + n_randint(state, 5);
    const slong k = 1 + n_randint(state, 4);
    const slong D = 1 + n_randint(state, 12);
    nmod_poly_mat_t A, B, Q, R, Q2, R2;
    fmpz_mat_t lens;
    int res = 1, path, path2;

    nmod_poly_mat_init(A, k, m, p);
    nmod_poly_mat_init(B, m, m, p);
    nmod_poly_mat_init(Q, k, m, p);
    nmod_poly_mat_init(R, k, m, p);
    nmod_poly_mat_init(Q2, k, m, p);
    nmod_poly_mat_init(R2, k, m, p);
    fmpz_mat_init(lens, m, m);
    for (slong i = 0; i < m; i++)
        for (slong j = 0; j < m; j++)
            fmpz_set_si(fmpz_mat_entry(lens, i, j), (n_randint(state, 5) == 0) ? 0 : 1 + n_randint(state, D + 1));
    nmod_poly_mat_rand_degree_matrix(B, state, lens);
    _dtest_rand_matrix(A, 1 + n_randint(state, 3 * D + 3), state);

    const int ok = _nmod_poly_mat_divrem_right(Q, R, A, B, -1, -1, 1, &path);
    const int ok2 = _nmod_poly_mat_divrem_right(Q2, R2, A, B, -1, -1, 0, &path2);
    const int nonsing = _dtest_is_nonsingular(B);
    if (ok != ok2 || (ok && !(nmod_poly_mat_equal(Q, Q2) && nmod_poly_mat_equal(R, R2))))
    {
        flint_printf("FAIL: potentials, differs from the column reduction\n");
        res = 0;
    }
    if (res && nonsing && path2 == NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCTION)
    {
        /* neither column nor row reduced: generically, the potentials apply */
        count[0]++;
        if (path == NMOD_POLY_MAT_DIVREM_PATH_POTENTIALS)
            count[1]++;
        else if (path != NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCTION)
            res = 0;
        if (res && _dtest_check_strictly_proper(R, B) != 1)
            res = 0;
        if (!res)
            flint_printf("FAIL: potentials, path %d\n", path);
    }

    if (!res)
    {
        flint_printf("p = %wu, m = %wd, k = %wd\nB =\n", p, m, k);
        nmod_poly_mat_print_pretty(B, "x");
    }
    fmpz_mat_clear(lens);
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(R);
    nmod_poly_mat_clear(Q2);
    nmod_poly_mat_clear(R2);
    return res;
}

/* m = 1: entrywise nmod_poly_divrem or matrix code (default rule, see
 * NMOD_POLY_MAT_DIVREM_ENTRYWISE_DEG in impl.h) against the matrix code
 * (explicit methods): degrees on both sides of the threshold 256, and
 * quotients of any length, often at most 100 (the rule has bounds at 4, 64
 * and 80, and at a quarter of the degree) */
static int _dtest_m1(flint_rand_t state)
{
    const ulong p = _dtest_rand_prime(state);
    const slong k = n_randint(state, 4);
    const slong d = (n_randint(state, 2) == 0) ? 246 + n_randint(state, 100) : n_randint(state, 30);
    const slong lq = n_randint(state, 3) ? n_randint(state, 100) : n_randint(state, d + 4);
    nmod_poly_mat_t A, B, Q, R, Q2, R2;
    int res = 1;
    nmod_poly_mat_init(A, k, 1, p);
    nmod_poly_mat_init(B, 1, 1, p);
    nmod_poly_mat_init(Q, k, 1, p);
    nmod_poly_mat_init(R, k, 1, p);
    nmod_poly_mat_init(Q2, k, 1, p);
    nmod_poly_mat_init(R2, k, 1, p);
    nmod_poly_randtest_not_zero(nmod_poly_mat_entry(B, 0, 0), state, d + 1);
    if (n_randint(state, 2))
        nmod_poly_set_coeff_ui(nmod_poly_mat_entry(B, 0, 0), d, 1);
    _dtest_rand_matrix(A, 1 + d + lq, state);
    if (!nmod_poly_mat_divrem_right_column_reduced(Q, R, A, B)
        || !_dtest_check_identity(A, Q, B, R) || !_dtest_check_degrees(R, B))
        res = 0;
    for (int method = 0; method <= 2 && res; method++)
        if (!_nmod_poly_mat_divrem_right_column_reduced(Q2, R2, A, B, method, -1)
            || !nmod_poly_mat_equal(Q2, Q) || !nmod_poly_mat_equal(R2, R))
            res = 0;
    if (!res)
        flint_printf("FAIL: m = 1, p = %wu, k = %wd, deg B = %wd\n", p, k,
                     nmod_poly_degree(nmod_poly_mat_entry(B, 0, 0)));
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(R);
    nmod_poly_mat_clear(Q2);
    nmod_poly_mat_clear(R2);
    return res;
}

TEST_FUNCTION_START(nmod_poly_mat_divrem, state)
{
    if (!_dtest_sage_examples())
        TEST_FUNCTION_FAIL("SageMath examples\n");

    for (slong iter = 0; iter < 400 * flint_test_multiplier(); iter++)
        if (!_dtest_square(state))
            TEST_FUNCTION_FAIL("square, iteration %wd\n", iter);

    for (slong iter = 0; iter < 300 * flint_test_multiplier(); iter++)
        if (!_dtest_rectangular(state))
            TEST_FUNCTION_FAIL("rectangular, iteration %wd\n", iter);

    for (slong iter = 0; iter < 100 * flint_test_multiplier(); iter++)
        if (!_dtest_grouped(state))
            TEST_FUNCTION_FAIL("grouped, iteration %wd\n", iter);

    for (slong iter = 0; iter < 300 * flint_test_multiplier(); iter++)
        if (!_dtest_methods(state))
            TEST_FUNCTION_FAIL("methods, iteration %wd\n", iter);

    for (slong iter = 0; iter < 300 * flint_test_multiplier(); iter++)
        if (!_dtest_row_reduced(state))
            TEST_FUNCTION_FAIL("row reduced, iteration %wd\n", iter);

    {
        slong count[2] = {0, 0};
        for (slong iter = 0; iter < 200 * flint_test_multiplier(); iter++)
            if (!_dtest_potentials(state, count))
                TEST_FUNCTION_FAIL("potentials, iteration %wd\n", iter);
        /* with primes of at least 40 bits, a failure of the potentials on a
         * generic matrix has probability about m deg(B) / p */
        if (count[1] < count[0])
            TEST_FUNCTION_FAIL("potentials not used: %wd of %wd\n", count[1], count[0]);
    }

    for (slong iter = 0; iter < 200 * flint_test_multiplier(); iter++)
        if (!_dtest_m1(state))
            TEST_FUNCTION_FAIL("m = 1, iteration %wd\n", iter);

    /* shifts that do not bound the degrees, or with singular L */
    {
        nmod_poly_mat_t A, B, Bc, Q, R;
        const char * sA[] = {"x^3 + 1", "x"};
        /* nonsingular (det = 1 - x), not reduced for any shifts */
        const char * sB[] = {"x^2 + 1", "x", "x + 1", "1"};
        /* column reduced, cdeg = (2, 1) */
        const char * sBc[] = {"x^2 + 1", "x", "x + 1", "2*x + 1"};
        _dtest_init_str(A, 1, 2, 7, sA);
        _dtest_init_str(B, 2, 2, 7, sB);
        _dtest_init_str(Bc, 2, 2, 7, sBc);
        _dtest_init_str(Q, 1, 2, 7, NULL);
        _dtest_init_str(R, 1, 2, 7, NULL);
        const slong cs1[] = {2, 1};
        const slong rs2[] = {1, 0}, cs2[] = {1, 0};
        const slong rs3[] = {0, 1}, cs3[] = {2, 1};
        const slong cs4[] = {1, 1};
        if (!nmod_poly_mat_divrem_right_shifts(Q, R, A, Bc, NULL, cs1)
            || !_dtest_check_identity(A, Q, Bc, R) || !_dtest_check_degrees(R, Bc))
            TEST_FUNCTION_FAIL("shifts (0, cdeg(B)) for column reduced B\n");
        /* L = [[1, 1], [1, 1]] */
        if (nmod_poly_mat_divrem_right_shifts(Q, R, A, B, rs2, cs2))
            TEST_FUNCTION_FAIL("singular leading matrix not detected\n");
        /* row 1 of L is zero */
        if (nmod_poly_mat_divrem_right_shifts(Q, R, A, B, rs3, cs3))
            TEST_FUNCTION_FAIL("zero row of the leading matrix not detected\n");
        /* deg(B[0,0]) > rs[0] + cs[0] */
        if (nmod_poly_mat_divrem_right_shifts(Q, R, A, B, NULL, cs4))
            TEST_FUNCTION_FAIL("degree above the shifts not detected\n");
        /* the same with A = 0 (no series solution) */
        nmod_poly_mat_zero(A);
        if (nmod_poly_mat_divrem_right_shifts(Q, R, A, B, rs2, cs2))
            TEST_FUNCTION_FAIL("singular leading matrix not detected, A = 0\n");
        /* B is not reduced, but nonsingular: divrem_right succeeds */
        _dtest_set_str(A, sA);
        if (!nmod_poly_mat_divrem_right(Q, R, A, B) || !_dtest_check_identity(A, Q, B, R)
            || _dtest_check_strictly_proper(R, B) != 1)
            TEST_FUNCTION_FAIL("divrem_right, non-reduced B\n");
        nmod_poly_mat_clear(A);
        nmod_poly_mat_clear(B);
        nmod_poly_mat_clear(Bc);
        nmod_poly_mat_clear(Q);
        nmod_poly_mat_clear(R);
    }

    TEST_FUNCTION_END(state);
}
