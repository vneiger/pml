/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Shared test-only helpers for division with remainder and normal forms
 * (t-divrem.c, t-reduce.c): matrices from strings in SageMath's format,
 * generators of matrices with given shifts, and checks */

#ifndef DIVISION_TEST_UTILS_H
#define DIVISION_TEST_UTILS_H

#include <flint/flint.h>
#include <flint/gr.h>
#include <flint/gr_poly.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_io.h"
#include "nmod_poly_mat_utils.h"

/* the options (method, rem) of the underscore variants which are compared
 * with the default ones: full product; no grouping (one series solution, one
 * low product); grouped rows, one low product; one series solution, grouped
 * low products; grouped rows, grouped low products; one series solution,
 * grouped wrapped or low products; series solution with the default
 * remainder; schoolbook (when rs is zero) */
#define DTEST_NB_OPTIONS 8
static const int _dtest_options[DTEST_NB_OPTIONS][2] =
    {{-1, 0}, {1, 1}, {0, 1}, {1, 2}, {0, 2}, {1, 3}, {0, -1}, {2, -1}};

/* M (r x c) from r c strings in row-major order, such as "3*x^3 + 3*x"
 * (SageMath's output), parsed by FLINT's gr_set_str over Z/pZ[x] */
static void _dtest_set_str(nmod_poly_mat_t M, const char ** str)
{
    gr_ctx_t ctx, pctx;
    gr_ctx_init_nmod(ctx, M->modulus);
    gr_ctx_init_gr_poly(pctx, ctx);
    gr_poly_t p;
    gr_poly_init(p, ctx);
    for (slong i = 0; i < M->r; i++)
        for (slong j = 0; j < M->c; j++)
        {
            if (gr_set_str(p, str[i * M->c + j], pctx) != GR_SUCCESS)
                flint_throw(FLINT_ERROR, "(_dtest_set_str) cannot parse %s\n", str[i * M->c + j]);
            nmod_poly_struct * f = nmod_poly_mat_entry(M, i, j);
            nmod_poly_zero(f);
            for (slong t = 0; t < p->length; t++)
                nmod_poly_set_coeff_ui(f, t, ((const ulong *) p->coeffs)[t]);
        }
    gr_poly_clear(p, ctx);
    gr_ctx_clear(pctx);
    gr_ctx_clear(ctx);
}

/* new matrix of size r x c from strings (r c > 0), or zero matrix */
static void _dtest_init_str(nmod_poly_mat_t M, slong r, slong c, ulong p, const char ** str)
{
    nmod_poly_mat_init(M, r, c, p);
    if (str != NULL)
        _dtest_set_str(M, str);
}

/* random small prime: 2, 3, 5, 7 with high probability, otherwise random
 * of 2 to 64 bits */
static ulong _dtest_rand_prime(flint_rand_t state)
{
    const ulong c = n_randint(state, 12);
    if (c == 0) return 2;
    if (c == 1) return 3;
    if (c == 2) return 5;
    if (c == 3) return 7;
    return n_randprime(state, 2 + n_randint(state, 63), 1);
}

/* B (m x m) with deg(B[i,j]) <= rs[i] + cs[j] (zero entry if negative), the
 * coefficient of degree rs[i] + cs[j] being a random constant (so that the
 * matrix L of these coefficients is random), lower coefficients random */
static void _dtest_rand_shifted(nmod_poly_mat_t B, const slong * rs, const slong * cs,
                                flint_rand_t state)
{
    for (slong i = 0; i < B->r; i++)
        for (slong j = 0; j < B->c; j++)
        {
            nmod_poly_struct * f = nmod_poly_mat_entry(B, i, j);
            const slong e = rs[i] + cs[j];
            nmod_poly_zero(f);
            if (e >= 0)
            {
                nmod_poly_rand(f, state, e);
                nmod_poly_set_coeff_ui(f, e, n_randint(state, B->modulus));
            }
        }
}

/* random shifts rs, cs (length m) with entries in [-D, D], and rs[i] +
 * cs[i] >= 0 (mode 0); or rs zero and cs nonnegative, possibly unbalanced
 * (mode 1, column reduced matrices); or cs zero and rs nonnegative (mode 2,
 * row reduced matrices) */
static void _dtest_rand_shift_vectors(slong * rs, slong * cs, slong m, slong D, int mode,
                                       flint_rand_t state)
{
    for (slong i = 0; i < m; i++)
    {
        if (mode == 0)
        {
            rs[i] = (slong) n_randint(state, 2 * D + 1) - D;
            cs[i] = (slong) n_randint(state, 2 * D + 1) - D;
            if (rs[i] + cs[i] < 0)
                cs[i] = -rs[i];
        }
        else
        {
            const slong w = (n_randint(state, 4) == 0) ? (slong) n_randint(state, 4 * D + 1)
                                                        : (slong) n_randint(state, D + 1);
            rs[i] = (mode == 1) ? 0 : w;
            cs[i] = (mode == 1) ? w : 0;
        }
    }
}

/* the matrix L of the coefficients of degree rs[i] + cs[j] of the entries of
 * B; returns 1 if deg(B[i,j]) <= rs[i] + cs[j] for all i, j and L is
 * invertible, 0 otherwise (direct check of the definition) */
static int _dtest_shifts_valid(const nmod_poly_mat_t B, const slong * rs, const slong * cs)
{
    const slong m = B->r;
    nmod_mat_t L;
    nmod_mat_init(L, m, m, B->modulus);
    int ok = 1;
    for (slong i = 0; i < m; i++)
        for (slong j = 0; j < m; j++)
        {
            const nmod_poly_struct * f = nmod_poly_mat_entry(B, i, j);
            const slong e = (rs ? rs[i] : 0) + (cs ? cs[j] : 0);
            if (!nmod_poly_is_zero(f) && nmod_poly_degree(f) > e)
                ok = 0;
            else if (e >= 0)
                nmod_mat_entry(L, i, j) = nmod_poly_get_coeff_ui(f, e);
        }
    if (ok)
        ok = (nmod_mat_rank(L) == m);
    nmod_mat_clear(L);
    return ok;
}

/* random matrix with possibly some zero rows, degree < len */
static void _dtest_rand_matrix(nmod_poly_mat_t A, slong len, flint_rand_t state)
{
    if (n_randint(state, 2))
        nmod_poly_mat_rand(A, state, len);
    else
        nmod_poly_mat_randtest(A, state, len);
    if (n_randint(state, 3) == 0)
        for (slong i = 0; i < A->r; i++)
            if (n_randint(state, 4) == 0)
                for (slong j = 0; j < A->c; j++)
                    nmod_poly_zero(nmod_poly_mat_entry(A, i, j));
}

/* random matrix of rank at most rk (m x n), product of random matrices */
static void _dtest_rand_low_rank(nmod_poly_mat_t B, slong rk, slong len, flint_rand_t state)
{
    nmod_poly_mat_t X, Y;
    nmod_poly_mat_init(X, B->r, rk, B->modulus);
    nmod_poly_mat_init(Y, rk, B->c, B->modulus);
    nmod_poly_mat_randtest(X, state, 1 + n_randint(state, len + 1));
    nmod_poly_mat_randtest(Y, state, 1 + n_randint(state, len + 1));
    nmod_poly_mat_mul(B, X, Y);
    nmod_poly_mat_clear(X);
    nmod_poly_mat_clear(Y);
}

/* checks A == Q B + R (Q k x m, B m x n) */
static int _dtest_check_identity(const nmod_poly_mat_t A, const nmod_poly_mat_t Q,
                                 const nmod_poly_mat_t B, const nmod_poly_mat_t R)
{
    nmod_poly_mat_t T;
    nmod_poly_mat_init(T, A->r, A->c, A->modulus);
    nmod_poly_mat_mul(T, Q, B);
    nmod_poly_mat_add(T, T, R);
    const int res = nmod_poly_mat_equal(T, A);
    nmod_poly_mat_clear(T);
    return res;
}

/* checks deg(R[:,j]) < cdeg(B)[j] for all j (R[:,j] = 0 if B[:,j] = 0) */
static int _dtest_check_degrees(const nmod_poly_mat_t R, const nmod_poly_mat_t B)
{
    for (slong j = 0; j < B->c; j++)
    {
        slong cd = -1;
        for (slong i = 0; i < B->r; i++)
            cd = FLINT_MAX(cd, nmod_poly_degree(nmod_poly_mat_entry(B, i, j)));
        for (slong i = 0; i < R->r; i++)
            if (nmod_poly_degree(nmod_poly_mat_entry(R, i, j)) >= FLINT_MAX(cd, 0))
                return 0;
    }
    return 1;
}

/* for B square nonsingular: checks that R B^{-1} is strictly proper, as
 * deg((R adj)[i,j]) < deg(den), where adj / den = B^{-1} (FLINT's
 * nmod_poly_mat_inv); returns -1 if B is singular */
static int _dtest_check_strictly_proper(const nmod_poly_mat_t R, const nmod_poly_mat_t B)
{
    const slong m = B->r;
    if (m == 0)
        return 1;
    nmod_poly_mat_t adj, T;
    nmod_poly_t den;
    nmod_poly_mat_init(adj, m, m, B->modulus);
    nmod_poly_mat_init(T, R->r, m, B->modulus);
    nmod_poly_init(den, B->modulus);
    int res = nmod_poly_mat_inv(adj, den, B);
    if (!res)
        res = -1;
    else
    {
        nmod_poly_mat_mul(T, R, adj);
        for (slong i = 0; i < T->r && res; i++)
            for (slong j = 0; j < m && res; j++)
                if (nmod_poly_degree(nmod_poly_mat_entry(T, i, j)) >= nmod_poly_degree(den))
                    res = 0;
    }
    nmod_poly_clear(den);
    nmod_poly_mat_clear(T);
    nmod_poly_mat_clear(adj);
    return res;
}

/* B square: 1 if nonsingular */
static int _dtest_is_nonsingular(const nmod_poly_mat_t B)
{
    if (B->r == 0)
        return 1;
    nmod_poly_t det;
    nmod_poly_init(det, B->modulus);
    nmod_poly_mat_det(det, B);
    const int res = !nmod_poly_is_zero(det);
    nmod_poly_clear(det);
    return res;
}

/* T = M^T, T initialized here */
static void _dtest_init_transpose(nmod_poly_mat_t T, const nmod_poly_mat_t M)
{
    nmod_poly_mat_init(T, M->c, M->r, M->modulus);
    nmod_poly_mat_transpose(T, M);
}

#endif /* DIVISION_TEST_UTILS_H */
