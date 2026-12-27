/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_approximant.h"
#include "nmod_poly_mat_interpolant.h"
#include "nmod_poly_mat_kernel.h"

/* The verification functions must accept the bases computed by PML, and
 * refuse matrices which are not bases although they have the right form and
 * their rows are in the module: this is obtained by multiplying one row of a
 * basis by X - a, which keeps the pivots and hence the form. */

/* row i of mat (column i if col is nonzero) is multiplied by X - a */
static void _scale_by_linear(nmod_poly_mat_t mat, slong i, ulong a, int col)
{
    nmod_poly_t lin;
    nmod_poly_init(lin, mat->modulus);
    nmod_poly_set_coeff_ui(lin, 1, 1);
    nmod_poly_set_coeff_ui(lin, 0, n_negmod(a, mat->modulus));
    for (slong j = 0; j < (col ? mat->r : mat->c); j++)
    {
        nmod_poly_struct * f = col ? nmod_poly_mat_entry(mat, j, i) : nmod_poly_mat_entry(mat, i, j);
        nmod_poly_mul(f, f, lin);
    }
    nmod_poly_clear(lin);
}

/* exchanges the first two rows of mat (columns if col is nonzero): an ordered
 * weak Popov form is then only a weak Popov form */
static void _swap_first_two(nmod_poly_mat_t mat, int col)
{
    for (slong j = 0; j < (col ? mat->r : mat->c); j++)
        nmod_poly_swap(col ? nmod_poly_mat_entry(mat, j, 0) : nmod_poly_mat_entry(mat, 0, j),
                       col ? nmod_poly_mat_entry(mat, j, 1) : nmod_poly_mat_entry(mat, 1, j));
}

/* adds row 1 of P to its row 0; the shifted row degree rdeg of P is such that
 * these two rows then have the same pivot index (0 is returned otherwise) */
static int _break_form(nmod_poly_mat_t P, const slong * rdeg)
{
    if (P->r < 2 || rdeg[1] < rdeg[0])
        return 0;
    for (slong j = 0; j < P->c; j++)
        nmod_poly_add(nmod_poly_mat_entry(P, 0, j), nmod_poly_mat_entry(P, 0, j), nmod_poly_mat_entry(P, 1, j));
    return 1;
}

static void _rand_shift(slong * shift, slong len, flint_rand_t state)
{
    for (slong i = 0; i < len; i++)
        shift[i] = (slong) n_randint(state, 12) - 4;
}

static int _test_approximant(slong m, slong n, slong order, ulong prime, flint_rand_t state)
{
    int res = 1;
    nmod_poly_mat_t F, P, Q, W;
    slong * shift = FLINT_ARRAY_ALLOC(m, slong);
    slong * rdeg = FLINT_ARRAY_ALLOC(m, slong);

    nmod_poly_mat_init(F, m, n, prime);
    nmod_poly_mat_init(P, m, m, prime);
    nmod_poly_mat_randtest(F, state, order + 2);
    _rand_shift(shift, m, state);
    for (slong i = 0; i < m; i++)
        rdeg[i] = shift[i];
    nmod_poly_mat_pmbasis(P, rdeg, F, order);

    if (!nmod_poly_mat_is_approximant_basis(P, F, order, shift, ROW_LOWER))
    {
        flint_printf("approximant basis refused, m = %wd, n = %wd, order = %wd, p = %wu\n", m, n, order, prime);
        res = 0;
    }

    /* times X - a: the determinant is not a power of X, or the generation
     * test at X = 0 fails */
    nmod_poly_mat_init_set(Q, P);
    _scale_by_linear(Q, n_randint(state, m), n_randint(state, 2) ? 0 : n_randint(state, prime), 0);
    if (nmod_poly_mat_is_approximant_basis(Q, F, order, shift, ROW_LOWER))
    {
        flint_printf("not generating, accepted (approximant), m = %wd, n = %wd, order = %wd, p = %wu\n", m, n, order, prime);
        res = 0;
    }
    nmod_poly_mat_set(Q, P);
    if (_break_form(Q, rdeg) && nmod_poly_mat_is_approximant_basis(Q, F, order, shift, ROW_LOWER))
    {
        flint_printf("wrong form, accepted (approximant), m = %wd, n = %wd, order = %wd, p = %wu\n", m, n, order, prime);
        res = 0;
    }
    nmod_poly_mat_clear(Q);

    /* the identity is a basis if and only if F = 0 mod X^order */
    nmod_poly_mat_init(Q, m, m, prime);
    nmod_poly_mat_one(Q);
    {
        nmod_poly_mat_t T;
        nmod_poly_mat_init(T, m, n, prime);
        nmod_poly_mat_set_trunc(T, F, order);
        if (nmod_poly_mat_is_approximant_basis(Q, F, order, shift, ROW_LOWER) != nmod_poly_mat_is_zero(T))
        {
            flint_printf("identity (approximant), m = %wd, n = %wd, order = %wd, p = %wu\n", m, n, order, prime);
            res = 0;
        }
        nmod_poly_mat_clear(T);
    }
    nmod_poly_mat_clear(Q);

    /* wrong dimensions */
    nmod_poly_mat_window_init(W, P, 0, 0, m - 1, m);
    if (nmod_poly_mat_is_approximant_basis(W, F, order, shift, ROW_LOWER))
    {
        flint_printf("missing row, accepted (approximant), m = %wd\n", m);
        res = 0;
    }
    nmod_poly_mat_window_clear(W);
    nmod_poly_mat_window_init(W, P, 0, 0, m - 1, m - 1);
    if (nmod_poly_mat_is_approximant_basis(W, F, order, shift, ROW_LOWER))
    {
        flint_printf("wrong dimension, accepted (approximant), m = %wd\n", m);
        res = 0;
    }
    nmod_poly_mat_window_clear(W);

    nmod_poly_mat_clear(F);
    nmod_poly_mat_clear(P);
    flint_free(shift);
    flint_free(rdeg);
    return res;
}

/* the points may be repeated */
static int _test_interpolant(slong m, slong n, slong d, ulong prime, flint_rand_t state)
{
    int res = 1;
    nmod_poly_mat_t P, Q, W;
    nmod_mat_struct * E = FLINT_ARRAY_ALLOC(d, nmod_mat_struct);
    ulong * pts = FLINT_ARRAY_ALLOC(d, ulong);
    slong * shift = FLINT_ARRAY_ALLOC(m, slong);
    slong * rdeg = FLINT_ARRAY_ALLOC(m, slong);

    nmod_poly_mat_init(P, m, m, prime);
    for (slong k = 0; k < d; k++)
    {
        nmod_mat_init(E + k, m, n, prime);
        nmod_mat_randtest(E + k, state);
        pts[k] = n_randint(state, prime);
    }
    _rand_shift(shift, m, state);
    for (slong i = 0; i < m; i++)
        rdeg[i] = shift[i];
    nmod_poly_mat_mintbasis(P, rdeg, pts, E, d);

    if (!nmod_poly_mat_is_interpolant_basis(P, pts, E, d, shift, ROW_LOWER))
    {
        flint_printf("interpolant basis refused, m = %wd, n = %wd, d = %wd, p = %wu\n", m, n, d, prime);
        res = 0;
    }

    nmod_poly_mat_init_set(Q, P);
    _scale_by_linear(Q, n_randint(state, m), n_randint(state, 2) ? pts[0] : n_randint(state, prime), 0);
    if (nmod_poly_mat_is_interpolant_basis(Q, pts, E, d, shift, ROW_LOWER))
    {
        flint_printf("not generating, accepted (interpolant), m = %wd, n = %wd, d = %wd, p = %wu\n", m, n, d, prime);
        res = 0;
    }
    nmod_poly_mat_set(Q, P);
    if (_break_form(Q, rdeg) && nmod_poly_mat_is_interpolant_basis(Q, pts, E, d, shift, ROW_LOWER))
    {
        flint_printf("wrong form, accepted (interpolant), m = %wd, n = %wd, d = %wd, p = %wu\n", m, n, d, prime);
        res = 0;
    }
    /* right form and right degree of determinant, but not interpolants:
     * constant multiples of the entries of the first column */
    nmod_poly_mat_set(Q, P);
    if (prime > 2)
    {
        int member = 1;
        for (slong i = 0; i < m; i++)
            nmod_poly_scalar_mul_nmod(nmod_poly_mat_entry(Q, i, 0), nmod_poly_mat_entry(Q, i, 0), 2);
        for (slong k = 0; k < d; k++)
        {
            nmod_mat_t Ek, R;
            nmod_mat_init(Ek, m, m, prime);
            nmod_mat_init(R, m, n, prime);
            nmod_poly_mat_evaluate_nmod(Ek, Q, pts[k]);
            nmod_mat_mul(R, Ek, E + k);
            if (!nmod_mat_is_zero(R))
                member = 0;
            nmod_mat_clear(Ek);
            nmod_mat_clear(R);
        }
        if (!member && nmod_poly_mat_is_interpolant_basis(Q, pts, E, d, shift, ROW_LOWER))
        {
            flint_printf("not interpolants, accepted, m = %wd, n = %wd, d = %wd, p = %wu\n", m, n, d, prime);
            res = 0;
        }
    }
    nmod_poly_mat_clear(Q);

    nmod_poly_mat_window_init(W, P, 0, 0, m - 1, m);
    if (nmod_poly_mat_is_interpolant_basis(W, pts, E, d, shift, ROW_LOWER))
    {
        flint_printf("missing row, accepted (interpolant), m = %wd\n", m);
        res = 0;
    }
    nmod_poly_mat_window_clear(W);
    nmod_poly_mat_window_init(W, P, 0, 0, m - 1, m - 1);
    if (nmod_poly_mat_is_interpolant_basis(W, pts, E, d, shift, ROW_LOWER))
    {
        flint_printf("wrong dimension, accepted (interpolant), m = %wd\n", m);
        res = 0;
    }
    nmod_poly_mat_window_clear(W);

    for (slong k = 0; k < d; k++)
        nmod_mat_clear(E + k);
    nmod_poly_mat_clear(P);
    flint_free(E);
    flint_free(pts);
    flint_free(shift);
    flint_free(rdeg);
    return res;
}

/* whether the first k rows of F (columns if col is nonzero) are zero */
static int _first_rows_are_zero(const nmod_poly_mat_t F, slong k, int col)
{
    for (slong i = 0; i < k; i++)
        for (slong j = 0; j < (col ? F->r : F->c); j++)
            if (!nmod_poly_is_zero(col ? nmod_poly_mat_entry(F, j, i) : nmod_poly_mat_entry(F, i, j)))
                return 0;
    return 1;
}

/* the four orientations; the rank of F is at most rk */
static int _test_kernel(slong m, slong n, slong rk, slong len, ulong prime, flint_rand_t state)
{
    int res = 1;
    const orientation_t orients[4] = {ROW_LOWER, ROW_UPPER, COL_LOWER, COL_UPPER};
    nmod_poly_mat_t A, B, F;
    nmod_poly_mat_init(A, m, rk, prime);
    nmod_poly_mat_init(B, rk, n, prime);
    nmod_poly_mat_init(F, m, n, prime);
    nmod_poly_mat_randtest(A, state, len);
    nmod_poly_mat_randtest(B, state, len);
    nmod_poly_mat_mul(F, A, B);

    for (slong o = 0; o < 4; o++)
    {
        const int col = (orients[o] == COL_LOWER || orients[o] == COL_UPPER);
        const slong dim = col ? n : m;
        nmod_poly_mat_t K, W, Q;
        slong * shift = FLINT_ARRAY_ALLOC(dim, slong);
        slong * sdeg = FLINT_ARRAY_ALLOC(dim, slong);
        slong * pivind = FLINT_ARRAY_ALLOC(dim, slong);
        _rand_shift(shift, dim, state);
        for (slong i = 0; i < dim; i++)
            sdeg[i] = shift[i];

        nmod_poly_mat_init(K, dim, dim, prime);
        const slong nullity = nmod_poly_mat_kernel(K, pivind, sdeg, F, ORD_WEAK_POPOV, orients[o]);
        nmod_poly_mat_window_init(W, K, 0, 0, col ? dim : nullity, col ? nullity : dim);

        if (!nmod_poly_mat_is_kernel(W, shift, F, ORD_WEAK_POPOV, orients[o]))
        {
            flint_printf("kernel basis refused, m = %wd, n = %wd, orient = %wd, p = %wu\n", m, n, o, prime);
            res = 0;
        }

        if (nullity > 0)
        {
            nmod_poly_mat_init_set(Q, W);
            _scale_by_linear(Q, n_randint(state, nullity), n_randint(state, prime), col);
            if (nmod_poly_mat_is_kernel(Q, shift, F, ORD_WEAK_POPOV, orients[o]))
            {
                flint_printf("not generating, accepted (kernel), m = %wd, n = %wd, orient = %wd, p = %wu\n", m, n, o, prime);
                res = 0;
            }
            /* unit vectors: right form, a basis if and only if the
             * corresponding rows (columns) of F are zero */
            nmod_poly_mat_one(Q);
            if (nmod_poly_mat_is_kernel(Q, shift, F, POPOV, orients[o]) != _first_rows_are_zero(F, nullity, col))
            {
                flint_printf("unit vectors (kernel), m = %wd, n = %wd, orient = %wd, p = %wu\n", m, n, o, prime);
                res = 0;
            }

            nmod_poly_mat_set(Q, W);
            if (nullity >= 2)
            {
                _swap_first_two(Q, col);
                if (nmod_poly_mat_is_kernel(Q, shift, F, ORD_WEAK_POPOV, orients[o])
                    || !nmod_poly_mat_is_kernel(Q, shift, F, WEAK_POPOV, orients[o]))
                {
                    flint_printf("wrong answer for two exchanged rows or columns (kernel), m = %wd, n = %wd, orient = %wd, p = %wu\n", m, n, o, prime);
                    res = 0;
                }
            }
            nmod_poly_mat_clear(Q);

            nmod_poly_mat_window_clear(W);
            nmod_poly_mat_window_init(W, K, 0, 0, col ? dim : nullity - 1, col ? nullity - 1 : dim);
            if (nmod_poly_mat_is_kernel(W, shift, F, ORD_WEAK_POPOV, orients[o]))
            {
                flint_printf("missing row or column, accepted (kernel), m = %wd, n = %wd, orient = %wd\n", m, n, o);
                res = 0;
            }
        }

        nmod_poly_mat_window_clear(W);

        /* one dimension more than the length of the shift */
        nmod_poly_mat_init(Q, col ? dim + 1 : nullity, col ? nullity : dim + 1, prime);
        for (slong i = 0; i < nullity; i++)
            nmod_poly_one(nmod_poly_mat_entry(Q, col ? dim - i : i, col ? i : dim - i));
        if (nmod_poly_mat_is_kernel(Q, shift, F, WEAK_POPOV, orients[o]))
        {
            flint_printf("wrong dimension, accepted (kernel), m = %wd, n = %wd, orient = %wd\n", m, n, o);
            res = 0;
        }
        nmod_poly_mat_clear(Q);

        nmod_poly_mat_clear(K);
        flint_free(shift);
        flint_free(sdeg);
        flint_free(pivind);
    }

    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(F);
    return res;
}

TEST_FUNCTION_START(nmod_poly_mat_verification, state)
{
    /* [X^2 - X] is not an approximant basis for F = [1] at order 1 */
    {
        nmod_poly_mat_t F, P;
        nmod_poly_mat_init(F, 1, 1, 7);
        nmod_poly_mat_init(P, 1, 1, 7);
        nmod_poly_mat_one(F);
        nmod_poly_set_coeff_ui(nmod_poly_mat_entry(P, 0, 0), 2, 1);
        nmod_poly_set_coeff_ui(nmod_poly_mat_entry(P, 0, 0), 1, 6);
        if (nmod_poly_mat_is_approximant_basis(P, F, 1, NULL, ROW_LOWER))
            TEST_FUNCTION_FAIL("X^2 - X accepted\n");
        nmod_poly_mat_clear(F);
        nmod_poly_mat_clear(P);
    }

    for (slong i = 0; i < 200 * flint_test_multiplier(); i++)
    {
        const ulong prime = n_randtest_prime(state, 1);
        const slong m = 1 + n_randint(state, 6);
        const slong n = 1 + n_randint(state, 6);
        if (!_test_approximant(m, n, 1 + n_randint(state, 12), prime, state))
            TEST_FUNCTION_FAIL("");
        if (!_test_interpolant(m, n, 1 + n_randint(state, 12), prime, state))
            TEST_FUNCTION_FAIL("");
        if (!_test_kernel(m, n, n_randint(state, FLINT_MIN(m, n) + 1), 1 + n_randint(state, 5), prime, state))
            TEST_FUNCTION_FAIL("");
    }

    TEST_FUNCTION_END(state);
}
