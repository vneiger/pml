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
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_linsolve.h"
#include "nmod_poly_mat_utils.h"
#include "window_test_utils.h"

/* Tests nmod_poly_mat_solve_series, _nmod_poly_mat_solve_series (with a
 * random method), nmod_poly_mat_solve_series_basecase and
 * _nmod_poly_mat_solve_series_divconquer (with random leaf widths and choices
 * of stored transforms), against nmod_poly_mat_solve_series_dixon: the
 * solution is unique, so the outputs must be equal. */

/* checks that X has length at most prec and that X A = B mod x^prec (X zero
 * if prec <= 0) */
static int _sstest_check(const nmod_poly_mat_t X, const nmod_poly_mat_t A,
                         const nmod_poly_mat_t B, slong prec)
{
    if (prec <= 0)
        return nmod_poly_mat_is_zero(X);
    if (nmod_poly_mat_max_length(X) > prec)
        return 0;
    nmod_poly_mat_t P;
    nmod_poly_mat_init(P, B->r, B->c, B->modulus);
    nmod_poly_mat_mul(P, X, A);
    nmod_poly_mat_sub(P, P, B);
    nmod_poly_mat_truncate(P, prec);
    const int ok = nmod_poly_mat_is_zero(P);
    nmod_poly_mat_clear(P);
    return ok;
}

/* random m x m matrix with entries of length < len (at least 1), whose
 * constant coefficient is replaced by a random matrix of rank `rk0`; with
 * `full`, all entries have length exactly len (nonzero leading coefficients),
 * so that deg(A) = len - 1 */
static void _sstest_rand(nmod_poly_mat_t A, slong len, slong rk0, int full, flint_rand_t state)
{
    const slong m = A->r;
    if (full)
        nmod_poly_mat_rand(A, state, len);
    else
        nmod_poly_mat_randtest(A, state, len);
    if (m > 0)
    {
        nmod_mat_t C;
        nmod_mat_init(C, m, m, A->modulus);
        nmod_mat_randrank(C, state, rk0);
        if (n_randint(state, 2))
            nmod_mat_randops(C, state, m);
        for (slong i = 0; i < m; i++)
            for (slong j = 0; j < m; j++)
                nmod_poly_set_coeff_ui(nmod_poly_mat_entry(A, i, j), 0, nmod_mat_entry(C, i, j));
        nmod_mat_clear(C);
    }
}

/* the solver under test, by number: 0 general interface, 1 basecase (with
 * the choice precomp for the dot products), 2 divide and conquer with the
 * given base and precomp, 3 general interface with the given method */
static int _sstest_solve(nmod_poly_mat_t X, const nmod_poly_mat_t A,
                         const nmod_poly_mat_t B, slong prec,
                         int which, slong base, int precomp, int method)
{
    if (which == 0)
        return nmod_poly_mat_solve_series(X, A, B, prec);
    if (which == 1)
        return _nmod_poly_mat_solve_series_basecase(X, A, B, prec, precomp);
    if (which == 3)
        return _nmod_poly_mat_solve_series(X, A, B, prec, method);
    return _nmod_poly_mat_solve_series_divconquer(X, A, B, prec, base, precomp);
}

TEST_FUNCTION_START(nmod_poly_mat_solve_series, state)
{
    int i, result;

    for (i = 0; i < 600 * flint_test_multiplier(); i++)
    {
        /* moduli from 2 bits (2 or 3) to 64 bits, and the 50-bit FFT prime */
        const ulong prime = (n_randint(state, 8) == 0) ? UWORD(1108307720798209)
                            : n_randprime(state, 2 + n_randint(state, 63), 1);
        /* dimensions: mostly small, sometimes larger (the stored transforms
         * are only used for m len(A) of at least a few tens, unless forced);
         * n may be 0, or larger than m */
        const int big = (n_randint(state, 8) == 0);
        const slong m = n_randint(state, big ? 24 : 7);
        const slong n = n_randint(state, big ? 10 : 7);
        /* length of A: sometimes 1 (constant), small, or long */
        const slong lenA = (n_randint(state, 8) == 0) ? 1
                           : 1 + n_randint(state, (n_randint(state, 4) == 0) ? 120 : 12);
        /* precision: sometimes nonpositive, sometimes at most deg(A) */
        slong prec;
        switch (n_randint(state, 8))
        {
            case 0: prec = (slong) n_randint(state, 3) - 2; break;
            case 1: prec = 1 + n_randint(state, lenA + 1); break;
            default: prec = n_randint(state, big ? 400 : 200);
        }
        /* length of B: short, or at least prec */
        const slong lenB = (n_randint(state, 4) == 0) ? FLINT_MAX(prec, 0) + (slong) n_randint(state, 30)
                                                      : (slong) n_randint(state, 30);
        /* rank of A(0): mostly full */
        const slong rk0 = (n_randint(state, 4) == 0) ? (slong) n_randint(state, m + 1) : m;
        const int full = n_randint(state, 2);
        /* solver, leaf width (nonpositive: default), stored transforms for the
         * divide and conquer or dot products for the basecase (-1: default),
         * method of the general interface (-1: the rule, 3: truncated inverse
         * and one product) */
        const int which = n_randint(state, 4);
        const slong base = (n_randint(state, 4) == 0) ? 0 : 1 + n_randint(state, 40);
        const int precomp = (int) n_randint(state, 3) - 1;
        const int method = (int) n_randint(state, 5) - 1;

        nmod_poly_mat_t A, B, X, Y, Z, whole;
        nmod_poly_mat_init(A, m, m, prime);
        nmod_poly_mat_init(B, n, m, prime);
        nmod_poly_mat_init(X, n, m, prime);
        /* Y is a window: aliasing must work for matrices which do not own
         * their entries */
        _window_test_init(Y, whole, n, m, prime, 1);
        nmod_poly_mat_init(Z, n, m, prime);
        _sstest_rand(A, lenA, rk0, full, state);
        nmod_poly_mat_randtest(B, state, lenB);

        const int expected = (rk0 == m || prec <= 0);

        /* return value, correctness, X not modified in case of failure */
        nmod_poly_mat_randtest(X, state, 3);
        nmod_poly_mat_set(Z, X);
        result = (_sstest_solve(X, A, B, prec, which, base, precomp, method) == expected);
        if (result && expected)
            result = _sstest_check(X, A, B, prec);
        if (result && !expected)
            result = nmod_poly_mat_equal(X, Z);

        /* same as Dixon's lifting */
        if (result && expected)
        {
            result = (nmod_poly_mat_solve_series_dixon(Y, A, B, 0, prec) == 1)
                     && nmod_poly_mat_equal(X, Y);
        }

        /* aliasing X and B */
        if (result)
        {
            nmod_poly_mat_set(Y, B);
            result = (_sstest_solve(Y, A, Y, prec, which, base, precomp, method) == expected)
                     && nmod_poly_mat_equal(Y, expected ? X : B);
        }

        /* aliasing X and A */
        if (result && n == m)
        {
            nmod_poly_mat_set(Y, A);
            result = (_sstest_solve(Y, Y, B, prec, which, base, precomp, method) == expected)
                     && nmod_poly_mat_equal(Y, expected ? X : A);
        }

        if (!result || !_window_test_unchanged(Y, whole))
            TEST_FUNCTION_FAIL("prime = %wu, m = %wd, n = %wd, lenA = %wd, lenB = %wd, prec = %wd, rk0 = %wd, full = %d, which = %d, base = %wd, precomp = %d, method = %d\n",
                               prime, m, n, lenA, lenB, prec, rk0, full, which, base, precomp, method);

        nmod_poly_mat_clear(A);
        nmod_poly_mat_clear(B);
        nmod_poly_mat_clear(X);
        nmod_poly_mat_clear(whole);
        nmod_poly_mat_clear(Z);
    }

    /* larger cases, with all three solvers on the same input: one row or a
     * few, precision a few times deg(A) or many times; the stored transforms
     * are used in the divide and conquer */
    for (i = 0; i < 6 * flint_test_multiplier(); i++)
    {
        const ulong prime = (i % 2) ? UWORD(1108307720798209)
                                    : n_randprime(state, 20 + n_randint(state, 45), 1);
        const slong m = 8 + n_randint(state, 40);
        const slong n = 1 + n_randint(state, 4);
        const slong lenA = 2 + n_randint(state, 80);
        const slong prec = (i % 3 == 0) ? lenA + n_randint(state, 20)
                                        : (2 + n_randint(state, 30)) * lenA;
        const slong lenB = 1 + n_randint(state, lenA + 1);

        nmod_poly_mat_t A, B, X, Y;
        nmod_poly_mat_init(A, m, m, prime);
        nmod_poly_mat_init(B, n, m, prime);
        nmod_poly_mat_init(X, n, m, prime);
        nmod_poly_mat_init(Y, n, m, prime);
        _sstest_rand(A, lenA, m, 1, state);
        nmod_poly_mat_rand(B, state, lenB);

        result = (nmod_poly_mat_solve_series_dixon(X, A, B, 0, prec) == 1)
                 && _sstest_check(X, A, B, prec);
        int which = 0;
        slong base = 0;
        for ( ; which < 3 && result; which++)
        {
            base = (which == 2) ? 1 + n_randint(state, 40) : 0;
            result = (_sstest_solve(Y, A, B, prec, which, base, -1, -1) == 1)
                     && nmod_poly_mat_equal(X, Y);
        }
        if (!result)
            TEST_FUNCTION_FAIL("(large) prime = %wu, m = %wd, n = %wd, lenA = %wd, lenB = %wd, prec = %wd, which = %d, base = %wd\n",
                               prime, m, n, lenA, lenB, prec, which - 1, base);

        nmod_poly_mat_clear(A);
        nmod_poly_mat_clear(B);
        nmod_poly_mat_clear(X);
        nmod_poly_mat_clear(Y);
    }

    TEST_FUNCTION_END(state);
}
