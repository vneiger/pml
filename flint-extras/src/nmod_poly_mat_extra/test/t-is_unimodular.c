/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/test_helpers.h>

#include "nmod_poly_mat_utils.h"

/* random elementary operations: row i <- row i + q * row j, i != j */
static void _unimodulartest_randops(nmod_poly_mat_t A, slong count, flint_rand_t state)
{
    const slong n = A->r;
    nmod_poly_t q, t;
    nmod_poly_init(q, A->modulus);
    nmod_poly_init(t, A->modulus);

    for (slong c = 0; c < count && n > 1; c++)
    {
        const slong i = n_randint(state, n);
        const slong j = (i + 1 + n_randint(state, n - 1)) % n;
        nmod_poly_randtest(q, state, n_randint(state, 4));
        for (slong k = 0; k < A->c; k++)
        {
            nmod_poly_mul(t, q, nmod_poly_mat_entry(A, j, k));
            nmod_poly_add(nmod_poly_mat_entry(A, i, k), nmod_poly_mat_entry(A, i, k), t);
        }
    }

    nmod_poly_clear(q);
    nmod_poly_clear(t);
}

/* The input is built from a constant diagonal matrix with nonzero diagonal
 * entries, by elementary row operations, hence is unimodular; or the same with
 * one row multiplied by f before some of these operations, so that the
 * determinant is f up to a nonzero constant. The randomized version, which
 * compares the determinants at two distinct points, is always right when f is
 * zero or of degree 1, and is tested for f of degree 2 or 3 modulo a large
 * prime only. Rectangular matrices are not unimodular. */
TEST_FUNCTION_START(nmod_poly_mat_is_unimodular, state)
{
    int i;

    for (i = 0; i < 1000 * flint_test_multiplier(); i++)
    {
        const int large = n_randint(state, 2);
        const ulong prime = n_randprime(state, large ? 60 : 2 + n_randint(state, 10), 1);
        const slong n = n_randint(state, 7);

        nmod_poly_mat_t A, B;
        nmod_poly_mat_init(A, n, n, prime);
        nmod_poly_mat_init(B, n, n + 1, prime);

        for (slong k = 0; k < n; k++)
            nmod_poly_set_coeff_ui(nmod_poly_mat_entry(A, k, k), 0, 1 + n_randint(state, prime - 1));
        _unimodulartest_randops(A, n_randint(state, 8), state);

        if (!nmod_poly_mat_is_unimodular(A) || !nmod_poly_mat_is_unimodular_randomized(A, state))
            TEST_FUNCTION_FAIL("unimodular matrix, prime = %wu, n = %wd\n", prime, n);

        /* [A 0]: full rank, but not square */
        for (slong k = 0; k < n; k++)
            for (slong j = 0; j < n; j++)
                nmod_poly_set(nmod_poly_mat_entry(B, k, j), nmod_poly_mat_entry(A, k, j));

        if (nmod_poly_mat_is_unimodular(B) || nmod_poly_mat_is_unimodular_randomized(B, state))
            TEST_FUNCTION_FAIL("rectangular matrix, prime = %wu, n = %wd\n", prime, n);

        if (n > 0)
        {
            const slong k = n_randint(state, n);
            const slong deg = (slong) n_randint(state, large ? 5 : 3) - 1;
            nmod_poly_t f;
            nmod_poly_init(f, prime);
            if (deg > 0)
            {
                nmod_poly_randtest(f, state, deg);
                nmod_poly_set_coeff_ui(f, deg, 1 + n_randint(state, prime - 1));
            }
            for (slong j = 0; j < n; j++)
                nmod_poly_mul(nmod_poly_mat_entry(A, k, j), nmod_poly_mat_entry(A, k, j), f);
            _unimodulartest_randops(A, n_randint(state, 8), state);

            if (nmod_poly_mat_is_unimodular(A) || nmod_poly_mat_is_unimodular_randomized(A, state))
                TEST_FUNCTION_FAIL("matrix with determinant of degree %wd, prime = %wu, n = %wd\n",
                                   nmod_poly_degree(f), prime, n);
            nmod_poly_clear(f);
        }

        nmod_poly_mat_clear(A);
        nmod_poly_mat_clear(B);
    }

    TEST_FUNCTION_END(state);
}
