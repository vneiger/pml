/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* nmod_poly_mat_divrem_precomp: several dividends per precomputation, with
 * both precomputations (series with stored transforms, schoolbook) and the
 * rule, compared with nmod_poly_mat_divrem_right_column_reduced; column
 * reduced divisors with random column degrees (zero ones included) or
 * Popov-like (identity column leading matrix); quotients shorter than the
 * bound, and longer ones (no precomputation used); Q only, R only, Q or R
 * aliasing A; divisors which are not column reduced are rejected. */

#include <flint/test_helpers.h>

#include "nmod_poly_mat_division.h"
#include "division_test_utils.h"

TEST_FUNCTION_START(nmod_poly_mat_divrem_precomp, state)
{
    for (slong iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        const ulong p = _dtest_rand_prime(state);
        const slong m = n_randint(state, 6);
        const slong D = (n_randint(state, 3) == 0) ? 20 + n_randint(state, 30) : n_randint(state, 8);
        const slong sigma = 1 + ((n_randint(state, 2) == 0) ? n_randint(state, 8) : n_randint(state, 60));
        const int method = (int) n_randint(state, 4) - 1;  /* rule, series, none, schoolbook */
        slong * buf = flint_malloc((2 * FLINT_MAX(m, 1)) * sizeof(slong));
        slong * rs = buf, * cs = buf + FLINT_MAX(m, 1);
        nmod_poly_mat_t B;
        nmod_poly_mat_divrem_precomp_t pre;
        int res = 1;

        nmod_poly_mat_init(B, m, m, p);
        for (slong j = 0; j < m; j++)
        {
            rs[j] = 0;
            cs[j] = (n_randint(state, 4) == 0) ? 0 : (slong) n_randint(state, D + 1);
        }
        if (n_randint(state, 3) == 0)
            nmod_poly_mat_rand_popov(B, state, NULL, cs, NULL, ROW_LOWER);
        else
            _dtest_rand_shifted(B, rs, cs, state);
        const int valid = (m == 0) || nmod_poly_mat_is_reduced(B, NULL, COL_UPPER);

        const int ok = _nmod_poly_mat_divrem_precomp_init(pre, B, sigma, method);
        if (ok != valid)
            TEST_FUNCTION_FAIL("init returned %d, expected %d (p = %wu, m = %wd)\n", ok, valid, p, m);

        for (slong t = 0; ok && t < 3 && res; t++)
        {
            const slong k = n_randint(state, 5);
            nmod_poly_mat_t A, Q, R, Q2, R2, T;
            nmod_poly_mat_init(A, k, m, p);
            nmod_poly_mat_init(Q, k, m, p);
            nmod_poly_mat_init(R, k, m, p);
            nmod_poly_mat_init(Q2, k, m, p);
            nmod_poly_mat_init(R2, k, m, p);
            /* quotient length at most sigma, or up to 2 sigma (no
             * precomputation used), or short */
            const slong len = (n_randint(state, 4) == 0) ? 2 * sigma : (slong) n_randint(state, sigma + 1);
            for (slong i = 0; i < k; i++)
            {
                const slong li = n_randint(state, len + 1);
                for (slong j = 0; j < m; j++)
                    if (cs[j] + li > 0)
                        nmod_poly_rand(nmod_poly_mat_entry(A, i, j), state, cs[j] + li);
            }

            nmod_poly_mat_divrem_right_column_reduced(Q2, R2, A, B);
            nmod_poly_mat_randtest(Q, state, 3);
            nmod_poly_mat_randtest(R, state, 3);
            nmod_poly_mat_divrem_precomp(Q, R, A, pre);
            if (!nmod_poly_mat_equal(Q, Q2) || !nmod_poly_mat_equal(R, R2))
                res = 0;
            /* Q only, R only, R aliasing A */
            nmod_poly_mat_randtest(Q, state, 3);
            nmod_poly_mat_divrem_precomp(Q, NULL, A, pre);
            if (!nmod_poly_mat_equal(Q, Q2))
                res = 0;
            nmod_poly_mat_randtest(R, state, 3);
            nmod_poly_mat_divrem_precomp(NULL, R, A, pre);
            if (!nmod_poly_mat_equal(R, R2))
                res = 0;
            nmod_poly_mat_init_set(T, A);
            nmod_poly_mat_divrem_precomp(Q, T, T, pre);
            if (!nmod_poly_mat_equal(T, R2) || !nmod_poly_mat_equal(Q, Q2))
                res = 0;
            /* Q aliasing A */
            nmod_poly_mat_set(T, A);
            nmod_poly_mat_divrem_precomp(T, R, T, pre);
            if (!nmod_poly_mat_equal(T, Q2) || !nmod_poly_mat_equal(R, R2))
                res = 0;

            if (!res)
            {
                flint_printf("p = %wu, m = %wd, k = %wd, sigma = %wd, len = %wd, method %d\ncs = ",
                             p, m, k, sigma, len, pre->method);
                for (slong j = 0; j < m; j++)
                    flint_printf("%wd ", cs[j]);
                flint_printf("\n");
            }
            nmod_poly_mat_clear(T);
            nmod_poly_mat_clear(A);
            nmod_poly_mat_clear(Q);
            nmod_poly_mat_clear(R);
            nmod_poly_mat_clear(Q2);
            nmod_poly_mat_clear(R2);
        }

        if (ok)
            nmod_poly_mat_divrem_precomp_clear(pre);
        nmod_poly_mat_clear(B);
        flint_free(buf);
        if (!res)
            TEST_FUNCTION_FAIL("iteration %wd\n", iter);
    }

    TEST_FUNCTION_END(state);
}
