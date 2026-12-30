/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/flint.h>
#include <flint/ulong_extras.h>
#include <flint/nmod_poly_mat.h>
#include <flint/test_helpers.h>

#include "nmod_poly_mat_multiply.h"
#include "mul_test_utils.h"
#include "window_test_utils.h"

/* one product by the stored transforms (for _mul_test_largest_random) */
static void _precomp_right_window(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, slong len1,
                                  const nmod_poly_mat_t pmat2, slong len2,
                                  slong nlo, slong nhi, ulong membytes)
{
    nmod_poly_mat_mulmid_precomp_right_t pre;
    (void) len2; (void) membytes;
    _nmod_poly_mat_mulmid_precomp_right_init(pre, pmat2, len1, nlo, nhi, 1);
    nmod_poly_mat_mulmid_precomp_right(res, pmat1, pre, nhi);
    nmod_poly_mat_mulmid_precomp_right_clear(pre);
}

TEST_FUNCTION_START(nmod_poly_mat_mulmid_precomp_right, state)
{
    const slong nthreads_save = flint_get_num_threads();
    int i, result = 1;

    for (i = 0; i < 300 * flint_test_multiplier(); i++)
    {
        const ulong prime = n_randprime(state, 2 + n_randint(state, 63), 1);

        /* dimensions: mostly small, some row vectors, sometimes zero */
        slong m = (n_randint(state, 4) == 0) ? 1 : (slong) n_randint(state, 12);
        slong k = n_randint(state, 12);
        slong n = n_randint(state, 12);

        /* lengths and window: random, the shapes of Dixon's lifting (low
         * product by a long operand, and middle product by a short one of a
         * long left operand), or very short left operands and a long right
         * one (remainders of a division by a fixed divisor, where
         * nmod_poly_mat_mulmid may take FLINT's product) */
        slong len1, len2, nlo, nhi;
        switch (n_randint(state, 4))
        {
            case 0:
                len1 = n_randint(state, 40);
                len2 = n_randint(state, 40);
                nlo = n_randint(state, 40);
                nhi = n_randint(state, 80);
                break;
            case 1:
                len2 = 1 + n_randint(state, 60);
                len1 = 1 + n_randint(state, 20);
                nlo = 0;
                nhi = len2;
                break;
            case 2:
                len1 = 1 + n_randint(state, 16);
                len2 = 257 + n_randint(state, 200);
                nlo = 0;
                nhi = len2 - (slong) n_randint(state, 2);
                break;
            default:
                len1 = 1 + n_randint(state, 60);
                len2 = 1 + n_randint(state, 20);
                nlo = len1 - 1;
                nhi = len1 + len2 - 1;
        }
        int method = (int) n_randint(state, 3) - 1;

        /* sometimes long enough for the stored transforms to be computed
         * and used by several threads */
        if (n_randint(state, 30) == 0)
        {
            m = 1 + n_randint(state, 3);
            k = 13 + n_randint(state, 3);
            n = 13 + n_randint(state, 3);
            len1 = 2000 + n_randint(state, 200);
            len2 = 2000 + n_randint(state, 200);
            nlo = (n_randint(state, 2)) ? 0 : len1 - 1;
            nhi = nlo + len2;
            method = 1;
        }
        flint_set_num_threads(1 + n_randint(state, 4));

        nmod_poly_mat_t pmat1, pmat2, res, whole, expected;
        nmod_poly_mat_init(pmat2, k, n, prime);
        nmod_poly_mat_randtest(pmat2, state, len2);

        /* sometimes without a bound on the lengths of the left operands */
        const slong bound1 = (n_randint(state, 6) == 0) ? WORD_MAX : len1;

        nmod_poly_mat_mulmid_precomp_right_t pre;
        _nmod_poly_mat_mulmid_precomp_right_init(pre, pmat2, bound1, nlo, nhi, method);

        /* several products with the same precomputation: left operands
         * possibly shorter than len1, or longer (fallback, then with a
         * result possibly longer than len1 + len2 - 1), or longer than nhi
         * (truncated), windows possibly shorter, or longer than at
         * initialization (reduced to nhi), and aliasing res and pmat1 */
        for (slong j = 0; j < 4 && result; j++)
        {
            slong l1;
            switch (n_randint(state, 6))
            {
                case 0: l1 = len1 + 1 + (slong) n_randint(state, 5); break;
                case 1: l1 = nhi + 1 + (slong) n_randint(state, 5); break;
                default: l1 = (slong) n_randint(state, len1 + 1);
            }
            slong h = (n_randint(state, 4) == 0) ? nhi + (slong) n_randint(state, 5)
                                                 : nlo + (slong) n_randint(state, FLINT_MAX(nhi - nlo, 0) + 2);
            const slong hh = FLINT_MIN(h, nhi);

            nmod_poly_mat_init(pmat1, m, k, prime);
            _window_test_init(res, whole, m, n, prime, 1);
            nmod_poly_mat_init(expected, m, n, prime);
            nmod_poly_mat_randtest(pmat1, state, l1);
            nmod_poly_mat_randtest(res, state, 3);

            /* reference: full product, then shift and truncation */
            if (nlo < hh)
            {
                nmod_poly_mat_mul(expected, pmat1, pmat2);
                nmod_poly_mat_shift_right(expected, expected, nlo);
                nmod_poly_mat_truncate(expected, hh - nlo);
            }

            if (n_randint(state, 4) == 0 && k == n)
            {
                nmod_poly_mat_set(res, pmat1);
                nmod_poly_mat_mulmid_precomp_right(res, res, pre, h);
            }
            else
                nmod_poly_mat_mulmid_precomp_right(res, pmat1, pre, h);
            result = nmod_poly_mat_equal(res, expected) && _window_test_unchanged(res, whole);

            if (!result)
                TEST_FUNCTION_FAIL("prime = %wu, m = %wd, k = %wd, n = %wd, len1 = %wd, len2 = %wd, "
                                   "nlo = %wd, nhi = %wd, method = %d, fft = %d, l1 = %wd, h = %wd\n",
                                   prime, m, k, n, bound1, len2, nlo, nhi, method,
                                   nmod_poly_mat_mulmid_precomp_right_is_fft(pre), l1, h);

            nmod_poly_mat_clear(pmat1);
            nmod_poly_mat_clear(whole);
            nmod_poly_mat_clear(expected);
        }

        nmod_poly_mat_mulmid_precomp_right_clear(pre);
        nmod_poly_mat_clear(pmat2);
    }

    flint_set_num_threads(nthreads_save);

    if (!_mul_test_largest_random(_precomp_right_window, state))
        TEST_FUNCTION_FAIL("bound on the coefficients\n");

    TEST_FUNCTION_END(state);
}
