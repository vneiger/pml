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
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_extra/impl.h"
#include "slices_test_utils.h"
#include "window_test_utils.h"

/* one product by slices of length d, of the columns of pmat2 (rows == 0,
 * with the length bound len) or of the rows of pmat1 (rows == 1), against
 * nmod_poly_mat_mul; alias = 1 (resp. 2): res aliases pmat1 (resp. pmat2),
 * which requires the dimensions to allow it; res is a window of a larger
 * matrix; the operands must be left unchanged */
static int
_mul_slices_check(const nmod_poly_mat_t pmat1, const nmod_poly_mat_t pmat2,
                  slong len, slong d, int rows, int alias, flint_rand_t state)
{
    nmod_poly_mat_t res, whole, res_true, copy1, copy2;
    int result;

    _window_test_init(res, whole, pmat1->r, pmat2->c, pmat1->modulus, 1);
    nmod_poly_mat_init(res_true, pmat1->r, pmat2->c, pmat1->modulus);
    nmod_poly_mat_init_set(copy1, pmat1);
    nmod_poly_mat_init_set(copy2, pmat2);

    nmod_poly_mat_mul(res_true, pmat1, pmat2);

    nmod_poly_mat_randtest(res, state, 5);   /* stale data in the output */
    if (alias == 1)
    {
        nmod_poly_mat_set(res, pmat1);
        if (rows)
            _nmod_poly_mat_mul_slices_rows(res, res, len, copy2, d);
        else
            _nmod_poly_mat_mul_slices_columns(res, res, copy2, len, d);
    }
    else if (alias == 2)
    {
        nmod_poly_mat_set(res, pmat2);
        if (rows)
            _nmod_poly_mat_mul_slices_rows(res, copy1, len, res, d);
        else
            _nmod_poly_mat_mul_slices_columns(res, copy1, res, len, d);
    }
    else if (rows)
        _nmod_poly_mat_mul_slices_rows(res, copy1, len, copy2, d);
    else
        _nmod_poly_mat_mul_slices_columns(res, copy1, copy2, len, d);

    result = nmod_poly_mat_equal(res, res_true)
             && _window_test_unchanged(res, whole)
             && nmod_poly_mat_equal(copy1, pmat1)
             && nmod_poly_mat_equal(copy2, pmat2);

    nmod_poly_mat_clear(copy2);
    nmod_poly_mat_clear(copy1);
    nmod_poly_mat_clear(res_true);
    nmod_poly_mat_clear(whole);

    return result;
}

TEST_FUNCTION_START(nmod_poly_mat_mul_slices, state)
{
    slong i;

    /* the views of slices (impl.h), overlapping or not, against slices
     * built by truncations and shifts of the entries */
    for (i = 0; i < 300 * flint_test_multiplier(); i++)
    {
        const int rows = (int) n_randint(state, 2);
        const ulong prime = _slices_test_modulus(state);
        const slong r = n_randint(state, 6);
        const slong c = n_randint(state, 6);
        const slong e = n_randint(state, 8);
        const slong s = n_randint(state, 30);
        const slong d = 1 + n_randint(state, 10);
        const slong l = 1 + n_randint(state, 15);
        const slong h = n_randint(state, 60);
        nmod_poly_mat_t pmat, view, slices;
        nmod_poly_t tmp;

        nmod_poly_mat_init(pmat, r, c, prime);
        _slices_test_rand(pmat, state, n_randint(state, 60));
        nmod_poly_mat_init(slices, rows ? e * r : r, rows ? c : e * c, prime);
        nmod_poly_init(tmp, prime);
        for (slong a = 0; a < r; a++)
            for (slong b = 0; b < c; b++)
                for (slong j = 0; j < e; j++)
                {
                    nmod_poly_set_trunc(tmp, nmod_poly_mat_entry(pmat, a, b),
                                        FLINT_MIN(s + j * d + l, h));
                    nmod_poly_shift_right(tmp, tmp, s + j * d);
                    nmod_poly_set(rows ? nmod_poly_mat_entry(slices, a * e + j, b)
                                       : nmod_poly_mat_entry(slices, a, b * e + j), tmp);
                }

        if (rows)
            _nmod_poly_mat_view_init_slices_rows(view, pmat, e, s, d, l, h);
        else
            _nmod_poly_mat_view_init_slices_columns(view, pmat, e, s, d, l, h);

        if (!nmod_poly_mat_equal(view, slices))
            TEST_FUNCTION_FAIL(
                    "views of slices: %s, prime = %wu, r = %wd, c = %wd\n"
                    "e = %wd, s = %wd, d = %wd, l = %wd, h = %wd\n",
                    rows ? "rows" : "columns", prime, r, c, e, s, d, l, h);

        _nmod_poly_mat_view_clear(view);
        nmod_poly_clear(tmp);
        nmod_poly_mat_clear(slices);
        nmod_poly_mat_clear(pmat);
    }

    /* The internal routines: the long operand on either side, with a few
     * columns (resp. rows) or more, dimensions 0 and 1 included, zero and
     * constant operands, entries of unequal lengths and zero entries, a
     * length bound sometimes larger than the actual lengths, slices of length
     * from 1 to beyond the long length; for one shape in eight, every d from
     * 1 to beyond the long length; aliasing. */
    for (i = 0; i < 1000 * flint_test_multiplier(); i++)
    {
        const int rows = (int) n_randint(state, 2);
        const ulong prime = _slices_test_modulus(state);
        const slong lenshort = n_randint(state, 10);
        const slong lenlong = n_randint(state, n_randint(state, 4) ? 60 : 300);
        const slong len = lenlong + ((n_randint(state, 4) == 0) ? n_randint(state, 5) : 0);
        const int all_d = (n_randint(state, 8) == 0);
        int alias = (int) n_randint(state, 3);
        /* short operand outer x inner, thin dimension of the long operand */
        slong outer = n_randint(state, 10);
        slong inner = n_randint(state, 10);
        slong thin = n_randint(state, 4) ? 1 + n_randint(state, 3) : n_randint(state, 12);
        slong m, k, n;

        /* aliasing: res = pmat1 needs n == k, res = pmat2 needs m == k */
        if (alias == (rows ? 1 : 2))
            outer = inner;
        else if (alias != 0)
            thin = inner;

        k = inner;
        m = rows ? thin : outer;
        n = rows ? outer : thin;

        nmod_poly_mat_t pmat1, pmat2;
        nmod_poly_mat_init(pmat1, m, k, prime);
        nmod_poly_mat_init(pmat2, k, n, prime);
        _slices_test_rand(pmat1, state, rows ? lenlong : lenshort);
        _slices_test_rand(pmat2, state, rows ? lenshort : lenlong);

        if (all_d)
        {
            for (slong d = 1; d <= len + 2; d++)
                if (!_mul_slices_check(pmat1, pmat2, len, d, rows, alias, state))
                    TEST_FUNCTION_FAIL(
                            "%s, prime = %wu, m = %wd, k = %wd, n = %wd\n"
                            "lenshort = %wd, lenlong = %wd, len = %wd, d = %wd, alias = %d\n",
                            rows ? "rows" : "columns", prime, m, k, n,
                            lenshort, lenlong, len, d, alias);
        }
        else
        {
            const slong d = 1 + n_randint(state, len + 3);
            if (!_mul_slices_check(pmat1, pmat2, len, d, rows, alias, state))
                TEST_FUNCTION_FAIL(
                        "%s, prime = %wu, m = %wd, k = %wd, n = %wd\n"
                        "lenshort = %wd, lenlong = %wd, len = %wd, d = %wd, alias = %d\n",
                        rows ? "rows" : "columns", prime, m, k, n,
                        lenshort, lenlong, len, d, alias);
        }

        nmod_poly_mat_clear(pmat1);
        nmod_poly_mat_clear(pmat2);
    }

    /* nmod_poly_mat_multiply on shapes around its rule for the products by
     * slices (_nmod_poly_mat_mul_slices_wanted), the long operand on either
     * side, entries of unequal lengths and zero entries, aliasing; at least
     * a quarter of them must go by slices */
    {
        slong nsliced = 0;
        const slong ntests = 300 * flint_test_multiplier();

        for (i = 0; i < ntests; i++)
        {
            const int rows = (int) n_randint(state, 2);
            const ulong prime = _slices_test_modulus(state);
            const slong lenshort = 2 + n_randint(state, 40);
            const slong lenlong = lenshort * (4 + n_randint(state, 30));
            int alias = (int) n_randint(state, 3);
            slong outer = 8 + n_randint(state, 16);
            slong inner = 8 + n_randint(state, 16);
            slong thin = 1 + n_randint(state, 4);
            slong m, k, n, len1, len2, d;
            int srows;

            if (alias == (rows ? 1 : 2))
                outer = inner;
            else if (alias != 0)
                thin = inner;   /* a square long operand: rarely by slices */

            k = inner;
            m = rows ? thin : outer;
            n = rows ? outer : thin;

            nmod_poly_mat_t pmat1, pmat2;
            nmod_poly_mat_init(pmat1, m, k, prime);
            nmod_poly_mat_init(pmat2, k, n, prime);
            for (slong r = 0; r < m; r++)
                for (slong c = 0; c < k; c++)
                    if (n_randint(state, 6))
                        nmod_poly_randtest(nmod_poly_mat_entry(pmat1, r, c), state,
                                n_randint(state, (rows ? lenlong : lenshort) + 1));
            for (slong r = 0; r < k; r++)
                for (slong c = 0; c < n; c++)
                    if (n_randint(state, 6))
                        nmod_poly_randtest(nmod_poly_mat_entry(pmat2, r, c), state,
                                n_randint(state, (rows ? lenshort : lenlong) + 1));

            len1 = nmod_poly_mat_max_length(pmat1);
            len2 = nmod_poly_mat_max_length(pmat2);
            d = (len1 >= 2 && len2 >= 2)
                ? _nmod_poly_mat_mul_slices_wanted(&srows, m, k, n, len1, len2, prime) : 0;
            if (d > 0)
                nsliced++;

            {
                nmod_poly_mat_t res, whole, res_true, copy1, copy2;
                _window_test_init(res, whole, m, n, prime, 1);
                nmod_poly_mat_init(res_true, m, n, prime);
                nmod_poly_mat_init_set(copy1, pmat1);
                nmod_poly_mat_init_set(copy2, pmat2);
                nmod_poly_mat_mul(res_true, pmat1, pmat2);

                nmod_poly_mat_randtest(res, state, 5);
                if (alias == 1)
                {
                    nmod_poly_mat_set(res, pmat1);
                    nmod_poly_mat_multiply(res, res, copy2);
                }
                else if (alias == 2)
                {
                    nmod_poly_mat_set(res, pmat2);
                    nmod_poly_mat_multiply(res, copy1, res);
                }
                else
                    nmod_poly_mat_multiply(res, copy1, copy2);

                if (!nmod_poly_mat_equal(res, res_true)
                    || !_window_test_unchanged(res, whole)
                    || !nmod_poly_mat_equal(copy1, pmat1)
                    || !nmod_poly_mat_equal(copy2, pmat2))
                    TEST_FUNCTION_FAIL(
                            "multiply: prime = %wu, m = %wd, k = %wd, n = %wd\n"
                            "len1 = %wd, len2 = %wd, d = %wd, alias = %d\n",
                            prime, m, k, n, len1, len2, d, alias);

                nmod_poly_mat_clear(copy2);
                nmod_poly_mat_clear(copy1);
                nmod_poly_mat_clear(res_true);
                nmod_poly_mat_clear(whole);
            }

            nmod_poly_mat_clear(pmat1);
            nmod_poly_mat_clear(pmat2);
        }

#if !defined(PML_TUNE_BUILD) && !defined(NMOD_POLY_MAT_EXTRA_TUNE_PARAMS_H)
        /* a property of the default rule: in make check-tune, and after make
           tune (tune/params.h), the knobs of the rule take other values */
        if (4 * nsliced < ntests)
            TEST_FUNCTION_FAIL("multiply: only %wd shapes out of %wd go by slices\n",
                               nsliced, ntests);
#else
        (void) nsliced;
#endif
    }

    TEST_FUNCTION_END(state);
}
