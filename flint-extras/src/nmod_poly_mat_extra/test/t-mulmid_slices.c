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

static const char * _mulmid_slices_names[4] = {
    "slices_columns", "slices_rows", "mul_slices_columns", "mul_slices_rows" };

/* one middle product by slices of length d, by the routine fun (in the
 * order of _mulmid_slices_names), against the product by nmod_poly_mat_mul
 * followed by a shift and a truncation; alias = 1 (resp. 2): res aliases
 * pmat1 (resp. pmat2), which requires the dimensions to allow it; res is a
 * window of a larger matrix; the operands must be left unchanged */
static int
_mulmid_slices_check(const nmod_poly_mat_t pmat1, slong len1,
                     const nmod_poly_mat_t pmat2, slong len2,
                     slong nlo, slong nhi, slong d, int fun, int alias,
                     flint_rand_t state)
{
    void (* f)(nmod_poly_mat_t, const nmod_poly_mat_t, slong,
               const nmod_poly_mat_t, slong, slong, slong, slong);
    nmod_poly_mat_t res, whole, res_true, copy1, copy2;
    int result;

    switch (fun)
    {
        case 0: f = _nmod_poly_mat_mulmid_slices_columns; break;
        case 1: f = _nmod_poly_mat_mulmid_slices_rows; break;
        case 2: f = _nmod_poly_mat_mulmid_mul_slices_columns; break;
        default: f = _nmod_poly_mat_mulmid_mul_slices_rows;
    }

    _window_test_init(res, whole, pmat1->r, pmat2->c, pmat1->modulus, 1);
    nmod_poly_mat_init(res_true, pmat1->r, pmat2->c, pmat1->modulus);
    nmod_poly_mat_init_set(copy1, pmat1);
    nmod_poly_mat_init_set(copy2, pmat2);

    if (nlo < nhi)
    {
        nmod_poly_mat_mul(res_true, pmat1, pmat2);
        nmod_poly_mat_shift_right(res_true, res_true, nlo);
        nmod_poly_mat_truncate(res_true, nhi - nlo);
    }

    nmod_poly_mat_randtest(res, state, 5);   /* stale data in the output */
    if (alias == 1)
    {
        nmod_poly_mat_set(res, pmat1);
        f(res, res, len1, copy2, len2, nlo, nhi, d);
    }
    else if (alias == 2)
    {
        nmod_poly_mat_set(res, pmat2);
        f(res, copy1, len1, res, len2, nlo, nhi, d);
    }
    else
        f(res, copy1, len1, copy2, len2, nlo, nhi, d);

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

TEST_FUNCTION_START(nmod_poly_mat_mulmid_slices, state)
{
    slong i;

    /* The four routines, forms (a) and (b), by columns and by rows: the
     * long operand on either side (the side of the routine or the other),
     * with a few columns (resp. rows) or more, dimensions 0 and 1 included,
     * zero and constant operands, entries of unequal lengths and zero
     * entries, length bounds sometimes larger than the actual lengths;
     * windows starting at 0, below the length of the short operand,
     * balanced, anywhere, reaching beyond len1 + len2 - 1, or empty; d from 1
     * to beyond the long length (every such d for one shape in eight);
     * aliasing. */
    for (i = 0; i < 2000 * flint_test_multiplier(); i++)
    {
        const int fun = (int) n_randint(state, 4);
        const int rows = fun & 1;
        const ulong prime = _slices_test_modulus(state);
        const slong lenshort = n_randint(state, 10);
        const slong lenlong = n_randint(state, n_randint(state, 4) ? 60 : 250);
        const int swap = (n_randint(state, 5) == 0);   /* long operand on the other side */
        const slong alen1 = (rows != swap) ? lenlong : lenshort;
        const slong alen2 = (rows != swap) ? lenshort : lenlong;
        const slong len1 = alen1 + ((n_randint(state, 4) == 0) ? n_randint(state, 4) : 0);
        const slong len2 = alen2 + ((n_randint(state, 4) == 0) ? n_randint(state, 4) : 0);
        const slong lsum = len1 + len2;
        const int all_d = (n_randint(state, 8) == 0);
        int alias = (int) n_randint(state, 3);
        slong outer = n_randint(state, 10);
        slong inner = n_randint(state, 10);
        slong thin = n_randint(state, 4) ? 1 + n_randint(state, 3) : n_randint(state, 12);
        slong m, k, n, nlo, nhi;

        switch (n_randint(state, 6))
        {
            case 0:   /* truncated products */
                nlo = 0;
                nhi = n_randint(state, lsum + 3);
                break;
            case 1:   /* nlo below the length of the short operand */
                nlo = n_randint(state, FLINT_MIN(len1, len2) + 1);
                nhi = nlo + n_randint(state, lsum + 3);
                break;
            case 2:   /* the residual of an approximant basis: nlo at least
                         the length of the short operand */
                nlo = FLINT_MIN(len1, len2) + n_randint(state, FLINT_MAX(len1, len2) + 1);
                nhi = nlo + 1 + n_randint(state, lsum + 1);
                break;
            case 3:   /* balanced */
                nlo = n_randint(state, lsum / 2 + 1);
                nhi = 2 * nlo;
                break;
            case 4:   /* reaching beyond len1 + len2 - 1 */
                nlo = n_randint(state, lsum + 1);
                nhi = lsum + n_randint(state, 10);
                break;
            default:  /* anything, possibly empty */
                nlo = n_randint(state, lsum + 3);
                nhi = n_randint(state, lsum + 5);
        }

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
        _slices_test_rand(pmat1, state, alen1);
        _slices_test_rand(pmat2, state, alen2);

        {
            const slong dmax = all_d ? lenlong + 3 : 1 + n_randint(state, lenlong + 3);
            for (slong d = all_d ? 1 : dmax; d <= dmax; d++)
                if (!_mulmid_slices_check(pmat1, len1, pmat2, len2, nlo, nhi, d,
                                          fun, alias, state))
                    TEST_FUNCTION_FAIL(
                            "%s, prime = %wu, m = %wd, k = %wd, n = %wd\n"
                            "len1 = %wd, len2 = %wd, nlo = %wd, nhi = %wd, d = %wd, alias = %d\n",
                            _mulmid_slices_names[fun], prime, m, k, n,
                            len1, len2, nlo, nhi, d, alias);
        }

        nmod_poly_mat_clear(pmat1);
        nmod_poly_mat_clear(pmat2);
    }

    TEST_FUNCTION_END(state);
}
