/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Shared by the tests of the products and middle products. */

#ifndef NMOD_POLY_MAT_EXTRA_MUL_TEST_UTILS_H
#define NMOD_POLY_MAT_EXTRA_MUL_TEST_UTILS_H

#include <flint/nmod.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/nmod_vec.h>
#include <flint/ulong_extras.h>

/* a middle product with a memory bound (impl.h) */
typedef void (* _mul_test_bounded_fn)(nmod_poly_mat_t, const nmod_poly_mat_t, slong,
                                      const nmod_poly_mat_t, slong, slong, slong, ulong);

/* the window [nlo, nhi) of the product of a 1 x k by a k x 1 matrix, with
 * entries of length len whose coefficients are all modn - 1: the integers
 * reduced modulo modn are the largest possible, k min(t + 1, 2 len - 1 - t)
 * times (modn - 1)^2 for the coefficient t (the bound of 1 byte only avoids
 * that the storage is kept for later products) */
static inline int
_mul_test_largest(_mul_test_bounded_fn fun, ulong modn, slong k, slong len, slong nlo, slong nhi)
{
    nmod_poly_mat_t pmat1, pmat2, res;
    nmod_t mod;
    int result = 1;

    nmod_init(&mod, modn);
    nmod_poly_mat_init(pmat1, 1, k, modn);
    nmod_poly_mat_init(pmat2, k, 1, modn);
    nmod_poly_mat_init(res, 1, 1, modn);

    for (slong l = 0; l < k; l++)
    {
        nmod_poly_struct * f = nmod_poly_mat_entry(pmat1, 0, l);
        nmod_poly_fit_length(f, len);
        for (slong t = 0; t < len; t++)
            f->coeffs[t] = modn - 1;
        _nmod_poly_set_length(f, len);
        nmod_poly_set(nmod_poly_mat_entry(pmat2, l, 0), f);
    }

    fun(res, pmat1, len, pmat2, len, nlo, nhi, 1);

    if (nmod_poly_mat_max_length(res) > nhi - nlo)
        result = 0;
    for (slong t = nlo; t < nhi && result; t++)
    {
        const ulong count = FLINT_MIN(t + 1, 2 * len - 1 - t);
        result = (nmod_poly_get_coeff_ui(nmod_poly_mat_entry(res, 0, 0), t - nlo)
                  == nmod_mul(nmod_set_ui(k, mod), nmod_set_ui(count, mod), mod));
    }

    nmod_poly_mat_clear(pmat1);
    nmod_poly_mat_clear(pmat2);
    nmod_poly_mat_clear(res);

    return result;
}

/* The bound on these integers, which gives the number of 50-bit primes of
 * the fft_small transforms, depends on the inner dimension k. Here, moduli
 * 2^b - 1 and k len around 2^(50 np - 2 b), for np = 1 and 2 primes: their
 * product is between 2^(50 np - 1) and 2^(50 np). */
static inline int
_mul_test_largest_random(_mul_test_bounded_fn fun, flint_rand_t state)
{
    for (slong i = 0; i < 50 * flint_test_multiplier(); i++)
    {
        const slong np = 1 + n_randint(state, 2);
        const slong b = 25 * np - 2 - n_randint(state, 6);
        const slong bound = WORD(1) << (50 * np - 2 * b);
        const slong k = 2 + n_randint(state, 100);
        const slong len = 1 + (bound / 2 + n_randint(state, 3 * bound / 2)) / k;
        const int full = n_randint(state, 2);

        if (!_mul_test_largest(fun, (UWORD(1) << b) - 1, k, len,
                               full ? 0 : len - 1, full ? 2 * len - 1 : len))
        {
            flint_printf("largest coefficients: b = %wd, k = %wd, len = %wd, full = %d\n",
                         b, k, len, full);
            return 0;
        }
    }

    return 1;
}

/* Four primes: a 64-bit modulus and k len more than 2334150 (about 160 MB
 * for the transforms, hence only one coefficient and one product) */
static inline int
_mul_test_largest_four_primes(_mul_test_bounded_fn fun)
{
    return _mul_test_largest(fun, UWORD_MAX, 2400, 1024, 1023, 1024);
}

#endif
