/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Shared by t-mul_slices.c and t-mulmid_slices.c: random moduli and operands
 * for the products and middle products by slices. */

#ifndef NMOD_POLY_MAT_EXTRA_SLICES_TEST_UTILS_H
#define NMOD_POLY_MAT_EXTRA_SLICES_TEST_UTILS_H

#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/ulong_extras.h>

/* a small modulus, possibly composite (one time in five), a 64-bit prime
 * (one time in five), or a prime of 2 to 64 bits */
static inline ulong
_slices_test_modulus(flint_rand_t state)
{
    switch (n_randint(state, 5))
    {
        case 0: return 2 + n_randint(state, 40);
        case 1: return n_randprime(state, 64, 1);
        default: return n_randprime(state, 2 + n_randint(state, 63), 1);
    }
}

/* pmat with entries of length at most len: zero one time in twelve,
 * constant one time in twelve, otherwise entries of random lengths with
 * about one zero entry in five */
static inline void
_slices_test_rand(nmod_poly_mat_t pmat, flint_rand_t state, slong len)
{
    const ulong kind = n_randint(state, 12);

    nmod_poly_mat_zero(pmat);
    if (kind == 0 || len <= 0)
        return;
    for (slong i = 0; i < pmat->r; i++)
        for (slong j = 0; j < pmat->c; j++)
            if (n_randint(state, 5))
                nmod_poly_randtest(nmod_poly_mat_entry(pmat, i, j), state,
                                   (kind == 1) ? 1 : (slong) n_randint(state, len + 1));
}

#endif
