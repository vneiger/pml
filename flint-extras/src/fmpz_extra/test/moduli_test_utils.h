/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Shared by the tests of multimodular reduction and Chinese remaindering. */

#ifndef FMPZ_EXTRA_MODULI_TEST_UTILS_H
#define FMPZ_EXTRA_MODULI_TEST_UTILS_H

#include <flint/fmpz.h>
#include <flint/nmod_vec.h>
#include <flint/ulong_extras.h>

#include "nmod_vec_extra.h"

/* num_primes distinct primes: all of them of n_bits bits, or, if n_bits is
 * zero, some of 29 bits and the others of 60 bits, in random order (the moduli
 * below 2^30 have their own reduction algorithm, if they all are) */
static inline void
_moduli_test_primes(nn_ptr primes, ulong num_primes, ulong n_bits, flint_rand_t state)
{
    if (n_bits != 0 || num_primes == 1)
    {
        nmod_vec_primes(primes, num_primes, n_bits ? n_bits : 60);
        return;
    }

    const ulong nb = 1 + n_randint(state, num_primes - 1);
    nmod_vec_primes(primes, nb, 29);
    nmod_vec_primes(primes + nb, num_primes - nb, 60);
    for (ulong i = num_primes - 1; i > 0; i--)
    {
        const ulong j = n_randint(state, i + 1);
        FLINT_SWAP(ulong, primes[i], primes[j]);
    }
}

/* random integer of either sign, sometimes larger than the product prod of the
 * moduli */
static inline void
_moduli_test_integer(fmpz_t A, const fmpz_t prod, flint_rand_t state)
{
    const flint_bitcnt_t bits = fmpz_bits(prod);
    fmpz_randtest(A, state, n_randint(state, 2) ? bits - 1 : 2 * bits + 10);
}

#endif
