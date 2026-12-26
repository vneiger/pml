/*
    Copyright (C) 2025 Vincent Neiger, Éric Schost

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/test_helpers.h>

#include "nmod_vec_extra.h"
#include "fmpz_extra.h"
#include "moduli_test_utils.h"

/*--------------------------------------------------------------*/
/* computes a random combination with num_primes terms          */
/* for primes of n_bits size (0: of 29 and of 60 bits)          */
/* check against the result of the naive algorithm              */
/*--------------------------------------------------------------*/
int check_fmpz_CRT_naive_combine(ulong num_primes, ulong n_bits, flint_rand_t state)
{
    fmpz_t comb, check, prod, temp;
    fmpz_CRT_naive_t mCRT; 
    nn_ptr primes, residues;
    ulong i;

    primes = _nmod_vec_init(num_primes);
    residues = _nmod_vec_init(num_primes);
    fmpz_init(comb);
    fmpz_init(check);
    fmpz_init(prod);
    fmpz_init(temp);

    _moduli_test_primes(primes, num_primes, n_bits, state);
    for (i = 0; i < num_primes; i++)
    	residues[i] = n_randint(state, primes[i]);

    fmpz_CRT_naive_init(mCRT, primes, num_primes);
    fmpz_CRT_naive_combine(comb, residues, mCRT);

    /* sum of residues[i] * prod_{j != i} primes[j] */
    fmpz_one(prod);
    for (i = 0; i < num_primes; i++)
        fmpz_mul_ui(prod, prod, primes[i]);
    for (i = 0; i < num_primes; i++)
    {
        fmpz_divexact_ui(temp, prod, primes[i]);
        fmpz_addmul_ui(check, temp, residues[i]);
    }
    int res = fmpz_equal(comb, check);

    fmpz_CRT_naive_clear(mCRT);

    fmpz_clear(temp);
    fmpz_clear(prod);
    fmpz_clear(check);
    fmpz_clear(comb);
    _nmod_vec_clear(residues);
    _nmod_vec_clear(primes);

    return res;
}

TEST_FUNCTION_START(fmpz_CRT_naive_combine, state)
{
    int i, result;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        ulong num_primes = 1;  /* corner case for i == 0 */
        if (i == 1)
            num_primes = 1000;  /* corner case for i == 1 */
        if (i > 1)
            num_primes = 1 + n_randint(state, 200);

        result = check_fmpz_CRT_naive_combine(num_primes, 60, state);
        if (!result) TEST_FUNCTION_FAIL("#primes = %wu, p_bits = 60\n", num_primes);
        result = check_fmpz_CRT_naive_combine(num_primes, 50, state);
        if (!result) TEST_FUNCTION_FAIL("#primes = %wu, p_bits = 50\n", num_primes);
        result = check_fmpz_CRT_naive_combine(num_primes, 29, state);
        if (!result) TEST_FUNCTION_FAIL("#primes = %wu, p_bits = 29\n", num_primes);
        /* moduli of 29 and of 60 bits */
        result = check_fmpz_CRT_naive_combine(num_primes, 0, state);
        if (!result) TEST_FUNCTION_FAIL("#primes = %wu, p_bits = 29 and 60\n", num_primes);
    }

    TEST_FUNCTION_END(state);
}
