/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod_vec.h>
#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>

#include "nmod_vec_extra.h"

/* consecutive primes of exactly s bits: no other prime between two of them;
 * s is at least 8, there are 23 primes of 8 bits */
TEST_FUNCTION_START(nmod_vec_primes, state)
{
    for (slong i = 0; i < 200 * flint_test_multiplier(); i++)
    {
        const flint_bitcnt_t s = 8 + n_randint(state, FLINT_BITS - 7);
        const slong n = 1 + n_randint(state, 20);
        nn_ptr v = _nmod_vec_init(n);

        nmod_vec_primes(v, n, s);

        int result = 1;
        for (slong k = 0; k < n && result; k++)
        {
            result = (FLINT_BIT_COUNT(v[k]) == s) && n_is_prime(v[k])
                     && (k == 0 || v[k - 1] < v[k]);
            if (k > 0)
                for (ulong c = v[k - 1] + 1; c < v[k] && result; c++)
                    result = !n_is_prime(c);
        }

        if (!result)
            TEST_FUNCTION_FAIL("n = %wd, s = %wu\n", n, (ulong) s);

        _nmod_vec_clear(v);
    }

    TEST_FUNCTION_END(state);
}
