/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod.h>
#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>

#include "nmod_extra.h"

/* multiplicative order of a nonzero element modulo a prime, deduced from the
 * factorization of mod.n - 1 */
static ulong _find_root_order(ulong a, nmod_t mod)
{
    ulong order = mod.n - 1;
    n_factor_t fac;
    n_factor_init(&fac);
    n_factor(&fac, order, 1);

    for (slong i = 0; i < fac.num; i++)
        while (order % fac.p[i] == 0 && nmod_pow_ui(a, order / fac.p[i], mod) == 1)
            order /= fac.p[i];

    return order;
}

/* The multiplicative group modulo a prime p is cyclic: there is an element of
 * order at least n exactly when n < p. The output 0 is also accepted for
 * n = p - 1: nmod_find_root looks for an element of order greater than n. */
static int _find_root_check(ulong n, ulong p)
{
    nmod_t mod;
    nmod_init(&mod, p);
    const ulong w = nmod_find_root(n, mod);

    if (w == 0)
        return (n >= p - 1);
    return (w < p && n < p && _find_root_order(w, mod) >= n);
}

TEST_FUNCTION_START(nmod_find_root, state)
{
    /* all orders for the smallest primes */
    for (ulong p = 2; p < 100; p = n_nextprime(p, 1))
        for (ulong n = 1; n < p + 3; n++)
            if (!_find_root_check(n, p))
                TEST_FUNCTION_FAIL("n = %wu, p = %wu\n", n, p);

    for (slong i = 0; i < 1000 * flint_test_multiplier(); i++)
    {
        ulong n, p;

        if (n_randint(state, 2))    /* order close to p - 1 */
        {
            p = n_randprime(state, 7 + n_randint(state, 6), 1);
            n = p + 2 - n_randint(state, 10);
        }
        else
        {
            p = n_randprime(state, 2 + n_randint(state, FLINT_BITS - 1), 1);
            n = 1 + n_randint(state, 1000);
        }

        if (!_find_root_check(n, p))
            TEST_FUNCTION_FAIL("n = %wu, p = %wu\n", n, p);
    }

    TEST_FUNCTION_END(state);
}
