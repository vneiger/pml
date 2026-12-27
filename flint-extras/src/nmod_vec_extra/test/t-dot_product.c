/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/fmpz.h>
#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>

#include "nmod_vec_extra.h"

/* vector of len entries of at most bits bits: random, or the largest ones */
static void _dottest_vec(nn_ptr v, slong len, ulong bits, int largest, flint_rand_t state)
{
    const ulong max = UWORD_MAX >> (FLINT_BITS - bits);
    for (slong i = 0; i < len; i++)
        v[i] = largest ? max : (n_randtest(state) & max);
}

/* v1 . v2 modulo n, from the dot product over the integers */
static ulong _dottest_dot(nn_srcptr v1, nn_srcptr v2, slong len, ulong n)
{
    fmpz_t sum, term;
    fmpz_init(sum);
    fmpz_init(term);
    for (slong i = 0; i < len; i++)
    {
        fmpz_set_ui(term, v1[i]);
        fmpz_addmul_ui(sum, term, v2[i]);
    }
    const ulong res = fmpz_fdiv_ui(sum, n);
    fmpz_clear(sum);
    fmpz_clear(term);
    return res;
}

/* entries which are not reduced modulo the modulus, bounds on their bit sizes */
TEST_FUNCTION_START(nmod_vec_dot_product_unbalanced, state)
{
    for (slong i = 0; i < 2000 * flint_test_multiplier(); i++)
    {
        const slong len = n_randint(state, n_randint(state, 4) ? 40 : 1000);
        /* half of the time close to FLINT_BITS bits: accumulation in three words */
        const ulong bits1 = FLINT_BITS - n_randint(state, n_randint(state, 2) ? 4 : FLINT_BITS);
        const ulong bits2 = FLINT_BITS - n_randint(state, n_randint(state, 2) ? 4 : FLINT_BITS);
        nmod_t mod;
        nmod_init(&mod, n_randtest_not_zero(state));

        nn_ptr v1 = _nmod_vec_init(len);
        nn_ptr v2 = _nmod_vec_init(len);
        const int largest = n_randint(state, 2);
        _dottest_vec(v1, len, bits1, largest, state);
        _dottest_vec(v2, len, bits2, largest, state);

        const ulong res = nmod_vec_dot_product_unbalanced(v1, v2, len, bits1, bits2, mod);
        if (res != _dottest_dot(v1, v2, len, mod.n))
            TEST_FUNCTION_FAIL("n = %wu, len = %wd, bits1 = %wu, bits2 = %wu, largest = %d\n",
                               mod.n, len, bits1, bits2, largest);

        _nmod_vec_clear(v1);
        _nmod_vec_clear(v2);
    }

    TEST_FUNCTION_END(state);
}

/* two dot products by the same vector; same bound on the modulus as FLINT's
 * dot product _DOT2_SPLIT */
TEST_FUNCTION_START(nmod_vec_2dot2_split, state)
{
#if FLINT_BITS == 64
    for (slong i = 0; i < 2000 * flint_test_multiplier(); i++)
    {
        const slong len = n_randint(state, n_randint(state, 4) ? 80 : 1000);
        const ulong nmax = UWORD(1515531528);  /* slightly less than floor(2**30.5) */
        const ulong n = n_randint(state, 4) ? 1 + n_randtest(state) % nmax : nmax;
        nmod_t mod;
        nmod_init(&mod, n);

        nn_ptr v10 = _nmod_vec_init(len);
        nn_ptr v11 = _nmod_vec_init(len);
        nn_ptr v2 = _nmod_vec_init(len);
        if (n_randint(state, 2))
            for (slong k = 0; k < len; k++)
                v10[k] = v11[k] = v2[k] = n - 1;
        else
        {
            _nmod_vec_rand(v10, state, len, mod);
            _nmod_vec_rand(v11, state, len, mod);
            _nmod_vec_rand(v2, state, len, mod);
        }

        ulong res[2], pow2_precomp;
        NMOD_RED(pow2_precomp, UWORD(1) << DOT_SPLIT_BITS, mod);
        _nmod_vec_2dot2_split(res, v10, v11, v2, len, mod, pow2_precomp);
        if (res[0] != _dottest_dot(v10, v2, len, n) || res[1] != _dottest_dot(v11, v2, len, n))
            TEST_FUNCTION_FAIL("n = %wu, len = %wd\n", n, len);

        _nmod_vec_clear(v10);
        _nmod_vec_clear(v11);
        _nmod_vec_clear(v2);
    }
#endif

    TEST_FUNCTION_END(state);
}
