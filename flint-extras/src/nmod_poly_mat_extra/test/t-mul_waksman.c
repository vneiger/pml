/*
    Copyright (C) 2025 Vincent Neiger, Éric Schost

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod_poly_mat.h>
#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_multiply.h"
#include "window_test_utils.h"

/*--------------------------------------------------------------*/
/* multiplies matrices using different implementations          */
/*--------------------------------------------------------------*/
int one_test_nmod_poly_mat_mul_waksman(ulong bits, ulong m, ulong n, ulong p, ulong len, flint_rand_t state)
{
    /* bits == FLINT_BITS + 1: largest odd modulus (not a prime), for which
     * mod + 1 overflows */
    ulong prime = (bits == 2) ? 3 : (bits > FLINT_BITS) ? UWORD_MAX : n_randprime(state, bits, 1);

    nmod_poly_mat_t A, B, C1, C2, whole;

    nmod_poly_mat_init(A, m, n, prime);
    nmod_poly_mat_init(B, n, p, prime);
    nmod_poly_mat_init(C1, m, p, prime);
    _window_test_init(C2, whole, m, p, prime, 1);   /* a window of a larger matrix */

    nmod_poly_mat_randtest(A, state, len);
    nmod_poly_mat_randtest(B, state, len);
    nmod_poly_mat_randtest(C1, state, len);
    nmod_poly_mat_randtest(C2, state, len);

    nmod_poly_mat_mul(C1, A, B);
    nmod_poly_mat_mul_waksman(C2, A, B);

    int res = nmod_poly_mat_equal(C1, C2) && _window_test_unchanged(C2, whole);

    /* the result aliasing A, or B: the other operand may be rectangular */
    if (n == p)
    {
        nmod_poly_mat_set(C2, A);
        nmod_poly_mat_mul_waksman(C2, C2, B);
        res = res && nmod_poly_mat_equal(C1, C2);
    }
    if (m == n)
    {
        nmod_poly_mat_set(C2, B);
        nmod_poly_mat_mul_waksman(C2, A, C2);
        res = res && nmod_poly_mat_equal(C1, C2);
    }

    nmod_poly_mat_clear(C1);
    nmod_poly_mat_clear(whole);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(A);

    return res;
}

TEST_FUNCTION_START(nmod_poly_mat_mul_waksman, state)
{
    int i, result;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        ulong bits = (n_randint(state, 10) == 0) ? FLINT_BITS + 1 : 2 + n_randint(state, 63);
        ulong m = 1 + n_randint(state, 30);
        ulong n = 1 + n_randint(state, 30);
        ulong p = 1 + n_randint(state, 30);
        ulong len = 0 + n_randint(state, 100);

        /* dimensions which allow the result to alias A, or B */
        if (n_randint(state, 4) == 0)
            p = n;
        else if (n_randint(state, 3) == 0)
            m = n;

        result = one_test_nmod_poly_mat_mul_waksman(bits, m, n, p, len, state);

        if (!result)
            TEST_FUNCTION_FAIL(
                    "m = %wu, n = %wu, p = %wu\n"
                    "n_bits = %wu\n",
                    m, n, p, bits);
    }

    TEST_FUNCTION_END(state);
}
