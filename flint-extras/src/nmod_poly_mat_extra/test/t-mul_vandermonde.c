/*
    Copyright (C) 2026 Vincent Neiger, Éric Schost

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

/* TODO more variations of degrees, etc. */

/* random matrix of length exactly len, if it has entries */
static void _vdmtest_rand(nmod_poly_mat_t A, slong len, flint_rand_t state)
{
    nmod_poly_mat_randtest(A, state, len);
    if (len > 0 && A->r > 0 && A->c > 0)
        nmod_poly_set_coeff_ui(nmod_poly_mat_entry(A, n_randint(state, A->r), n_randint(state, A->c)),
                               len - 1, 1 + n_randint(state, A->modulus - 1));
}

/* both products, if the modulus allows them, against nmod_poly_mat_mul: the
 * result is a window of a larger matrix, and aliases no operand, or A, or B;
 * returns 0 if all are correct, and otherwise 10 * v + alias for a failure of
 * vandermonde<v> (alias: 1 for A, 2 for B) */
static int test_mat_mul_vandermonde(ulong prime, slong m, slong n, slong p,
                                    slong lenA, slong lenB, flint_rand_t state)
{
    /* length of the product, for the choice of the points */
    const slong prod_len = (lenA == 0 || lenB == 0) ? 0 : lenA + lenB - 1;
    int result = 0;

    nmod_poly_mat_t A, B, C1, C2, whole;
    nmod_poly_mat_init(A, m, n, prime);
    nmod_poly_mat_init(B, n, p, prime);
    nmod_poly_mat_init(C1, m, p, prime);
    _window_test_init(C2, whole, m, p, prime, 1);

    _vdmtest_rand(A, lenA, state);
    _vdmtest_rand(B, lenB, state);
    nmod_poly_mat_mul(C1, A, B);

    for (int v = 1; v <= 2; v++)
    {
        /* vandermonde1: 0, ..., prod_len-1 must be distinct modulo prime;
         * vandermonde2: 1**2, 2**2, ..., prod_len**2 must be distinct */
        if (v == 1 ? !NMOD_POLY_CAN_USE_VANDERMONDE1(prime, prod_len)
                   : !NMOD_POLY_CAN_USE_VANDERMONDE2(prime, prod_len))
            continue;

        for (int alias = 0; alias < 3; alias++)
        {
            if ((alias == 1 && n != p) || (alias == 2 && m != n))
                continue;
            if (alias == 0)
                nmod_poly_mat_randtest(C2, state, 10);   /* stale data in the output */
            else
                nmod_poly_mat_set(C2, (alias == 1) ? A : B);

            const nmod_poly_mat_struct * opA = (alias == 1) ? C2 : A;
            const nmod_poly_mat_struct * opB = (alias == 2) ? C2 : B;
            if (v == 1)
                nmod_poly_mat_mul_vandermonde1(C2, opA, opB);
            else
                nmod_poly_mat_mul_vandermonde2(C2, opA, opB);

            if (!nmod_poly_mat_equal(C1, C2) || !_window_test_unchanged(C2, whole))
                result = 10 * v + alias;
        }
    }

    nmod_poly_mat_clear(C1);
    nmod_poly_mat_clear(whole);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(A);

    return result;
}

TEST_FUNCTION_START(nmod_poly_mat_mul_vandermonde, state)
{
    int i, result;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        const slong n = n_randint(state, 26);
        slong m = n_randint(state, 26);
        slong p = n_randint(state, 26);
        const slong lenA = n_randint(state, 8) ? n_randint(state, 100) : 0;
        const slong lenB = n_randint(state, 8) ? n_randint(state, 100) : 0;
        const slong len = lenA + lenB;
        ulong prime;

        /* dimensions which allow the result to alias A, or B */
        if (n_randint(state, 3) == 0)
            p = n;
        if (n_randint(state, 3) == 0)
            m = n;

        /* the smallest primes accepted for a product of length len - 1, by
         * vandermonde1 and by vandermonde2, or any prime */
        switch (n_randint(state, 3))
        {
            case 0: prime = n_nextprime(FLINT_MAX(len - 1, 2) - 1, 1); break;
            case 1: prime = n_nextprime(FLINT_MAX(2 * (len - 1) - 1, 2), 1); break;
            default: prime = n_randprime(state, 2 + n_randint(state, 63), 1);
        }

        result = test_mat_mul_vandermonde(prime, m, n, p, lenA, lenB, state);

        if (result)
            TEST_FUNCTION_FAIL(
                    "error code = %d, m = %wd, n = %wd, p = %wd\n"
                    "lenA = %wd, lenB = %wd, prime = %wu\n",
                    result, m, n, p, lenA, lenB, prime);
    }

    TEST_FUNCTION_END(state);
}
