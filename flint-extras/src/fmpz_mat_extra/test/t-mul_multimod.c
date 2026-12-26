/*
    Copyright (C) 2025 Vincent Neiger, Éric Schost

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/fmpz_mat.h>
#include <flint/test_helpers.h>

#include "fmpz_mat_extra.h"

/* C = A B by fmpz_mat_mul_multimod, against fmpz_mat_mul; also with C aliasing
 * A or B, if the dimensions allow it */
static int check_fmpz_mat_mul_multimod(const fmpz_mat_t A, const fmpz_mat_t B, flint_rand_t state)
{
    fmpz_mat_t C1, C2;
    int ret;

    fmpz_mat_init(C1, A->r, B->c);
    fmpz_mat_init(C2, A->r, B->c);
    fmpz_mat_randbits(C2, state, 100);

    fmpz_mat_mul(C1, A, B);
    fmpz_mat_mul_multimod(C2, A, B);
    ret = fmpz_mat_equal(C1, C2);

    if (ret && B->r == B->c)
    {
        fmpz_mat_set(C2, A);
        fmpz_mat_mul_multimod(C2, C2, B);
        ret = fmpz_mat_equal(C1, C2);
    }

    if (ret && A->r == A->c)
    {
        fmpz_mat_set(C2, B);
        fmpz_mat_mul_multimod(C2, A, C2);
        ret = fmpz_mat_equal(C1, C2);
    }

    fmpz_mat_clear(C1);
    fmpz_mat_clear(C2);

    return ret;
}

TEST_FUNCTION_START(fmpz_mat_mul_multimod, state)
{
    int i;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        const ulong factor = 1 + n_randint(state, 50);
        const ulong n_bits = factor * 200;
        const slong n = n_randint(state, 200 / factor);
        slong m = n_randint(state, 200 / factor);
        slong p = n_randint(state, 200 / factor);
        fmpz_mat_t A, B;

        /* square operands, for aliasing */
        if (n_randint(state, 4) == 0)
            p = n;
        else if (n_randint(state, 3) == 0)
            m = n;

        fmpz_mat_init(A, m, n);
        fmpz_mat_init(B, n, p);
        if (n_randint(state, 4) == 0)  /* nonnegative entries */
        {
            fmpz_mat_randtest_unsigned(A, state, n_bits);
            fmpz_mat_randtest_unsigned(B, state, n_bits);
        }
        else
        {
            fmpz_mat_randbits(A, state, n_bits);
            fmpz_mat_randbits(B, state, n_bits);
        }

        if (!check_fmpz_mat_mul_multimod(A, B, state))
            TEST_FUNCTION_FAIL(
                    "m = %wd, n = %wd, p = %wd\n"
                    "n_bits = %wu\n",
                    m, n, p, n_bits);

        fmpz_mat_clear(A);
        fmpz_mat_clear(B);
    }

    /* Largest entries for their number of bits, and 2^lognk - 1 terms per
     * entry of the product. The number of bits of the product,
     * without its sign, is a multiple of 29, which is the number of bits
     * brought by each prime: the number of primes must be exactly right. */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        const slong lognk = 1 + n_randint(state, 4);
        const slong bits = 29 * (1 + n_randint(state, 20)) - lognk;
        const slong Abits = 1 + n_randint(state, bits - 1);
        const int neg = n_randint(state, 2);
        const slong m = 1 + n_randint(state, 4);
        const slong n = (WORD(1) << lognk) - 1;
        const slong p = 1 + n_randint(state, 4);
        fmpz_mat_t A, B;
        fmpz_t a, b;

        fmpz_init(a);
        fmpz_init(b);
        fmpz_one_2exp(a, Abits);
        fmpz_sub_ui(a, a, 1);
        fmpz_one_2exp(b, bits - Abits);
        fmpz_sub_ui(b, b, 1);
        if (neg)
            fmpz_neg(b, b);

        fmpz_mat_init(A, m, n);
        fmpz_mat_init(B, n, p);
        for (slong k = 0; k < n; k++)
        {
            for (slong j = 0; j < m; j++)
                fmpz_set(fmpz_mat_entry(A, j, k), a);
            for (slong j = 0; j < p; j++)
                fmpz_set(fmpz_mat_entry(B, k, j), b);
        }

        if (!check_fmpz_mat_mul_multimod(A, B, state))
            TEST_FUNCTION_FAIL(
                    "largest entries: m = %wd, n = %wd, p = %wd\n"
                    "bits: %wd, %wd, neg = %d\n",
                    m, n, p, Abits, bits - Abits, neg);

        fmpz_mat_clear(A);
        fmpz_mat_clear(B);
        fmpz_clear(a);
        fmpz_clear(b);
    }

    TEST_FUNCTION_END(state);
}
