/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/flint.h>
#include <flint/ulong_extras.h>
#include <flint/nmod_poly_mat.h>
#include <flint/test_helpers.h>

#include "nmod_poly_mat_multiply.h"

/* moduli: 2, 3, small primes, primes of 30, 50, 60 and 64 bits, FFT primes
 * (1108307720798209 is the first CRT prime of the fft_small context, which
 * any plan uses alone; the others have a direct transform), composite */
static ulong _wraptest_modulus(flint_rand_t state)
{
    switch (n_randint(state, 10))
    {
        case 0: return 2;
        case 1: return 3;
        case 2: return n_randprime(state, 2 + n_randint(state, 18), 1);
        case 3: return n_nextprime(UWORD(1) << 29, 1);
        case 4: return n_nextprime(UWORD(1) << 49, 1);
        case 5: return n_nextprime(UWORD(1) << 59, 1);
        case 6: return n_randprime(state, 64, 1);
        case 7: return (n_randint(state, 2) == 0) ? UWORD(998244353) : UWORD(1108307720798209);
        case 8: return (n_randint(state, 2) == 0) ? UWORD(7340033) : UWORD(1125899865948161);
        default: return 2 * n_randint(state, UWORD(1) << 30) + 9;   /* odd, often composite */
    }
}

#if PML_HAVE_MACHINE_VECTORS
/* the reference: (pmat1 * pmat2) mod (x^L - 1), truncated at N */
static void _wraptest_ref(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1,
                          const nmod_poly_mat_t pmat2, slong N)
{
    const slong L = WORD(1) << FLINT_MAX(4, n_clog2(N));
    nmod_poly_mat_mul(res, pmat1, pmat2);
    for (slong i = 0; i < res->r; i++)
        for (slong j = 0; j < res->c; j++)
        {
            nmod_poly_struct * f = nmod_poly_mat_entry(res, i, j);
            nmod_poly_t g;
            nmod_poly_init_mod(g, f->mod);
            for (slong t = 0; t < f->length; t++)
                nmod_poly_set_coeff_ui(g, t % L,
                        nmod_add(nmod_poly_get_coeff_ui(g, t % L), f->coeffs[t], f->mod));
            nmod_poly_truncate(g, N);
            nmod_poly_swap(f, g);
            nmod_poly_clear(g);
        }
}
#endif

TEST_FUNCTION_START(nmod_poly_mat_sub_mul_wrap, state)
{
    int i, result = 1;

    for (i = 0; i < 300 * flint_test_multiplier(); i++)
    {
        const ulong mod = _wraptest_modulus(state);

        /* dimensions: mostly small, some row vectors, sometimes zero */
        const slong k = (n_randint(state, 4) == 0) ? 1 : (slong) n_randint(state, 8);
        const slong m = n_randint(state, 8);
        const slong n = n_randint(state, 8);

        /* N: sometimes nonpositive, small, or around a power of two;
         * Q and B: short, or longer than the wrapped length (folding) */
        slong N;
        switch (n_randint(state, 4))
        {
            case 0: N = (slong) n_randint(state, 3) - 1; break;
            case 1: N = 1 + n_randint(state, 20); break;
            case 2: N = (WORD(1) << (4 + n_randint(state, (n_randint(state, 8) == 0) ? 7 : 4)))
                        + (slong) n_randint(state, 9) - 4;
                    break;
            default: N = 1 + n_randint(state, 300);
        }
        const slong Nc = FLINT_MAX(N, 0);
        const slong lenQ = (n_randint(state, 3) == 0) ? (slong) n_randint(state, 5)
                                                     : (slong) n_randint(state, 3 * Nc + 40);
        const slong lenB = (n_randint(state, 3) == 0) ? (slong) n_randint(state, Nc + 2)
                                                     : (slong) n_randint(state, 2 * Nc + 40);
        const int method = (int) n_randint(state, 3) - 1;

        nmod_poly_mat_t Q, B, R, A, R2, P, P2;
        nmod_poly_mat_init(Q, k, m, mod);
        nmod_poly_mat_init(B, m, n, mod);
        nmod_poly_mat_init(R, k, n, mod);
        nmod_poly_mat_init(A, k, n, mod);
        nmod_poly_mat_init(R2, k, n, mod);
        nmod_poly_mat_init(P, k, n, mod);
        nmod_poly_mat_init(P2, k, n, mod);
        nmod_poly_mat_randtest(Q, state, lenQ);
        nmod_poly_mat_randtest(B, state, lenB);
        nmod_poly_mat_randtest(R, state, Nc);   /* entries of length < N */

        /* A = Q B + R, so that A - Q B = R has entries of length at most N */
        nmod_poly_mat_mul(A, Q, B);
        nmod_poly_mat_add(A, A, R);
        if (N <= 0)
            nmod_poly_mat_zero(R);

        /* the remainder form */
        nmod_poly_mat_randtest(R2, state, 3);
        _nmod_poly_mat_sub_mul_wrap(R2, A, Q, B, N, method);
        result = nmod_poly_mat_equal(R2, R);

        /* aliasing R and A */
        if (result)
        {
            nmod_poly_mat_set(R2, A);
            _nmod_poly_mat_sub_mul_wrap(R2, R2, Q, B, N, method);
            result = nmod_poly_mat_equal(R2, R);
        }

        /* aliasing R and Q, R and B (when the dimensions allow it) */
        if (result && m == n)
        {
            nmod_poly_mat_set(R2, Q);
            _nmod_poly_mat_sub_mul_wrap(R2, A, R2, B, N, method);
            result = nmod_poly_mat_equal(R2, R);
        }
        if (result && k == m)
        {
            nmod_poly_mat_set(R2, B);
            _nmod_poly_mat_sub_mul_wrap(R2, A, Q, R2, N, method);
            result = nmod_poly_mat_equal(R2, R);
        }

#if PML_HAVE_MACHINE_VECTORS
        /* the wrapped product itself, against the product reduced modulo
         * x^L - 1, also with aliasing */
        if (result && N > 0)
        {
            _wraptest_ref(P2, Q, B, N);
            nmod_poly_mat_randtest(P, state, 3);
            _nmod_poly_mat_mul_wrap_sd_fft_direct(P, Q, FLINT_MAX(lenQ, 1), B, FLINT_MAX(lenB, 1), N);
            result = nmod_poly_mat_equal(P, P2);
            if (result && k == m && m == n)
            {
                nmod_poly_mat_set(P, Q);
                _nmod_poly_mat_mul_wrap_sd_fft_direct(P, P, FLINT_MAX(lenQ, 1), B, FLINT_MAX(lenB, 1), N);
                result = nmod_poly_mat_equal(P, P2);
            }
        }
#endif

        /* fixed B: several left operands, possibly shorter, or longer than
         * the bound (fallback), with aliasing R and A */
        if (result)
        {
            _nmod_poly_mat_sub_mul_wrap_precomp_t pre;
            _nmod_poly_mat_sub_mul_wrap_precomp_init(pre, B, lenQ, N, method);
            for (slong j = 0; j < 3 && result; j++)
            {
                const slong l = (n_randint(state, 5) == 0) ? lenQ + 1 + (slong) n_randint(state, 5)
                                                          : (slong) n_randint(state, lenQ + 1);
                nmod_poly_mat_randtest(Q, state, l);
                nmod_poly_mat_randtest(R, state, Nc);
                nmod_poly_mat_mul(A, Q, B);
                nmod_poly_mat_add(A, A, R);
                if (N <= 0)
                    nmod_poly_mat_zero(R);
                if (n_randint(state, 2))
                {
                    nmod_poly_mat_randtest(R2, state, 3);
                    _nmod_poly_mat_sub_mul_wrap_precomp(R2, A, Q, pre);
                }
                else
                {
                    nmod_poly_mat_set(R2, A);
                    _nmod_poly_mat_sub_mul_wrap_precomp(R2, R2, Q, pre);
                }
                result = nmod_poly_mat_equal(R2, R);
            }
            _nmod_poly_mat_sub_mul_wrap_precomp_clear(pre);
        }

        if (!result)
            TEST_FUNCTION_FAIL("mod = %wu, k = %wd, m = %wd, n = %wd, N = %wd, lenQ = %wd, lenB = %wd, method = %d\n",
                               mod, k, m, n, N, lenQ, lenB, method);

        nmod_poly_mat_clear(Q);
        nmod_poly_mat_clear(B);
        nmod_poly_mat_clear(R);
        nmod_poly_mat_clear(A);
        nmod_poly_mat_clear(R2);
        nmod_poly_mat_clear(P);
        nmod_poly_mat_clear(P2);
    }

    TEST_FUNCTION_END(state);
}
