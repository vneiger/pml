/*
    Copyright (C) 2025 Vincent Neiger, Éric Schost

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

#include "nmod_extra.h"   /* for nmod_find_root */
#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_extra/impl.h"
#include "window_test_utils.h"

int test_mat_mulmid(ulong prime, nmod_poly_mat_t pmat1, nmod_poly_mat_t pmat2, slong nlo, slong nhi)
{
    nmod_poly_mat_t res_true, res, whole;
    nmod_poly_mat_init(res_true, pmat1->r, pmat2->c, prime);
    /* the result is a window of a larger matrix, here and below */
    _window_test_init(res, whole, pmat1->r, pmat2->c, prime, 1);

    /* most naive way */
    if (nlo >= nhi)
        nmod_poly_mat_zero(res_true);
    else
    {
        nmod_poly_mat_mul(res_true, pmat1, pmat2);
        nmod_poly_mat_shift_right(res_true, res_true, nlo);
        nmod_poly_mat_truncate(res_true, nhi - nlo);
    }

    /* mulmid */
    nmod_poly_mat_mulmid(res, pmat1, pmat2, nlo, nhi);

    int check = nmod_poly_mat_equal(res_true, res) && _window_test_unchanged(res, whole);

    nmod_poly_mat_clear(res_true);
    nmod_poly_mat_clear(whole);

    return check;
}

TEST_FUNCTION_START(nmod_poly_mat_mulmid, state)
{
    int i, result;

    for (i = 0; i < 300 * flint_test_multiplier(); i++)
    {
        ulong bits = 2 + n_randint(state, 63);
        ulong prime = n_randprime(state, bits, 1);

        ulong rdim = 1 + n_randint(state, 20);
        ulong idim = 1 + n_randint(state, 20);
        ulong cdim = 1 + n_randint(state, 20);

        /* constraints: */
        slong len1, len2, nlo, nhi;
        if (i < 100 * flint_test_multiplier())
        {
            /* tests on random parameters */
            nlo = n_randint(state, 50);
            nhi = n_randint(state, 100);
            len1 = n_randint(state, 50);
            len2 = n_randint(state, 50);
        }
        else if (i < 200 * flint_test_multiplier())
        {
            /* tests on "classical" parameters for transposed multiplication: */
            /* nlo < nhi, len1 <= nlo+1, len2 <= nhi */
            nlo = n_randint(state, 50);
            nhi = nlo+1 + n_randint(state, 50);
            len1 = n_randint(state, nlo+2);
            len2 = n_randint(state, nhi+1);
        }
        else
        {
            /* same as above, permuted: len1 <= nhi, len2 <= nlo+1 */
            nlo = n_randint(state, 50);
            nhi = nlo+1 + n_randint(state, 50);
            len1 = n_randint(state, nhi+1);
            len2 = n_randint(state, nlo+2);
        }

        nmod_poly_mat_t pmat1, pmat2;
        nmod_poly_mat_init(pmat1, rdim, idim, prime);
        nmod_poly_mat_randtest(pmat1, state, len1);
        nmod_poly_mat_init(pmat2, idim, cdim, prime);
        nmod_poly_mat_randtest(pmat2, state, len2);

        result = test_mat_mulmid(prime, pmat1, pmat2, nlo, nhi);

        if (!result)
            TEST_FUNCTION_FAIL(
                    "prime = %wu, rdim = %wu, idim = %wu, cdim = %wu\n"
                    "bits = %wu, len1 = %wd, len2 = %wd, nlo = %wd, nhi = %wd\n",
                    prime, rdim, idim, cdim, bits, len1, len2, nlo, nhi);

        nmod_poly_mat_clear(pmat1);
        nmod_poly_mat_clear(pmat2);
    }

    /* a very short left operand times a long right one (the low products
       of the remainders of a division, and middle products), which the
       dispatch sends to the products of coefficient matrices (short-operand
       branch, see _nmod_poly_mat_mulmid_short_left in impl.h) or to FLINT's
       product (_nmod_poly_mat_mulmid_short_left_flint), with moduli
       of each kind of the dispatch: 2, 3, small primes, primes of 30, 50
       and 60 bits, FFT primes (a single transform), odd composites */
    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        static const ulong fft_primes[4] = {UWORD(7340033), UWORD(998244353),
                                            UWORD(1108307720798209),
                                            UWORD(1125899865948161)};
        ulong prime;
        switch (n_randint(state, 6))
        {
            case 0: prime = 2 + n_randint(state, 2); break;
            case 1: prime = n_randprime(state, 2 + n_randint(state, 20), 1); break;
            case 2: prime = n_randprime(state, 30 + 10 * n_randint(state, 4), 1); break;
            case 3: prime = n_randprime(state, 2 + n_randint(state, 63), 1); break;
            case 4: prime = fft_primes[n_randint(state, 4)]; break;
            default: prime = n_randint(state, UWORD(1) << 40) | UWORD(1);
                     prime = FLINT_MAX(prime, UWORD(9)); break;
        }
        const slong rdim = 2 + n_randint(state, 12);
        const slong idim = 2 + n_randint(state, 12);
        const slong cdim = 2 + n_randint(state, 12);
        const slong len1 = 1 + n_randint(state, 16);
        const slong len2 = 4 * len1 + n_randint(state, (n_randint(state, 8) == 0) ? 1100 : 300);
        slong nlo, nhi;
        if (n_randint(state, 2))
        {
            nlo = 0;
            nhi = len2 - n_randint(state, 2);
        }
        else
        {
            nlo = len1 - 1;
            nhi = len2;
        }

        nmod_poly_mat_t pmat1, pmat2;
        nmod_poly_mat_init(pmat1, rdim, idim, prime);
        nmod_poly_mat_randtest(pmat1, state, len1);
        nmod_poly_mat_init(pmat2, idim, cdim, prime);
        nmod_poly_mat_randtest(pmat2, state, len2);

        result = test_mat_mulmid(prime, pmat1, pmat2, nlo, nhi);
        if (!result)
            TEST_FUNCTION_FAIL(
                    "short left operand: prime = %wu, rdim = %wd, idim = %wd, cdim = %wd\n"
                    "len1 = %wd, len2 = %wd, nlo = %wd, nhi = %wd\n",
                    prime, rdim, idim, cdim, len1, len2, nlo, nhi);

        nmod_poly_mat_clear(pmat1);
        nmod_poly_mat_clear(pmat2);
    }

    /* the geometric variant directly, with a memory bound small enough to
       force the grouping of rows and columns, several threads, and
       entries of unequal lengths with zero entries, rows and columns
       sprinkled in -- what the approximant basis algorithms feed it;
       _nmod_poly_mat_mulmid_geometric, which builds the progression, is
       called one time in three; primes of at least 16 bits, or the
       smallest one accepted; the result sometimes aliases an operand */
    {
        const slong nthreads_save = flint_get_num_threads();

        for (i = 0; i < 200 * flint_test_multiplier(); i++)
        {
            /* one time in eight, small dimensions and lengths for which
               the stored transforms of G (below) are used */
            const int large = (n_randint(state, 8) == 0);
            const int with_fft = n_randint(state, 2);
            const ulong bits = 16 + n_randint(state, 49);
            const int alias = n_randint(state, 6);   /* 1: pmat1, 2: pmat2 */
            const slong idim = 1 + n_randint(state, large ? 4 : 20);
            const slong rdim = (alias == 2) ? idim : 1 + (slong) n_randint(state, large ? 4 : 20);
            const slong cdim = (alias == 1) ? idim : 1 + (slong) n_randint(state, large ? 4 : 20);
            const slong nlo = n_randint(state, large ? 400 : 40);
            const slong nhi = nlo + 1 + n_randint(state, large ? 400 : 40);
            const ulong prime = n_randint(state, 3)
                                ? n_randprime(state, bits, 1)
                                : n_nextprime(10 * nhi - 1, 1);
            const int with_prog = n_randint(state, 3);
            const int swap = n_randint(state, 2);
            /* one operand fits below nlo+1, the other below nhi */
            const slong lenX = 1 + n_randint(state, nlo + 1);
            const slong lenY = 1 + n_randint(state, nhi);
            const slong len1 = swap ? lenY : lenX;
            const slong len2 = swap ? lenX : lenY;
            const ulong membytes = (n_randint(state, 3) == 0)
                                   ? 0 : 8 * (1 + n_randint(state, 4000));
            slong r, c;

            flint_set_num_threads(1 + n_randint(state, 4));

            nmod_poly_mat_t pmat1, pmat2, res, whole, res_true;
            nmod_poly_mat_init(pmat1, rdim, idim, prime);
            nmod_poly_mat_init(pmat2, idim, cdim, prime);
            _window_test_init(res, whole, rdim, cdim, prime, 1);
            nmod_poly_mat_init(res_true, rdim, cdim, prime);

            for (r = 0; r < rdim; r++)
                for (c = 0; c < idim; c++)
                    nmod_poly_randtest(nmod_poly_mat_entry(pmat1, r, c), state,
                                       n_randint(state, len1 + 1));
            for (r = 0; r < idim; r++)
                for (c = 0; c < cdim; c++)
                    nmod_poly_randtest(nmod_poly_mat_entry(pmat2, r, c), state,
                                       n_randint(state, len2 + 1));
            if (n_randint(state, 3) == 0)   /* a zero row of pmat1 */
                for (c = 0, r = n_randint(state, rdim); c < idim; c++)
                    nmod_poly_zero(nmod_poly_mat_entry(pmat1, r, c));
            if (n_randint(state, 3) == 0)   /* a zero column of pmat2 */
                for (r = 0, c = n_randint(state, cdim); r < idim; r++)
                    nmod_poly_zero(nmod_poly_mat_entry(pmat2, r, c));
            nmod_poly_mat_randtest(res, state, 5);   /* stale data in the output */

            nmod_poly_mat_mul(res_true, pmat1, pmat2);
            nmod_poly_mat_shift_right(res_true, res_true, nlo);
            nmod_poly_mat_truncate(res_true, nhi - nlo);

            if (alias == 1)
                nmod_poly_mat_set(res, pmat1);
            else if (alias == 2)
                nmod_poly_mat_set(res, pmat2);
            const nmod_poly_mat_struct * op1 = (alias == 1) ? res : pmat1;
            const nmod_poly_mat_struct * op2 = (alias == 2) ? res : pmat2;

            if (!with_prog)
                _nmod_poly_mat_mulmid_geometric(res, op1, len1, op2, len2, nlo, nhi);
            else
            {
                nmod_t mod;
                nmod_geometric_progression_t G;
                ulong w;

                nmod_init(&mod, prime);
                w = nmod_find_root(2 * nhi, mod);
                _nmod_geometric_progression_init_function(G, w, nhi, mod, UWORD(3));
                if (with_fft)
                    _nmod_geometric_progression_init_fft(G, nhi, nhi, 0);
                _nmod_poly_mat_mulmid_geometric_precomp_bounded(res, op1, len1,
                                                    op2, len2, nlo, nhi, G, membytes);
                nmod_geometric_progression_clear(G);
            }

            result = nmod_poly_mat_equal(res_true, res) && _window_test_unchanged(res, whole);

            if (!result)
                TEST_FUNCTION_FAIL(
                        "geometric: prime = %wu, rdim = %wd, idim = %wd, cdim = %wd\n"
                        "len1 = %wd, len2 = %wd, nlo = %wd, nhi = %wd, "
                        "membytes = %wu, with_prog = %d, alias = %d, threads = %wd\n",
                        prime, rdim, idim, cdim, len1, len2, nlo, nhi, membytes,
                        with_prog, alias, flint_get_num_threads());

            nmod_poly_mat_clear(pmat1);
            nmod_poly_mat_clear(pmat2);
            nmod_poly_mat_clear(whole);
            nmod_poly_mat_clear(res_true);
        }

        flint_set_num_threads(nthreads_save);
    }

    /* the two fft_small variants directly: any window and any operand
       lengths (the balanced shape of the approximant basis algorithms,
       where the plan takes the wraparound branch, one time in three),
       moduli from tiny composites to 64 bits including FFT primes with a
       direct transform, zero entries, aliasing, several threads, and a
       memory bound small enough to force the grouping */
    {
        const slong nthreads_save = flint_get_num_threads();
        const ulong fft_primes[3] = { UWORD(0x0003f00000000001),   /* fft_small's own */
                                      UWORD(786433),               /* 3*2^18+1, 20 bits */
                                      UWORD(1179649) };            /* 9*2^17+1, 21 bits */

        for (i = 0; i < 200 * flint_test_multiplier(); i++)
        {
            ulong prime;
            slong len1, len2, nlo, nhi, r, c;
            const slong rdim = 1 + n_randint(state, 12);
            const slong idim = 1 + n_randint(state, 12);
            const slong cdim = 1 + n_randint(state, 12);
            const slong big = (n_randint(state, 5) == 0) ? 600 : 100;
            const ulong membytes = (n_randint(state, 3) == 0)
                                   ? 1 + n_randint(state, 200000) : 0;
            const int alias = (int) n_randint(state, 3);
            const int fun = (int) n_randint(state, 2);

            switch (n_randint(state, 4))
            {
                case 0: prime = fft_primes[n_randint(state, 3)]; break;
                case 1: prime = 2 + n_randint(state, 40); break;   /* may be composite */
                default: prime = n_randprime(state, 2 + n_randint(state, 63), 1);
            }

            switch (n_randint(state, 3))
            {
                case 0:   /* balanced */
                    nlo = 1 + n_randint(state, big);
                    nhi = 2 * nlo;
                    len1 = nlo + 1;
                    len2 = nhi;
                    break;
                case 1:   /* one operand below nlo+1, the other below nhi */
                    nlo = n_randint(state, big);
                    nhi = nlo + 1 + n_randint(state, big);
                    len1 = 1 + n_randint(state, nlo + 1);
                    len2 = 1 + n_randint(state, nhi);
                    if (n_randint(state, 2))
                        FLINT_SWAP(slong, len1, len2);
                    break;
                default:  /* anything, windows reaching past the product included */
                    len1 = 1 + n_randint(state, big);
                    len2 = 1 + n_randint(state, big);
                    nlo = n_randint(state, len1 + len2);
                    nhi = nlo + n_randint(state, len1 + len2 + 2);
            }

            flint_set_num_threads(1 + n_randint(state, 4));

            nmod_poly_mat_t pmat1, pmat2, res, whole, res_true;
            nmod_poly_mat_init(pmat1, rdim, idim, prime);
            nmod_poly_mat_init(pmat2, idim, cdim, prime);
            _window_test_init(res, whole, rdim, cdim, prime, 1);
            nmod_poly_mat_init(res_true, rdim, cdim, prime);

            for (r = 0; r < rdim; r++)
                for (c = 0; c < idim; c++)
                    if (n_randint(state, 5))
                        nmod_poly_randtest(nmod_poly_mat_entry(pmat1, r, c), state,
                                           n_randint(state, len1 + 1));
            for (r = 0; r < idim; r++)
                for (c = 0; c < cdim; c++)
                    if (n_randint(state, 5))
                        nmod_poly_randtest(nmod_poly_mat_entry(pmat2, r, c), state,
                                           n_randint(state, len2 + 1));

            nmod_poly_mat_mul(res_true, pmat1, pmat2);
            if (nlo < nhi)
            {
                nmod_poly_mat_shift_right(res_true, res_true, nlo);
                nmod_poly_mat_truncate(res_true, nhi - nlo);
            }
            else
                nmod_poly_mat_zero(res_true);

            nmod_poly_mat_randtest(res, state, 5);   /* stale data in the output */
            {
                void (* f)(nmod_poly_mat_t, const nmod_poly_mat_t, slong,
                           const nmod_poly_mat_t, slong, slong, slong, ulong)
                    = fun ? _nmod_poly_mat_mulmid_sd_fft_matmul_bounded
                          : _nmod_poly_mat_mulmid_sd_fft_direct_bounded;

                if (alias == 1 && cdim == idim)
                {
                    nmod_poly_mat_set(res, pmat1);
                    f(res, res, len1, pmat2, len2, nlo, nhi, membytes);
                }
                else if (alias == 2 && rdim == idim)
                {
                    nmod_poly_mat_set(res, pmat2);
                    f(res, pmat1, len1, res, len2, nlo, nhi, membytes);
                }
                else
                    f(res, pmat1, len1, pmat2, len2, nlo, nhi, membytes);
            }

            result = nmod_poly_mat_equal(res_true, res) && _window_test_unchanged(res, whole);

            if (!result)
                TEST_FUNCTION_FAIL(
                        "%s: prime = %wu, rdim = %wd, idim = %wd, cdim = %wd\n"
                        "len1 = %wd, len2 = %wd, nlo = %wd, nhi = %wd, "
                        "membytes = %wu, alias = %d, threads = %wd\n",
                        fun ? "sd_fft_matmul" : "sd_fft_direct",
                        prime, rdim, idim, cdim, len1, len2, nlo, nhi, membytes,
                        alias, flint_get_num_threads());

            nmod_poly_mat_clear(pmat1);
            nmod_poly_mat_clear(pmat2);
            nmod_poly_mat_clear(whole);
            nmod_poly_mat_clear(res_true);
        }

        flint_set_num_threads(nthreads_save);
    }

    /* the two Vandermonde variants directly: any window and any operand
       lengths (balanced, one operand below nlo+1, anything including
       windows reaching past the product), the shorter operand on either
       side, primes from the smallest one for which the points exist to 64
       bits, zero entries, aliasing */
    for (i = 0; i < 300 * flint_test_multiplier(); i++)
    {
        ulong prime;
        slong len1, len2, nlo, nhi, npts, r, c;
        const slong rdim = 1 + n_randint(state, 10);
        const slong idim = 1 + n_randint(state, 10);
        const slong cdim = 1 + n_randint(state, 10);
        const slong big = (n_randint(state, 5) == 0) ? 150 : 40;
        const int alias = (int) n_randint(state, 3);
        const int fun = (int) n_randint(state, 2);

        switch (n_randint(state, 3))
        {
            case 0:   /* balanced */
                nlo = 1 + n_randint(state, big);
                nhi = 2 * nlo;
                len1 = nlo + 1;
                len2 = nhi;
                break;
            case 1:   /* one operand below nlo+1, the other below nhi */
                nlo = n_randint(state, big);
                nhi = nlo + 1 + n_randint(state, big);
                len1 = 1 + n_randint(state, nlo + 1);
                len2 = 1 + n_randint(state, nhi);
                break;
            default:  /* anything, windows reaching past the product included */
                len1 = 1 + n_randint(state, big);
                len2 = 1 + n_randint(state, big);
                nlo = n_randint(state, len1 + len2);
                nhi = nlo + n_randint(state, len1 + len2 + 2);
        }
        if (n_randint(state, 2))
            FLINT_SWAP(slong, len1, len2);

        /* number of points needed */
        npts = FLINT_MIN(len1, len2) + FLINT_MIN(nhi, len1 + len2 - 1) - nlo - 1;
        npts = FLINT_MAX(npts, 1);
        if (n_randint(state, 3) == 0)   /* the smallest prime accepted */
            prime = n_nextprime(FLINT_MAX(npts, 2) - (fun ? 0 : 1), 1);
        else
        {
            do
                prime = n_randprime(state, 2 + n_randint(state, 63), 1);
            while (fun ? !NMOD_POLY_CAN_USE_VANDERMONDE2(prime, npts)
                       : !NMOD_POLY_CAN_USE_VANDERMONDE1(prime, npts));
        }

        nmod_poly_mat_t pmat1, pmat2, res, whole, res_true;
        nmod_poly_mat_init(pmat1, rdim, idim, prime);
        nmod_poly_mat_init(pmat2, idim, cdim, prime);
        _window_test_init(res, whole, rdim, cdim, prime, 1);
        nmod_poly_mat_init(res_true, rdim, cdim, prime);

        for (r = 0; r < rdim; r++)
            for (c = 0; c < idim; c++)
                if (n_randint(state, 5))
                    nmod_poly_randtest(nmod_poly_mat_entry(pmat1, r, c), state,
                                       n_randint(state, len1 + 1));
        for (r = 0; r < idim; r++)
            for (c = 0; c < cdim; c++)
                if (n_randint(state, 5))
                    nmod_poly_randtest(nmod_poly_mat_entry(pmat2, r, c), state,
                                       n_randint(state, len2 + 1));

        nmod_poly_mat_mul(res_true, pmat1, pmat2);
        if (nlo < nhi)
        {
            nmod_poly_mat_shift_right(res_true, res_true, nlo);
            nmod_poly_mat_truncate(res_true, nhi - nlo);
        }
        else
            nmod_poly_mat_zero(res_true);

        nmod_poly_mat_randtest(res, state, 5);   /* stale data in the output */
        {
            void (* f)(nmod_poly_mat_t, const nmod_poly_mat_t, slong,
                       const nmod_poly_mat_t, slong, slong, slong)
                = fun ? _nmod_poly_mat_mulmid_vandermonde2
                      : _nmod_poly_mat_mulmid_vandermonde1;

            if (alias == 1 && cdim == idim)
            {
                nmod_poly_mat_set(res, pmat1);
                f(res, res, len1, pmat2, len2, nlo, nhi);
            }
            else if (alias == 2 && rdim == idim)
            {
                nmod_poly_mat_set(res, pmat2);
                f(res, pmat1, len1, res, len2, nlo, nhi);
            }
            else
                f(res, pmat1, len1, pmat2, len2, nlo, nhi);
        }

        result = nmod_poly_mat_equal(res_true, res) && _window_test_unchanged(res, whole);

        if (!result)
            TEST_FUNCTION_FAIL(
                    "vandermonde%d: prime = %wu, rdim = %wd, idim = %wd, cdim = %wd\n"
                    "len1 = %wd, len2 = %wd, nlo = %wd, nhi = %wd, alias = %d\n",
                    fun + 1, prime, rdim, idim, cdim, len1, len2, nlo, nhi, alias);

        nmod_poly_mat_clear(pmat1);
        nmod_poly_mat_clear(pmat2);
        nmod_poly_mat_clear(whole);
        nmod_poly_mat_clear(res_true);
    }

    /* products of coefficient matrices (short pmat1), directly: any
       lengths and windows, entries of unequal lengths, possibly composite
       moduli, aliasing */
    for (i = 0; i < 200 * flint_test_multiplier(); i++)
    {
        const int alias = (int) n_randint(state, 3);
        const ulong prime = (n_randint(state, 4) == 0)
                            ? 2 + n_randint(state, 40)
                            : n_randprime(state, 2 + n_randint(state, 63), 1);
        slong rdim = 1 + n_randint(state, 12);
        slong idim = 1 + n_randint(state, 12);
        slong cdim = 1 + n_randint(state, 4);
        if (alias == 1)
            cdim = idim;
        else if (alias == 2)
            rdim = idim;
        const slong len1 = n_randint(state, 12);
        const slong len2 = n_randint(state, 80);
        const slong nlo = n_randint(state, 60);
        const slong nhi = n_randint(state, 100);

        nmod_poly_mat_t pmat1, pmat2, res, whole, res_true;
        nmod_poly_mat_init(pmat1, rdim, idim, prime);
        nmod_poly_mat_init(pmat2, idim, cdim, prime);
        _window_test_init(res, whole, rdim, cdim, prime, 1);
        nmod_poly_mat_init(res_true, rdim, cdim, prime);
        for (slong r = 0; r < rdim; r++)
            for (slong c = 0; c < idim; c++)
                nmod_poly_randtest(nmod_poly_mat_entry(pmat1, r, c), state,
                                   n_randint(state, len1 + 1));
        for (slong r = 0; r < idim; r++)
            for (slong c = 0; c < cdim; c++)
                if (n_randint(state, 5))
                    nmod_poly_randtest(nmod_poly_mat_entry(pmat2, r, c), state,
                                       n_randint(state, len2 + 1));

        nmod_poly_mat_mul(res_true, pmat1, pmat2);
        if (nlo < nhi)
        {
            nmod_poly_mat_shift_right(res_true, res_true, nlo);
            nmod_poly_mat_truncate(res_true, nhi - nlo);
        }
        else
            nmod_poly_mat_zero(res_true);

        nmod_poly_mat_randtest(res, state, 5);   /* stale data in the output */
        if (alias == 1)
        {
            nmod_poly_mat_set(res, pmat1);
            _nmod_poly_mat_mulmid_coeffs(res, res, len1, pmat2, len2, nlo, nhi);
        }
        else if (alias == 2)
        {
            nmod_poly_mat_set(res, pmat2);
            _nmod_poly_mat_mulmid_coeffs(res, pmat1, len1, res, len2, nlo, nhi);
        }
        else
            _nmod_poly_mat_mulmid_coeffs(res, pmat1, len1, pmat2, len2, nlo, nhi);

        if (!nmod_poly_mat_equal(res_true, res) || !_window_test_unchanged(res, whole))
            TEST_FUNCTION_FAIL(
                    "coeffs: prime = %wu, rdim = %wd, idim = %wd, cdim = %wd\n"
                    "len1 = %wd, len2 = %wd, nlo = %wd, nhi = %wd, alias = %d\n",
                    prime, rdim, idim, cdim, len1, len2, nlo, nhi, alias);

        nmod_poly_mat_clear(pmat1);
        nmod_poly_mat_clear(pmat2);
        nmod_poly_mat_clear(whole);
        nmod_poly_mat_clear(res_true);
    }

    /* the general interface: windows for which the operands are restricted
       to their useful coefficients (on one side or both, from below or from
       above), thin shapes (a vector operand, or inner dimension 1) with
       short and long operands, entries of unequal lengths, possibly
       composite moduli, aliasing; the operands must be left unchanged */
    for (i = 0; i < 300 * flint_test_multiplier(); i++)
    {
        const int shape = (int) n_randint(state, 4);
        const int alias = (int) n_randint(state, 3);
        const ulong prime = (n_randint(state, 4) == 0)
                            ? 2 + n_randint(state, 40)   /* may be composite */
                            : n_randprime(state, 2 + n_randint(state, 63), 1);
        /* sometimes larger thin shapes with short operands, for which the
         * dispatch may use vandermonde1 */
        const int big_thin = (shape != 0 && n_randint(state, 3) == 0);
        slong rdim = 1 + n_randint(state, big_thin ? 24 : 10);
        slong idim = 1 + n_randint(state, big_thin ? 24 : 10);
        slong cdim = 1 + n_randint(state, big_thin ? 24 : 10);
        if (shape == 1)
            rdim = 1;
        else if (shape == 2)
            cdim = 1;
        else if (shape == 3)
            idim = 1;
        /* aliasing res with pmat1 requires cdim == idim, with pmat2
         * requires rdim == idim (keeping the thin shape) */
        if (alias == 1)
        {
            if (shape == 2)
                idim = 1;
            cdim = idim;
        }
        else if (alias == 2)
        {
            if (shape == 1)
                idim = 1;
            rdim = idim;
        }
        const slong maxlen = big_thin ? 4 : (n_randint(state, 2) ? 20 : 60);
        const slong len1 = n_randint(state, maxlen + 1);
        const slong len2 = n_randint(state, maxlen + 1);
        const slong nlo = n_randint(state, len1 + len2 + 2);
        const slong nhi = n_randint(state, len1 + len2 + 4);
        slong r, c;

        nmod_poly_mat_t pmat1, pmat2, copy1, copy2, res, whole, res_true;
        nmod_poly_mat_init(pmat1, rdim, idim, prime);
        nmod_poly_mat_init(pmat2, idim, cdim, prime);
        _window_test_init(res, whole, rdim, cdim, prime, 1);
        nmod_poly_mat_init(res_true, rdim, cdim, prime);

        for (r = 0; r < rdim; r++)
            for (c = 0; c < idim; c++)
                nmod_poly_randtest(nmod_poly_mat_entry(pmat1, r, c), state,
                                   n_randint(state, len1 + 1));
        for (r = 0; r < idim; r++)
            for (c = 0; c < cdim; c++)
                nmod_poly_randtest(nmod_poly_mat_entry(pmat2, r, c), state,
                                   n_randint(state, len2 + 1));
        nmod_poly_mat_init_set(copy1, pmat1);
        nmod_poly_mat_init_set(copy2, pmat2);

        if (nlo >= nhi)
            nmod_poly_mat_zero(res_true);
        else
        {
            nmod_poly_mat_mul(res_true, pmat1, pmat2);
            nmod_poly_mat_shift_right(res_true, res_true, nlo);
            nmod_poly_mat_truncate(res_true, nhi - nlo);
        }

        nmod_poly_mat_randtest(res, state, 5);   /* stale data in the output */
        if (alias == 1)
        {
            nmod_poly_mat_set(res, pmat1);
            nmod_poly_mat_mulmid(res, res, pmat2, nlo, nhi);
        }
        else if (alias == 2)
        {
            nmod_poly_mat_set(res, pmat2);
            nmod_poly_mat_mulmid(res, pmat1, res, nlo, nhi);
        }
        else
            nmod_poly_mat_mulmid(res, pmat1, pmat2, nlo, nhi);

        result = nmod_poly_mat_equal(res_true, res) && _window_test_unchanged(res, whole)
                 && nmod_poly_mat_equal(pmat1, copy1)
                 && nmod_poly_mat_equal(pmat2, copy2);

        if (!result)
            TEST_FUNCTION_FAIL(
                    "general interface: prime = %wu, rdim = %wd, idim = %wd, cdim = %wd\n"
                    "len1 = %wd, len2 = %wd, nlo = %wd, nhi = %wd, alias = %d\n",
                    prime, rdim, idim, cdim, len1, len2, nlo, nhi, alias);

        nmod_poly_mat_clear(pmat1);
        nmod_poly_mat_clear(pmat2);
        nmod_poly_mat_clear(copy1);
        nmod_poly_mat_clear(copy2);
        nmod_poly_mat_clear(whole);
        nmod_poly_mat_clear(res_true);
    }

    /* the general interface on shapes around the rule of _nmod_poly_mat_mulmid
     * for the middle products by slices (_nmod_poly_mat_mulmid_slices_wanted,
     * applied to the operands as reduced by nmod_poly_mat_mulmid): a short and
     * a long operand on either side, windows as in the approximant basis
     * algorithms, starting at 0 or below the length of the short operand, or
     * reaching past the product, entries of unequal lengths and zero
     * entries, possibly composite moduli, aliasing; at least a quarter of
     * them must go by slices */
    {
        slong nsliced = 0;
        const slong ntests = 200 * flint_test_multiplier();

        for (i = 0; i < ntests; i++)
        {
            const int rows = (int) n_randint(state, 2);
            const int alias = (int) n_randint(state, 3);
            const ulong prime = (n_randint(state, 4) == 0)
                                ? 2 + n_randint(state, 40)   /* may be composite */
                                : n_randprime(state, 2 + n_randint(state, 63), 1);
            const slong lenshort = 4 + n_randint(state, 12);
            const slong lenlong = 256 + lenshort * n_randint(state, 40);
            /* short operand outer x inner, long operand inner x thin (by
             * columns) or thin x inner (by rows) */
            slong outer = 16 + n_randint(state, 8);
            slong inner = 16 + n_randint(state, 8);
            slong thin = 1 + n_randint(state, 3);
            slong rdim, idim, cdim, len1, len2, nlo, nhi, r, c, d = 0;
            int srows;

            if (alias == (rows ? 1 : 2))
                outer = inner;
            else if (alias != 0)
                thin = inner;
            rdim = rows ? thin : outer;
            idim = inner;
            cdim = rows ? outer : thin;

            switch (n_randint(state, 4))
            {
                case 0:   /* residual of an approximant basis */
                    nlo = lenlong / 2;
                    nhi = lenlong;
                    break;
                case 1:   /* truncated product */
                    nlo = 0;
                    nhi = n_randint(state, lenlong + lenshort);
                    break;
                case 2:   /* nlo below the length of the short operand */
                    nlo = n_randint(state, lenshort);
                    nhi = nlo + n_randint(state, lenlong);
                    break;
                default:  /* reaching past the product */
                    nlo = n_randint(state, lenlong);
                    nhi = lenlong + lenshort + n_randint(state, 5);
            }

            nmod_poly_mat_t pmat1, pmat2, copy1, copy2, res, whole, res_true;
            nmod_poly_mat_init(pmat1, rdim, idim, prime);
            nmod_poly_mat_init(pmat2, idim, cdim, prime);
            _window_test_init(res, whole, rdim, cdim, prime, 1);
            nmod_poly_mat_init(res_true, rdim, cdim, prime);
            for (r = 0; r < rdim; r++)
                for (c = 0; c < idim; c++)
                    if (n_randint(state, 6))
                        nmod_poly_randtest(nmod_poly_mat_entry(pmat1, r, c), state,
                                n_randint(state, (rows ? lenlong : lenshort) + 1));
            for (r = 0; r < idim; r++)
                for (c = 0; c < cdim; c++)
                    if (n_randint(state, 6))
                        nmod_poly_randtest(nmod_poly_mat_entry(pmat2, r, c), state,
                                n_randint(state, (rows ? lenshort : lenlong) + 1));
            nmod_poly_mat_init_set(copy1, pmat1);
            nmod_poly_mat_init_set(copy2, pmat2);

            /* the operands seen by _nmod_poly_mat_mulmid (see
             * nmod_poly_mat_mulmid) */
            len1 = nmod_poly_mat_max_length(pmat1);
            len2 = nmod_poly_mat_max_length(pmat2);
            {
                const slong hi = FLINT_MIN(nhi, len1 + len2 - 1);
                if (len1 > 0 && len2 > 0 && nlo < hi)
                {
                    slong k1, h1, k2, h2;
                    _nmod_poly_mat_mulmid_reduce_operands(&k1, &h1, &k2, &h2,
                                                          len1, len2, nlo, hi, 0);
                    d = _nmod_poly_mat_mulmid_slices_wanted(&srows, rdim, idim, cdim,
                                                            h1 - k1, h2 - k2,
                                                            nlo - k1 - k2, hi - k1 - k2,
                                                            prime);
                }
            }
            if (d > 0)
                nsliced++;

            if (nlo < nhi)
            {
                nmod_poly_mat_mul(res_true, pmat1, pmat2);
                nmod_poly_mat_shift_right(res_true, res_true, nlo);
                nmod_poly_mat_truncate(res_true, nhi - nlo);
            }

            nmod_poly_mat_randtest(res, state, 5);   /* stale data in the output */
            if (alias == 1)
            {
                nmod_poly_mat_set(res, pmat1);
                nmod_poly_mat_mulmid(res, res, pmat2, nlo, nhi);
            }
            else if (alias == 2)
            {
                nmod_poly_mat_set(res, pmat2);
                nmod_poly_mat_mulmid(res, pmat1, res, nlo, nhi);
            }
            else
                nmod_poly_mat_mulmid(res, pmat1, pmat2, nlo, nhi);

            result = nmod_poly_mat_equal(res_true, res) && _window_test_unchanged(res, whole)
                     && nmod_poly_mat_equal(pmat1, copy1)
                     && nmod_poly_mat_equal(pmat2, copy2);

            if (!result)
                TEST_FUNCTION_FAIL(
                        "by slices: prime = %wu, rdim = %wd, idim = %wd, cdim = %wd\n"
                        "len1 = %wd, len2 = %wd, nlo = %wd, nhi = %wd, d = %wd, alias = %d\n",
                        prime, rdim, idim, cdim, len1, len2, nlo, nhi, d, alias);

            nmod_poly_mat_clear(pmat1);
            nmod_poly_mat_clear(pmat2);
            nmod_poly_mat_clear(copy1);
            nmod_poly_mat_clear(copy2);
            nmod_poly_mat_clear(whole);
            nmod_poly_mat_clear(res_true);
        }

#if !defined(PML_TUNE_BUILD) && !defined(NMOD_POLY_MAT_EXTRA_TUNE_PARAMS_H)
        /* a property of the default rule: in make check-tune, and after make
           tune (tune/params.h), the knobs of the rule take other values */
        if (4 * nsliced < ntests)
            TEST_FUNCTION_FAIL("by slices: only %wd shapes out of %wd go by slices\n",
                               nsliced, ntests);
#else
        (void) nsliced;
#endif
    }

    TEST_FUNCTION_END(state);
}
