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
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>

#include "nmod_extra.h"  /* for nmod_find_root */
#include "nmod_poly_mat_extra/impl.h"

/* a nonzero r such that 1, r^2, ..., r^(2 (len - 1)) are pairwise distinct,
 * for p > 2 len + 1 */
static ulong
_blocks_ratio(ulong p, slong len, flint_rand_t state)
{
    nmod_t mod;
    nmod_init(&mod, p);

    for (int tries = 0; tries < 10; tries++)
    {
        const ulong r = 1 + n_randint(state, p - 1);
        const ulong q = nmod_mul(r, r, mod);
        ulong c = q;
        slong i = 1;
        while (i < len && c != 1)
        {
            c = nmod_mul(c, q, mod);
            i++;
        }
        if (i == len)
            return r;
    }

    return nmod_find_root(2 * len, mod);
}

/* R[i] = P(z q^i) E[i] by blocks of s points, against an evaluation of P at
 * each point; R as separate matrices or as windows of one matrix */
static int
_blocks_check(const nmod_poly_mat_t P, const nmod_mat_struct * E, slong n,
              ulong z, ulong r, slong npts, slong s, int windows)
{
    const slong m = P->r, k = P->c;
    const ulong p = P->modulus;
    nmod_t mod;
    nmod_mat_struct * R, * Ecopy;
    nmod_mat_t Rcat, Pe, prod;
    ulong x;
    int result = 1;

    nmod_init(&mod, p);
    R = flint_malloc(FLINT_MAX(npts, 1) * sizeof(nmod_mat_struct));
    Ecopy = flint_malloc(FLINT_MAX(npts, 1) * sizeof(nmod_mat_struct));
    nmod_mat_init(Rcat, m, n * npts, p);
    for (slong i = 0; i < npts; i++)
    {
        if (windows)
            nmod_mat_window_init(R + i, Rcat, 0, i * n, m, (i + 1) * n);
        else
            nmod_mat_init(R + i, m, n, p);
        nmod_mat_init_set(Ecopy + i, E + i);
    }

    _nmod_poly_mat_evaluate_mul_geometric_blocks(R, P, E, z, r, npts, s);

    nmod_mat_init(Pe, m, k, p);
    nmod_mat_init(prod, m, n, p);
    x = z;
    for (slong i = 0; i < npts && result; i++)
    {
        nmod_poly_mat_evaluate_nmod(Pe, P, x);
        nmod_mat_mul(prod, Pe, E + i);
        if (!nmod_mat_equal(prod, R + i) || !nmod_mat_equal(Ecopy + i, E + i))
            result = 0;
        x = nmod_mul(x, nmod_mul(r, r, mod), mod);
    }

    for (slong i = 0; i < npts; i++)
    {
        if (windows)
            nmod_mat_window_clear(R + i);
        else
            nmod_mat_clear(R + i);
        nmod_mat_clear(Ecopy + i);
    }
    nmod_mat_clear(Rcat);
    nmod_mat_clear(Pe);
    nmod_mat_clear(prod);
    flint_free(R);
    flint_free(Ecopy);

    return result;
}

TEST_FUNCTION_START(nmod_poly_mat_evaluate_mul_geometric_blocks, state)
{
    for (slong iter = 0; iter < 500 * flint_test_multiplier(); iter++)
    {
        /* shapes: small, or with longer entries and more points, where the
           product and the stored transforms of the progression may use
           fft_small */
        const int large = (n_randint(state, 10) == 0);
        const slong m = large ? 1 + n_randint(state, 4) : n_randint(state, 9);
        const slong k = large ? 1 + n_randint(state, 4) : n_randint(state, 9);
        const slong n = n_randint(state, 10) ? n_randint(state, 4) : 4 + n_randint(state, 8);
        const slong npts = large ? n_randint(state, 1500) : n_randint(state, 80);
        const slong len = large ? n_randint(state, 400) : n_randint(state, 16);
        /* few points per block (several groups of blocks), or up to beyond
           npts (one block) */
        const slong s = n_randint(state, 2) ? 1 + n_randint(state, 8)
                                            : 1 + n_randint(state, npts + 6);
        const slong smin = FLINT_MAX(1, FLINT_MIN(s, npts));
        const int kind = n_randint(state, 8);
        ulong p, r, z;
        nmod_poly_mat_t P;
        nmod_mat_struct * E;

        /* a prime p > 2 smin + 1: small ones, or up to 64 bits */
        if (n_randint(state, 4) == 0 && 2 * smin + 1 < 13)
        {
            const ulong small[] = {5, 7, 11, 13};
            do
                p = small[n_randint(state, 4)];
            while (p <= (ulong) (2 * smin + 1));
        }
        else
        {
            const flint_bitcnt_t bits = FLINT_BIT_COUNT(2 * smin + 1) + 1
                                        + n_randint(state, FLINT_BITS - FLINT_BIT_COUNT(2 * smin + 1));
            do
                p = n_randprime(state, bits, 1);
            while (p <= (ulong) (2 * smin + 1));
        }

        r = _blocks_ratio(p, smin, state);
        z = (n_randint(state, 4) == 0) ? 1 : 1 + n_randint(state, p - 1);

        /* P: random with zero entries, zero, constant, or one nonzero entry */
        nmod_poly_mat_init(P, m, k, p);
        if (kind == 0)
            nmod_poly_mat_zero(P);
        else if (kind == 1)
            nmod_poly_mat_randtest(P, state, 1);
        else if (kind == 2 && m > 0 && k > 0)
            nmod_poly_randtest(nmod_poly_mat_entry(P, n_randint(state, m), n_randint(state, k)),
                               state, len);
        else
            nmod_poly_mat_randtest(P, state, len);

        E = flint_malloc(FLINT_MAX(npts, 1) * sizeof(nmod_mat_struct));
        for (slong i = 0; i < npts; i++)
        {
            nmod_mat_init(E + i, k, n, p);
            if (kind == 3)
                nmod_mat_zero(E + i);
            else
                nmod_mat_randtest(E + i, state);
        }

        if (!_blocks_check(P, E, n, z, r, npts, s, n_randint(state, 2)))
            TEST_FUNCTION_FAIL("m = %wd, k = %wd, n = %wd, npts = %wd, len = %wd, s = %wd, "
                               "kind = %d, p = %wu, r = %wu, z = %wu\n",
                               m, k, n, npts, len, s, kind, p, r, z);

        for (slong i = 0; i < npts; i++)
            nmod_mat_clear(E + i);
        flint_free(E);
        nmod_poly_mat_clear(P);
    }

    TEST_FUNCTION_END(state);
}
