/*
    Copyright (C) 2026 Gilles Villard

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/** Targets nmod_poly_mat_pmintbasis_geometric, in cases with  
 *  pairwise distinc points. 
 * 
 * Checks it against the
 * general-points nmod_poly_mat_pmintbasis, called with the same points
 * (the ones the geometric version actually used, returned via its own
 * `pts` output parameter): since both make the same D&C splits and share
 * the same mintbasis base case, only the residual step's method of
 * computing the same mathematical quantity differs, so the two should
 * agree bit-for-bit, not just up to the defining property -- a strong
 * test, since geometric points are valid general points too. Also
 * re-checks the defining property directly on the geometric version's
 * own output, as an independent cross-check, now via nmod_poly_mat_is_
 * interpolant_basis (verification.c, this same staging area). 
 *
 * Shift and E diversity, and the small-primes stress block, mirror
 * t-pmintbasis.c's own (see its header comment for the rationale) --
 * ported here with one adjustment specific to geometric points:
 *   - the small-primes block's `d` range is capped by `p > 2d+1` (this
 *     algorithm's own geometric-points requirement, not just "d distinct
 *     points < p" as in the general-points file), so it reaches much
 *     smaller d at a given prime, and primes 2/3 are skipped entirely
 *     (they only admit d=0, already covered by ordinary d=0 draws in the
 *     main loop's own d range).
 * 
 * gen_shift/gen_E (one of testing_collection.h's 8 shift forms / 7 matrix
 * forms, picked at random per trial rather than looping over the full
 * grid) are provided directly by testing_collection.h itself (already
 * included above).
 * Converts a filled nmod_poly_mat_t (built via gen_E) into the plain array
 * nmod_poly_mat_pmintbasis/pmintbasis_geometric expects. 
 */

#include <flint/test_helpers.h>
#include <flint/nmod_poly.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_interpolant.h"
#include "nmod_poly_mat_extra/impl.h"
#include "testing_collection.h"
#include "interpolant_test_utils.h"
#include "window_test_utils.h"

/* the output is a window of a larger matrix when d is odd */
static int core_test_pmintbasis_geometric(slong m, slong n, slong d, ulong p, flint_rand_t state)
{
    /* r must have sufficient multiplicative order: none of the first d
       powers of r^2 should be 1 -- matching FLINT's own test convention
       (nmod_poly/test/t-evaluate_geometric_nmod_vec_fast.c); caller
       guarantees p > 2d+1 and p prime. */
    ulong r = n_primitive_root_prime(p);

    nmod_poly_mat_t E_poly;
    nmod_poly_mat_init(E_poly, m, n, p);
    gen_E(E_poly, d, state);
    nmod_mat_struct * E = poly_mat_to_array(E_poly, d);
    nmod_poly_mat_clear(E_poly); /* nmod_poly_mat_is_interpolant_basis now
                                     takes E as a plain array too (see
                                     verification.c), so this conversion's
                                     source is not needed afterward */

    slong * shift0 = flint_malloc(m * sizeof(slong));
    gen_shift(shift0, m, d, state);
    slong * shift_geo = flint_malloc(m * sizeof(slong));
    slong * shift_gen = flint_malloc(m * sizeof(slong));
    for (slong i = 0; i < m; i++)
        shift_geo[i] = shift_gen[i] = shift0[i];

    ulong * pts = flint_malloc(FLINT_MAX(d, 1) * sizeof(ulong));

    nmod_poly_mat_t intbas_geo, intbas_gen, whole;
    _window_test_init(intbas_geo, whole, m, m, p, d % 2);
    nmod_poly_mat_init(intbas_gen, m, m, p);

    nmod_poly_mat_pmintbasis_geometric(intbas_geo, shift_geo, pts, E, r, d);
    nmod_poly_mat_pmintbasis(intbas_gen, shift_gen, pts, E, d);

    int res = nmod_poly_mat_equal(intbas_geo, intbas_gen);
    for (slong i = 0; i < m; i++)
        if (shift_geo[i] != shift_gen[i])
            res = 0;

    /* defining property, directly on the geometric version's own output,
       w.r.t. the original shift0 (shift_geo/shift_gen were mutated by the
       construction calls above). nmod_poly_mat_is_interpolant_basis 
       takes E as a plain array too, so E is passed straight through. */
    if (res && !nmod_poly_mat_is_interpolant_basis(intbas_geo, pts, E, d, shift0, ROW_LOWER))
        res = 0;

    /* the recursion with a small threshold, without Krylov leaf: the same
       output as mintbasis at the same points */
    if (res && d > 0)
    {
        const slong thres = 4 + d % 13;
        for (slong i = 0; i < m; i++)
            shift_geo[i] = shift_gen[i] = shift0[i];
        _nmod_poly_mat_pmintbasis_geometric(intbas_geo, shift_geo, NULL, E, r, d, 0.0, thres);
        nmod_poly_mat_mintbasis(intbas_gen, shift_gen, pts, E, d);
        if (!nmod_poly_mat_equal(intbas_geo, intbas_gen))
            res = 0;
        for (slong i = 0; i < m; i++)
            if (shift_geo[i] != shift_gen[i])
                res = 0;
    }

    if (!_window_test_unchanged(intbas_geo, whole))
        res = 0;

    nmod_poly_mat_clear(whole);
    nmod_poly_mat_clear(intbas_gen);
    free_array(E, d);
    flint_free(pts);
    flint_free(shift0);
    flint_free(shift_geo);
    flint_free(shift_gen);

    return res;
}

/* Shapes for which the residual is computed by blocks of points
 * (_nmod_poly_mat_evaluate_mul_geometric_blocks) at the root of the
 * recursion: with E random and the zero shift, the basis of the first half
 * has the generic degree, for which the rule
 * (_nmod_poly_mat_pmintbasis_geometric_block_length) is checked; then the
 * comparisons of core_test_pmintbasis_geometric without mintbasis (too slow
 * at these orders): pmintbasis at the same points, with the zero shift and
 * with a shift of the testing collection (for which the rule may or may not
 * hold at the root, and holds at some other nodes), and the defining
 * property with the zero shift. Returns 0 on a wrong result, -1 if the root
 * is a leaf or the rule does not hold there with the zero shift. */
static int block_test_pmintbasis_geometric(slong m, slong n, slong d, ulong p, flint_rand_t state)
{
    const ulong r = n_primitive_root_prime(p);
    const double kc = _nmod_poly_mat_pmbasis_krylov_cutoff(m);
    const slong thres = _nmod_poly_mat_pmintbasis_geometric_threshold(m, n, p);
    const slong d1 = (d + 1) / 2;
    int res = 1;

    nmod_mat_struct * E = flint_malloc(d * sizeof(nmod_mat_struct));
    for (slong k = 0; k < d; k++)
    {
        nmod_mat_init(E + k, m, n, p);
        nmod_mat_rand(E + k, state);
    }

    slong * shift0 = flint_malloc(m * sizeof(slong));
    slong * shift_geo = flint_malloc(m * sizeof(slong));
    slong * shift_gen = flint_malloc(m * sizeof(slong));
    ulong * pts = flint_malloc(d * sizeof(ulong));
    nmod_poly_mat_t P1, intbas_geo, intbas_gen;
    nmod_poly_mat_init(P1, m, m, p);
    nmod_poly_mat_init(intbas_geo, m, m, p);
    nmod_poly_mat_init(intbas_gen, m, m, p);

    /* the root is split, and the rule holds there */
    for (slong i = 0; i < m; i++)
        shift_geo[i] = 0;
    _nmod_poly_mat_pmintbasis_geometric(P1, shift_geo, NULL, E, r, d1, kc, thres);
    if (_nmod_poly_mat_krylov_wanted(m, n, n * d, kc) || d <= thres
            || _nmod_poly_mat_pmintbasis_geometric_block_length(m, n, nmod_poly_mat_degree(P1),
                                                                d - d1, p) == 0)
        res = -1;

    for (int sh = 0; sh < 2 && res == 1; sh++)
    {
        if (sh == 0)
            for (slong i = 0; i < m; i++)
                shift0[i] = 0;
        else
            gen_shift(shift0, m, d, state);
        for (slong i = 0; i < m; i++)
            shift_geo[i] = shift_gen[i] = shift0[i];

        nmod_poly_mat_pmintbasis_geometric(intbas_geo, shift_geo, pts, E, r, d);
        nmod_poly_mat_pmintbasis(intbas_gen, shift_gen, pts, E, d);

        if (!nmod_poly_mat_equal(intbas_geo, intbas_gen))
            res = 0;
        for (slong i = 0; i < m; i++)
            if (shift_geo[i] != shift_gen[i])
                res = 0;
        if (res && sh == 0
                && !nmod_poly_mat_is_interpolant_basis(intbas_geo, pts, E, d, shift0, ROW_LOWER))
            res = 0;
    }

    nmod_poly_mat_clear(P1);
    nmod_poly_mat_clear(intbas_geo);
    nmod_poly_mat_clear(intbas_gen);
    for (slong k = 0; k < d; k++)
        nmod_mat_clear(E + k);
    flint_free(E);
    flint_free(pts);
    flint_free(shift0);
    flint_free(shift_geo);
    flint_free(shift_gen);

    return res;
}

TEST_FUNCTION_START(nmod_poly_mat_pmintbasis_geometric, state)
{
    int i, result;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        slong n = 1 + n_randint(state, 16);
        slong m = 1 + n_randint(state, 16);
        slong d = 1 + n_randint(state, 250);

        /** Choose a random prime satisfying the bound p > 2*d+1 
         * required to have pairwise distinct points for the pmintbasis_geometric algorithm".*/
        ulong bound = (ulong) (2 * d + 1);
        ulong nbits = FLINT_BIT_COUNT(bound) + 1 + n_randint(state, 50);
        ulong p;
        do { p = n_randprime(state, nbits, 1); } while (p <= bound);

        result = core_test_pmintbasis_geometric(m, n, d, p, state);

        if (!result)
            TEST_FUNCTION_FAIL("m = %wd, n = %wd, d = %wd, p = %wu\n", m, n, d, p);
    }

    /* explicit small-prime stress coverage, see header comment above */
    {
        ulong small_primes[] = {5, 7, 11, 13};
        for (slong sp = 0; sp < (slong)(sizeof(small_primes) / sizeof(small_primes[0])); sp++)
        {
            ulong p = small_primes[sp];
            slong max_d = (slong) ((p - 2) / 2); /* largest d with p > 2d+1 */

            for (i = 0; i < 20 * flint_test_multiplier(); i++)
            {
                slong n = 1 + n_randint(state, 4);
                slong m = n + n_randint(state, 4);
                slong d = n_randint(state, max_d + 1); /* 0 <= d <= max_d */

                result = core_test_pmintbasis_geometric(m, n, d, p, state);

                if (!result)
                    TEST_FUNCTION_FAIL("small-prime case: p = %wu, m = %wd, n = %wd, d = %wd\n",
                                       p, m, n, d);
            }
        }
    }

    /* residual by blocks of points at the root, see above: m x n, d points,
       primes of the given size */
    {
        const slong shapes[][4] = {
            {30, 16, 1, 1100},
            {30, 32, 1, 1100},
            {50, 32, 2, 1000},
            {60, 32, 2, 400},
            {60, 64, 4, 300},
        };
        for (slong k = 0; k < (slong) (sizeof(shapes) / sizeof(shapes[0])); k++)
        {
            const ulong p = n_randprime(state, shapes[k][0], 1);
            result = block_test_pmintbasis_geometric(shapes[k][1], shapes[k][2], shapes[k][3], p, state);
#if !defined(PML_TUNE_BUILD) && !defined(NMOD_POLY_MAT_EXTRA_TUNE_PARAMS_H)
            if (result != 1)
#else
            /* in make check-tune, and after make tune (tune/params.h), the
               knobs of the rule take other values: only a wrong result is an
               error */
            if (result == 0)
#endif
                TEST_FUNCTION_FAIL("residual by blocks (%s): m = %wd, n = %wd, d = %wd, p = %wu\n",
                                   (result == 0) ? "wrong result" : "the rule does not hold at the root",
                                   shapes[k][1], shapes[k][2], shapes[k][3], p);
        }
    }

    /* repeated points: rho = r^2 of order 20 or 200, below and above the
       block length at the root of 32 x 1 at d = 1100 (about 38), where the
       rule holds with distinct points; the blocks must only be used in the
       latter case (their interpolation needs distinct points). Against
       pmintbasis at the same points. */
    for (slong k = 0; k < 2; k++)
    {
        const slong m = 32, n = 1, d = 1100;
        const slong ord = (k == 0) ? 20 : 200;
        ulong p, r;
        do
            p = 2 * ord * (1 + n_randint(state, UWORD(1) << 30)) + 1;
        while (!n_is_prime(p));
        r = n_powmod2(n_primitive_root_prime(p), (p - 1) / (2 * ord), p);

        nmod_mat_struct * E = flint_malloc(d * sizeof(nmod_mat_struct));
        for (slong i = 0; i < d; i++)
        {
            nmod_mat_init(E + i, m, n, p);
            nmod_mat_rand(E + i, state);
        }
        slong * shift_geo = flint_calloc(m, sizeof(slong));
        slong * shift_gen = flint_calloc(m, sizeof(slong));
        slong * shift0 = flint_calloc(m, sizeof(slong));
        ulong * pts = flint_malloc(d * sizeof(ulong));
        nmod_poly_mat_t intbas_geo, intbas_gen;
        nmod_poly_mat_init(intbas_geo, m, m, p);
        nmod_poly_mat_init(intbas_gen, m, m, p);

        nmod_poly_mat_pmintbasis_geometric(intbas_geo, shift_geo, pts, E, r, d);
        nmod_poly_mat_pmintbasis(intbas_gen, shift_gen, pts, E, d);
        result = nmod_poly_mat_equal(intbas_geo, intbas_gen)
                 && nmod_poly_mat_is_interpolant_basis(intbas_geo, pts, E, d, shift0, ROW_LOWER);
        for (slong i = 0; i < m; i++)
            if (shift_geo[i] != shift_gen[i])
                result = 0;
        if (!result)
            TEST_FUNCTION_FAIL("repeated points: order %wd, p = %wu, r = %wu\n", ord, p, r);

        nmod_poly_mat_clear(intbas_geo);
        nmod_poly_mat_clear(intbas_gen);
        for (slong i = 0; i < d; i++)
            nmod_mat_clear(E + i);
        flint_free(E);
        flint_free(pts);
        flint_free(shift0);
        flint_free(shift_geo);
        flint_free(shift_gen);
    }

    /* matrices without column: no condition, hence the identity, for any
       modulus and any r */
    for (i = 0; i < 10; i++)
    {
        const ulong p = n_randprime(state, 2 + i, 1);
        const slong m = 1 + n_randint(state, 10);
        const slong d = 1 + n_randint(state, 20);
        nmod_mat_struct * E = flint_malloc(d * sizeof(nmod_mat_struct));
        for (slong k = 0; k < d; k++)
            nmod_mat_init(E + k, m, 0, p);
        slong * shift = flint_malloc(m * sizeof(slong));
        for (slong k = 0; k < m; k++)
            shift[k] = k * k;
        nmod_poly_mat_t out;
        nmod_poly_mat_init(out, m, m, p);

        nmod_poly_mat_pmintbasis_geometric(out, shift, NULL, E, i % 2, d);
        result = nmod_poly_mat_is_one(out);
        for (slong k = 0; k < m; k++)
            result = result && (shift[k] == k * k);
        if (!result)
            TEST_FUNCTION_FAIL("no column: m = %wd, d = %wd, p = %wu\n", m, d, p);

        nmod_poly_mat_clear(out);
        flint_free(shift);
        for (slong k = 0; k < d; k++)
            nmod_mat_clear(E + k);
        flint_free(E);
    }

    TEST_FUNCTION_END(state);
}
