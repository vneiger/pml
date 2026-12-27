/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/test_helpers.h>

#include "nmod_poly_mat_approximant.h"
#include "nmod_poly_mat_io.h"
#include "nmod_poly_mat_extra/impl.h"  /* for _nmod_poly_mat_pmbasis */

#include "testing_collection.h"
#include "window_test_utils.h"

#define _TEST_VERBOSE_ 0

// test one given input for pmbasis; the outputs are windows of larger matrices
// for odd orders
int core_test_pmbasis(nmod_poly_mat_t mat, slong order, slong * shift)
{
    int res = 1;

    const slong rdim = mat->r;
    const int border = order % 2;
    nmod_poly_mat_t appbas, whole;

    slong cshift[rdim];
    for (slong i = 0; i < rdim; i++)
        cshift[i] = shift[i];

    _window_test_init(appbas, whole, rdim, rdim, mat->modulus, border);
    nmod_poly_mat_pmbasis(appbas, cshift, mat, order);

    // testing correctness of nmod_poly_mat_pmbasis
    if (!_window_test_unchanged(appbas, whole)
        || !nmod_poly_mat_is_approximant_basis(appbas, mat, order, shift, ROW_LOWER))
    {
        res = 0;
        if (0)  /* kept in case for debug */
        {
            printf("nmod_poly_mat_pmbasis output is not a minimal approximant basis\n");
            printf("Input matrix:\n");
            nmod_poly_mat_print_pretty(mat, "X");
            printf("Output matrix:\n");
            nmod_poly_mat_print(appbas,"X");
            printf("Residual matrix:\n");
            nmod_poly_mat_t res;
            nmod_poly_mat_init(res, appbas->r, mat->c, mat->modulus);
            nmod_poly_mat_mul(res, appbas, mat);
            nmod_poly_mat_print_pretty(res,"X");
            printf("Degree matrix:\n");
            nmod_poly_mat_degree_matrix_print_pretty(appbas);
            printf("Input shift:\t");
            flint_printf("%{slong*}\n", shift, rdim);
            printf("Output shift:\t");
            flint_printf("%{slong*}\n", cshift, rdim);
            printf("\n");
            return 0;
        }
    }

    /* the recursion with a small threshold: without Krylov leaf, the same
       output as mbasis (the same row operations); with the Krylov leaf, an
       approximant basis with the same shifted row degree */
    if (res && order > 0)
    {
        const slong thres = 4 + order % 13;
        slong sh_m[rdim], sh_r[rdim];
        nmod_poly_mat_t app_m, app_r, whole_m, whole_r;
        _window_test_init(app_m, whole_m, rdim, rdim, mat->modulus, border);
        _window_test_init(app_r, whole_r, rdim, rdim, mat->modulus, border);
        for (slong i = 0; i < rdim; i++)
            sh_m[i] = sh_r[i] = shift[i];
        nmod_poly_mat_mbasis(app_m, sh_m, mat, order);
        _nmod_poly_mat_pmbasis(app_r, sh_r, mat, order, 0.0, thres);
        if (!nmod_poly_mat_equal(app_m, app_r))
            res = 0;
        for (slong i = 0; i < rdim; i++)
        {
            if (sh_r[i] != sh_m[i] || cshift[i] != sh_m[i])
                res = 0;
            sh_r[i] = shift[i];
        }
        _nmod_poly_mat_pmbasis(app_r, sh_r, mat, order, NMOD_POLY_MAT_PMBASIS_KRYLOV_CUTOFF, thres);
        for (slong i = 0; i < rdim; i++)
            if (sh_r[i] != sh_m[i])
                res = 0;
        if (res && !nmod_poly_mat_is_approximant_basis(app_r, mat, order, shift, ROW_LOWER))
            res = 0;
        if (!_window_test_unchanged(app_m, whole_m) || !_window_test_unchanged(app_r, whole_r))
            res = 0;
        nmod_poly_mat_clear(whole_m);
        nmod_poly_mat_clear(whole_r);
    }

    nmod_poly_mat_clear(whole);

    return res;
}

/** Test with specified parameters, uniform shift */
int one_test_pmbasis(slong prime, slong rdim, slong cdim, slong order, slong len, flint_rand_t state)
{
    int res;

    // random matrix, sometimes a window of a larger one
    nmod_poly_mat_t mat, whole;
    _window_test_init(mat, whole, rdim, cdim, prime, order % 3 == 0);
    nmod_poly_mat_randtest(mat, state, len);

    slong * shift = flint_malloc(rdim * sizeof(slong));

    _test_collection_shift_uniform(shift, rdim);
    res = core_test_pmbasis(mat, order, shift);

    _test_collection_shift_increasing(shift, rdim);
    res = res && core_test_pmbasis(mat, order, shift);

    _test_collection_shift_decreasing(shift, rdim);
    res = res && core_test_pmbasis(mat, order, shift);

    _test_collection_shift_shuffle(shift, rdim, state);
    res = res && core_test_pmbasis(mat, order, shift);

    _test_collection_shift_hermite(shift, rdim, order);
    res = res && core_test_pmbasis(mat, order, shift);

    _test_collection_shift_rhermite(shift, rdim, order);
    res = res && core_test_pmbasis(mat, order, shift);

    _test_collection_shift_plateau(shift, rdim, order);
    res = res && core_test_pmbasis(mat, order, shift);

    _test_collection_shift_rplateau(shift, rdim, order);
    res = res && core_test_pmbasis(mat, order, shift);

    nmod_poly_mat_clear(whole);
    flint_free(shift);

    return res;
}

/** Test against the whole testing collection */
int collection_test_pmbasis(slong iter, flint_rand_t state)
{
    // input matrix for approximation
    nmod_poly_mat_t mat;

    // input shift
    slong * shift;

    long total_nb_tests =
            iter  /* number of iterations */
            * 56  /* number of mats (currently 7) x number of shifts (currently 8) */
            * _test_collection_nb_primes
            * _test_collection_nb_dims
            * _test_collection_nb_dims
            * _test_collection_nb_degs;
    flint_printf("Launching testing collection (%ld cases)\n", total_nb_tests);

    for (slong i_primes = 0; i_primes < _test_collection_nb_primes; i_primes++)
        for (slong i_rdims = 0; i_rdims < _test_collection_nb_dims; i_rdims++)
            for (slong i_cdims = 0; i_cdims < _test_collection_nb_dims; i_cdims++)
                for (slong i_degs = 0; i_degs < _test_collection_nb_degs; i_degs++)
                    for (slong it = 0; it < iter; it++)
                    {
                        const long prime = _test_collection_primes[i_primes];
                        const long rdim = _test_collection_rdims[i_rdims];
                        const long cdim = _test_collection_cdims[i_cdims];
                        const long order = _test_collection_degs[i_degs];
                        if (_TEST_VERBOSE_)
                            flint_printf("prime %ld, rdim %ld, cdim %ld, order %ld.\n", prime, rdim, cdim, order);

                        shift = (slong *) flint_malloc(rdim * sizeof(slong));
                        nmod_poly_mat_init(mat, rdim, cdim, prime);

                        /* uniform shift */
                        /* matrix: zero | uniform | rdeg | cdeg | test | sparse | rkdef */
                        _test_collection_shift_uniform(shift, rdim);
                        _test_collection_mat_zero(mat);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "uniform", "zero"); return 0; }

                        _test_collection_shift_uniform(shift, rdim);
                        _test_collection_mat_uniform(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "uniform", "uniform"); return 0; }

                        _test_collection_shift_uniform(shift, rdim);
                        _test_collection_mat_unbalanced_rdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "uniform", "unbalanced rdeg"); return 0; }

                        _test_collection_shift_uniform(shift, rdim);
                        _test_collection_mat_unbalanced_cdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "uniform", "unbalanced cdeg"); return 0; }

                        _test_collection_shift_uniform(shift, rdim);
                        _test_collection_mat_test(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "uniform", "test"); return 0; }

                        _test_collection_shift_uniform(shift, rdim);
                        _test_collection_mat_sparse(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "uniform", "sparse"); return 0; }

                        _test_collection_shift_uniform(shift, rdim);
                        _test_collection_mat_rkdef(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "uniform", "rkdef"); return 0; }

                        /* increasing shift */
                        /* matrix: zero | uniform | rdeg | cdeg | test | sparse | rkdef */
                        _test_collection_shift_increasing(shift, rdim);
                        _test_collection_mat_zero(mat);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "increasing", "zero"); return 0; }

                        _test_collection_shift_increasing(shift, rdim);
                        _test_collection_mat_uniform(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "increasing", "uniform"); return 0; }

                        _test_collection_shift_increasing(shift, rdim);
                        _test_collection_mat_unbalanced_rdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "increasing", "unbalanced rdeg"); return 0; }

                        _test_collection_shift_increasing(shift, rdim);
                        _test_collection_mat_unbalanced_cdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "increasing", "unbalanced cdeg"); return 0; }

                        _test_collection_shift_increasing(shift, rdim);
                        _test_collection_mat_test(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "increasing", "test"); return 0; }

                        _test_collection_shift_increasing(shift, rdim);
                        _test_collection_mat_sparse(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "increasing", "sparse"); return 0; }

                        _test_collection_shift_increasing(shift, rdim);
                        _test_collection_mat_rkdef(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "increasing", "rkdef"); return 0; }

                        /* decreasing shift */
                        /* matrix: zero | uniform | rdeg | cdeg | test | sparse | rkdef */
                        _test_collection_shift_decreasing(shift, rdim);
                        _test_collection_mat_zero(mat);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "decreasing", "zero"); return 0; }

                        _test_collection_shift_decreasing(shift, rdim);
                        _test_collection_mat_uniform(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "decreasing", "uniform"); return 0; }

                        _test_collection_shift_decreasing(shift, rdim);
                        _test_collection_mat_unbalanced_rdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "decreasing", "unbalanced rdeg"); return 0; }

                        _test_collection_shift_decreasing(shift, rdim);
                        _test_collection_mat_unbalanced_cdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "decreasing", "unbalanced cdeg"); return 0; }

                        _test_collection_shift_decreasing(shift, rdim);
                        _test_collection_mat_test(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "decreasing", "test"); return 0; }

                        _test_collection_shift_decreasing(shift, rdim);
                        _test_collection_mat_sparse(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "decreasing", "sparse"); return 0; }

                        _test_collection_shift_decreasing(shift, rdim);
                        _test_collection_mat_rkdef(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "decreasing", "rkdef"); return 0; }

                        /* shuffled shift */
                        /* matrix: zero | uniform | rdeg | cdeg | test | sparse | rkdef */
                        _test_collection_shift_shuffle(shift, rdim, state);
                        _test_collection_mat_zero(mat);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "shuffle", "zero"); return 0; }

                        _test_collection_shift_shuffle(shift, rdim, state);
                        _test_collection_mat_uniform(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "shuffle", "uniform"); return 0; }

                        _test_collection_shift_shuffle(shift, rdim, state);
                        _test_collection_mat_unbalanced_rdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "shuffle", "unbalanced rdeg"); return 0; }

                        _test_collection_shift_shuffle(shift, rdim, state);
                        _test_collection_mat_unbalanced_cdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "shuffle", "unbalanced cdeg"); return 0; }

                        _test_collection_shift_shuffle(shift, rdim, state);
                        _test_collection_mat_test(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "shuffle", "test"); return 0; }

                        _test_collection_shift_shuffle(shift, rdim, state);
                        _test_collection_mat_sparse(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "shuffle", "sparse"); return 0; }

                        _test_collection_shift_shuffle(shift, rdim, state);
                        _test_collection_mat_rkdef(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "shuffle", "rkdef"); return 0; }

                        /* HNF shift */
                        /* matrix: zero | uniform | rdeg | cdeg | test | sparse | rkdef */
                        _test_collection_shift_hermite(shift, rdim, order);
                        _test_collection_mat_zero(mat);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "hermite", "zero"); return 0; }

                        _test_collection_shift_hermite(shift, rdim, order);
                        _test_collection_mat_uniform(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "hermite", "uniform"); return 0; }

                        _test_collection_shift_hermite(shift, rdim, order);
                        _test_collection_mat_unbalanced_rdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "hermite", "unbalanced rdeg"); return 0; }

                        _test_collection_shift_hermite(shift, rdim, order);
                        _test_collection_mat_unbalanced_cdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "hermite", "unbalanced cdeg"); return 0; }

                        _test_collection_shift_hermite(shift, rdim, order);
                        _test_collection_mat_test(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "hermite", "test"); return 0; }

                        _test_collection_shift_hermite(shift, rdim, order);
                        _test_collection_mat_sparse(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "hermite", "sparse"); return 0; }

                        _test_collection_shift_hermite(shift, rdim, order);
                        _test_collection_mat_rkdef(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "hermite", "rkdef"); return 0; }

                        /* HNF shift, bis */
                        /* matrix: zero | uniform | rdeg | cdeg | test | sparse | rkdef */
                        _test_collection_shift_rhermite(shift, rdim, order);
                        _test_collection_mat_zero(mat);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rhermite", "zero"); return 0; }

                        _test_collection_shift_rhermite(shift, rdim, order);
                        _test_collection_mat_uniform(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rhermite", "uniform"); return 0; }

                        _test_collection_shift_rhermite(shift, rdim, order);
                        _test_collection_mat_unbalanced_rdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rhermite", "unbalanced rdeg"); return 0; }

                        _test_collection_shift_rhermite(shift, rdim, order);
                        _test_collection_mat_unbalanced_cdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rhermite", "unbalanced cdeg"); return 0; }

                        _test_collection_shift_rhermite(shift, rdim, order);
                        _test_collection_mat_test(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rhermite", "test"); return 0; }

                        _test_collection_shift_rhermite(shift, rdim, order);
                        _test_collection_mat_sparse(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rhermite", "sparse"); return 0; }

                        _test_collection_shift_rhermite(shift, rdim, order);
                        _test_collection_mat_rkdef(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rhermite", "rkdef"); return 0; }

                        /* plateau shift */
                        /* matrix: zero | uniform | rdeg | cdeg | test | sparse | rkdef */
                        _test_collection_shift_plateau(shift, rdim, order);
                        _test_collection_mat_zero(mat);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "plateau", "zero"); return 0; }

                        _test_collection_shift_plateau(shift, rdim, order);
                        _test_collection_mat_uniform(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "plateau", "uniform"); return 0; }

                        _test_collection_shift_plateau(shift, rdim, order);
                        _test_collection_mat_unbalanced_rdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "plateau", "unbalanced rdeg"); return 0; }

                        _test_collection_shift_plateau(shift, rdim, order);
                        _test_collection_mat_unbalanced_cdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "plateau", "unbalanced cdeg"); return 0; }

                        _test_collection_shift_plateau(shift, rdim, order);
                        _test_collection_mat_test(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "plateau", "test"); return 0; }

                        _test_collection_shift_plateau(shift, rdim, order);
                        _test_collection_mat_sparse(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "plateau", "sparse"); return 0; }

                        _test_collection_shift_plateau(shift, rdim, order);
                        _test_collection_mat_rkdef(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "plateau", "rkdef"); return 0; }

                        /* plateau shift, bis */
                        /* matrix: zero | uniform | rdeg | cdeg | test | sparse | rkdef */
                        _test_collection_shift_rplateau(shift, rdim, order);
                        _test_collection_mat_zero(mat);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rplateau", "zero"); return 0; }

                        _test_collection_shift_rplateau(shift, rdim, order);
                        _test_collection_mat_uniform(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rplateau", "uniform"); return 0; }

                        _test_collection_shift_rplateau(shift, rdim, order);
                        _test_collection_mat_unbalanced_rdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rplateau", "unbalanced rdeg"); return 0; }

                        _test_collection_shift_rplateau(shift, rdim, order);
                        _test_collection_mat_unbalanced_cdeg(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rplateau", "unbalanced cdeg"); return 0; }

                        _test_collection_shift_rplateau(shift, rdim, order);
                        _test_collection_mat_test(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rplateau", "test"); return 0; }

                        _test_collection_shift_rplateau(shift, rdim, order);
                        _test_collection_mat_sparse(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rplateau", "sparse"); return 0; }

                        _test_collection_shift_rplateau(shift, rdim, order);
                        _test_collection_mat_rkdef(mat, order, state);
                        if (! core_test_pmbasis(mat, order, shift))
                        { flint_printf("failed %s -- %s,\n...exiting\n", "rplateau", "rkdef"); return 0; }

                        nmod_poly_mat_clear(mat);
                        flint_free(shift);
                    }

    flint_printf("--> Successful\n");
    return 1;
}

TEST_FUNCTION_START(nmod_poly_mat_pmbasis, state)
{
    int i, result;

    /* NOTE activate this for long test */
    if (0)
    {
        for (i = 0; i < flint_test_multiplier(); i++)
        {
            {
                result = collection_test_pmbasis(1, state);

                if (!result)
                    TEST_FUNCTION_FAIL("Failed pmbasis on testing collection\n");
            }
        }
    }
    else
    {
        for (i = 0; i < 100 * flint_test_multiplier(); i++)
        {
            ulong nbits = 2 + n_randint(state, 63);
            ulong rdim = 1 + n_randint(state, 10);
            ulong cdim = 1 + n_randint(state, 10);
            ulong order = n_randint(state, 150);
            ulong len = n_randint(state, 150);

            /* every other input: few columns compared to the number of rows,
             * so that the Krylov leaf is used, at the top of the recursion
             * or below (n < m and n order <= c m / n^(1/3)) */
            if (i % 2)
            {
                rdim = 4 + n_randint(state, 21);
                cdim = 1 + n_randint(state, FLINT_MAX(1, rdim / 4));
                order = n_randint(state, 400);
                len = n_randint(state, 400);
            }

            slong prime = n_randprime(state, nbits, 1);

            result = one_test_pmbasis(prime, rdim, cdim, order, len, state);

            if (!result)
                TEST_FUNCTION_FAIL("prime = %wu, rdim = %wu, cdim = %wu, order = %wu, len = %wu\n",
                                   prime, rdim, cdim, order, len);
        }
    }

    TEST_FUNCTION_END(state);
}

#undef _TEST_VERBOSE_
