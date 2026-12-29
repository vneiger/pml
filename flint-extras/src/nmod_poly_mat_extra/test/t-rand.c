/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/nmod_poly_mat.h>
#include <flint/test_helpers.h>

#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_utils.h"
#include "nmod_poly_mat_io.h"
#include "sagemath_extra.h"

/* checks the lengths of the entries of mat against the bounds: rlen[i], or
 * clen[j], or lenmat[i,j] (the two others being NULL); for a large prime, the
 * bounds are reached, up to negligible probability */
static int _randtest_check_lengths(const nmod_poly_mat_t mat, const slong * rlen,
                                   const slong * clen, const fmpz_mat_struct * lenmat)
{
    for (slong i = 0; i < mat->r; i++)
        for (slong j = 0; j < mat->c; j++)
        {
            const slong len = nmod_poly_length(nmod_poly_mat_entry(mat, i, j));
            const slong bound = rlen ? rlen[i] : clen ? clen[j]
                                : fmpz_get_si(fmpz_mat_entry(lenmat, i, j));
            if (len > bound || (FLINT_BIT_COUNT(mat->modulus) > 55 && len < bound))
                return 0;
        }
    return 1;
}

/* checks that mat is in shift-Popov form, with the given pivot profile (pivind
 * NULL: 0, 1, 2, ...) */
static int _randtest_check_popov(const nmod_poly_mat_t mat, const slong * pivind,
                                 const slong * pivdeg, const slong * shift, orientation_t orient)
{
    if (!nmod_poly_mat_is_popov(mat, shift, orient))
        return 0;

    const slong dim = (orient == ROW_LOWER) ? mat->r : mat->c;
    slong * ind = flint_malloc(2 * dim * sizeof(slong));
    slong * deg = ind + dim;
    int res = 1;
    nmod_poly_mat_pivot_profile(ind, deg, mat, shift, orient);
    for (slong k = 0; k < dim; k++)
        if (ind[k] != pivind[k] || deg[k] != pivdeg[k])
            res = 0;
    flint_free(ind);
    return res;
}

/* the pivot indices used for pivind == NULL, from their definition: j is one
 * of them if fewer than dim indices have a larger shift, or the same shift and
 * a larger index */
static void _randtest_generic_pivind(slong * ind, slong dim, const slong * shift, slong sdim)
{
    slong k = 0;
    for (slong j = 0; j < sdim; j++)
    {
        slong count = 0;
        for (slong i = 0; i < sdim; i++)
            count += (shift[i] > shift[j] || (shift[i] == shift[j] && i > j));
        if (count < dim)
            ind[k++] = j;
    }
}

int check_rand_form(slong field_prime, slong iterations, flint_rand_t state, slong nrows, slong ncols, slong len)
{
    nmod_poly_mat_t mat;
    nmod_poly_mat_init(mat, nrows, ncols, field_prime);

    slong * rdeg = flint_malloc(nrows * sizeof(slong));
    slong * cdeg = flint_malloc(ncols * sizeof(slong));
    for (slong i = 0; i < nrows; i++)
        rdeg[i] = n_randint(state, 100);
    for (slong i = 0; i < ncols; i++)
        cdeg[i] = n_randint(state, 100);

    slong * urshift = flint_calloc(ncols, sizeof(slong));
    slong * ucshift = flint_calloc(nrows, sizeof(slong));
    slong * rshift = flint_malloc(ncols * sizeof(slong));
    slong * cshift = flint_malloc(nrows * sizeof(slong));
    for (slong i = 0; i < ncols; i++)
        rshift[i] = (slong)n_randint(state, 100) - 50;
    for (slong i = 0; i < nrows; i++)
        cshift[i] = (slong)n_randint(state, 100) - 50;

    slong * rpivind = flint_malloc(nrows * sizeof(slong));
    slong * rpivdeg = flint_malloc(nrows * sizeof(slong));
    slong * cpivind = flint_malloc(ncols * sizeof(slong));
    slong * cpivdeg = flint_malloc(ncols * sizeof(slong));
    slong * gpivind = flint_malloc(FLINT_MIN(nrows, ncols) * sizeof(slong));
    for (slong i = 0; i < nrows/2; i++)
    {
        rpivind[i] = i;
        rpivdeg[i] = n_randint(state, 100);
    }
    for (slong i = nrows/2; i < nrows; i++)
    {
        rpivind[i] = ncols-nrows+i;
        rpivdeg[i] = n_randint(state, 100);
    }
    for (slong i = 0; i < ncols/2; i++)
    {
        cpivind[i] = i;
        cpivdeg[i] = n_randint(state, 100);
    }
    for (slong i = ncols/2; i < ncols; i++)
    {
        cpivind[i] = nrows-ncols+i;
        cpivdeg[i] = n_randint(state, 100);
    }

    fmpz_mat_t dmat;
    fmpz_mat_init(dmat, nrows, ncols);
    for (slong i = 0; i < nrows; i++)
        for (slong j = 0; j < ncols; j++)
            fmpz_randtest_unsigned(fmpz_mat_entry(dmat,i,j), state, 5);

    int verbose = 0;
    if (verbose)
    {
        flint_printf("nrows\tncols\tlen\n");
        flint_printf("%ld\t%ld\t%ld\n", nrows, ncols, len);
        flint_printf("rdeg:\n");
        slongvec_print_sagemath(rdeg, nrows);
        flint_printf("cdeg:\n");
        slongvec_print_sagemath(cdeg, ncols);
        flint_printf("dmat:\n");
        fmpz_mat_print_pretty(dmat);
        flint_printf("\nrshift:\n");
        slongvec_print_sagemath(rshift, ncols);
        flint_printf("cshift:\n");
        slongvec_print_sagemath(cshift, nrows);
        flint_printf("rpivind\n");
        slongvec_print_sagemath(rpivind, nrows);
        flint_printf("rpivdeg\n");
        slongvec_print_sagemath(rpivdeg, nrows);
        flint_printf("cpivind\n");
        slongvec_print_sagemath(cpivind, ncols);
        flint_printf("cpivdeg\n");
        slongvec_print_sagemath(cpivdeg, ncols);
        printf("\n");
    }

    for (slong k = 0; k < iterations; ++k)
    {
        if (verbose) flint_printf("\n(Showing degree matrices)\n");

        // random uniform
        if (verbose) flint_printf("\nUniformly random matrix, with prescribed degree:\n");
        nmod_poly_mat_rand(mat, state, len);
        //nmod_poly_mat_print_pretty(mat, "x");
        if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

        // random uniform, rdeg
        if (verbose) flint_printf("\nUniformly random matrix, with prescribed row degree:\n");
        nmod_poly_mat_rand_row_degree(mat, state, rdeg);
        if (!_randtest_check_lengths(mat, rdeg, NULL, NULL))
            return 1;
        //nmod_poly_mat_print_pretty(mat, "x");
        if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

        // random uniform, cdeg
        if (verbose) flint_printf("\nUniformly random matrix, with prescribed column degree:\n");
        nmod_poly_mat_rand_column_degree(mat, state, cdeg);
        if (!_randtest_check_lengths(mat, NULL, cdeg, NULL))
            return 1;
        //nmod_poly_mat_print_pretty(mat, "x");
        if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

        // random uniform, dmat
        if (verbose) flint_printf("\nUniformly random matrix, with prescribed degree matrix:\n");
        nmod_poly_mat_rand_degree_matrix(mat, state, dmat);
        if (!_randtest_check_lengths(mat, NULL, NULL, dmat))
            return 1;
        //nmod_poly_mat_print_pretty(mat, "x");
        if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

        // random Popov, row-wise
        if (nrows <= ncols)
        {
            if (verbose) flint_printf("\nUniformly random matrix, row-wise 0-Popov:\n");
            _nmod_poly_mat_rand_popov_row_lower(mat, state, rpivind, rpivdeg, urshift);
            //nmod_poly_mat_print_pretty(mat, "x");
            if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

            if (!_randtest_check_popov(mat, rpivind, rpivdeg, urshift, ROW_LOWER))
                return 1;

            if (verbose) flint_printf("\nUniformly random matrix, row-wise 0-Popov, with general interface:\n");
            nmod_poly_mat_rand_popov(mat, state, rpivind, rpivdeg, NULL, ROW_LOWER);
            //nmod_poly_mat_print_pretty(mat, "x");
            if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

            if (!_randtest_check_popov(mat, rpivind, rpivdeg, NULL, ROW_LOWER))
                return 1;

            if (verbose) flint_printf("\nUniformly random matrix, row-wise shifted-Popov:\n");
            _nmod_poly_mat_rand_popov_row_lower(mat, state, rpivind, rpivdeg, rshift);
            //nmod_poly_mat_print_pretty(mat, "x");
            if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

            if (!_randtest_check_popov(mat, rpivind, rpivdeg, rshift, ROW_LOWER))
                return 1;

            if (verbose) flint_printf("\nUniformly random matrix, row-wise shifted-Popov, with general interface:\n");
            nmod_poly_mat_rand_popov(mat, state, rpivind, rpivdeg, rshift, ROW_LOWER);
            //nmod_poly_mat_print_pretty(mat, "x");
            if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

            if (!_randtest_check_popov(mat, rpivind, rpivdeg, rshift, ROW_LOWER))
                return 1;
        }

        // random Popov, column-wise
        if (ncols <= nrows)
        {
            if (verbose) flint_printf("\nUniformly random matrix, column-wise 0-Popov:\n");
            _nmod_poly_mat_rand_popov_col_upper(mat, state, cpivind, cpivdeg, ucshift);
            //nmod_poly_mat_print_pretty(mat, "x");
            if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

            if (!_randtest_check_popov(mat, cpivind, cpivdeg, ucshift, COL_UPPER))
                return 1;

            if (verbose) flint_printf("\nUniformly random matrix, column-wise 0-Popov, with general interface:\n");
            nmod_poly_mat_rand_popov(mat, state, cpivind, cpivdeg, NULL, COL_UPPER);
            //nmod_poly_mat_print_pretty(mat, "x");
            if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

            if (!_randtest_check_popov(mat, cpivind, cpivdeg, NULL, COL_UPPER))
                return 1;

            if (verbose) flint_printf("\nUniformly random matrix, column-wise shifted-Popov:\n");
            _nmod_poly_mat_rand_popov_col_upper(mat, state, cpivind, cpivdeg, cshift);
            //nmod_poly_mat_print_pretty(mat, "x");
            if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

            if (!_randtest_check_popov(mat, cpivind, cpivdeg, cshift, COL_UPPER))
                return 1;

            if (verbose) flint_printf("\nUniformly random matrix, column-wise shifted-Popov, with general interface:\n");
            nmod_poly_mat_rand_popov(mat, state, cpivind, cpivdeg, cshift, COL_UPPER);
            //nmod_poly_mat_print_pretty(mat, "x");
            if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

            if (!_randtest_check_popov(mat, cpivind, cpivdeg, cshift, COL_UPPER))
                return 1;
        }

        // general interface with pivind == NULL (generic pivot indices)
        if (nrows <= ncols)
        {
            if (verbose) flint_printf("\nUniformly random matrix, row-wise 0-Popov, generic pivots:\n");
            nmod_poly_mat_rand_popov(mat, state, NULL, rpivdeg, NULL, ROW_LOWER);
            //nmod_poly_mat_print_pretty(mat, "x");
            if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

            _randtest_generic_pivind(gpivind, nrows, urshift, ncols);
            if (!_randtest_check_popov(mat, gpivind, rpivdeg, NULL, ROW_LOWER))
                return 1;

            if (verbose) flint_printf("\nUniformly random matrix, row-wise shifted-Popov, generic pivots:\n");
            nmod_poly_mat_rand_popov(mat, state, NULL, rpivdeg, rshift, ROW_LOWER);
            //nmod_poly_mat_print_pretty(mat, "x");
            if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

            _randtest_generic_pivind(gpivind, nrows, rshift, ncols);
            if (!_randtest_check_popov(mat, gpivind, rpivdeg, rshift, ROW_LOWER))
                return 1;
        }

        if (ncols <= nrows)
        {
            if (verbose) flint_printf("\nUniformly random matrix, column-wise 0-Popov, generic pivots:\n");
            nmod_poly_mat_rand_popov(mat, state, NULL, cpivdeg, NULL, COL_UPPER);
            //nmod_poly_mat_print_pretty(mat, "x");
            if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

            _randtest_generic_pivind(gpivind, ncols, ucshift, nrows);
            if (!_randtest_check_popov(mat, gpivind, cpivdeg, NULL, COL_UPPER))
                return 1;

            if (verbose) flint_printf("\nUniformly random matrix, column-wise shifted-Popov, generic pivots:\n");
            nmod_poly_mat_rand_popov(mat, state, NULL, cpivdeg, cshift, COL_UPPER);
            //nmod_poly_mat_print_pretty(mat, "x");
            if (verbose) nmod_poly_mat_degree_matrix_print_pretty(mat);

            _randtest_generic_pivind(gpivind, ncols, cshift, nrows);
            if (!_randtest_check_popov(mat, gpivind, cpivdeg, cshift, COL_UPPER))
                return 1;
        }
    }
    nmod_poly_mat_clear(mat);
    fmpz_mat_clear(dmat);
    flint_free(rdeg);
    flint_free(cdeg);
    flint_free(rpivind);
    flint_free(rpivdeg);
    flint_free(cpivind);
    flint_free(cpivdeg);
    flint_free(gpivind);
    flint_free(urshift);
    flint_free(ucshift);
    flint_free(rshift);
    flint_free(cshift);
    return 0;
}

TEST_FUNCTION_START(nmod_poly_mat_rand, state)
{
    int i, result;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        ulong bits = 2 + n_randint(state, 63);
        ulong nrows = 1 + n_randint(state, 30);
        ulong ncols = 1 + n_randint(state, 30);
        ulong len = 1 + n_randint(state, 100);
        ulong prime = n_randprime(state, bits, 1);

        result = check_rand_form(prime, 10, state, nrows, ncols, len);

        if (result)
            TEST_FUNCTION_FAIL("m = %wu, n = %wu, prime = %wu\n", nrows, ncols, prime);
    }

    TEST_FUNCTION_END(state);
}
