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
#include <flint/fmpz_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_forms.h"

/* degree of row i of mat (of column i if col is nonzero), written naively;
 * for a zero row, min(shift) - 1; the result is min(shift) if this row is zero
 * and zero_is_min is nonzero */
static slong _dstest_degree(const nmod_poly_mat_t mat, slong i, const slong * shift, int col, int zero_is_min)
{
    const slong len = col ? mat->r : mat->c;
    slong min = 0, deg = 0;
    int zero = 1;
    for (slong j = 0; j < len; j++)
    {
        const slong s = (shift == NULL) ? 0 : shift[j];
        const slong d = nmod_poly_degree(col ? nmod_poly_mat_entry(mat, j, i) : nmod_poly_mat_entry(mat, i, j));
        if (j == 0 || s < min)
            min = s;
        if (d >= 0 && (zero || d + s > deg))
        {
            deg = d + s;
            zero = 0;
        }
    }
    return zero ? (zero_is_min ? min : min - 1) : deg;
}

/* row and column degrees, compared with a naive computation; their sums;
 * degree matrix */
TEST_FUNCTION_START(nmod_poly_mat_degree_sum, state)
{
    for (slong iter = 0; iter < 2000 * flint_test_multiplier(); iter++)
    {
        const ulong prime = n_randprime(state, 2 + n_randint(state, 63), 1);
        const slong r = n_randint(state, 7);
        const slong c = n_randint(state, 7);
        const slong len = n_randint(state, 6);

        nmod_poly_mat_t mat;
        nmod_poly_mat_init(mat, r, c, prime);
        /* sparse: some zero entries, rows and columns */
        nmod_poly_mat_randtest_sparse(mat, state, len, 0.3);

        /* shifts: NULL or random, for rows (length c) and columns (length r) */
        const int null_shift = n_randint(state, 2);
        slong * rshift = flint_malloc((c + 1) * sizeof(slong));
        slong * cshift = flint_malloc((r + 1) * sizeof(slong));
        for (slong j = 0; j < c; j++)
            rshift[j] = (slong) n_randint(state, 11) - 5;
        for (slong i = 0; i < r; i++)
            cshift[i] = (slong) n_randint(state, 11) - 5;

        slong * degs = flint_malloc((FLINT_MAX(r, c) + 1) * sizeof(slong));
        slong sum, ref;

        for (int col = 0; col < 2; col++)
        {
            const slong nb = col ? c : r;
            const slong * shift = null_shift ? NULL : (col ? cshift : rshift);
            ulong nz = 0, nz1, nz2, nz3;

            nz1 = col ? nmod_poly_mat_column_degree(degs, mat, shift) : nmod_poly_mat_row_degree(degs, mat, shift);
            for (slong i = 0; i < nb; i++)
            {
                if (degs[i] != _dstest_degree(mat, i, shift, col, 0))
                    TEST_FUNCTION_FAIL("%s degree: r = %wd, c = %wd\n", col ? "column" : "row", r, c);
                nz += (_dstest_degree(mat, i, shift, col, 0) == _dstest_degree(mat, i, shift, col, 1));
            }

            nz2 = col ? nmod_poly_mat_column_degree_zero(degs, mat, shift) : nmod_poly_mat_row_degree_zero(degs, mat, shift);
            ref = 0;
            for (slong i = 0; i < nb; i++)
            {
                if (degs[i] != _dstest_degree(mat, i, shift, col, 1))
                    TEST_FUNCTION_FAIL("%s degree_zero: r = %wd, c = %wd\n", col ? "column" : "row", r, c);
                ref += degs[i];
            }

            nz3 = col ? nmod_poly_mat_column_degree_sum(&sum, mat, shift) : nmod_poly_mat_row_degree_sum(&sum, mat, shift);
            if (nz1 != nz || nz2 != nz || nz3 != nz || sum != ref)
                TEST_FUNCTION_FAIL("%s degree_sum: r = %wd, c = %wd, sum = %wd, expected %wd\n",
                                   col ? "column" : "row", r, c, sum, ref);

            /* degree matrix; its entries do not fit in a small fmpz when
             * this large integer is added to the shift */
            const slong large = n_randint(state, 2) ? 0 : (WORD_MAX / 4) * 3;
            slong * lshift = flint_malloc((FLINT_MAX(r, c) + 1) * sizeof(slong));
            for (slong j = 0; j < (col ? r : c); j++)
                lshift[j] = (col ? cshift : rshift)[j] + large;
            fmpz_mat_t dmat;
            fmpz_mat_init(dmat, r, c);
            for (int k = 0; k < 2; k++)
            {
                if (k == 0)
                    nmod_poly_mat_degree_matrix_shifted(dmat, mat, lshift, col ? COL_LOWER : ROW_LOWER);
                else
                    nmod_poly_mat_degree_matrix(dmat, mat);
                for (slong i = 0; i < r; i++)
                    for (slong j = 0; j < c; j++)
                        if (!fmpz_equal_si(fmpz_mat_entry(dmat, i, j),
                                           nmod_poly_degree(nmod_poly_mat_entry(mat, i, j))
                                           + (k == 0 ? lshift[col ? i : j] : 0)))
                            TEST_FUNCTION_FAIL("degree matrix: r = %wd, c = %wd, large = %wd\n", r, c, large);
            }
            fmpz_mat_clear(dmat);
            flint_free(lshift);
        }

        flint_free(degs);
        flint_free(rshift);
        flint_free(cshift);
        nmod_poly_mat_clear(mat);
    }

    TEST_FUNCTION_END(state);
}
