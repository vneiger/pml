/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/fmpz_mat.h>
#include <flint/fmpz_vec.h>
#include <flint/nmod_poly.h>
#include "nmod_poly_extra.h"
#include "nmod_poly_mat_utils.h"
#include "nmod_poly_mat_forms.h"

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* RANDOM - UNIFORM, DENSE                                    */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

void nmod_poly_mat_rand_row_degree(nmod_poly_mat_t mat,
                                   flint_rand_t state,
                                   const slong * rlen)
{
    for (slong i = 0; i < mat->r; i++)
        for (slong j = 0; j < mat->c; j++)
            nmod_poly_rand(nmod_poly_mat_entry(mat, i, j), state, rlen[i]);
}

void nmod_poly_mat_rand_column_degree(nmod_poly_mat_t mat,
                                      flint_rand_t state,
                                      const slong * clen)
{
    for (slong i = 0; i < mat->r; i++)
        for (slong j = 0; j < mat->c; j++)
            nmod_poly_rand(nmod_poly_mat_entry(mat, i, j), state, clen[j]);
}

void nmod_poly_mat_rand_degree_matrix(nmod_poly_mat_t mat,
                                      flint_rand_t state,
                                      const fmpz_mat_t lenmat)
{
    for (slong i = 0; i < mat->r; i++)
        for (slong j = 0; j < mat->c; j++)
            nmod_poly_rand(nmod_poly_mat_entry(mat, i, j), state, *fmpz_mat_entry(lenmat, i, j));
}


/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* RANDOM - POPOV                                             */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

void _nmod_poly_mat_rand_popov_row_lower(nmod_poly_mat_t mat,
                                         flint_rand_t state,
                                         const slong * pivind,
                                         const slong * pivdeg,
                                         const slong * shift)
{
    // will store, for each row, the corresponding degree constraints
    slong * dvec = (slong *) flint_malloc(mat->c * sizeof(slong));

    // process each row
    for (slong i = 0; i < mat->r; i++)
    {
        // row-wise constraints for row i
        for (slong j = 0; j <= pivind[i]; j++)
            dvec[j] = pivdeg[i]+shift[pivind[i]]-shift[j];
        for (slong j = pivind[i]+1; j < mat->c; j++)
            dvec[j] = pivdeg[i]+shift[pivind[i]]-shift[j]-1;
        // column-wise constraints for row i
        for (slong ii = 0; ii < mat->r; ii++)
            if (dvec[pivind[ii]] >= pivdeg[ii])
                dvec[pivind[ii]] = pivdeg[ii]-1;
        // random filling before pivot
        for (slong j = 0; j < pivind[i]; j++)
        {
            if (1 + dvec[j] > 0)
                nmod_poly_rand(nmod_poly_mat_entry(mat, i, j), state, 1 + dvec[j]);
            else
                nmod_poly_zero(nmod_poly_mat_entry(mat, i, j));
        }
        // add monic of pivot degree at pivot
        nmod_poly_rand_monic(nmod_poly_mat_entry(mat, i, pivind[i]), state, 1+pivdeg[i]);
        // random filling after pivot
        for (slong j = pivind[i]+1; j < mat->c; j++)
        {
            if (1 + dvec[j] > 0)
                nmod_poly_rand(nmod_poly_mat_entry(mat, i, j), state, 1 + dvec[j]);
            else
                nmod_poly_zero(nmod_poly_mat_entry(mat, i, j));
        }
    }

    flint_free(dvec);
}

void _nmod_poly_mat_rand_popov_col_upper(nmod_poly_mat_t mat,
                                         flint_rand_t state,
                                         const slong * pivind,
                                         const slong * pivdeg,
                                         const slong * shift)
{
    // will store, for each column, the corresponding degree constraints
    slong * dvec = (slong *) flint_malloc(mat->r * sizeof(slong));

    // process each column
    for (slong j = 0; j < mat->c; j++)
    {
        // column-wise constraints for column j
        for (slong i = 0; i <= pivind[j]; i++)
            dvec[i] = pivdeg[j]+shift[pivind[j]]-shift[i];
        for (slong i = pivind[j]+1; i < mat->r; i++)
            dvec[i] = pivdeg[j]+shift[pivind[j]]-shift[i]-1;
        // row-wise constraints for column j
        for (slong jj = 0; jj < mat->c; jj++)
            if (dvec[pivind[jj]] >= pivdeg[jj])
                dvec[pivind[jj]] = pivdeg[jj]-1;
        // random filling before pivot
        for (slong i = 0; i < pivind[j]; i++)
        {
            if (1 + dvec[i] > 0)
                nmod_poly_rand(nmod_poly_mat_entry(mat, i, j), state, 1 + dvec[i]);
            else
                nmod_poly_zero(nmod_poly_mat_entry(mat, i, j));
        }
        // add monic of pivot degree at pivot
        nmod_poly_rand_monic(nmod_poly_mat_entry(mat, pivind[j], j), state, 1+pivdeg[j]);
        // random filling after pivot
        for (slong i = pivind[j]+1; i < mat->r; i++)
        {
            if (1 + dvec[i] > 0)
                nmod_poly_rand(nmod_poly_mat_entry(mat, i, j), state, 1 + dvec[i]);
            else
                nmod_poly_zero(nmod_poly_mat_entry(mat, i, j));
        }
    }

    flint_free(dvec);
}

void nmod_poly_mat_rand_popov(nmod_poly_mat_t mat,
                              flint_rand_t state,
                              const slong * pivind,
                              const slong * pivdeg,
                              const slong * shift,
                              orientation_t orient)
{
    slong dim, sdim;
    if (orient == ROW_LOWER || orient == ROW_UPPER)
        { dim = mat->r; sdim = mat->c; }
    else // orient == COL_*
        { dim = mat->c; sdim = mat->r; }

    slong * uniform_shift = NULL;
    if (shift == NULL)
        uniform_shift = flint_calloc(sdim, sizeof(slong));
    const slong * sshift = (shift) ? shift : uniform_shift;

    // Note: if pivind == NULL, `mat` must be square, this is not checked
    // TODO why this? could take "generic" pivot indices?
    slong * iota = NULL;
    if (pivind == NULL)
    {
        iota = flint_malloc(dim * sizeof(slong));
        for (slong i = 0; i < dim; i++)
            iota[i] = i;
    }
    const slong * ppivind = (pivind) ? pivind : iota;

    if (orient == ROW_LOWER)
        _nmod_poly_mat_rand_popov_row_lower(mat, state, ppivind, pivdeg, sshift);
    else if (orient == COL_UPPER)
        _nmod_poly_mat_rand_popov_col_upper(mat, state, ppivind, pivdeg, sshift);
    else
        flint_throw(FLINT_ERROR, "not implemented yet\n");

    flint_free(uniform_shift);
    flint_free(iota);
}
