/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/flint.h>
#include <flint/nmod_mat.h>
#include <flint/perm.h>
#include <stdlib.h> // qsort
#include "nmod_mat_extra.h"

static int _slong_comparator(const void * a, const void * b)
{
    if ( *(slong *)a  <  *(slong *)b )
        return -1;
    if ( *(slong *)a  == *(slong *)b )
        return 0;
    else // if ( *(slong *)a  >  *(slong *)b )
        return 1;
}

/* Pivot indices of a random echelon form of `mat` with `rank` nonzero rows:
 * the first `rank` entries of a random permutation of the columns, sorted.
 * Throws if this rank is not possible. The output is freed by the caller. */
static slong * _rand_pivots(const nmod_mat_t mat,
                            flint_rand_t state,
                            slong rank)
{
    if (rank < 0 || rank > mat->r || rank > mat->c)
        flint_throw(FLINT_ERROR, "nmod_mat_rand: impossible rank %wd "
                    "(dimensions %wd and %wd)\n", rank, mat->r, mat->c);

    slong * pivots = _perm_init(mat->c);
    _perm_randtest(pivots, mat->c, state);
    qsort(pivots, rank, sizeof(slong), _slong_comparator);
    return pivots;
}

// random dense with specified rank
void nmod_mat_randrank_dense(nmod_mat_t mat,
                             flint_rand_t state,
                             slong rank)
{
    nmod_mat_randrank(mat, state, rank);
    nmod_mat_randops(mat, state, (mat->r+mat->c)*(mat->r+mat->c));
    // heuristic: number (nrows + ncols)**2 taken through a few experiments to
    // make matrix look rather dense
}

// random lower row echelon form
void nmod_mat_rand_lref(nmod_mat_t mat,
                        flint_rand_t state,
                        slong rank,
                        int unit)
{
    slong * pivots = _rand_pivots(mat, state, rank);
    slong i, j;

    // fill nonzero rows
    for (i = 0; i < rank; i++)
    {
        for (j = 0; j < pivots[i]; j++)
            nmod_mat_entry(mat, i, j) = n_randint(state, mat->mod.n);

        nmod_mat_entry(mat, i, pivots[i]) = n_randint(state, mat->mod.n);
        if (unit || nmod_mat_entry(mat, i, pivots[i]) == UWORD(0))
            nmod_mat_entry(mat, i, pivots[i]) = UWORD(1);

        for (j = pivots[i]+1; j < mat->c; j++)
            nmod_mat_entry(mat, i, j) = UWORD(0);
    }

    // make sure remaining rows are zero
    for (i = rank; i < mat->r; i++)
        for (j = 0; j < mat->c; j++)
            nmod_mat_entry(mat, i, j) = UWORD(0);

    _perm_clear(pivots);
}

// random upper row echelon form
void nmod_mat_rand_uref(nmod_mat_t mat,
                        flint_rand_t state,
                        slong rank,
                        int unit)
{
    slong * pivots = _rand_pivots(mat, state, rank);
    slong i, j;

    // fill nonzero rows
    for (i = 0; i < rank; i++)
    {
        for (j = 0; j < pivots[i]; j++)
            nmod_mat_entry(mat, i, j) = UWORD(0);

        nmod_mat_entry(mat, i, pivots[i]) = n_randint(state, mat->mod.n);
        if (unit || nmod_mat_entry(mat, i, pivots[i]) == UWORD(0))
            nmod_mat_entry(mat, i, pivots[i]) = UWORD(1);


        for (j = pivots[i]+1; j < mat->c; j++)
            nmod_mat_entry(mat, i, j) = n_randint(state, mat->mod.n);
    }

    // make sure remaining rows are zero
    for (i = rank; i < mat->r; i++)
        for (j = 0; j < mat->c; j++)
            nmod_mat_entry(mat, i, j) = UWORD(0);

    _perm_clear(pivots);
}

// random lower reduced row echelon form
void nmod_mat_rand_lrref(nmod_mat_t mat,
                         flint_rand_t state,
                         slong rank)
{
    slong * pivots = _rand_pivots(mat, state, rank);
    slong i, j;

    // fill nonzero rows
    for (i = rank-1; i >= 0; i--)
    {
        for (j = 0; j < pivots[i]; j++)
            nmod_mat_entry(mat, i, j) = n_randint(state, mat->mod.n);

        nmod_mat_entry(mat, i, pivots[i]) = UWORD(1);

        for (j = pivots[i]+1; j < mat->c; j++)
            nmod_mat_entry(mat, i, j) = UWORD(0);

        for (j = i+1; j < rank; j++)
            nmod_mat_entry(mat, j, pivots[i]) = UWORD(0);
    }

    // make sure remaining rows are zero
    for (i = rank; i < mat->r; i++)
        for (j = 0; j < mat->c; j++)
            nmod_mat_entry(mat, i, j) = UWORD(0);

    _perm_clear(pivots);
}

// random upper reduced row echelon form
void nmod_mat_rand_urref(nmod_mat_t mat,
                         flint_rand_t state,
                         slong rank)
{
    slong * pivots = _rand_pivots(mat, state, rank);
    slong i, j;

    // fill nonzero rows
    for (i = 0; i < rank; i++)
    {
        for (j = 0; j < pivots[i]; j++)
            nmod_mat_entry(mat, i, j) = UWORD(0);

        nmod_mat_entry(mat, i, pivots[i]) = UWORD(1);

        for (j = pivots[i]+1; j < mat->c; j++)
            nmod_mat_entry(mat, i, j) = n_randint(state, mat->mod.n);

        for (j = 0; j < i; j++)
            nmod_mat_entry(mat, j, pivots[i]) = UWORD(0);
    }

    // make sure remaining rows are zero
    for (i = rank; i < mat->r; i++)
        for (j = 0; j < mat->c; j++)
            nmod_mat_entry(mat, i, j) = UWORD(0);

    _perm_clear(pivots);
}

/* -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*- */
// vim:sts=4:sw=4:ts=4:et:sr:cino=>s,f0,{0,g0,(0,\:0,t0,+0,=s
