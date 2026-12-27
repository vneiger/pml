/*
    Copyright (C) 2023 Vincent Neiger
    Copyright (C) 2025 Gilles Villard

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef __TESTING_COLLECTION__H
#define __TESTING_COLLECTION__H

#include <flint/flint.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/perm.h>
#include <flint/ulong_extras.h>

#include "pml.h"

#include "nmod_poly_mat_utils.h"

/*******************
*  tested moduli  *
*******************/

// very small 2, 3, 5; then i*10 bits for i = 1..6
const slong _test_collection_nb_primes = 9;
slong _test_collection_primes[]  = {
    2, 3, 5,    // very small ones
    521, 524309, 536870923,  // 10, 20, 30 bits
    549755813911, 562949953421381, 576460752303423619  // 40, 50, 60 bits
 };

/***********************************
*  tested dimensions and degrees  *
***********************************/

const slong _test_collection_nb_minidims = 8;
slong _test_collection_minirdims[] = {0, 1, 2, 3, 4, 5, 6, 7};
slong _test_collection_minicdims[] = {0, 1, 2, 3, 4, 5, 6, 7};

const slong _test_collection_nb_smalldims = 8;
slong _test_collection_smallrdims[] = {0, 1, 2, 3, 5, 7, 10, 13};
slong _test_collection_smallcdims[] = {0, 1, 2, 3, 5, 7, 11, 15};

const slong _test_collection_nb_dims = 8;
slong _test_collection_rdims[] = {0, 1, 2, 3, 5, 10, 20, 30};
slong _test_collection_cdims[] = {0, 1, 2, 3, 5, 11, 23, 35};


const slong _test_collection_nb_minidegs = 10;
slong _test_collection_minidegs[] = {0, 1, 2, 3, 4, 5, 7, 9, 11, 13};

const slong _test_collection_nb_smalldegs = 13;
slong _test_collection_smalldegs[] = {0, 1, 2, 3, 4, 5, 10, 15, 25, 50, 75, 100, 125};

const slong _test_collection_nb_degs = 16;
slong _test_collection_degs[] = {0, 1, 2, 3, 4, 5, 10, 15, 25, 50, 75, 100, 125, 200, 400, 1000};

/*******************
*  tested shifts  *
*******************/

// uniform [0,...,0]
static inline void _test_collection_shift_uniform(slong * shift, slong cdim)
{
	for (long i = 0; i < cdim; ++i)
        shift[i] = 0;
}

// increasing [0,1,2,..,rdim-1]
static inline void _test_collection_shift_increasing(slong * shift, slong cdim)
{
	for (long i = 0; i < cdim; ++i)
        shift[i] = i;
}

// decreasing [rdim,..,3,2,1]
static inline void _test_collection_shift_decreasing(slong * shift, slong cdim)
{
	for (long i = 0; i < cdim; ++i)
        shift[i] = cdim-i;
}

// random shuffle of [0,1,...,rdim-1]
static inline void _test_collection_shift_shuffle(slong * shift, slong cdim, flint_rand_t state)
{
    _perm_randtest(shift, cdim, state);
}

// Hermite shift [0, cdim*deg, 2*cdim*deg, ..., (cdim-1)*cdim*deg]
static inline void _test_collection_shift_hermite(slong * shift, slong cdim, slong deg)
{
    for (long i = 0; i < cdim; ++i)
        shift[i] = i*cdim*deg;
}

// reverse Hermite shift [cdim*cdim*deg, ..., 2*cdim*deg, cdim*deg]
static inline void _test_collection_shift_rhermite(slong * shift, slong cdim, slong deg)
{
    for (long i = 0; i < cdim; ++i)
        shift[i] = (cdim-i)*cdim*deg;
}

// plateau shift   [0 ... 0  cdim*deg ... cdim*deg]
static inline void _test_collection_shift_plateau(slong * shift, slong cdim, slong deg)
{
    for (long i = 0; i < cdim/2; ++i)
        shift[i] = 0;
    for (long i = cdim/2; i < cdim; ++i)
        shift[i] = cdim*deg;
}

// reverse plateau shift   [0 ... 0  cdim*deg ... cdim*deg]
static inline void _test_collection_shift_rplateau(slong * shift, slong cdim, slong deg)
{
    for (long i = 0; i < cdim/2; ++i)
        shift[i] = cdim*deg;
    for (long i = cdim/2; i < cdim; ++i)
        shift[i] = 0;
}


/*********************
*  tested matrices  *
*********************/

// zero matrices
static inline void _test_collection_mat_zero(nmod_poly_mat_t mat)
{
    nmod_poly_mat_zero(mat);
}

// uniformly random matrices, uniform degree
static inline void _test_collection_mat_uniform(nmod_poly_mat_t mat, slong len, flint_rand_t state)
{
    nmod_poly_mat_rand(mat, state, len);
}

// uniformly random matrices, unbalanced row degrees
static inline void _test_collection_mat_unbalanced_rdeg(nmod_poly_mat_t mat, slong len, flint_rand_t state)
{
    slong * rlen = FLINT_ARRAY_ALLOC(mat->r, slong);
    /* choose rlen[i] at random in [0,len], with skewed probability (notably, increased for 0 and 1) */
    for (slong i = 0; i < mat->r; i++)
        rlen[i] = n_randtest(state) % (len+1);
    nmod_poly_mat_rand_row_degree(mat, state, rlen);
    flint_free(rlen);
}

// uniformly random matrices, unbalanced column degrees
static inline void _test_collection_mat_unbalanced_cdeg(nmod_poly_mat_t mat, slong len, flint_rand_t state)
{
    slong * clen = FLINT_ARRAY_ALLOC(mat->c, slong);
    /* choose rlen[i] at random in [0,len], with skewed probability (notably, increased for 0 and 1) */
    for (slong j = 0; j < mat->c; j++)
        clen[j] = n_randtest(state) % (len+1);
    nmod_poly_mat_rand_column_degree(mat, state, clen);
    flint_free(clen);
}

// randtest matrices
static inline void _test_collection_mat_test(nmod_poly_mat_t mat, slong len, flint_rand_t state)
{
    nmod_poly_mat_randtest(mat, state, len);
}

// sparse matrices
static inline void _test_collection_mat_sparse(nmod_poly_mat_t mat, slong len, flint_rand_t state)
{
    nmod_poly_mat_randtest_sparse(mat, state, len, 0.05);
}

// rank-deficient matrices
void _test_collection_mat_rkdef(nmod_poly_mat_t mat, slong len, flint_rand_t state)
{
    if (mat->r <= 1 || mat->c <= 1)
        nmod_poly_mat_zero(mat);

    else
    {
        // pick random row index and column index
        const long ii = n_randint(state, mat->r);
        const long jj = n_randint(state, mat->c);

        // first fill with random entries
        nmod_poly_mat_randtest(mat, state, len);

        // build random polynomial linear combination of all rows except ii-th
        nmod_poly_mat_t comb_rows_coeffs, comb_rows;
        nmod_poly_mat_init(comb_rows, 1, mat->c, mat->modulus);
        nmod_poly_mat_init(comb_rows_coeffs, 1, mat->r, mat->modulus);
        nmod_poly_mat_rand(comb_rows_coeffs, state, len);
        nmod_poly_zero(nmod_poly_mat_entry(comb_rows_coeffs, 0, ii));
        nmod_poly_mat_mul(comb_rows, comb_rows_coeffs, mat);

        // replace ii-th row by the linear combination
        for (long j = 0; j < mat->c; ++j)
            nmod_poly_swap(nmod_poly_mat_entry(mat, ii, j), nmod_poly_mat_entry(comb_rows, 0, j));

        // build random polynomial linear combination of all columns except jj-th
        nmod_poly_mat_t comb_cols_coeffs, comb_cols;
        nmod_poly_mat_init(comb_cols, mat->r, 1, mat->modulus);
        nmod_poly_mat_init(comb_cols_coeffs, mat->c, 1, mat->modulus);
        nmod_poly_mat_rand(comb_cols_coeffs, state, len);
        nmod_poly_zero(nmod_poly_mat_entry(comb_cols_coeffs, jj, 0));
        nmod_poly_mat_mul(comb_cols, mat, comb_cols_coeffs);

        // replace jj-th column by the linear combination
        for (long i = 0; i < mat->r; ++i)
            nmod_poly_swap(nmod_poly_mat_entry(mat, i, jj), nmod_poly_mat_entry(comb_cols, i, 0));

        nmod_poly_mat_clear(comb_rows);
        nmod_poly_mat_clear(comb_rows_coeffs);
        nmod_poly_mat_clear(comb_cols);
        nmod_poly_mat_clear(comb_cols_coeffs);
    }
}

/* One of testing_collection.h's 8 shift forms, chosen by index (matching
   t-pmbasis.c's own one_test_pmbasis, which tries all 8 on a single input;
   here we pick one at random per trial instead */ 
static void gen_shift(slong * shift, slong m, slong d, flint_rand_t state)
{
    switch (n_randint(state, 8))
    {
        case 0: _test_collection_shift_uniform(shift, m); break;
        case 1: _test_collection_shift_increasing(shift, m); break;
        case 2: _test_collection_shift_decreasing(shift, m); break;
        case 3: _test_collection_shift_shuffle(shift, m, state); break;
        case 4: _test_collection_shift_hermite(shift, m, d); break;
        case 5: _test_collection_shift_rhermite(shift, m, d); break;
        case 6: _test_collection_shift_plateau(shift, m, d); break;
        default: _test_collection_shift_rplateau(shift, m, d); break;
    }
}

/* One of testing_collection.h's matrix forms, chosen by index (same
   rationale as gen_shift above: pick one per trial rather than looping over
   all of them). _test_collection_mat_rkdef degrades to the zero matrix on
   its own when m <= 1 or n <= 1 (its own convention), so no guard is needed
   here for that case. */
static void gen_E(nmod_poly_mat_t E, slong d, flint_rand_t state)
{
    switch (n_randint(state, 7))
    {
        case 0: _test_collection_mat_zero(E); break;
        case 1: _test_collection_mat_uniform(E, d, state); break;
        case 2: _test_collection_mat_unbalanced_rdeg(E, d, state); break;
        case 3: _test_collection_mat_unbalanced_cdeg(E, d, state); break;
        case 4: _test_collection_mat_test(E, d, state); break;
        case 5: _test_collection_mat_sparse(E, d, state); break;
        default: _test_collection_mat_rkdef(E, d, state); break;
    }
}



#endif /* ifndef __TESTING_COLLECTION__H */
