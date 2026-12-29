/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_UTILS_H
#define NMOD_POLY_MAT_UTILS_H

#include <flint/flint.h>
#include <flint/nmod.h>
#include <flint/nmod_types.h>
#include <flint/fmpz_types.h> // for fmpz_mat degree matrix
#include <flint/nmod_poly.h> // for nmod_poly_swap

#include "pml.h"

#include "nmod_poly_mat_forms.h" // for orientation
#include "nmod_mat_poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The input `window` is some window (r1,c1,r2,c2) of some polynomial matrix
 * `mat`. This function changes it into the window (r1,c1+cc1,r2,c2+cc2) of the
 * same `mat`. It is assumed that the latter window is indeed a valid window of
 * the original matrix `mat`; in particular one must provide cc1,cc2 such that
 * c1+cc1 < mat->c and c2+cc2 < mat->c. */
// TODO currently unused, remove?
//NMOD_POLY_MAT_INLINE void
//_nmod_poly_mat_window_update_columns(nmod_poly_mat_t window, slong cc1, slong cc2)
//{
//    // if original mat->c was 0, each window->rows[i] is and should remain NULL
//    // otherwise, window->rows[i] are all non-NULL and should be updated
//    if (window->rows)  // NULL if window->r <= 0
//        for (slong i = 0; i < window->r; i++)
//            if (window->rows[i]) 
//                window->rows[i] += cc1;
//    window->c = cc2-cc1;
//}

NMOD_POLY_MAT_INLINE void
_nmod_poly_mat_window_resize_columns(nmod_poly_mat_t window, slong c)
{
    window->c += c;
}

int nmod_poly_mat_is_unimodular(const nmod_poly_mat_t pmat);
int nmod_poly_mat_is_unimodular_randomized(const nmod_poly_mat_t pmat, flint_rand_t state);

/*------------------------------------------------------------*/
/* Rank at a point                                            */
/*------------------------------------------------------------*/

#define NMOD_POLY_MAT_SOME_POINT UWORD(0x9e3779b97f4a7943)

slong nmod_poly_mat_rank_at_point(const nmod_poly_mat_t pmat, ulong pt);

slong nmod_poly_mat_rank_at_zero(const nmod_poly_mat_t pmat);

NMOD_POLY_MAT_INLINE slong
nmod_poly_mat_rank_at_some_point(const nmod_poly_mat_t pmat)
{
    if (pmat->r == 0 || pmat->c == 0)
        return 0;
    const nmod_t mod = nmod_poly_mat_entry(pmat, 0, 0)->mod;
    return nmod_poly_mat_rank_at_point(pmat, nmod_set_ui(NMOD_POLY_MAT_SOME_POINT, mod));
}

void _nmod_poly_mat_rotate_rows_downward(nmod_poly_mat_t mat, slong * vec, slong i, slong j);

void _nmod_poly_mat_rotate_rows_upward(nmod_poly_mat_t mat, slong * vec, slong i, slong j);

void _nmod_poly_mat_permute_rows_by_sorting_vec(nmod_poly_mat_t mat,
                                                slong r,
                                                slong * vec,
                                                slong * perm);

void _nmod_poly_mat_permute_columns_by_sorting_vec(nmod_poly_mat_t mat,
                                                slong r,
                                                slong * vec,
                                                slong * perm);

/*------------------------------------------------------------*/
/* Swap, permute, transpose                                   */
/*------------------------------------------------------------*/

/* TODO any advantage over gr_mat_swap_rows ? */
NMOD_POLY_MAT_INLINE void
nmod_poly_mat_swap_rows(nmod_poly_mat_t mat,
                        slong * perm,
                        slong r, slong s)
{
    if (r != s)
    {
        if (perm)
        {
            slong t = perm[s];
            perm[s] = perm[r];
            perm[r] = t;
        }

        for (slong j = 0; j < mat->c; j++)
            FLINT_SWAP(nmod_poly_struct, *nmod_poly_mat_entry(mat, r, j), *nmod_poly_mat_entry(mat, s, j));
    }
}

NMOD_POLY_MAT_INLINE void
nmod_poly_mat_invert_rows(nmod_poly_mat_t mat, slong * perm)
{
    for (slong i = 0; i < mat->r/2; i++)
        nmod_poly_mat_swap_rows(mat, perm, i, mat->r - i - 1);
}

NMOD_POLY_MAT_INLINE void
nmod_poly_mat_swap_columns(nmod_poly_mat_t mat,
                           slong * perm,
                           slong r, slong s)
{
    if (r != s)
    {
        if (perm)
        {
            slong t = perm[s];
            perm[s] = perm[r];
            perm[r] = t;
        }

        for (slong t = 0; t < mat->r; t++)
            FLINT_SWAP(nmod_poly_struct, *nmod_poly_mat_entry(mat, t, r), *nmod_poly_mat_entry(mat, t, s));
    }
}

NMOD_POLY_MAT_INLINE void
nmod_poly_mat_invert_columns(nmod_poly_mat_t mat, slong * perm)
{
    if (perm)
    {
        for (slong j = 0; j < mat->c/2; j++)
        {
            slong t = perm[j];
            perm[j] = perm[mat->c - j - 1];
            perm[mat->c - j - 1] = t;
        }
    }

    for (slong t = 0; t < mat->r; t++)
        for (slong j = 0; j < mat->c/2; j++)
            FLINT_SWAP(nmod_poly_struct, *nmod_poly_mat_entry(mat, t, j), *nmod_poly_mat_entry(mat, t, mat->c - j - 1));
}

NMOD_POLY_MAT_INLINE void
nmod_poly_mat_permute_rows(nmod_poly_mat_t mat,
                           const slong *perm_act,
                           slong * perm_store)
{
    // perm_store[i] <- perm_store[perm_act[i]] 
    if (perm_store)
        _perm_compose(perm_store, perm_store, perm_act, mat->r);

    // rows[i] <- rows[perm_act[i]] 
    nmod_poly_struct * mat_tmp = (nmod_poly_struct *) flint_malloc(mat->r * mat->c * sizeof(nmod_poly_struct));
    for (slong i = 0; i < mat->r; ++i)
        for (slong j = 0; j < mat->c; ++j)
            mat_tmp[i * mat->c + j] = *nmod_poly_mat_entry(mat, perm_act[i], j);
    for (slong i = 0; i < mat->r; ++i)
        for (slong j = 0; j < mat->c; ++j)
            *nmod_poly_mat_entry(mat, i, j) = mat_tmp[i * mat->c + j];
    flint_free(mat_tmp);
}

NMOD_POLY_MAT_INLINE void
nmod_poly_mat_permute_columns(nmod_poly_mat_t mat,
                              const slong * perm_act,
                              slong * perm_store)
{
    // perm_store[i] <- perm_store[perm_act[i]] 
    if (perm_store)
        _perm_compose(perm_store, perm_store, perm_act, mat->c);

    // simulate columns[j] <- columns[perm_act[j]]
    nmod_poly_struct * row_tmp = (nmod_poly_struct *) flint_malloc(mat->c * sizeof(nmod_poly_struct));
    for (slong i = 0; i < mat->r; i++)
    {
        for (slong j = 0; j < mat->c; j++)
            row_tmp[j] = *nmod_poly_mat_entry(mat, i, perm_act[j]);
        for (slong j = 0; j < mat->c; j++)
            *nmod_poly_mat_entry(mat, i, j) = row_tmp[j];
    }
    flint_free(row_tmp);
}

/* Computes the transpose `tmat` or the polynomial matrix `pmat`; `tmat`
 * may alias `pmat` */
// TODO
//void transpose(nmod_poly_mat tmat, nmod_poly_mat pmat);

/* Computes the mirror `mvec` of the polynomial vector `pvec`, meaning that
 * `mvec[i]` is `pvec[n-1-i]` for `0<=i<n`, where `n` is the length of `pvec`
 */
// TODO
//void mirror( mvec,  pvec);

/*------------------------------------------------------------*/
/* Truncate                                                   */
/*------------------------------------------------------------*/

/* TODO different truncation orders on columns/rows */

/* Computes the matrix `tmat` which is the polynomial matrix `pmat` with its
 * row `i` truncated at order `len` */
// TODO
//void nmod_poly_mat_truncate_row(nmod_poly_mat_t tmat, const nmod_poly_mat_t pmat, long len, long i);

/* Computes the matrix `tmat` which is the polynomial matrix `pmat` with its
 * column `j` truncated at order `len` */
// TODO
//void nmod_poly_mat_truncate_column(nmod_poly_mat_t tmat, const nmod_poly_mat_t pmat, long len, long j);

/*------------------------------------------------------------*/
/* Shifts (multiplication by powers of the variable)          */
/*------------------------------------------------------------*/

/* TODO versions with different shifting orders on rows/columns */

void nmod_poly_mat_add_shift_left(nmod_poly_mat_t c,
                                  const nmod_poly_mat_t a,
                                  const nmod_poly_mat_t b,
                                  slong k);

void nmod_poly_mat_sub_shift_left(nmod_poly_mat_t c,
                                  const nmod_poly_mat_t a,
                                  const nmod_poly_mat_t b,
                                  slong k);

void nmod_poly_mat_shift_right_trunc(nmod_poly_mat_t res,
                                     const nmod_poly_mat_t pmat,
                                     slong k,
                                     slong len);

/* Computes the left `n`-shift `svec` of the polynomial vector `pvec` */
// TODO
//void LeftShift( svec,  pvec, long n);

/* Computes the right `n`-shift `svec` of the polynomial vector `pvec` */
// TODO
//void RightShift( svec,  pvec, long n);

/* Computes the matrix `smat` which is the same as the polynomial matrix
 * `pmat` but with its `i`-th row replaced by its left `n`-shift
 */
// TODO
//void LeftShiftRow(nmod_poly_mat smat, nmod_poly_mat pmat, const long i, long n);

/* Computes the matrix `smat` which is the same as the polynomial matrix
 * `pmat` but with its `i`-th row replaced by its right `n`-shift
 */
// TODO
//void RightShiftRow(nmod_poly_mat smat, nmod_poly_mat pmat, const long i, long n);

/* Computes the matrix `smat` which is the same as the polynomial matrix
 * `pmat` but with its `j`-th column replaced by its left `n`-shift
 */
// TODO
//void LeftShiftCol(nmod_poly_mat_t smat, nmod_poly_mat_t pmat, const long j, long n);

/* Computes the matrix `smat` which is the same as the polynomial matrix
 * `pmat` but with its `j`-th column replaced by its right `n`-shift
 */
// TODO
//void RightShiftCol(nmod_poly_mat_t smat, nmod_poly_mat_t pmat, const long j, long n);

/*------------------------------------------------------------*/
/* Reverse                                                    */
/*------------------------------------------------------------*/

void nmod_poly_mat_reverse(nmod_poly_mat_t rmat, const nmod_poly_mat_t pmat, slong hi);

NMOD_POLY_MAT_INLINE void
nmod_poly_mat_reverse_degree(nmod_poly_mat_t rmat, const nmod_poly_mat_t pmat)
{
    nmod_poly_mat_reverse(rmat, pmat, nmod_poly_mat_degree(pmat));
}

void nmod_poly_mat_reverse_rowwise(nmod_poly_mat_t rmat, const nmod_poly_mat_t pmat, const slong * hi);

void nmod_poly_mat_reverse_columnwise(nmod_poly_mat_t rmat, const nmod_poly_mat_t pmat, const slong * hi);

void nmod_poly_mat_reverse_trunc(nmod_poly_mat_t rmat, const nmod_poly_mat_t pmat,
                                 const slong * rhi, const slong * chi, slong order);

/*------------------------------------------------------------*/
/* Generation of random matrices with degree bounds           */
/*------------------------------------------------------------*/

void nmod_poly_mat_rand_row_degree(nmod_poly_mat_t mat,
                                   flint_rand_t state,
                                   const slong * rlen);

void nmod_poly_mat_rand_column_degree(nmod_poly_mat_t mat,
                                      flint_rand_t state,
                                      const slong * clen);

void nmod_poly_mat_rand_degree_matrix(nmod_poly_mat_t mat,
                                      flint_rand_t state,
                                      const fmpz_mat_t lenmat);

/*------------------------------------------------------------*/
/* Generation of random matrices with specific forms          */
/*------------------------------------------------------------*/

void _nmod_poly_mat_rand_popov_row_lower(nmod_poly_mat_t mat,
                                         flint_rand_t state,
                                         const slong * pivind,
                                         const slong * pivdeg,
                                         const slong * shift);

void _nmod_poly_mat_rand_popov_col_upper(nmod_poly_mat_t mat,
                                         flint_rand_t state,
                                         const slong * pivind,
                                         const slong * pivdeg,
                                         const slong * shift);

/* TODO ROW_UPPER / COL_LOWER not implemented */
void nmod_poly_mat_rand_popov(nmod_poly_mat_t mat,
                              flint_rand_t state,
                              const slong * pivind,
                              const slong * pivdeg,
                              const slong * shift,
                              orientation_t orient);

/*------------------------------------------------------------*/
/* Set from constant matrix and matrix polynomial             */
/*------------------------------------------------------------*/

/* TODO init-set variants */

/* TODO to be written
 * careful: probably better to use nmod_poly_init with preinv...
 * but this should have been done in Flint's native poly_mat_init too? */

/* TODO benchmark and try variants if needed */
void nmod_poly_mat_set_trunc_from_mat_poly(nmod_poly_mat_t pmat,
                                           const nmod_mat_poly_t matp,
                                           slong order);

/* TODO benchmark and try variants if needed */
NMOD_POLY_MAT_INLINE void
nmod_poly_mat_set_from_mat_poly(nmod_poly_mat_t pmat,
                                const nmod_mat_poly_t matp)
{
    nmod_poly_mat_set_trunc_from_mat_poly(pmat, matp, matp->length);
}

/*------------------------------------------------------------*/
/* Linearization by blocks of columns or rows                 */
/*------------------------------------------------------------*/

void nmod_poly_mat_linearize_columns(nmod_mat_t cmat,
                                     const nmod_poly_mat_t pmat,
                                     const slong * orders);

void nmod_poly_mat_polynomialize_columns(nmod_poly_mat_t pmat,
                                         const nmod_mat_t cmat,
                                         const slong * orders);

void nmod_poly_mat_linearize_rows(nmod_mat_t cmat,
                                  const nmod_poly_mat_t pmat,
                                  const slong * orders);

void nmod_poly_mat_polynomialize_rows(nmod_poly_mat_t pmat,
                                      const nmod_mat_t cmat,
                                      const slong * orders);

/*------------------------------------------------------------*/
/* Expansion in x^d-adic form by blocks of columns or rows    */
/*------------------------------------------------------------*/

void nmod_poly_mat_expand_columns(nmod_poly_mat_t epmat,
                                  const nmod_poly_mat_t pmat,
                                  const slong * orders,
                                  slong d);

void nmod_poly_mat_compress_columns(nmod_poly_mat_t pmat,
                                    const nmod_poly_mat_t epmat,
                                    const slong * orders,
                                    slong d);

void nmod_poly_mat_expand_rows(nmod_poly_mat_t epmat,
                               const nmod_poly_mat_t pmat,
                               const slong * orders,
                               slong d);

void nmod_poly_mat_compress_rows(nmod_poly_mat_t pmat,
                                 const nmod_poly_mat_t epmat,
                                 const slong * orders,
                                 slong d);

#ifdef __cplusplus
}
#endif

#endif // NMOD_POLY_MAT_UTILS_H
