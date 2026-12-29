/*
    Copyright (C) 2025 Vincent Neiger, Éric Schost

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef __NMOD_MAT_EXTRA__H
#define __NMOD_MAT_EXTRA__H

#include <flint/flint.h>
#include <flint/perm.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/mpoly_types.h>

#include "pml.h"
#include "module_ordering.h"

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/* Random matrices                                            */
/*------------------------------------------------------------*/

/*------------------------------------------------------------*/
/* Uniform Random                                             */
/*------------------------------------------------------------*/

void nmod_mat_randrank_dense(nmod_mat_t mat,
                             flint_rand_t state,
                             slong rank);

NMOD_MAT_INLINE void
nmod_mat_rand_fullrank(nmod_mat_t mat, flint_rand_t state)
{
    nmod_mat_randrank_dense(mat, state, FLINT_MIN(mat->r,mat->c));
}

/*------------------------------------------------------------*/
/* Random Lower Row Echelon                                   */
/*------------------------------------------------------------*/

void nmod_mat_rand_lref(nmod_mat_t mat,
                        flint_rand_t state,
                        slong rank,
                        int unit);

NMOD_MAT_INLINE void
nmod_mat_rand_fullrank_lref(nmod_mat_t mat,
                            flint_rand_t state,
                            int unit)
{
    nmod_mat_rand_lref(mat, state, FLINT_MIN(mat->r,mat->c), unit);
}

/*------------------------------------------------------------*/
/* Random Reduced Lower Row Echelon                           */
/*------------------------------------------------------------*/

void nmod_mat_rand_lrref(nmod_mat_t mat,
                         flint_rand_t state,
                         slong rank);

NMOD_MAT_INLINE void
nmod_mat_rand_fullrank_lrref(nmod_mat_t mat,
                             flint_rand_t state)
{
    nmod_mat_rand_lrref(mat, state, FLINT_MIN(mat->r,mat->c));
}

/*------------------------------------------------------------*/
/* Random Upper Row Echelon                                   */
/*------------------------------------------------------------*/

void nmod_mat_rand_uref(nmod_mat_t mat,
                        flint_rand_t state,
                        slong rank,
                        int unit);

NMOD_MAT_INLINE void
nmod_mat_rand_fullrank_uref(nmod_mat_t mat,
                            flint_rand_t state,
                            int unit)
{
    nmod_mat_rand_uref(mat, state, FLINT_MIN(mat->r,mat->c), unit);
}

/*------------------------------------------------------------*/
/* Random Reduced Upper Row Echelon                           */
/*------------------------------------------------------------*/

void nmod_mat_rand_urref(nmod_mat_t mat,
                         flint_rand_t state,
                         slong rank);

NMOD_MAT_INLINE void
nmod_mat_rand_fullrank_urref(nmod_mat_t mat,
                             flint_rand_t state)
{
    nmod_mat_rand_urref(mat, state, FLINT_MIN(mat->r,mat->c));
}

/*------------------------------------------------------------*/
/* Random Lower Column Echelon                                */
/*------------------------------------------------------------*/

NMOD_MAT_INLINE void
nmod_mat_rand_lcef(nmod_mat_t mat,
                   flint_rand_t state,
                   slong rank,
                   int unit)
{
    nmod_mat_t tmp;
    nmod_mat_init(tmp, mat->c, mat->r, mat->mod.n);
    nmod_mat_rand_uref(tmp, state, rank, unit);
    nmod_mat_transpose(mat, tmp);
    nmod_mat_clear(tmp);
}

NMOD_MAT_INLINE void
nmod_mat_rand_fullrank_lcef(nmod_mat_t mat,
                            flint_rand_t state,
                            int unit)
{
    nmod_mat_rand_lcef(mat, state, FLINT_MIN(mat->r,mat->c), unit);
}

/*------------------------------------------------------------*/
/* Random Reduced Lower Column Echelon                        */
/*------------------------------------------------------------*/

NMOD_MAT_INLINE void
nmod_mat_rand_lrcef(nmod_mat_t mat,
                    flint_rand_t state,
                    slong rank)
{
    nmod_mat_t tmp;
    nmod_mat_init(tmp, mat->c, mat->r, mat->mod.n);
    nmod_mat_rand_urref(tmp, state, rank);
    nmod_mat_transpose(mat, tmp);
    nmod_mat_clear(tmp);
}

NMOD_MAT_INLINE void
nmod_mat_rand_fullrank_lrcef(nmod_mat_t mat,
                             flint_rand_t state)
{
    nmod_mat_rand_lrcef(mat, state, FLINT_MIN(mat->r,mat->c));
}

/*------------------------------------------------------------*/
/* Random Upper Column Echelon                                */
/*------------------------------------------------------------*/

NMOD_MAT_INLINE void
nmod_mat_rand_ucef(nmod_mat_t mat,
                   flint_rand_t state,
                   slong rank,
                   int unit)
{
    nmod_mat_t tmp;
    nmod_mat_init(tmp, mat->c, mat->r, mat->mod.n);
    nmod_mat_rand_lref(tmp, state, rank, unit);
    nmod_mat_transpose(mat, tmp);
    nmod_mat_clear(tmp);
}

NMOD_MAT_INLINE void
nmod_mat_rand_fullrank_ucef(nmod_mat_t mat,
                            flint_rand_t state,
                            int unit)
{
    nmod_mat_rand_ucef(mat, state, FLINT_MIN(mat->r,mat->c), unit);
}

/*------------------------------------------------------------*/
/* Random Reduced Upper Column Echelon                        */
/*------------------------------------------------------------*/

NMOD_MAT_INLINE void
nmod_mat_rand_urcef(nmod_mat_t mat,
                    flint_rand_t state,
                    slong rank)
{
    nmod_mat_t tmp;
    nmod_mat_init(tmp, mat->c, mat->r, mat->mod.n);
    nmod_mat_rand_lrref(tmp, state, rank);
    nmod_mat_transpose(mat, tmp);
    nmod_mat_clear(tmp);
}

NMOD_MAT_INLINE void
nmod_mat_rand_fullrank_urcef(nmod_mat_t mat,
                             flint_rand_t state)
{
    nmod_mat_rand_urcef(mat, state, FLINT_MIN(mat->r,mat->c));
}

/*------------------------------------------------------------*/
/* Characteristic polynomial                                  */
/*------------------------------------------------------------*/

/* TODO nlevels threshold to be finely tuned */
int _nmod_mat_charpoly_lnz_block_krylov(nmod_poly_t cp, const nmod_mat_t A, slong nlevels);

/*------------------------------------------------------------*/
/* Krylov matrices, bases and kernels                         */
/*------------------------------------------------------------*/

void nmod_mat_krylov_matrix(nmod_mat_t K,
                            const nmod_mat_t V,
                            const nmod_mat_t M,
                            const slong * shift,
                            const slong * degrees);

void nmod_mat_krylov_matrix_jordan(nmod_mat_t K,
                                   const nmod_mat_t V,
                                   nn_srcptr eig,
                                   const slong * sizes,
                                   slong nblocks,
                                   const slong * shift,
                                   const slong * degrees);

slong nmod_mat_krylov_basis(nmod_mat_t B,
                            slong * rows,
                            slong * exps,
                            const nmod_mat_t V,
                            const nmod_mat_t M,
                            const slong * shift,
                            const slong * degrees);

slong nmod_mat_krylov_basis_jordan(nmod_mat_t B,
                                   slong * rows,
                                   slong * exps,
                                   const nmod_mat_t V,
                                   nn_srcptr eig,
                                   const slong * sizes,
                                   slong nblocks,
                                   const slong * shift,
                                   const slong * degrees);

slong nmod_mat_krylov_kernel(nmod_mat_t R,
                             slong * rows,
                             slong * exps,
                             slong * deltas,
                             const nmod_mat_t V,
                             const nmod_mat_t M,
                             const slong * shift,
                             const slong * degrees);

slong nmod_mat_krylov_kernel_jordan(nmod_mat_t R,
                                    slong * rows,
                                    slong * exps,
                                    slong * deltas,
                                    const nmod_mat_t V,
                                    nn_srcptr eig,
                                    const slong * sizes,
                                    slong nblocks,
                                    const slong * shift,
                                    const slong * degrees);

void nmod_mat_krylov_matrix_mosaic_companion(nmod_mat_t K,
                                             const nmod_mat_t V,
                                             const nmod_mat_t Mtop,
                                             const slong * sizes,
                                             slong nchains,
                                             const slong * perm,
                                             const slong * shift,
                                             const slong * degrees);

slong nmod_mat_krylov_basis_mosaic_companion(nmod_mat_t B,
                                             slong * rows,
                                             slong * exps,
                                             const nmod_mat_t V,
                                             const nmod_mat_t Mtop,
                                             const slong * sizes,
                                             slong nchains,
                                             const slong * perm,
                                             const slong * shift,
                                             const slong * degrees);

slong nmod_mat_krylov_kernel_mosaic_companion(nmod_mat_t R,
                                              slong * rows,
                                              slong * exps,
                                              slong * deltas,
                                              const nmod_mat_t V,
                                              const nmod_mat_t Mtop,
                                              const slong * sizes,
                                              slong nchains,
                                              const slong * perm,
                                              const slong * shift,
                                              const slong * degrees);

void nmod_mat_krylov_matrix_diag_companion(nmod_mat_t K,
                                           const nmod_mat_t V,
                                           nn_srcptr top,
                                           const slong * sizes,
                                           slong nblocks,
                                           const slong * shift,
                                           const slong * degrees);

slong nmod_mat_krylov_basis_diag_companion(nmod_mat_t B,
                                           slong * rows,
                                           slong * exps,
                                           const nmod_mat_t V,
                                           nn_srcptr top,
                                           const slong * sizes,
                                           slong nblocks,
                                           const slong * shift,
                                           const slong * degrees);

slong nmod_mat_krylov_kernel_diag_companion(nmod_mat_t R,
                                            slong * rows,
                                            slong * exps,
                                            slong * deltas,
                                            const nmod_mat_t V,
                                            nn_srcptr top,
                                            const slong * sizes,
                                            slong nblocks,
                                            const slong * shift,
                                            const slong * degrees);

/*------------------------------------------------------------*/
/* Multivariate Krylov bases and kernels                      */
/*------------------------------------------------------------*/

/* result of the multivariate Krylov functions */
typedef struct
{
    slong nvars;        /* number of variables r */
    slong m;            /* number of positions */
    slong D;            /* dimension */
    slong rank;         /* size delta of the monomial basis */
    slong * bexp;       /* exponents of the basis monomials, rank x nvars, row-major */
    slong * bpos;       /* positions of the basis monomials, rank */
    nmod_mat_t B;       /* their rows, rank x D */
    slong nlm;          /* number of minimal monomials not in the basis */
    slong * lexp;       /* their exponents, nlm x nvars, row-major */
    slong * lpos;       /* their positions, nlm */
    nmod_mat_t R;       /* relations, nlm x rank (0 x 0 for the basis) */
}
nmod_mat_multi_krylov_struct;

typedef nmod_mat_multi_krylov_struct nmod_mat_multi_krylov_t[1];

void nmod_mat_multi_krylov_init(nmod_mat_multi_krylov_t res);

void nmod_mat_multi_krylov_clear(nmod_mat_multi_krylov_t res);

void nmod_mat_multi_krylov_basis(nmod_mat_multi_krylov_t res,
                                 const nmod_mat_t F,
                                 const nmod_mat_struct * M,
                                 slong nvars,
                                 ordering_t ord,
                                 module_ordering_t mord,
                                 const slong * shift);

void nmod_mat_multi_krylov_kernel(nmod_mat_multi_krylov_t res,
                                  const nmod_mat_t F,
                                  const nmod_mat_struct * M,
                                  slong nvars,
                                  ordering_t ord,
                                  module_ordering_t mord,
                                  const slong * shift);

/*------------------------------------------------------------*/
/* Multiplication matrices in a monomial basis                */
/*------------------------------------------------------------*/

/* multiplication matrices in a monomial basis */
typedef struct
{
    slong nvars;            /* number of variables r */
    slong m;                /* number of positions */
    slong D;                /* dimension: number of basis monomials */
    slong * exp;            /* exponents of the basis monomials, D x nvars, row-major */
    slong * pos;            /* positions of the basis monomials, D */
    slong * nchains;        /* number of chains of each variable, nvars */
    slong * sizes;          /* sizes of the chains of X_k at k * D (nchains[k] of them) */
    slong * perm;           /* basis indices of the chains of X_k at k * D (D of them) */
    nmod_mat_struct * Mtop; /* top rows: Mtop[k] is nchains[k] x D */
    nmod_mat_t F;           /* coordinates of eps_0, ..., eps_{m-1}, m x D */
}
nmod_mat_mulmat_struct;

typedef nmod_mat_mulmat_struct nmod_mat_mulmat_t[1];

void nmod_mat_mulmat_init(nmod_mat_mulmat_t Q);

void nmod_mat_mulmat_clear(nmod_mat_mulmat_t Q);

int nmod_mat_mulmat_equal(const nmod_mat_mulmat_t Q1,
                          const nmod_mat_mulmat_t Q2);

void nmod_mat_mulmat_get_dense(nmod_mat_struct * M,
                               const nmod_mat_mulmat_t Q);

int nmod_mat_mulmat_probably_commute(const nmod_mat_mulmat_t Q,
                                     flint_rand_t state);

void nmod_mat_multi_krylov_kernel_border(nmod_mat_multi_krylov_t res,
                                         nmod_mat_mulmat_t Q,
                                         const nmod_mat_t F,
                                         const nmod_mat_struct * M,
                                         slong nvars,
                                         ordering_t ord,
                                         module_ordering_t mord,
                                         const slong * shift);

void nmod_mat_multi_krylov_kernel_mosaic_companion(nmod_mat_multi_krylov_t res,
                                                   nmod_mat_mulmat_t Q,
                                                   const nmod_mat_t F,
                                                   const nmod_mat_struct * Mtop,
                                                   const slong * sizes,
                                                   const slong * nchains,
                                                   const slong * perm,
                                                   slong nvars,
                                                   ordering_t ord,
                                                   module_ordering_t mord,
                                                   const slong * shift);

void nmod_mat_multi_krylov_kernel_mulmat(nmod_mat_multi_krylov_t res,
                                         nmod_mat_mulmat_t Qout,
                                         const nmod_mat_mulmat_t Qin,
                                         ordering_t ord,
                                         module_ordering_t mord,
                                         const slong * shift);

/*------------------------------------------------------------*/
/* Multivariate Krylov kernels for structured matrices        */
/*------------------------------------------------------------*/

void nmod_mat_multi_krylov_kernel_points(nmod_mat_multi_krylov_t res,
                                         const nmod_mat_t F,
                                         const nmod_mat_t pts,
                                         ordering_t ord,
                                         module_ordering_t mord,
                                         const slong * shift);

void nmod_mat_multi_krylov_ideal_points(nmod_mat_multi_krylov_t res,
                                        const nmod_mat_t pts,
                                        ordering_t ord);

void nmod_mat_multi_krylov_kernel_staircase(nmod_mat_multi_krylov_t res,
                                            const nmod_mat_t F,
                                            const slong * exps,
                                            slong nvars,
                                            ordering_t ord,
                                            module_ordering_t mord,
                                            const slong * shift);

slong nmod_mat_multi_krylov_staircase_box(slong * exps,
                                          const slong * dims,
                                          slong nvars);

slong nmod_mat_multi_krylov_staircase_degree(slong * exps,
                                             slong deg,
                                             slong nvars);

slong nmod_mat_multi_krylov_staircase_gens(slong * exps,
                                           const slong * gens,
                                           slong ngens,
                                           slong nvars);

void nmod_mat_multi_krylov_kernel_jordan(nmod_mat_multi_krylov_t res,
                                         const nmod_mat_t F,
                                         const nmod_mat_t pts,
                                         const slong * exps,
                                         const slong * sizes,
                                         ordering_t ord,
                                         module_ordering_t mord,
                                         const slong * shift);

void nmod_mat_multi_krylov_ideal_jordan(nmod_mat_multi_krylov_t res,
                                        const nmod_mat_t pts,
                                        const slong * exps,
                                        const slong * sizes,
                                        ordering_t ord);

void nmod_mat_multi_krylov_kernel_kronecker(nmod_mat_multi_krylov_t res,
                                            const nmod_mat_t F,
                                            const nmod_mat_struct * N,
                                            slong nvars,
                                            ordering_t ord,
                                            module_ordering_t mord,
                                            const slong * shift);

void nmod_mat_multi_krylov_ideal_kronecker(nmod_mat_multi_krylov_t res,
                                           const nmod_mat_struct * N,
                                           slong nvars,
                                           ordering_t ord);

#ifdef __cplusplus
}
#endif

#endif  // __NMOD_MAT_EXTRA__H
