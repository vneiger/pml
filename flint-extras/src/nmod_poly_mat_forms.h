/*
    Copyright (C) 2025 Vincent Neiger, Kevin Tran
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_FORMS_H
#define NMOD_POLY_MAT_FORMS_H

#include "pml.h"
#include <flint/fmpz_types.h> // for fmpz_mat (degree matrix)
#include <flint/nmod_poly_mat.h> // fmpz_types not enough, need NMOD_POLY_MAT_INLINE

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/* Enums: forms and orientation                               */
/*------------------------------------------------------------*/

/* the values follow the strength of the forms: POPOV implies ORD_WEAK_POPOV,
 * which implies WEAK_POPOV, which implies REDUCED; HERMITE implies ECHELON */
typedef enum
{
    NONE = 0, /* Arbitrary matrix, no specific form */
    REDUCED = 1, /* Matrix in (shifted) reduced form */
    WEAK_POPOV = 2, /* Matrix in (shifted) weak Popov form */
    ORD_WEAK_POPOV = 3, /* Matrix in (shifted) ordered weak Popov form */
    POPOV = 4, /* Matrix in (shifted) Popov form */
    ECHELON = 5, /* Matrix in echelon form */
    HERMITE = 6, /* Matrix in Hermite form */
} poly_mat_form_t;

/* row-wise or column-wise (row space or column space), lower or upper forms */
typedef enum
{
    COL_UPPER = 0,
    COL_LOWER = 1,
    ROW_UPPER = 2,
    ROW_LOWER = 3,
} orientation_t;

/*------------------------------------------------------------*/
/* (Shifted) row and column degree                            */
/*------------------------------------------------------------*/

ulong nmod_poly_mat_row_degree(slong *rdeg,
                               const nmod_poly_mat_t mat,
                               const slong * shift);

ulong nmod_poly_mat_row_degree_zero(slong *rdeg,
                                    const nmod_poly_mat_t mat,
                                    const slong * shift);

ulong nmod_poly_mat_column_degree(slong *cdeg,
                                  const nmod_poly_mat_t mat,
                                  const slong * shift);

ulong nmod_poly_mat_column_degree_zero(slong *cdeg,
                                       const nmod_poly_mat_t mat,
                                       const slong * shift);

ulong nmod_poly_mat_row_degree_sum(slong * sum,
                                   const nmod_poly_mat_t mat,
                                   const slong * shift);

ulong nmod_poly_mat_column_degree_sum(slong * sum,
                                      const nmod_poly_mat_t mat,
                                      const slong * shift);

/*------------------------------------------------------------*/
/* (Shifted) pivot index and pivot degree                     */
/*------------------------------------------------------------*/

ulong _nmod_poly_vec_pivot_profile(slong * pivind,
                                   slong * pivdeg,
                                   const nmod_poly_struct * vec,
                                   const slong * shift,
                                   slong len,
                                   orientation_t orient);

/* TODO for some orientations this uses (shallow) column copies, is it worth
 * trying to avoid that? */
ulong nmod_poly_mat_pivot_index(slong *pivind,
                                const nmod_poly_mat_t mat,
                                const slong * shift,
                                orientation_t orient);

ulong nmod_poly_mat_pivot_profile(slong * pivind,
                                  slong * pivdeg,
                                  const nmod_poly_mat_t mat,
                                  const slong * shift,
                                  orientation_t orient);

/*------------------------------------------------------------*/
/* Echelon pivot index and pivot degree                       */
/*------------------------------------------------------------*/

void nmod_poly_mat_echelon_pivot_index(slong * pivind,
                                       const nmod_poly_mat_t mat,
                                       orientation_t orient);

void nmod_poly_mat_echelon_pivot_profile(slong * pivind,
                                         slong * pivdeg,
                                         const nmod_poly_mat_t mat,
                                         orientation_t orient);

/*------------------------------------------------------------*/
/* (Shifted) degree matrix                                    */
/*------------------------------------------------------------*/

void nmod_poly_mat_degree_matrix(fmpz_mat_t dmat,
                                 const nmod_poly_mat_t mat);

void nmod_poly_mat_degree_matrix_shifted(fmpz_mat_t dmat,
                                         const nmod_poly_mat_t mat,
                                         const slong * shift,
                                         orientation_t orient);

/*------------------------------------------------------------*/
/* Degree bound on the determinant and maximal minors         */
/*------------------------------------------------------------*/

/* TODO exactness check via the dual potentials: two constant rank computations
 * once the potentials are returned, see "Dual potentials and exactness of the
 * bound" in doc/src/algorithms/forms/degree-bound.md; the bound could also
 * replace min(|rdeg|, |cdeg|), e.g. in nmod_poly_mat_det_geometric */
slong nmod_poly_mat_degree_det_bound(slong * assign,
                                     const nmod_poly_mat_t pmat,
                                     const slong * shift,
                                     orientation_t orient);

slong _nmod_poly_mat_degree_det_bound_potentials(slong * rpot,
                                                 slong * cpot,
                                                 slong * assign,
                                                 const nmod_poly_mat_t pmat,
                                                 const slong * shift,
                                                 orientation_t orient);

/* TODO partial linearization, see the notes in "Link with partial
 * linearization" in doc/src/algorithms/forms/degree-bound.md (to be checked):
 * when designing these functions, reuse this assignment algorithm to compute
 * optimal split counts (this requires outputting the dual potentials, and a
 * variant counting zero entries with weight 0) */

/*------------------------------------------------------------*/
/* (Shifted) leading matrix                                   */
/*------------------------------------------------------------*/

/* TODO minor enhancement: offer row-wise (resp column-wise) leading matrix
 * when the row degree (resp. column degree) is already known */

void nmod_poly_mat_leading_matrix(nmod_mat_t lmat,
                                  const nmod_poly_mat_t mat,
                                  const slong * shift,
                                  orientation_t orient);

/*------------------------------------------------------------*/
/* Testing polynomial matrix forms                            */
/*------------------------------------------------------------*/

int nmod_poly_mat_is_reduced(const nmod_poly_mat_t mat,
                             const slong * shift,
                             orientation_t orient);

int nmod_poly_mat_is_ordered_weak_popov(const nmod_poly_mat_t mat,
                                        const slong * shift,
                                        orientation_t orient);

int nmod_poly_mat_is_weak_popov(const nmod_poly_mat_t mat,
                                const slong * shift,
                                orientation_t orient);

int nmod_poly_mat_is_popov(const nmod_poly_mat_t mat,
                           const slong * shift,
                           orientation_t orient);

int nmod_poly_mat_is_echelon(const nmod_poly_mat_t mat,
                             orientation_t orient);

int nmod_poly_mat_is_hermite(const nmod_poly_mat_t mat,
                             orientation_t orient);

NMOD_POLY_MAT_INLINE
int nmod_poly_mat_is_form(const nmod_poly_mat_t mat,
                           poly_mat_form_t form,
                           const slong * shift,
                           orientation_t orient)
{
    if (form == NONE)
        return 1;
    if (form == REDUCED)
        return nmod_poly_mat_is_reduced(mat, shift, orient);
    if (form == WEAK_POPOV)
        return nmod_poly_mat_is_weak_popov(mat, shift, orient);
    if (form == ORD_WEAK_POPOV)
        return nmod_poly_mat_is_ordered_weak_popov(mat, shift, orient);
    if (form == POPOV)
        return nmod_poly_mat_is_popov(mat, shift, orient);
    if (form == ECHELON)
        return nmod_poly_mat_is_echelon(mat, orient);
    if (form == HERMITE)
        return nmod_poly_mat_is_hermite(mat, orient);
    flint_throw(FLINT_ERROR, "Exception (nmod_poly_mat_is_form). Requested form not implemented.");
}

/*------------------------------------------------------------*/
/* Computing echelon forms                                    */
/*------------------------------------------------------------*/

/* TODO handle more orientations */

slong nmod_poly_mat_uref_maxdeg_atomic(nmod_poly_mat_t mat,
                                       nmod_poly_mat_t tsf,
                                       slong * pivind);

slong nmod_poly_mat_uref_revlex_xgcd(nmod_poly_mat_t mat,
                                     nmod_poly_mat_t tsf,
                                     slong * pivind,
                                     slong * mrp);

slong nmod_poly_mat_uref_lex_xgcd(nmod_poly_mat_t mat,
                                  nmod_poly_mat_t tsf,
                                  slong * pivind,
                                  slong * mrp);

/* TODO to be implemented: an early detection based on known determinantal
 * degree (or sum of pivot degree) could be added so that as soon as only
 * trivial pivot entries remain to be found, the algorithm stops the iteration
 * over the leading principal minors and rather uses a simple constant
 * transformation to complete the computation. */
slong nmod_poly_mat_uref_matrixgcd_iter(nmod_poly_mat_t mat,
                                        nmod_poly_mat_t tsf,
                                        slong * pivind,
                                        slong * rrp,
                                        slong * udet);

/*------------------------------------------------------------*/
/* Computing Hermite normal form                              */
/*------------------------------------------------------------*/

/* TODO handle more orientations
 * TODO eventually restrict the output HNF to rank rows? currently, output HNF
 *   may contain zero rows */

void _normalize_uref(nmod_poly_mat_t mat,
                     nmod_poly_mat_t other,
                     slong * pivind,
                     slong rk);

slong nmod_poly_mat_hnf_ur_revlex_xgcd_delayed_zero(nmod_poly_mat_t mat,
                                                    nmod_poly_mat_t tsf, slong *
                                                    pivind, slong * mrp);

NMOD_POLY_MAT_INLINE
slong nmod_poly_mat_hnf_ur_maxdeg_atomic(nmod_poly_mat_t mat,
                                         nmod_poly_mat_t tsf,
                                         slong * pivind)
{
    // upper row echelon form + normalization
    slong rk = nmod_poly_mat_uref_maxdeg_atomic(mat, tsf, pivind);
    _normalize_uref(mat, tsf, pivind, rk);
    return rk;
}

NMOD_POLY_MAT_INLINE
slong nmod_poly_mat_hnf_ur_revlex_xgcd(nmod_poly_mat_t mat,
                                       nmod_poly_mat_t tsf,
                                       slong * pivind,
                                       slong * mrp)
{
    // upper row echelon form + normalization
    slong rk = nmod_poly_mat_uref_revlex_xgcd(mat, tsf, pivind, mrp);
    _normalize_uref(mat, tsf, pivind, rk);
    return rk;
}

NMOD_POLY_MAT_INLINE
slong nmod_poly_mat_hnf_ur_lex_xgcd(nmod_poly_mat_t mat,
                                    nmod_poly_mat_t tsf,
                                    slong * pivind,
                                    slong * mrp)
{
    // upper row echelon form + normalization
    slong rk = nmod_poly_mat_uref_lex_xgcd(mat, tsf, pivind, mrp);
    _normalize_uref(mat, tsf, pivind, rk);
    return rk;
}

/* TODO udet not supported: has to be updated during normalization
 * TODO should test for rk < 0 (non generic CRP) and proceed accordingly */
NMOD_POLY_MAT_INLINE
slong nmod_poly_mat_hnf_ur_matrixgcd_iter(nmod_poly_mat_t mat,
                                          nmod_poly_mat_t tsf,
                                          slong * pivind,
                                          slong * rrp,
                                          slong * udet)
{
    // upper row echelon form + normalization
    slong rk = nmod_poly_mat_uref_matrixgcd_iter(mat, tsf, pivind, rrp, udet);
    _normalize_uref(mat, tsf, pivind, rk);
    return rk;
}

/*------------------------------------------------------------*/
/* Diagonal entries of the Hermite normal form                */
/*------------------------------------------------------------*/

/* TODO the certificate may fail at deeper levels of the recursion while R is
 *   unimodular (observed for generic matrices with some non-uniform degree
 *   patterns, in 1-7% of the steps), which costs a row basis computation and a
 *   recursive call returning (1, ..., 1); to be taken into account when tuning
 * TODO the kernel basis computation and the product K * F_L do not exploit
 *   unbalanced degrees (the kernel basis computation treats long rows through
 *   many recursive calls, and K may have unbalanced degrees); the cost bound
 *   of LNZ17 for inputs with unbalanced degrees requires partial linearization
 *   techniques, which are not available yet
 * TODO similarly to what happens in ZLS15 inversion, there may be situations
 *   where one wants to store intermediate kernel bases */
int nmod_poly_mat_hnf_diagonal_lnz(nmod_poly_struct * diag,
                                   const nmod_poly_mat_t pmat);

int _nmod_poly_mat_hnf_diagonal_lnz(nmod_poly_struct * diag,
                                    const nmod_poly_mat_t pmat,
                                    slong wp_thres,
                                    slong iter_dim,
                                    slong iter_thres);

int nmod_poly_mat_hnf_diagonal(nmod_poly_struct * diag,
                               const nmod_poly_mat_t pmat,
                               orientation_t orient);

// TODO mod det version (see e.g. Domich) ? quite often for nmod_poly_mat's,
// computing the determinant is not really easier than computing the HNF...
// --> YET once may imagine e.g. approximant/interpolant basis computation,
// where the determinant (or a multiple of it) is actually known, so if having
// it helps, why not? (still, for approximants/interpolants, one might as well
// compute them directly in HNF...)
// --> ALSO for algorithms easily split into ref+normalization, the second step
// could be done easily done mod det (of the pivot part if rank deficient), which
// should be interesting for algorithms having large degree growth (but one may
// want to avoid these anyway?)

/*------------------------------------------------------------*/
/* Computing weak Popov form                                  */
/*------------------------------------------------------------*/

slong _nmod_poly_mat_weak_popov_iter_submat_rowbyrow(nmod_poly_mat_t mat,
                                                        const slong * shift,
                                                        nmod_poly_mat_t tsf,
                                                        slong * det,
                                                        slong * pivind,
                                                        slong * rrp,
                                                        slong rstart,
                                                        slong cstart,
                                                        slong rdim,
                                                        slong cdim,
                                                        slong early_exit_zr,
                                                        orientation_t orient);

/* TODO support COL_LOWER, COL_UPPER
 * TODO currently only applies rowbyrow; try other strategies? */
NMOD_POLY_MAT_INLINE slong
nmod_poly_mat_weak_popov_iter(nmod_poly_mat_t mat,
                              const slong * shift,
                              nmod_poly_mat_t tsf,
                              slong * pivind,
                              slong * rrp,
                              orientation_t orient)
{
    return _nmod_poly_mat_weak_popov_iter_submat_rowbyrow(mat, shift, tsf, NULL, pivind, rrp, 0, 0, mat->r, mat->c, mat->r, orient);
}

slong nmod_poly_mat_ordered_weak_popov_iter(nmod_poly_mat_t mat,
                                            const slong * shift,
                                            nmod_poly_mat_t tsf,
                                            slong * pivind,
                                            slong * rrp,
                                            orientation_t orient);

/*------------------------------------------------------------*/
/* Computing Popov form from a weak Popov form                */
/*------------------------------------------------------------*/

slong nmod_poly_mat_popov_from_weak_popov(nmod_poly_mat_t mat,
                                          const slong * shift,
                                          nmod_poly_mat_t tsf,
                                          slong * pivind,
                                          orientation_t orient);

slong _nmod_poly_mat_popov_from_weak_popov(nmod_poly_mat_t mat,
                                           const slong * shift,
                                           nmod_poly_mat_t tsf,
                                           const slong * pivind,
                                           const slong * pivdeg,
                                           slong max_ops,
                                           orientation_t orient);

#ifdef __cplusplus
}
#endif

#endif // NMOD_POLY_MAT_FORMS_H
