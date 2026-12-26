/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <stdlib.h>  /* qsort */
#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>

#include "nmod_poly_mat_utils.h"
#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_arith.h"
#include "nmod_poly_mat_extra/impl.h"

#if __FLINT_VERSION < 3 || (__FLINT_VERSION == 3 && __FLINT_VERSION_MINOR < 3)
#  define MAT(i,j) (mat->rows[i] + j)
#  define TSF(i,j) (tsf->rows[i] + j)
#  define OTHER(i,j) (other->rows[i] + j)
#else
#  define MAT(i,j) (nmod_poly_mat_entry(mat, i, j))
#  define TSF(i,j) (nmod_poly_mat_entry(tsf, i, j))
#  define OTHER(i,j) (nmod_poly_mat_entry(other, i, j))
#endif

/**********************************************************************
*                          HELPER FUNCTIONS                          *
**********************************************************************/

/* res[i] += c * vec[i], where c_pr is the Shoup precomputation of c, or 0
 * (c is 0, 1 or -1, or the modulus has FLINT_BITS bits). For few entries, the
 * loop below, whose precomputation is shared by the entries of a row, is
 * faster than FLINT's function, which has its own for each call; the latter is
 * faster from 16 entries on (vectorized code), and from 4 on for moduli of at
 * most FLINT_BITS / 2 bits (one-word products, no precomputation) */
static inline void _addmul_precomp(nn_ptr res, nn_srcptr vec, slong len,
                                   ulong c, ulong c_pr, nmod_t mod)
{
    if (c_pr == 0 || len >= 16 || (len >= 4 && mod.norm >= FLINT_BITS / 2))
        _nmod_vec_scalar_addmul_nmod(res, vec, len, c, mod);
    else
        for (slong i = 0; i < len; i++)
            res[i] = _nmod_add(res[i], n_mulmod_shoup(c, vec[i], c_pr, mod.n), mod);
}

// Context: row-wise
// two "shifted weak Popov pivots" have been found in the same column j, i.e.
// j is the shift-pivot index of two distinct rows pi1 and pi2 (thus pi1 != pi2).
// Without loss of generality we assume deg [pi1,j] >= deg [pi2,j].
// -> use pi2,j to kill the leading term of pi1,j, and apply the
// corresponding transformation to the whole row pi1
// --> this is a "simple transformation of the first kind" (terminology from Mulders & Storjohann 2003)
//         mat[pi1,:] = mat[pi1,:] + cst * x**exp * mat[pi2,:]
// where cst = - leading_coeff(mat[pi1,j]) / leading_coeff(mat[pi2,j])
//   and exp = deg(mat[pi1,j]) - deg(mat[pi2,j])
// Complexity (field operations):
//  - for mat: sum_{jj = 0 ... mat->c-1} (deg(mat[pi2,jj]) + 1)
//             <=  mat->c * (rdeg(mat[pi2,:])+1)
//  - for other: sum_{jj = 0 ... other->c-1} (deg(other[pi2,jj]) + 1)
//             <=  other->c * (rdeg(other[pi2,:])+1)

// This variant takes inv_lc = 1 / leading_coeff(mat[pi2,j]) as input, so that
// callers can reuse it across collisions with the same pivot row; the
// function _atomic_solve_pivot_collision_rowwise below computes it.
static void _atomic_solve_pivot_collision_rowwise_inv(nmod_poly_mat_t mat, nmod_poly_mat_t other,
                                                      slong pi1, slong pi2, slong j, ulong inv_lc)
{
    const nmod_t mod = MAT(pi1, j)->mod;
    // compute exp = deg(mat[pi1,j]) - deg(mat[pi2,j])
    const slong exp = MAT(pi1, j)->length - MAT(pi2, j)->length;
    // compute cst = - leading_coeff(mat[pi1,j]) / leading_coeff(mat[pi2,j])
    ulong cst = nmod_mul(MAT(pi1, j)->coeffs[MAT(pi1, j)->length -1], inv_lc, mod);
    cst = nmod_neg(cst, mod);
    const ulong cst_pr = (NMOD_BITS(mod) != FLINT_BITS && cst > 1 && cst != mod.n - 1)
                         ? _nmod_mulmod_precomp_shoup(cst, mod) : 0;
    // update the row pi1 (nothing to do for the zero entries of the row pi2)
    for (slong jj = 0; jj < mat->c; jj++)
    {
        if (nmod_poly_is_zero(MAT(pi2, jj)))
            continue;
        const slong len = MAT(pi2, jj)->length + exp;
        nmod_poly_fit_length(MAT(pi1, jj), len);
        if (len > MAT(pi1, jj)->length)
        {
            _nmod_vec_zero(MAT(pi1, jj)->coeffs + MAT(pi1, jj)->length, len - MAT(pi1, jj)->length);
            _nmod_poly_set_length(MAT(pi1, jj), len);
        }
        _addmul_precomp(MAT(pi1, jj)->coeffs+exp, MAT(pi2, jj)->coeffs, MAT(pi2, jj)->length, cst, cst_pr, mod);
        _nmod_poly_normalise(MAT(pi1, jj));
    }
    // update the row pi1 of other
    if (other) for (slong jj = 0; jj < other->c; jj++)
    {
        if (nmod_poly_is_zero(OTHER(pi2, jj)))
            continue;
        const slong len = OTHER(pi2, jj)->length + exp;
        nmod_poly_fit_length(OTHER(pi1, jj), len);
        if (len > OTHER(pi1, jj)->length)
        {
            _nmod_vec_zero(OTHER(pi1, jj)->coeffs + OTHER(pi1, jj)->length, len - OTHER(pi1, jj)->length);
            _nmod_poly_set_length(OTHER(pi1, jj), len);
        }
        _addmul_precomp(OTHER(pi1, jj)->coeffs+exp, OTHER(pi2, jj)->coeffs, OTHER(pi2, jj)->length, cst, cst_pr, mod);
        _nmod_poly_normalise(OTHER(pi1, jj));
    }
}

void _atomic_solve_pivot_collision_rowwise(nmod_poly_mat_t mat, nmod_poly_mat_t other,
                                           slong pi1, slong pi2, slong j)
{
    const ulong inv = n_invmod(MAT(pi2, j)->coeffs[MAT(pi2, j)->length -1], mat->modulus);
    _atomic_solve_pivot_collision_rowwise_inv(mat, other, pi1, pi2, j, inv);
}

// Context: row-wise
// reduce entry mat[ii,j] against pivot entry which is at mat[i,j],
// applying the corresponding operation to the whole row ii of mat and the
// corresponding row ii of other
// u, v are used as temporaries and must be already initialized
// other == NULL or other is another matrix with the same modulus (it must have a row ii)
// Complexity: 0 if deg(mat[ii,j]) < deg(mat[i,j]), otherwise:
//    . divrem: M(deg(mat[i,j]))
//    . for mat: sum_{jj = 0 .. j-1 and j+1 ... mat->c-1} M(deg(mat[ii,j]) - deg(mat[i,j]) + deg(mat[i,jj]))
//        <=     (mat->c - 1) * M(deg(mat[ii,j]) - deg(mat[i,j]) + rdeg(mat[i,:]))
//    . for other: sum_{jj = 0 ... other->c-1} M(deg(mat[ii,j]) - deg(mat[i,j]) + deg(other[i,jj]))
//        <=     other->c * M(deg(mat[ii,j]) - deg(mat[i,j]) + rdeg(other[i,:]))
void _reduce_against_pivot_general_rowwise(nmod_poly_mat_t mat, nmod_poly_mat_t other,
                                   slong i, slong j, slong ii,
                                   nmod_poly_t u, nmod_poly_t v)
{
    if (MAT(ii, j)->length >= MAT(i, j)->length)
    {
        // division with remainder: [ii,j] = pivot * u + v
        nmod_poly_divrem(u, v, MAT(ii, j), MAT(i, j));
        // replace [ii,j] by remainder
        nmod_poly_swap(MAT(ii, j), v);
        // apply same transformation on rest of the row: row_ii <- row_ii - u * row_i
        nmod_poly_neg(u, u);
        for (slong jj = 0; jj < j; jj++)
        {
            nmod_poly_mul(v, u, MAT(i, jj));
            nmod_poly_add(MAT(ii, jj), MAT(ii, jj), v);
        }
        for (slong jj = j+1; jj < mat->c; jj++)
        {
            nmod_poly_mul(v, u, MAT(i, jj));
            nmod_poly_add(MAT(ii, jj), MAT(ii, jj), v);
        }
        // apply same transformation on row ii of other
        if (other)
        {
            for (slong jj = 0; jj < other->c; jj++)
            {
                nmod_poly_mul(v, u, OTHER(i, jj));
                nmod_poly_add(OTHER(ii, jj), OTHER(ii, jj), v);
            }
        }
    }
}


// Context: row-wise
// . normalize pivot entry in given row of mat, applying the corresponding
// operation to the whole row of mat and the corresponding row of other
// . return the constant used for normalization
// (i,j) is position of the pivot entry
// other == NULL or other is another matrix with the same modulus
// Complexity: if already monic, 0, otherwise:
//    . for mat: sum_{jj = 0 ... mat->c-1} deg(mat[i,jj])
//          <= mat->c * rdeg(mat[i,:])
//    . for other: sum_{jj = 0 ... other->c-1} deg(other[i,jj])
//          <= other->c * rdeg(other[i,:])
ulong _normalize_pivot_general_rowwise(nmod_poly_mat_t mat, nmod_poly_mat_t other, slong i, slong j)
{
    if (nmod_poly_is_monic(MAT(i, j)))
        return 1UL;
    else
    {
        ulong inv = n_invmod(MAT(i, j)->coeffs[MAT(i, j)->length - 1], MAT(i, j)->mod.n);
        for (slong jj = 0; jj < mat->c; jj++)
            _nmod_vec_scalar_mul_nmod(MAT(i, jj)->coeffs, MAT(i, jj)->coeffs, MAT(i, jj)->length, inv, MAT(i, jj)->mod);
        if (other)
            for (slong jj = 0; jj < other->c; jj++)
                _nmod_vec_scalar_mul_nmod(OTHER(i, jj)->coeffs, OTHER(i, jj)->coeffs, OTHER(i, jj)->length, inv, OTHER(i, jj)->mod);
        return inv;
    }
}


/**********************************************************************
*                     weak Popov form algorithms                     *
**********************************************************************/

// Introduce rows one after another, only adding next one when current matrix
// is already in shift-ordered weak Popov form. Track the number rk of added
// rows, and the number zr of encountered zero rows. Consequence: at any
// moment, we have encountered rk+zr rows, the zr zero ones have been put at
// the bottom of the matrix, and the rk ones are at the top, with the rk-1
// first ones being full rank and in weak Popov form, and the rk-th one being
// the one we are currently working on.
//
// Therefore in the currently considered submatrix there can be at most one
// pivot collision, and up to swapping the two involved rows (among which is
// rk), we ensure that the atomic collision transformation is modifying row rk.
// This transformation will either keep a collision at the same column, or move
// a pivot resulting to another single collision, or move a pivot but not
// resulting in a collision. After sufficiently many steps, we must end up in
// the last situation (see Mulders and Storjohann for proofs and bounds), which
// splits in two cases: either the rk-th row is zero (we put it at the bottom
// and increment zr) or the rk-th row provides a new pivot (we leave it here
// and increment rk).
//
// In this row-by-row framework, the strategy for pivot collision selection is
// imposed, there is actually no choice.
//
// This applies the algorithm to the submatrix mat[rstart:rstart+rdim,cstart:cstart+cdim],
// called submat below. The left unimodular transformations are applied to the whole
// of mat[rstart:rstart+rdim,:], i.e. not restricting the columns to those of submat.
// tsf must be NULL or have at least rstart+rdim rows, the transformation will
// be applied to its rows rstart:rstart+rdim.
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
                                                     orientation_t orient)
{
    if (rdim == 0 || cdim == 0)
        return 0;

    const slong zpiv = (orient == ROW_LOWER) ? -1 : cdim;

    // number of found pivots (i.e., rank), and number of found zero rows
    slong rk = 0;
    slong zr = 0;
    // All along, rdim == rk + zr + number of rows that remained to be processed
    // Also, we will ensure that pivind[:rk] remains correct (pivot index of
    // current submat[:rk,:]), and pivind[rdim-zr:rdim] is correct as well
    // (pivot index of the zr zero rows at the bottom of current submatrix)

    // -> pivot_row[j] is either -1 (not among the pivots discovered so far)
    // or is the index (in submatrix) of the row with pivot j
    // -> cache of inverses of pivot leading coefficients, indexed by row of
    // submat: lc_inv[i] is the inverse of lc_val[i] (lc_val[i] == 0 means no
    // cached value); always checked against the current coefficient
    slong * pivot_row = flint_malloc(cdim * sizeof(slong) + 2 * rdim * sizeof(ulong));
    ulong * lc_val = (ulong *) (pivot_row + cdim);
    ulong * lc_inv = lc_val + rdim;
    for (slong i = 0; i < cdim; i++)
        pivot_row[i] = -1L;
    for (slong i = 0; i < rdim; i++)
        lc_val[i] = 0;

    slong pivdeg; // will be used to store pivot degrees

    while (rk + zr < rdim && zr < early_exit_zr)
    {
        // consider row rk of current matrix (corresponds to row rk+zr of initial matrix)
        // compute its pivot index
        _nmod_poly_vec_pivot_profile(pivind+rk, &pivdeg, nmod_poly_mat_entry(mat, rstart+rk, cstart), shift, cdim, orient);
        if (pivind[rk] == zpiv)
        {
            // row is zero: rotate to put it last, increment zr and go to next row
            _nmod_poly_mat_rotate_rows_upward(mat, NULL, rstart+rk, rstart+rdim-1);
            if (tsf) _nmod_poly_mat_rotate_rows_upward(tsf, NULL, rstart+rk, rstart+rdim-1);
            if (det && (rdim-1-rk) % 2 == 1) *det = - *det;
            zr++;
        }
        else if (pivot_row[pivind[rk]] == -1)
        {
            // row provides new pivot: update pivot_row, increment rk and go to next row
            pivot_row[pivind[rk]] = rk;
            if (rrp) rrp[rk] = rk+zr;
            rk++;
        }
        else
        {
            // pivind[rk] == pivind[pi]: pivot collision, let's actually do some work
            slong pi = pivot_row[pivind[rk]];
            // column of mat holding the two pivots (pivind is relative to submat)
            const slong j = cstart + pivind[rk];
            // see who has greatest pivot degree, and swap accordingly
            // (note that this does not disturb the row rank profile)
            if (pivdeg < nmod_poly_degree(MAT(rstart+pi, j)))
            {
                nmod_poly_mat_swap_rows(mat, NULL, rstart+pi, rstart+rk);
                if (tsf) nmod_poly_mat_swap_rows(tsf, NULL, rstart+pi, rstart+rk);
                if (det && pi != rk) *det = - *det;
            }

            // perform atomic collision solving:
            //    mat[rstart+rk,:] = mat[rstart+rk,:] + cst * x**exp * mat[rstart+pi,:]
            const nmod_poly_struct * piv = MAT(rstart+pi, j);
            const ulong lc = piv->coeffs[piv->length - 1];
            if (lc_val[pi] != lc)
            {
                lc_val[pi] = lc;
                lc_inv[pi] = n_invmod(lc, mat->modulus);
            }
            _atomic_solve_pivot_collision_rowwise_inv(mat, tsf, rstart+rk, rstart+pi, j, lc_inv[pi]);
        }
    }

    flint_free(pivot_row);

    if (zr >= early_exit_zr)
        return -rk;
    else
        return rk;
}

slong nmod_poly_mat_ordered_weak_popov_iter(nmod_poly_mat_t mat,
                                            const slong * shift,
                                            nmod_poly_mat_t tsf,
                                            slong * pivind,
                                            slong * rrp,
                                            orientation_t orient)
{
    slong rk = _nmod_poly_mat_weak_popov_iter_submat_rowbyrow(mat, shift, tsf, NULL, pivind, rrp, 0, 0, mat->r, mat->c, mat->r, orient);

    slong * perm = flint_malloc(mat->r * sizeof(slong));
    _nmod_poly_mat_permute_rows_by_sorting_vec(mat, rk, pivind, perm);
    if (tsf)
        nmod_poly_mat_permute_rows(tsf, perm, NULL);
    flint_free(perm);
    return rk;
}


/**********************************************************************
*                  Popov form from a weak Popov form                 *
**********************************************************************/

/* Context: row-wise, mat k x m in shift-weak Popov form (no zero row), with
 * pivot index pivind and pivot degree pivdeg. Let Q be the shift-Popov form
 * of its row space: Q has the same pivot profile and mat = U Q for a
 * unimodular U. On the pivot columns, mat_pi = U Q_pi, where Q_pi has
 * (-pivdeg)-row degree 0 and (-pivdeg)-leading matrix the identity, so that
 * by the predictable-degree property rdeg_{-pivdeg}(mat_pi) = rdeg(U).
 *
 * - If mat_pi has (-pivdeg)-row degree 0, U is constant, equal to the
 *   (-pivdeg)-leading matrix of mat_pi, and Q = U^(-1) mat.
 * - Otherwise, rows are reduced by simple transformations (Mulders and
 *   Storjohann 2003), in the order of increasing shift-row degree, ties by
 *   pivot index increasing (ROW_LOWER) or decreasing (ROW_UPPER): row i must
 *   only be reduced against the rows before it, since its entries in the
 *   pivot columns of the rows after it already have degree less than their
 *   pivot degree. Row i is reduced level by level, from its excess (the
 *   degree of row i of U) down to 0: cancelling the coefficient of degree
 *   pivdeg[j] + e of mat[i,pivind[j]] with x^e row j (already reduced, with
 *   a monic pivot) only adds terms of lower excess.
 * For this structure of U and this iterative normalization, unshifted, see
 * e.g. Section 2 of S. Sarkar and A. Storjohann, Normalization of row reduced
 * matrices, ISSAC 2011. */

typedef struct
{
    slong key;  /* shift-row degree */
    slong piv;  /* pivot index, negated for ROW_UPPER */
    slong idx;
}
_popov_order_struct;

static int _popov_order_cmp(const void * a, const void * b)
{
    const _popov_order_struct * x = a;
    const _popov_order_struct * y = b;
    if (x->key != y->key)
        return (x->key > y->key) - (x->key < y->key);
    return (x->piv > y->piv) - (x->piv < y->piv);
}

#define _PIV(i) ((pivind != NULL) ? pivind[(i)] : (i))

slong _nmod_poly_mat_popov_from_weak_popov(nmod_poly_mat_t mat,
                                           const slong * shift,
                                           nmod_poly_mat_t tsf,
                                           const slong * pivind,
                                           const slong * pivdeg,
                                           slong max_ops,
                                           orientation_t orient)
{
    const slong k = mat->r;
    /* the pivot columns: mat itself if the pivots are on the diagonal */
    const int view = (pivind != NULL || mat->c != k);
    slong * mdeg, * exc;
    slong emax = 0;
    nmod_poly_mat_t piv_view;
    const nmod_poly_mat_struct * piv_cols = mat;

    if (k == 0)
        return 0;

    mdeg = flint_malloc(2 * k * sizeof(slong));
    exc = mdeg + k;
    for (slong j = 0; j < k; j++)
        mdeg[j] = -pivdeg[j];

    /* excess of each row: the (-pivdeg)-row degree of the pivot columns */
    if (view)
    {
        _nmod_poly_mat_view_init_submatrix(piv_view, mat, NULL, k, pivind, k);
        piv_cols = piv_view;
    }
    nmod_poly_mat_row_degree(exc, piv_cols, mdeg);
    for (slong i = 0; i < k; i++)
        emax = FLINT_MAX(emax, exc[i]);

    if (emax == 0)
    {
        /* constant transformation (the identity if mat is already Popov) */
        nmod_mat_t L, Linv;
        nmod_mat_init(L, k, k, mat->modulus);
        nmod_poly_mat_leading_matrix(L, piv_cols, mdeg, ROW_LOWER);
        if (view)
            _nmod_poly_mat_view_clear(piv_view);
        if (!nmod_mat_is_one(L))
        {
            nmod_mat_init(Linv, k, k, mat->modulus);
            if (!nmod_mat_inv(Linv, L))
                flint_throw(FLINT_ERROR, "nmod_poly_mat_popov_from_weak_popov: "
                            "singular leading matrix (input not in weak Popov form)\n");
            nmod_poly_mat_mul_left_nmod_mat(mat, Linv, mat);
            if (tsf != NULL)
                nmod_poly_mat_mul_left_nmod_mat(tsf, Linv, tsf);
            nmod_mat_clear(Linv);
        }
        nmod_mat_clear(L);
        flint_free(mdeg);
        return 0;
    }
    if (view)
        _nmod_poly_mat_view_clear(piv_view);

    /* simple transformations, rows in the order of (shift-row degree, pivot) */
    {
        _popov_order_struct * ord = flint_malloc(k * sizeof(_popov_order_struct));

        for (slong i = 0; i < k; i++)
        {
            ord[i].key = pivdeg[i] + (shift ? shift[_PIV(i)] : 0);
            ord[i].piv = (orient == ROW_UPPER) ? -_PIV(i) : _PIV(i);
            ord[i].idx = i;
        }
        qsort(ord, k, sizeof(_popov_order_struct), _popov_order_cmp);

        if (max_ops >= 0)
        {
            /* estimated coefficient operations: sum over rows of
             * (excess + 1) times the lengths of the rows before it */
            double ops = 0.0, before = 0.0;
            for (slong t = 0; t < k; t++)
            {
                const slong i = ord[t].idx;
                ops += (exc[i] + 1) * before;
                for (slong c = 0; c < mat->c; c++)
                    before += MAT(i, c)->length;
            }
            if (ops > (double) max_ops)
            {
                flint_free(ord);
                flint_free(mdeg);
                return -1;
            }
        }

        for (slong t = 0; t < k; t++)
        {
            const slong i = ord[t].idx;
            for (slong e = exc[i]; e >= 0; e--)
                for (slong u = 0; u < t; u++)
                {
                    const slong j = ord[u].idx;
                    if (nmod_poly_degree(MAT(i, _PIV(j))) == pivdeg[j] + e)
                        _atomic_solve_pivot_collision_rowwise_inv(mat, tsf, i, j, _PIV(j), UWORD(1));
                }
            _normalize_pivot_general_rowwise(mat, tsf, i, _PIV(i));
        }

        flint_free(ord);
    }

    flint_free(mdeg);
    return emax;
}

#undef _PIV

static slong
_nmod_poly_mat_popov_from_weak_popov_rowwise(nmod_poly_mat_t mat,
                                             const slong * shift,
                                             nmod_poly_mat_t tsf,
                                             slong * pivind,
                                             orientation_t orient)
{
    const slong k = mat->r;
    slong * piv = (pivind != NULL) ? pivind : flint_malloc((k + 1) * sizeof(slong));
    slong * pdeg = flint_malloc((k + 1) * sizeof(slong));
    slong emax;

    nmod_poly_mat_pivot_profile(piv, pdeg, mat, shift, orient);
    emax = _nmod_poly_mat_popov_from_weak_popov(mat, shift, tsf, piv, pdeg, -1, orient);

    /* rows by increasing pivot index */
    {
        slong i = 1;
        while (i < k && piv[i - 1] < piv[i])
            i++;
        if (i < k)
        {
            slong * perm = flint_malloc(k * sizeof(slong));
            _nmod_poly_mat_permute_rows_by_sorting_vec(mat, k, piv, perm);
            if (tsf != NULL)
                nmod_poly_mat_permute_rows(tsf, perm, NULL);
            flint_free(perm);
        }
    }

    flint_free(pdeg);
    if (pivind == NULL)
        flint_free(piv);
    return emax;
}

/* the transpose of src in dst, of dimensions src->c x src->r, by swapping
 * the entries: src receives the former entries of dst */
static void
_nmod_poly_mat_transpose_swap(nmod_poly_mat_t dst, nmod_poly_mat_t src)
{
    for (slong i = 0; i < src->r; i++)
        for (slong j = 0; j < src->c; j++)
            nmod_poly_swap(nmod_poly_mat_entry(dst, j, i), nmod_poly_mat_entry(src, i, j));
}

slong nmod_poly_mat_popov_from_weak_popov(nmod_poly_mat_t mat,
                                          const slong * shift,
                                          nmod_poly_mat_t tsf,
                                          slong * pivind,
                                          orientation_t orient)
{
    slong emax;
    nmod_poly_mat_t matt, tsft;

    if (orient == ROW_LOWER || orient == ROW_UPPER)
        return _nmod_poly_mat_popov_from_weak_popov_rowwise(mat, shift, tsf, pivind, orient);

    /* column-wise: transposition, COL_UPPER <-> ROW_LOWER, COL_LOWER <-> ROW_UPPER;
     * the entries are moved, not copied */
    nmod_poly_mat_init(matt, mat->c, mat->r, mat->modulus);
    _nmod_poly_mat_transpose_swap(matt, mat);
    if (tsf != NULL)
    {
        nmod_poly_mat_init(tsft, tsf->c, tsf->r, tsf->modulus);
        _nmod_poly_mat_transpose_swap(tsft, tsf);
    }
    emax = _nmod_poly_mat_popov_from_weak_popov_rowwise(matt, shift, (tsf != NULL) ? tsft : NULL, pivind,
                                                         (orient == COL_UPPER) ? ROW_LOWER : ROW_UPPER);
    _nmod_poly_mat_transpose_swap(mat, matt);
    nmod_poly_mat_clear(matt);
    if (tsf != NULL)
    {
        _nmod_poly_mat_transpose_swap(tsf, tsft);
        nmod_poly_mat_clear(tsft);
    }
    return emax;
}
