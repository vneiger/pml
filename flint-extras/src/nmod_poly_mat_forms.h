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

/** \brief Shifted reduced forms and shifted normal forms of univariate
 * polynomial matrices with coefficients in `nmod`
 *
 * \file nmod_poly_mat_utils.h
 * \version 0.3
 * \date 2023-11-20
 *
 * - Basic functions to deal with shifted reduced and shifted normal forms of
 *   polynomials matrices: test if a matrix is in some given form, compute
 *   shifted row/column degrees and shifted pivot degrees, compute shifted
 *   leading matrix.
 *
 * - Functions for computing shifted reduced and shifted normal forms of
 *   polynomial matrices.
 *
 */

#include "pml.h"
#include <flint/fmpz_types.h> // for fmpz_mat (degree matrix)
#include <flint/nmod_poly_mat.h> // fmpz_types not enough, need NMOD_POLY_MAT_INLINE

#ifdef __cplusplus
extern "C" {
#endif


/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* ENUMS: FORMS AND ORIENTATION                               */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** Shifted reduced forms of polynomial matrices.
 *
 * \enum poly_mat_form_t
 *
 * Note that the assigned numbers follow the "strength" of these forms:
 * - 0<1<2<3<4: Popov implies ordered weak Popov, which implies weak Popov,
 *   which implies reduced.
 * - 0<5<6: Hermite implies echelon.
 */
typedef enum
{
    NONE = 0, /**< Arbitrary matrix, no specific form */
    REDUCED = 1, /**< Matrix in (shifted) reduced form */
    WEAK_POPOV = 2, /**< Matrix in (shifted) weak Popov form */
    ORD_WEAK_POPOV = 3, /**< Matrix in (shifted) ordered weak Popov form */
    POPOV = 4, /**< Matrix in (shifted) Popov form */
    ECHELON = 5, /**< Matrix in echelon form */
    HERMITE = 6, /**< Matrix in Hermite form */
} poly_mat_form_t;

/**
 * \enum orientation_t
 * \anchor orientation
 * \brief Whether to focus on row space or on column space of a polynomial matrix,
 * and whether to consider upper or lower forms.
 *
 * Row-wise: focus on row space, work with left unimodular transformation.
 *
 * Column-wise: focus on columns space, work with right unimodular
 * transformation.
 *
 * ROW_LOWER and COL_UPPER are related by means of matrix transposition.
 * ROW_LOWER and ROW_UPPER are related by means of inverting both rows
 * and columns (i.e. pre- and post-multiplying by the antidiagonal identity
 * matrix).
 *
 * More details regarding shifted forms (see @ref MatrixForms):
 *
 * Upper: shifted weak Popov form means leading matrix in upper echelon form;
 * for row-wise this means pivot is the leftmost entry of largest shifted
 * degree in a row (or, for Hermite form, leftmost nonzero entry), and for
 * column-wise this means pivot is the bottommost entry of largest shifted
 * degree in a column (or, for Hermite form, bottommost nonzero entry).
 *
 * Lower: shifted weak Popov form means leading matrix in lower echelon form;
 * for row-wise this means pivot is the rightmost entry of largest shifted
 * degree in a row (or, for Hermite form, rightmost nonzero entry) and for
 * column-wise this means pivot is the topmost entry of largest shifted degree
 * in a column (or, for Hermite form, topmost nonzero entry).
 */
typedef enum
{
    COL_UPPER = 0,
    COL_LOWER = 1,
    ROW_UPPER = 2,
    ROW_LOWER = 3,
} orientation_t;



/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* (SHIFTED) ROW/COLUMN DEGREE                                */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name (Shifted) row and column degree
 * \anchor RowAndColumnDegrees
 *
 * The degree of a (row or column) vector is the maximum of the degrees of the
 * entries of this vector; by convention, it is -1 if the vector is zero.  The
 * _row degree_ of a matrix is the tuple of the degrees of its rows, and
 * similarly the _column degree_ of a matrix is the tuple of the degrees of its
 * columns.
 *
 * In this context, a shift is a tuple of signed integers. For a given `shift`
 * of length `m`, the <em>`shift`-degree</em> of a (row or column) vector
 * `pvec` of length `m` is the maximum of the degrees of the entries of that
 * vector to which we add the corresponding shift entry, that is, the maximum
 * of `deg(pvec[i]) + shift[i]` for `0 <= i < m`. By convention, this is
 * `min(shift)-1` if the vector is zero, thus ensuring that the `shift`-degree
 * of a nonzero vector is always strictly larger than the `shift`-degree of the
 * zero vector.
 *
 * Then, the <em>`shift`-row degree</em> of a polynomial matrix is the tuple of
 * `shift`-degrees of its rows, and similarly the <em>`shift`-column
 * degree</em> is the tuple of `shift`-degrees of its columns.
 *
 * In particular, for the zero shift `shift = [0,...,0]`, these notions of
 * shifted degree of a vector and of shifted row/column degree of a matrix
 * coincide with the usual non-shifted notions defined above.
 *
 * The functions below which involve a `shift` among its parameters do not
 * check whether `shift` has the right length. Most functions accept that
 * `NULL` is provided as input for the shift, this is understood as the uniform
 * shift `[0,...,0]` of the right length.
 *
 * \anchor IntegerSizes
 * <b>Size of the integers.</b> Degrees, shifts, orders and degree bounds are
 * `slong` values, and PML computes with them in `slong` arithmetic, without
 * checking for overflow. Degrees of polynomials which are actually stored are
 * bounded by their lengths, hence by the available memory: they are always far
 * below `WORD_MAX` in practice, and this is assumed throughout PML. On the
 * other hand, shift entries, as well as orders and degree bounds given as
 * input, may be arbitrary `slong` values. Functions document a condition on
 * these values which ensures that no overflow occurs (often a simple
 * sufficient condition, with some margin). These conditions are assumed to
 * hold and are not checked: if they do not hold, the behaviour is undefined
 * (signed integer overflow).
 *
 * For the functions of this group, the condition is `|shift[j]| + deg(pmat) <
 * WORD_MAX` for all `j`: it ensures that `deg(pmat[i,j]) + shift[j]`,
 * `shift[j] - 1` (for zero entries) and `min(shift) - 1` (for zero vectors) are
 * computed without overflow. Note that the `shift`-degree of a vector is
 * smaller than `min(shift)` if and only if this vector is zero; the number of
 * nonzero rows or columns is also given by the return value of the functions.
 */
//@{

/** Computes the `shift`-row degree `rdeg` of a polynomial matrix `pmat` (see
 * @ref RowAndColumnDegrees). The result `rdeg` must be already initialized
 * with length (at least) the number of rows of `mat`. The shift `shift`
 * must be `NULL` or have (at least) as many elements as the number of columns
 * of `mat`. Return value: the number of nonzero rows of `mat`.
 */
ulong nmod_poly_mat_row_degree(slong *rdeg,
                               const nmod_poly_mat_t mat,
                               const slong * shift);

/** Same as `nmod_poly_mat_row_degree`, except that zero rows are given
 * degree 0 (or `min(shift)`) instead of -1 (or `min(shift)-1`).
 */
ulong nmod_poly_mat_row_degree_zero(slong *rdeg,
                                    const nmod_poly_mat_t mat,
                                    const slong * shift);

/** Computes the `shift`-column degree `cdeg` of a polynomial matrix `pmat`
 * (see @ref RowAndColumnDegrees). The result `cdeg` must be already initialized
 * with length (at least) the number of column of `mat`. The shift `shift` must
 * have (at least) as many elements as the number of rows of `mat`. Return
 * value: the number of nonzero columns of `mat`.
 */
ulong nmod_poly_mat_column_degree(slong *cdeg,
                                  const nmod_poly_mat_t mat,
                                  const slong * shift);

/** Same as `nmod_poly_mat_column_degree`, except that zero columns are given
 * degree 0 (or `min(shift)`) instead of -1 (or `min(shift)-1`).
 */
ulong nmod_poly_mat_column_degree_zero(slong *cdeg,
                                       const nmod_poly_mat_t mat,
                                       const slong * shift);

/** Computes the sum `sum` of the entries of the `shift`-row degree of `mat`,
 * as given by ::nmod_poly_mat_row_degree_zero (in particular, a zero row
 * contributes `0`, or `min(shift)`). The shift `shift` must be `NULL` or
 * have (at least) as many elements as the number of columns of `mat`. Return
 * value: the number of nonzero rows of `mat`. Size of the integers: in
 * addition to the condition of this group, it is assumed that `mat->r *
 * (max(|shift|) + deg(mat) + 1) < WORD_MAX`, so that the sum does not
 * overflow.
 */
ulong nmod_poly_mat_row_degree_sum(slong * sum,
                                   const nmod_poly_mat_t mat,
                                   const slong * shift);

/** Computes the sum `sum` of the entries of the `shift`-column degree of
 * `mat`, as given by ::nmod_poly_mat_column_degree_zero (in particular, a zero
 * column contributes `0`, or `min(shift)`). The shift `shift` must be
 * `NULL` or have (at least) as many elements as the number of rows of `mat`.
 * Return value: the number of nonzero columns of `mat`. Size of the
 * integers: in addition to the condition of this group, it is assumed that
 * `mat->c * (max(|shift|) + deg(mat) + 1) < WORD_MAX`, so that the sum does
 * not overflow.
 */
ulong nmod_poly_mat_column_degree_sum(slong * sum,
                                      const nmod_poly_mat_t mat,
                                      const slong * shift);

//@} // doxygen group: (Shifted) row and column degree

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* (SHIFTED) PIVOT INDEX/DEGREE                               */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name (Shifted) pivot index and pivot degree
 * \anchor Pivots
 *
 * Four orientations are possible, see @ref orientation_t. Here we describe
 * shifted pivot index, degree, and pivot profile assuming orientation row-wise
 * and lower (ROW_LOWER). The translation of these definitions to the other
 * cases is straightforward.
 *
 * For a given shift and a given polynomial row vector, its _shifted pivot
 * index_ is the largest index corresponding to an entry which reaches the
 * shifted degree of the vector, and its _shifted pivot degree_ is the degree
 * of that entry (without adding the shift entry). By convention, both the
 * shifted pivot index and the shifted pivot degree of a zero vector are -1.
 *
 * Then, the shifted pivot index (resp. degree) of a polynomial matrix
 * is the tuple of the shifted pivot indices (resp. degrees) of the rows of
 * this matrix.
 *
 * The shifted pivot profile consists of both the shifted pivot index and the
 * shifted pivot degree.
 *
 * The functions below which involve a `shift` among its parameters do not
 * check whether `shift` has the right length. Most functions accept that
 * `NULL` is provided as input for the shift, this is understood as the uniform
 * shift `[0,...,0]` of the right length.
 *
 * Note: for ROW_UPPER/COLUMN_LOWER, the zero vector has pivot index equal to
 * the length of this vector.
 *
 * Size of the integers (see @ref IntegerSizes): these functions compute
 * shifted degrees `deg(pmat[i,j]) + shift[j]`, and assume the same condition
 * as in @ref RowAndColumnDegrees, that is, `|shift[j]| + deg(pmat) < WORD_MAX`
 * for all `j`.
 */
//@{

/** Computes the `shift`-pivot index (stored in integer `pivind`) and
 * `shift`-pivot degree (stored in integer `pivdeg`) of a given vector `vec`
 * (see @ref Pivots). In the unshifted case, `pivdeg` coincides with the degree
 * of this vector. Returns 0 if vector is zero, 1 otherwise. */
ulong _nmod_poly_vec_pivot_profile(slong * pivind,
                                   slong * pivdeg,
                                   const nmod_poly_struct * vec,
                                   const slong * shift,
                                   slong len,
                                   orientation_t orient);

/** Computes the `shift`-pivot index `pivind` of a polynomial matrix `mat` (see
 * @ref Pivots). Returns the number of nonzero rows or columns (depending on
 * orientation).
 * \todo for some orientations this uses (shallow) column copies, is it worth
 * trying to avoid that?
 **/
ulong nmod_poly_mat_pivot_index(slong *pivind,
                                const nmod_poly_mat_t mat,
                                const slong * shift,
                                orientation_t orient);

/** Computes the row-wise `shift`-pivot index `pivind` and `shift`-pivot degree
 * `pivdeg` of a polynomial matrix `mat` (see @ref Pivots). In the unshifted
 * case, `pivdeg` coincides with the row or column degree of `mat` (depending
 * on column-wise/row-wise orientation). Returns the number of nonzero rows or
 * columns (depending on orientation). */
ulong nmod_poly_mat_pivot_profile(slong * pivind,
                                  slong * pivdeg,
                                  const nmod_poly_mat_t mat,
                                  const slong * shift,
                                  orientation_t orient);

//@} // doxygen group: (Shifted) pivot index and pivot degree

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* ECHELON PIVOT INDEX/DEGREE                                 */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name Echelon pivot index and pivot degree
 * \anchor EchelonPivots
 *
 * For a given polynomial row vector, its _lower (resp. upper) echelon pivot
 * index_ is the index of its rightmost (resp. leftmost) nonzero entry, and its
 * _lower (resp. upper) pivot degree_ is the degree of that nonzero entry. By
 * convention, for a zero row vector of length `n`, the lower (resp. upper)
 * echelon pivot index is `-1` (resp. `n`), and the lower (resp. upper) echelon
 * pivot degree is `-1`.
 *
 * For a given polynomial column vector, its _lower (resp. upper) echelon pivot
 * index_ is the index of its topmost (resp. bottommost) nonzero entry, and its
 * _lower (resp. upper) pivot degree_ is the degree of that nonzero entry.  By
 * convention, for a zero column vector of length `n`, the lower (resp.  upper)
 * echelon pivot index is `n` (resp. `-1`), and the lower (resp. upper) echelon
 * pivot degree is `-1`.
 *
 * Then, the row-wise lower echelon pivot index (resp. degree) of a polynomial
 * matrix is the tuple of the lower echelon pivot indices (resp. degrees) of
 * the rows of this matrix. The three other variants (column-wise / upper) are
 * defined similarly.
 *
 * For a given orientation, the echelon pivot profile consists of both the
 * echelon pivot index and the echelon pivot degree.
 */
//@{

/** Computes the echelon pivot index `pivind` of a polynomial matrix `mat` (see
 * @ref EchelonPivots). */
void nmod_poly_mat_echelon_pivot_index(slong * pivind,
                                       const nmod_poly_mat_t mat,
                                       orientation_t orient);

/** Computes the echelon pivot profile `pivind`, `pivdeg` of a polynomial
 * matrix `mat` (see @ref EchelonPivots). */
void nmod_poly_mat_echelon_pivot_profile(slong * pivind,
                                         slong * pivdeg,
                                         const nmod_poly_mat_t mat,
                                         orientation_t orient);

//@} // doxygen group: echelon pivot index and pivot degree


/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* (SHIFTED) DEGREE MATRIX                                    */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name (Shifted) degree matrix
 * \anchor DegreeMatrix
 *
 * The _degree matrix_ of an `m x n` polynomial matrix `pmat` is the integer
 * matrix of dimensions `m x n` whose entry `(i,j)` is the degree of the entry
 * `(i,j)` of `pmat`. We recall that by convention, the zero polynomial has
 * degree -1.
 *
 * For a given shift `shift` of length `n`, the row-wise `shift`-degree matrix
 * of `pmat` is the `m x n` integer matrix whose entry `(i,j)` is
 * `deg(pmat[i][j]) + shift[j]` if `pmat[i][j]` is nonzero, and `shift[j]-1`
 * otherwise. For a given shift `shift` of length `m`, the column-wise
 * `shift`-degree matrix of `pmat` is the `m x n` integer matrix whose entry
 * `(i,j)` is `deg(pmat[i][j]) + shift[i]` if `pmat[i][j]` is nonzero, and
 * `shift[i]-1` otherwise.
 *
 * Size of the integers (see @ref IntegerSizes): these entries are computed in
 * `slong` arithmetic before being stored as `fmpz`; this assumes the same
 * condition as in @ref RowAndColumnDegrees, that is, `|shift[k]| + deg(pmat)
 * < WORD_MAX` for all `k`.
 */
//@{

/** Computes the degree matrix `degmat` of a polynomial matrix `pmat`
 * (see @ref DegreeMatrix).
 */
void nmod_poly_mat_degree_matrix(fmpz_mat_t dmat,
                                 const nmod_poly_mat_t mat);

/** Computes the `shift`-degree matrix `degmat` of a polynomial matrix `pmat`
 * (see @ref DegreeMatrix).
 */
void nmod_poly_mat_degree_matrix_shifted(fmpz_mat_t dmat,
                                         const nmod_poly_mat_t mat,
                                         const slong * shift,
                                         orientation_t orient);

//@} // doxygen group: (Shifted) degree matrix

/** @name Degree bound on the determinant and maximal minors
 * \anchor DegreeDetBound
 *
 * For a square `n x n` polynomial matrix `pmat`, `deg(det(pmat))` is at most
 * the maximum over all permutations `sigma` of `sum_i deg(pmat[i, sigma(i)])`
 * (with zero entries excluded, that is, with degree minus infinity for them).
 * This is the "tropical determinant" of the degree matrix of `pmat`; it is
 * reached for generic coefficients (indeed the coefficient of this degree in
 * the determinant is a nonzero polynomial in the leading coefficients of the
 * entries). For a rectangular `m x n` matrix, the same bound, maximized over
 * the choice of `min(m,n)` rows (if `m >= n`) or columns (if `m < n`), bounds
 * the degree of all maximal minors.
 *
 * Shifted versions bound the shifted degree of the maximal minors, that is,
 * the degree of the maximal minors of `pmat * x^shift` (row-wise orientation,
 * `shift` of length `n`) or of `x^shift * pmat` (column-wise orientation,
 * `shift` of length `m`), where `x^shift` is the diagonal matrix with entries
 * `x^shift[k]`. For the minor on rows `I` and columns `J`, this shifted degree
 * is `deg(det(pmat[I,J])) + sum_{j in J} shift[j]` (row-wise), or
 * `deg(det(pmat[I,J])) + sum_{i in I} shift[i]` (column-wise). The shift only
 * matters when it acts on the larger dimension: on the smaller one, all its
 * indices are in every maximal minor, so it just adds `sum(shift)`. For
 * example, if `pmat` has full row rank, is `shift`-row reduced and `m <= n`,
 * the largest shifted degree of its maximal minors (row-wise orientation) is
 * the sum of its `shift`-row degree.
 *
 * This is a maximum weight assignment problem, solved by the Hungarian
 * method (H. W. Kuhn, "The Hungarian method for the assignment problem",
 * Naval Research Logistics Quarterly 2, 1955; J. Munkres, "Algorithms for the
 * assignment and transportation problems", J. SIAM 5, 1957), in its version
 * with successive shortest augmenting paths and node potentials (N. Tomizawa,
 * Networks 1, 1971; J. Edmonds and R. M. Karp, J. ACM 19, 1972), in `O(k^2 N)`
 * integer operations where `k = min(m,n)` and `N = max(m,n)`.
 *
 * Using this method for this quantity is classical in several contexts:
 *  - The bound and an algorithm for it essentially equivalent to the Hungarian
 *  method already appear in Jacobi's work on the order of systems of ordinary
 *  differential equations ("Jacobi's bound"; C. G. J.  Jacobi, "De
 *  investigando ordine systematis aequationum differentialium vulgarium
 *  cujuscunque", published posthumously in 1865, Gesammelte Werke V, 1890, pp.
 *  193-216). See F. Ollivier, "Looking for the order of a system of arbitrary
 *  ordinary differential equations", AAECC 20, 2009 (translation and
 *  commentary), and H. W. Kuhn, "A tale of three eras: the discovery and
 *  rediscovery of the Hungarian method", European J. Oper. Res. 219, 2012.
 *  See also https://arxiv.org/pdf/2109.03620
 *  - In max-plus algebra, this is the tropical determinant (or permanent),
 *  computed as an assignment problem (e.g. P. Butkovič, "Max-linear systems:
 *  theory and algorithms", Springer, 2010; J. Richter-Gebert, B. Sturmfels, T.
 *  Theobald, "First steps in tropical geometry", Contemp. Math. 2005).
 *  - For polynomial matrices, it is the first step of Murota's combinatorial
 *  relaxation for the degree of the determinant, which uses the dual
 *  potentials to check whether the bound is reached (K. Murota, "Computing the
 *  degree of determinants via combinatorial relaxation", SIAM J. Comput. 24,
 *  1995).
 *
 * The bound is also called GenericDetBnd in S. Gupta, S. Sarkar, A.
 * Storjohann, J. Valeriote, "Triangular x-basis decompositions and
 * derandomization of linear algebra algorithms over K[x]", J. Symbolic Comput.
 * 47, 2012 (Fact 11), where it is not computed but approximated from below by
 * a greedy choice. This is commented in more details after
 * `nmod_poly_mat_degree_det_bound`.
 */
//@{

/** Upper bound on the shifted degree of the maximal minors of `pmat` (see
 * @ref DegreeDetBound). Writing `k = min(m,n)`, this returns the maximum,
 * over all injective maps `sigma` from the `k` columns to the rows (if `m >=
 * n`), or from the `k` rows to the columns (if `m < n`), of the sum of the
 * shifted degrees of the entries selected by `sigma`, where the shifted
 * degree of entry `(i,j)` is `deg(pmat[i,j]) + shift[j]` if `orient` is
 * row-wise and `deg(pmat[i,j]) + shift[i]` if it is column-wise (`shift` may
 * be `NULL`, meaning zero), and where zero entries cannot be selected.
 *
 * For example, if `m >= n` and the orientation is column-wise, this bounds
 * `deg(det(pmat[J,:])) + sum_{i in J} shift[i]` for all `n`-subsets of rows
 * `J`, with equality for some `J` for generic coefficients.
 *
 * Returns `0` if `k == 0`. If there is no such map avoiding zero entries
 * (which happens if and only if all maximal minors of `pmat` are structurally
 * zero, and implies that `pmat` does not have full rank), returns `k *
 * min(shift) - 1`, where `min(shift)` is the minimum of all entries of `shift`
 * (this is `-1` if `shift` is `NULL`): this is smaller than the value of any
 * map, and for a square matrix with `shift` `NULL`, it is the degree `-1` of
 * the zero determinant. If `assign` is not `NULL`, it must have room for `k`
 * entries, and receives an optimal map if there is one (otherwise, it is not
 * modified): `assign[j]` is the row of column `j` (if `m >= n`), or
 * `assign[i]` is the column of row `i` (if `m < n`).
 *
 * The degree of `pmat` and the absolute values of the entries of `shift` are
 * assumed to be at most `WORD_MAX / (16 k)`; this is not checked. This
 * ensures that no overflow occurs (all integers computed by the algorithm are
 * at most `6 k B` in absolute value, where `B <= WORD_MAX / (8 k)` is the
 * largest absolute value of the shifted degrees; see the implementation and
 * @ref IntegerSizes).
 *
 * \todo exactness check via the dual potentials. The algorithm also computes
 * an optimal solution of the dual problem: integers `p[i]` for the rows and
 * `q[j]` for the columns, such that the shifted degree of each nonzero entry
 * `(i,j)` is at most `p[i] + q[j]`, with equality on the returned map, and
 * whose sum is the returned bound `b`. In the rectangular case, they can be
 * taken with `p[i] >= 0`, and `p[i] = 0` on the rows not used by the map (if
 * `m > n`; symmetrically for the columns if `m < n`), which the
 * implementation provides. Let `A#` be the constant `m x n` matrix whose
 * entry `(i,j)` is the coefficient of `pmat[i,j]` of degree `p[i] + q[j]`
 * minus the shift (nonzero only where the inequality is an equality). Then:
 *  - if `m == n`, the shifted degree of `det(pmat)` is `b` if and only if
 *  `det(A#) != 0` (otherwise, it is at most `b - 1`). For the row-wise
 *  orientation, `A#` is the `(shift - q)`-row leading matrix of `pmat`, so
 *  that this holds if and only if `pmat` is `(shift - q)`-row reduced (with
 *  `(shift - q)`-row degree `p`), and also if and only if `pmat` is row
 *  reduced for some shift; similarly, for the column-wise orientation, with
 *  `(shift - p)`-column reduced.
 *  - if `m > n`, some maximal minor reaches the bound if and only if `A#` has
 *  rank `n` and its rows `i` such that `p[i] > 0` are linearly independent
 *  (symmetrically if `m < n`, with the columns such that `q[j] > 0`).
 * This costs two constant rank computations once the potentials are returned
 * (e.g. as optional output arrays). The bound is reached for generic
 * coefficients, but not always for structured inputs, such as `[[x, x], [x,
 * x+1]]` (bound 2, determinant `x`); this is the first step of Murota's
 * combinatorial relaxation. When the check succeeds, the degree of the
 * determinant, or the largest degree of maximal minors, is known exactly
 * without reducing `pmat`. Besides, for a square matrix and `shift` `NULL`,
 * the bound is at most `min(|rdeg|, |cdeg|)` and can be much smaller (e.g.
 * `[[x^5, 1], [1, 0]]`: bound 0, while `|rdeg| = |cdeg| = 5`), so it could
 * replace this quantity e.g. in `nmod_poly_mat_det_geometric`. */
slong nmod_poly_mat_degree_det_bound(slong * assign,
                                     const nmod_poly_mat_t pmat,
                                     const slong * shift,
                                     orientation_t orient);

/** Same as ::nmod_poly_mat_degree_det_bound, with the dual potentials of
 * the assignment problem as additional outputs: if `rpot` (length `m`) and
 * `cpot` (length `n`) are not `NULL` and there is an assignment avoiding
 * zero entries, they receive integers such that the shifted degree of each
 * nonzero entry `(i,j)` (as defined in ::nmod_poly_mat_degree_det_bound) is
 * at most `rpot[i] + cpot[j]`, with equality on the returned assignment, and
 * such that the sum of `rpot[i] + cpot[j]` over the pairs of the assignment
 * is the returned bound; the potentials of the rows (if `m > n`) or of the
 * columns (if `m < n`) which are not in the assignment are zero. In
 * particular, for a square matrix, `sum(rpot) + sum(cpot)` is the bound.
 * Otherwise they are not modified.
 *
 * Use (square case, `shift` `NULL`): `deg(pmat[i,j]) <= rpot[i] + cpot[j]`,
 * and the matrix `L` of the coefficients of degree `rpot[i] + cpot[j]` of
 * the entries is invertible if and only if `deg(det(pmat))` reaches the
 * bound, which holds for generic coefficients; then `pmat` can be divided by
 * with the shifts `rpot` and `cpot` (see
 * ::nmod_poly_mat_divrem_right_shifts). Same condition on the integers as
 * ::nmod_poly_mat_degree_det_bound; the potentials are at most `4 k B` in
 * absolute value, where `B` bounds the absolute values of the shifted
 * degrees (see the implementation). */
slong _nmod_poly_mat_degree_det_bound_potentials(slong * rpot,
                                                 slong * cpot,
                                                 slong * assign,
                                                 const nmod_poly_mat_t pmat,
                                                 const slong * shift,
                                                 orientation_t orient);

/* Link with partial linearization (notes for future work)
 *
 * \todo to be checked, summarize by Claude Opus 5.5
 *
 * Reference: [GSSV12] S. Gupta, S. Sarkar, A. Storjohann, J. Valeriote,
 * "Triangular x-basis decompositions and derandomization of linear algebra
 * algorithms over K[x]", J. Symbolic Comput. 47(4), 2012, Section 6.
 *
 * - [GSSV12, Fact 11] defines GenericDetBnd(A) = max over permutations sigma
 *   of sum_i deg(A[i, sigma(i)]), that is, the quantity computed by
 *   nmod_poly_mat_degree_det_bound (square case, no shift).
 *
 * - [GSSV12, Corollary 3] (partial linearization of both rows and columns)
 *   does not compute it. It permutes A greedily (sorting the entries by
 *   degree) so that d_i = deg(A[i,i]) bounds the degrees in the trailing
 *   submatrix A[i:n, i:n], hence deg(A[i,j]) <= max(d_i, d_j); it sets E =
 *   sum_i d_i, d = ceil(E/n), takes e_i minimal with d_i <= (e_i + 1) d,
 *   and applies column linearization then row linearization with the same
 *   e_i, adding 2 sum_i e_i < 2n rows and columns, with degree at most d.
 *   The stated bound deg(D) <= ceil(GenericDetBnd(A) / n) relies on E <=
 *   GenericDetBnd(A), which holds if zero entries are counted with degree 0,
 *   but not if they are excluded (degree -infinity), as in this function.
 *   Example: A = [[x^5, 1], [1, 0]], det(A) = -1: GenericDetBnd(A) = 0 (zero
 *   entries excluded) while E = 5; and no constant D can have the
 *   nonconstant A^{-1} as a principal submatrix of D^{-1}.
 *
 * - The quantity relevant for partial linearization: splitting row i into
 *   e_i + 1 rows and column j into f_j + 1 columns ([GSSV12, Theorem 10],
 *   applied to columns and then to rows) gives degree at most d if and only
 *   if deg(A[i,j]) <= d (1 + e_i + f_j) for all nonzero entries. This is a
 *   NONNEGATIVE cover p_i + q_j >= deg(A[i,j]), p, q >= 0, whose minimal
 *   value sum(p) + sum(q) is, by the König-Egerváry theorem, the maximum
 *   weight of a (not necessarily perfect) matching, denoted MWM; for
 *   degrees >= 0, it equals GenericDetBnd with zero entries counted with
 *   degree 0. The dual potentials of this function form a cover with
 *   entries of any sign, of value GDB (this function's bound) <= MWM;
 *   negative potentials cannot be realized by splitting, but they can by
 *   shifts (see the reducedness interpretation in the \todo above). In
 *   summary: GDB <= MWM <= min(|rdeg|, |cdeg|, 2E) and E <= MWM <= 2E (the
 *   greedy choice is a 1/2-approximation; it depends on tie-breaking).
 *   Column linearization ([GSSV12, Corollary 2]) is the cover (0, cdeg), row
 *   linearization ([GSSV12, Example 3]) is (rdeg, 0), and Corollary 3 uses
 *   a "hook" cover of value 2E. So E, within a factor 2 of MWM, has the
 *   right order of magnitude; GDB can be much smaller (e.g. unimodular
 *   matrices) but this cannot be exploited by linearization.
 *
 * - Optimal split counts, for a target degree d: the minimum of sum(e) +
 *   sum(f) under e_i + f_j >= ceil(deg(A[i,j]) / d) - 1 (nonzero entries,
 *   e, f >= 0 integers) is, again by König-Egerváry, the maximum weight of a
 *   matching with weights max(0, ceil(deg(A[i,j]) / d) - 1). It can be
 *   computed by the assignment algorithm used here (zero entries with weight
 *   0, and a nonnegative optimal dual, obtained e.g. by adding k dummy jobs
 *   of weight 0), and the dual gives the e_i and f_j. Guarantees: this is at
 *   most the 2 sum_i e_i of [GSSV12, Corollary 3], and less than MWM / d;
 *   hence fewer than 2n extra rows and columns at degree ceil(MWM / n) <=
 *   ceil(2E / n), and never worse than [GSSV12] at its degree ceil(E / n).
 *   Quick experiment (n = 40, at d = ceil(E/n); extra dimension of
 *   [GSSV12, Cor. 3] vs optimal): random dense 50 vs 30; random with density
 *   0.1: 54 vs 29; deg(A[i,j]) = r_i + c_j: 40 vs 35; one heavy row and
 *   column: 76 vs 38; diagonal: 40 vs 20; [[x^50 I, I], [I, 0]]: 40 vs 20.
 *   Equivalently, the extra dimension of [GSSV12] is reached at about 0.55 to
 *   0.8 times their degree; the gain mainly comes from not splitting both
 *   row i and column i.
 *
 * \todo when designing partial linearization functions, reuse this
 * assignment algorithm to compute optimal split counts as above (this
 * requires outputting the dual potentials, and a variant counting zero
 * entries with weight 0).
 */

//@} // doxygen group: Degree bound on the determinant and maximal minors

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* (SHIFTED) LEADING MATRIX                                   */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name (Shifted) leading matrix
 * \anchor LeadingMatrix
 *
 * Consider a polynomial matrix `pmat` of dimension `m x n`, with row degree
 * `rdeg` (see @ref RowAndColumnDegrees). Then, the row-wise leading matrix of
 * `pmat` is the `m x n` matrix over the base field whose entry `(i,j)` is the
 * coefficient of degree `rdeg[i]` of the entry `pmat[i][j]` (this is zero if
 * `pmat[i][j]` does not reach `rdeg[i]`; or if the row pmat[i] is zero).
 * Similarly, writing `cdeg` for the column degree of `pmat`, the column-wise
 * leading matrix of `pmat` is the `m x n` matrix over the base field whose
 * entry `(i,j)` is the coefficient of degree `cdeg[j]` of the entry
 * `pmat[i][j]` (this is zero if `pmat[i][j]` does not reach `cdeg[j]`, or if
 * the column pmat[:][j] is zero).
 *
 * More generally, given a shift `shift` of length `n`, the row-wise
 * `shift`-leading matrix of `pmat` is the `m x n` matrix over the base field
 * whose entry `(i,j)` is the coefficient of degree `rdeg[i]-shift[j]` of the
 * entry `pmat[i][j]`, where `rdeg` is now the `shift`-row degree of `pmat`.
 * For a shift `shift` of length `m`, the column-wise `shift`-leading matrix of
 * `pmat` is the `m x n` matrix over the base field whose entry `(i,j)` is the
 * coefficient of degree `cdeg[j]-shift[i]` of the entry `pmat[i][j]`, where
 * `cdeg` is now the `shift`-column degree of `pmat`.
 *
 * The functions below which involve a `shift` among its parameters do not
 * check whether `shift` has the right length. Most functions accept that
 * `NULL` is provided as input for the shift, this is understood as the uniform
 * shift `[0,...,0]` of the right length.
 *
 * Size of the integers (see @ref IntegerSizes): besides the shifted row
 * (resp. column) degree, which requires `|shift[k]| + deg(pmat) < WORD_MAX`
 * for all `k` (see @ref RowAndColumnDegrees), the computation involves the
 * differences `rdeg[i] - shift[j]` (resp. `cdeg[j] - shift[i]`), which are at
 * most `deg(pmat) + max(shift) - min(shift)`; this is also assumed to be less
 * than `WORD_MAX`. For example, both conditions hold if `|shift[k]| <=
 * WORD_MAX / 4` for all `k`.
 *
 * \todo minor enhancement: offer row-wise (resp column-wise) leading matrix
 * when the row degree (resp. column degree) is already known
 */
//@{

/** Computes the `shift`-leading matrix `lmat` of a polynomial matrix `mat`
 * (see @ref LeadingMatrix).  */
void nmod_poly_mat_leading_matrix(nmod_mat_t lmat,
                                  const nmod_poly_mat_t mat,
                                  const slong * shift,
                                  orientation_t orient);

//@} // doxygen group: (Shifted) leading matrix


/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* TESTING MATRIX FORMS                                       */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name Testing polynomial matrix forms
 * \anchor MatrixForms
 *
 * A polynomial matrix is said to be in _(shifted) row reduced form_ if its
 * row-wise (shifted) leading matrix has full row rank; note that zero rows are
 * not allowed in this definition. The definition of (shifted) column reduced
 * forms is analogous.
 *
 * A polynomial matrix is said to be in row-wise _(shifted) weak Popov form_ if
 * it has no zero rows and there is no repetition in its row-wise (shifted)
 * pivot index (that is, its entries are pairwise distinct). Such a form is
 * furthermore said to be _ordered_ if this (shifted) pivot index is strictly
 * increasing. The definition of column-wise (shifted, ordered) weak Popov
 * forms is analogous.
 *
 * A polynomial matrix is said to be in row-wise (shifted) Popov form if:
 *   - it is in row-wise (shifted) ordered weak Popov form
 *   - its (shifted) pivot entries are monic
 *   - its entries below and above a (shifted) pivot entry have degree less
 *   than this pivot entry
 * In particular, such a matrix cannot have a zero row.
 *
 * A polynomial matrix is said to be in column-wise (shifted) Popov form if:
 *   - it is in column-wise (shifted) ordered weak Popov form
 *   - its (shifted) pivot entries are monic
 *   - its entries to the left and to the right of a (shifted) pivot entry have
 *   degree less than this pivot entry
 * In particular, such a matrix cannot have a zero column.
 *
 * A polynomial matrix is said to be in lower row echelon form (ROW_LOWER) if:
 * - there is no zero row below a nonzero row (possible zero rows are grouped
 *   at the top),
 * - let r be the number of nonzero rows (thus at indices m-r,...,m-1) and j_i
 *   be the index of the rightmost nonzero entry in row m-r+i for 0 <= i < r,
 *   then j_0 < ... < j_{r-1}.
 * ==> equivalently: the row-wise lower echelon pivot profile of the matrix is
 * increasing, excepting zero rows
 *
 * A polynomial matrix is said to be in upper row echelon form (ROW_UPPER) if:
 * - there is no zero row above a nonzero row (possible zero rows are grouped
 *   at the bottom),
 * - let r be the number of nonzero rows (thus at indices 0,...,r-1) and let
 *   j_i be the index of the leftmost nonzero entry in row i for 0 <= i < r,
 *   then j_0 < ... < j_{r-1}.
 * ==> equivalently: the row-wise upper echelon pivot profile of the matrix is
 * increasing, excepting zero rows
 * 
 * Definitions for COL_LOWER and COL_UPPER echelon forms are analogous.
 *
 * A polynomial matrix is said to be in ROW_LOWER Hermite normal form if:
 * - it is in ROW_LOWER echelon form,
 * - it has no zero row,
 * - all entries below a pivot entry have degree strictly less than the degree
 *   of that pivot entry.
 * Definitions are similar for other orientations.
 *
 * The functions below which involve a `shift` among its parameters do not
 * check whether `shift` has the right length. Most functions accept that
 * `NULL` is provided as input for the shift, this is understood as the uniform
 * shift `[0,...,0]` of the right length.
 *
 * Size of the integers (see @ref IntegerSizes): the functions with a `shift`
 * parameter rely on shifted degrees and pivots, and assume `|shift[k]| +
 * deg(mat) < WORD_MAX` for all `k` (see @ref Pivots);
 * ::nmod_poly_mat_is_reduced relies on the shifted leading matrix and assumes
 * in addition `deg(mat) + max(shift) - min(shift) < WORD_MAX` (see @ref
 * LeadingMatrix).
 */
//@{

/** Tests whether `pmat` is in `shift`-reduced form (see @ref MatrixForms).  */
int nmod_poly_mat_is_reduced(const nmod_poly_mat_t mat,
                             const slong * shift,
                             orientation_t orient);

/** Tests whether `mat` is in `shift`-ordered weak Popov form (see
 * @ref MatrixForms). */
int nmod_poly_mat_is_ordered_weak_popov(const nmod_poly_mat_t mat,
                                        const slong * shift,
                                        orientation_t orient);

/** Tests whether `mat` is in `shift`-weak Popov form (see @ref MatrixForms) */
int nmod_poly_mat_is_weak_popov(const nmod_poly_mat_t mat,
                                const slong * shift,
                                orientation_t orient);

/** Tests whether `mat` is in `shift`-Popov form (see @ref MatrixForms) */
int nmod_poly_mat_is_popov(const nmod_poly_mat_t mat,
                           const slong * shift,
                           orientation_t orient);

/** Tests whether `mat` is in echelon form (see @ref MatrixForms) */
int nmod_poly_mat_is_echelon(const nmod_poly_mat_t mat,
                             orientation_t orient);

/** Tests whether `mat` is in Hermite form (see @ref MatrixForms) */
int nmod_poly_mat_is_hermite(const nmod_poly_mat_t mat,
                             orientation_t orient);

/** Tests whether `mat` has the requested form (see @ref MatrixForms) */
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

//@} // doxygen group: Testing polynomial matrix forms


/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* COMPUTING ECHELON FORMS                                    */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name Computing echelon forms
 * \anchor EchelonForms
 *
 * See @ref MatrixForms for definitions
 *
 * Transforms ``mat`` in place to a row-wise, upper row echelon form, and
 * returns the rank of ``mat``. Exception: ::nmod_poly_mat_uref_matrixgcd_iter
 * requires a generic column rank profile and returns a negative value if the
 * input does not have one.
 *
 *   ..``tsf``. If ``tsf`` is not NULL, the same unimodular left-operations
 *   applied to ``mat`` are performed on ``tsf`` (which must therefore have as
 *   many rows as ``mat``, and can have an arbitrary number of columns).
 *   Setting ``tsf`` to the identity beforehand allows one to recover the
 *   unimodular transformation between ``mat`` and the computed Hermite normal
 *   form. ``mat`` cannot alias ``tsf``.
 *
 *   ..``pivind``. It is filled with the (upper echelon, row-wise) pivot
 *   indices of the output echelon form, which also correspond to the column
 *   rank profile of ``mat``. As input, ``pivind`` must have allocated space
 *   for at least rank(mat) entries (take min(mat->r,mat->c) if no better bound
 *   is known). No need to fill it with values. Its allocated space is left
 *   unchanged, and so are its entries beyond the rank(mat)-th one.
 *
 * Some algorithms may also provide:
 *
 *   ..``mrp``. It is filled with the matrix rank profile of the input matrix.
 *   See e.g. Dumas, Pernet, Sultan, Journal of Symbolic Computation 2017. It
 *   is represented here as an array of mat->r entries, the i-th entry is
 *   either some j in 0:mat->c giving the position (i,j) of `1` in the matrix
 *   rank profile, or it is -1 to indicate that row i does not contribute to
 *   the matrix rank profile. As input, ``mrp`` must have allocated space
 *   for at least mat->r entries; no need to fill them with values. Its
 *   allocated space is left unchanged, and so are its entries beyond the
 *   mat->r -th one.
 *
 *   .. ``rrp``. It is filled with the row rank profile of the input matrix.
 *   As input, ``rrp`` must have allocated space for at least rank(mat) entries
 *   (take min(mat->r,mat->c) if no better bound is known). No need to fill it
 *   with values. Its allocated space is left unchanged, and so are its entries
 *   beyond the rank(mat)-th one.
 *
 * \todo handle more orientations
 */
//@{

/** Upper row echelon form inspired by Rosser's HNF algorithm */
slong nmod_poly_mat_uref_maxdeg_atomic(nmod_poly_mat_t mat,
                                       nmod_poly_mat_t tsf,
                                       slong * pivind);

/** Upper row echelon form inspired by Bradley's HNF algorithm */
slong nmod_poly_mat_uref_revlex_xgcd(nmod_poly_mat_t mat,
                                     nmod_poly_mat_t tsf,
                                     slong * pivind,
                                     slong * mrp);

/** Upper row echelon form using lexicographic pivot search */
slong nmod_poly_mat_uref_lex_xgcd(nmod_poly_mat_t mat,
                                  nmod_poly_mat_t tsf,
                                  slong * pivind,
                                  slong * mrp);

/** Upper row echelon form inspired by Mulders and Storjohann's
 * HNF algorithm.
 * 
 * If not NULL, ``udet`` is either left the same or negated, according to the
 * determinant of the applied unimodular transformation (which transforms
 * the input into the output). The latter determinant is +1 or -1.
 *
 * Returned value: if the column rank profile of ``mat`` is the generic one,
 * that is, ``(0, 1, ..., r-1)`` where ``r`` is the rank of ``mat``, the
 * function computes the upper row echelon form as described above and returns
 * ``r``. Otherwise, it stops as soon as it detects this and returns ``-k`` for
 * some ``1 <= k <= r``; then ``mat`` is not in echelon form, and the contents
 * of ``pivind`` and ``rrp`` are unspecified.
 *
 * If not NULL, ``rrp`` is filled with the row rank profile of the input
 * matrix, as described above, when the returned value is nonnegative.
 * 
 * \todo to be implemented: an early detection based on known determinantal
 * degree (or sum of pivot degree) could be added so that as soon as only
 * trivial pivot entries remain to be found, the algorithm stops the iteration
 * over the leading principal minors and rather uses a simple constant
 * transformation to complete the computation.
 **/
slong nmod_poly_mat_uref_matrixgcd_iter(nmod_poly_mat_t mat,
                                        nmod_poly_mat_t tsf,
                                        slong * pivind,
                                        slong * rrp,
                                        slong * udet);


//@} // doxygen group: Computing echelon forms

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* COMPUTING HERMITE NORMAL FORM                              */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name Computing Hermite normal form
 * See @ref MatrixForms for definitions
 *
 * Transforms ``mat`` in place to its row-wise, upper Hermite normal form, and
 * returns the rank of ``mat``. Exception: ::nmod_poly_mat_hnf_ur_matrixgcd_iter
 * requires a generic column rank profile and returns a negative value if the
 * input does not have one.
 *
 * Input parameters are the same as for echelon forms, see @ref EchelonForms.
 *
 * \todo handle more orientations
 *
 * \todo eventually restrict the output HNF to rank rows? currently,
 * output HNF may contain zero rows
 *
 **/
//@{

/** Upper row echelon form normalization into upper row-wise HNF
 * \todo improve documentation
 **/
void _normalize_uref(nmod_poly_mat_t mat,
                     nmod_poly_mat_t other,
                     slong * pivind,
                     slong rk);

/** Hermite normal form in the style of Kannan-Bachem's algorithm
 * (uref with reverse lexicographic pivot search, with modified scheduling for
 * cancellation of non-pivot entries, and continuous normalization into HNF) */
slong nmod_poly_mat_hnf_ur_revlex_xgcd_delayed_zero(nmod_poly_mat_t mat,
                                                    nmod_poly_mat_t tsf, slong *
                                                    pivind, slong * mrp);

/** Hermite normal form in the style of Rosser's algorithm */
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

/** Hermite normal form in the style of Bradley's algorithm */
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

/** Hermite normal form using lexicographic pivot search */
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

/** Hermite normal form in the style of Mulders&Storjohann's algorithm
 * 
 * If not NULL, ``udet`` is either left the same or negated, according to the
 * determinant of the applied unimodular transformation (which transforms
 * the input into the output).
 *
 * Returned value: as for ::nmod_poly_mat_uref_matrixgcd_iter. When it is
 * negative, the input does not have a generic column rank profile and ``mat``
 * is not in Hermite normal form.
 *
 * \todo udet not supported: has to be updated during normalization
 * \todo should test for rk < 0 (non generic CRP) and proceed accordingly
 */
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

//@} // doxygen group: Computing Hermite normal form

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* DIAGONAL OF HERMITE NORMAL FORM                            */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name Diagonal entries of the Hermite normal form
 * See @ref MatrixForms for definitions
 *
 * For a square, nonsingular matrix ``pmat``, these functions compute the
 * diagonal entries of its Hermite normal form, without computing the Hermite
 * form itself. The output ``diag`` must be an array of ``pmat->r``
 * polynomials initialized with modulus ``pmat->modulus``, which are not
 * entries of ``pmat``. The return value is 1 if ``pmat`` is nonsingular, in
 * which case ``diag[i]`` is the ``i``-th diagonal entry of the Hermite form;
 * and it is 0 if ``pmat`` is singular, in which case the entries of ``diag``
 * are undefined.
 *
 * Size of the integers (see @ref IntegerSizes): no shift is given as input;
 * the conditions are those of ::nmod_poly_mat_kernel_zls_approx (with the
 * row degree of the current matrix as shift), of
 * ::_nmod_poly_mat_row_basis_zl and of
 * ::_nmod_poly_mat_row_basis_certify_unimodular, for the matrices
 * encountered in the recursion; they only involve degrees and dimensions,
 * and hold in practice.
 */
//@{

/** Dimension bound for the Mulders-Storjohann base case of
 * ::nmod_poly_mat_hnf_diagonal_lnz: the recursion stops for matrices of
 * dimension `n` at most #NMOD_POLY_MAT_HNF_DIAGONAL_ITER_DIM such that `n *
 * deg` is at most #NMOD_POLY_MAT_HNF_DIAGONAL_ITER_NDEG. Rough values from
 * timings on an Intel Xeon (AVX-512) with a 60-bit prime: the base case is
 * 1.6-2.2x faster than the recursion for `n <= 16`, and 1.1-1.4x for `n =
 * 24`.
 * \todo thresholds to be retuned and tested on a few machines
 * \todo `n * deg` uses the maximum degree, which misjudges unbalanced
 * inputs: with one row of high degree, the recursion is much slower than
 * the Mulders-Storjohann triangularization, at all dimensions (Apple M4:
 * row 0 of degree < d and other rows of degree < 2, d >= 20-40, n up to
 * 256: 10-40x slower than ::nmod_poly_mat_det_iter; with one column of high
 * degree, up to 3x), the kernel basis computation dominating since its
 * approximation order follows the maximum row degree. For uniform degrees,
 * one recursion step already beats the base case from n = 12 (up to 2x
 * at n = 24), so the dimension bound is too high. When retuning, consider
 * a rule on n, the maximum degree md and D = min(sum of row degrees, sum
 * of column degrees), e.g. base case iff (n <= 6 and n * md <= 480) or
 * (n * md >= 3 D and D <= 8 md), which was within 1.25x of the best on
 * 850 of 886 measured inputs (M4, 30- and 60-bit primes).
 * */
#define NMOD_POLY_MAT_HNF_DIAGONAL_ITER_DIM 24

/** See #NMOD_POLY_MAT_HNF_DIAGONAL_ITER_DIM */
#define NMOD_POLY_MAT_HNF_DIAGONAL_ITER_NDEG 480

/** Diagonal entries of the lower row-wise Hermite normal form (ROW_LOWER),
 * using a row-wise version of the triangularization algorithm of
 *   George Labahn, Vincent Neiger, Wei Zhou -- "Fast, deterministic
 *   computation of the Hermite normal form and determinant of a polynomial
 *   matrix", Journal of Complexity 42, 2017 -- arxiv.org/abs/1607.04176
 *
 * Write pmat = [F_L | F_R] with F_L having ceil(n/2) columns, s =
 * rdeg(pmat), K an s-minimal left kernel basis of F_R and R a row basis of
 * F_R. Then the diagonal is formed by the diagonal of the Hermite form of K
 * * F_L followed by the diagonal of the Hermite form of R, and both are
 * computed recursively.
 *
 * The row basis R is computed only when it may be non-unimodular: from the
 * shifted row degree of K and the degrees in F_R, the function
 * ::_nmod_poly_mat_row_basis_certify_unimodular may certify that R is
 * unimodular, and then the corresponding diagonal entries are all 1. At the
 * top level of the recursion, this certificate succeeds for generic matrices
 * with any given degree pattern. At deeper levels, the matrix K * F_L is not
 * generic; the certificate was observed to succeed at all levels for generic
 * matrices with uniform, row-wise or column-wise degrees, in which case the
 * whole computation consists of a kernel basis computation and a product at
 * each level of the recursion, and the computed diagonal is (det(pmat), 1,
 * ..., 1) up to normalization.
 *
 * When R must be computed, this is done by the iterative weak Popov form
 * algorithm if m * deg(F_R) is at most
 * #NMOD_POLY_MAT_ROW_BASIS_WEAK_POPOV_THRES (with m = floor(n/2) the number
 * of columns of F_R), and otherwise by the Zhou-Labahn approach reusing the
 * kernel basis K (see ::_nmod_poly_mat_row_basis_zl). Besides, for small
 * matrices (see #NMOD_POLY_MAT_HNF_DIAGONAL_ITER_DIM), the recursion stops:
 * the Mulders-Storjohann triangularization (see
 * ::_nmod_poly_mat_upper_triangularize_iter) yields an upper triangular
 * matrix through unimodular row operations, so that its diagonal is that of
 * the upper Hermite form up to normalization; applied to the matrix with
 * reversed rows and columns, it gives the lower Hermite diagonal in reverse
 * order.
 *
 * \todo the certificate may fail at deeper levels of the recursion while R
 * is unimodular (observed for generic matrices with some non-uniform degree
 * patterns, in 1-7% of the steps), which costs a row basis computation
 * and a recursive call returning (1, ..., 1); to be taken into account when
 * tuning
 *
 * \todo the kernel basis computation and the product K * F_L do not exploit
 * unbalanced degrees (the approximation order of the kernel basis follows the
 * maximum row degree, and K may have unbalanced degrees); the cost bound of
 * LNZ17 for inputs with unbalanced degrees requires partial linearization
 * techniques, which are not available yet
 *
 * \todo similarly to what happens in ZLS15 inversion, there may be situations
 * where one wants to store intermediate kernel bases
 */
int nmod_poly_mat_hnf_diagonal_lnz(nmod_poly_struct * diag,
                                   const nmod_poly_mat_t pmat);

/** Same as ::nmod_poly_mat_hnf_diagonal_lnz, with the threshold
 * #NMOD_POLY_MAT_ROW_BASIS_WEAK_POPOV_THRES replaced by ``wp_thres`` (a
 * negative value means that the Zhou-Labahn approach is always used for row
 * bases), and the thresholds #NMOD_POLY_MAT_HNF_DIAGONAL_ITER_DIM on n and
 * #NMOD_POLY_MAT_HNF_DIAGONAL_ITER_NDEG on n * deg for the Mulders-Storjohann
 * base case replaced by ``iter_dim`` and ``iter_thres`` (a negative value of
 * ``iter_thres`` means that this base case is never used). Meant for testing
 * and tuning; for example, ``iter_dim = min(n - 1, ITER_DIM)`` performs one
 * step of the recursion at the top level and uses the default thresholds
 * below. */
int _nmod_poly_mat_hnf_diagonal_lnz(nmod_poly_struct * diag,
                                    const nmod_poly_mat_t pmat,
                                    slong wp_thres,
                                    slong iter_dim,
                                    slong iter_thres);

/** Diagonal entries of the Hermite normal form for the orientation
 * ``orient`` (see @ref orientation_t). This is obtained from
 * ::nmod_poly_mat_hnf_diagonal_lnz by transposition and/or by reversing the
 * order of rows and columns. */
int nmod_poly_mat_hnf_diagonal(nmod_poly_struct * diag,
                               const nmod_poly_mat_t pmat,
                               orientation_t orient);

//@} // doxygen group: Diagonal of Hermite normal form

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
/*------------------------------------------------------------*/
/* COMPUTING WEAK POPOV FORM                                  */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name Computing weak Popov form
 * See @ref MatrixForms for definitions
 *
 * Size of the integers (see @ref IntegerSizes): these functions compute
 * shifted pivots, and assume `|shift[k]| + deg(mat) < WORD_MAX` for all `k`,
 * where `mat` is the input matrix (see @ref Pivots). This is enough for the
 * whole computation, since the shifted degree of a row never increases.
 * However, note that the degrees of the entries may increase, up to
 * `deg(mat) + max(shift) - min(shift)` (in the transformed matrix, the entry
 * `(i,j)` has degree at most the `shift`-degree of row `i` minus `shift[j]`).
 */
//@{

/** Mulders&Storjohann's weak Popov form algorithm, working row-by-row.
 *
 * This implements the iterative weak Popov form algorithm by Mulders and
 * Storjohann, 2003 (as in Figure 3, algo "RankProfile"). There presented for
 * the uniform shift, here straightforwardly adapted to the shifted case.
 *
 * The orientation `orient` must be among ROW_UPPER and ROW_LOWER; there
 * is no check that this is the case. Returns a non-ordered weak Popov form,
 * with zero rows not removed; possible zero rows are all grouped at the bottom
 * of the output matrix.
 *
 * Returned value: the rank of the submatrix ``submat`` described below, unless
 * the computation stopped early (see ``early_exit_zr``).
 *
 * .. ``shift``: shift for the shifted weak Popov form. The fact that the
 * length is valid is not tested.
 *
 * ..``tsf``. If ``tsf`` is not NULL, the same unimodular left-operations
 * applied to ``mat`` are performed on ``tsf`` (which must therefore have as
 * many rows as ``mat``, and can have an arbitrary number of columns).  Setting
 * ``tsf`` to the identity beforehand allows one to recover the unimodular
 * transformation between ``mat`` and the computed shifted weak Popov form.
 * ``mat`` cannot alias ``tsf``.
 *
 * .. ``det``: it can be NULL in which case it is ignored. Otherwise, it will
 * be multiplied with the determinant of the unimodular transformation used
 * during this call, which is +1 or -1.
 *
 * .. ``pivind``: integer array, must be allocated with at least mat->r
 * entries; it will be populated with the shifted pivot index of the output
 * weak Popov form (undefined behaviour for its entries beyond mat->r)
 *
 * .. ``rrp``. It is filled with the row rank profile of the input matrix.
 * As input, ``rrp`` must have allocated space for at least rank(mat) entries
 * (take min(mat->r,mat->c) if no better bound is known). No need to fill it
 * with values. Its allocated space is left unchanged, and so are its entries
 * beyond the rank(mat)-th one.
 *
 * .. ``early_exit_zr``: stop the computation as soon as early_exit_zr zero
 * rows have been found; in that case returns -rk (negative or zero and with rk
 * not necessarily related to the actual rank). If not interested in early
 * exit, put mat->r (or more). If the output is < 0, the output guarantees are
 * the same but only for the first |rk| + max_zr rows of mat (zero rows have
 * been put at bottom, etc)
 *
 * .. ``rstart``, ``cstart``, ``rdim``, ``cdim``: apply the algorithm to the
 * submatrix mat[rstart:rstart+rdim,cstart:cstart+cdim], called submat below.
 * The left unimodular transformations are applied to the whole of
 * mat[rstart:rstart+rdim,:], i.e. not restricting the columns to those of
 * submat. Some more details:
 *   ... mat must have >= rstart+rdim rows, >= cstart+cdim columns
 *   ... shift must have length >= cdim, its first cdim entries will be used as
 *   the shift
 *   ... tsf must be NULL or a matrix with at least rstart+rdim rows, the
 *   transformation will be applied to its rows rstart:rstart+rdim
 *   ... pivind must be allocated with at least rdim entries; its first rdim
 *   entries will be populated with the shifted pivot index of the output weak
 *   Popov form, as column indices of submat, i.e. in 0..cdim-1 (pivot index
 *   cstart + pivind[i] in mat); undefined behaviour for entries beyond rdim
 *   ... rrp  must be NULL or allocated with >= rank(submat) entries, it will
 *   eventually contain the row rank profile of submat as its first
 *   ``rank(submat)`` entries
 *
 * .. ``orient``. The orientation, among ROW_LOWER and ROW_UPPER. Note that for
 * ROW_LOWER, zero rows are put at the bottom even though they have the
 * smallest possible pivot index.
 *
 */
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

/** Transforms ``mat`` in place to a row-wise, lower ``shift``-weak Popov form
 * (non-necessarily ordered, zero rows at the bottom), and returns the rank of
 * ``mat``.
 *    .. ``tsf``. If ``tsf`` is not NULL, the same unimodular left-operations
 *    applied to ``mat`` are performed on ``tsf`` (which must therefore have as
 *    many rows as ``mat``, and can have an arbitrary number of columns).
 *    ``mat`` cannot alias ``tsf``.  Setting ``tsf`` to the identity beforehand
 *    allows one to recover the unimodular transformation between ``mat`` and
 *    the computed weak Popov form.
 *
 *    ..``shifts``. If ``shift`` is NULL, the uniform shift is used.
 *
 *    ..``pivind``. It will eventually contain the ``shift``-pivot index of the
 *    output ``mat``. As input it must have allocated space for at least
 *    ``rank(mat)+1`` entries, except if mat has full row rank in case
 *    ``mat->r`` entries suffice (so, allocating ``mat->r`` entries is always
 *    ok, but ``min(mat->r,mat->c)`` may not be when mat->r > mat->c). No need
 *    to fill it with values. Its allocated space is left unchanged, and so are
 *    its entries beyond the rank(mat)-th one.
 *
 *    ..``rrp``. It must be either NULL or allocated with at least
 *    ``rank(mat)`` entries (no need to fill it with values). If not NULL,
 *    ``rrp`` will eventually contain the row rank profile of the input ``mat``
 *    as its first ``rank(mat)`` entries. Its allocated space is left
 *    unchanged, and so are its entries beyond the rank(mat)-th one.
 *
 *    .. ``orient``. The orientation, among ROW_LOWER and ROW_UPPER.
 *    See @ref orientation.
 *
 *  \todo support COL_LOWER, COL_UPPER
 *  \todo currently only applies rowbyrow; try other strategies?
 **/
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

/** Transforms ``mat`` in place to a row-wise, lower, ordered ``shift``-weak
 * Popov form (zero rows at the bottom), and returns the rank of ``mat``.
 * See the documentation of @ref nmod_poly_mat_weak_popov_iter for more
 * details.
 **/
slong nmod_poly_mat_ordered_weak_popov_iter(nmod_poly_mat_t mat,
                                            const slong * shift,
                                            nmod_poly_mat_t tsf,
                                            slong * pivind,
                                            slong * rrp,
                                            orientation_t orient);

//@} // doxygen group: Computing weak Popov form

/** @name Computing Popov form from a weak Popov form
 * See @ref MatrixForms for definitions
 */
//@{

/** Transforms ``mat``, which must be in ``shift``-weak Popov form for the
 * orientation ``orient`` (no zero row for row-wise orientations, no zero
 * column for column-wise ones), into the ``shift``-Popov form of its row
 * space (column space, for column-wise orientations), in place. Writing
 * ``mat = U Q`` (or ``mat = Q U``), with ``Q`` the ``shift``-Popov form and
 * ``U`` unimodular, ``mat`` becomes ``Q = U^(-1) mat`` (or ``mat U^(-1)``),
 * with the same shifted pivot profile, and its rows (columns) are sorted by
 * increasing pivot index.
 *
 * Writing ``pi`` and ``delta`` for the ``shift``-pivot index and degree, the
 * row degree of ``U`` is the ``-delta``-row degree of the pivot columns
 * ``mat[:,pi]`` (predictable degree property); the returned value is its
 * maximum. When it is zero, ``U`` is the ``-delta``-leading matrix of
 * ``mat[:,pi]`` and the result is one product by its inverse (see
 * ::nmod_poly_mat_mul_left_nmod_mat). Otherwise, the rows are reduced by
 * simple transformations (Mulders and Storjohann 2003), level by level, in
 * ``O(k (e + 1))`` row operations for each row, with ``k`` the number of rows
 * and ``e`` the degree of the row of ``U``: fast when ``U`` has small degree,
 * quadratic in the degree in general. For the unshifted case, see e.g.
 * Section 2 of Sarkar and Storjohann, Normalization of row reduced matrices,
 * ISSAC 2011.
 *
 *    .. ``tsf``: if not NULL, the same unimodular operations are applied to
 *    the rows (columns) of ``tsf``, which must have as many rows (columns) as
 *    ``mat`` and cannot alias it.
 *
 *    .. ``shift``: may be NULL, for the zero shift.
 *
 *    .. ``pivind``: if not NULL, receives the ``shift``-pivot index of the
 *    output, which is increasing; it must have room for ``k`` entries, ``k``
 *    the number of rows of ``mat`` (of columns, for column-wise orientations).
 *
 * A zero row (column), or two rows (columns) with the same pivot index, is
 * not detected: the input is then not in weak Popov form and the behaviour
 * is undefined.
 *
 * Returns the degree of ``U`` (0 for a constant transformation).
 *
 * Size of the integers: same as in @ref nmod_poly_mat_weak_popov_iter.
 **/
slong nmod_poly_mat_popov_from_weak_popov(nmod_poly_mat_t mat,
                                          const slong * shift,
                                          nmod_poly_mat_t tsf,
                                          slong * pivind,
                                          orientation_t orient);

/** Row-wise core of ::nmod_poly_mat_popov_from_weak_popov (``orient`` is
 * ROW_LOWER or ROW_UPPER), with the ``shift``-pivot index ``pivind`` and
 * degree ``pivdeg`` of ``mat`` given (``pivind`` NULL: the pivot of row
 * ``i`` is ``mat[i,i]``, for ``k <= m`` rows and ``m`` columns), and without
 * sorting the rows: row ``i`` of the output has pivot ``pivind[i]``. If
 * ``max_ops`` is nonnegative and the simple transformations are estimated to
 * cost more than ``max_ops`` coefficient operations, returns -1 and leaves
 * ``mat`` and ``tsf`` unchanged (when ``U`` is constant, it is applied
 * whatever ``max_ops``). */
slong _nmod_poly_mat_popov_from_weak_popov(nmod_poly_mat_t mat,
                                           const slong * shift,
                                           nmod_poly_mat_t tsf,
                                           const slong * pivind,
                                           const slong * pivdeg,
                                           slong max_ops,
                                           orientation_t orient);

//@} // doxygen group: Computing Popov form from a weak Popov form

#ifdef __cplusplus
}
#endif

#endif // NMOD_POLY_MAT_FORMS_H
