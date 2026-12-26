/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_DIVISION_H
#define NMOD_POLY_MAT_DIVISION_H

/** \file nmod_poly_mat_division.h
 *
 * Division with remainder of univariate polynomial matrices, and normal forms
 * modulo the row space (or the column space) of a polynomial matrix.
 *
 * Orientation: as elsewhere in PML, the functions are row-wise, with the
 * quotient on the left: `A = Q B + R`, where `R` is reduced with respect to
 * the columns of `B`. This is `right_quo_rem` and `reduce` (row-wise) in
 * SageMath. The left division `A = B Q + R` (`left_quo_rem` in SageMath) and
 * the column-wise normal forms are obtained by transposition.
 *
 * Conventions for all functions below:
 *  - the outputs `Q` and `R` must be initialized with the dimensions given in
 *  the documentation of each function (they are not resized), and with the
 *  same modulus as the inputs;
 *  - either of `Q` and `R` may be `NULL`, in which case it is not returned
 *  (and the remainder is not computed if it is not needed);
 *  - `Q` and `R` may alias `A` (when the dimensions allow it), but not `B`,
 *  and they must not alias each other;
 *  - when a function fails (returns `0`), `Q` and `R` are not modified.
 *
 * The modulus is assumed to be prime.
 */

#include <flint/nmod_types.h>

#include "pml.h"
#include "nmod_poly_mat_forms.h"     /* for orientation_t */
#include "nmod_poly_mat_multiply.h"  /* for nmod_poly_mat_mulmid_precomp_right_t */

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/*                DIVISION WITH REMAINDER                     */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name Division with remainder
 * \anchor Division
 *
 * Let `A` be a `k x n` polynomial matrix and `B` an `m x n` polynomial
 * matrix. A (right) division with remainder of `A` by `B` is a pair `(Q, R)`
 * of polynomial matrices, of sizes `k x m` and `k x n`, such that `A = Q B +
 * R` and `deg(R[i,j]) < cdeg(B)[j]` for all `i` and `j`, where `cdeg(B)` is
 * the column degree of `B` (in particular, `R[:,j]` must be zero if `B[:,j]`
 * is zero).
 *
 * <b>Quotient at infinity.</b> If `B` is square and nonsingular, there is a
 * unique pair `(Q, R)` such that `A = Q B + R` and `R B^{-1}` is strictly
 * proper (each entry is a rational fraction whose numerator has degree less
 * than its denominator): `Q` is the polynomial part of `A B^{-1}`. It is a
 * division with remainder: writing `R = F B` with `F = R B^{-1}` strictly
 * proper, each `R[i,j] = sum_l F[i,l] B[l,j]` has degree less than
 * `cdeg(B)[j]`. If `B` is column reduced, it is the only division with
 * remainder (predictable degree property); otherwise, there may be others.
 *
 * <b>Shifts.</b> It is computed by expansion at infinity: let `rshift` (on
 * the rows of `B`) and `cshift` (on its columns) be such that `deg(B[i,j]) <=
 * rshift[i] + cshift[j]` for all `i, j`, and such that the constant matrix
 * `L` whose entry `(i,j)` is the coefficient of degree `rshift[i] +
 * cshift[j]` of `B[i,j]` is invertible. Equivalently, `B` is row reduced for
 * the shift `-cshift`, with `(-cshift)`-row degree `rshift` and leading
 * matrix `L`; or column reduced for the shift `-rshift`, with
 * `(-rshift)`-column degree `cshift` (each row and each column of `L` is
 * nonzero). Let `a = rdeg_{-cshift}(A)` (see @ref RowAndColumnDegrees) and
 * `y = 1/x`. Then `Bt = x^{-rshift} B x^{-cshift}` and `At = x^{-a} A
 * x^{-cshift}` (with `x^{v}` the diagonal matrix of the `x^{v[i]}`) are
 * polynomial matrices in `y`, with `Bt(0) = L` invertible, and `A B^{-1} =
 * x^{a} (At Bt^{-1}) x^{-rshift}`. Hence `Q[i,j]` is the reverse with
 * respect to `a[i] - rshift[j]` of `S[i,j]`, where `S = At Bt^{-1} mod
 * y^sigma` with `sigma = max(a) - min(rshift) + 1`. The series solution `S`
 * is computed by ::nmod_poly_mat_solve_series, and its cost is driven by the
 * degree of the quotient, not by the degrees of `A` and `B`. Then `R = A - Q
 * B` is computed modulo `x^{cdeg(B)[j]}` on column `j`, by wrapped or low
 * products (see ::_nmod_poly_mat_sub_mul_wrap). Classical cases: `B` column
 * reduced (`rshift = 0`, `cshift = cdeg(B)`); `B` row reduced for a shift
 * `s` (`rshift = rdeg_s(B)`, `cshift = -s`); the pivot columns of a Popov
 * form (`rshift = 0`, `cshift` = the pivot degrees, `L` the identity); the
 * dual potentials of the assignment problem on the degrees of `B`, when the
 * bound on the degree of its determinant is reached (see
 * ::_nmod_poly_mat_degree_det_bound_potentials).
 *
 * <b>Unbalanced degrees.</b> The row `i` of `S` only needs the precision
 * `a[i] - min(rshift) + 1`, and the column `j` of `R` only needs the
 * coefficients below `cdeg(B)[j]`: the rows of `A` are processed by groups
 * of close quotient lengths (one series solution per group), and the
 * columns of `R` by groups of close bounds (one product per group, the
 * columns with bound zero being zero). Sorted by increasing length, a group
 * starting at length `v0` receives the next lengths `v` such that `v < 2 v0`
 * or `v < g`, by default with `g = 32` for the rows and `g = 8` for the
 * columns.
 *
 * <b>Schoolbook.</b> For `rshift = 0` (or constant, by adding this constant
 * to `cshift`) and small degrees, with `c = cshift` and `L` the column
 * leading matrix: level by level from the top, with `V` the coefficients of
 * degree `t + c[j]` of the current remainder, `Q_t = V
 * L^{-1}` and `R = R - x^t Q_t B` (one product of constant matrices, by the
 * column linearization of `B`, see @ref Linearization). This costs about `k
 * m (m + sum(c)) sigma` operations and gives `R` with `Q`. It is used when
 * `D sigma <= T`, `D = sum(cdeg(B)) / m` being the average column degree of
 * `B` (all its columns) and `sigma` the largest quotient length, by default
 * with `T = 4608` if one row of `A` has a nonzero quotient and `m >= 16`,
 * otherwise `T = 512` for a modulus of more than 52 bits (with IFMA, `T = 64`
 * for more than 8 such rows) and `T = 1024` for smaller moduli. If only `Q` is
 * wanted, it is used when `D sigma <= T / k`, by default with `T = 128`, with
 * `k` the number of rows of `A` with a nonzero quotient.
 *
 * <b>Thresholds.</b> Those of this file depend on the machine: their
 * defaults and the rules are in `nmod_poly_mat_extra/impl.h`
 * (`NMOD_POLY_MAT_DIVREM_*`), and `make tune` fits them.
 *
 * <b>Other cases.</b> If `B` is rectangular, or square and singular, a
 * division with remainder may not exist. With the shift `s = -cdeg(B)`, it
 * exists if and only if the normal form `R` of `A` modulo the row space of
 * `B` for `s` (see @ref NormalForm) satisfies `deg(R[:,j]) < cdeg(B)[j]` for
 * all `j` (the normal form does not increase the `s`-row degree, and this
 * degree condition is `rdeg_s(R) < 0`). This is SageMath's approach.
 *
 * <b>Options of the underscore variants</b> (for tests and profiles; an
 * exception is thrown for larger values):
 *  - `method`: `0` for the series solution with the rows of `A` grouped by
 *  quotient length, `1` for one series solution for all rows, `2` for the
 *  schoolbook (if `rshift` is constant; otherwise the same as `0`); a
 *  negative value for the default rule;
 *  - `rem`, for the series solution: `0` for a full product `Q B`, `1` for one
 *  low product at the largest column degree of `B`, `2` for one low product
 *  per group of columns of close column degrees, `3` for one wrapped or low
 *  product per group, as chosen by the rule of ::_nmod_poly_mat_sub_mul_wrap;
 *  a negative value for the default (`3`).
 */
//@{

/** Division with given shifts (see @ref Division): `B` is `m x m`, `rshift`
 * and `cshift` have length `m` (`NULL` meaning zero), with `deg(B[i,j]) <=
 * rshift[i] + cshift[j]` and an invertible matrix of the coefficients of
 * degree `rshift[i] + cshift[j]`, that is, `B` is `(-cshift)`-row reduced
 * with `(-cshift)`-row degree `rshift`. For `A` `k x m`, computes `Q` and `R`
 * (both `k x m`) with `A = Q B + R` and `R B^{-1}` strictly proper; then
 * `deg(R[:,j]) < cdeg(B)[j]`. Returns `1`, or `0` if the condition on `B`
 * does not hold.
 *
 * Size of the integers (see @ref IntegerSizes): `|rshift[i]|`,
 * `|cshift[j]|`, `deg(A)` and `deg(B)` are assumed to be at most `WORD_MAX /
 * 8`, so that the shifted degrees, the reversal bounds and the precision of
 * the series solution (at most `WORD_MAX / 2`) do not overflow. */
int nmod_poly_mat_divrem_right_shifts(nmod_poly_mat_t Q,
                                      nmod_poly_mat_t R,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t B,
                                      const slong * rshift,
                                      const slong * cshift);

/** Same as ::nmod_poly_mat_divrem_right_shifts, with the options `method`
 * and `rem` (see @ref Division). */
int _nmod_poly_mat_divrem_right_shifts(nmod_poly_mat_t Q,
                                       nmod_poly_mat_t R,
                                       const nmod_poly_mat_t A,
                                       const nmod_poly_mat_t B,
                                       const slong * rshift,
                                       const slong * cshift,
                                       int method,
                                       int rem);

/** Division by a column reduced matrix: `B` is `m x m` column reduced, `A`
 * is `k x m`; computes the unique `Q` and `R` (both `k x m`) such that `A = Q
 * B + R` and `cdeg(R) < cdeg(B)` entrywise. Returns `1`, or `0` if `B` is
 * not column reduced (zero column, or singular column leading matrix). This
 * is ::nmod_poly_mat_divrem_right_shifts with `rshift = 0` and `cshift =
 * cdeg(B)` (schoolbook for small degrees, see @ref Division).
 *
 * For `m = 1`, with `lq = deg(A) - deg(B) + 1` (`deg(A)` the largest degree of
 * an entry of `A`), the entries of `A` are divided by `nmod_poly_divrem` if
 * `deg(B) < 256` or `lq <= deg(B) / 4`, and the matrix code is used otherwise
 * (default thresholds). With IFMA, the matrix code is also used when
 * `deg(B) >= 256`, `lq <= 80`, and `lq >= 4` (`lq >= 64` if `A` has several rows
 * and the products take several transforms), unless `nmod_poly_divrem`
 * accumulates in one word. Size of the integers: as in
 * ::nmod_poly_mat_divrem_right_shifts. */
int nmod_poly_mat_divrem_right_column_reduced(nmod_poly_mat_t Q,
                                              nmod_poly_mat_t R,
                                              const nmod_poly_mat_t A,
                                              const nmod_poly_mat_t B);

/** Same as ::nmod_poly_mat_divrem_right_column_reduced, with the options
 * `method` and `rem` (see @ref Division); for `m = 1`, the entrywise
 * division is only used with the default `method`. */
int _nmod_poly_mat_divrem_right_column_reduced(nmod_poly_mat_t Q,
                                               nmod_poly_mat_t R,
                                               const nmod_poly_mat_t A,
                                               const nmod_poly_mat_t B,
                                               int method,
                                               int rem);

/** Division by a row reduced matrix: `B` is `m x n` of full row rank and
 * row reduced for `shift` (length `n`, `NULL` meaning zero; weak Popov form
 * is not required), `A` is `k x n`. With `J` the set of `m` columns defined
 * below, computes `Q` (`k x m`) and `R` (`k x n`) such that `A = Q B + R`,
 * `R[:,J] B[:,J]^{-1}` is strictly proper, and the other columns of `R` are
 * those of `A - Q B`. `J` is the `shift`-pivot index of `B` (ROW_LOWER) if
 * it has pairwise distinct entries (`B` in `shift`-weak Popov form), and
 * otherwise the first `m` independent columns of the `shift`-leading matrix
 * of `B`. For square `B`, `J` is all columns and `(Q, R)` is that of
 * ::nmod_poly_mat_divrem_right. Returns `1`, or `0` if `B` is not
 * `shift`-row reduced of full row rank.
 *
 * Algorithm: ::nmod_poly_mat_divrem_right_shifts on the columns `J` with
 * `rshift = rdeg_shift(B)` and `cshift = -shift[J]`. Size of the integers:
 * as in ::nmod_poly_mat_divrem_right_shifts for these shifts. */
int nmod_poly_mat_divrem_right_row_reduced(nmod_poly_mat_t Q,
                                           nmod_poly_mat_t R,
                                           const nmod_poly_mat_t A,
                                           const nmod_poly_mat_t B,
                                           const slong * shift);

/** Same as ::nmod_poly_mat_divrem_right_row_reduced, with the options
 * `method` and `rem` (see @ref Division), and `J` written in `pivind` (`m`
 * entries) if it is not `NULL` and the function succeeds. */
int _nmod_poly_mat_divrem_right_row_reduced(nmod_poly_mat_t Q,
                                            nmod_poly_mat_t R,
                                            slong * pivind,
                                            const nmod_poly_mat_t A,
                                            const nmod_poly_mat_t B,
                                            const slong * shift,
                                            int method,
                                            int rem);

/** Right division with remainder (see @ref Division): for `A` `k x n` and
 * `B` `m x n`, computes `Q` (`k x m`) and `R` (`k x n`) such that `A = Q B +
 * R` and `deg(R[:,j]) < cdeg(B)[j]` for all `j` (`R[:,j]` zero if `B[:,j]`
 * is zero), if such a pair exists. Returns `1` if it exists, `0` otherwise.
 * This is SageMath's `right_quo_rem`.
 *
 * - `B` square nonsingular: `Q` is the polynomial part of `A B^{-1}`, by
 *   ::nmod_poly_mat_divrem_right_column_reduced if `B` is column reduced,
 *   ::nmod_poly_mat_divrem_right_row_reduced if it is row reduced,
 *   ::nmod_poly_mat_divrem_right_shifts with the dual potentials of the
 *   assignment problem on its degrees if they give an invertible leading
 *   matrix (generic coefficients), and otherwise as the quotient of `A V` by
 *   a column reduced form `B V` (`V` unimodular, from a weak Popov form of
 *   `B^T`, see ::nmod_poly_mat_weak_popov_iter).
 * - otherwise: the normal form of `A` for the shift `-cdeg(B)`, see
 *   ::nmod_poly_mat_reduce. If `B` does not have full row rank, the quotient
 *   is not unique; the one returned comes from the transformation to a weak
 *   Popov form of `B`, and may have a large degree.
 *
 * Differences with SageMath: for `B` of full column rank with more rows than
 * columns, or square and singular, SageMath first takes the polynomial part
 * of a rational solution of `X B = A`, which may differ from the result
 * here; SageMath rejects every `B` with a zero column (its test uses the
 * degree `-1` for zero polynomials).
 *
 * Size of the integers: the conditions of the functions called, for shifts
 * bounded by `deg(B) + 1` (or `4 m (deg(B) + 1)` for the potentials); they
 * only involve degrees and dimensions. */
int nmod_poly_mat_divrem_right(nmod_poly_mat_t Q,
                               nmod_poly_mat_t R,
                               const nmod_poly_mat_t A,
                               const nmod_poly_mat_t B);

/** The cases of ::nmod_poly_mat_divrem_right, as reported by
 * ::_nmod_poly_mat_divrem_right */
#define NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCED 0   /**< column reduced (or `m = 0`) */
#define NMOD_POLY_MAT_DIVREM_PATH_ROW_REDUCED 1      /**< row reduced */
#define NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCTION 2 /**< column reduced form */
#define NMOD_POLY_MAT_DIVREM_PATH_NORMAL_FORM 3      /**< normal form */
#define NMOD_POLY_MAT_DIVREM_PATH_POTENTIALS 4       /**< shifts from the potentials */

/** Same as ::nmod_poly_mat_divrem_right, with the options `method` and `rem`
 * (see @ref Division), the shifts from the potentials tried only if
 * `potentials` is nonzero, and the case which gave the result written in
 * `path` if it is not `NULL` (one of the `NMOD_POLY_MAT_DIVREM_PATH_`
 * values). For tests and profiles. */
int _nmod_poly_mat_divrem_right(nmod_poly_mat_t Q,
                                nmod_poly_mat_t R,
                                const nmod_poly_mat_t A,
                                const nmod_poly_mat_t B,
                                int method,
                                int rem,
                                int potentials,
                                int * path);

/** Left division with remainder: for `A` `n x k` and `B` `n x m`, computes
 * `Q` (`m x k`) and `R` (`n x k`) such that `A = B Q + R` and `deg(R[i,:]) <
 * rdeg(B)[i]` for all `i`, if such a pair exists (SageMath's
 * `left_quo_rem`). This is ::nmod_poly_mat_divrem_right on the transposes:
 * same return value, conventions and integer sizes. */
int nmod_poly_mat_divrem_left(nmod_poly_mat_t Q,
                              nmod_poly_mat_t R,
                              const nmod_poly_mat_t A,
                              const nmod_poly_mat_t B);

//@} // doxygen group: Division with remainder

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/*                   FIXED DIVISOR                            */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name Division by a fixed divisor
 * \anchor DivisionPrecomp
 *
 * Divisions of several matrices `A` (any number `k` of rows) by the same `m
 * x m` column reduced matrix `B`, with a quotient length bound `sigma`: the
 * supported dividends are those with `deg(A[i,j]) < cdeg(B)[j] + sigma` for
 * all `i, j` (that is, `deg(Q) < sigma`). Two precomputations:
 *  - series: the inverse of `Bt = x^{-cdeg(B)} B(1/y)` modulo `y^sigma`
 *  (::_nmod_poly_mat_inv_series), with the stored transforms of the products
 *  by this inverse (see ::nmod_poly_mat_mulmid_precomp_right_init) and by `B`
 *  for the remainder (see ::_nmod_poly_mat_sub_mul_wrap_precomp_init, wrapped
 *  or low product, one product at the largest column degree of `B`, without
 *  groups of columns); a division is then one reversal, one product for the
 *  quotient, one reversal, and one product for the remainder;
 *  - schoolbook: the inverse of the column leading matrix of `B` and the
 *  column linearization of `B` (see @ref Division);
 *  - none: each division calls ::nmod_poly_mat_divrem_right_column_reduced.
 *
 * Rule: the schoolbook if `D sigma <= 224` with `D = sum(cdeg(B)) / m` the
 * average column degree, otherwise none if `m <= 4`, `sigma <= 8` and
 * `max(cdeg(B)) >= 256`, otherwise the series (default thresholds). With IFMA
 * and `m = 1`, this rule applies only if `sigma >= T`, and otherwise there is
 * no precomputation: `T = 12` if the products take a single transform and
 * `nmod_poly_divrem` does not accumulate in one word, and `T = 256` in the
 * other cases. As in ::nmod_poly_mat_mulmid_precomp_right_init, `B` is not
 * copied: it must not be modified or cleared while the precomputation is in
 * use.
 */
//@{

typedef struct
{
    const nmod_poly_mat_struct * B;  /* the divisor (not copied) */
    slong sigma;                     /* bound on the quotient length */
    int method;                      /* 0: series, 1: none, 2: schoolbook */
    void * data;                     /* precomputed data, see division.c */
}
nmod_poly_mat_divrem_precomp_struct;

typedef nmod_poly_mat_divrem_precomp_struct nmod_poly_mat_divrem_precomp_t[1];

/** Initializes the precomputation for the divisor `B` (`m x m`, column
 * reduced) and quotients of length at most `sigma` (`sigma` less than `1` is
 * taken as `1`). Returns `1`, or `0` if `B` is not column reduced (then
 * `pre` must not be used, and needs no clear). */
int nmod_poly_mat_divrem_precomp_init(nmod_poly_mat_divrem_precomp_t pre,
                                      const nmod_poly_mat_t B,
                                      slong sigma);

/** Same as ::nmod_poly_mat_divrem_precomp_init, with the precomputation
 * given by `method`: `0` for the series, `1` for none, `2` for the
 * schoolbook, negative for the rule; an exception is thrown for other
 * values. For tests and profiles. */
int _nmod_poly_mat_divrem_precomp_init(nmod_poly_mat_divrem_precomp_t pre,
                                       const nmod_poly_mat_t B,
                                       slong sigma,
                                       int method);

/** Same output as ::nmod_poly_mat_divrem_right_column_reduced for the
 * divisor of `pre` (`A` is `k x m`, `Q` and `R` are `k x m`). If the
 * quotient has length more than the bound given at initialization, the
 * precomputation is not used (::nmod_poly_mat_divrem_right_column_reduced
 * is called). Same conventions for `NULL` outputs and aliasing. */
void nmod_poly_mat_divrem_precomp(nmod_poly_mat_t Q,
                                  nmod_poly_mat_t R,
                                  const nmod_poly_mat_t A,
                                  const nmod_poly_mat_divrem_precomp_t pre);

void nmod_poly_mat_divrem_precomp_clear(nmod_poly_mat_divrem_precomp_t pre);

//@} // doxygen group: Division by a fixed divisor

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/*                     NORMAL FORMS                           */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name Normal forms
 * \anchor NormalForm
 *
 * Consider a row-wise orientation (ROW_LOWER or ROW_UPPER, see @ref
 * orientation_t), an `m x n` polynomial matrix `B` of rank `r`, and a shift
 * `s` of length `n`. Let `P` be the `s`-Popov form of the row space of `B`
 * (`r x n`, see @ref MatrixForms), with `s`-pivot index `J = (j_1, ...,
 * j_r)` and `s`-pivot degree `delta`. The normal form of a row vector `a`
 * modulo the row space of `B` for the shift `s` is the unique row vector
 * `rr` such that `a - rr` is in the row space of `B` and `deg(rr[j_l]) <
 * delta_l` for all `l`. For a `k x n` matrix `A`, the normal form `R` is
 * formed by the normal forms of its rows, and a quotient is a `k x m` matrix
 * `Q` such that `A = Q B + R`; it is unique if and only if `B` has full row
 * rank. The normal form does not increase the `s`-degree.
 *
 * Direct method: if `W` (same row space) has pairwise distinct columns `J`
 * and integers `delta` such that `W[:,J]` is column reduced with column
 * degree `delta`, then `(Q', R[:,J])` is the division of `A[:,J]` by
 * `W[:,J]` (shifts `0` and `delta`), and the other columns of `R` are those
 * of `A - Q' W`. This holds for the `s`-Popov form, and for an `s`-weak
 * Popov form whose transformation to the `s`-Popov form is constant, which
 * is the case for most weak Popov forms met in practice.
 *
 * Column-wise (COL_UPPER, COL_LOWER): transposition, `A = B Q + R` for `A`
 * `n x k` and `B` `n x m`, `Q` `m x k`; ROW_LOWER corresponds to COL_UPPER and
 * ROW_UPPER to COL_LOWER. SageMath's `reduce` uses ROW_LOWER and COL_UPPER.
 *
 * Dimensions (row-wise): `A` `k x n`, `B` `m x n`, `R` `k x n`, `Q` `k x m`,
 * shift of length `n` (`NULL` meaning zero). Size of the integers: `deg(A)`,
 * `deg(B)` and the `|shift[j]|` are assumed to be at most `WORD_MAX / 16`
 * (weak Popov form algorithms, and the direct method with pivot degrees at
 * most `deg(B) + max(shift) - min(shift)`).
 */
//@{

/** Normal form `R` of `A` modulo the row space of `P` (column space, for
 * column-wise orientations) for `shift` and `orient`, where `P` is in
 * `shift`-Popov form (no zero row); if `Q` is not `NULL`, `A = Q P + R` (`A
 * = P Q + R` column-wise). Only cheap checks: returns `0` if `P` has a zero
 * row, or pivots which are not pairwise distinct, or pivot columns which are
 * not column reduced with the pivot degrees as column degrees; otherwise
 * `1`. */
int nmod_poly_mat_reduce_popov(nmod_poly_mat_t R,
                               nmod_poly_mat_t Q,
                               const nmod_poly_mat_t A,
                               const nmod_poly_mat_t P,
                               const slong * shift,
                               orientation_t orient);

/** Same as ::nmod_poly_mat_reduce_popov, for `W` in `shift`-weak Popov form
 * (no zero row): direct method if the pivot columns of `W` are column
 * reduced with the pivot degrees as column degrees, and otherwise after
 * normalization of a copy of `W` by ::_nmod_poly_mat_popov_from_weak_popov
 * (with the transformation only if `Q` is wanted). Returns `0` if `W` has a
 * zero row or pivots which are not pairwise distinct, `1` otherwise. */
int nmod_poly_mat_reduce_weak_popov(nmod_poly_mat_t R,
                                    nmod_poly_mat_t Q,
                                    const nmod_poly_mat_t A,
                                    const nmod_poly_mat_t W,
                                    const slong * shift,
                                    orientation_t orient);

/** Normal form `R` of `A` modulo the row space (column space) of any `B`,
 * and if `Q` is not `NULL` a quotient with `A = Q B + R` (`A = B Q + R`
 * column-wise); returns the rank of `B`. If the nonzero rows of `B` are in
 * `shift`-weak Popov form, this is ::nmod_poly_mat_reduce_weak_popov on
 * them; otherwise, a `shift`-ordered weak Popov form of `B` is computed
 * first (::nmod_poly_mat_ordered_weak_popov_iter, with the transformation
 * `U` if `Q` is wanted), and `Q = Q' U`. If `B` does not have full row rank,
 * the quotient is not unique, and the one returned may have a large degree
 * (it comes from `U`). */
slong nmod_poly_mat_reduce(nmod_poly_mat_t R,
                           nmod_poly_mat_t Q,
                           const nmod_poly_mat_t A,
                           const nmod_poly_mat_t B,
                           const slong * shift,
                           orientation_t orient);

/** Same as ::nmod_poly_mat_reduce, with the options `method` and `rem` (see
 * @ref Division) of the direct method. For tests and profiles. */
slong _nmod_poly_mat_reduce(nmod_poly_mat_t R,
                            nmod_poly_mat_t Q,
                            const nmod_poly_mat_t A,
                            const nmod_poly_mat_t B,
                            const slong * shift,
                            orientation_t orient,
                            int method,
                            int rem);

/** Direct method (see @ref NormalForm): `B` is `m x n`, `pivind` holds `m`
 * pairwise distinct column indices and `pivdeg` `m` nonnegative integers,
 * and `B[:,pivind]` is assumed to be column reduced with column degree
 * `pivdeg` (`0` is returned if some `deg(B[i, pivind[l]]) > pivdeg[l]` or the
 * leading matrix is singular). Computes `R` (`k x n`) with `A - R` in the row
 * space of `B` and `deg(R[:, pivind[l]]) < pivdeg[l]`, and `Q` (`k x m`)
 * with `A = Q B + R`. For `B` in `s`-Popov form with its pivot profile, `R`
 * is the normal form. Algorithm: ::nmod_poly_mat_divrem_right_shifts on the
 * pivot columns with the shifts `0` and `pivdeg` (with the schoolbook, the
 * other columns are updated by the same products; with the series, they are
 * computed by a full product). Size of the integers: as in
 * ::nmod_poly_mat_divrem_right_shifts. */
int nmod_poly_mat_reduce_with_pivots(nmod_poly_mat_t R,
                                     nmod_poly_mat_t Q,
                                     const nmod_poly_mat_t A,
                                     const nmod_poly_mat_t B,
                                     const slong * pivind,
                                     const slong * pivdeg);

/** Same as ::nmod_poly_mat_reduce_with_pivots, with the options `method`
 * and `rem` (see @ref Division), `D` being the average column degree of `B`
 * (all columns) in the rule. For tests and profiles. */
int _nmod_poly_mat_reduce_with_pivots(nmod_poly_mat_t R,
                                      nmod_poly_mat_t Q,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t B,
                                      const slong * pivind,
                                      const slong * pivdeg,
                                      int method,
                                      int rem);

//@} // doxygen group: Normal forms

#ifdef __cplusplus
}
#endif

#endif /* NMOD_POLY_MAT_DIVISION_H */
