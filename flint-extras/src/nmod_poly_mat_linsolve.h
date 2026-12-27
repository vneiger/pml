/*
    Copyright (C) 2025 Gilles Villard
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_LINSOLVE_H
#define NMOD_POLY_MAT_LINSOLVE_H

/** \file nmod_poly_mat_linsolve.h
 *
 * Solving linear systems with univariate polynomial matrices: power series
 * solution (truncated at some order), and solution over the polynomials (with
 * a denominator).
 *
 * Orientation: the systems below are row-wise, that is, `X A = B` or `u A =
 * den b` with the unknown on the left of `A`, as for the left kernel and
 * approximant bases elsewhere in PML. This differs from FLINT's solving
 * functions (`nmod_mat_solve`, `nmod_poly_mat_solve`, ...), which solve `A X =
 * B`. 
 *
 * \todo Warning: these solving functions are not finalized yet, and this
 * convention (as well as their interfaces) may change in the future.
 *
 * \todo general interface for the solution over the polynomials, choosing
 * among the algorithms below
 */

#include <flint/nmod_types.h>

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/*                  POWER SERIES SOLUTION                     */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name Power series solution
 * \anchor SeriesSolve
 *
 * For an `m x m` polynomial matrix `A` whose constant coefficient `A(0)` is
 * invertible, an `n x m` polynomial matrix `B`, and a nonnegative integer
 * `prec`, the power series solution of `X A = B` at precision `prec` is the
 * unique `n x m` polynomial matrix `X` of degree less than `prec` such that
 * `X A = B mod x^prec`; in other words, `X = B A^{-1} mod x^prec`, where
 * `A^{-1}` is the inverse of `A` in the ring of matrices over the power
 * series.
 */
//@{

/** Computes the power series solution `X = B A^{-1} mod x^prec` (see @ref
 * SeriesSolve), choosing among the algorithms below depending on the
 * dimensions, on `prec`, on the degree `d` of `A` (modulo `x^prec`), and on
 * the number of primes of the fft_small transforms for this modulus (see the
 * code for the rule):
 *  - for `m = 1`, each row of `X` is computed by `nmod_poly_div_series`;
 *  - for small degrees (`d` up to 12 to 96, depending on `m`, the modulus,
 *  and whether FLINT multiplies matrices with AVX-512 IFMA),
 *  ::nmod_poly_mat_solve_series_basecase;
 *  - otherwise, ::nmod_poly_mat_solve_series_divconquer if `prec n` is at most
 *  3 times `m d` (that is, when the precision is not much larger than the
 *  degree, or for few rows), and ::nmod_poly_mat_solve_series_dixon with its
 *  default order beyond;
 *  - instead of these two, the truncated inverse at order `prec`
 *  (::nmod_poly_mat_inv_series) followed by one product, for many rows and
 *  `prec` not much larger than `d`: when `n >= 2 m` and `prec / (d + 1)` is
 *  at most a few times `n / m`; also when `n >= m`, `prec <= 2 (d + 1)` and
 *  `d` is a few hundreds or more, for `m <= 4`, moduli above 52 bits, or
 *  moduli needing a single transform (thresholds measured on one machine
 *  only, to be retuned);
 *  - for `prec` at most a few times `d` (e.g. the quotient of a division
 *  with remainder), the rule is adapted: a larger bound for the basecase with
 *  moduli above 52 bits, and for `n <= m` with moduli of 33 to 52 bits when
 *  FLINT multiplies matrices with AVX-512 IFMA; the divide and conquer for
 *  `m >= 32`, `d <= 8` and `n >= m/4` (above 52 bits).
 *
 * Same conventions as ::nmod_poly_mat_solve_series_dixon (dimensions,
 * aliasing, return value, coefficients used).
 *
 * Size of the integers (see @ref IntegerSizes): the conditions of the
 * function that is called are assumed.
 *
 * The rule was measured on five machines (Intel Xeon with and without
 * AVX-512 IFMA, Intel Core Ultra with AVX2, Apple M4), for primes of 17 to
 * 60 bits: on average 4% to 5% slower than the best of the three methods for
 * each input, at most 3.3 times slower.
 */
int nmod_poly_mat_solve_series(nmod_poly_mat_t X,
                               const nmod_poly_mat_t A,
                               const nmod_poly_mat_t B,
                               slong prec);

/** Same as ::nmod_poly_mat_solve_series, with the algorithm given by
 * `method` instead of the rule: 0 for ::nmod_poly_mat_solve_series_basecase,
 * 1 for ::nmod_poly_mat_solve_series_divconquer, 2 for
 * ::nmod_poly_mat_solve_series_dixon with its default order, 3 for the
 * truncated inverse of `A` at order `prec` (::nmod_poly_mat_inv_series)
 * followed by one product (::nmod_poly_mat_mulmid), and a negative value for
 * the rule. The cases settled before the rule (`m = 1`, `A` constant modulo
 * `x^prec`, no row in `B`) do not depend on `method`. An exception is thrown
 * if `method` is larger than 3. For tests and profiles. */
int _nmod_poly_mat_solve_series(nmod_poly_mat_t X,
                                const nmod_poly_mat_t A,
                                const nmod_poly_mat_t B,
                                slong prec,
                                int method);

/** Computes the power series solution `X = B A^{-1} mod x^prec` (see @ref
 * SeriesSolve) coefficient by coefficient: with `d = min(deg(A), prec - 1)`,
 * `Ahat_i = - A_i A_0^{-1}` for `1 <= i <= d` (where `A = sum_i A_i x^i`, and
 * similarly for `B` and `X`), and `Bbar_t = B_t A_0^{-1}`,
 *
 *     X_t = Bbar_t + sum_{1 <= i <= min(t, d)} X_{t-i} Ahat_i,
 *
 * the sum being one product of an `n x (k m)` matrix by a `(k m) x m` matrix
 * (with `k = min(t, d)`). The matrices `Ahat_i` cost one product of a
 * `(d m) x m` matrix by `A_0^{-1}`, and the `Bbar_t` are computed by products
 * of `A_0^{-1}` by several coefficients of `B` at once.
 *
 * This is Dixon's lifting with order 1 (see
 * ::nmod_poly_mat_solve_series_dixon), applied to the equivalent system
 * `X Abar = Bbar`, where `Abar = A A_0^{-1}`: since `Abar(0)` is the identity,
 * the truncated inverse at order 1 is the identity, and one step is a single
 * product instead of two (multiplying by `A_0^{-1}`, then updating the
 * residue). Besides, instead of keeping a residue and pushing the
 * contribution of each new coefficient of `X` onto the next ones, each `X_t`
 * is computed from `B_t` and from the last `d` coefficients of `X`, kept in a
 * buffer. Dixon's lifting with a larger order works on chunks of
 * coefficients with products of polynomial matrices: its cost per
 * coefficient of `X` hardly grows with `d`, but it first computes a
 * truncated inverse of `A`, and its products have overheads that the
 * products of constant matrices above avoid when `d` is small.
 *
 * For small dimensions (`n <= 8` and `m` up to 2 to 6, depending on `n`, the
 * modulus and the machine; see the code), these products are computed as `n
 * m` dot products, which avoids the overhead of `nmod_mat_mul` on such small
 * matrices.
 *
 * Cost: about `n m^2 prec d` operations, at the speed of products of
 * matrices with `n` rows, plus `d m^3` for the `Ahat_i`: this is the fastest
 * method for small degrees `d` (see ::nmod_poly_mat_solve_series).
 *
 * Same conventions as ::nmod_poly_mat_solve_series_dixon (dimensions,
 * aliasing, return value, coefficients used).
 *
 * Memory: besides the output, about `n m (5 d + 64)` words for a buffer of
 * the last coefficients of `X`, and `d m^2` for the `Ahat_i`.
 *
 * Size of the integers (see @ref IntegerSizes): `prec` is assumed to be at
 * most `WORD_MAX / 2`.
 */
int nmod_poly_mat_solve_series_basecase(nmod_poly_mat_t X,
                                        const nmod_poly_mat_t A,
                                        const nmod_poly_mat_t B,
                                        slong prec);

/** Same as ::nmod_poly_mat_solve_series_basecase, with the products computed
 * as dot products if `dots` is 1, by `nmod_mat_mul` if `dots` is 0, and the
 * automatic choice described there if `dots` is -1. For tests and profiles
 * (in particular, to measure the dimensions where dot products pay off). */
int _nmod_poly_mat_solve_series_basecase(nmod_poly_mat_t X,
                                         const nmod_poly_mat_t A,
                                         const nmod_poly_mat_t B,
                                         slong prec,
                                         int dots);

/** Computes the power series solution `X = B A^{-1} mod x^prec` (see @ref
 * SeriesSolve) by divide and conquer on the precision: the coefficients of
 * `X` of degree less than `h` are computed recursively, where `h` is the
 * largest power of two less than `prec`; then the contribution of this part
 * of `X` to the next coefficients of the residue `B - X A` is subtracted by
 * one middle product, and the remaining coefficients are computed
 * recursively. Below a few coefficients (see `base` in
 * ::_nmod_poly_mat_solve_series_divconquer), the coefficients of `X` are
 * computed one by one as in ::nmod_poly_mat_solve_series_basecase, but
 * without forming the `Ahat_i` (one product by the coefficients of `A`, then
 * one by `A_0^{-1}`).
 *
 * With `d = deg(A)`, only the last `min(h, d)` coefficients of the first part
 * contribute, and only to the next `min(prec - h, d)` coefficients of the
 * residue: the middle products have size about `min(h, d)`. Those that have
 * the same size have the same right operand (`A div x`, truncated): its
 * fft_small transforms are computed once and stored (see
 * ::nmod_poly_mat_mulmid_precomp_right_init), except for small sizes and
 * dimensions.
 *
 * Cost: `O(n m^2 M(d) log(d) prec / d)` operations for `d <= prec`, where
 * `M(d)` is the cost of multiplying polynomials of degree `d`; that is,
 * `O~(n m^2 prec)`, without the inversion of `A` at order `d` that Dixon's
 * lifting needs. This is the fastest method when the precision is at most a
 * few times the degree of `A` (Dixon's lifting is then a full Newton
 * inversion), and for moderate degrees (see ::nmod_poly_mat_solve_series).
 *
 * Same conventions as ::nmod_poly_mat_solve_series_dixon (dimensions,
 * aliasing, return value, coefficients used).
 *
 * Memory: besides the output, which holds the residue during the
 * computation, `A div x` is copied, and the stored transforms take about
 * `np` times the size of `A` mod `x^min(4d, prec)`, `np` being the number of
 * primes of the transforms (1 to 3).
 *
 * Size of the integers (see @ref IntegerSizes): `prec` is assumed to be at
 * most `WORD_MAX / 2`.
 */
int nmod_poly_mat_solve_series_divconquer(nmod_poly_mat_t X,
                                          const nmod_poly_mat_t A,
                                          const nmod_poly_mat_t B,
                                          slong prec);

/** Same as ::nmod_poly_mat_solve_series_divconquer, with the width of the
 * leaves of the recursion given by `base` (nonpositive: the default), and the
 * use of stored transforms by `precomp`: 1 to use them whenever the same
 * right operand is used at least twice (and they are available, see
 * ::nmod_poly_mat_mulmid_precomp_right_init), 0 not to, -1 for the automatic
 * choice. For tests and profiles. */
int _nmod_poly_mat_solve_series_divconquer(nmod_poly_mat_t X,
                                           const nmod_poly_mat_t A,
                                           const nmod_poly_mat_t B,
                                           slong prec,
                                           slong base,
                                           int precomp);

/** Computes the power series solution `X = B A^{-1} mod x^prec` (see @ref
 * SeriesSolve) by x-adic lifting à la Dixon: the truncated inverse of `A` at
 * order `order` is computed by ::nmod_poly_mat_inv_series, and then each
 * iteration finds `order` new coefficients of `X`, by a low product with this
 * truncated inverse and a middle product with `A` (to update the residue).
 * The residue is kept of length less than `length(A)`, and each iteration
 * reads only the `order` coefficients of `B` it needs, so that the data
 * movements are linear in `prec` even if `B` has large length.
 *
 * The truncated inverse and `A` are the right operands of all the products:
 * except for small degrees and dimensions (see the code for the rule), their
 * fft_small transforms are computed once and stored (see
 * ::nmod_poly_mat_mulmid_precomp_right_init), so that an iteration only transforms
 * the left operands and the results. The default order is then short, about
 * `deg(A)` for one row in `B` (for one row, the stored transforms make each
 * iteration cost about `m^2` pointwise products per coefficient of `X`, and a
 * longer order only makes the truncated inverse more expensive), longer for
 * more rows. Without stored transforms, the default order is `8 length(A)`.
 * When the order is at least `prec` (a single iteration: the truncated
 * inverse at order `prec` and one low product), no transforms are stored.
 *
 *  - `X` must be initialized with the same dimensions as `B`; it may alias
 *  `A` or `B`;
 *  - the return value is `1` if `A(0)` is invertible (or if `prec` is zero,
 *  or if `m` is zero), and `0` otherwise, in which case `X` is not modified;
 *  - if `order` is nonpositive, the default order is used: `N - w + 1` with
 *  stored transforms, where `N` is the smallest power of two at least
 *  `max(16, 2 f deg(A))` (`f = 1` for one row in `B`, 2 up to 4 rows, 4 up to
 *  16 rows, 8 beyond) and `w = max(deg(A), min(length(B), (N+1)/2))`, so that
 *  the transforms of the low product have length `N`; and `8 length(A)` (or
 *  `1` if `A` is zero) otherwise; in any case, `order` is reduced to `prec`
 *  if it is larger;
 *  - only the coefficients of `A` and `B` of degree less than `prec` are used;
 *  - nonpositive values of `prec` are considered as `0`.
 *
 * Size of the integers (see @ref IntegerSizes): `min(order, prec)` is
 * assumed to be at most `WORD_MAX / 2` (see ::nmod_poly_mat_inv_series).
 *
 * Memory: the stored transforms take about `np` times the size of the
 * truncated inverse and of `A` at the transform length (np = 1 to 3 primes),
 * that is, a few times the size of `A` with the default order.
 *
 * \todo tuning, on several machines and moduli: the rule for stored
 * transforms and the default orders were measured on one machine (Intel Xeon
 * with AVX-512); on it, against the version without stored transforms (and
 * its default order `8 length(A)`), for one row and `prec = 2 m deg(A) + 1`:
 * 1.5 to 6 times faster from `deg(A)^2 m` of a few thousands (e.g. `m = 64`,
 * `deg(A) = 32`, 60-bit prime: 0.18 s against 1.24 s), 1.2 to 2.2 times
 * faster for 2 to 64 rows, 2 to 6 times faster for `B` of length `prec`.
 * Besides, for `n` close to `m` and `prec` not much larger than `deg(A)`, it
 * may be faster to compute the truncated inverse of `A` at order `prec` and
 * multiply by `B`.
 */
int nmod_poly_mat_solve_series_dixon(nmod_poly_mat_t X,
                                     const nmod_poly_mat_t A,
                                     const nmod_poly_mat_t B,
                                     slong order,
                                     slong prec);

/** Same as ::nmod_poly_mat_solve_series_dixon, with the use of stored
 * transforms given by `precomp`: 1 to use them (when available, see
 * ::nmod_poly_mat_mulmid_precomp_right_init), 0 not to, -1 for the automatic
 * choice; the default order (nonpositive `order`) follows this choice. For
 * tests and profiles (with `precomp = 0`, this is the version without stored
 * transforms). */
int _nmod_poly_mat_solve_series_dixon(nmod_poly_mat_t X,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t B,
                                      slong order,
                                      slong prec,
                                      int precomp);

/** Computes the power series solution `X = B A^{-1} mod x^prec` (see @ref
 * SeriesSolve) by high-order lifting (Storjohann, "High-order lifting and
 * integrality certification", J. Symbolic Comput., 2003).
 *
 * With a block size `e >= deg(A)` and `B` of degree less than `e`, the
 * solution is `X = sum_k x^(k e) (R_k A^{-1} mod x^e)`, where `R_k` (of
 * degree less than `e`) is the residue of Dixon's lifting at order `e`
 * after `k` steps, with `R_0 = B`. These residues are computed by doubling:
 * `R_{k+s} = ((((R_k S_s) div x^(e-1)) mod x^e) A) mod x^e`, where `S_s` is
 * the slice of the coefficients of degree `s e - e + 1` to `s e + e - 1` of
 * `A^{-1}`. From `R_0, ..., R_{s-1}` (stacked in one matrix) and `S_s`, two
 * products give `R_s, ..., R_{2s-1}`, and four products of `m x m` matrices
 * of degree less than `2 e` give `S_{2s}` from `S_s`. With `nb =
 * ceil(prec/e)` residues, there are about `log2(nb)` such steps; the last
 * ones multiply matrices with about `nb n / 2` rows (times the number of
 * chunks of `B`, see below). If `B` has degree at least `e`, its rows are
 * split into chunks of `e` coefficients, `B = sum_t x^(t e) B_t`, and the
 * solutions for all chunks are computed at once (all at precision
 * `prec`).
 *
 * The block size is `e = max(deg(A), length(B))` if `length(B) <= 2
 * deg(A)` (then `B` is not split), and otherwise about `sqrt(prec length(B)
 * n / m)`, at least `deg(A)` and at most `length(B)`, which balances the cost
 * of the residues with that of the truncated inverse and of the slices
 * (`A` and `B` are first truncated at precision `prec`). For constant `A`,
 * this calls ::nmod_poly_mat_solve_series_dixon.
 *
 * Memory: the residues take about `nb n m e` words times the number of
 * chunks of `B`, that is, about `m sqrt(prec length(B) n m)` words for `B`
 * longer than `2 deg(A)`, and at most about `m max(m, n) prec`.
 *
 * Same conventions as ::nmod_poly_mat_solve_series_dixon (dimensions,
 * aliasing, return value, coefficients used).
 *
 * Note: for one row in `B` (and `m` rows or less), Dixon's lifting
 * (::nmod_poly_mat_solve_series_dixon) is faster in practice, even though
 * the cost of high-order lifting, `O~(m^omega e log(nb))` for the slices and
 * the residues when `nb n` is about `m`, is asymptotically smaller than the
 * `O~(m^2 prec)` of Dixon's lifting.
 *
 * Size of the integers (see @ref IntegerSizes): `prec` is assumed to be at
 * most `WORD_MAX / 4` (see ::nmod_poly_mat_inv_series).
 *
 * \todo stored transforms (see ::nmod_poly_mat_mulmid_precomp_right_init):
 * `A` is the right operand of three of the six products of each step, and
 * of the products for the residues; the slice is the right operand of two
 * products of each step; the truncated inverse, of one product of each
 * step and of the final product.
 *
 * \todo `B` of large degree: the chunk `B_t` only needs precision `prec - t
 * e`, and the chunks could rather be added to the residues as they are
 * reached (as in Dixon's lifting) than solved for separately; currently,
 * for one row of degree and precision about `m deg(A)`, the residues have
 * about `sqrt(m)` rows of length about `sqrt(m) deg(A)`.
 */
int nmod_poly_mat_solve_series_high_order_lifting(nmod_poly_mat_t X,
                                                  const nmod_poly_mat_t A,
                                                  const nmod_poly_mat_t B,
                                                  slong prec);

//@} // doxygen group: Power series solution

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/*                SOLUTION OVER THE POLYNOMIALS               */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name Solution over the polynomials
 * \anchor PolySolve
 *
 * For an `m x n` polynomial matrix `A` and a `1 x n` polynomial vector `b`,
 * the functions below compute a `1 x m` polynomial vector `u` and a nonzero
 * polynomial `den` such that `u A = den b`, that is, a solution `u / den` of
 * `y A = b` over the rational fractions, if such a solution exists (that is,
 * if `b` is in the row space of `A` over the rational fractions).
 */
//@{

/** Computes `u` and `den` such that `u A = den b` (see @ref PolySolve), via a
 * kernel basis. Returns `1` if a solution exists, and `0` otherwise, in which
 * case `u` and `den` are not modified.
 *
 * The polynomial vector `u` must be initialized with `1` row and `m` columns;
 * it may alias `A` or `b`. The vector `b` must have `1` row (not checked).
 *
 * The output `den` is monic, and `den` and the entries of `u` have no
 * nontrivial common divisor. If `A` has full row rank (for example, if `A` is
 * square and nonsingular), this specifies a unique solution: `u / den` is the
 * solution of `y A = b` written in lowest terms, with a common denominator.
 *
 * Algorithm: a vector `[-u, den]` with `den` nonzero is sought in the left
 * kernel of the `(m+1) x n` matrix `[A ; b]` (`A` with `b` appended as last
 * row). A kernel basis is computed by ::nmod_poly_mat_kernel_zls_approx, with
 * the shift `s` being the row degree of this matrix, that is, the row degrees
 * of `A` and the degree of `b` (zero rows counting as degree `0`). A solution
 * exists if and only if some row of this basis has a nonzero last entry, and
 * the returned solution is the normalization of such a row with minimal
 * `s`-row degree. Since this basis is `s`-reduced, the predictable degree
 * property shows that this solution has minimal `s`-row degree among all
 * solutions: it minimizes `max(max_i (deg(u_i) + s_i), deg(den) + s_m)`.
 * This is relevant only when `A` does not have full row rank, and in general,
 * several solutions reach this minimal degree.
 *
 * Note: the solution is not necessarily the row of this basis whose `s`-pivot
 * index is the last one; such a row may not exist. For example, for `A = [[x,
 * 1], [x^2 + 1, x]]` and `b = [1, 0]`, the kernel is generated by `[x, -1,
 * 1]`, whose `s`-row degree `2` (for `s = [1, 2, 0]`) is reached at indices
 * `0` and `1`, so that its `s`-pivot index is `1`.
 *
 * Size of the integers (see @ref IntegerSizes): the condition of
 * ::nmod_poly_mat_kernel_zls_approx is assumed, for the matrix `[A ; b]` and
 * the shift `s` described above.
 */
int nmod_poly_mat_linsolve_via_kernel(nmod_poly_mat_t u,
                                      nmod_poly_t den,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t b);

/** Computation of the denominator in ::nmod_poly_mat_linsolve_via_series */
typedef enum
{
    NMOD_POLY_MAT_LINSOLVE_RECONSTRUCTION = 0, /**< by rational reconstruction */
    NMOD_POLY_MAT_LINSOLVE_DETERMINANT = 1,    /**< as the determinant, then reduced */
} linsolve_den_t;

/** Computes `u` and `den` such that `u A = den b` (see @ref PolySolve), for a
 * square matrix `A`, from a power series solution. Same specification as
 * ::nmod_poly_mat_linsolve_via_kernel (return value, normalization of the
 * output, aliasing), except that `A` must be square: an exception is thrown
 * otherwise. If `A` is nonsingular, `u / den` is the solution of `y A = b`
 * in lowest terms, with `den` monic. The modulus must be prime. An exception
 * is thrown if `den_method` is not one of
 * ::NMOD_POLY_MAT_LINSOLVE_RECONSTRUCTION and
 * ::NMOD_POLY_MAT_LINSOLVE_DETERMINANT.
 *
 * Algorithm, for `A` of size `n x n` with `n >= 1`, and `b` nonzero:
 *  - degree bounds: by Cramer's rule, the solution is `(b adj(A)) /
 *  det(A)`. The `j`-th entry of `b adj(A)` is the determinant of `A` with
 *  row `j` replaced by `b`, that is, `sum_k b_k C_{j,k}`, where the cofactor
 *  `C_{j,k}` has degree at most `|rdeg(A)| - rdeg_j(A)` and at most
 *  `|cdeg(A)| - cdeg_k(A)`. Hence
 *
 *      deg(det(A)) <= D = min(|rdeg(A)|, |cdeg(A)|),
 *      deg(b adj(A)) <= N = min(deg(b) + |rdeg(A)| - min(rdeg(A)),
 *                               max_k (deg(b_k) - cdeg_k(A)) + |cdeg(A)|),
 *
 *  and the solution in lowest terms has a denominator of degree at most `D`
 *  and numerators of degree at most `N`;
 *  - expansion point: if `A(0)` is singular, the system is solved for `A(x +
 *  a)` and `b(x + a)` instead, for some `a` such that `A(a)` is invertible,
 *  and the solution is shifted back. The point `a` is chosen at random among
 *  a few values; if none is suitable (this is the case for all of them if `A`
 *  is singular, and may also happen for small moduli), the solution is
 *  computed by ::nmod_poly_mat_linsolve_via_kernel;
 *  - with `den_method` being ::NMOD_POLY_MAT_LINSOLVE_RECONSTRUCTION, with
 *  `N' = max(N, D-1)` and `prec = N' + D + 1`:
 *     1. the power series solution `X = b A^{-1} mod x^prec` (see @ref
 *     SeriesSolve) is computed by ::nmod_poly_mat_solve_series;
 *     2. for a random linear combination `s` of the entries of `X`, the
 *     denominator `q` of `s` is found by rational reconstruction with
 *     degree bounds `N'` and `D`, by a half-gcd on the `2 D` coefficients of
 *     `s` of degree `N' - D + 1` to `N' + D` (see the code); `q` divides the
 *     denominator `Q` of the solution `U / Q` in lowest terms;
 *     3. certification: let `w = q X mod x^prec`. If `w` has degree at most
 *     `N'`, then `Q w = q U` (they agree modulo `x^prec`, and both have
 *     degree less than `prec`), so that `Q` divides `q`: then `q` is `Q` up
 *     to a constant, and `w / q` is the solution in lowest terms;
 *     4. generically, steps 2 and 3 succeed for the first linear combination;
 *     otherwise they are repeated with another one, and after 3 failures the
 *     denominator is computed as for ::NMOD_POLY_MAT_LINSOLVE_DETERMINANT,
 *     from the same `X`. The output is always correct; only the running time
 *     depends on the random choices;
 *  - with `den_method` being ::NMOD_POLY_MAT_LINSOLVE_DETERMINANT: `X` is
 *  computed at precision `N + 1`, the determinant of `A` by
 *  ::nmod_poly_mat_determinant, and `u = det(A) X mod x^(N+1)` is `b
 *  adj(A)`; then `u` and `det(A)` are divided by their gcd. This avoids the
 *  rational reconstruction, which needs a precision larger by about `D`.
 *
 * The random choices use a local state with a fixed seed, so that the
 * results and the running times are reproducible.
 *
 * Size of the integers (see @ref IntegerSizes): the conditions of
 * ::nmod_poly_mat_solve_series at precision `N' + D + 1`, of
 * ::nmod_poly_mat_determinant, and of ::nmod_poly_mat_linsolve_via_kernel
 * (in case it is called) are assumed.
 *
 * \todo sharper degree bounds: ::nmod_poly_mat_degree_det_bound applied to
 * `A` for `D`, and to `[A ; b]` for `N` (the numerators of Cramer's rule are
 * maximal minors of `[A ; b]`); these are at most the bounds above, and lower
 * the precision of the series. For ::nmod_poly_mat_linsolve_geometric, fewer
 * points than the length of the entries would then be possible, which
 * requires evaluating entries longer than the number of points (see the
 * \todo of ::nmod_poly_mat_det_geometric).
 */
int nmod_poly_mat_linsolve_via_series(nmod_poly_mat_t u,
                                      nmod_poly_t den,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t b,
                                      linsolve_den_t den_method);

/** Same as ::nmod_poly_mat_linsolve_via_series, with the power series
 * solution computed by `series` instead of ::nmod_poly_mat_solve_series: for
 * instance ::nmod_poly_mat_solve_series_basecase or
 * ::nmod_poly_mat_solve_series_divconquer, or a function calling
 * ::nmod_poly_mat_solve_series_dixon with a given order (nonpositive for the
 * default order), to compare these methods within the whole solver.
 * `series` must follow the specification of
 * ::nmod_poly_mat_solve_series; it is called with a square `A` such that
 * `A(0)` is invertible, a `B` with one row, and an `X` that aliases neither,
 * and its return value is not used. For tests and profiles. */
int _nmod_poly_mat_linsolve_via_series(nmod_poly_mat_t u,
                                       nmod_poly_t den,
                                       const nmod_poly_mat_t A,
                                       const nmod_poly_mat_t b,
                                       linsolve_den_t den_method,
                                       int (*series)(nmod_poly_mat_t X,
                                                     const nmod_poly_mat_t A,
                                                     const nmod_poly_mat_t B,
                                                     slong prec));

/** Same as ::nmod_poly_mat_linsolve_via_series, with the power series
 * solution computed by ::nmod_poly_mat_solve_series_high_order_lifting
 * instead of Dixon's lifting. */
int nmod_poly_mat_linsolve_via_high_order_lifting(nmod_poly_mat_t u,
                                                  nmod_poly_t den,
                                                  const nmod_poly_mat_t A,
                                                  const nmod_poly_mat_t b,
                                                  linsolve_den_t den_method);

/** Computes `u` and `den` such that `u A = den b` (see @ref PolySolve), for a
 * square matrix `A`, by evaluation and interpolation. Same specification as
 * ::nmod_poly_mat_linsolve_via_series (there is no random choice here).
 *
 * Algorithm, for `A` of size `n x n` with `n >= 1`, and `b` nonzero: with the
 * degree bounds `N` and `D` of ::nmod_poly_mat_linsolve_via_series, the
 * determinant of `A` and the numerators `b adj(A)` of Cramer's rule have
 * degree less than `L = max(N, D) + 1`. They are evaluated at `L` points in
 * geometric progression, and interpolated:
 *  - at each point `a`, `A(a)` and `b(a)` are obtained by multipoint
 *  evaluation (for `A`, by chunks of points, to limit the memory); then
 *  `det(A(a))` and `b(a) adj(A(a)) = det(A(a)) b(a) A(a)^{-1}` are obtained
 *  from an LU decomposition of `A(a)`;
 *  - if `A(a)` is singular, `b(a) adj(A(a))` is zero if `A(a)` has rank less
 *  than `n - 1`, and otherwise it is computed from vectors `v` and `w` such
 *  that `A(a) v = 0` and `w A(a) = 0`: then `adj(A(a)) = c v w` for some
 *  constant `c`, found from one cofactor;
 *  - the interpolated `b adj(A)` and `det(A)` are divided by their gcd.
 *
 * If the interpolated determinant is zero (`A` is singular), or if the
 * modulus does not allow `L` points in geometric progression (it must be a
 * prime at least `10 L`, see `NMOD_POLY_CAN_USE_GEOMETRIC`), the solution is
 * computed by ::nmod_poly_mat_linsolve_via_kernel.
 *
 * Cost: for `A` of degree `d` (and `b` of degree at most `d`), `L` is about
 * `n d`, and the `L` LU decompositions cost `O(n^3 L) = O(n^4 d)`, which is
 * the dominant part except for small `n`; the evaluations cost `O~(n^2 L)`
 * and the interpolations `O~(n L)`. Memory: about `(2 n + 1) L` words for
 * the values at the points, and at most `max(n^2 (d + 1), 2^22)` words for
 * the evaluations of `A` at a chunk of points.
 */
int nmod_poly_mat_linsolve_geometric(nmod_poly_mat_t u,
                                     nmod_poly_t den,
                                     const nmod_poly_mat_t A,
                                     const nmod_poly_mat_t b);

/** Same as ::nmod_poly_mat_linsolve_geometric, with `chunk` points per chunk
 * for the evaluation of `A` (increased to `deg(A) + 1` if it is smaller, and
 * reduced to the number of points if it is larger; for `chunk <= 0`, the
 * default choice). For tests and profiles. */
int _nmod_poly_mat_linsolve_geometric(nmod_poly_mat_t u,
                                      nmod_poly_t den,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t b,
                                      slong chunk);

//@} // doxygen group: Solution over the polynomials

#ifdef __cplusplus
}
#endif

#endif  /* NMOD_POLY_MAT_LINSOLVE_H */
