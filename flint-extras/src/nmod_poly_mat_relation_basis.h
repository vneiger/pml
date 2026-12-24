/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_RELATION_BASIS_H
#define NMOD_POLY_MAT_RELATION_BASIS_H

#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include "nmod_poly_mat_forms.h" // for poly_mat_form_t

#ifdef __cplusplus
extern "C" {
#endif

/** \file nmod_poly_mat_relation_basis.h
 * Relation bases.
 * ---------------
 * Given an `m x D` matrix `V` with rows `V_0, ..., V_{m-1}` and a `D x D`
 * matrix `M`, the vectors `p` of `m` polynomials such that
 * `V_0 p_0(M) + ... + V_{m-1} p_{m-1}(M) = 0` form a module of rank `m`,
 * the module of relations of `V` with respect to `M`. Its bases are the
 * kernel bases of the Krylov matrix of `V` and `M` (see @ref KrylovMatrices).
 *
 * Approximant, M-Pade and interpolant bases are relation bases with respect
 * to Jordan matrices (nilpotent blocks for approximants, a diagonal matrix
 * for interpolants): see ::nmod_poly_mat_approximant_basis_krylov and
 * ::nmod_poly_mat_mpade_basis_krylov in nmod_poly_mat_approximant.h, and
 * ::nmod_poly_mat_interpolant_basis_krylov in nmod_poly_mat_interpolant.h.
 * Relations modulo polynomials, `p F[:, b] = 0 mod f_b` for each column `b`
 * of a polynomial matrix `F`, are relation bases with respect to the block
 * diagonal matrix of the companion matrices of the `f_b`: see
 * ::nmod_poly_mat_krylov_kernel_basis_diag_companion, and the congruence
 * bases below (::nmod_poly_mat_congruence_basis). Simultaneous Hermite-Pade
 * approximation, with degree bounds, is solved by the congruence denominator
 * bases below.
 */

/** @name Relation bases via Krylov matrices
 */
//@{

/** Sets `P` to the basis in `shift`-Popov form (row-wise, with ROW_LOWER
 * pivots, see @ref MatrixForms), which is unique, of the module of vectors
 * `p` of `m` polynomials such that `V_0 p_0(M) + ... + V_{m-1} p_{m-1}(M) =
 * 0`, where `V` is `m x D` and `M` is `D x D` (see @ref KrylovMatrices).
 * The output `P` must be initialized with dimensions `m x m`. Returns 1, or
 * 0 if the degree bounds `degrees` are found not to be valid (`P` is then
 * undefined). The other arguments and the conditions on them are as in
 * ::nmod_mat_krylov_kernel, which gives the same basis in compact form.
 */
int nmod_poly_mat_krylov_kernel_basis(nmod_poly_mat_t P,
                                      const nmod_mat_t V,
                                      const nmod_mat_t M,
                                      const slong * shift,
                                      const slong * degrees);

/** Same as ::nmod_poly_mat_krylov_kernel_basis, for a Jordan matrix `M`
 * given by `eig`, `sizes` and `nblocks` (as in
 * ::nmod_mat_krylov_kernel_jordan). */
int nmod_poly_mat_krylov_kernel_basis_jordan(nmod_poly_mat_t P,
                                             const nmod_mat_t V,
                                             nn_srcptr eig,
                                             const slong * sizes,
                                             slong nblocks,
                                             const slong * shift,
                                             const slong * degrees);

/** Same as ::nmod_poly_mat_krylov_kernel_basis, for a mosaic companion
 * matrix `M` given by `Mtop`, `sizes`, `nchains` and `perm` (as in
 * ::nmod_mat_krylov_kernel_mosaic_companion). */
int nmod_poly_mat_krylov_kernel_basis_mosaic_companion(nmod_poly_mat_t P,
                                                       const nmod_mat_t V,
                                                       const nmod_mat_t Mtop,
                                                       const slong * sizes,
                                                       slong nchains,
                                                       const slong * perm,
                                                       const slong * shift,
                                                       const slong * degrees);

/** Same as ::nmod_poly_mat_krylov_kernel_basis, for the block diagonal
 * matrix `M` of the companion matrices of monic polynomials `f_0, ...,
 * f_{nblocks-1}`, given by `top`, `sizes` and `nblocks` (as in
 * ::nmod_mat_krylov_kernel_diag_companion). With `F` the `m x nblocks`
 * polynomial matrix whose entry `(i, b)` has the coefficients of the block
 * `b` of row `i` of `V` (see @ref KrylovMatrices), `P` is the basis of the
 * module of vectors `p` such that `p F[:, b] = 0 mod f_b` for all `b`. */
int nmod_poly_mat_krylov_kernel_basis_diag_companion(nmod_poly_mat_t P,
                                                     const nmod_mat_t V,
                                                     nn_srcptr top,
                                                     const slong * sizes,
                                                     slong nblocks,
                                                     const slong * shift,
                                                     const slong * degrees);

//@} // doxygen group: Relation bases via Krylov matrices


/** @name Congruence bases
 *
 * Given an `m x n` matrix `F` and nonzero polynomials `moduli[0], ...,
 * moduli[n-1]`, the vectors `p` of `m` polynomials which satisfy the
 * congruences `p F[:,j] = 0 mod moduli[j]` for all `j` form a module of rank
 * `m`; its bases are called congruence bases here. These are the relation
 * bases of the rows of `F` modulo `diag(moduli)`, that is, with respect to
 * the block diagonal matrix of the companion matrices of the moduli. With
 * `moduli[j] = x^(d_j)` they are approximant bases, with `moduli[j] = (x -
 * a_j)^(d_j)` M-Pade bases. A constant modulus gives no condition. The
 * entries of `F` need not be reduced modulo the moduli.
 */
//@{

/** Computes a `shift`-ordered weak Popov basis `P` of this module, or the
 * `shift`-Popov one if `form` is `POPOV`; with `form` among `NONE`,
 * `REDUCED`, `WEAK_POPOV`, `ORD_WEAK_POPOV`, the basis is `shift`-ordered
 * weak Popov, which implies these forms. Rows, ROW_LOWER pivots.
 *
 * Algorithm (nmod_poly_mat_extra/congruence_basis.c), with `d_j` the degree
 * of `moduli[j]` and `D` their sum:
 * - `m = 1`: gcds; all moduli of the form `c x^d`:
 *   ::nmod_poly_mat_approximant_basis;
 * - otherwise a divide and conquer on the columns [Neiger, ISSAC 2016,
 *   Algorithm 3]: basis `P1` for the first columns, residual `P1 F mod
 *   moduli` on the other columns, basis `P2` for this residual and the shift
 *   `rdeg(P1)`, product `P2 P1`. The columns are taken by increasing degree
 *   of the modulus, except for moduli forming a divisibility chain: with a
 *   shift of amplitude at least the degree of the moduli concerned
 *   (Hermite type), by decreasing degree; and if `n > m`, the `m` largest
 *   moduli first: if the pivot degrees of their basis add up to the sum of
 *   their degrees, which holds for generic `F`, this is the basis for all
 *   the columns;
 * - a node with `n < m` columns, moduli of total degree `D` and `m_z`
 *   nonzero rows of `F`, the shift having amplitude `a` on these rows, is
 *   solved by ::nmod_poly_mat_congruence_basis_krylov if `D <= c m_z`, with
 *   `c = 32` if `a >= D` (Hermite type), `c = 10` if `2 D <= a m_z < m_z D`
 *   (spread shift, such as `(0, 1, ..., m-1)` for large `m`) and the
 *   modulus has at most 52 bits with AVX-512 IFMA, 32 bits otherwise (the
 *   sizes where FLINT's `nmod_mat_mul` has its fast kernel), `c = 6`
 *   otherwise;
 * - a node with one column is solved through an approximant basis of
 *   `[F; f]` (`(m+1) x 1`) at order `d + e` for the shift `(shift,
 *   min(shift))`, the shift being first replaced by an equivalent one for
 *   the pivot degree bound `d`; `e` is the largest pivot degree expected for
 *   generic `F`, plus one: `e = ceil(d / m) + 1` for the uniform shift. The
 *   rows of this basis which are proved to be relations by their degrees
 *   are kept; for generic `F` these are all the rows needed, otherwise the
 *   missing ones are obtained from a kernel basis of the residual of the
 *   other rows (::nmod_poly_mat_kernel).
 * For `POPOV`, the basis is normalized as in
 * ::nmod_poly_mat_approximant_basis.
 *
 * \param[out] P basis, initialized with dimensions `m x m`
 * \param[out] rdeg the `shift`-row degree of `P` (length `m`), or `NULL`; it may alias `shift`
 * \param[in] F input polynomial matrix, `m x n`
 * \param[in] moduli `n` nonzero polynomials (an exception is thrown if one is zero)
 * \param[in] shift input shift (length `m`), or `NULL` for the zero shift
 * \param[in] form required form for the output basis (see #poly_mat_form_t), at most `POPOV`
 *
 * The modulus of the coefficients must be prime. Size of the integers: the
 * shift is replaced internally by an equivalent one with entries in `[0,
 * (m-1)(D+1)]`; it is assumed that `(m + 1)(D + 1) <= WORD_MAX / 8` and,
 * if `rdeg` is not `NULL`, that `max(shift) + D <= WORD_MAX`.
 */
void nmod_poly_mat_congruence_basis(nmod_poly_mat_t P,
                                    slong * rdeg,
                                    const nmod_poly_mat_t F,
                                    const nmod_poly_struct * moduli,
                                    const slong * shift,
                                    poly_mat_form_t form);

/** The `shift`-Popov basis of the same module by linear algebra: kernel of
 * the Krylov matrix of the coefficient vectors of `F mod moduli` (`m x D`)
 * with respect to the block diagonal matrix of the companion matrices of the
 * moduli (see ::nmod_poly_mat_krylov_kernel_basis). About `D^2 (D + m)`
 * operations. */
void nmod_poly_mat_congruence_basis_krylov(nmod_poly_mat_t P,
                                           const nmod_poly_mat_t F,
                                           const nmod_poly_struct * moduli,
                                           const slong * shift);

//@} // doxygen group: Congruence bases


/** @name Congruence denominator bases (simultaneous Hermite-Pade approximation)
 *
 * References:
 * - [RS21] J. Rosenkilde, A. Storjohann. Algorithms for simultaneous
 *   Hermite-Pade approximations. J. Symbolic Comput. 102 (2021) 279-303.
 * - [KN26] S. Khichane, V. Neiger. Preprint arXiv:2603.02425 (Section 4.3 and
 *   the appendix "Revisiting fast simultaneous M-Pade approximation").
 *
 * Problem. Given an `m x n` matrix `F`, nonzero polynomials `moduli[0], ...,
 * moduli[n-1]` (one per column of `F`; we write `f_j = moduli[j]` and `d_j =
 * deg(f_j)`), and degree bounds `dden[0], ..., dden[m-1]` with `dden[i] >= 1`
 * (denominators) and `dnum[0], ..., dnum[n-1]` with `0 <= dnum[j] <= d_j`
 * (numerators), a solution is a vector `p` of `m` polynomials (the
 * denominators) such that `deg(p_i) < dden[i]` for all `i` and `deg(q_j) <
 * dnum[j]` for all `j`, where `q_j = (p F[:,j]) rem f_j` (the numerators,
 * forming the vector `q` of length `n`). This is simultaneous Hermite-Pade
 * approximation: the case `m = 1` is simultaneous Pade approximation (one
 * denominator, `n` numerators), the case `n = 1` is Hermite-Pade
 * approximation, and the classical setting has `f_j = x^{d_j}`.
 *
 * Link with congruence bases. The row vector `[q | p]`, of length `n + m`, is
 * called the completion of `p` (numerators first). The vectors `[q | p]` such
 * that `q_j = p F[:,j] mod f_j` for all `j`, without degree condition, form
 * the module of congruences of the `(n+m) x n` matrix `[I_n; -F]` modulo the
 * moduli (see the group above). With the shift `-(dnum | dden) = (-dnum[0],
 * ..., -dnum[n-1], -dden[0], ..., -dden[m-1])`, a vector of this module has
 * negative `-(dnum | dden)`-degree if and only if it is the completion of a
 * solution. So the rows of negative `-(dnum | dden)`-degree of a `-(dnum |
 * dden)`-ordered weak Popov congruence basis of `[I_n; -F]` are completions,
 * and their denominator parts (last `m` entries) form a congruence
 * denominator basis, defined as follows.
 *
 * Congruence denominator basis (or solution basis). A matrix `P` with `ell`
 * rows and `m` columns, `0 <= ell <= n + m`, such that, with `Q` the `ell x
 * n` matrix of the numerators of the rows of `P` (so that the rows of the
 * `ell x (n+m)` matrix `[Q | P]` are the completions of the rows of `P`):
 *   - each row of `P` is a nonzero solution;
 *   - the completion of any solution is a combination of the rows of `[Q |
 *   P]` with polynomial coefficients;
 *   - `[Q | P]` is in `-(dnum | dden)`-ordered weak Popov form (row-wise,
 *   ROW_LOWER pivots, see nmod_poly_mat_forms.h): the pivot of a row is its
 *   rightmost entry reaching the `-(dnum | dden)`-degree of the row, and
 *   pivot indices are increasing. In particular `[Q | P]` is `-(dnum |
 *   dden)`-row reduced.
 * As a consequence, writing `delta_k < 0` for the `-(dnum | dden)`-degree of
 * the row `k` of `[Q | P]`, the solutions are exactly the combinations
 * `sum_k a_k P[k,:]` with `deg(a_k) < -delta_k`, and they form a vector
 * space of dimension `-(delta_0 + ... + delta_{ell-1})`. The number `ell`,
 * the degrees `delta_k` and the pivot indices of `[Q | P]` depend only on the
 * input, not on the basis. The numerators `Q` are not computed (their total
 * size may exceed the cost of computing `P`), see
 * ::nmod_poly_mat_congruence_numerators.
 *
 * Notation, also in the code: `F` is `m x n`, `f_j = moduli[j]` has degree
 * `d_j`, `sigma = d_0 + ... + d_{n-1}`; denominators `p` and `P`, numerators
 * `q` and `Q`, bounds `dden` and `dnum`; `i` indexes the rows of `F`
 * (denominators), `j` its columns (moduli, numerators).
 *
 * Common parameters (row-wise; see ::nmod_poly_mat_congruence_denom_basis for
 * the column-wise version).
 * \param[out] P matrix with `m` columns, initialized with at least `n + m`
 * rows; on output its first `ell` rows form the congruence denominator basis
 * (the other rows may contain anything)
 * \param[out] rdeg array of length at least `n + m`, or `NULL`; on output
 * `rdeg[k] = delta_k` for `0 <= k < ell`
 * \param[out] pivind array of length at least `n + m`, or `NULL`; on output
 * `pivind[k]` is the `-(dnum | dden)`-pivot index of row `k` of `[Q | P]`,
 * in `0, ..., n+m-1` (below `n`: a numerator; from `n` on: the denominator
 * `pivind[k] - n`), for `0 <= k < ell`
 * \param[in] F the `m x n` input matrix (entries need not be reduced modulo
 * the moduli)
 * \param[in] moduli array of the `n` moduli, all nonzero
 * \param[in] dden the denominator bounds, length `m`, all positive
 * \param[in] dnum the numerator bounds, length `n`, with `0 <= dnum[j] <=
 * deg(moduli[j])`
 * \return `ell`
 *
 * An exception is thrown if the dimensions or the bounds are invalid. The
 * modulus of the coefficients must be prime.
 *
 * Clamp of the denominator bounds. Let `g = max(dnum)` (`g = 0` if `n = 0`).
 * The cost grows with `max(dden)`, but bounds far beyond `sigma + g` can be
 * reduced without changing the solution basis, except for its degrees: the
 * functions below (except the checker) first sort the bounds, `d(1) >= ... >=
 * d(m)`, set `d(m+1) = 0`, and for `k = m, m-1, ..., 1`, if `d(k) > sigma + 1
 * + max(g, d(k+1))` (current values), decrease the `k` largest bounds by the
 * difference. A congruence denominator basis for the reduced bounds `dden -
 * red` is one for `dden`, with the same `ell`, `P` and `pivind`, and with
 * `red[i]` subtracted from `rdeg[k]` for the rows `k` whose pivot is the
 * denominator `i = pivind[k] - n` (proof in
 * nmod_poly_mat_extra/congruence_denom_basis.c); the functions solve the
 * reduced problem and apply this correction to `rdeg`. The reduced bounds are
 * at most `g + m (sigma + 1)`; bounds at most `sigma + 1 + g` are not
 * changed.
 *
 * Size of the integers (see @ref IntegerSizes): the bounds `dden[i]` can be
 * any positive `slong` (the output degrees are at least `-max(dden)`). After
 * the clamp, orders, shifts and degrees in the computations are bounded in
 * terms of `n`, `m`, `sigma` and `max(dnum) <= sigma`; it is assumed that
 * `(n + 2m + 2)^2 (sigma + 1) <= WORD_MAX / 8`.
 */
//@{

/** Congruence denominator basis with orientation `orient`, by one of the
 * methods below.
 * - ROW_LOWER: as the methods below (`F` is `m x n`, `P` has `m` columns and
 *   at least `n + m` rows, the solutions are rows).
 * - COL_UPPER: the column-wise version, as in [KN26]. `F` is `n x m`, with one
 *   modulus per row (`moduli` and `dnum` have length `n`, `dden` has length
 *   `m`); the solutions are the columns `p` of `m` polynomials such that
 *   `deg(p_i) < dden[i]` and `deg(q_j) < dnum[j]`, where `q_j = (F[j,:] p) rem
 *   f_j`. `P` has `m` rows and at least `n + m` columns; on output, its first
 *   `ell` columns form the solution basis: with `Q` the `n x ell` matrix of
 *   their numerators, `[Q; P]` is `-(dnum | dden)`-ordered weak Popov with
 *   COL_UPPER pivots (bottommost entry of largest shifted degree in a column,
 *   see #orientation_t), `rdeg` is its shifted column degree and `pivind` its
 *   pivot index. This is the transpose of the ROW_LOWER statement: the output
 *   is the transpose of the ROW_LOWER output for the transpose of `F` (the
 *   first `ell` rows of this output, transposed), with the same `ell`, `rdeg`
 *   and `pivind`.
 * An exception is thrown for the other orientations.
 *
 * Method, for `F` of size `m x n` in the ROW_LOWER setting: the direct method
 * if `n <= m`; otherwise the dual method if all moduli are of the form `c
 * x^d`, and the intersection method if not. This rule is provisional (from
 * timings on one machine; see _nmod_poly_mat_congruence_denom_basis_choice in
 * nmod_poly_mat_extra/impl.h). */
slong nmod_poly_mat_congruence_denom_basis(nmod_poly_mat_t P,
                                           slong * rdeg,
                                           slong * pivind,
                                           const nmod_poly_mat_t F,
                                           const nmod_poly_struct * moduli,
                                           const slong * dden,
                                           const slong * dnum,
                                           orientation_t orient);

/** Congruence denominator basis via a single congruence basis: the
 * denominator parts of the rows of negative degree of a `-(dnum |
 * dden)`-ordered weak Popov basis of the module of congruences of `[I_n;
 * -F]` modulo the moduli, computed by ::nmod_poly_mat_congruence_basis
 * (dimension `n + m`), as explained above.
 * [RS21, Sec. 2.5.2] and [KN26, Algo. BaseCaseSMPade] compute this module
 * through an approximant basis, with quotients.
 *
 * Efficient when `n` is at most about `m`; for `n` much larger than `m`,
 * see the other methods. */
slong nmod_poly_mat_congruence_denom_basis_direct(nmod_poly_mat_t P,
                                                  slong * rdeg,
                                                  slong * pivind,
                                                  const nmod_poly_mat_t F,
                                                  const nmod_poly_struct * moduli,
                                                  const slong * dden,
                                                  const slong * dnum);

/** Congruence denominator basis by divide and conquer on the columns of `F`
 * ([RS21, Algo. 3], [KN26, Algo. HomogeneousSMPade]): the columns are split
 * into two halves, the two solution bases `(P1, rdeg1)`, `(P2, rdeg2)` are
 * computed recursively, and the solution basis is deduced from the rows of
 * negative degree of a `(rdeg1, rdeg2)`-ordered weak Popov approximant basis
 * of `[[P1], [-P2]]` at orders `dden`: such a row `[w1 | w2]` gives the
 * solution `w1 P1 = w2 P2`. When `n <= m`, this calls
 * ::nmod_poly_mat_congruence_denom_basis_direct.
 *
 * Note: in both references the intersection step uses the matrix `[[-P1,
 * 0], [0, -P2], [I_m, I_m]]`, whose kernel vectors are `[w1 | w2 | p]`; see
 * `variant` below. */
slong nmod_poly_mat_congruence_denom_basis_intersection(nmod_poly_mat_t P,
                                                        slong * rdeg,
                                                        slong * pivind,
                                                        const nmod_poly_mat_t F,
                                                        const nmod_poly_struct * moduli,
                                                        const slong * dden,
                                                        const slong * dnum);

/** Same as ::nmod_poly_mat_congruence_denom_basis_intersection, where the
 * direct method is used for `n <= max(1, base_n)` if `base_n` is positive
 * (and for `n <= max(1, m)` otherwise), and where `variant = 1` selects the
 * intersection step of the references (approximant basis of `[[-P1, 0], [0,
 * -P2], [I_m, I_m]]` at orders `(dden, dden)` with shift `(rdeg1, rdeg2,
 * -dden)`) instead of the default one (`variant = 0`). For tests and
 * profiles. */
slong _nmod_poly_mat_congruence_denom_basis_intersection(nmod_poly_mat_t P,
                                                         slong * rdeg,
                                                         slong * pivind,
                                                         const nmod_poly_mat_t F,
                                                         const nmod_poly_struct * moduli,
                                                         const slong * dden,
                                                         const slong * dnum,
                                                         slong base_n,
                                                         int variant);

/** Congruence denominator basis via duality ([RS21, Algo. 2]). The solution
 * basis is the negative part of an approximant basis `X` of the `(2n+m) x n`
 * matrix `[[I_n], [-F], [diag(f_j)]]` (of `[[I_n], [-F]]` if all moduli are
 * of the form `c x^d`) at order `D`, and `X = x^D B^{-T}`, where `B` is an
 * approximant basis at order `D` of a matrix with `m` columns only (the dual
 * problem); the solution basis `P` is read off the `m` columns of `x^D
 * B^{-T}` which correspond to the denominators, at the rows of `B` of
 * shifted degree larger than `D`.
 *
 * With `tau = max(dden)`, `D = tau + max(deg(f_j))` in general, and `D =
 * max(deg(f_j))` if all moduli are of the form `c x^d` (then column `j` of
 * `F` is multiplied by `x^{D - deg(f_j)}`). In general, `B = B2 B1` where
 * `B1` is made of `n` approximant bases of dimension `2 x 2` (one per
 * modulus) and `B2` is a Popov approximant basis of an `(2n+m) x m` matrix
 * (`(n+m) x m` for moduli `c x^d`). The needed entries of `x^D B2^{-1}` are
 * found by one power series solution at precision `D + 1` (expansion at
 * infinity, after partial linearization of the columns of `B2` of positive
 * degree), with `m` right-hand sides and a matrix of dimension less than
 * twice the number of these columns, of degree about their average degree.
 *
 * Efficient when `n` is larger than `m`. See
 * nmod_poly_mat_extra/congruence_denom_basis_dual.c for details. */
slong nmod_poly_mat_congruence_denom_basis_dual(nmod_poly_mat_t P,
                                                slong * rdeg,
                                                slong * pivind,
                                                const nmod_poly_mat_t F,
                                                const nmod_poly_struct * moduli,
                                                const slong * dden,
                                                const slong * dnum);

/** Same as ::nmod_poly_mat_congruence_denom_basis_dual, with variants
 * selected by the bits of `flags`: if `flags & 1`, the general algorithm
 * (with the quotients) is used even if all moduli are of the form `c x^d`;
 * if `flags & 2`, the Popov basis `B2` is computed by a single call to
 * ::nmod_poly_mat_approximant_basis, without the expansion of the rows of
 * small shift (see the code); otherwise, if `flags & 4`, these rows are
 * expanded whenever possible, without the cost-based rule. If `timings` is
 * not `NULL`, it is an array of length 4 which receives the wall-clock times
 * in microseconds of the steps: `2 x 2` bases, residual, Popov basis `B2`,
 * and the rest (partial linearization, series solution, extraction). For
 * tests and profiles. */
slong _nmod_poly_mat_congruence_denom_basis_dual(nmod_poly_mat_t P,
                                                 slong * rdeg,
                                                 slong * pivind,
                                                 const nmod_poly_mat_t F,
                                                 const nmod_poly_struct * moduli,
                                                 const slong * dden,
                                                 const slong * dnum,
                                                 int flags,
                                                 slong * timings);

/** Checks the input of the row-wise functions above (dimensions of `P`,
 * bounds, nonzero moduli over the field of `F`), and throws an exception
 * mentioning `fname` if it is invalid. */
void _nmod_poly_mat_congruence_denom_basis_check(const char * fname,
                                                 const nmod_poly_mat_t P,
                                                 const nmod_poly_mat_t F,
                                                 const nmod_poly_struct * moduli,
                                                 const slong * dden,
                                                 const slong * dnum);

/** Sets `Q` to the numerators of the rows of `P`: `Q[k,j] = (P[k,:]
 * F[:,j]) rem moduli[j]`. Here `P` has exactly `ell` rows (use a window),
 * and `Q` is initialized with dimensions `ell x n` and must not alias `P` or
 * `F`. */
void nmod_poly_mat_congruence_numerators(nmod_poly_mat_t Q,
                                         const nmod_poly_mat_t P,
                                         const nmod_poly_mat_t F,
                                         const nmod_poly_struct * moduli);

/** Tests whether `P` (with exactly `ell` rows: use a window), `rdeg` and
 * `pivind` form a congruence denominator basis (row-wise) for the bounds
 * `dden` as given (they are not clamped), with its degrees and pivot indices
 * (`rdeg` or `pivind` may be `NULL`: then it is not compared). For tests,
 * like ::nmod_poly_mat_is_kernel. The input `F`, `moduli`, `dden`, `dnum` is
 * assumed valid. Deterministic and not optimized: the numerators are
 * computed, `[Q | P]` must be `-(dnum | dden)`-ordered weak Popov with
 * negative degrees (its rows are then completions of solutions, and generate
 * a space of solutions of dimension minus the sum of these degrees), and this
 * dimension must be that of the solution space, which is computed as in
 * ::_nmod_poly_mat_is_congruence_denom_basis with `method = 0`.
 *
 * Size of the integers: besides the condition above, the shifted degrees of
 * `[Q | P]` are computed as in @ref RowAndColumnDegrees, with the condition
 * `max(dden) + deg(P) + sigma < WORD_MAX`. */
int nmod_poly_mat_is_congruence_denom_basis(const nmod_poly_mat_t P,
                                            const slong * rdeg,
                                            const slong * pivind,
                                            const nmod_poly_mat_t F,
                                            const nmod_poly_struct * moduli,
                                            const slong * dden,
                                            const slong * dnum);

/** Same as ::nmod_poly_mat_is_congruence_denom_basis, where the dimension of
 * the solution space is computed:
 * - if `method = 1`, as the left nullity of the constant matrix of the linear
 *   conditions on the coefficients of `p`, which has `dden[0] + ... +
 *   dden[m-1]` rows and `(d_0 - dnum[0]) + ... + (d_{n-1} - dnum[n-1])`
 *   columns (only for bounds of small sum);
 * - if `method = 2`, as minus the sum of the shifted degrees of the rows of
 *   negative `-(dnum | dden)`-degree of the basis given by
 *   ::nmod_poly_mat_congruence_basis for `[I_n; -F]` (the computation of
 *   ::nmod_poly_mat_congruence_denom_basis_direct, without the clamp);
 * - if `method = 0`, by the second way if `n <= 4 m` or if the constant
 *   matrix would have more than `2^22` entries, counting at least one column
 *   (huge bounds never build it), and by the first way otherwise. */
int _nmod_poly_mat_is_congruence_denom_basis(const nmod_poly_mat_t P,
                                             const slong * rdeg,
                                             const slong * pivind,
                                             const nmod_poly_mat_t F,
                                             const nmod_poly_struct * moduli,
                                             const slong * dden,
                                             const slong * dnum,
                                             int method);

//@} // doxygen group: Congruence denominator bases

#ifdef __cplusplus
}
#endif

#endif
