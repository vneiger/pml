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
 * bases below (::nmod_poly_mat_congruence_basis).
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
 * (m-1)(D+1)]`; it is assumed that `max(shift) - min(shift) <= WORD_MAX`, that
 * `(m + 1)(D + 1) <= WORD_MAX / 8` and, if `rdeg` is not `NULL`, that
 * `max(shift) + D <= WORD_MAX`.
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
 * operations. Same assumptions on the size of the integers. */
void nmod_poly_mat_congruence_basis_krylov(nmod_poly_mat_t P,
                                           const nmod_poly_mat_t F,
                                           const nmod_poly_struct * moduli,
                                           const slong * shift);

//@} // doxygen group: Congruence bases

#ifdef __cplusplus
}
#endif

#endif
