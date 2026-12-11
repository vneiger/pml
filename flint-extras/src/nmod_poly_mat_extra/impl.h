/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_EXTRA_IMPL_H
#define NMOD_POLY_MAT_EXTRA_IMPL_H

#include <flint/nmod_types.h>
#include <flint/nmod_poly.h>  /* for geometric_progression_t */

#include "pml.h"               /* for PML_HAVE_MACHINE_VECTORS */
#include "nmod_mat_poly.h"     /* for nmod_mat_poly_t */

/* Two families of thresholds for nmod_poly_mat_multiply and
   nmod_poly_mat_mulmid (mul.c, mulmid.c): whether nmod_mat_mul has FLINT's
   AVX512-IFMA kernel, which mirrors NMOD_MAT_HAVE_MUL_U52 in FLINT's
   src/nmod_mat/impl.h (PML is assumed to be compiled for the same ISA as
   FLINT). They were measured on machines with that kernel (Zen 4, Ice Lake)
   and without it (Apple M4): the cost of nmod_mat_mul -- what the
   Vandermonde routines and sd_fft_matmul spend their time in -- relative to
   the fft_small transforms differs by up to 2x between them. */
#if defined(__AVX512F__) && defined(__AVX512DQ__) && defined(__AVX512IFMA__)
# define PML_NMOD_MAT_MUL_IFMA 1
#else
# define PML_NMOD_MAT_MUL_IFMA 0
#endif

/* With several transforms, the moduli up to this size form a class of their
   own, for which nmod_mat_mul is fastest: up to 40 bits with the IFMA
   kernel, up to 32 bits otherwise (on the M4, a 40-bit prime is closer to a
   50-bit one) */
#if PML_NMOD_MAT_MUL_IFMA
# define PML_NMOD_MAT_MUL_SMALL_BITS 40
#else
# define PML_NMOD_MAT_MUL_SMALL_BITS 32
#endif

/* Middle products with a short left operand and few columns go to products
   of coefficient matrices (_nmod_poly_mat_mulmid_coeffs, mulmid.c), for
   pmat1 of size at least k x k, k >= 2, and pmat2 with n columns, when
   - (len1 n)^2 <= NMOD_POLY_MAT_MULMID_COEFFS_K k, for a modulus of at most
     NMOD_POLY_MAT_MULMID_COEFFS_BITS bits;
   - (len1 n)^2 <= NMOD_POLY_MAT_MULMID_COEFFS_K_LARGE k and
     len1 n <= NMOD_POLY_MAT_MULMID_COEFFS_MAX_LARGE, for larger moduli, where
     nmod_mat_mul has no SIMD kernel in FLINT and the products of constant
     matrices lose sooner against the FFT routines. */
#ifndef NMOD_POLY_MAT_MULMID_COEFFS_K
# define NMOD_POLY_MAT_MULMID_COEFFS_K 64
#endif

#ifndef NMOD_POLY_MAT_MULMID_COEFFS_BITS
# define NMOD_POLY_MAT_MULMID_COEFFS_BITS 52
#endif

#ifndef NMOD_POLY_MAT_MULMID_COEFFS_K_LARGE
# define NMOD_POLY_MAT_MULMID_COEFFS_K_LARGE 16
#endif

#ifndef NMOD_POLY_MAT_MULMID_COEFFS_MAX_LARGE
# define NMOD_POLY_MAT_MULMID_COEFFS_MAX_LARGE 32
#endif

/* Hermite form helpers */
void _atomic_solve_pivot_collision_uechelon_rowwise(nmod_poly_mat_t mat, nmod_poly_mat_t other,
                                                    slong pi1, slong pi2, slong j);
void _pivot_collision_xgcd_uref(nmod_poly_mat_t mat, nmod_poly_mat_t other,
                                                      slong pi, slong ii, slong j,
                                                      nmod_poly_t g, nmod_poly_t u, nmod_poly_t v,
                                                      nmod_poly_t pivg, nmod_poly_t nonzg);
void _reduce_against_pivot_uref(nmod_poly_mat_t mat, nmod_poly_mat_t other,
                                            slong i, slong j, slong ii,
                                            nmod_poly_t u, nmod_poly_t v);
ulong _normalize_pivot_uref(nmod_poly_mat_t mat, nmod_poly_mat_t other, slong i, slong j);
void _normalize_uref(nmod_poly_mat_t mat, nmod_poly_mat_t other, slong * pivind, slong rk);

/* weak Popov form helpers */
void _atomic_solve_pivot_collision_rowwise(nmod_poly_mat_t mat, nmod_poly_mat_t other,
                                           slong pi1, slong pi2, slong j);
void _reduce_against_pivot_general_rowwise(nmod_poly_mat_t mat, nmod_poly_mat_t other,
                                   slong i, slong j, slong ii,
                                   nmod_poly_t u, nmod_poly_t v);
ulong _normalize_pivot_general_rowwise(nmod_poly_mat_t mat, nmod_poly_mat_t other, slong i, slong j);

/* comparator for qsort on slong's, increasing order */
static inline int _slong_comparator(const void * a, const void * b)
{
    const slong x = *(const slong *) a;
    const slong y = *(const slong *) b;
    return (x > y) - (x < y);
}

/* Views (nmod_poly_mat_utils.c): a view of a polynomial matrix pmat is a
 * polynomial matrix whose entries are shallow copies of (parts of) entries
 * of pmat. No coefficient is copied: pmat must be left unchanged while the
 * view is in use, and the view must be cleared by _nmod_poly_mat_view_clear
 * (not by nmod_poly_mat_clear). */

/* view = the submatrix of pmat with rows ridx[0..nr) and columns cidx[0..nc)
 * (ridx, resp. cidx, NULL: the first nr rows, resp. nc columns, in order) */
void _nmod_poly_mat_view_init_submatrix(nmod_poly_mat_t view, const nmod_poly_mat_t pmat,
                                        const slong * ridx, slong nr,
                                        const slong * cidx, slong nc);

/* view = (pmat mod x^h) div x^k (requires k < h), with normalized entries */
void _nmod_poly_mat_view_init_coeffs(nmod_poly_mat_t view, const nmod_poly_mat_t pmat,
                                     slong k, slong h);

/* view = the slices of the columns of pmat side by side: the r x (e c)
 * matrix, for pmat of size r x c, with
 *     view[i, b e + j] = (pmat[i, b] mod x^min(s + j d + l, h)) div x^(s + j d)
 * for 0 <= j < e, i.e. the e slices of length at most l starting at the
 * coefficients s, s + d, ..., s + (e - 1) d of each column, with normalized
 * entries (requires s >= 0 and d >= 1; the slices overlap when l > d). With
 * s = 0, l = d, h = len and e = ceil(len / d), this is the x^d-adic expansion
 * of nmod_poly_mat_expand_columns with all orders equal to len (see
 * nmod_poly_mat_utils.h), without copying coefficients. */
void _nmod_poly_mat_view_init_slices_columns(nmod_poly_mat_t view,
                                             const nmod_poly_mat_t pmat,
                                             slong e, slong s, slong d,
                                             slong l, slong h);

/* the same by rows: the (e r) x c matrix with view[a e + j, t] =
 * (pmat[a, t] mod x^min(s + j d + l, h)) div x^(s + j d), for 0 <= j < e
 * (the x^d-adic expansion of nmod_poly_mat_expand_rows for s = 0, l = d) */
void _nmod_poly_mat_view_init_slices_rows(nmod_poly_mat_t view,
                                          const nmod_poly_mat_t pmat,
                                          slong e, slong s, slong d,
                                          slong l, slong h);

void _nmod_poly_mat_view_clear(nmod_poly_mat_t view);

/* Evaluation at a geometric progression, by chunks of points
 * (nmod_poly_mat_utils.c), as in nmod_poly_mat_det_geometric and
 * nmod_poly_mat_linsolve_geometric. */

/* vals[(i * pmat->c + j) * npts + k] = pmat[i][j](z q^k), for all entries
 * (i, j) and 0 <= k < npts, where q = r^2 for the ratio r of G. G must be
 * prepared for evaluation, with G->len at least npts and at least the length
 * of the entries of pmat. Each entry f is evaluated as f(z x) at 1, q, ...,
 * q^(npts-1): its coefficients are scaled by the powers of z (no scaling if
 * z == 1). For the points q^k0, ..., q^(k0 + npts - 1), take z = q^k0. */
void _nmod_poly_mat_evaluate_geometric(nn_ptr vals, const nmod_poly_mat_t pmat, ulong z,
                                       const nmod_geometric_progression_t G, slong npts);

/* Number of points per chunk for the evaluation of pmat at npts points by
 * _nmod_poly_mat_evaluate_geometric: `chunk` if it is positive, and
 * otherwise such that a chunk holds at most max(r c len, 2^22) values, where
 * r x c are the dimensions of pmat and len the largest length of its entries
 * (longer chunks make fewer and longer products, which are more efficient);
 * in any case, at least len and at most npts (npts must be at least len). */
slong _nmod_poly_mat_evaluate_geometric_chunk_length(const nmod_poly_mat_t pmat,
                                                     slong npts, slong chunk);

/* For a square n x n matrix A and an n x k matrix B, modulo a prime: if A is
 * invertible, sets c = det(A) and X = A^{-1} B and returns 1; otherwise
 * returns 0 (c and X undefined). A is overwritten by its LU decomposition
 * (nmod_mat_lu). perm (n entries) and PB (n x k) are temporary storage
 * provided by the caller, so that repeated calls do not allocate. X may
 * alias B, but not A or PB. (nmod_poly_mat_det.c) */
int _nmod_mat_det_solve_lu(ulong * c, nmod_mat_t X, nmod_mat_t A, const nmod_mat_t B,
                           slong * perm, nmod_mat_t PB);

/* ------------------------------------------------------------------------ */
/* Krylov leaves of the approximant and interpolant bases                   */
/* ------------------------------------------------------------------------ */

/* The direct Krylov functions (nmod_poly_mat_approximant_basis_krylov,
 * nmod_poly_mat_interpolant_basis_krylov) cost about D^2 (D + m) operations
 * for an m-row problem with D conditions (the sum of the orders), whatever
 * the shift and however D is split into columns, whereas the cost of pmbasis
 * and pmintbasis grows with m and decreases with the number of columns n.
 * Krylov is chosen when
 *     n < m   and   D <= c m / n^(1/3),
 * with two values of the cutoff c:
 * - _nmod_poly_mat_pmbasis_krylov_cutoff(m), inside pmbasis and pmintbasis
 *   (one order d, D = n d): the test is made at each node of the recursion, so
 *   that Krylov replaces the whole subtree below the first node where it
 *   holds;
 * - NMOD_POLY_MAT_APPROXIMANT_BASIS_KRYLOV_CUTOFF, in the divide and conquer
 *   for orders per column (nmod_poly_mat_approximant_basis and
 *   nmod_poly_mat_interpolant_basis), where the alternative to a direct call
 *   is a split whose two halves have dense m x m products, and where nodes
 *   with one order go to pmbasis; there n is the average number of
 *   conditions per level, ceil(D / dmax) for orders d_b <= dmax (resp.
 *   ceil(D / number of points) for interpolants), which is n for one order
 *   and is smaller than the number of columns when few columns have the
 *   largest orders.
 * 2026-11 Values measured with p-approximant_basis (modes leaf, ileaf, orders,
 * interp) on Zen 4, Ice Lake, Cascade Lake and Apple M4, at 30, 50 and 60 bits
 * (m = 16 to 256, n = 1 to m/2, D = m/4 to 32m), with the previous mbasis and
 * mintbasis and the base case at order 32 (see the note below for the current
 * values).
 * Inside pmbasis and pmintbasis, c = 6 was the best of 4, 6, 8, 12, 16 on
 * all twelve machine and modulus pairs (1.02 to 1.04 of the best value on
 * average, 1.04 to 1.09 for 8). For the direct calls, c = 8 is the best of
 * 4, 8, 16 or within 0.03 of it; c = 4 would be better for m = 256 (about
 * 1.2x at D = 4m) and worse for m = 16.
 * TODO a cutoff depending on m for the direct calls; at the smallest orders
 * with n = m/4 to m/2 the leaf can lose (PR table, 2026-11, the four machines,
 * 30 to 60 bits: pmintbasis 64 x 16 at d = 8 down to 0.56x, 32 x 16 at d = 4
 * down to 0.61x, pmbasis 64 x 16 at d = 8 down to 0.72x, all below 2 ms),
 * but n < m/4 would lose more than it saves (at n = m/4 the leaf is 1.07 to
 * 1.52 times faster on average over all orders). */
/* FIXME NOTE With the rewritten mbasis and mintbasis (2026-11, tune, m = 2 to 64,
 * 31 and 60 bits; Zen 4, Comet Lake, Apple M4, Emerald Rapids VM), the leaf
 * of pmbasis and pmintbasis loses for small m: no leaf for m <= 4, c = 3 for
 * 4 < m < 64 and c = 6 from m = 64 on (the value above, measured up to
 * m = 256) are within 1.5% to 2.6% of the better choice on average on each
 * machine and for pmbasis, pmintbasis, pmintbasis_geometric, against 5% to
 * 13% for c = 6 everywhere.
 * The same cutoff is used when the shift-Popov form is requested
 * (nmod_poly_mat_approximant_basis and nmod_poly_mat_interpolant_basis with
 * POPOV): a Krylov leaf at the top gives it directly, but the Popov step
 * after a first basis is now cheap for most inputs (one constant
 * transformation). Against the cutoff 6 for all m formerly used with POPOV
 * (2026-12, p-approximant_basis leaf with the Popov form, 31 bits, Zen 4,
 * Ice Lake, Cascade Lake, Meteor Lake, Apple M4), the cutoff by m ties with
 * the zero shift and with shifts that leave the pivot degrees balanced, wins
 * at m = 4 (0.97 times the time), and loses with spread shifts (1.08 times
 * on average, up to 25x at m = 16 to 32 with Hermite-like shifts), where a
 * larger cutoff is wanted for both forms: 1.02 times on average.
 * TODO a cutoff depending on the shift, for both forms. */
#ifndef NMOD_POLY_MAT_PMBASIS_KRYLOV_CUTOFF
# define NMOD_POLY_MAT_PMBASIS_KRYLOV_CUTOFF 6.0
#endif
#ifndef NMOD_POLY_MAT_PMBASIS_KRYLOV_CUTOFF_MEDIUM
# define NMOD_POLY_MAT_PMBASIS_KRYLOV_CUTOFF_MEDIUM 3.0
#endif

/* the cutoff of the Krylov leaf of pmbasis and pmintbasis for m rows */
static inline double
_nmod_poly_mat_pmbasis_krylov_cutoff(slong m)
{
    if (m <= 4)
        return 0.0;
    return (m < 64) ? NMOD_POLY_MAT_PMBASIS_KRYLOV_CUTOFF_MEDIUM
                    : NMOD_POLY_MAT_PMBASIS_KRYLOV_CUTOFF;
}

#ifndef NMOD_POLY_MAT_APPROXIMANT_BASIS_KRYLOV_CUTOFF
# define NMOD_POLY_MAT_APPROXIMANT_BASIS_KRYLOV_CUTOFF 8.0
#endif

/* whether a node with m rows, n columns (or conditions per point) and D
 * conditions in total goes to Krylov: n < m and D^3 n <= (cutoff m)^3; never
 * for n = 0, D = 0 or cutoff <= 0 */
static inline int
_nmod_poly_mat_krylov_wanted(slong m, slong n, slong D, double cutoff)
{
    double a;

    if (n < 1 || n >= m || D < 1 || cutoff <= 0.0)
        return 0;

    a = cutoff * (double) m;
    return (double) D * (double) D * (double) D * (double) n <= a * a * a;
}

/* Krylov leaves with the contract of pmbasis and pmintbasis: shift is the
 * input shift on entry and the shift-row degree of the output on exit; the
 * output is the shift-Popov basis, whose shift-row degree is shift[i] +
 * deg(P[i,i]) (approximant_basis.c, interpolant_basis.c). */

/* approximant basis of F at order orders[j] for column j */
void _nmod_poly_mat_approximant_basis_krylov_leaf(nmod_poly_mat_t P, slong * shift,
                                                  const nmod_poly_mat_t F,
                                                  const slong * orders);

/* interpolant basis of (V, pts), one point per column of V */
void _nmod_poly_mat_interpolant_basis_krylov_leaf(nmod_poly_mat_t P, slong * shift,
                                                  const nmod_mat_t V,
                                                  nn_srcptr pts);

/* interpolant basis of (E, pts) as in nmod_poly_mat_pmintbasis: d matrices
 * E[k] of size m x n at the points pts[0], ..., pts[d-1] */
void _nmod_poly_mat_pmintbasis_krylov_leaf(nmod_poly_mat_t P, slong * shift,
                                           const ulong * pts,
                                           const nmod_mat_struct * E, slong d);

/* R[:, b] = P(pts[b]) V[:, b] for each column b of V, from the coefficients
 * of P: R = sum_k P_k V diag(pts)^k by Horner's rule, deg(P) + 1 products of
 * constant matrices; with c columns, R is P->r x c and V is P->c x c, and R
 * must not alias V (interpolant_basis.c) */
void _nmod_poly_mat_evaluate_mul_columns(nmod_mat_t R, const nmod_poly_mat_t P,
                                         const nmod_mat_t V, nn_srcptr pts);

/* R[i] = P(z q^i) E[i] for 0 <= i < npts, with q = r^2, by blocks of s >= 1
 * consecutive points (the last one may be shorter): in each block, the values
 * E[i] are interpolated at the points of the block (geometric interpolation,
 * then the variable is scaled by the first point of the block), these
 * interpolants, side by side, are multiplied by P, and each block of the
 * product is evaluated at the points of the block. For P of size m x k and
 * degree deg, this interpolates k n entries and evaluates m n entries per
 * block, of lengths at most s and deg + s, and multiplies P by a
 * k x (n ceil(npts / s)) matrix of length at most s, by groups of about
 * 2 max(m, k) / n blocks (one product per group). E[i] is k x n and R[i] is
 * m x n (both initialized, possibly windows), and R must not alias E. z and r
 * must be nonzero, and 1, q, ..., q^(min(s, npts) - 1) pairwise distinct
 * (interpolant_basis_geometric.c) */
void _nmod_poly_mat_evaluate_mul_geometric_blocks(nmod_mat_struct * R,
                                                  const nmod_poly_mat_t P,
                                                  const nmod_mat_struct * E,
                                                  ulong z, ulong r,
                                                  slong npts, slong s);

/* Whether the residual of an interpolant basis with m rows and n columns per
 * point is computed from the coefficients of the first basis
 * (_nmod_poly_mat_evaluate_mul_columns) rather than by one evaluation of it
 * per point: n^2 <= m and 16 n <= m for a modulus of at most
 * NMOD_POLY_MAT_MULMID_COEFFS_BITS bits (see interpolant_basis.c); above,
 * where nmod_mat_mul has no SIMD kernel in FLINT, n = 1 with m >= 32, or
 * n^2 <= m and 64 n <= m. Comes from measurements on 2026-11-16 on 4
 * Intel / AMD / Apple machines. On the residual step alone (2026-11-17, Ice
 * Lake, Cascade Lake, Apple M4; 30, 50, 60 bits; m = 16 to 256, n up to m/8,
 * deg(P1) = n d2 / m and 4 times smaller or larger), this rule takes 1.05 to
 * 1.16 times the time of the better of the two on average (at worst 2.4 to
 * 6.9): the better choice also depends on deg(P1), as in the rule below.
 * TODO a rule depending on deg(P1) */
static inline int
_nmod_poly_mat_evaluate_mul_columns_wanted(slong m, slong n, ulong modulus)
{
    if (FLINT_BIT_COUNT(modulus) <= NMOD_POLY_MAT_MULMID_COEFFS_BITS)
        return (n * n <= m && 16 * n <= m);
    return (n == 1) ? (m >= 32) : (n * n <= m && 64 * n <= m);
}

/* The same choice in pmintbasis_geometric, where the alternative is the
 * evaluation of all the entries of the first basis at the geometric points
 * (_nmod_poly_mat_evaluate_geometric), whose cost does not depend on its
 * degree deg: the coefficients when n^(3/2) (deg + 1) <= 2 m for a modulus of
 * at most NMOD_POLY_MAT_MULMID_COEFFS_BITS bits, and <= m above.
 *
 * Measured 2026-11, the residual step alone (Ice Lake, Cascade Lake, Apple
 * M4; 30, 50, 60 bits; m = 16 to 256, n up to m/8, d2 = 16 to 8192, deg = n d2 / m
 * and 4 times smaller or larger): this rule takes 1.00 to 1.06 times the time
 * of the better of the two on average (at worst 2.7); the ratio geometric /
 * coefficients fits m^(0.4 to 0.8) / (n^0.95 (deg + 1)^0.65) up to a constant.
 *
 * On the whole of pmintbasis_geometric (PR table, 2026-11-17, same machines,
 * m = 16 to 512), this takes 0.65 to 1.05 times the time of pmintbasis at
 * 30 and 50 bits (median over the orders of each m x n). At 50 bits on x86,
 * where the geometric evaluation takes twice its 30-bit time and the
 * products of coefficients the same, the geometric version is up to 1.8
 * times slower than pmintbasis at the largest orders with few columns (32 x 1
 * at d = 4096), and the constant 3 would be better there (residual step: 1.01
 * instead of 1.03 to 1.06 on average).
 * TODO a constant depending on the modulus size and the architecture
 **/
static inline int
_nmod_poly_mat_evaluate_mul_columns_wanted_geometric(slong m, slong n,
                                                     slong deg, ulong modulus)
{
    const double c = (FLINT_BIT_COUNT(modulus) <= NMOD_POLY_MAT_MULMID_COEFFS_BITS) ? 2.0 : 1.0;
    const double y = (double) (deg + 1);
    /* n^(3/2) (deg + 1) <= c m, squared */
    return (double) n * n * n * y * y <= c * c * (double) m * (double) m;
}

/* Before the choice above, pmintbasis_geometric takes the residual by blocks
 * of s points (_nmod_poly_mat_evaluate_mul_geometric_blocks), with
 * s = c (deg + 1), c = NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_FACTOR, when
 *   K n <= m, K = NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_COLUMNS,
 *   deg + 1 >= NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_LEN (for a modulus
 *     of at most NMOD_POLY_MAT_MULMID_COEFFS_BITS bits, otherwise
 *     NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_LEN_LARGE),
 *   and the d2 points of the second half hold at least B blocks, B s <= d2,
 *     B = NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_COUNT (2; for a modulus
 *     of more bits, NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_COUNT_LARGE, 3).
 * _nmod_poly_mat_pmintbasis_geometric_block_length returns s, or 0 if these
 * conditions do not hold.
 *
 * Checked 2026-12-11 on four machines (kit "slicekit": Zen 4, Ice Lake,
 * Cascade Lake, Apple M4 Max; 1164 shapes of the residual step, the three
 * methods and block factors 1, 2, 4): time of the rule's choice over the
 * fastest method, geometric mean, 1.10 up to 52 bits (1.51 for the previous
 * choice between coefficients and evaluations) and 1.09 above (1.64); no
 * other values of the four constants do better up to 52 bits on both this
 * mean and the number of shapes by blocks that are more than 1.25 times
 * slower than before (11, of which 10 on Cascade Lake, 8 of them at 50
 * bits, where nmod_mat_mul has no IFMA kernel); above 52 bits, 3 blocks
 * instead of 2 leave 3 such shapes instead of 6, at the same mean (second
 * runs: 6 instead of 9, ratio 1.085 instead of 1.089).
 * The rule itself came from one sandbox machine (Xeon with AVX512-IFMA, 2
 * cores, noisy):
 *
 * The residual step alone (P1 random m x m of degree deg, d2 random m x n
 * matrices E_i, the methods interleaved, minimum of 2 to 5 runs; 828 shapes):
 * 30-, 50- and 60-bit primes, m = 16 to 256, n in {1, 2, 4, m/16, m/8, m/4,
 * m/2}, d2 in {64, 256, 1024, 4096, 16384} (nodes that are not leaves, with
 * m n d2 at most 2^23), deg = n d2 / m and 4 times smaller or larger. Below,
 * "x" is the time of the rule above over that of the blocks.
 * - Block length: c = 2 takes 1.02 to 1.05 times the time of the best of
 *   c = 1, 2, 4 on average (c = 1: 1.10 to 1.43, c = 4: 1.08 to 1.14).
 * - Columns (deg + 1 at least the minimal length below, 2 s <= d2): the
 *   blocks multiply P1 by about m/2 columns where the evaluations transform
 *   the m^2 entries of P1 at the d2 points; for n <= m/16, 3.3x to 3.4x on
 *   average (1.00x to 18x); for n = m/8, 1.29x, 1.09x and 0.93x at 30, 50
 *   and 60 bits (0.39x to 3.3x, the losses mostly at deg = n d2 / m and at
 *   60 bits); for n >= m/4, 0.42x to 0.50x.
 * - Degree (n <= m/16): against the coefficients, deg + 1 products of
 *   constant matrices with the IFMA kernel, at 30 and 50 bits, 0.67x to
 *   0.72x at deg = 4, 1.14x to 1.18x at deg = 8 (0.70x for 32 x 1 and
 *   0.74x for 64 x 2), 2.5x to 2.6x at deg = 16 (at least 1.03x); at 60
 *   bits, 1.15x at deg = 2, 1.51x at deg = 4 (0.78x for 32 x 2 at
 *   d2 = 256), 2.7x at deg = 8 (at least 1.50x).
 *   (The sampled degrees are powers of 2: the minimal lengths 12 and 6 lie
 *   between them.)
 * - Number of blocks: one block (d2 / 2 < s <= d2) gives 1.2x to 2.5x at
 *   d2 >= 4096, but down to 0.72x at d2 <= 1024.
 * With this rule, the residual takes 1.06 to 1.09 times the time of the best
 * of the three methods on average at each modulus size (the rule above
 * alone: 1.57 to 1.61), and the rule above alone takes 1.47 to 1.50 times
 * its time on average, at most 18 times, never less than 0.998 times.
 *
 * On the whole of nmod_poly_mat_pmintbasis_geometric (zero shift, random
 * E, the previous and the new version interleaved, minimum of 2 runs, same
 * outputs), time before over time after: 30 bits, at d = 16384, 32 x 1
 * 1.95, 64 x 1 2.27, 128 x 1 1.80, 256 x 1 1.41, 128 x 2 2.68, 16 x 1
 * 1.27; 128 x 1 at d = 32768 2.45; 128 x 4 1.92 (d = 8192), 128 x 8 1.52
 * (4096), 32 x 2 1.40 (8192), 256 x 16 1.37 (1024); 50 bits: 64 x 1 2.56,
 * 128 x 1 1.62 (16384), 64 x 4 1.60 (4096), 128 x 8 1.50 (2048); 60 bits:
 * 64 x 1 2.68, 128 x 1 2.87, 16 x 1 1.82 (16384), 64 x 2 1.66, 128 x 4
 * 1.67 (8192), 256 x 4 1.89 (4096). Shapes where the blocks are not used
 * (n >= m/8, m <= 8, small d) and 128 x 32 at d = 2048: 0.86 to 1.11 with
 * the same code, the noise of the machine (the harness against itself: 0.97
 * to 1.01). */
#ifndef NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_FACTOR
# define NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_FACTOR 2
#endif
#ifndef NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_COLUMNS
# define NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_COLUMNS 16
#endif
#ifndef NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_LEN
# define NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_LEN 12
#endif
#ifndef NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_LEN_LARGE
# define NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_LEN_LARGE 6
#endif
#ifndef NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_COUNT
# define NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_COUNT 2
#endif
#ifndef NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_COUNT_LARGE
# define NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_COUNT_LARGE 3
#endif

static inline slong
_nmod_poly_mat_pmintbasis_geometric_block_length(slong m, slong n, slong deg,
                                                 slong d2, ulong modulus)
{
    const int small = (FLINT_BIT_COUNT(modulus) <= NMOD_POLY_MAT_MULMID_COEFFS_BITS);
    const slong len = small ? NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_LEN
                            : NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_LEN_LARGE;
    const slong cnt = small ? NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_COUNT
                            : NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_COUNT_LARGE;
    const slong s = NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_FACTOR * (deg + 1);

    if (n < 1 || NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_COLUMNS * n > m
            || deg + 1 < len || s < 1 || cnt * s > d2)
        return 0;
    return s;
}

/* The order up to which pmbasis calls mbasis directly (its base case), for
 * an m x n input modulo `modulus`; the base cases then have orders from
 * about half of it. With the mbasis that stores the rows as vectors of
 * coefficients, the base case pays off up to about 512 conditions n*order:
 * the threshold is 512/n, at least 32 (it was 32), except 192 for n = 2 (and
 * 512 for n = 0).
 *
 * TODO provisional, to be re-tuned more thoroughly
 * Some notes: Measured on a Xeon (Emerald Rapids) VM, with the Krylov
 * leaf off, m = 2 to 64, n = 1 to 3m/4, orders 128 to 2500, moduli of 31
 * and 60 bits: 1.04 times the time with the best threshold among 16 to 512
 * on average, at most 1.45 (32: 1.58 on average, at most 3.7). Provisional,
 * to be measured on other machines; the best value also grows with the
 * modulus (384/n at 31 bits, 768/n at 60 bits). */
static inline slong
_nmod_poly_mat_pmbasis_threshold(slong m, slong n, ulong modulus)
{
    (void) m;
    (void) modulus;
    if (n <= 2)
        return (n <= 1) ? 512 : 192;
    return FLINT_MAX(32, 512 / n);
}

/* The number of points up to which pmintbasis calls mintbasis directly, for
 * m x n matrices E_k modulo `modulus`: 1024/n, at least 32 and at most 512,
 * except 128 for m <= 2 and 256 for m = 3 (same measurements as above: 1.04
 * times the best threshold on average, at most 1.6; 32: 1.59 on average, at
 * most 4.0). Provisional. */
static inline slong
_nmod_poly_mat_pmintbasis_threshold(slong m, slong n, ulong modulus)
{
    (void) modulus;
    if (m <= 3)
        return (m <= 2) ? 128 : 256;
    return FLINT_MAX(32, FLINT_MIN(512, 1024 / FLINT_MAX(n, 1)));
}

/* The same for pmintbasis_geometric, whose recursion costs less (the
 * residual by evaluation at geometric points): the threshold of pmbasis,
 * and at most 128 for m <= 4 (same measurements: 1.04 times the best
 * threshold on average, at most 1.35; 32: 1.46 on average, at most 3.8).
 * Provisional. */
static inline slong
_nmod_poly_mat_pmintbasis_geometric_threshold(slong m, slong n, ulong modulus)
{
    const slong t = _nmod_poly_mat_pmbasis_threshold(m, n, modulus);
    return (m <= 4) ? FLINT_MIN(t, 128) : t;
}

/* pmbasis, pmintbasis and pmintbasis_geometric with the Krylov cutoff
 * (krylov_cutoff = 0: no Krylov leaf) and the threshold of the base case as
 * parameters; nmod_poly_mat_pmbasis, nmod_poly_mat_pmintbasis and
 * nmod_poly_mat_pmintbasis_geometric use _nmod_poly_mat_pmbasis_krylov_cutoff
 * and the thresholds above. For profiling, tuning and tests. The order (the
 * number of points) is nonnegative, 0 giving the identity as in the public
 * functions; thres must be at least 1, since the recursion splits orders
 * larger than thres into ceil and floor halves (both checked with
 * FLINT_ASSERT). */
void _nmod_poly_mat_pmbasis(nmod_poly_mat_t appbas, slong * shift,
                            const nmod_poly_mat_t pmat, slong order,
                            double krylov_cutoff, slong thres);

void _nmod_poly_mat_pmintbasis(nmod_poly_mat_t intbas, slong * shift,
                               const ulong * pts, const nmod_mat_struct * E,
                               slong d, double krylov_cutoff, slong thres);

void _nmod_poly_mat_pmintbasis_geometric(nmod_poly_mat_t intbas, slong * shift,
                                         ulong * pts, const nmod_mat_struct * E,
                                         ulong r, slong d,
                                         double krylov_cutoff, slong thres);

/* Divide and conquer for orders per column (approximant_basis_general.c)
 * and for one point per column (interpolant_basis_general.c), behind
 * nmod_poly_mat_approximant_basis and nmod_poly_mat_interpolant_basis. A
 * node with one order for all its columns (resp. as many columns at each of
 * its points) goes to pmbasis (resp. pmintbasis); otherwise a node with
 * few conditions goes to the direct Krylov function; otherwise, for
 * approximants whose orders are close to each other, the node goes to
 * pmbasis on its input with each column multiplied by x^(dmax - d_b), at
 * order dmax; otherwise the node is split into two halves of about D/2
 * conditions each. */

/* close orders: pmbasis on the input raised to the largest order when
 * n dmax <= (1 + eps) D, eps = NMOD_POLY_MAT_APPROXIMANT_BASIS_ORDER_SLACK
 * (never if eps is negative). 2026-11 measurements (Zen 4, Ice Lake, Cascade
 * Lake, Apple M4; 30, 50, 60 bits): 0.25 is the best of -1, 0.25, 0.5, 1 on
 * average; with two distinct orders (d, d, d/2, d/2: n dmax = 1.33 D), the
 * split gives two pmbasis calls and eps must be at most 0.25, while many
 * distinct orders (m/2 columns in [d/4, d]: 1.6 D) prefer eps = 1.
 * TODO a slack depending on the number of distinct orders */
#ifndef NMOD_POLY_MAT_APPROXIMANT_BASIS_ORDER_SLACK
# define NMOD_POLY_MAT_APPROXIMANT_BASIS_ORDER_SLACK 0.25
#endif

typedef struct
{
    double leaf_cutoff;    /* cutoff of the Krylov leaf of pmbasis, pmintbasis;
                            * negative: _nmod_poly_mat_pmbasis_krylov_cutoff(m) */
    double direct_cutoff;  /* cutoff of the direct Krylov calls */
    double order_slack;    /* close orders, see above (approximants) */
    int split;             /* approximants: 0 to cut at a quasi-uniform order
                            * tau (orders min(d_b, tau) in the first half),
                            * 1 to cut each order in half (interpolants always
                            * cut at D/2) */
}
_nmod_poly_mat_relation_basis_dac_params_struct;

typedef _nmod_poly_mat_relation_basis_dac_params_struct
        _nmod_poly_mat_relation_basis_dac_params_t[1];

/* the parameters used by nmod_poly_mat_approximant_basis and
 * nmod_poly_mat_interpolant_basis */
static inline void
_nmod_poly_mat_relation_basis_dac_params_init(_nmod_poly_mat_relation_basis_dac_params_t prm)
{
    prm->leaf_cutoff = -1.0;
    prm->direct_cutoff = NMOD_POLY_MAT_APPROXIMANT_BASIS_KRYLOV_CUTOFF;
    prm->order_slack = NMOD_POLY_MAT_APPROXIMANT_BASIS_ORDER_SLACK;
    prm->split = 0;
}

/* the cutoff of the Krylov leaf for m rows given by prm */
static inline double
_nmod_poly_mat_relation_basis_leaf_cutoff(const _nmod_poly_mat_relation_basis_dac_params_t prm,
                                          slong m)
{
    return (prm->leaf_cutoff < 0.0) ? _nmod_poly_mat_pmbasis_krylov_cutoff(m) : prm->leaf_cutoff;
}

/* shift-ordered weak Popov approximant basis of F at order orders[j] for
 * column j, with the contract of pmbasis (shift in, shifted row degree out;
 * shift entries plus the sum of the orders at most WORD_MAX) */
void _nmod_poly_mat_approximant_basis(nmod_poly_mat_t P, slong * shift,
                                      const nmod_poly_mat_t F,
                                      const slong * orders,
                                      const _nmod_poly_mat_relation_basis_dac_params_t prm);

/* shift-ordered weak Popov interpolant basis of (V, pts), one point per
 * column of V, with the contract of pmintbasis (shift in, shifted row degree
 * out); the columns of V must be sorted by point (equal points adjacent) */
void _nmod_poly_mat_interpolant_basis(nmod_poly_mat_t P, slong * shift,
                                      const nmod_mat_t V, nn_srcptr pts,
                                      const _nmod_poly_mat_relation_basis_dac_params_t prm);

/* the s-Popov basis from an s-ordered weak Popov basis P of the module, with
 * pivots on the diagonal and shifted row degree rdeg (in place): with delta =
 * rdeg - s, by ::_nmod_poly_mat_popov_from_weak_popov when its simple
 * transformations are estimated to cost at most max_ops coefficient
 * operations (it always applies a constant transformation), otherwise from a
 * basis computed by `basis` with shift -delta, which is then Popov up to a
 * constant transformation. `basis` computes a shift-ordered weak Popov basis
 * of the module with the contract of pmbasis (shift in, shifted row degree
 * out), `data` is passed to it */
void _nmod_poly_mat_relation_basis_popov(nmod_poly_mat_t P,
        const slong * shift, const slong * rdeg, slong max_ops,
        void (* basis)(nmod_poly_mat_t, slong *, const void *), const void * data);

/* Bound on the simple transformations of ::_nmod_poly_mat_relation_basis_popov
 * for m x m bases with D conditions: c m^2 D log2(D/m + 2), against a second
 * basis. Provisional (Sapphire Rapids VM, 31 bits, rank-deficient approximant
 * inputs, m = 3 to 32, D = 128 to 16384: with c = 4, the whole call is within
 * 1.7% of the better choice on average, worst 1.41x). */
#ifndef NMOD_POLY_MAT_RELATION_BASIS_POPOV_SIMPLE_CUTOFF
# define NMOD_POLY_MAT_RELATION_BASIS_POPOV_SIMPLE_CUTOFF 4.0
#endif

static inline slong
_nmod_poly_mat_relation_basis_popov_max_ops(slong m, slong D)
{
    double b = NMOD_POLY_MAT_RELATION_BASIS_POPOV_SIMPLE_CUTOFF * (double) m * (double) m * (double) D;
    slong q = D / FLINT_MAX(m, 1) + 2;
    b *= FLINT_BIT_COUNT(q);  /* about log2(D/m + 2) */
    return (b >= (double) WORD_MAX) ? WORD_MAX : (slong) b;
}


/* ------------------------------------------------------------------------ */
/* products and middle products by slices (mul.c, mulmid.c)                 */
/* ------------------------------------------------------------------------ */

/* For A of size m x k and length len1 times B of size k x n and length
 * len2, with B much longer than A and few columns: the evaluation-based
 * routines transform the m k entries of A at the length of the product,
 * about len1 + len2, although A is short. Cutting the columns of B into e
 * slices of length d, put side by side, turns this into one product of A by
 * a k x (n e) matrix of length d, whose transforms have length about
 * len1 + d, plus a recombination of the pieces.
 * The slices are views of the coefficients of B
 * (_nmod_poly_mat_view_init_slices_columns).
 * Symmetrically, by rows for A much longer than B with few rows: the rows
 * of A are cut into slices stacked as rows, (m e) x k times k x n. */

/* res = pmat1 * pmat2, for pmat2 with entries of length at most len2, by
 * slices of length d >= 1 of the columns of pmat2: the x^d-adic expansion E
 * of pmat2 by columns (see nmod_poly_mat_expand_columns, with all orders equal
 * to len2), of size k x (n e) with e = ceil(len2 / d), one product
 * pmat1 * E, then the pieces are added with their overlaps
 * (nmod_poly_mat_compress_columns). res may alias pmat1 or pmat2. */
void _nmod_poly_mat_mul_slices_columns(nmod_poly_mat_t res,
                                       const nmod_poly_mat_t pmat1,
                                       const nmod_poly_mat_t pmat2, slong len2,
                                       slong d);

/* res = pmat1 * pmat2, for pmat1 with entries of length at most len1, by
 * slices of length d >= 1 of the rows of pmat1: one product E * pmat2 with E
 * the x^d-adic expansion of pmat1 by rows, of size (m e) x k with
 * e = ceil(len1 / d), then nmod_poly_mat_compress_rows. res may alias pmat1
 * or pmat2. */
void _nmod_poly_mat_mul_slices_rows(nmod_poly_mat_t res,
                                    const nmod_poly_mat_t pmat1, slong len1,
                                    const nmod_poly_mat_t pmat2,
                                    slong d);

/* Middle products res = (pmat1 * pmat2 mod x^nhi) div x^nlo by slices of
 * length d >= 1, with the contract of _nmod_poly_mat_mulmid (entries of
 * pmat1 and pmat2 of length at most len1 and len2, any window, res may alias
 * pmat1 or pmat2), in two forms. Below, nhi is reduced to len1 + len2 - 1,
 * L = nhi - nlo, and pmat1 is m x k, pmat2 is k x n.
 *
 * (a) _nmod_poly_mat_mulmid_slices_columns: the window is cut into
 * e = ceil(L / d) pieces of length d; piece j, the coefficients
 * [nlo + j d, nlo + (j+1) d), is the window [len1 - 1, len1 - 1 + d) of
 * pmat1 times the slice of length d + len1 - 1 of pmat2 starting at
 * nlo + j d - (len1 - 1), whose coefficients at negative indices or from nhi
 * are zero. One middle product of pmat1 by these overlapping slices side by
 * side, a k x (n e) matrix, gives all the pieces, which are then put side by
 * side. The slices are views of pmat2, except when nlo < len1 - 1: then they
 * are views of a copy of x^(len1 - 1 - nlo) (pmat2 mod x^nhi).
 *
 * (b) _nmod_poly_mat_mulmid_mul_slices_columns: the coefficients of pmat2
 * below k2 = max(0, nlo - (len1 - 1)) and from nhi, which do not contribute,
 * are dropped (a view, as in nmod_poly_mat_mulmid), the product of pmat1 by
 * what remains, of length at most nhi - k2 (L + len1 - 1 if k2 > 0), is
 * computed by _nmod_poly_mat_mul_slices_columns (disjoint slices of length
 * d), and its coefficients [nlo - k2, nhi - k2) are kept.
 *
 * Both multiply transforms of the same lengths, about d + len1; (a) has
 * fewer slices, and (b) reuses the product. The _rows versions cut the rows
 * of pmat1 instead (pmat1 long, pmat2 short), with len2 in the role of len1:
 * a (m e) x k matrix times pmat2. */
void _nmod_poly_mat_mulmid_slices_columns(nmod_poly_mat_t res,
                                          const nmod_poly_mat_t pmat1, slong len1,
                                          const nmod_poly_mat_t pmat2, slong len2,
                                          slong nlo, slong nhi, slong d);

void _nmod_poly_mat_mulmid_slices_rows(nmod_poly_mat_t res,
                                       const nmod_poly_mat_t pmat1, slong len1,
                                       const nmod_poly_mat_t pmat2, slong len2,
                                       slong nlo, slong nhi, slong d);

void _nmod_poly_mat_mulmid_mul_slices_columns(nmod_poly_mat_t res,
                                              const nmod_poly_mat_t pmat1, slong len1,
                                              const nmod_poly_mat_t pmat2, slong len2,
                                              slong nlo, slong nhi, slong d);

void _nmod_poly_mat_mulmid_mul_slices_rows(nmod_poly_mat_t res,
                                           const nmod_poly_mat_t pmat1, slong len1,
                                           const nmod_poly_mat_t pmat2, slong len2,
                                           slong nlo, slong nhi, slong d);

/* The dispatchers without the slices: nmod_poly_mat_multiply for operands
 * whose entries have lengths at most len1 and len2 (the maximal lengths,
 * which the rules use), and _nmod_poly_mat_mulmid, with the same contracts.
 * The routines by slices call them on the sliced operands, so that they
 * never cut them again. */
void _nmod_poly_mat_multiply_dispatch(nmod_poly_mat_t res,
                                      const nmod_poly_mat_t pmat1, slong len1,
                                      const nmod_poly_mat_t pmat2, slong len2);

void _nmod_poly_mat_mulmid_dispatch(nmod_poly_mat_t res,
                                    const nmod_poly_mat_t pmat1, slong len1,
                                    const nmod_poly_mat_t pmat2, slong len2,
                                    slong nlo, slong nhi);

/* The rules of the dispatchers, nmod_poly_mat_multiply and
 * _nmod_poly_mat_mulmid, for a product of an m x k matrix of length len1 by
 * a k x n matrix of length len2. The long operand is the right one (by
 * columns) when len1 <= len2, the left one (by rows) otherwise; lenshort and
 * lenlong are the lengths of the short and long operands, nthin the number
 * of columns (resp. rows) of the long operand, and the dimensions of the
 * short operand are m and k (resp. k and n).
 * Below, a "large" modulus has more than NMOD_POLY_MAT_MULMID_COEFFS_BITS
 * bits (52), where nmod_mat_mul has no SIMD kernel in FLINT.
 * - Slice length: for the product, d = max(c lenshort, ceil(nthin lenlong / k)),
 *   the second term keeping the expanded operand at most about k x k, with
 *   c = NMOD_POLY_MAT_SLICES_LENGTH_FACTOR (2), except
 *   NMOD_POLY_MAT_MUL_SLICES_LENGTH_FACTOR_LARGE (1) for a large modulus and
 *   NMOD_POLY_MAT_MUL_SLICES_VEC_LENGTH_FACTOR (1) for a vector (nthin = 1);
 *   for the middle product, d = c lenshort with
 *   c = NMOD_POLY_MAT_SLICES_LENGTH_FACTOR.
 * - Product: by slices when
 *   . lenlong >= NMOD_POLY_MAT_MUL_SLICES_RATIO lenshort,
 *   . both dimensions of the short operand are at least
 *     NMOD_POLY_MAT_MUL_SLICES_DIM,
 *   . k >= NMOD_POLY_MAT_MUL_SLICES_THIN nthin,
 *   . lenshort >= NMOD_POLY_MAT_MUL_SLICES_LEN, unless
 *     k >= NMOD_POLY_MAT_MUL_SLICES_THIN_SHORT nthin,
 *   . the long operand is cut into at least NMOD_POLY_MAT_SLICES_MIN_COUNT
 *     slices of length d (with the slice length above, this already gives
 *     lenlong > c lenshort and k >= 2 nthin: the ratio and THIN are 2),
 *   . and, for a vector (nthin = 1), both dimensions of the short operand
 *     are at least NMOD_POLY_MAT_MUL_SLICES_VEC_DIM, there are at least
 *     NMOD_POLY_MAT_MUL_SLICES_VEC_COUNT slices, and lenshort is at least
 *     NMOD_POLY_MAT_MUL_SLICES_VEC_LEN (NMOD_POLY_MAT_MUL_SLICES_VEC_LEN_LARGE
 *     for a large modulus: 16, and 4 on aarch64).
 * - Middle product: by slices when the window (nhi reduced to
 *   len1 + len2 - 1) holds at least NMOD_POLY_MAT_SLICES_MIN_COUNT slices of
 *   length d and at least NMOD_POLY_MAT_MULMID_SLICES_MIN_WINDOW
 *   coefficients, the short operand has both dimensions at least
 *   NMOD_POLY_MAT_MULMID_SLICES_DIM, k >= NMOD_POLY_MAT_MULMID_SLICES_THIN
 *   nthin, and lenshort is at least: by columns,
 *   NMOD_POLY_MAT_MULMID_SLICES_LEN (NMOD_POLY_MAT_MULMID_SLICES_LEN_LARGE for
 *   a large modulus); by rows, NMOD_POLY_MAT_MULMID_SLICES_LEN_ROWS
 *   (NMOD_POLY_MAT_MULMID_SLICES_LEN_ROWS_LARGE). The two sides differ
 *   because the products of coefficient matrices (_nmod_poly_mat_mulmid_coeffs),
 *   which win for the shortest operands, only exist for a short left operand.
 *   Form (b) for the low windows (nlo < lenshort - 1, where form (a) copies
 *   the long operand) if NMOD_POLY_MAT_MULMID_SLICES_LOW_VIA_MUL, and for all
 *   windows if NMOD_POLY_MAT_MULMID_SLICES_VIA_MUL; form (a) otherwise
 *   (_nmod_poly_mat_mulmid_slices_via_mul).
 *
 * Fitted 2026-12-11 on four machines (kit "slicekit": AMD Zen 4 and Intel Ice
 * Lake, with the IFMA kernel of nmod_mat_mul; Intel Cascade Lake and Apple M4
 * Max, without), one thread, primes of 30, 50 and 60 bits, about 9400 shapes
 * of products and 6900 of middle products per machine over two runs of the
 * grids below, all variants on the same operands, interleaved, minimum of 3
 * runs; the ratio of a sliced variant to the dispatcher without slices
 * differs by 6% (products) and 9% (middle products) between the two runs.
 * "Ratio": time of the rule's choice over the fastest variant measured,
 * geometric mean per machine and modulus; "slower": sliced by the rule and
 * more than 1.25 times slower than the dispatcher without slices; figures of
 * the second runs.
 * - Products: ratio 1.06 to 1.12 (1.08 to 1.19 with the first rule, see
 *   below); 4073 shapes sliced, 63 slower (first rule: 2729, 35). With
 *   several columns, slices already win at k = 2 nthin (faster on 73% of the
 *   shapes up to 52 bits, 78% above) and with 2 slices (1.23x on average up
 *   to 52 bits, 15 of 1031 shapes slower; 1.11x above, 23 of 583);
 *   lenshort = 2 loses too often below k = 16 nthin (13% to 40% of shapes
 *   slower up to 52 bits). c = 2 up to 52 bits, c = 1 above. For a vector,
 *   c = 1 and at least 4 slices: with 2 slices of length lenshort, 51 of 118
 *   shapes are slower up to 52 bits (1.05x on average) and 8 of 41 above;
 *   up to 52 bits slices win from lenshort = 4 (6% slower at 4, 1 to 3% from
 *   8); for a large modulus they lose at lenshort 4 and 8 on the three x86
 *   machines (0.70x to 0.99x on average) and win from 16, while on the M4
 *   they win from 4 (1.8x on average).
 * - Middle products: ratio 1.13 to 1.20, and 1.34 on Cascade Lake at 50
 *   bits (first rule: 1.19 to 1.40); 2033 shapes sliced, 38 slower (first
 *   rule, first runs: 1674, 29), 15 of them with a short operand 8 x 8 (a
 *   minimum of 16 x 16 would leave 23, at ratio 1.20 instead of 1.18). Short
 *   operands 8 x 8: 1.67x on average up to 52 bits, 1.43x above.
 *   By rows, for lenshort 2 to 4 and windows of at least 128 coefficients,
 *   the dispatcher without slices takes 2.1 times the best sliced variant on
 *   average for high and short windows and 4.0 times for low windows (up to
 *   60 times); by columns the products of coefficients win there. Forms, at
 *   c = 2 up to 52 bits, time over the best sliced variant: windows of the
 *   pmbasis residual (a) 1.20, (b) 1.30; high (a) 1.13, (b) 1.24; short (a)
 *   1.05, (b) 1.17; low (a) 1.21, (b) 1.14. c = 1 is not better than c = 2
 *   for a large modulus once the whole rule is evaluated.
 * - Threads (not used by the rules): up to 52 bits, at 4 threads the
 *   dispatchers without slices get 2.4 to 3.3 times faster and the slices 1.3
 *   to 1.9 times, so that the gain of the slices goes from 3.5x to 2.0x
 *   (products with several columns) and from 3.2x to 1.7x (middle
 *   products), with 9 of 155 large shapes below 1 (lowest 0.63x).
 *
 * History: the first rule (ratio 4, k >= 4 nthin, lenshort >= 4 unless
 * k >= 8 nthin, vectors with 4 slices and lenshort >= 8 or 32; middle
 * products 16 x 16, lenshort >= 8 or 4 on both sides, form (a) everywhere)
 * came from one sandbox machine (Xeon with AVX512-IFMA, 2 cores, noisy):
 *
 * Products, old dispatcher against new, interleaved, best of two runs each:
 * 30-, 50- and 60-bit primes; short operand m x k with (m, k) in {4, ..., 128}^2
 * (12 pairs), nthin in {1, 2, k/4, k/2, k, 2k}, lenshort in {2, 8, 32, 128},
 * lenlong / lenshort in {1, 2, 4, 8, 64}, the long operand on either side.
 * The rule first tried (the ratio, the dimensions and two slices only) took
 * 1681 of these shapes, 313 of them slower (below 0.9x; 231 below 0.8x,
 * worst 0.15x), with three causes:
 * - a vector, for which the old dispatcher calls FLINT's nmod_poly_mat_mul,
 *   much faster than its rules for other thin shapes: two slices make a
 *   product with two columns, geometric mean 0.85x (0.64x for inner
 *   dimension 8), and lenshort 8 at 60 bits gave 0.43x to 0.56x;
 * - nthin above k/4, where there are few slices: the transforms of the
 *   columns of the long operand and of the result, and the pointwise
 *   products, grow by up to 1.5x, the transforms of the short operand
 *   remain the main gain;
 * - lenshort = 2 with nthin above k/8 (slices of length 4).
 * With that first rule, on the same data: 925 shapes, 32 below 0.9x, 9 below
 * 0.8x (worst 0.69x), 526 above 1.5x, geometric mean of the ratios 2.1x;
 * each condition matters: without it, 25 to 54 of the shapes are below
 * 0.8x. A second pass with that rule in the library (the shapes of
 * smaller cost): 895 shapes, 38 below 0.9x, 10 below 0.8x (worst 0.61x;
 * reproducible: 8x64 by 64x16 of lengths 128 and 8192 at 50 and 60 bits,
 * 0.62x to 0.71x), 498 above 1.5x, geometric mean 2.06x; on 200 shapes
 * outside the rule, i.e. the same code, the ratios ranged from 0.71 to 1.51
 * (10 below 0.8x: the noise of the machine).
 *
 * Middle products, same protocol, through nmod_poly_mat_mulmid: short
 * operand 16x16 to 128x128, 16x128 and 128x16, nthin in {1, 2, k/4, k/2, k,
 * 2k}, lenshort in {8, 16, 32, 128} (and 4 at 60 bits), lenlong / lenshort
 * in {2, 4, 8, 64}, windows [0, lenlong) and [lenlong / 2, lenlong) for the
 * long operand of length lenlong, on either side; the balanced shapes
 * (nlo = L, len1 = L + 1, len2 = 2 L) were checked not to enter the rule.
 * The rule first tried (window, lenshort, dimensions) took 785 shapes of a
 * first pass at 30 and 50 bits, 44 below 0.8x (worst 0.49x), most of them
 * with nthin >= k (geometric mean 0.72x for nthin = 2k, lenshort = 128).
 * With nthin <= k/2 added, a second pass took 2302 shapes, 112 below 0.8x
 * (worst 0.30x), most with a window of 32 or 64 coefficients, where the
 * other routines (Vandermonde, products of coefficients) are fast and the
 * slices do not pay. With the window of at least 128 coefficients: 1582
 * shapes, 78 below 0.9x, 29 below 0.8x (worst 0.58x), 974 above 1.5x,
 * geometric mean 2.24x (on 200 shapes outside the rule, the ratios ranged
 * from 0.84 to 1.16). Requiring four slices instead of a minimal window
 * would leave 40 shapes below 0.8x and lose 241 of those above 1.5x. On a
 * second measurement of these 29 shapes, 11 stay below 0.8x (down to
 * 0.67x), left for the fit on several machines: a short operand 128x16 or
 * 16x128 with lenshort = 128 and 2 to 4 slices; 1x16 by 16x16 at 60 bits
 * with lenshort 4 to 8; a short operand 16x128 with nthin = k/2. */
#ifndef NMOD_POLY_MAT_SLICES_LENGTH_FACTOR
# define NMOD_POLY_MAT_SLICES_LENGTH_FACTOR 2
#endif
#ifndef NMOD_POLY_MAT_MUL_SLICES_LENGTH_FACTOR_LARGE
# define NMOD_POLY_MAT_MUL_SLICES_LENGTH_FACTOR_LARGE 1
#endif
#ifndef NMOD_POLY_MAT_MUL_SLICES_VEC_LENGTH_FACTOR
# define NMOD_POLY_MAT_MUL_SLICES_VEC_LENGTH_FACTOR 1
#endif
#ifndef NMOD_POLY_MAT_SLICES_MIN_COUNT
# define NMOD_POLY_MAT_SLICES_MIN_COUNT 2
#endif
#ifndef NMOD_POLY_MAT_MUL_SLICES_RATIO
# define NMOD_POLY_MAT_MUL_SLICES_RATIO 2
#endif
#ifndef NMOD_POLY_MAT_MUL_SLICES_DIM
# define NMOD_POLY_MAT_MUL_SLICES_DIM 8
#endif
#ifndef NMOD_POLY_MAT_MUL_SLICES_THIN
# define NMOD_POLY_MAT_MUL_SLICES_THIN 2
#endif
#ifndef NMOD_POLY_MAT_MUL_SLICES_LEN
# define NMOD_POLY_MAT_MUL_SLICES_LEN 4
#endif
#ifndef NMOD_POLY_MAT_MUL_SLICES_THIN_SHORT
# define NMOD_POLY_MAT_MUL_SLICES_THIN_SHORT 16
#endif
#ifndef NMOD_POLY_MAT_MUL_SLICES_VEC_DIM
# define NMOD_POLY_MAT_MUL_SLICES_VEC_DIM 16
#endif
#ifndef NMOD_POLY_MAT_MUL_SLICES_VEC_COUNT
# define NMOD_POLY_MAT_MUL_SLICES_VEC_COUNT 4
#endif
#ifndef NMOD_POLY_MAT_MUL_SLICES_VEC_LEN
# define NMOD_POLY_MAT_MUL_SLICES_VEC_LEN 4
#endif
#ifndef NMOD_POLY_MAT_MUL_SLICES_VEC_LEN_LARGE
# if defined(__aarch64__)
#  define NMOD_POLY_MAT_MUL_SLICES_VEC_LEN_LARGE 4
# else
#  define NMOD_POLY_MAT_MUL_SLICES_VEC_LEN_LARGE 16
# endif
#endif
#ifndef NMOD_POLY_MAT_MULMID_SLICES_LEN
# define NMOD_POLY_MAT_MULMID_SLICES_LEN 8
#endif
#ifndef NMOD_POLY_MAT_MULMID_SLICES_LEN_LARGE
# define NMOD_POLY_MAT_MULMID_SLICES_LEN_LARGE 4
#endif
#ifndef NMOD_POLY_MAT_MULMID_SLICES_LEN_ROWS
# define NMOD_POLY_MAT_MULMID_SLICES_LEN_ROWS 4
#endif
#ifndef NMOD_POLY_MAT_MULMID_SLICES_LEN_ROWS_LARGE
# define NMOD_POLY_MAT_MULMID_SLICES_LEN_ROWS_LARGE 2
#endif
#ifndef NMOD_POLY_MAT_MULMID_SLICES_DIM
# define NMOD_POLY_MAT_MULMID_SLICES_DIM 8
#endif
#ifndef NMOD_POLY_MAT_MULMID_SLICES_THIN
# define NMOD_POLY_MAT_MULMID_SLICES_THIN 2
#endif
#ifndef NMOD_POLY_MAT_MULMID_SLICES_MIN_WINDOW
# define NMOD_POLY_MAT_MULMID_SLICES_MIN_WINDOW 128
#endif
#ifndef NMOD_POLY_MAT_MULMID_SLICES_VIA_MUL
# define NMOD_POLY_MAT_MULMID_SLICES_VIA_MUL 0
#endif
#ifndef NMOD_POLY_MAT_MULMID_SLICES_LOW_VIA_MUL
# define NMOD_POLY_MAT_MULMID_SLICES_LOW_VIA_MUL 1
#endif

/* the slice length of the products by slices (see above) */
static inline slong
_nmod_poly_mat_mul_slices_length(slong lenshort, slong lenlong, slong nthin, slong k,
                                 ulong modulus)
{
    const slong c = (nthin == 1) ? NMOD_POLY_MAT_MUL_SLICES_VEC_LENGTH_FACTOR
                    : ((FLINT_BIT_COUNT(modulus) <= NMOD_POLY_MAT_MULMID_COEFFS_BITS)
                       ? NMOD_POLY_MAT_SLICES_LENGTH_FACTOR
                       : NMOD_POLY_MAT_MUL_SLICES_LENGTH_FACTOR_LARGE);
    const slong d = c * lenshort;
    const slong dk = (nthin * lenlong + k - 1) / FLINT_MAX(k, 1);
    return FLINT_MAX(FLINT_MAX(d, dk), 1);
}

/* the slice length of the middle products by slices (see above) */
static inline slong
_nmod_poly_mat_mulmid_slices_length(slong lenshort)
{
    return FLINT_MAX(NMOD_POLY_MAT_SLICES_LENGTH_FACTOR * lenshort, 1);
}

/* the rule of nmod_poly_mat_multiply (see above) for a long operand on a
 * given side, the short operand having dimensions sdim1 and sdim2: the slice
 * length, or 0 */
static inline slong
_nmod_poly_mat_mul_slices_wanted_side(slong lenshort, slong lenlong,
                                      slong sdim1, slong sdim2,
                                      slong nthin, slong k, ulong modulus)
{
    const slong sdim = FLINT_MIN(sdim1, sdim2);
    slong d, e;

    if (lenlong < NMOD_POLY_MAT_MUL_SLICES_RATIO * lenshort
        || sdim < NMOD_POLY_MAT_MUL_SLICES_DIM
        || k < NMOD_POLY_MAT_MUL_SLICES_THIN * nthin
        || (lenshort < NMOD_POLY_MAT_MUL_SLICES_LEN
            && k < NMOD_POLY_MAT_MUL_SLICES_THIN_SHORT * nthin))
        return 0;

    d = _nmod_poly_mat_mul_slices_length(lenshort, lenlong, nthin, k, modulus);
    e = (lenlong + d - 1) / d;
    if (e < NMOD_POLY_MAT_SLICES_MIN_COUNT)
        return 0;

    if (nthin == 1
        && (sdim < NMOD_POLY_MAT_MUL_SLICES_VEC_DIM
            || e < NMOD_POLY_MAT_MUL_SLICES_VEC_COUNT
            || lenshort < ((FLINT_BIT_COUNT(modulus) <= NMOD_POLY_MAT_MULMID_COEFFS_BITS)
                           ? NMOD_POLY_MAT_MUL_SLICES_VEC_LEN
                           : NMOD_POLY_MAT_MUL_SLICES_VEC_LEN_LARGE)))
        return 0;

    return d;
}

/* the rule of nmod_poly_mat_multiply (see above), for len1, len2 >= 1: the
 * slice length d if the product goes by slices, with *rows = 0 for slices of
 * the columns of the right operand and 1 for the rows of the left one;
 * otherwise 0 */
static inline slong
_nmod_poly_mat_mul_slices_wanted(int * rows, slong m, slong k, slong n,
                                 slong len1, slong len2, ulong modulus)
{
    *rows = (len2 < len1);
    if (*rows)
        return _nmod_poly_mat_mul_slices_wanted_side(len2, len1, k, n, m, k, modulus);
    return _nmod_poly_mat_mul_slices_wanted_side(len1, len2, m, k, n, k, modulus);
}

/* the rule of _nmod_poly_mat_mulmid (see above), for len1, len2 >= 1 and
 * nlo < nhi: the slice length d if the middle product goes by slices, with
 * *rows as above; otherwise 0 */
static inline slong
_nmod_poly_mat_mulmid_slices_wanted(int * rows, slong m, slong k, slong n,
                                    slong len1, slong len2, slong nlo, slong nhi,
                                    ulong modulus)
{
    const slong lenshort = FLINT_MIN(len1, len2);
    const int small = (FLINT_BIT_COUNT(modulus) <= NMOD_POLY_MAT_MULMID_COEFFS_BITS);
    const slong d = _nmod_poly_mat_mulmid_slices_length(lenshort);
    slong minlen;

    nhi = FLINT_MIN(nhi, len1 + len2 - 1);
    *rows = (len2 < len1);
    if (*rows)
        minlen = small ? NMOD_POLY_MAT_MULMID_SLICES_LEN_ROWS
                       : NMOD_POLY_MAT_MULMID_SLICES_LEN_ROWS_LARGE;
    else
        minlen = small ? NMOD_POLY_MAT_MULMID_SLICES_LEN
                       : NMOD_POLY_MAT_MULMID_SLICES_LEN_LARGE;
    if (lenshort < minlen || nhi - nlo < NMOD_POLY_MAT_SLICES_MIN_COUNT * d
        || nhi - nlo < NMOD_POLY_MAT_MULMID_SLICES_MIN_WINDOW)
        return 0;
    if ((*rows ? FLINT_MIN(k, n) : FLINT_MIN(m, k)) < NMOD_POLY_MAT_MULMID_SLICES_DIM
        || k < NMOD_POLY_MAT_MULMID_SLICES_THIN * (*rows ? m : n))
        return 0;
    return d;
}

/* whether a middle product by slices goes by form (b), through the product
 * by slices, rather than by form (a) (see above) */
static inline int
_nmod_poly_mat_mulmid_slices_via_mul(slong len1, slong len2, slong nlo)
{
    return NMOD_POLY_MAT_MULMID_SLICES_VIA_MUL
           || (NMOD_POLY_MAT_MULMID_SLICES_LOW_VIA_MUL
               && nlo < FLINT_MIN(len1, len2) - 1);
}

/* ------------------------------------------------------------------------ */
/* a few functions to help tests/profiles be more complete                  */
/* ------------------------------------------------------------------------ */

/* Same as nmod_poly_mat_set_trunc_from_mat_poly, with explicit control over
 * the block kernel and the loop schedule of the underlying transposition.
 *
 * `kern` is one of NMOD_MAT_POLY_CONV_{SCALAR,VEC4,VEC8} (see
 * nmod_mat_poly_extra/impl.h); any other value selects the default, narrowed
 * if its block does not fit inside the problem.
 *
 * `dmaj` is 1 for the entry-major schedule (the stores into the output
 * polynomials are long sequential streams) and 0 for the coefficient-major
 * one (the loads from the input matrices are long sequential streams); any
 * other value (e.g. -1) selects the default.  Note that the two schedules
 * carry the opposite names in the other direction: `dmaj` always means
 * "sweep the destination rows sequentially". */
void _nmod_poly_mat_set_trunc_from_mat_poly(nmod_poly_mat_t pmat,
                                            const nmod_mat_poly_t matp,
                                            slong order,
                                            int kern,
                                            int dmaj);

/* Same as _nmod_poly_mat_mul_geometric_precomp, with the soft bound (in
 * bytes) on the memory used for the constant matrices given explicitly;
 * 0 selects the default. Below the bound the product is performed in one
 * go, above it the rows of A and then the columns of B are processed by
 * groups. Exposed so that the tests can exercise the grouping at sizes
 * that do not need hundreds of megabytes. */
void _nmod_poly_mat_mul_geometric_precomp_bounded(nmod_poly_mat_t res,
                                          const nmod_poly_mat_t pmat1, slong len1,
                                          const nmod_poly_mat_t pmat2, slong len2,
                                          nmod_geometric_progression_t G,
                                          ulong membytes);

/* Same for the middle product _nmod_poly_mat_mulmid_geometric_precomp. */
void _nmod_poly_mat_mulmid_geometric_precomp_bounded(nmod_poly_mat_t res,
                                             const nmod_poly_mat_t pmat1, slong len1,
                                             const nmod_poly_mat_t pmat2, slong len2,
                                             slong nlo, slong nhi,
                                             nmod_geometric_progression_t G,
                                             ulong membytes);

/* Same as _nmod_poly_mat_mulmid_sd_fft_direct and
 * _nmod_poly_mat_mulmid_sd_fft_matmul, with the soft bound (in bytes) on the
 * memory used for the transforms given explicitly; 0 selects the default.
 * Exposed so that the tests can exercise the grouping of rows and columns. */
void _nmod_poly_mat_mulmid_sd_fft_direct_bounded(nmod_poly_mat_t res,
                                        const nmod_poly_mat_t pmat1, slong len1,
                                        const nmod_poly_mat_t pmat2, slong len2,
                                        slong nlo, slong nhi, ulong membytes);
void _nmod_poly_mat_mulmid_sd_fft_matmul_bounded(nmod_poly_mat_t res,
                                        const nmod_poly_mat_t pmat1, slong len1,
                                        const nmod_poly_mat_t pmat2, slong len2,
                                        slong nlo, slong nhi, ulong membytes);

/* Precomputed transforms of a right operand for the middle products of
 * mul_sd_fft_direct.c (see nmod_poly_mat_mulmid_precomp_right_init in
 * nmod_poly_mat_multiply.h): the plan for the window [nlo, nhi) of products
 * A * B with A having entries of length at most lenA and B (fixed) entries
 * of length at most lenB, and the transforms of B. Returns NULL if
 * PML_HAVE_MACHINE_VECTORS is not set, if the plan fails, if the arguments
 * are degenerate (B with no row or column, lenA or lenB not positive, empty
 * window, nhi > lenA + lenB - 1), or if the transforms would take more than
 * maxbytes bytes (0: no bound). B is not used after the call. The product
 * computes the window [nlo, nhi') of A * B, for nlo < nhi' <= nhi, into C
 * (A->r x B->c, not aliasing A); A must have B->r columns and entries of
 * length at most lenA. */
void * _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right_init(const nmod_poly_mat_t B,
                                                              slong lenA, slong lenB,
                                                              slong nlo, slong nhi,
                                                              ulong maxbytes);
void _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right(nmod_poly_mat_t C,
                                                       const nmod_poly_mat_t A,
                                                       const void * pre, slong nhi);
void _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right_clear(void * pre);

/* ------------------------------------------------------------------------ */
/* middle products of the fft_small based multiplications                   */
/* ------------------------------------------------------------------------ */

#if PML_HAVE_MACHINE_VECTORS

#include <flint/fft_small.h>

/*
    Whether the fft_small plans of the routines below use a single transform
    (np == 1) rather than several CRT primes, for transforms of depth about
    `depth` and a bound len_bound on the number of products accumulated onto
    one coefficient (k * min(lenA, lenB) for an inner dimension k). This
    follows the choice made in fft_small_plan_init_nmod:
    - the direct transform modulo p, which these plans force whenever p
      allows it (see _sd_fft_mulmid_plan_init): p of at least 20 bits and
      fft_small_prime_supports_depth (p of at most 50 bits satisfying the
      bounds of its modular multiplication, 2^max(depth, 4) dividing p - 1);
      primality is not checked, it is left to the plan;
    - otherwise, a single CRT prime of the context when it is large enough,
      at least len_bound * 2^(2 * bits(p)): typically for p below 20 bits
      and products that are not too long, where the direct transform has
      nothing to gain (a single transform is used anyway).
    Used by the dispatch of nmod_poly_mat_multiply and _nmod_poly_mat_mulmid.
*/
static inline int _pml_fft_small_single_transform(ulong modn, ulong depth,
                                                  ulong len_bound)
{
    const flint_bitcnt_t modbits = FLINT_BIT_COUNT(modn);
    const mpn_ctx_struct * R;

    if (modbits >= 20 && fft_small_prime_supports_depth(modn, depth))
        return 1;

    R = get_default_mpn_ctx();
    return flint_mpn_cmp_ui_2exp(crt_data_prod_primes(R->crts),
                                 R->crts[0].coeff_len,
                                 len_bound, 2 * modbits) >= 0;
}

/*
    Middle products by transposition, shared by mul_sd_fft_direct.c and
    mul_sd_fft_matmul.c (only with PML_HAVE_MACHINE_VECTORS).

    The window [nlo, nhi) of the product of s, of length sn, and l is the
    transposed product (see _nmod_poly_mul_tr_mpn_ctx in FLINT's
    fft_small/nmod_poly_mul.c)

        z[j] = sum_{i < sn} rev_sn(s)[i] * g[i + j],     0 <= j < nhi - nlo,

    where g = x^(sn - 1 - nlo) * l, the negative powers dropped, is read on
    its first gn = nhi - nlo + sn - 1 coefficients. Indeed rev_sn(s)[i] =
    s[sn - 1 - i] and g[i + j] = l[nlo + j - (sn - 1 - i)], so that z[j] is
    the coefficient nlo + j of s*l. The transposed product costs a product
    of lengths sn and nhi - nlo: its transforms have length about gn, against
    about lenA + lenB - 1 (or a power of two N fitting the window, see
    mul_sd_fft_direct.c) for the window of the full product.

    For matrices, with s the side of the shorter entries (sn = min(lenA,
    lenB)), only the two ends of the pipeline change:

        - the entries of the s side are reversed to length sn and
          transformed forward, as in a product (fft_small_fft_nmod);
        - the entries of the other side are shifted into g and sent through
          the transpose of the inverse transform (fft_small_ifft_tr_nmod),
          at the full truncation ztrunc;
        - the pointwise matrix products, and the normalization factor folded
          into the transforms of B, are unchanged: by linearity the
          transposed products accumulate over the inner dimension exactly as
          the products do;
        - each entry of C is sent through the transpose of the forward
          transform (fft_small_fft_tr), truncated to the coefficients
          wanted, and exported from [0, nhi - nlo).

    The ranges agree with the ones the kernels expect: fft_small_ifft_tr_nmod
    produces entries in (-3n, 3n) as fft_small_fft_nmod does, and
    fft_small_fft_tr accepts entries in (-2n, 2n) as fft_small_ifft does.
    The number of primes is unchanged too: each coefficient of C is still a
    sum of at most k * sn products of two residues.

    The transposed product is used only when its transform is strictly
    shorter than the one of the window of the full product, as computed by
    the window selection of both plans (this is the rule of FLINT's
    _nmod_poly_mulmid_fft_small); at equal length the window is kept, since
    it spares the reversals and the shifts. It is never shorter for a full
    product (then gn >= lenA + lenB - 1).
*/

typedef struct
{
    int on;         /* whether the transposed product is used */
    int revA;       /* if on: 1 if A is the reversed side s, 0 if B is */
    slong sn;       /* the reversal length, min(lenA, lenB) */
    slong lead;     /* sn - 1 - nlo: g = x^lead * l (lead < 0: drop -lead) */
    slong gn;       /* nhi - nlo + sn - 1: the length of g that is read */
}
_sd_fft_tr_struct;

/*
    Initialize the plan of the window [nlo, nhi) of the product of entries
    of lengths at most lenA and lenB, or of the transposed product when its
    transform is strictly shorter, and fill tr accordingly. Returns 0 if
    fft_small_plan_init_nmod fails, which needs a bound
    len_bound = k * min(lenA, lenB) beyond the capacity of the eight primes.

    The direct single-prime transform modulo p is forced whenever p allows
    it (direct_len = UWORD_MAX): its setup cost, proportional to the
    transform length, is amortized over the m*k + k*n + m*n transforms of a
    matrix product, unlike in a single polynomial product.

    xtrunc_max, the largest truncation an operand is transformed with, only
    matters to the window plan for the wraparound test (operands must fit in
    the cyclic length). Below one block the operands are transformed at the
    full transform length (see _fft_small_op_trunc), so their length itself
    is what must fit; for a plain product this makes no difference and the
    historical value is kept. The transposed plan has no wraparound (its
    window starts at 0), and takes the value of _nmod_poly_mul_tr_mpn_ctx.
*/
static inline int _sd_fft_mulmid_plan_init(fft_small_plan_t P, _sd_fft_tr_struct * tr,
                                           mpn_ctx_struct * R,
                                           slong lenA, slong lenB, slong nlo, slong nhi,
                                           ulong len_bound, nmod_t mod)
{
    const ulong zn = (ulong) lenA + lenB - 1;
    const ulong lmax = n_max(lenA, lenB);
    const ulong xtrunc_max = (nlo == 0 || lmax >= BLK_SZ)
                             ? n_max(n_round_up(lenA, BLK_SZ), n_round_up(lenB, BLK_SZ))
                             : lmax;
    const slong sn = FLINT_MIN(lenA, lenB);
    const ulong mm = (ulong) (nhi - nlo);
    const ulong gn = (ulong) sn + mm - 1;
    const ulong xtrunc_tr = n_max(_fft_small_len_trunc((ulong) sn),
                                  _fft_small_len_trunc(mm));

    tr->on = 0;
    tr->revA = 0;
    tr->sn = sn;
    tr->lead = sn - 1 - nlo;
    tr->gn = (slong) gn;

    if (gn < zn)
    {
        fft_small_plan_t Pw, Pt;
        _fft_small_plan_set_window_nmod(Pw, nlo, nhi, zn, xtrunc_max);
        _fft_small_plan_set_window_nmod(Pt, 0, mm, gn, xtrunc_tr);
        tr->on = (Pt->ztrunc < Pw->ztrunc);
    }

    if (tr->on)
    {
        tr->revA = (lenA <= lenB);
        return fft_small_plan_init_nmod(P, R, 0, mm, gn, xtrunc_tr, len_bound,
                                        2 * NMOD_BITS(mod), mod, UWORD_MAX);
    }

    return fft_small_plan_init_nmod(P, R, nlo, nhi, zn, xtrunc_max, len_bound,
                                    2 * NMOD_BITS(mod), mod, UWORD_MAX);
}

/* number of words of the scratch the two transforms below need */
static inline ulong _sd_fft_tr_scratch_len(const _sd_fft_tr_struct * tr)
{
    return tr->on ? (ulong) tr->gn : 0;
}

/* forward transform of the entry pol (assumed nonzero) of the reversed
   side, reversed to length sn, into X; t is scratch of gn >= sn words */
static inline void _sd_fft_tr_fft_rev(fft_small_op_t X, ulong * t,
                                      const nmod_poly_struct * pol,
                                      const _sd_fft_tr_struct * tr,
                                      nmod_t mod, const fft_small_plan_t P)
{
    _nmod_poly_reverse(t, pol->coeffs, pol->length, tr->sn);
    fft_small_fft_nmod(X, t, tr->sn,
                       n_min(_fft_small_op_trunc((ulong) tr->sn, P), P->ztrunc),
                       mod, P);
}

/* whether the shift g of an entry of length len of the other side is zero:
   then its transform is zero, and nothing is computed */
static inline int _sd_fft_tr_shift_is_zero(slong len, const _sd_fft_tr_struct * tr)
{
    return (len == 0) || (tr->lead < 0 && len <= -tr->lead);
}

/* the transpose of the inverse transform of the shift g of the entry pol of
   the other side, assumed not to be zero, into X; t is scratch of gn
   words, used only when zeros have to be prepended */
static inline void _sd_fft_tr_ifft_tr_shift(fft_small_op_t X, ulong * t,
                                            const nmod_poly_struct * pol,
                                            const _sd_fft_tr_struct * tr,
                                            nmod_t mod, const fft_small_plan_t P)
{
    const slong len = pol->length;

    if (tr->lead <= 0)
    {
        const slong off = -tr->lead;
        fft_small_ifft_tr_nmod(X, pol->coeffs + off,
                               FLINT_MIN(len - off, tr->gn), mod, P);
    }
    else
    {
        /* gn - lead = nhi > 0 */
        const slong glen = FLINT_MIN(len, tr->gn - tr->lead);
        _nmod_vec_zero(t, tr->lead);
        _nmod_vec_set(t + tr->lead, pol->coeffs, glen);
        fft_small_ifft_tr_nmod(X, t, tr->lead + glen, mod, P);
    }
}

/* the coefficients [0, zn) of a transposed product from its pointwise
   product X (domain FFT_SMALL_OP_PRODUCT), 0 < zn <= nhi - nlo; z receives
   zn coefficients */
static inline void _sd_fft_tr_export(ulong * z, slong zn, fft_small_op_t X,
                                     nmod_t mod, const fft_small_plan_t P)
{
    fft_small_fft_tr(X, n_min(_fft_small_op_trunc((ulong) zn, P), P->ztrunc), P);
    fft_small_export_nmod_range(z, X, 0, zn, mod, P);
}

#endif  /* PML_HAVE_MACHINE_VECTORS */

#endif  /* NMOD_POLY_MAT_EXTRA_IMPL_H */
