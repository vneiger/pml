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
#include "nmod_poly_mat_forms.h"  /* for poly_mat_form_t */

/* Values written by make tune (src/nmod_poly_mat_extra/tune/params.h,
   generated, empty unless tuned): they take precedence over the defaults
   below, which are all under #ifndef. The knobs are listed in
   tune/knobs.def; see src/tune/pml_tune.h. (Not with
   PML_TUNE_DEFAULTS_ONLY: src/tune/pml_tune_family.c reads the defaults.) */
#ifndef PML_TUNE_DEFAULTS_ONLY
# include "nmod_poly_mat_extra/tune/params.h"
#endif

/* Whether nmod_mat_mul has FLINT's AVX512-IFMA kernel, which mirrors
   NMOD_MAT_HAVE_MUL_U52 in FLINT's src/nmod_mat/impl.h (PML is assumed to
   be compiled for the same ISA as FLINT). The cost of nmod_mat_mul -- what
   the Vandermonde routines and sd_fft_matmul spend their time in -- relative
   to the fft_small transforms differs by up to 2x with and without it. */
#if defined(__AVX512F__) && defined(__AVX512DQ__) && defined(__AVX512IFMA__)
# define PML_NMOD_MAT_MUL_IFMA 1
#else
# define PML_NMOD_MAT_MUL_IFMA 0
#endif

/* Three families of defaults for the dispatch tables of
   nmod_poly_mat_multiply and nmod_poly_mat_mulmid (below): PML_FAMILY is 0
   with the IFMA kernel of nmod_mat_mul, 1 on aarch64, 2 otherwise (x86
   without that kernel, AVX-512 or not), and PML_FAMILY_DEFAULT(ifma,
   aarch64, other) is the default for the family of the build. The tuning
   build also reads the defaults of the other families
   (src/tune/pml_tune_family.c), from which make tune starts its search as
   well. PML_FAMILY can be set by hand,
   e.g. -DPML_FAMILY=2. */
#ifndef PML_FAMILY
# if PML_NMOD_MAT_MUL_IFMA
#  define PML_FAMILY 0
# elif defined(__aarch64__)
#  define PML_FAMILY 1
# else
#  define PML_FAMILY 2
# endif
#endif
#define PML_FAMILY_DEFAULT(ifma, aarch64, other) \
    (PML_FAMILY == 0 ? (ifma) : PML_FAMILY == 1 ? (aarch64) : (other))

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

/* view = the e slices of each column of pmat (r x c), side by side: the
 * r x (e c) matrix with, for 0 <= j < e,
 *     view[i, b e + j] = (pmat[i, b] mod x^min(s + j d + l, h)) div x^(s + j d),
 * i.e. slices of length at most l, starting every d coefficients from s, cut
 * at h (s >= 0, d >= 1; they overlap if l > d). With s = 0, l = d, h = len and
 * e = ceil(len / d), this is nmod_poly_mat_expand_columns with all orders
 * len, without copying coefficients. */
void _nmod_poly_mat_view_init_slices_columns(nmod_poly_mat_t view,
                                             const nmod_poly_mat_t pmat,
                                             slong e, slong s, slong d,
                                             slong l, slong h);

/* The same for the rows: the (e r) x c matrix with
 *     view[a e + j, t] = (pmat[a, t] mod x^min(s + j d + l, h)) div x^(s + j d)
 * (nmod_poly_mat_expand_rows for s = 0, l = d). */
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

/* R[i] = P(z q^i) E[i] for 0 <= i < npts, q = r^2, by blocks of s >= 1
 * consecutive points (the last block may be shorter). On each block, the
 * values E[i] are interpolated, the interpolants are multiplied by P, and the
 * product is evaluated at the points of the block. The interpolants of about
 * 2 max(m, k) / n blocks are put side by side and multiplied by P at once.
 * Per block, this interpolates k n entries at s points and evaluates m n
 * entries of length at most deg(P) + s.
 * P is m x k, E[i] is k x n and R[i] is m x n (initialized, possibly windows;
 * R must not alias E). Requires z and r nonzero and 1, q, ...,
 * q^(min(s, npts) - 1) pairwise distinct. (interpolant_basis_geometric.c) */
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

/* Block length of the residual by blocks in pmintbasis_geometric
 * (_nmod_poly_mat_evaluate_mul_geometric_blocks), tried before the rule
 * above: s = c (deg + 1) for deg = deg(P1), with
 * c = NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_FACTOR, if
 * - K n <= m, K = NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_COLUMNS: with few
 *   columns, the blocks multiply P1 by about m/2 columns, instead of
 *   evaluating its m^2 entries at the d2 points;
 * - deg + 1 >= NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_LEN (_LARGE above
 *   NMOD_POLY_MAT_MULMID_COEFFS_BITS bits): for smaller degrees, the
 *   coefficients path is faster;
 * - the d2 points of the node hold at least B blocks, B s <= d2, with
 *   B = NMOD_POLY_MAT_PMINTBASIS_GEOMETRIC_BLOCKS_MIN_COUNT (_LARGE above
 *   NMOD_POLY_MAT_MULMID_COEFFS_BITS bits).
 * Returns s, or 0 if a condition fails.
 *
 * Fitted 2026-12-11 on Zen 4, Ice Lake, Cascade Lake and Apple M4 Max, on
 * 1164 shapes of the residual step (30-, 50- and 60-bit primes, block factors
 * 1, 2 and 4): the rule takes 1.10 times the time of the fastest of the three
 * methods on average up to 52 bits and 1.09 above, against 1.51 and 1.64 for
 * the choice between coefficients and evaluations alone. Details in the
 * commit messages that introduced and fitted this rule. */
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

/* The largest order d such that a node of order d of pmbasis or pmintbasis,
 * with m rows and n columns (conditions per point), is a Krylov leaf for the
 * cutoff `cutoff` (D = n d in _nmod_poly_mat_krylov_wanted); 0 if there is
 * none. The test holds at order 1 and fails above cutoff m / n: binary search
 * with the test itself. */
static inline slong
_nmod_poly_mat_krylov_max_order(slong m, slong n, double cutoff)
{
    slong lo, hi;

    if (!_nmod_poly_mat_krylov_wanted(m, n, n, cutoff))
        return 0;

    lo = 1;
    hi = (slong) (cutoff * (double) m / (double) n) + 1;
    while (hi - lo > 1)
    {
        const slong mid = lo + (hi - lo) / 2;
        if (_nmod_poly_mat_krylov_wanted(m, n, n * mid, cutoff))
            lo = mid;
        else
            hi = mid;
    }
    return lo;
}

/* Cap of the base-case thresholds of pmbasis, pmintbasis and
 * pmintbasis_geometric at oK, the largest order of a Krylov leaf with the
 * default cutoff _nmod_poly_mat_pmbasis_krylov_cutoff(m). A node of order
 * between oK and the threshold otherwise runs the base case on its whole
 * order, whereas splitting it gives Krylov leaves. When the cap applies:
 *   1: with AVX-512 (F and DQ, as FLINT's kernels): 32 n <= m, m >= 64 and
 *      modulus < 2^52;
 *   2: on aarch64: 16 n <= m and m >= 64, or n = 1 and m >= 32;
 *   3: otherwise (x86 without AVX-512, other targets): 16 n <= m, m >= 64;
 *   0: never.
 * Measured (Dec 2026) on Zen 4 and Ice Lake (AVX-512 with IFMA), Cascade
 * Lake (AVX-512 without IFMA), Meteor Lake (AVX2 only) and Apple M4, at the
 * orders where the threshold decides, moduli of 30, 50 and 60 bits (51 to
 * 53 bits for the bound 2^52), as the time over the best of T, T/2, T/4 and
 * min(T, oK); uncapped -> capped, n >= 2: 1.040-1.054 -> 1.008-1.018 on the
 * AVX-512 machines, 1.128 -> 1.014 on Meteor Lake, 1.246 -> 1.023 on the
 * M4. With AVX-512 the uncapped threshold is the best from 2^52 on, which
 * the other two do not show. With n = 1, the cap loses for m < 64 with
 * AVX-512 (1.05 to 1.48 per m) and wins on the M4 (1.35 to 1.69 at 30 bits).
 * Callers with another Krylov cutoff pass their threshold explicitly. */
#ifndef NMOD_POLY_MAT_PMBASIS_THRESHOLD_CAP
# if defined(__AVX512F__) && defined(__AVX512DQ__)
#  define NMOD_POLY_MAT_PMBASIS_THRESHOLD_CAP 1
# elif defined(__aarch64__)
#  define NMOD_POLY_MAT_PMBASIS_THRESHOLD_CAP 2
# else
#  define NMOD_POLY_MAT_PMBASIS_THRESHOLD_CAP 3
# endif
#endif

static inline slong
_nmod_poly_mat_pmbasis_threshold_cap(slong thres, slong m, slong n, ulong modulus)
{
    int cap;

    if (n < 1)
        return thres;
#if NMOD_POLY_MAT_PMBASIS_THRESHOLD_CAP == 1
    cap = (32 * n <= m && m >= 64 && FLINT_BIT_COUNT(modulus) <= 52);
#elif NMOD_POLY_MAT_PMBASIS_THRESHOLD_CAP == 2
    (void) modulus;
    cap = (16 * n <= m && (m >= 64 || (n == 1 && m >= 32)));
#elif NMOD_POLY_MAT_PMBASIS_THRESHOLD_CAP == 3
    (void) modulus;
    cap = (16 * n <= m && m >= 64);
#else
    (void) modulus;
    cap = 0;
#endif
    if (!cap)
        return thres;
    return FLINT_MAX(1, FLINT_MIN(thres,
                _nmod_poly_mat_krylov_max_order(m, n, _nmod_poly_mat_pmbasis_krylov_cutoff(m))));
}

/* The order up to which pmbasis calls mbasis directly (its base case), for
 * an m x n input modulo `modulus`; the base cases then have orders from
 * about half of it. With the mbasis that stores the rows as vectors of
 * coefficients, the base case pays off up to about 512 conditions n*order:
 * the threshold is 512/n, at least 32 (it was 32), except 192 for n = 2 (and
 * 512 for n = 0); then capped by _nmod_poly_mat_pmbasis_threshold_cap.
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
    slong thres;

    if (n <= 2)
        thres = (n <= 1) ? 512 : 192;
    else
        thres = FLINT_MAX(32, 512 / n);
    return _nmod_poly_mat_pmbasis_threshold_cap(thres, m, n, modulus);
}

/* The number of points up to which pmintbasis calls mintbasis directly, for
 * m x n matrices E_k modulo `modulus`: 1024/n, at least 32 and at most 512,
 * except 128 for m <= 2 and 256 for m = 3 (same measurements as above: 1.04
 * times the best threshold on average, at most 1.6; 32: 1.59 on average, at
 * most 4.0); then capped by _nmod_poly_mat_pmbasis_threshold_cap.
 * Provisional. */
static inline slong
_nmod_poly_mat_pmintbasis_threshold(slong m, slong n, ulong modulus)
{
    slong thres;

    if (m <= 3)
        thres = (m <= 2) ? 128 : 256;
    else
        thres = FLINT_MAX(32, FLINT_MIN(512, 1024 / FLINT_MAX(n, 1)));
    return _nmod_poly_mat_pmbasis_threshold_cap(thres, m, n, modulus);
}

/* The same for pmintbasis_geometric, whose recursion costs less (the
 * residual by evaluation at geometric points): the threshold of pmbasis
 * (capped as above), and at most 128 for m <= 4 (same measurements: 1.04
 * times the best threshold on average, at most 1.35; 32: 1.46 on average, at
 * most 3.8). Provisional. */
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

/* Krylov leaf of the congruence bases (congruence_basis.c): a node with
 * moduli of total degree D, mz nonzero rows of F and a shift of amplitude a
 * on these rows is solved by linear algebra if D <= c mz, with c the
 * Hermite value if a >= D, the spread value if a mz >= SPREAD D and the
 * modulus has at most SPREAD_BITS bits, and CUTOFF otherwise */
#ifndef NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_CUTOFF
# define NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_CUTOFF 6.0
#endif
#ifndef NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_CUTOFF_SPREAD
# define NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_CUTOFF_SPREAD 10.0
#endif
#ifndef NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_SPREAD
# define NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_SPREAD 2.0
#endif
#ifndef NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_CUTOFF_HERMITE
# define NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_CUTOFF_HERMITE 32.0
#endif
/* the spread value is for the moduli where nmod_mat_mul has its fast
 * kernel: up to 52 bits with the IFMA kernel (FLINT's nmod_mat_mul_u52),
 * up to 32 bits otherwise. Above, the spread value made the (0, 1, ...,
 * m-1) shift 1.02 to 1.10 of the best variant in geometric mean instead of
 * 1.01 to 1.04 (timings of Dec 2026: six machines at 60 bits, two without
 * IFMA at 40 and 50 bits); below, CUTOFF made it 1.08 to 1.15 instead of
 * 1.02 to 1.04 */
#ifndef NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_SPREAD_BITS
# if PML_NMOD_MAT_MUL_IFMA
#  define NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_SPREAD_BITS 52
# else
#  define NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_SPREAD_BITS 32
# endif
#endif

/* congruence bases, relations modulo polynomials (congruence_basis.c); F
 * is m x n with deg(F[:,j]) < deg(moduli[j]) and deg(moduli[j]) >= 1, m,
 * n >= 1; shift: input shift, then shift-row degree of the ordered weak
 * Popov basis P */
slong _nmod_poly_mat_congruence_basis_generic_level(const slong * shift, slong m, slong Dg);
slong _nmod_poly_mat_congruence_basis_approx(nmod_poly_mat_t P, slong * shift,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli, slong e0,
        const _nmod_poly_mat_relation_basis_dac_params_t prm);
void _nmod_poly_mat_congruence_basis_kernel(nmod_poly_mat_t P, slong * shift,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli);
void _nmod_poly_mat_congruence_basis_dac(nmod_poly_mat_t P, slong * shift,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli, slong nleaf,
        const _nmod_poly_mat_relation_basis_dac_params_t prm);
void _nmod_poly_mat_congruence_basis_krylov(nmod_poly_mat_t P, const slong * shift,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli);

/* nmod_poly_mat_congruence_basis (any F, any nonzero moduli) with a given
 * method, for tests and profiles: AUTO is nmod_poly_mat_congruence_basis; DAC
 * the divide and conquer with leaves of at most nleaf columns; APPROX and
 * KERNEL one call on all the columns; KRYLOV the Popov basis */
#define _NMOD_POLY_MAT_CONGRUENCE_BASIS_AUTO 0
#define _NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV 1
#define _NMOD_POLY_MAT_CONGRUENCE_BASIS_APPROX 2
#define _NMOD_POLY_MAT_CONGRUENCE_BASIS_DAC 3
#define _NMOD_POLY_MAT_CONGRUENCE_BASIS_KERNEL 4
void _nmod_poly_mat_congruence_basis_method(nmod_poly_mat_t P, slong * rdeg,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
        const slong * shift, poly_mat_form_t form, int method, slong nleaf);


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

/* Why slices: for A (m x k, length len1) times B (k x n, length len2) with
 * B much longer than A and few columns, the evaluation-based routines
 * transform the m k entries of A at the length of the product, about
 * len1 + len2, although A is short. Cutting each column of B into e slices
 * of length d, put side by side, gives one product of A by a k x (n e)
 * matrix of length d, at transform length about len1 + d; the pieces are
 * then added back with their overlaps. The slices are views of B, not
 * copies. By rows, symmetrically, for A much longer than B with few rows:
 * an (m e) x k matrix of slices times B.
 * The routines below are correct for any operands, but efficient only with
 * the long operand on their side. For a long vector, they use several times
 * the memory of FLINT's nmod_poly_mat_mul, which the dispatcher calls
 * otherwise (3 to 7 times on the few shapes measured, 2026-12). */

/* res = pmat1 * pmat2 by slices of length d >= 1 of the columns of pmat2,
 * whose entries have length at most len2: one product of pmat1 by the
 * k x (n e) matrix of slices, e = ceil(len2 / d), then
 * nmod_poly_mat_compress_columns. res may alias pmat1 or pmat2. */
void _nmod_poly_mat_mul_slices_columns(nmod_poly_mat_t res,
                                       const nmod_poly_mat_t pmat1,
                                       const nmod_poly_mat_t pmat2, slong len2,
                                       slong d);

/* res = pmat1 * pmat2 by slices of length d >= 1 of the rows of pmat1, whose
 * entries have length at most len1: one product of the (m e) x k matrix of
 * slices by pmat2, e = ceil(len1 / d), then nmod_poly_mat_compress_rows. res
 * may alias pmat1 or pmat2. */
void _nmod_poly_mat_mul_slices_rows(nmod_poly_mat_t res,
                                    const nmod_poly_mat_t pmat1, slong len1,
                                    const nmod_poly_mat_t pmat2,
                                    slong d);

/* Middle products res = (pmat1 * pmat2 mod x^nhi) div x^nlo by slices of
 * length d >= 1 of the long operand, with the contract of
 * _nmod_poly_mat_mulmid (entries of length at most len1 and len2, any
 * window, res may alias pmat1 or pmat2). Below, pmat1 is short, pmat2 is
 * long, nhi is reduced to len1 + len2 - 1 and L = nhi - nlo; the _rows
 * versions exchange the roles of the operands.
 *
 * (a) _nmod_poly_mat_mulmid_slices_columns/_rows: the window is cut into
 * e = ceil(L / d) pieces of length d. Piece j is a middle product of pmat1
 * by the slice of pmat2 of length d + len1 - 1 starting at
 * nlo + j d - (len1 - 1), at the window [len1 - 1, len1 - 1 + d). All pieces
 * come from one middle product of pmat1 by these overlapping slices side by
 * side. The slices are views of pmat2, except if nlo < len1 - 1: the first
 * slices then start at negative indices, and all slices are taken from a
 * shifted copy of pmat2 mod x^nhi.
 *
 * (b) _nmod_poly_mat_mulmid_mul_slices_columns/_rows: drop the coefficients of
 * pmat2 below nlo - (len1 - 1) and from nhi (a view), multiply by
 * _nmod_poly_mat_mul_slices_columns, and keep the window.
 *
 * Both transform at length about d + len1. (a) has fewer slices; (b) avoids
 * the copy of (a) for low windows. */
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

/* nmod_poly_mat_multiply and _nmod_poly_mat_mulmid without the slices, for
 * operands whose entries have length at most len1 and len2 (the rules use
 * these lengths). The routines by slices call them, so that a sliced
 * operand is never sliced again. */
void _nmod_poly_mat_multiply_dispatch(nmod_poly_mat_t res,
                                      const nmod_poly_mat_t pmat1, slong len1,
                                      const nmod_poly_mat_t pmat2, slong len2);

void _nmod_poly_mat_mulmid_dispatch(nmod_poly_mat_t res,
                                    const nmod_poly_mat_t pmat1, slong len1,
                                    const nmod_poly_mat_t pmat2, slong len2,
                                    slong nlo, slong nhi);

/* Reduction of the operands of a middle product, for len1, len2 >= 1 and
 * nlo < nhi <= len1 + len2 - 1. Only the coefficients [k1, h1) of pmat1 and
 * [k2, h2) of pmat2 contribute to the coefficients [nlo, nhi) of
 * pmat1 pmat2, where h1 = min(len1, nhi), h2 = min(len2, nhi),
 * 0 <= k1 <= max(0, nlo - h2 + 1) and 0 <= k2 <= max(0, nlo - h1 + 1); then
 * k1 < h1, k2 < h2, and these coefficients give the window
 * [nlo - k1 - k2, nhi - k1 - k2) of the product of the views. At most one
 * operand loses its low coefficients, with k1 or
 * k2 at its bound:
 * - side = 1: pmat1 (k2 = 0); side = 2: pmat2 (k1 = 0);
 * - side = 0: the choice of nmod_poly_mat_mulmid, pmat2 if h1 <= h2 and
 *   h1 <= nlo, otherwise pmat1 (see there why not both). */
static inline void
_nmod_poly_mat_mulmid_reduce_operands(slong * k1, slong * h1, slong * k2, slong * h2,
                                      slong len1, slong len2, slong nlo, slong nhi,
                                      int side)
{
    *h1 = FLINT_MIN(len1, nhi);
    *h2 = FLINT_MIN(len2, nhi);
    *k1 = FLINT_MAX(0, nlo - *h2 + 1);
    *k2 = FLINT_MAX(0, nlo - *h1 + 1);
    if (side == 2 || (side == 0 && *h1 <= *h2 && *k2 > 0))
        *k1 = 0;
    else
        *k2 = 0;
}

/* Rules of nmod_poly_mat_multiply and _nmod_poly_mat_mulmid for the slices,
 * for an m x k matrix of length len1 times a k x n matrix of length len2.
 * The long operand is the right one (slices of columns) if len1 <= len2,
 * the left one (slices of rows) otherwise. Notation: lenshort and lenlong
 * are the two lengths, nthin is the number of columns (resp. rows) of the
 * long operand, sdim the smaller dimension of the short operand, and a
 * "large" modulus has more than NMOD_POLY_MAT_MULMID_COEFFS_BITS (52) bits,
 * where nmod_mat_mul has no SIMD kernel in FLINT. Default values in
 * parentheses.
 *
 * Product. Slice length d = max(c lenshort, ceil(nthin lenlong / k)), the
 * second term keeping the matrix of slices at most about k x k, with
 * c = NMOD_POLY_MAT_SLICES_LENGTH_FACTOR (2), or
 * NMOD_POLY_MAT_MUL_SLICES_LENGTH_FACTOR_LARGE (1) for a large modulus, or
 * NMOD_POLY_MAT_MUL_SLICES_VEC_LENGTH_FACTOR (1) for a vector (nthin = 1).
 * By slices if all of these hold:
 * - lenlong >= NMOD_POLY_MAT_MUL_SLICES_RATIO (2) lenshort;
 * - sdim >= NMOD_POLY_MAT_MUL_SLICES_DIM (8);
 * - k >= NMOD_POLY_MAT_MUL_SLICES_THIN (2) nthin;
 * - lenshort >= NMOD_POLY_MAT_MUL_SLICES_LEN (4), or
 *   k >= NMOD_POLY_MAT_MUL_SLICES_THIN_SHORT (16) nthin;
 * - at least NMOD_POLY_MAT_SLICES_MIN_COUNT (2) slices;
 * - with e <= NMOD_POLY_MAT_MUL_SLICES_DEPTH_COUNT (4) slices, their
 *   transforms are shallower by at least ceil(log2(e)) than without slices:
 *   e 2^ceil(log2(lenshort + d - 1)) <= 2^ceil(log2(lenshort + lenlong - 1));
 * - for a vector: sdim >= NMOD_POLY_MAT_MUL_SLICES_VEC_DIM (16), at least
 *   NMOD_POLY_MAT_MUL_SLICES_VEC_COUNT (4) slices, and
 *   lenshort >= NMOD_POLY_MAT_MUL_SLICES_VEC_LEN (4), or
 *   NMOD_POLY_MAT_MUL_SLICES_VEC_LEN_LARGE (16; 4 on aarch64) for a large
 *   modulus.
 *
 * Middle product. Slice length d = NMOD_POLY_MAT_SLICES_LENGTH_FACTOR
 * lenshort. By slices if all of these hold, with nhi reduced to
 * len1 + len2 - 1:
 * - the window holds at least NMOD_POLY_MAT_SLICES_MIN_COUNT slices and
 *   NMOD_POLY_MAT_MULMID_SLICES_MIN_WINDOW (128) coefficients;
 * - sdim >= NMOD_POLY_MAT_MULMID_SLICES_DIM (8);
 * - k >= NMOD_POLY_MAT_MULMID_SLICES_THIN (2) nthin;
 * - lenshort >= NMOD_POLY_MAT_MULMID_SLICES_LEN (8; _LEN_LARGE: 4) by
 *   columns, NMOD_POLY_MAT_MULMID_SLICES_LEN_ROWS (4; _LEN_ROWS_LARGE: 2) by
 *   rows. The bound is lower by rows because the products of coefficient
 *   matrices (_nmod_poly_mat_mulmid_coeffs), which win for the shortest
 *   operands, only exist for a short left operand.
 * Form (b) is used for the low windows (nlo < lenshort - 1) if
 * NMOD_POLY_MAT_MULMID_SLICES_LOW_VIA_MUL (1), and for all windows if
 * NMOD_POLY_MAT_MULMID_SLICES_VIA_MUL (0); form (a) otherwise.
 *
 * Fitted 2026-12-11 on Zen 4 and Ice Lake (with the IFMA kernel of
 * nmod_mat_mul), Cascade Lake and Apple M4 Max (without), one thread,
 * 30-, 50- and 60-bit primes, about 9400 products and 6900 middle products
 * per machine. Time of the rule's choice over the fastest variant, geometric
 * mean per machine and modulus: 1.06 to 1.12 for products, 1.13 to 1.20 for
 * middle products (1.34 on Cascade Lake at 50 bits). Shapes taken by the
 * slices but more than 1.25 times slower than without: 63 of 4073 products,
 * 38 of 2033 middle products. Threads are not taken into account: at 4
 * threads, up to 52 bits, the gain of the slices drops from 3.5x to 2.0x
 * (products) and from 3.2x to 1.7x (middle products). Details, and the first
 * rule (fitted on one machine), in the commit messages.  */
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
#ifndef NMOD_POLY_MAT_MUL_SLICES_DEPTH_COUNT
# define NMOD_POLY_MAT_MUL_SLICES_DEPTH_COUNT 4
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

    /* few slices: the depth of the transforms, ceil(log2(x)) =
     * FLINT_BIT_COUNT(x - 1) for length x, must drop by ceil(log2(e)) */
    if (e <= NMOD_POLY_MAT_MUL_SLICES_DEPTH_COUNT
        && FLINT_BIT_COUNT((ulong) (e - 1)) + FLINT_BIT_COUNT((ulong) (lenshort + d - 2))
           > FLINT_BIT_COUNT((ulong) (lenshort + lenlong - 2)))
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

/* ------------------------------------------------------------------------ */
/* dispatch tables of nmod_poly_mat_multiply and _nmod_poly_mat_mulmid       */
/* ------------------------------------------------------------------------ */

/*
    With PML_HAVE_MACHINE_VECTORS, nmod_poly_mat_multiply (mul.c) and
    _nmod_poly_mat_mulmid (mulmid.c) choose between their routines with the
    rules _nmod_poly_mat_mul_choice and _nmod_poly_mat_mulmid_choice below,
    whose thresholds depend on the kind of the modulus p
    (_pml_mul_modulus_kind):
      0, 1: fft_small uses a single transform, p of at most 32 bits or more;
      several transforms and 2: p of at most PML_NMOD_MAT_MUL_SMALL_BITS
      bits, 3: at most 52 bits, 4: more.
    Each threshold is a knob, NMOD_POLY_MAT_MUL_K<kind>_<column> and
    NMOD_POLY_MAT_MULMID_K<kind>_<column>, which make tune can set
    (tune/tune-mul.c). The defaults below, PML_FAMILY_DEFAULT(ifma, aarch64,
    other), are one row per family fitted on make tune runs (Dec 2026):
    with the IFMA kernel on a Sapphire Rapids VM, Zen 4 and Ice
    Lake, aarch64 on an Apple M4 Max, other on Meteor Lake (AVX2). They are
    within 1.03 of the best routine on the grid of each of these machines
    (square shapes, dimensions 6 to 64, lengths up to 2047), where the rows
    measured by hand before (on Zen 4, Ice Lake and M4) were up to 1.09 off,
    and 1.27 on x86 without IFMA. WORD_MAX stands for "never".

    The tables are static constants, except in the tuning build, where the
    knobs are variables and the tables are built at each call
    (PML_TUNE_STATIC).
*/
#ifdef PML_TUNE_BUILD
# define PML_TUNE_STATIC
#else
# define PML_TUNE_STATIC static
#endif

/* nmod_poly_mat_multiply, for dimension dim > 4 and result length len (dim =
   cbrt(m k n) for m x k times k x n): vandermonde1 up to len = VDM1_LEN;
   vandermonde2 for the tiers of lengths up to 31, 63, 127, ..., 2047 from
   the dimension VDM2_DIM_<tier> on (any tier that covers len; the tier 31
   lets vandermonde2 take only short lengths, as it does at 60 bits on
   Zen 4 and Ice Lake, from length 11 to 19); otherwise sd_fft_matmul from
   dimension MM_DIM on, for len up to MM_LEN unless the dimension is at
   least MM_LONG_DIM, and sd_fft_direct. */
#ifndef NMOD_POLY_MAT_MUL_K0_VDM1_LEN
# define NMOD_POLY_MAT_MUL_K0_VDM1_LEN      PML_FAMILY_DEFAULT(39, 23, 23)
#endif
#ifndef NMOD_POLY_MAT_MUL_K0_VDM2_DIM_31
# define NMOD_POLY_MAT_MUL_K0_VDM2_DIM_31   WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K0_VDM2_DIM_63
# define NMOD_POLY_MAT_MUL_K0_VDM2_DIM_63   512
#endif
#ifndef NMOD_POLY_MAT_MUL_K0_VDM2_DIM_127
# define NMOD_POLY_MAT_MUL_K0_VDM2_DIM_127  WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K0_VDM2_DIM_255
# define NMOD_POLY_MAT_MUL_K0_VDM2_DIM_255  WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K0_VDM2_DIM_511
# define NMOD_POLY_MAT_MUL_K0_VDM2_DIM_511  WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K0_VDM2_DIM_1023
# define NMOD_POLY_MAT_MUL_K0_VDM2_DIM_1023 WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K0_VDM2_DIM_2047
# define NMOD_POLY_MAT_MUL_K0_VDM2_DIM_2047 WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K0_MM_DIM
# define NMOD_POLY_MAT_MUL_K0_MM_DIM        PML_FAMILY_DEFAULT(16, 12, 17)
#endif
#ifndef NMOD_POLY_MAT_MUL_K0_MM_LEN
# define NMOD_POLY_MAT_MUL_K0_MM_LEN        WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K0_MM_LONG_DIM
# define NMOD_POLY_MAT_MUL_K0_MM_LONG_DIM   0
#endif
#ifndef NMOD_POLY_MAT_MUL_K1_VDM1_LEN
# define NMOD_POLY_MAT_MUL_K1_VDM1_LEN      PML_FAMILY_DEFAULT(23, 7, 13)
#endif
#ifndef NMOD_POLY_MAT_MUL_K1_VDM2_DIM_31
# define NMOD_POLY_MAT_MUL_K1_VDM2_DIM_31   PML_FAMILY_DEFAULT(WORD_MAX, WORD_MAX, 32)
#endif
#ifndef NMOD_POLY_MAT_MUL_K1_VDM2_DIM_63
# define NMOD_POLY_MAT_MUL_K1_VDM2_DIM_63   WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K1_VDM2_DIM_127
# define NMOD_POLY_MAT_MUL_K1_VDM2_DIM_127  WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K1_VDM2_DIM_255
# define NMOD_POLY_MAT_MUL_K1_VDM2_DIM_255  WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K1_VDM2_DIM_511
# define NMOD_POLY_MAT_MUL_K1_VDM2_DIM_511  WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K1_VDM2_DIM_1023
# define NMOD_POLY_MAT_MUL_K1_VDM2_DIM_1023 WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K1_VDM2_DIM_2047
# define NMOD_POLY_MAT_MUL_K1_VDM2_DIM_2047 WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K1_MM_DIM
# define NMOD_POLY_MAT_MUL_K1_MM_DIM        PML_FAMILY_DEFAULT(24, 48, 48)
#endif
#ifndef NMOD_POLY_MAT_MUL_K1_MM_LEN
# define NMOD_POLY_MAT_MUL_K1_MM_LEN        WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K1_MM_LONG_DIM
# define NMOD_POLY_MAT_MUL_K1_MM_LONG_DIM   0
#endif
#ifndef NMOD_POLY_MAT_MUL_K2_VDM1_LEN
# define NMOD_POLY_MAT_MUL_K2_VDM1_LEN      PML_FAMILY_DEFAULT(31, 22, 22)
#endif
#ifndef NMOD_POLY_MAT_MUL_K2_VDM2_DIM_31
# define NMOD_POLY_MAT_MUL_K2_VDM2_DIM_31   6
#endif
#ifndef NMOD_POLY_MAT_MUL_K2_VDM2_DIM_63
# define NMOD_POLY_MAT_MUL_K2_VDM2_DIM_63   PML_FAMILY_DEFAULT(6, 6, 8)
#endif
#ifndef NMOD_POLY_MAT_MUL_K2_VDM2_DIM_127
# define NMOD_POLY_MAT_MUL_K2_VDM2_DIM_127  PML_FAMILY_DEFAULT(8, 8, 9)
#endif
#ifndef NMOD_POLY_MAT_MUL_K2_VDM2_DIM_255
# define NMOD_POLY_MAT_MUL_K2_VDM2_DIM_255  PML_FAMILY_DEFAULT(12, 12, 17)
#endif
#ifndef NMOD_POLY_MAT_MUL_K2_VDM2_DIM_511
# define NMOD_POLY_MAT_MUL_K2_VDM2_DIM_511  PML_FAMILY_DEFAULT(24, 24, 33)
#endif
#ifndef NMOD_POLY_MAT_MUL_K2_VDM2_DIM_1023
# define NMOD_POLY_MAT_MUL_K2_VDM2_DIM_1023 65
#endif
#ifndef NMOD_POLY_MAT_MUL_K2_VDM2_DIM_2047
# define NMOD_POLY_MAT_MUL_K2_VDM2_DIM_2047 WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K2_MM_DIM
# define NMOD_POLY_MAT_MUL_K2_MM_DIM        PML_FAMILY_DEFAULT(17, 48, 49)
#endif
#ifndef NMOD_POLY_MAT_MUL_K2_MM_LEN
# define NMOD_POLY_MAT_MUL_K2_MM_LEN        PML_FAMILY_DEFAULT(2047, 1279, 1023)
#endif
#ifndef NMOD_POLY_MAT_MUL_K2_MM_LONG_DIM
# define NMOD_POLY_MAT_MUL_K2_MM_LONG_DIM   128
#endif
#ifndef NMOD_POLY_MAT_MUL_K3_VDM1_LEN
# define NMOD_POLY_MAT_MUL_K3_VDM1_LEN      PML_FAMILY_DEFAULT(22, 6, 15)
#endif
#ifndef NMOD_POLY_MAT_MUL_K3_VDM2_DIM_31
# define NMOD_POLY_MAT_MUL_K3_VDM2_DIM_31   6
#endif
#ifndef NMOD_POLY_MAT_MUL_K3_VDM2_DIM_63
# define NMOD_POLY_MAT_MUL_K3_VDM2_DIM_63   PML_FAMILY_DEFAULT(6, 12, 6)
#endif
#ifndef NMOD_POLY_MAT_MUL_K3_VDM2_DIM_127
# define NMOD_POLY_MAT_MUL_K3_VDM2_DIM_127  PML_FAMILY_DEFAULT(6, 24, 8)
#endif
#ifndef NMOD_POLY_MAT_MUL_K3_VDM2_DIM_255
# define NMOD_POLY_MAT_MUL_K3_VDM2_DIM_255  PML_FAMILY_DEFAULT(8, 32, 24)
#endif
#ifndef NMOD_POLY_MAT_MUL_K3_VDM2_DIM_511
# define NMOD_POLY_MAT_MUL_K3_VDM2_DIM_511  PML_FAMILY_DEFAULT(12, 65, 65)
#endif
#ifndef NMOD_POLY_MAT_MUL_K3_VDM2_DIM_1023
# define NMOD_POLY_MAT_MUL_K3_VDM2_DIM_1023 PML_FAMILY_DEFAULT(24, 65, WORD_MAX)
#endif
#ifndef NMOD_POLY_MAT_MUL_K3_VDM2_DIM_2047
# define NMOD_POLY_MAT_MUL_K3_VDM2_DIM_2047 WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K3_MM_DIM
# define NMOD_POLY_MAT_MUL_K3_MM_DIM        PML_FAMILY_DEFAULT(32, 32, 64)
#endif
#ifndef NMOD_POLY_MAT_MUL_K3_MM_LEN
# define NMOD_POLY_MAT_MUL_K3_MM_LEN        PML_FAMILY_DEFAULT(3071, 639, WORD_MAX)
#endif
#ifndef NMOD_POLY_MAT_MUL_K3_MM_LONG_DIM
# define NMOD_POLY_MAT_MUL_K3_MM_LONG_DIM   PML_FAMILY_DEFAULT(64, 64, 0)
#endif
#ifndef NMOD_POLY_MAT_MUL_K4_VDM1_LEN
# define NMOD_POLY_MAT_MUL_K4_VDM1_LEN      PML_FAMILY_DEFAULT(8, 7, 15)
#endif
#ifndef NMOD_POLY_MAT_MUL_K4_VDM2_DIM_31
# define NMOD_POLY_MAT_MUL_K4_VDM2_DIM_31   PML_FAMILY_DEFAULT(6, 6, 8)
#endif
#ifndef NMOD_POLY_MAT_MUL_K4_VDM2_DIM_63
# define NMOD_POLY_MAT_MUL_K4_VDM2_DIM_63   PML_FAMILY_DEFAULT(WORD_MAX, 8, 32)
#endif
#ifndef NMOD_POLY_MAT_MUL_K4_VDM2_DIM_127
# define NMOD_POLY_MAT_MUL_K4_VDM2_DIM_127  PML_FAMILY_DEFAULT(WORD_MAX, 24, WORD_MAX)
#endif
#ifndef NMOD_POLY_MAT_MUL_K4_VDM2_DIM_255
# define NMOD_POLY_MAT_MUL_K4_VDM2_DIM_255  PML_FAMILY_DEFAULT(WORD_MAX, 128, WORD_MAX)
#endif
#ifndef NMOD_POLY_MAT_MUL_K4_VDM2_DIM_511
# define NMOD_POLY_MAT_MUL_K4_VDM2_DIM_511  PML_FAMILY_DEFAULT(WORD_MAX, 256, WORD_MAX)
#endif
#ifndef NMOD_POLY_MAT_MUL_K4_VDM2_DIM_1023
# define NMOD_POLY_MAT_MUL_K4_VDM2_DIM_1023 WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K4_VDM2_DIM_2047
# define NMOD_POLY_MAT_MUL_K4_VDM2_DIM_2047 WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MUL_K4_MM_DIM
# define NMOD_POLY_MAT_MUL_K4_MM_DIM        PML_FAMILY_DEFAULT(24, 48, 49)
#endif
#ifndef NMOD_POLY_MAT_MUL_K4_MM_LEN
# define NMOD_POLY_MAT_MUL_K4_MM_LEN        PML_FAMILY_DEFAULT(2047, 767, 894)
#endif
#ifndef NMOD_POLY_MAT_MUL_K4_MM_LONG_DIM
# define NMOD_POLY_MAT_MUL_K4_MM_LONG_DIM   PML_FAMILY_DEFAULT(48, 128, 48)
#endif

/* _nmod_poly_mat_mulmid, for the window [nlo, nhi) and dimension dim > 4,
   outside the thin shapes of mulmid.c: the Vandermonde routines up to nhi =
   min(max(LO, A2 * dim / 2), CAP), vandermonde1 up to nhi = VDM1 and
   vandermonde2 above; otherwise sd_fft_matmul from dimension MM_DIM on, for
   nhi up to MM_NHI unless the dimension is at least MM_LONG_DIM, and
   sd_fft_direct. */
#ifndef NMOD_POLY_MAT_MULMID_K0_LO
# define NMOD_POLY_MAT_MULMID_K0_LO          PML_FAMILY_DEFAULT(0, 24, 0)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K0_A2
# define NMOD_POLY_MAT_MULMID_K0_A2          PML_FAMILY_DEFAULT(8, 8, 4)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K0_CAP
# define NMOD_POLY_MAT_MULMID_K0_CAP         PML_FAMILY_DEFAULT(48, 40, 24)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K0_VDM1
# define NMOD_POLY_MAT_MULMID_K0_VDM1        PML_FAMILY_DEFAULT(12, 14, 20)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K0_MM_DIM
# define NMOD_POLY_MAT_MULMID_K0_MM_DIM      PML_FAMILY_DEFAULT(16, 12, 17)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K0_MM_NHI
# define NMOD_POLY_MAT_MULMID_K0_MM_NHI      WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MULMID_K0_MM_LONG_DIM
# define NMOD_POLY_MAT_MULMID_K0_MM_LONG_DIM 0
#endif
#ifndef NMOD_POLY_MAT_MULMID_K1_LO
# define NMOD_POLY_MAT_MULMID_K1_LO          PML_FAMILY_DEFAULT(14, 8, 10)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K1_A2
# define NMOD_POLY_MAT_MULMID_K1_A2          PML_FAMILY_DEFAULT(4, 1, 2)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K1_CAP
# define NMOD_POLY_MAT_MULMID_K1_CAP         PML_FAMILY_DEFAULT(28, 10, 24)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K1_VDM1
# define NMOD_POLY_MAT_MULMID_K1_VDM1        PML_FAMILY_DEFAULT(9, 7, 7)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K1_MM_DIM
# define NMOD_POLY_MAT_MULMID_K1_MM_DIM      PML_FAMILY_DEFAULT(24, 48, 48)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K1_MM_NHI
# define NMOD_POLY_MAT_MULMID_K1_MM_NHI      WORD_MAX
#endif
#ifndef NMOD_POLY_MAT_MULMID_K1_MM_LONG_DIM
# define NMOD_POLY_MAT_MULMID_K1_MM_LONG_DIM 0
#endif
#ifndef NMOD_POLY_MAT_MULMID_K2_LO
# define NMOD_POLY_MAT_MULMID_K2_LO          PML_FAMILY_DEFAULT(111, 111, 0)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K2_A2
# define NMOD_POLY_MAT_MULMID_K2_A2          PML_FAMILY_DEFAULT(32, 32, 16)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K2_CAP
# define NMOD_POLY_MAT_MULMID_K2_CAP         PML_FAMILY_DEFAULT(384, 767, 448)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K2_VDM1
# define NMOD_POLY_MAT_MULMID_K2_VDM1        PML_FAMILY_DEFAULT(20, 15, 16)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K2_MM_DIM
# define NMOD_POLY_MAT_MULMID_K2_MM_DIM      PML_FAMILY_DEFAULT(24, 48, 49)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K2_MM_NHI
# define NMOD_POLY_MAT_MULMID_K2_MM_NHI      PML_FAMILY_DEFAULT(WORD_MAX, 1280, 1024)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K2_MM_LONG_DIM
# define NMOD_POLY_MAT_MULMID_K2_MM_LONG_DIM PML_FAMILY_DEFAULT(0, 128, 128)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K3_LO
# define NMOD_POLY_MAT_MULMID_K3_LO          PML_FAMILY_DEFAULT(223, 40, 0)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K3_A2
# define NMOD_POLY_MAT_MULMID_K3_A2          PML_FAMILY_DEFAULT(64, 16, 16)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K3_CAP
# define NMOD_POLY_MAT_MULMID_K3_CAP         PML_FAMILY_DEFAULT(640, 224, 384)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K3_VDM1
# define NMOD_POLY_MAT_MULMID_K3_VDM1        PML_FAMILY_DEFAULT(9, 7, 7)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K3_MM_DIM
# define NMOD_POLY_MAT_MULMID_K3_MM_DIM      PML_FAMILY_DEFAULT(32, 33, 96)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K3_MM_NHI
# define NMOD_POLY_MAT_MULMID_K3_MM_NHI      PML_FAMILY_DEFAULT(3072, 1024, 3072)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K3_MM_LONG_DIM
# define NMOD_POLY_MAT_MULMID_K3_MM_LONG_DIM 64
#endif
#ifndef NMOD_POLY_MAT_MULMID_K4_LO
# define NMOD_POLY_MAT_MULMID_K4_LO          PML_FAMILY_DEFAULT(24, 48, 24)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K4_A2
# define NMOD_POLY_MAT_MULMID_K4_A2          PML_FAMILY_DEFAULT(4, 8, 4)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K4_CAP
# define NMOD_POLY_MAT_MULMID_K4_CAP         PML_FAMILY_DEFAULT(24, 192, 48)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K4_VDM1
# define NMOD_POLY_MAT_MULMID_K4_VDM1        PML_FAMILY_DEFAULT(9, 7, 7)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K4_MM_DIM
# define NMOD_POLY_MAT_MULMID_K4_MM_DIM      PML_FAMILY_DEFAULT(24, 48, 48)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K4_MM_NHI
# define NMOD_POLY_MAT_MULMID_K4_MM_NHI      PML_FAMILY_DEFAULT(768, 1024, 512)
#endif
#ifndef NMOD_POLY_MAT_MULMID_K4_MM_LONG_DIM
# define NMOD_POLY_MAT_MULMID_K4_MM_LONG_DIM PML_FAMILY_DEFAULT(32, 64, 128)
#endif

#if PML_HAVE_MACHINE_VECTORS

#include <flint/ulong_extras.h>      /* for n_is_prime */
#include "nmod_poly_mat_multiply.h"  /* for the NMOD_POLY_CAN_USE macros */

/* the kind of the modulus modn, for the tables above; single_prime: whether
   the fft_small plan uses a single transform
   (_pml_fft_small_single_transform) */
static inline int _pml_mul_modulus_kind(ulong modn, int single_prime)
{
    const flint_bitcnt_t modbits = FLINT_BIT_COUNT(modn);

    return single_prime ? (modbits <= 32 ? 0 : 1)
                        : (modbits <= PML_NMOD_MAT_MUL_SMALL_BITS ? 2
                           : (modbits <= 52 ? 3 : 4));
}

/* one row of the table of nmod_poly_mat_multiply */
typedef struct
{
    slong vdm1_len;
    slong vdm2_dim[7];
    slong mm_dim;
    slong mm_len;
    slong mm_long_dim;
}
_pml_mul_thr_t;

#define _PML_MUL_THR_ROW(k)                                            \
    { NMOD_POLY_MAT_MUL_K##k##_VDM1_LEN,                               \
      { NMOD_POLY_MAT_MUL_K##k##_VDM2_DIM_31,                          \
        NMOD_POLY_MAT_MUL_K##k##_VDM2_DIM_63,                          \
        NMOD_POLY_MAT_MUL_K##k##_VDM2_DIM_127,                         \
        NMOD_POLY_MAT_MUL_K##k##_VDM2_DIM_255,                         \
        NMOD_POLY_MAT_MUL_K##k##_VDM2_DIM_511,                         \
        NMOD_POLY_MAT_MUL_K##k##_VDM2_DIM_1023,                        \
        NMOD_POLY_MAT_MUL_K##k##_VDM2_DIM_2047 },                      \
      NMOD_POLY_MAT_MUL_K##k##_MM_DIM,                                 \
      NMOD_POLY_MAT_MUL_K##k##_MM_LEN,                                 \
      NMOD_POLY_MAT_MUL_K##k##_MM_LONG_DIM }

#define _PML_MUL_THR_TABLE                                             \
    { _PML_MUL_THR_ROW(0), _PML_MUL_THR_ROW(1), _PML_MUL_THR_ROW(2),   \
      _PML_MUL_THR_ROW(3), _PML_MUL_THR_ROW(4) }

/* the routines of nmod_poly_mat_multiply */
enum
{
    _PML_MUL_WAKSMAN,
    _PML_MUL_VANDERMONDE1,
    _PML_MUL_VANDERMONDE2,
    _PML_MUL_SD_FFT_MATMUL,
    _PML_MUL_SD_FFT_DIRECT
};

/*
    The routine of nmod_poly_mat_multiply for dimension dim, result length
    len and modulus modn, with the row t of the table (also used by the
    tuner). Waksman divides by 2, and the Vandermonde routines invert
    differences of their points, which the cardinality tests of the CAN_USE
    macros do not ensure for a composite modulus (with modn = 1000, Waksman
    is silently wrong and vandermonde2 raises "Impossible inverse"). The
    fft_small routines work modulo their own primes and are correct for any
    modulus, so they take those cases. The primality test is only reached
    for the shapes where a Vandermonde routine is wanted.
*/
static inline int _nmod_poly_mat_mul_choice(const _pml_mul_thr_t * t,
                                            slong dim, slong len, ulong modn)
{
    if (dim <= 4)
    {
        if (len < 31 && (modn & 1))
            return _PML_MUL_WAKSMAN;
    }
    else if (len <= t->vdm1_len)
    {
        if (NMOD_POLY_CAN_USE_VANDERMONDE1(modn, len) && n_is_prime(modn))
            return _PML_MUL_VANDERMONDE1;
    }
    else
    {
        slong i, tier_len;
        for (i = 0, tier_len = 31; i < 7; i++, tier_len = 2 * tier_len + 1)
        {
            if (len <= tier_len && dim >= t->vdm2_dim[i])
            {
                if (NMOD_POLY_CAN_USE_VANDERMONDE2(modn, len) && n_is_prime(modn))
                    return _PML_MUL_VANDERMONDE2;
                break;
            }
        }
    }

    if (dim >= t->mm_dim && (len <= t->mm_len || dim >= t->mm_long_dim))
        return _PML_MUL_SD_FFT_MATMUL;
    return _PML_MUL_SD_FFT_DIRECT;
}

/* one row of the table of _nmod_poly_mat_mulmid */
typedef struct
{
    slong lo, a2, cap, vdm1, mm_dim, mm_nhi, mm_long_dim;
}
_pml_mulmid_thr_t;

#define _PML_MULMID_THR_ROW(k)                                         \
    { NMOD_POLY_MAT_MULMID_K##k##_LO, NMOD_POLY_MAT_MULMID_K##k##_A2,  \
      NMOD_POLY_MAT_MULMID_K##k##_CAP, NMOD_POLY_MAT_MULMID_K##k##_VDM1, \
      NMOD_POLY_MAT_MULMID_K##k##_MM_DIM,                              \
      NMOD_POLY_MAT_MULMID_K##k##_MM_NHI,                              \
      NMOD_POLY_MAT_MULMID_K##k##_MM_LONG_DIM }

#define _PML_MULMID_THR_TABLE                                          \
    { _PML_MULMID_THR_ROW(0), _PML_MULMID_THR_ROW(1),                  \
      _PML_MULMID_THR_ROW(2), _PML_MULMID_THR_ROW(3),                  \
      _PML_MULMID_THR_ROW(4) }

/* the routines of _nmod_poly_mat_mulmid */
enum
{
    _PML_MULMID_VANDERMONDE1,
    _PML_MULMID_VANDERMONDE2,
    _PML_MULMID_NAIVE,
    _PML_MULMID_SD_FFT_MATMUL,
    _PML_MULMID_SD_FFT_DIRECT
};

/*
    The routine of _nmod_poly_mat_mulmid outside its thin shapes, for
    dimension dim, operands of lengths len1 and len2, the window [nlo, nhi)
    and modulus modn, with the row t of the table (also used by the tuner).
    The Vandermonde points must be distinct with invertible differences,
    hence the primality test, which comes last so as to be reached only for
    the windows where they are wanted; naive takes their place up to nhi =
    16 when they do not apply. The routines transform at length about nhi.
*/
static inline int _nmod_poly_mat_mulmid_choice(const _pml_mulmid_thr_t * t,
                                               slong dim, slong len1, slong len2,
                                               slong nlo, slong nhi, ulong modn)
{
    const slong vdm_nhi = (dim <= 4) ? 16
                          : FLINT_MIN(FLINT_MAX(t->lo, t->a2 * dim / 2), t->cap);

    if (nhi <= vdm_nhi)
    {
        const slong npts = FLINT_MIN(len1, len2)
                           + FLINT_MIN(nhi, len1 + len2 - 1) - nlo - 1;
        if (nhi <= t->vdm1 && NMOD_POLY_CAN_USE_VANDERMONDE1(modn, npts)
            && n_is_prime(modn))
            return _PML_MULMID_VANDERMONDE1;
        if (NMOD_POLY_CAN_USE_VANDERMONDE2(modn, npts) && n_is_prime(modn))
            return _PML_MULMID_VANDERMONDE2;
        /* composite modulus, or not enough points */
        if (nhi <= 16)
            return _PML_MULMID_NAIVE;
    }

    if (dim >= t->mm_dim && (nhi <= t->mm_nhi || dim >= t->mm_long_dim))
        return _PML_MULMID_SD_FFT_MATMUL;
    return _PML_MULMID_SD_FFT_DIRECT;
}

#endif  /* PML_HAVE_MACHINE_VECTORS */

/* Series solving (solve_series.c). */

/* The choices below compare products of constant matrices (nmod_mat_mul, in
 * the basecase and in the leaves of the divide and conquer) with products of
 * polynomial matrices (fft_small), so they depend on the kernels of
 * nmod_mat_mul. With AVX-512 IFMA, FLINT has kernels for moduli up to 2^52
 * (nmod_mat_mul_u52, compiled under the conditions tested below; this
 * assumes that FLINT was compiled for the same machine as PML), with which
 * the basecase is 2 to 5 times faster relative to the other methods than on
 * the machines measured without IFMA: the thresholds below are about twice as
 * large then. Otherwise, the fastest kernels of nmod_mat_mul are in double
 * precision, for moduli below 2^50 (AVX2, AVX-512, NEON). Larger moduli are
 * "big" below. */
#if FLINT_BITS == 64 && defined(__AVX512F__) && defined(__AVX512DQ__) \
        && defined(__AVX512IFMA__)
# define SOLVE_SERIES_IFMA 1
# define SOLVE_SERIES_MATMUL_BITS 52
#else
# define SOLVE_SERIES_IFMA 0
# define SOLVE_SERIES_MATMUL_BITS 50
#endif

/* Divide and conquer or Dixon's lifting in nmod_poly_mat_solve_series, past
   the basecase: the divide and conquer if prec n <= c m d, for A m x m of
   degree d and B with n rows (see _solve_series_choice). The make tune runs
   of Dec 2026 chose c = 3 on every run with IFMA and c = 2.5 on every other
   run (Apple M4, Meteor Lake, Cascade Lake; eight runs each), 1 to 1.5
   percent better than 3 there. */
#ifndef NMOD_POLY_MAT_SOLVE_SERIES_DIXON_FACTOR
# define NMOD_POLY_MAT_SOLVE_SERIES_DIXON_FACTOR PML_FAMILY_DEFAULT(3.0, 2.5, 2.5)
#endif

/* Default width of the leaves of the divide and conquer (see
   _solve_series_divconquer_base), doubled with IFMA below
   SOLVE_SERIES_MATMUL_BITS: with a single transform or a modulus above
   SOLVE_SERIES_MATMUL_BITS (SINGLE), for m <= 16, m <= 64, larger m; with
   several transforms (SEVERAL), for m < 128 and larger m. From the make
   tune runs of Dec 2026: SINGLE_SMALL was 32 for m <= 8, where 16 was
   better on four of the five machines (the Apple M4 kept 32); with a
   single transform the best width is 16 at m = 16 and 8 at m = 32 and 64
   on almost every run, so SINGLE_SMALL covers m <= 16 and SINGLE_MEDIUM
   is 8 (was 16 for 8 < m <= 64): 1.000 to 1.020 of the best width on
   these inputs in all twelve runs, against up to 1.123 before (m from 17
   to 31 is not measured). SEVERAL is 16 on aarch64: on the Apple M4, 1.036
   of the best width against 1.071 with 32 (runs of Dec 17 and 18). */
#ifndef NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SINGLE_SMALL
# define NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SINGLE_SMALL 16
#endif
#ifndef NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SINGLE_MEDIUM
# define NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SINGLE_MEDIUM 8
#endif
#ifndef NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SINGLE_LARGE
# define NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SINGLE_LARGE 8
#endif
#ifndef NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SEVERAL
# define NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SEVERAL PML_FAMILY_DEFAULT(32, 16, 32)
#endif
#ifndef NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SEVERAL_LARGE
# define NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SEVERAL_LARGE 16
#endif

/* Row bases and Hermite diagonal (row_basis.c, lnz_triangularization.c): the
   defaults of the thresholds, formerly in nmod_poly_mat_row_basis.h and
   nmod_poly_mat_forms.h, whose documentation gives them in words. */

/* Threshold on `pmat->c * deg(pmat)` below which the general interface uses
 * ::_nmod_poly_mat_row_basis_weak_popov rather than the Zhou-Labahn approach,
 * for matrices with at most 3 times more rows than columns. Rough value from
 * timings on an Intel Xeon (AVX-512) with a 60-bit prime: with 2n x n
 * inputs, the crossover is around n * deg = 5000 for n <= 4 and around
 * n * deg = 12000 for n = 10, 20. It is also used for the row bases
 * computed in ::nmod_poly_mat_hnf_diagonal_lnz.
 * \todo threshold to be retuned and tested on a few machines
 */
#ifndef NMOD_POLY_MAT_ROW_BASIS_WEAK_POPOV_THRES
# define NMOD_POLY_MAT_ROW_BASIS_WEAK_POPOV_THRES 8000
#endif

/* Same as NMOD_POLY_MAT_ROW_BASIS_WEAK_POPOV_THRES, for matrices with more
 * than 3 times more rows than columns, which the Zhou-Labahn approach
 * processes by blocks: for tall matrices with nontrivial row space, the weak
 * Popov approach remained faster in all tested cases (Intel Xeon, AVX-512,
 * 60-bit prime, dimensions up to 400 x 40, degree up to 1000).
 * \todo threshold to be studied more thoroughly
 */
#ifndef NMOD_POLY_MAT_ROW_BASIS_WEAK_POPOV_THRES_TALL
# define NMOD_POLY_MAT_ROW_BASIS_WEAK_POPOV_THRES_TALL 20000
#endif

/* Dimension bound for the Mulders-Storjohann base case of
 * ::nmod_poly_mat_hnf_diagonal_lnz: the recursion stops for matrices of
 * dimension `n` at most NMOD_POLY_MAT_HNF_DIAGONAL_ITER_DIM such that `n *
 * deg` is at most NMOD_POLY_MAT_HNF_DIAGONAL_ITER_NDEG. Rough values from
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
 */
#ifndef NMOD_POLY_MAT_HNF_DIAGONAL_ITER_DIM
# define NMOD_POLY_MAT_HNF_DIAGONAL_ITER_DIM 24
#endif

/* See NMOD_POLY_MAT_HNF_DIAGONAL_ITER_DIM */
#ifndef NMOD_POLY_MAT_HNF_DIAGONAL_ITER_NDEG
# define NMOD_POLY_MAT_HNF_DIAGONAL_ITER_NDEG 480
#endif

#endif  /* NMOD_POLY_MAT_EXTRA_IMPL_H */
