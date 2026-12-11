/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod_poly_mat.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_extra.h"  /* for NMOD_CAN_USE_GEOMETRIC */
#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_utils.h"  /* for compress_columns, compress_rows */
#include "impl.h"                 /* for PML_NMOD_MAT_MUL_IFMA, views */

/*------------------------------------------------------------*/
/* products by slices (see impl.h)                            */
/*------------------------------------------------------------*/

void _nmod_poly_mat_mul_slices_columns(nmod_poly_mat_t res,
                                       const nmod_poly_mat_t pmat1,
                                       const nmod_poly_mat_t pmat2, slong len2,
                                       slong d)
{
    const slong n = pmat2->c;
    const slong e = (len2 + d - 1) / d;
    nmod_poly_mat_t E, T;
    slong * orders;

    if (len2 <= 0 || pmat1->r == 0 || n == 0)
    {
        nmod_poly_mat_zero(res);
        return;
    }

    /* E = the x^d-adic expansion of pmat2 by columns, as a view; it is no
     * longer used once T is computed, so that res may alias pmat2 */
    _nmod_poly_mat_view_init_slices_columns(E, pmat2, e, 0, d, d, len2);
    nmod_poly_mat_init(T, pmat1->r, n * e, pmat1->modulus);
    _nmod_poly_mat_multiply_dispatch(T, pmat1, nmod_poly_mat_max_length(pmat1),
                                     E, nmod_poly_mat_max_length(E));
    _nmod_poly_mat_view_clear(E);

    orders = (slong *) flint_malloc(n * sizeof(slong));
    for (slong b = 0; b < n; b++)
        orders[b] = len2;
    nmod_poly_mat_compress_columns(res, T, orders, d);

    flint_free(orders);
    nmod_poly_mat_clear(T);
}

void _nmod_poly_mat_mul_slices_rows(nmod_poly_mat_t res,
                                    const nmod_poly_mat_t pmat1, slong len1,
                                    const nmod_poly_mat_t pmat2,
                                    slong d)
{
    const slong m = pmat1->r;
    const slong e = (len1 + d - 1) / d;
    nmod_poly_mat_t E, T;
    slong * orders;

    if (len1 <= 0 || m == 0 || pmat2->c == 0)
    {
        nmod_poly_mat_zero(res);
        return;
    }

    /* E = the x^d-adic expansion of pmat1 by rows, as a view */
    _nmod_poly_mat_view_init_slices_rows(E, pmat1, e, 0, d, d, len1);
    nmod_poly_mat_init(T, m * e, pmat2->c, pmat1->modulus);
    _nmod_poly_mat_multiply_dispatch(T, E, nmod_poly_mat_max_length(E),
                                     pmat2, nmod_poly_mat_max_length(pmat2));
    _nmod_poly_mat_view_clear(E);

    orders = (slong *) flint_malloc(m * sizeof(slong));
    for (slong a = 0; a < m; a++)
        orders[a] = len1;
    nmod_poly_mat_compress_rows(res, T, orders, d);

    flint_free(orders);
    nmod_poly_mat_clear(T);
}

/*------------------------------------------------------------*/
/* general interface                                          */
/*------------------------------------------------------------*/

void nmod_poly_mat_multiply(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, const nmod_poly_mat_t pmat2)
{
    const slong len1 = nmod_poly_mat_max_length(pmat1);
    const slong len2 = nmod_poly_mat_max_length(pmat2);

    /* products by slices of the long operand (see impl.h), before the exit
     * of _nmod_poly_mat_multiply_dispatch for a vector operand, which they
     * concern first; not for zero or constant operands, nor for an inner
     * dimension 1 */
    if (len1 >= 2 && len2 >= 2 && pmat1->c >= 2)
    {
        int rows;
        const slong d = _nmod_poly_mat_mul_slices_wanted(&rows, pmat1->r, pmat1->c,
                                                         pmat2->c, len1, len2,
                                                         pmat1->modulus);
        if (d > 0)
        {
            if (rows)
                _nmod_poly_mat_mul_slices_rows(res, pmat1, len1, pmat2, d);
            else
                _nmod_poly_mat_mul_slices_columns(res, pmat1, pmat2, len2, d);
            return;
        }
    }

    _nmod_poly_mat_multiply_dispatch(res, pmat1, len1, pmat2, len2);
}

void _nmod_poly_mat_multiply_dispatch(nmod_poly_mat_t res,
                                      const nmod_poly_mat_t pmat1, slong len1,
                                      const nmod_poly_mat_t pmat2, slong len2)
{
    /* TODO once available, call multiply with constant */
    /* TODO mat-vec and vec-mat products whose operands have lengths of the
     * same order go to FLINT's nmod_poly_mat_mul below (those with a short
     * matrix and a long vector go by slices in nmod_poly_mat_multiply) */

    if (len1 == 0 || len2 == 0)
    {
        nmod_poly_mat_zero(res);
        return;
    }

    if (pmat1->r == 1 || pmat2->c == 1  /* vec-mat or mat-vec */
        || pmat1->c == 1                /* independent products */
        || len1 == 1 || len2 == 1)      /* constant lhs or rhs */
    {
        nmod_poly_mat_mul(res, pmat1, pmat2);
        return;
    }

    /* FIXME decide where to handle this: currently done at multiply levels... */
    if (res == pmat1 || res == pmat2)
    {
        nmod_poly_mat_t tmp;
        nmod_poly_mat_init(tmp, pmat1->r, pmat2->c, pmat1->modulus);
        _nmod_poly_mat_multiply_dispatch(tmp, pmat1, len1, pmat2, len2);
        nmod_poly_mat_swap_entrywise(res, tmp);
        nmod_poly_mat_clear(tmp);
        return;
    }

    /* from here, all dimensions and lengths are >= 2 */
    /* TODO thresholds essentially tuned from square cases; the products of
     * a short operand by a long one with few columns (or rows) now go by
     * slices (nmod_poly_mat_multiply), but other unbalanced shapes, e.g. few
     * columns and lengths of the same order, remain to be checked */
    /* TODO see impact of FLINT+BLAS on thresholds */

    /*
        TODO 2026-09-13
        NOTE : measurements were focused on "small" matrices (but products
        already taking up to about 60s), with dimension <= 512, on square
        shapes only.
    */

    const slong dim = n_cbrt(pmat1->r * pmat1->c * pmat2->c);
    const slong len = len1 + len2 - 1;
    const ulong modn = pmat1->modulus;

#if PML_HAVE_MACHINE_VECTORS
    /*
        Six routines compete. Evaluation-interpolation at the roots of
        unity of fft_small, with the pointwise stage either a kernel on the
        transforms (nmod_poly_mat_mul_sd_fft_direct) or nmod_mat_mul at each
        point (nmod_poly_mat_mul_sd_fft_matmul); at small points with the
        evaluations themselves done by nmod_mat_mul against a Vandermonde
        matrix (nmod_poly_mat_mul_vandermonde1, and vandermonde2 which
        uses the points in pairs +-x); Waksman's algorithm; and a geometric
        progression (nmod_poly_mat_mul_geometric).

        The rule, for dimension above 4 (Waksman below, as before):
        vandermonde1 up to result length vdm1_len; vandermonde2, for the
        tiers of lengths up to 63, 127, ..., 2047, from the dimensions
        vdm2_dim; otherwise sd_fft_matmul from dimension mm_dim, except for
        long products (length above mm_len) below dimension mm_long_dim,
        and sd_fft_direct; see the tables below.

        The modulus enters through two properties: whether fft_small uses
        a single transform (single_prime), and the size of p: nmod_mat_mul
        modulo p itself, which the Vandermonde routines (and sd_fft_matmul
        for a single transform) spend their time in, is fastest up to 32
        or 40 bits and within the fast kernels up to 52 bits.
    */

    const flint_bitcnt_t modbits = FLINT_BIT_COUNT(modn);

    /* whether fft_small uses a single transform rather than several CRT
     * primes, i.e. np == 1 (primality is left to the plan, which checks
     * it) */
    const int single_prime = _pml_fft_small_single_transform(modn,
                                    FLINT_BIT_COUNT((ulong) len + 3),
                                    (ulong) pmat1->c * FLINT_MIN(len1, len2));

    /* 0, 1: a single transform, p of at most 32 bits or more; several
       transforms and 2: p of at most PML_NMOD_MAT_MUL_SMALL_BITS bits,
       3: at most 52 bits, 4: more */
    const int kind = single_prime ? (modbits <= 32 ? 0 : 1)
                                  : (modbits <= PML_NMOD_MAT_MUL_SMALL_BITS ? 2
                                     : (modbits <= 52 ? 3 : 4));
    /* vandermonde1 up to result length vdm1_len; vandermonde2 for result
       lengths up to 63, 127, ..., 2047 from the dimensions vdm2_dim (N:
       never); sd_fft_matmul from dimension mm_dim, for result lengths up to
       mm_len unless the dimension is at least mm_long_dim */
#define N WORD_MAX
    typedef struct { slong vdm1_len, vdm2_dim[6], mm_dim, mm_len, mm_long_dim; } _thr_t;
#if PML_NMOD_MAT_MUL_IFMA
    static const _thr_t thr[5] = {
        { 23, { N, N,  N,   N,  N, N }, 16,    N,  0 },
        { 23, { N, N,  N,   N,  N, N }, 16,    N,  0 },
        { 31, { 8, 8, 16, 128,  N, N }, 16,    N,  0 },
        { 31, { 8, 8,  8,  16, 32, N }, 16, 3071, 64 },
        { 11, { N, N,  N,   N,  N, N }, 16, 3071, 64 } };
#else
    static const _thr_t thr[5] = {
        { 23, { 512,  N,   N,   N, N, N }, 12,    N,   0 },
        {  5, { 512,  N,   N,   N, N, N }, 48,    N,   0 },
        { 23, {   8,  8,  16,  32, 64, N }, 48, 1023, 128 },
        { 23, {  24, 32,  48, 128, N, N }, 96,    N,   0 },
        { 11, {   8, 32, 128, 256, N, N }, 48,  767, 128 } };
#endif
#undef N
    const _thr_t * t = thr + kind;

    /* Waksman divides by 2, and the Vandermonde routines invert differences
       of their points, which the cardinality tests of the CAN_USE macros
       do not ensure for a composite modulus (with modn = 1000, Waksman is
       silently wrong and vandermonde2 raises "Impossible inverse"). The
       fft_small routines work modulo their own primes and are correct for
       any modulus, so they take those cases. The primality test is only
       reached for the shapes where a Vandermonde routine is wanted. */
    if (dim <= 4)
    {
        if (len < 31 && (modn & 1))
        {
            nmod_poly_mat_mul_waksman(res, pmat1, pmat2);
            return;
        }
    }
    else if (len <= t->vdm1_len)
    {
        if (NMOD_POLY_CAN_USE_VANDERMONDE1(modn, len) && n_is_prime(modn))
        {
            nmod_poly_mat_mul_vandermonde1(res, pmat1, pmat2);
            return;
        }
    }
    else
    {
        slong i, tier_len;
        for (i = 0, tier_len = 63; i < 6; i++, tier_len = 2 * tier_len + 1)
        {
            if (len <= tier_len && dim >= t->vdm2_dim[i])
            {
                if (NMOD_POLY_CAN_USE_VANDERMONDE2(modn, len) && n_is_prime(modn))
                {
                    nmod_poly_mat_mul_vandermonde2(res, pmat1, pmat2);
                    return;
                }
                break;
            }
        }
    }

    if (dim >= t->mm_dim && (len <= t->mm_len || dim >= t->mm_long_dim))
        nmod_poly_mat_mul_sd_fft_matmul(res, pmat1, pmat2);
    else
        nmod_poly_mat_mul_sd_fft_direct(res, pmat1, pmat2);
    return;

#endif /* PML_HAVE_MACHINE_VECTORS */

    /* the evaluation points of geometric and vandermonde2 need inverses of
       their differences, which the cardinality tests of the CAN_USE macros
       do not ensure for a composite modulus; Waksman needs an odd one (see
       above). The primality test (< 1us for 64-bit moduli) comes
       last, so that it is only reached when one of these routines is
       wanted, never for the small products. */
    /* TODO this is (as in some other places) a situation where one would like
       to have a suitable point available in some nmod context provided to
       functions (this points would give a good geometric progression) */

    if (dim > 12)
    {
        if (NMOD_POLY_CAN_USE_GEOMETRIC(modn, len) && len > 300 && n_is_prime(modn))
            nmod_poly_mat_mul_geometric(res, pmat1, pmat2);
        else if (NMOD_POLY_CAN_USE_VANDERMONDE2(modn, len) && n_is_prime(modn))
            nmod_poly_mat_mul_vandermonde2(res, pmat1, pmat2);
        else
            nmod_poly_mat_mul(res, pmat1, pmat2);
        /* FIXME small fields (cannot use geom/vdm): should probably call waksman in some cases... */
    }

    else if (dim > 10)
    {
        if (NMOD_POLY_CAN_USE_VANDERMONDE2(modn, len) && len < 200 && n_is_prime(modn))
            nmod_poly_mat_mul_vandermonde2(res, pmat1, pmat2);
        else if (NMOD_POLY_MAT_CAN_USE_WAKSMAN(modn))
            nmod_poly_mat_mul_waksman(res, pmat1, pmat2);
        else
            nmod_poly_mat_mul(res, pmat1, pmat2);
    }

    else if (dim > 8)
    {
        if (NMOD_POLY_CAN_USE_VANDERMONDE2(modn, len) && len < 120 && n_is_prime(modn))
            nmod_poly_mat_mul_vandermonde2(res, pmat1, pmat2);
        else if (NMOD_POLY_MAT_CAN_USE_WAKSMAN(modn))
            nmod_poly_mat_mul_waksman(res, pmat1, pmat2);
        else
            nmod_poly_mat_mul(res, pmat1, pmat2);
    }

    else if (NMOD_POLY_MAT_CAN_USE_WAKSMAN(modn))
        nmod_poly_mat_mul_waksman(res, pmat1, pmat2);

    else
        nmod_poly_mat_mul(res, pmat1, pmat2);
}

