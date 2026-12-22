/*
    Copyright (C) 2025 Vincent Neiger, Éric Schost

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/mpn_extras.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_extra.h"  /* for NMOD_POLY_CAN_USE_GEOMETRIC */
#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_utils.h"
#include "nmod_mat_poly.h"
#include "impl.h"                 /* for PML_NMOD_MAT_MUL_IFMA, views */

/*------------------------------------------------------------*/
/* naive: multiply, truncate, shift                           */
/*------------------------------------------------------------*/

void _nmod_poly_mat_mulmid_naive(nmod_poly_mat_t res,
                                 const nmod_poly_mat_t pmat1, slong len1,
                                 const nmod_poly_mat_t pmat2, slong len2,
                                 slong nlo, slong nhi)
{
    if (len1 == 0 || len2 == 0 || nlo >= nhi)
    {
        nmod_poly_mat_zero(res);
        return;
    }

    nmod_poly_mat_multiply(res, pmat1, pmat2);
    nmod_poly_mat_shift_right_trunc(res, res, nlo, nhi - nlo);
}



/*------------------------------------------------------------*/
/* coeffs: products of coefficient matrices                   */
/*------------------------------------------------------------*/

/* res = sum over l < len1 of A_l * B_[nlo-l, nhi-l), where A_l is the
 * coefficient of degree l of pmat1 and B_[a, b) the matrix of coefficients
 * a, ..., b-1 of each entry of pmat2: for each l, one product of the m x k
 * coefficient A_l by a k x (n (nhi - nlo)) constant matrix (the window of
 * coefficients of each column of pmat2, side by side). */

/* TODO: the name of the function should probably be asymetric (this
 * is good when e.g. pmat1 has low degree compared to pmat2, pmat2 has
 * few columns, etc: we would not apply the same function in the
 * transposed situation); or there could be a switch in this function
 * so that it performs the other symetric action when the parameters are
 * relevant.
 *
 * TODO maybe the input should be mat_poly for pmat1, and poly_mat for pmat2?
 */
void _nmod_poly_mat_mulmid_coeffs(nmod_poly_mat_t res,
                                  const nmod_poly_mat_t pmat1, slong len1,
                                  const nmod_poly_mat_t pmat2, slong len2,
                                  slong nlo, slong nhi)
{
    const slong m = pmat1->r, k = pmat1->c, n = pmat2->c;
    slong L;
    nmod_mat_poly_t A;
    nmod_mat_t Al, B, R;

    nhi = FLINT_MIN(nhi, len1 + len2 - 1);
    if (len1 == 0 || len2 == 0 || nlo >= nhi || m == 0 || n == 0)
    {
        nmod_poly_mat_zero(res);
        return;
    }
    L = nhi - nlo;

    nmod_mat_poly_init(A, m, k, pmat1->modulus);
    nmod_mat_poly_set_trunc_from_poly_mat(A, pmat1, len1);

    nmod_mat_init(B, k, n * L, pmat1->modulus);
    nmod_mat_init(R, m, n * L, pmat1->modulus);

    for (slong l = 0; l < A->length; l++)
    {
        /* B[t, b L + j] = coefficient nlo + j - l of pmat2[t, b] */
        for (slong t = 0; t < k; t++)
        {
            for (slong b = 0; b < n; b++)
            {
                const nmod_poly_struct * f = nmod_poly_mat_entry(pmat2, t, b);
                const slong flen = FLINT_MIN(f->length, len2);
                const slong lo = nlo - l;   /* coefficient of index j = 0 */
                const slong j0 = FLINT_MAX(0, -lo);
                const slong j1 = FLINT_MIN(L, flen - lo);
                nn_ptr row = nmod_mat_entry_ptr(B, t, b * L);

                if (j1 <= j0)
                {
                    _nmod_vec_zero(row, L);
                    continue;
                }
                _nmod_vec_zero(row, j0);
                _nmod_vec_set(row + j0, f->coeffs + lo + j0, j1 - j0);
                _nmod_vec_zero(row + j1, L - j1);
            }
        }

        nmod_mat_poly_coeff_attach(Al, A, l);
        if (l == 0)
            nmod_mat_mul(R, Al, B);
        else
            nmod_mat_addmul(R, R, Al, B);
    }

    if (A->length == 0)
        nmod_mat_zero(R);

    for (slong i = 0; i < m; i++)
    {
        for (slong b = 0; b < n; b++)
        {
            nmod_poly_struct * g = nmod_poly_mat_entry(res, i, b);
            nmod_poly_fit_length(g, L);
            _nmod_vec_set(g->coeffs, nmod_mat_entry_ptr(R, i, b * L), L);
            _nmod_poly_set_length(g, L);
            _nmod_poly_normalise(g);
        }
    }

    nmod_mat_clear(R);
    nmod_mat_clear(B);
    nmod_mat_poly_clear(A);
}

/*------------------------------------------------------------*/
/* slices: the long operand cut into slices (see impl.h)      */
/*------------------------------------------------------------*/

void _nmod_poly_mat_mulmid_slices_columns(nmod_poly_mat_t res,
                                          const nmod_poly_mat_t pmat1, slong len1,
                                          const nmod_poly_mat_t pmat2, slong len2,
                                          slong nlo, slong nhi, slong d)
{
    const slong n = pmat2->c;
    const slong sl = d + len1 - 1;   /* length of the slices */
    slong L, e, s;
    slong * orders;
    nmod_poly_mat_t S, E, T;

    nhi = FLINT_MIN(nhi, len1 + len2 - 1);
    if (len1 <= 0 || len2 <= 0 || nlo >= nhi
        || pmat1->r == 0 || pmat1->c == 0 || n == 0)
    {
        nmod_poly_mat_zero(res);
        return;
    }
    L = nhi - nlo;
    e = (L + d - 1) / d;

    /* piece j, coefficients [nlo + j d, nlo + (j+1) d) of the product, is
     * the window [len1 - 1, len1 - 1 + d) of pmat1 times the slice of pmat2
     * of length sl starting at s + j d, s = nlo - (len1 - 1); if s < 0, the
     * slices are taken from S = x^(-s) (pmat2 mod x^nhi), starting at j d */
    s = nlo - (len1 - 1);
    if (s >= 0)
        _nmod_poly_mat_view_init_slices_columns(E, pmat2, e, s, d, sl, nhi);
    else
    {
        nmod_poly_mat_init(S, pmat2->r, n, pmat2->modulus);
        nmod_poly_mat_set_trunc(S, pmat2, nhi);
        nmod_poly_mat_shift_left(S, S, -s);
        _nmod_poly_mat_view_init_slices_columns(E, S, e, 0, d, sl, nhi - s);
    }

    /* E and S are cleared before res is written: res may alias pmat1 or
     * pmat2 */
    nmod_poly_mat_init(T, pmat1->r, n * e, pmat1->modulus);
    _nmod_poly_mat_mulmid_dispatch(T, pmat1, len1, E, sl, len1 - 1, len1 - 1 + d);
    _nmod_poly_mat_view_clear(E);
    if (s < 0)
        nmod_poly_mat_clear(S);

    /* the pieces, side by side (no overlap), then the last one truncated */
    orders = (slong *) flint_malloc(n * sizeof(slong));
    for (slong b = 0; b < n; b++)
        orders[b] = L;
    nmod_poly_mat_compress_columns(res, T, orders, d);
    nmod_poly_mat_truncate(res, L);

    flint_free(orders);
    nmod_poly_mat_clear(T);
}

void _nmod_poly_mat_mulmid_slices_rows(nmod_poly_mat_t res,
                                       const nmod_poly_mat_t pmat1, slong len1,
                                       const nmod_poly_mat_t pmat2, slong len2,
                                       slong nlo, slong nhi, slong d)
{
    const slong m = pmat1->r;
    const slong sl = d + len2 - 1;   /* length of the slices */
    slong L, e, s;
    slong * orders;
    nmod_poly_mat_t S, E, T;

    nhi = FLINT_MIN(nhi, len1 + len2 - 1);
    if (len1 <= 0 || len2 <= 0 || nlo >= nhi
        || m == 0 || pmat1->c == 0 || pmat2->c == 0)
    {
        nmod_poly_mat_zero(res);
        return;
    }
    L = nhi - nlo;
    e = (L + d - 1) / d;

    /* as above, with the roles of the operands exchanged */
    s = nlo - (len2 - 1);
    if (s >= 0)
        _nmod_poly_mat_view_init_slices_rows(E, pmat1, e, s, d, sl, nhi);
    else
    {
        nmod_poly_mat_init(S, m, pmat1->c, pmat1->modulus);
        nmod_poly_mat_set_trunc(S, pmat1, nhi);
        nmod_poly_mat_shift_left(S, S, -s);
        _nmod_poly_mat_view_init_slices_rows(E, S, e, 0, d, sl, nhi - s);
    }

    nmod_poly_mat_init(T, m * e, pmat2->c, pmat1->modulus);
    _nmod_poly_mat_mulmid_dispatch(T, E, sl, pmat2, len2, len2 - 1, len2 - 1 + d);
    _nmod_poly_mat_view_clear(E);
    if (s < 0)
        nmod_poly_mat_clear(S);

    orders = (slong *) flint_malloc(m * sizeof(slong));
    for (slong a = 0; a < m; a++)
        orders[a] = L;
    nmod_poly_mat_compress_rows(res, T, orders, d);
    nmod_poly_mat_truncate(res, L);

    flint_free(orders);
    nmod_poly_mat_clear(T);
}

void _nmod_poly_mat_mulmid_mul_slices_columns(nmod_poly_mat_t res,
                                              const nmod_poly_mat_t pmat1, slong len1,
                                              const nmod_poly_mat_t pmat2, slong len2,
                                              slong nlo, slong nhi, slong d)
{
    slong k1, h1, k2, h2;
    nmod_poly_mat_t view2;

    nhi = FLINT_MIN(nhi, len1 + len2 - 1);
    if (len1 <= 0 || len2 <= 0 || nlo >= nhi)
    {
        nmod_poly_mat_zero(res);
        return;
    }

    /* the product below works on a view of pmat2, in which it cannot detect
     * an alias of res */
    if (res == pmat1 || res == pmat2)
    {
        nmod_poly_mat_t tmp;
        nmod_poly_mat_init(tmp, pmat1->r, pmat2->c, pmat1->modulus);
        _nmod_poly_mat_mulmid_mul_slices_columns(tmp, pmat1, len1, pmat2, len2, nlo, nhi, d);
        nmod_poly_mat_swap_entrywise(res, tmp);
        nmod_poly_mat_clear(tmp);
        return;
    }

    /* the coefficients of pmat2 below k2 and from h2 do not contribute to
     * the window; pmat1 is taken whole (k1 = 0, h1 is not used) */
    _nmod_poly_mat_mulmid_reduce_operands(&k1, &h1, &k2, &h2, len1, len2, nlo, nhi, 2);
    _nmod_poly_mat_view_init_coeffs(view2, pmat2, k2, h2);
    _nmod_poly_mat_mul_slices_columns(res, pmat1, view2, h2 - k2, d);
    _nmod_poly_mat_view_clear(view2);
    nmod_poly_mat_shift_right_trunc(res, res, nlo - k2, nhi - nlo);
}

void _nmod_poly_mat_mulmid_mul_slices_rows(nmod_poly_mat_t res,
                                           const nmod_poly_mat_t pmat1, slong len1,
                                           const nmod_poly_mat_t pmat2, slong len2,
                                           slong nlo, slong nhi, slong d)
{
    slong k1, h1, k2, h2;
    nmod_poly_mat_t view1;

    nhi = FLINT_MIN(nhi, len1 + len2 - 1);
    if (len1 <= 0 || len2 <= 0 || nlo >= nhi)
    {
        nmod_poly_mat_zero(res);
        return;
    }

    if (res == pmat1 || res == pmat2)
    {
        nmod_poly_mat_t tmp;
        nmod_poly_mat_init(tmp, pmat1->r, pmat2->c, pmat1->modulus);
        _nmod_poly_mat_mulmid_mul_slices_rows(tmp, pmat1, len1, pmat2, len2, nlo, nhi, d);
        nmod_poly_mat_swap_entrywise(res, tmp);
        nmod_poly_mat_clear(tmp);
        return;
    }

    /* as above, with the roles of the operands exchanged (k2 = 0) */
    _nmod_poly_mat_mulmid_reduce_operands(&k1, &h1, &k2, &h2, len1, len2, nlo, nhi, 1);
    _nmod_poly_mat_view_init_coeffs(view1, pmat1, k1, h1);
    _nmod_poly_mat_mul_slices_rows(res, view1, h1 - k1, pmat2, d);
    _nmod_poly_mat_view_clear(view1);
    nmod_poly_mat_shift_right_trunc(res, res, nlo - k1, nhi - nlo);
}

/*------------------------------------------------------------*/
/* general interfaces                                         */
/*------------------------------------------------------------*/

void _nmod_poly_mat_mulmid(nmod_poly_mat_t res,
                           const nmod_poly_mat_t pmat1, slong len1,
                           const nmod_poly_mat_t pmat2, slong len2,
                           slong nlo, slong nhi)
{
    int rows;
    slong d;

    /* zero matrices or empty target coefficient indices */
    if (len1 == 0 || len2 == 0 || nlo >= nhi)
    {
        nmod_poly_mat_zero(res);
        return;
    }

    /* slices of the long operand (rule in impl.h); tested before the
     * products of coefficient matrices of the dispatcher */
    d = _nmod_poly_mat_mulmid_slices_wanted(&rows, pmat1->r, pmat1->c, pmat2->c,
                                            len1, len2, nlo, nhi, pmat1->modulus);
    if (d > 0)
    {
        if (_nmod_poly_mat_mulmid_slices_via_mul(len1, len2, nlo))
        {
            if (rows)
                _nmod_poly_mat_mulmid_mul_slices_rows(res, pmat1, len1, pmat2, len2, nlo, nhi, d);
            else
                _nmod_poly_mat_mulmid_mul_slices_columns(res, pmat1, len1, pmat2, len2, nlo, nhi, d);
        }
        else
        {
            if (rows)
                _nmod_poly_mat_mulmid_slices_rows(res, pmat1, len1, pmat2, len2, nlo, nhi, d);
            else
                _nmod_poly_mat_mulmid_slices_columns(res, pmat1, len1, pmat2, len2, nlo, nhi, d);
        }
        return;
    }

    _nmod_poly_mat_mulmid_dispatch(res, pmat1, len1, pmat2, len2, nlo, nhi);
}

#if PML_HAVE_MACHINE_VECTORS
/* whether the rule of _nmod_poly_mat_mulmid_dispatch takes its short-operand
   branch (products of coefficient matrices), for shapes that are not thin
   (pmat1 with at least two rows and columns); stored = 1: against stored
   transforms (see _nmod_poly_mat_mulmid_short_left) */
static int _nmod_poly_mat_mulmid_short_left_branch(const nmod_poly_mat_t pmat1, slong len1,
                                                   const nmod_poly_mat_t pmat2, slong len2,
                                                   slong nhi, int kind, int stored)
{
    return len1 <= len2 && 4 * len1 <= FLINT_MIN(nhi, len1 + len2 - 1)
        && _nmod_poly_mat_mulmid_short_left(kind, FLINT_MIN(FLINT_MIN(pmat1->r, pmat1->c),
                                                            pmat2->c), len1, stored);
}

/* whether the rule of _nmod_poly_mat_mulmid_dispatch takes its branch of
   FLINT's product for a very short left operand (shapes that are not thin);
   stored = 1: moreover faster than stored transforms of pmat2 (see
   _nmod_poly_mat_mulmid_short_left_flint) */
static int _nmod_poly_mat_mulmid_short_left_flint_branch(const nmod_poly_mat_t pmat1, slong len1,
                                                         const nmod_poly_mat_t pmat2, slong len2,
                                                         slong nhi, int stored)
{
    nhi = FLINT_MIN(nhi, len1 + len2 - 1);
    return pmat1->r >= 2 && pmat1->c >= 2 && len1 <= len2 && 4 * len1 <= nhi
        && _nmod_poly_mat_mulmid_short_left_flint(
                _nmod_poly_mat_mulmid_kind(pmat1->modulus, pmat1->c, len1, len2),
                pmat1->r, pmat1->c, pmat2->c, len1, nhi, stored);
}
#endif

void _nmod_poly_mat_mulmid_dispatch(nmod_poly_mat_t res,
                                    const nmod_poly_mat_t pmat1, slong len1,
                                    const nmod_poly_mat_t pmat2, slong len2,
                                    slong nlo, slong nhi)
{
    /* zero matrices or empty target coefficient indices */
    if (len1 == 0 || len2 == 0 || nlo >= nhi)
    {
        nmod_poly_mat_zero(res);
        return;
    }

    /* TODO handle constant pmat1 or pmat2 properly */

#if PML_HAVE_MACHINE_VECTORS
    /* 2026-12 A very short left operand (at most a quarter of the window),
       shapes that are not thin: FLINT's nmod_poly_mat_mul followed by a
       truncation (not PML's nmod_poly_mat_multiply, slower here),
       by a rule per family of machines (_nmod_poly_mat_mulmid_short_left_flint
       in impl.h); before the products of coefficient matrices below, which
       it beats on some machines even for a constant left operand. */
    if (_nmod_poly_mat_mulmid_short_left_flint_branch(pmat1, len1, pmat2, len2, nhi, 0))
    {
        nmod_poly_mat_mul(res, pmat1, pmat2);
        nmod_poly_mat_shift_right_trunc(res, res, nlo, nhi - nlo);
        return;
    }
#endif

    /*
        2026-11 A short left operand and few columns: products of
        coefficient matrices (_nmod_poly_mat_mulmid_coeffs), whose cost is
        about len1 constant matrix products k x k x (n (nhi - nlo)) for pmat1 
        of size k x k and pmat2 with n columns.

        Rule (impl.h) measured on Zen 4, Ice Lake, Cascade Lake and Apple
        M4 (k = 2 to 256, n = 1 to 16, len1 = 2 to 64, windows of len1 to 64
        len1 coefficients): time of the rule over the best routine 1.01 to 1.06
        on average at 30 and 50 bits with K = 64, and 1.01 to 1.02 at 60 bits
        with K_LARGE = 16 and MAX_LARGE = 32 (K = 64 there: 1.07 to 1.11); the
        switch at 52 bits is where FLINT's SIMD kernels for nmod_mat_mul stop
        (sandbox: K = 64 still best at 52 bits, the other rule at 56).
    */
    {
        const slong k = FLINT_MIN(pmat1->r, pmat1->c);
        const double t = (double) len1 * (double) pmat2->c;
        int coeffs;

        if (FLINT_BIT_COUNT(pmat1->modulus) <= NMOD_POLY_MAT_MULMID_COEFFS_BITS)
            coeffs = (t * t <= (double) NMOD_POLY_MAT_MULMID_COEFFS_K * (double) k);
        else
            coeffs = (t <= (double) NMOD_POLY_MAT_MULMID_COEFFS_MAX_LARGE
                      && t * t <= (double) NMOD_POLY_MAT_MULMID_COEFFS_K_LARGE * (double) k);

        if (k >= 2 && coeffs)
        {
            _nmod_poly_mat_mulmid_coeffs(res, pmat1, len1, pmat2, len2, nlo, nhi);
            return;
        }
    }

#if PML_HAVE_MACHINE_VECTORS
    /*
        2026-10-01 Thresholds fitted on square balanced middle products
        (nlo = nhi/2, len1 = nlo + 1, len2 = nhi, the shape of the
        approximant basis algorithms; nhi a power of two, and 1.5 times
        one) on Zen 4, one thread, against FLINT-dev with the new
        nmod_mat_mul kernels, over a 21- and a 50-bit FFT prime, a 30-bit
        and a 60-bit prime. Against the previous rule (geometric from
        dimension 8 on, naive below), on the same measurements: average
        slowdown with respect to the best routine 2.29 -> 1.04, 95th
        percentile 8.0 -> 1.3.

        2026-10-15 Refitted on Zen 4 against FLINT main (#2842 merged,
        SIMD transpose #2871) and the 2026-10-15 product thresholds, same
        moduli and shapes. naive is the product followed by a truncation,
        and the product of short operands now goes to the Vandermonde
        routines, which made naive the best choice for short windows:
        modulo a 30-bit prime (np == 2) up to nhi = min(dim, 128), a 1.5-5x
        gain over the previous rule there. Over 1096 points: average
        slowdown 1.13 -> 1.016, 95th percentile 2.44 -> 1.15, worst
        11.1 -> 1.46.

        2026-10-16 thresholds fitted on Zen 4 with the transposed Vandermonde
        routines (same shapes; a 21- and a 50-bit FFT prime, a 30-bit and
        a generic 50-bit prime, a 60-bit prime; 1760 points). They replace
        naive and geometric: on short windows they are faster than both
        everywhere except at dimension 2, where all are within a few
        microseconds. Average slowdown with respect to the best routine,
        against the previous rule (which was fitted on a Xeon): 1.025 ->
        1.014 for a single transform, 1.010 -> 1.004 with several
        transforms and p of at most 52 bits, 1.058 -> 1.002 above 52 bits;
        95th percentile at most 1.13.

        2026-10-17 Refitted on Zen 4 with the transposed fft_small middle
        products and the corrected point-major layout of sd_fft_matmul
        (whose transforms had been slowed down severalfold by cache
        conflicts, at dimensions such as 16, 32 and 64). sd_fft_matmul is
        now the fastest fft_small routine from dimension 16-32, against
        96-128 before, and it takes over a good part of the windows of
        the Vandermonde routines. Same moduli; shapes lo=8 hi=16, lo=6
        hi=12 and lo=4 hi=12 of p-mulmid_tune (the last one is the
        residual of a generic pmbasis after the shift of
        nmod_poly_mat_mulmid); budget 5 s; the 60-bit data stops at
        dimension 512 of the first shape, and was completed by a separate
        run (budget 15 s) from which the rule above 52 bits was adjusted.
        Over 2074 points, slowdown with respect to the best routine,
        previous rule -> new rule: average 1.144 -> 1.006 for a single
        transform, 1.027 -> 1.010 for p <= 40 bits, 1.021 -> 1.006 for
        p <= 52 bits, 1.075 -> 1.005 above 52 bits; 95th percentile
        1.60 -> 1.05; worst 2.55 -> 1.42.

        2026-10-19 Refitted on an Ice Lake server (Xeon Gold 6354, with
        AVX512-IFMA, budget 10 s) together with the Zen 4 data above, and
        separately on an Apple M4 Max (budget 5 s); seven moduli (21- and
        50-bit FFT primes, 30-, 40-, 50-, 52- and 60-bit primes), shapes
        lo/hi = 8/16, 6/12, 4/12 and 12/16 of p-mulmid_tune. The two
        families differ (see impl.h): without the IFMA kernel of
        nmod_mat_mul, the Vandermonde routines and sd_fft_matmul are slower
        relative to sd_fft_direct (on the M4, sd_fft_direct wins up to
        dimension 32-48 except for small single-transform moduli, and
        vandermonde2 covers much longer windows with several transforms),
        and the table of one family loses 7-9% on average on the other.
        geometric is the fastest at 4 points out of about 4400 on the M4,
        by at most 8%, and not elsewhere. Slowdown with respect to the best
        routine, previous rule -> new rule: Ice Lake average 1.020 ->
        1.010 (95th percentile 1.14 -> 1.07), M4 1.066 -> 1.013 (1.51 ->
        1.10), Zen 4 1.007 -> 1.010.

        The rule: the Vandermonde routines up to nhi = 16 at dimension at
        most 4, and above up to nhi = min(max(lo, a2 * dim / 2), cap),
        vandermonde1 up to vdm1, vandermonde2 above (they need a prime
        modulus, and naive takes their place otherwise up to nhi = 16);
        the windowed fft_small routines everything else, sd_fft_matmul from
        dimension mm_dim except for long windows (nhi above mm_nhi) below
        dimension mm_long_dim, where its grouping under the memory bound
        costs more than it saves, sd_fft_direct otherwise; see the tables
        below. They transform at length about nhi (a power of two N
        fitting the window, or the transposed product when it is shorter,
        see impl.h).
    */
    {
        const ulong modn = pmat1->modulus;
        const slong dim = n_cbrt(pmat1->r * pmat1->c * pmat2->c);
        const flint_bitcnt_t modbits = FLINT_BIT_COUNT(modn);
        /* 0, 1: a single transform, p of at most 32 bits or more; several
           transforms and 2: p of at most PML_NMOD_MAT_MUL_SMALL_BITS bits,
           3: at most 52 bits, 4: more */
        const int kind = _nmod_poly_mat_mulmid_kind(modn, pmat1->c, len1, len2);

        /* thin shapes, i.e. a row vector times a matrix (pmat1->r == 1) or
           an inner dimension 1: the thresholds below were fitted on square
           shapes, and the Vandermonde routines have little to amortize
           their evaluations on, except for very few points. The rule:
           - vandermonde1 for short products, with at most vdm_npts points,
             of not too small matrices (dimension at least 6, e.g. 1 x 16
             times 16 x 16), where the plain product is dominated by the
             overhead of its many short polynomial products;
           - otherwise the product (FLINT's nmod_poly_mat_mul for such
             shapes, see nmod_poly_mat_multiply) followed by a truncation,
             when the shorter operand has length at most naive_len: its cost
             is about len1 * len2 per entry, against about the transform
             length of the longer one for sd_fft_direct;
           - sd_fft_direct otherwise.
           A matrix times a column vector (pmat2->c == 1) keeps the rule for
           square shapes: there, the Vandermonde routines are faster than
           naive modulo a 30-bit prime.

           2026-11 Measured with mulmid_bench.sh on Zen 4 and Ice Lake (with
           AVX512-IFMA) and Apple M4, 30-, 50- and 60-bit primes, 1 x m times
           m x m for m = 2..128, operands of length 4..64, low and balanced
           windows, against the rule for square shapes:
           - with IFMA, vandermonde1 is the fastest up to about 7 points,
             and for the 50-bit prime (several transforms, kind 3) up to
             about 31 points; beyond, it is up to 2-3x slower than naive or
             sd_fft_direct; without IFMA (M4), it only helps for very few
             points (3 for p above PML_NMOD_MAT_MUL_SMALL_BITS bits);
           - naive is the fastest for balanced operands up to length 16,
             except with IFMA for p above PML_NMOD_MAT_MUL_SMALL_BITS bits,
             where sd_fft_direct is faster from length 16 (by 1.2-1.7x for
             m >= 16); for unbalanced operands (e.g. lengths 4 and 32 or 64,
             as in the low product of Dixon's lifting), naive was 2-4x faster
             than all the others on a Xeon with IFMA;
           - gains against the rule for square shapes: up to 5-20x for
             m <= 4, typically 1.5-2.7x elsewhere.
           An exception for IFMA and the 50-bit prime (kind 3), which kept
           the rule for square shapes for unbalanced operands, was removed
           in 2026-12: on later measurements, naive is faster on these very
           shapes, and the exception also sent shapes far outside its range
           to the routines of the square rule (1 x 32 times 32 x 32 of
           lengths 2 and 257 went to sd_fft_direct, 44x slower than naive).

           2026-12 One row times m x m, with longer operands (low products
           Q B mod x^N with Q short or about as long as B): naive rather
           than sd_fft_direct for the shorter operand of length up to 32,
           and for low windows up to length about 64, or 128 when the other
           is at least twice as long; see _nmod_poly_mat_mulmid_row_naive
           (impl.h). */
        if (pmat1->r == 1 || pmat1->c == 1)
        {
            const slong npts = FLINT_MIN(len1, len2)
                               + FLINT_MIN(nhi, len1 + len2 - 1) - nlo - 1;
#if PML_NMOD_MAT_MUL_IFMA
            const slong vdm_npts = (kind == 3) ? 31 : 7;
            const slong naive_len = (modbits <= PML_NMOD_MAT_MUL_SMALL_BITS) ? 16 : 8;
#else
            const slong vdm_npts = (modbits <= PML_NMOD_MAT_MUL_SMALL_BITS) ? 7 : 3;
            const slong naive_len = 16;
#endif
            if (dim >= 6 && npts <= vdm_npts && NMOD_POLY_CAN_USE_VANDERMONDE1(modn, npts)
                && n_is_prime(modn))
                _nmod_poly_mat_mulmid_vandermonde1(res, pmat1, len1, pmat2, len2, nlo, nhi);
#if !PML_NMOD_MAT_MUL_IFMA
            /* a single (direct) transform, one row, unbalanced operands, the
               shorter of length at least 16: sd_fft_direct, faster than
               naive there without IFMA (measured on Meteor Lake and the M4,
               2026-12) */
            else if (kind <= 1 && pmat1->r == 1 && FLINT_MIN(len1, len2) >= 16
                     && 4 * FLINT_MIN(len1, len2) <= FLINT_MAX(len1, len2))
                _nmod_poly_mat_mulmid_sd_fft_direct(res, pmat1, len1, pmat2, len2, nlo, nhi);
#endif
            else if (FLINT_MIN(len1, len2) <= naive_len
                     || (pmat1->r == 1 && _nmod_poly_mat_mulmid_row_naive(len1, len2, nlo)))
                _nmod_poly_mat_mulmid_naive(res, pmat1, len1, pmat2, len2, nlo, nhi);
            else
                _nmod_poly_mat_mulmid_sd_fft_direct(res, pmat1, len1, pmat2, len2, nlo, nhi);
            return;
        }

        /* 2026-12 A very short left operand (at most a quarter of the
           window, which excludes the shapes the tables below were fitted
           on): products of coefficient matrices, as in the rule above for
           few columns, when len1 <= a + b / s, with s the smallest of the
           three dimensions and (a, b) depending on kind
           (_nmod_poly_mat_mulmid_short_left in impl.h). Their cost is about
           len1 products of constant matrices with s rows or columns, against
           transforms of length about nhi of operands with s rows or columns
           for the routines below, whose cost per useful product is the
           larger the smaller s is. FLINT's nmod_poly_mat_mul is tried
           before (see the beginning of this function). For larger
           dimensions and short windows, the routines below are faster
           unless len1 is very small (_nmod_poly_mat_mulmid_short_left_large
           in impl.h). */
        if (!_nmod_poly_mat_mulmid_short_left_large(kind, dim, len1, nhi)
            && _nmod_poly_mat_mulmid_short_left_branch(pmat1, len1, pmat2, len2, nhi, kind, 0))
        {
            _nmod_poly_mat_mulmid_coeffs(res, pmat1, len1, pmat2, len2, nlo, nhi);
            return;
        }

        /* the Vandermonde routines up to nhi = min(max(lo, a2 * dim / 2), cap),
           vandermonde1 up to vdm1; sd_fft_matmul from dimension mm_dim, for
           nhi at most mm_nhi unless the dimension is at least mm_long_dim */
        typedef struct { slong lo, a2, cap, vdm1, mm_dim, mm_nhi, mm_long_dim; } _thr_t;
#if PML_NMOD_MAT_MUL_IFMA
        static const _thr_t thr[5] = {
            { 24,  4,   24, 24, 16, WORD_MAX,  0 },
            {  0,  4,   24, 24, 16, WORD_MAX,  0 },
            {  0, 16,  384, 32, 24, WORD_MAX,  0 },
            {  0, 32, 1024, 32, 16,     3072, 64 },
            {  0,  4,   12,  9, 16,     3072, 64 } };
#else
        static const _thr_t thr[5] = {
            {  0,  4,   24, 12, 12, WORD_MAX,   0 },
            {  0,  1,   12,  9, 48, WORD_MAX,   0 },
            { 48, 16, 1024, 16, 48,     1024, 128 },
            {  0,  8,  384,  9, 96, WORD_MAX,   0 },
            { 48,  4,  384,  9, 48,      768, 128 } };
#endif
        const _thr_t * t = thr + kind;
        const slong vdm_nhi = (dim <= 4) ? 16
                              : FLINT_MIN(FLINT_MAX(t->lo, t->a2 * dim / 2), t->cap);
        const slong vdm1_nhi = t->vdm1;

        /* the Vandermonde points must be distinct with invertible
           differences, hence the primality test, which comes last so as to
           be reached only for the windows where they are wanted */
        if (nhi <= vdm_nhi)
        {
            const slong npts = FLINT_MIN(len1, len2)
                               + FLINT_MIN(nhi, len1 + len2 - 1) - nlo - 1;
            if (nhi <= vdm1_nhi && NMOD_POLY_CAN_USE_VANDERMONDE1(modn, npts)
                && n_is_prime(modn))
            {
                _nmod_poly_mat_mulmid_vandermonde1(res, pmat1, len1, pmat2, len2, nlo, nhi);
                return;
            }
            if (NMOD_POLY_CAN_USE_VANDERMONDE2(modn, npts) && n_is_prime(modn))
            {
                _nmod_poly_mat_mulmid_vandermonde2(res, pmat1, len1, pmat2, len2, nlo, nhi);
                return;
            }
            /* composite modulus, or not enough points */
            if (nhi <= 16)
            {
                _nmod_poly_mat_mulmid_naive(res, pmat1, len1, pmat2, len2, nlo, nhi);
                return;
            }
        }

        if (dim >= t->mm_dim && (nhi <= t->mm_nhi || dim >= t->mm_long_dim))
            _nmod_poly_mat_mulmid_sd_fft_matmul(res, pmat1, len1, pmat2, len2, nlo, nhi);
        else
            _nmod_poly_mat_mulmid_sd_fft_direct(res, pmat1, len1, pmat2, len2, nlo, nhi);
        return;
    }
#endif /* PML_HAVE_MACHINE_VECTORS */

    /* TODO rough thresholds, not finely tuned */
#if (__FLINT_VERSION == 3 && __FLINT_VERSION_MINOR >= 6)
    if (NMOD_POLY_CAN_USE_GEOMETRIC(pmat1->modulus, nhi)
        && ((pmat1->r >= 8 && pmat2->c >= 2) || (pmat1->r >= 2 && pmat2->c >= 8))
        && (len1 <= nlo+1 || len2 <= nlo+1)
        && n_is_prime(pmat1->modulus))
        _nmod_poly_mat_mulmid_geometric(res, pmat1, len1, pmat2, len2, nlo, nhi);

    else
#endif
        _nmod_poly_mat_mulmid_naive(res, pmat1, len1, pmat2, len2, nlo, nhi);
}

void nmod_poly_mat_mulmid(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, const nmod_poly_mat_t pmat2,
                          slong nlo, slong nhi)
{
    PML_ASSERT(nlo >= 0);
    PML_ASSERT(nhi >= 0);

    const slong len1 = nmod_poly_mat_max_length(pmat1);
    const slong len2 = nmod_poly_mat_max_length(pmat2);
    nhi = FLINT_MIN(nhi, len1 + len2 - 1);

    /* zero matrices or empty target coefficient indices */
    if (len1 == 0 || len2 == 0 || nlo >= nhi)
    {
        nmod_poly_mat_zero(res);
        return;
    }

    /* reductions (_nmod_poly_mat_mulmid_reduce_operands, side 0), as views of
     * the operands (no coefficient is copied):
     * - an operand longer than nhi is truncated at nhi;
     * - then, as in the shapes for which the routines were tuned, at most
     *   one operand drops its useless low coefficients: if len1 <= len2 and
     *   len1 <= nlo, the coefficients of pmat2 below k2 = nlo - len1 + 1
     *   do not contribute to [nlo, nhi); otherwise, if len2 <= nlo, those of
     *   pmat1 below k1 = nlo - len2 + 1 do not contribute.
     * Dropping the useless coefficients of both operands would be valid as
     * well, but it shortens the window without changing the number of
     * points of the evaluation-based routines, and the dispatch, which uses
     * nhi, then makes worse choices: e.g. 2x slower on Zen 4 for 64 x 64
     * matrices of length 32 and the window [48, 63), modulo a 30-bit prime. */
    slong k1, h1, k2, h2;
    _nmod_poly_mat_mulmid_reduce_operands(&k1, &h1, &k2, &h2, len1, len2, nlo, nhi, 0);
    const int reduce1 = (k1 > 0 || h1 < len1);
    const int reduce2 = (k2 > 0 || h2 < len2);

    if (!reduce1 && !reduce2)
    {
        _nmod_poly_mat_mulmid(res, pmat1, len1, pmat2, len2, nlo, nhi);
        return;
    }

    /* the operands are replaced by views of their useful coefficients,
     * which the routines called below cannot detect as aliases of res */
    if (res == pmat1 || res == pmat2)
    {
        nmod_poly_mat_t tmp;
        nmod_poly_mat_init(tmp, pmat1->r, pmat2->c, pmat1->modulus);
        nmod_poly_mat_mulmid(tmp, pmat1, pmat2, nlo, nhi);
        nmod_poly_mat_swap_entrywise(res, tmp);
        nmod_poly_mat_clear(tmp);
        return;
    }

    nmod_poly_mat_t view1, view2;
    if (reduce1)
        _nmod_poly_mat_view_init_coeffs(view1, pmat1, k1, h1);
    if (reduce2)
        _nmod_poly_mat_view_init_coeffs(view2, pmat2, k2, h2);

    _nmod_poly_mat_mulmid(res, reduce1 ? view1 : pmat1, h1 - k1,
                               reduce2 ? view2 : pmat2, h2 - k2,
                               nlo - k1 - k2, nhi - k1 - k2);

    if (reduce1)
        _nmod_poly_mat_view_clear(view1);
    if (reduce2)
        _nmod_poly_mat_view_clear(view2);
}

/*------------------------------------------------------------*/
/* middle products by a fixed right operand                   */
/*------------------------------------------------------------*/

void _nmod_poly_mat_mulmid_precomp_right_init(nmod_poly_mat_mulmid_precomp_right_t pre,
                                              const nmod_poly_mat_t pmat2,
                                              slong len1, slong nlo, slong nhi,
                                              int method)
{
    PML_ASSERT(nlo >= 0);

    const slong len2 = nmod_poly_mat_max_length(pmat2);

    pre->pmat2 = pmat2;
    pre->len1 = len1;
    pre->nlo = nlo;
    pre->nhi = nhi;
    pre->shift = 0;
    pre->row_len1 = 0;
    pre->automatic = (method < 0);
    pre->fft = NULL;

    /* for the stored transforms only: a longer pmat1 calls
     * nmod_poly_mat_mulmid, on the whole requested window */
    nhi = FLINT_MIN(nhi, FLINT_MAX(len1 + len2 - 1, 0));

    if (method == 0 || len1 <= 0 || len2 == 0 || nlo >= nhi
        || pmat2->r == 0 || pmat2->c == 0)
        return;

    /* as in nmod_poly_mat_mulmid: pmat2 is truncated at nhi, and when the
     * entries of pmat1 are not longer than those of pmat2 nor than nlo, its
     * coefficients below nlo - len1 + 1 are dropped; the products then
     * compute the window [nlo - shift, nhi - shift). pmat1 is not known
     * here: it keeps its low coefficients even when k1 > 0. */
    slong k1, h1, k2, h2;
    _nmod_poly_mat_mulmid_reduce_operands(&k1, &h1, &k2, &h2, len1, len2, nlo, nhi, 0);

    /* automatic choice: stored transforms when the left operands are not
     * short (len1 at least NMOD_POLY_MAT_MULMID_PRECOMP_MIN_LEN1, impl.h;
     * below, the plain middle products use other routines than the
     * transforms, or products of short polynomials, and are faster), within
     * a memory bound of the larger of 1 GiB and 16 times the coefficients of
     * pmat2 (method 1: no bound and no length condition); for nlo = 0, the
     * products of one short row call nmod_poly_mat_mulmid (row_len1) */
    if (method < 0 && h1 < _nmod_poly_mat_mulmid_precomp_min_len1(pmat2->modulus))
        return;
    if (method < 0 && nlo == 0)
        pre->row_len1 = _nmod_poly_mat_mulmid_precomp_row_len1(pmat2->modulus,
                                                               pmat2->r, h2 - k2);
    const ulong maxbytes = (method == 1) ? 0
        : FLINT_MAX(UWORD(1) << 30, 16 * (ulong) pmat2->r * pmat2->c * (h2 - k2) * sizeof(ulong));

    if (k2 > 0 || h2 < len2)
    {
        nmod_poly_mat_t view2;
        _nmod_poly_mat_view_init_coeffs(view2, pmat2, k2, h2);
        pre->fft = _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right_init(view2,
                                h1, h2 - k2, nlo - k2, nhi - k2, maxbytes);
        _nmod_poly_mat_view_clear(view2);
    }
    else
        pre->fft = _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right_init(pmat2,
                                h1, h2, nlo, nhi, maxbytes);

    pre->len1 = h1;
    pre->shift = k2;
}

void nmod_poly_mat_mulmid_precomp_right_init(nmod_poly_mat_mulmid_precomp_right_t pre,
                                             const nmod_poly_mat_t pmat2,
                                             slong len1, slong nlo, slong nhi)
{
    _nmod_poly_mat_mulmid_precomp_right_init(pre, pmat2, len1, nlo, nhi, -1);
}

/* whether nmod_poly_mat_mulmid(res, pmat1, pmat2, nlo, nhi), with pmat1 of
 * length len1, takes one of the short-operand branches of the dispatch,
 * after the same reductions of the operands, and is then expected to be
 * faster than the stored transforms of pmat2: FLINT's product, or else the
 * products of coefficient matrices, each with its bound for stored
 * transforms */
static int _nmod_poly_mat_mulmid_short_left_plain(const nmod_poly_mat_t pmat1, slong len1,
                                                  const nmod_poly_mat_t pmat2,
                                                  slong nlo, slong nhi)
{
#if PML_HAVE_MACHINE_VECTORS
    const slong len2 = nmod_poly_mat_max_length(pmat2);
    slong k1, h1, k2, h2;
    int rows;

    if (pmat1->r <= 1 || pmat1->c <= 1 || len1 <= 0 || len2 <= 0)
        return 0;
    nhi = FLINT_MIN(nhi, len1 + len2 - 1);
    if (nlo >= nhi)
        return 0;
    _nmod_poly_mat_mulmid_reduce_operands(&k1, &h1, &k2, &h2, len1, len2, nlo, nhi, 0);
    nlo -= k1 + k2;
    nhi -= k1 + k2;
    if (_nmod_poly_mat_mulmid_slices_wanted(&rows, pmat1->r, pmat1->c, pmat2->c,
                                            h1 - k1, h2 - k2, nlo, nhi, pmat1->modulus) > 0)
        return 0;
    /* FLINT's product: not always faster than the stored transforms */
    if (_nmod_poly_mat_mulmid_short_left_flint_branch(pmat1, h1 - k1, pmat2, h2 - k2, nhi, 0))
        return _nmod_poly_mat_mulmid_short_left_flint_branch(pmat1, h1 - k1, pmat2, h2 - k2,
                                                             nhi, 1);
    return _nmod_poly_mat_mulmid_short_left_branch(pmat1, h1 - k1, pmat2, h2 - k2, nhi,
                    _nmod_poly_mat_mulmid_kind(pmat1->modulus, pmat1->c, h1 - k1, h2 - k2), 1);
#else
    (void) pmat1; (void) len1; (void) pmat2; (void) nlo; (void) nhi;
    return 0;
#endif
}

void nmod_poly_mat_mulmid_precomp_right(nmod_poly_mat_t res,
                                        const nmod_poly_mat_t pmat1,
                                        const nmod_poly_mat_mulmid_precomp_right_t pre,
                                        slong nhi)
{
    nhi = FLINT_MIN(nhi, pre->nhi);

    /* without stored transforms, or with the automatic choice, when the
     * plain middle product is expected to be faster: one short row (see
     * _nmod_poly_mat_mulmid_precomp_right_init), or a short operand for
     * which the dispatch takes FLINT's product or the products of
     * coefficient matrices (the rows of pmat1 are not known at
     * initialization: the transforms are stored all the same) */
    const slong len1 = nmod_poly_mat_max_length(pmat1);
    if (pre->fft == NULL || nhi <= pre->nlo || len1 > pre->len1
        || (pmat1->r == 1 && len1 < pre->row_len1)
        || (pre->automatic
            && _nmod_poly_mat_mulmid_short_left_plain(pmat1, len1, pre->pmat2, pre->nlo, nhi)))
    {
        nmod_poly_mat_mulmid(res, pmat1, pre->pmat2, pre->nlo, nhi);
        return;
    }

    if (pmat1->r == 0 || pre->pmat2->c == 0)
        return;

    /* the window of the stored plan */
    nhi = FLINT_MIN(nhi, pre->len1 + nmod_poly_mat_max_length(pre->pmat2) - 1);

    if (res == pmat1)
    {
        nmod_poly_mat_t tmp;
        nmod_poly_mat_init(tmp, pmat1->r, pre->pmat2->c, pmat1->modulus);
        _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right(tmp, pmat1, pre->fft, nhi - pre->shift);
        nmod_poly_mat_swap_entrywise(res, tmp);
        nmod_poly_mat_clear(tmp);
        return;
    }

    _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right(res, pmat1, pre->fft, nhi - pre->shift);
}

void nmod_poly_mat_mulmid_precomp_right_clear(nmod_poly_mat_mulmid_precomp_right_t pre)
{
    _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right_clear(pre->fft);
    pre->fft = NULL;
}

/*------------------------------------------------------------*/
/* A - Q B with a short result, by wrapped (cyclic) products  */
/*------------------------------------------------------------*/

/* r = ((a mod (x^L - 1)) mod x^N) - p, for L >= N (L = 0: a mod x^N) and p
 * of length at most N; r may alias a, not p */
static void _sub_wrap_entry(nmod_poly_t r, const nmod_poly_t a, const nmod_poly_t p,
                            slong L, slong N)
{
    const slong la = a->length;
    const slong lr = FLINT_MIN(la, N);

    if (r != a)
    {
        nmod_poly_fit_length(r, lr);
        _nmod_vec_set(r->coeffs, a->coeffs, lr);
    }
    /* the coefficients t >= L of a are read before being discarded: they
     * are not written, since L >= N; and lr = N as soon as la > L */
    if (L > 0)
        for (slong t = L; t < la; t += L)
            _nmod_vec_add(r->coeffs, r->coeffs, a->coeffs + t,
                          FLINT_MIN(N, la - t), r->mod);
    _nmod_poly_set_length(r, lr);
    _nmod_poly_normalise(r);
    nmod_poly_sub(r, r, p);
}

/* R = (A mod (x^L - 1) mod x^N) - P entrywise; R may alias A */
static void _sub_wrap_mat(nmod_poly_mat_t R, const nmod_poly_mat_t A,
                          const nmod_poly_mat_t P, slong L, slong N)
{
    for (slong i = 0; i < A->r; i++)
        for (slong j = 0; j < A->c; j++)
            _sub_wrap_entry(nmod_poly_mat_entry(R, i, j), nmod_poly_mat_entry(A, i, j),
                            nmod_poly_mat_entry(P, i, j), L, N);
}

void _nmod_poly_mat_sub_mul_wrap(nmod_poly_mat_t R,
                                 const nmod_poly_mat_t A,
                                 const nmod_poly_mat_t Q,
                                 const nmod_poly_mat_t B,
                                 slong N, int method)
{
    const slong k = A->r;
    const slong n = A->c;

    if (k == 0 || n == 0)
        return;

    if (N <= 0)
    {
        nmod_poly_mat_zero(R);
        return;
    }

    if (R == Q || R == B)
    {
        nmod_poly_mat_t T;
        nmod_poly_mat_init(T, k, n, A->modulus);
        _nmod_poly_mat_sub_mul_wrap(T, A, Q, B, N, method);
        nmod_poly_mat_swap_entrywise(R, T);
        nmod_poly_mat_clear(T);
        return;
    }

    nmod_poly_mat_t P;
    nmod_poly_mat_init(P, k, n, A->modulus);
    slong L = 0;
#if PML_HAVE_MACHINE_VECTORS
    const slong lenQ = nmod_poly_mat_max_length(Q);
    const slong lenB = nmod_poly_mat_max_length(B);
    if (method < 0)
        method = _nmod_poly_mat_wrap_wanted(k, Q->c, B->c, lenQ, lenB, N, A->modulus, 0);
    if (method == 1 && lenQ > 0 && lenB > 0 && Q->c > 0)
    {
        L = _nmod_poly_mat_wrap_length(N);
        _nmod_poly_mat_mul_wrap_sd_fft_direct(P, Q, lenQ, B, lenB, N);
    }
    else
#else
    (void) method;
#endif
        nmod_poly_mat_mulmid(P, Q, B, 0, N);
    _sub_wrap_mat(R, A, P, L, N);
    nmod_poly_mat_clear(P);
}

void _nmod_poly_mat_sub_mul_wrap_precomp_init(_nmod_poly_mat_sub_mul_wrap_precomp_t pre,
                                              const nmod_poly_mat_t B,
                                              slong lenQ, slong N, int method)
{
    pre->B = B;
    pre->lenQ = lenQ;
    pre->N = N;
    pre->method = method;
    pre->L = 0;
    pre->wrap = NULL;

#if PML_HAVE_MACHINE_VECTORS
    const slong lenB = nmod_poly_mat_max_length(B);
    if (method < 0)
        method = (B->r > 0 && B->c > 0)
                 && _nmod_poly_mat_wrap_wanted(1, B->r, B->c, lenQ, lenB, N, B->modulus, 1);
    /* automatic choice: memory bound of nmod_poly_mat_mulmid_precomp_right_init */
    const ulong maxbytes = (pre->method >= 0) ? 0
        : FLINT_MAX(UWORD(1) << 30, 16 * (ulong) B->r * B->c * lenB * sizeof(ulong));
    if (method == 1 && N > 0 && lenQ > 0 && lenB > 0)
        pre->wrap = _nmod_poly_mat_mul_wrap_sd_fft_direct_precomp_right_init(B, lenQ, lenB, N,
                                                                             maxbytes);
    if (pre->wrap != NULL)
    {
        pre->L = _nmod_poly_mat_wrap_length(N);
        return;
    }
#endif

    nmod_poly_mat_mulmid_precomp_right_init(pre->low, B, lenQ, 0, N);
}

void _nmod_poly_mat_sub_mul_wrap_precomp(nmod_poly_mat_t R,
                                         const nmod_poly_mat_t A,
                                         const nmod_poly_mat_t Q,
                                         const _nmod_poly_mat_sub_mul_wrap_precomp_t pre)
{
    const slong k = A->r;
    const slong n = A->c;
    const slong N = pre->N;

    if (k == 0 || n == 0)
        return;

    if (N <= 0)
    {
        nmod_poly_mat_zero(R);
        return;
    }

    if (nmod_poly_mat_max_length(Q) > pre->lenQ)
    {
        _nmod_poly_mat_sub_mul_wrap(R, A, Q, pre->B, N, pre->method);
        return;
    }

    nmod_poly_mat_t P;
    nmod_poly_mat_init(P, k, n, A->modulus);
    if (pre->L > 0)
    {
        if (Q->r > 0 && nmod_poly_mat_max_length(Q) > 0)
            _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right(P, Q, pre->wrap, N);
    }
    else
        nmod_poly_mat_mulmid_precomp_right(P, Q, pre->low, N);
    _sub_wrap_mat(R, A, P, pre->L, N);
    nmod_poly_mat_clear(P);
}

void _nmod_poly_mat_sub_mul_wrap_precomp_clear(_nmod_poly_mat_sub_mul_wrap_precomp_t pre)
{
    if (pre->L > 0)
        _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right_clear(pre->wrap);
    else
        nmod_poly_mat_mulmid_precomp_right_clear(pre->low);
    pre->wrap = NULL;
}
