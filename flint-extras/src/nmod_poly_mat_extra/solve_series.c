/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <string.h>  /* for memmove */

#include <flint/flint.h>
#include <flint/nmod.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/nmod_vec.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_inverse.h"
#include "nmod_poly_mat_linsolve.h"
#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_utils.h"
#include "impl.h"  /* for views, _pml_fft_small_single_transform */

/*------------------------------------------------------------*/
/* helpers                                                    */
/*------------------------------------------------------------*/

/* SOLVE_SERIES_IFMA, SOLVE_SERIES_MATMUL_BITS and the knobs of the choices
   below are in impl.h. */

/* inv0 = A(0)^{-1}, for A square of dimension at least 1; returns 0 if A(0)
 * is singular (inv0 is then undefined) */
static int _solve_series_inv0(nmod_mat_t inv0, const nmod_poly_mat_t A)
{
    nmod_mat_t A0;
    nmod_mat_init(A0, A->r, A->r, A->modulus);
    nmod_poly_mat_get_coeff_mat(A0, A, 0);
    const int ok = nmod_mat_inv(inv0, A0);
    nmod_mat_clear(A0);
    return ok;
}

/* entries of X allocated for len coefficients */
static void _solve_series_fit_length(nmod_poly_mat_t X, slong len)
{
    for (slong i = 0; i < X->r; i++)
        for (slong j = 0; j < X->c; j++)
            nmod_poly_fit_length(nmod_poly_mat_entry(X, i, j), len);
}

/* entries of X set to their first len coefficients, normalized */
static void _solve_series_set_length(nmod_poly_mat_t X, slong len)
{
    for (slong i = 0; i < X->r; i++)
        for (slong j = 0; j < X->c; j++)
        {
            nmod_poly_struct * x = nmod_poly_mat_entry(X, i, j);
            _nmod_poly_set_length(x, len);
            _nmod_poly_normalise(x);
        }
}

/*------------------------------------------------------------*/
/* power series solution: basecase                            */
/*------------------------------------------------------------*/

/* Writing A = sum_i A_i x^i, B = sum_t B_t x^t and X = sum_t X_t x^t, the
 * identity X A = B mod x^prec gives, with d = min(deg(A), prec - 1),
 *     X_t = Bbar_t + sum_{1 <= i <= min(t, d)} X_{t-i} Ahat_i,
 * where Bbar_t = B_t A_0^{-1} (zero for t >= length(B)) and Ahat_i = - A_i
 * A_0^{-1}. This sum is one product of two windows: [X_{t-k} | ... | X_{t-1}]
 * (n x k m) times [Ahat_k; ...; Ahat_1] (the last k m rows of Ahat = [Ahat_d;
 * ...; Ahat_1]), with k = min(t, d).
 *
 * This is Dixon's lifting with order 1 on X (A A_0^{-1}) = B A_0^{-1}, whose
 * constant coefficient is the identity: no truncated inverse, and one
 * product per coefficient. There is no residue: each X_t is "pulled" from
 * the last d coefficients of X, instead of being "pushed" onto the next
 * coefficients of a residue as in nmod_poly_mat_solve_series_dixon.
 *
 * The X_t are computed in a buffer W of n rows and S m columns (S blocks of m
 * columns): when it is full, its first S - d blocks are copied into X, and its
 * last d blocks are moved to the front. The Bbar_t of the coefficients that
 * enter the buffer are computed by one product of the coefficients of B
 * (stacked, n rows per coefficient) by A_0^{-1}. */

/* number of blocks of the buffer in addition to the d blocks kept */
#define SOLVE_SERIES_BASECASE_CHUNK(d) FLINT_MAX(4 * (d), 64)

/* Whether the products of the basecase are computed as n m dot products, with
 * the rows of the transpose AhatT of Ahat: this avoids the overhead of
 * nmod_mat_mul, which dominates for a few dozen operations.
 *
 * 2026-12 Measured on five machines (Xeon Ice Lake SP and Sapphire Rapids
 * with AVX-512 IFMA, Xeon Cascade Lake with AVX-512 without IFMA, Core Ultra 7
 * 165H with AVX2, Apple M4 Max), m = 2 to 12, n = 1 to 8, d = 1 to 32, prec =
 * 32 d to 1024 d, primes of 17, 30, 50 and 60 bits and the FFT prime
 * 1108307720798209 (geometric means per (m, n) over the degrees and moduli):
 * without IFMA, dot products are 1.06 to 2.4 times faster for m <= 6 below
 * 2^50 (they still win up to m = 12 on some of these machines, not on all),
 * and 1.03 to 1.8 times for m <= 4 above; with IFMA, below 2^52, they are 1.07
 * to 2.3 times faster in the region below, and up to 3.2 times slower outside
 * of it (for m = 8 and n = 8). With this rule, the basecase is on average 2% to
 * 10% slower than with the better of the two for each input of that grid,
 * depending on the machine (3% to 32% with dot products for m <= 4 and n m <=
 * 8 only). */
static int _solve_series_basecase_dots(slong m, slong n, ulong modn)
{
    if (n > 8)
        return 0;
#if SOLVE_SERIES_IFMA
    if (FLINT_BIT_COUNT(modn) <= SOLVE_SERIES_MATMUL_BITS)
        return (m <= 2) || (m <= 4 && n * m <= 8) || (m <= 6 && n == 1);
    return (m <= 4);
#else
    return (m <= ((FLINT_BIT_COUNT(modn) <= SOLVE_SERIES_MATMUL_BITS) ? 6 : 4));
#endif
}

/* blocks b0, b0 + 1, ... of W (n x S m) receive Bbar_t = B_t inv0 for t in
 * [t0, t1), t1 <= length(B); Bc and Pc have at least (t1 - t0) n rows and m
 * columns */
static void _basecase_bbar(nmod_mat_t W, slong b0,
                           const nmod_poly_mat_t B, slong t0, slong t1,
                           const nmod_mat_t inv0, nmod_mat_t Bc, nmod_mat_t Pc)
{
    const slong n = B->r;
    const slong m = B->c;
    const slong cnt = t1 - t0;

    if (cnt <= 0)
        return;

    nmod_mat_t Bw, Pw;
    nmod_mat_window_init(Bw, Bc, 0, 0, cnt * n, m);
    nmod_mat_window_init(Pw, Pc, 0, 0, cnt * n, m);

    for (slong i = 0; i < n; i++)
        for (slong j = 0; j < m; j++)
        {
            const nmod_poly_struct * b = nmod_poly_mat_entry(B, i, j);
            for (slong t = t0; t < t1; t++)
                nmod_mat_entry(Bw, (t - t0) * n + i, j) = (t < b->length) ? b->coeffs[t] : 0;
        }

    nmod_mat_mul(Pw, Bw, inv0);

    for (slong t = 0; t < cnt; t++)
        for (slong i = 0; i < n; i++)
            _nmod_vec_set(nmod_mat_entry_ptr(W, i, (b0 + t) * m),
                          nmod_mat_entry_ptr(Pw, t * n + i, 0), m);

    nmod_mat_window_clear(Pw);
    nmod_mat_window_clear(Bw);
}

/* the first cnt blocks of W (n x S m) copied into the coefficients off to
 * off + cnt - 1 of the entries of X, whose previous coefficients are already
 * set; each entry gets space for prec coefficients */
static void _basecase_flush(nmod_poly_mat_t X, const nmod_mat_t W,
                            slong off, slong cnt, slong prec)
{
    const slong m = X->c;
    for (slong i = 0; i < X->r; i++)
    {
        nn_srcptr w = nmod_mat_entry_ptr(W, i, 0);
        for (slong j = 0; j < m; j++)
        {
            nmod_poly_struct * x = nmod_poly_mat_entry(X, i, j);
            nmod_poly_fit_length(x, prec);
            for (slong b = 0; b < cnt; b++)
                x->coeffs[off + b] = w[b * m + j];
            _nmod_poly_set_length(x, off + cnt);
            _nmod_poly_normalise(x);
        }
    }
}

/* the basecase algorithm (see impl.h); dots: products by dot products (1), by
 * nmod_mat_mul (0), or the automatic choice (-1); when B is NULL, that is, B
 * is the identity, Bbar_0 is a copy of inv0 and there is no other Bbar_t */
void _nmod_poly_mat_solve_series_basecase_inv0(nmod_poly_mat_t X,
                                               const nmod_poly_mat_t A,
                                               const nmod_poly_mat_t B,
                                               const nmod_mat_t inv0,
                                               slong prec, int dots)
{
    const slong m = A->r;
    const slong n = (B != NULL) ? B->r : m;

    if (n == 0)
        return;

    /* d = min(deg(A), prec - 1) >= 0, coefficients of B used: [0, lenB) */
    const slong d = FLINT_MIN(nmod_poly_mat_max_length(A), prec) - 1;
    const slong lenB = (B != NULL) ? FLINT_MIN(nmod_poly_mat_max_length(B), prec) : 1;

    /* Ahat = - [A_d; ...; A_1] inv0, of dimensions (d m) x m */
    nmod_mat_t Ahat;
    nmod_mat_init(Ahat, d * m, m, A->modulus);
    if (d > 0)
    {
        nmod_mat_t tmp;
        nmod_mat_init(tmp, d * m, m, A->modulus);
        for (slong i = 0; i < m; i++)
            for (slong j = 0; j < m; j++)
            {
                const nmod_poly_struct * a = nmod_poly_mat_entry(A, i, j);
                const slong len = FLINT_MIN(a->length, d + 1);
                for (slong k = 1; k < len; k++)
                    nmod_mat_entry(tmp, (d - k) * m + i, j) = a->coeffs[k];
            }
        nmod_mat_mul(Ahat, tmp, inv0);
        nmod_mat_neg(Ahat, Ahat);
        nmod_mat_clear(tmp);
    }

    /* buffer of S blocks, and the matrices for Bbar */
    const slong S = FLINT_MIN(prec, d + SOLVE_SERIES_BASECASE_CHUNK(d));
    nmod_mat_t W, Bc, Pc;
    nmod_mat_init(W, n, S * m, A->modulus);
    if (B != NULL)
    {
        const slong rowsB = FLINT_MAX(1, FLINT_MIN(S, lenB)) * n;
        nmod_mat_init(Bc, rowsB, m, A->modulus);
        nmod_mat_init(Pc, rowsB, m, A->modulus);
    }

    /* for small dimensions, the products are computed as n m dot products
     * (see _solve_series_basecase_dots) */
    const int tiny = (d > 0) && ((dots == -1) ? _solve_series_basecase_dots(m, n, A->modulus)
                                              : dots);
    nmod_mat_t AhatT;
    dot_params_t params;
    if (tiny)
    {
        nmod_mat_init(AhatT, m, d * m, A->modulus);
        nmod_mat_transpose(AhatT, Ahat);
        params = _nmod_vec_dot_params(d * m, Ahat->mod);
    }

    /* off: index of the coefficient in block 0 */
    slong off = 0;
    if (B != NULL)
        _basecase_bbar(W, 0, B, 0, FLINT_MIN(S, lenB), inv0, Bc, Pc);
    else
        for (slong i = 0; i < m; i++)
            _nmod_vec_set(nmod_mat_entry_ptr(W, i, 0), nmod_mat_entry_ptr(inv0, i, 0), m);

    nmod_mat_t Wt, Xw, Aw;
    for (slong t = 0; t < prec; t++)
    {
        slong b = t - off;
        if (b == S)
        {
            /* S > d here, since S = prec when S <= d */
            _basecase_flush(X, W, off, S - d, prec);
            for (slong i = 0; i < n; i++)
            {
                nn_ptr w = nmod_mat_entry_ptr(W, i, 0);
                memmove(w, w + (S - d) * m, d * m * sizeof(ulong));
            }
            off += S - d;
            b = d;
            if (B != NULL)
                _basecase_bbar(W, d, B, off + d, FLINT_MIN(off + S, lenB), inv0, Bc, Pc);
        }

        const slong k = FLINT_MIN(t, d);
        if (tiny && k > 0)
        {
            for (slong i = 0; i < n; i++)
            {
                nn_ptr w = nmod_mat_entry_ptr(W, i, 0);
                for (slong j = 0; j < m; j++)
                {
                    const ulong v = _nmod_vec_dot(w + (b - k) * m,
                                                  nmod_mat_entry_ptr(AhatT, j, (d - k) * m),
                                                  k * m, Ahat->mod, params);
                    w[b * m + j] = (t < lenB) ? nmod_add(w[b * m + j], v, Ahat->mod) : v;
                }
            }
            continue;
        }

        nmod_mat_window_init(Wt, W, 0, b * m, n, (b + 1) * m);
        if (k == 0)
        {
            if (t >= lenB)
                nmod_mat_zero(Wt);
        }
        else
        {
            nmod_mat_window_init(Xw, W, 0, (b - k) * m, n, b * m);
            nmod_mat_window_init(Aw, Ahat, (d - k) * m, 0, d * m, m);
            if (t < lenB)
                nmod_mat_addmul(Wt, Wt, Xw, Aw);
            else
                nmod_mat_mul(Wt, Xw, Aw);
            nmod_mat_window_clear(Aw);
            nmod_mat_window_clear(Xw);
        }
        nmod_mat_window_clear(Wt);
    }
    _basecase_flush(X, W, off, prec - off, prec);

    if (tiny)
        nmod_mat_clear(AhatT);
    if (B != NULL)
    {
        nmod_mat_clear(Bc);
        nmod_mat_clear(Pc);
    }
    nmod_mat_clear(W);
    nmod_mat_clear(Ahat);
}

int _nmod_poly_mat_solve_series_basecase(nmod_poly_mat_t X,
                                         const nmod_poly_mat_t A,
                                         const nmod_poly_mat_t B,
                                         slong prec,
                                         int dots)
{
    const slong m = A->r;
    const slong n = B->r;

    if (prec <= 0 || m == 0)
    {
        nmod_poly_mat_zero(X);
        return 1;
    }

    if (X == A || X == B)
    {
        nmod_poly_mat_t T;
        nmod_poly_mat_init(T, n, m, A->modulus);
        const int ok = _nmod_poly_mat_solve_series_basecase(T, A, B, prec, dots);
        if (ok)
            nmod_poly_mat_swap_entrywise(X, T);
        nmod_poly_mat_clear(T);
        return ok;
    }

    nmod_mat_t inv0;
    nmod_mat_init(inv0, m, m, A->modulus);
    const int ok = _solve_series_inv0(inv0, A);
    if (ok)
        _nmod_poly_mat_solve_series_basecase_inv0(X, A, B, inv0, prec, dots);
    nmod_mat_clear(inv0);
    return ok;
}

int nmod_poly_mat_solve_series_basecase(nmod_poly_mat_t X,
                                        const nmod_poly_mat_t A,
                                        const nmod_poly_mat_t B,
                                        slong prec)
{
    return _nmod_poly_mat_solve_series_basecase(X, A, B, prec, -1);
}

/*------------------------------------------------------------*/
/* power series solution: divide and conquer                  */
/*------------------------------------------------------------*/

/* The solution X is computed in place, in its own entries: they first hold
 * the residue B mod x^prec, and the coefficients [lo, hi) of the residue are
 * replaced by those of X when the node [lo, hi) of the recursion is solved.
 * The residue of [lo, hi) is (B - X_{<lo} A) restricted to these
 * coefficients, where X_{<lo} = X mod x^lo.
 *
 * A node [lo, hi) of width w = hi - lo is split at mid = lo + h, h the
 * largest power of two less than w: the left half is solved, then the
 * residue of the right half is updated with the contribution of the left
 * half, and the right half is solved. With d = deg(A), the contribution of
 * X_i to the residue only reaches the coefficients i + 1 to i + d: so only
 * the last hh = min(h, d) coefficients of the left half contribute, and only
 * to the first L = min(hi - mid, d) coefficients of the right half. The
 * update is the middle product
 *     X[mid, mid + L) -= ((S Ash) div x^(hh-1)) mod x^L,
 * where S = X[mid - hh, mid) (of length hh) and Ash = A div x (the constant
 * coefficient of A does not contribute). All the nodes whose left half has
 * the same h have the same hh, and the same window up to its length: the
 * transforms of Ash for these middle products are computed once (see
 * nmod_poly_mat_mulmid_precomp_right_init); in particular, all nodes with h
 * >= d share them.
 *
 * Leaves (w <= base): x-adic lifting coefficient by coefficient, on the
 * residue R and the solution W of the leaf, stored as n x (w m) constant
 * matrices (block t holds coefficient lo + t):
 *     R_t -= [W_{t-k} | ... | W_{t-1}] [A_k; ...; A_1],   W_t = R_t A_0^{-1},
 * with k = min(t, d, base - 1): one product with the stacked coefficients
 * Astack = [A_c; ...; A_1], c = min(base - 1, d), and one by A_0^{-1}. Within
 * a leaf, the coefficients of A of degree more than d are zero and are
 * skipped. */

typedef struct
{
    slong d;                         /* deg(A mod x^prec), at least 1 */
    slong base;                      /* maximal width of the leaves */
    slong c;                         /* number of blocks of Astack */
    nmod_poly_mat_struct * Ash;      /* (A div x) mod x^(prec-1) */
    const nmod_mat_struct * inv0;    /* A(0)^{-1} */
    nmod_mat_t Astack;               /* [A_c; ...; A_1], (c m) x m */
    nmod_mat_t R, W;                 /* leaf buffers, n x (base m) */
    nmod_poly_mat_t P;               /* n x m, result of the middle products */
    /* stored transforms, per length hh of the left operand of the middle
     * products: index log2(hh) if hh < d (hh is a power of two), FLINT_BITS
     * if hh = d; state 1 if used, 0 otherwise */
    nmod_poly_mat_mulmid_precomp_right_struct pre[FLINT_BITS + 1];
    int use_pre[FLINT_BITS + 1];
}
_dac_struct;

/* index of the length hh = min(h, d) of the left operand for a node whose
 * left half has width h (a power of two) */
static inline slong _dac_key(slong h, slong d)
{
    return (h < d) ? (slong) FLINT_BIT_COUNT(h) - 1 : FLINT_BITS;
}

/* counts the middle products of the recursion on a node of width w, per key */
static void _dac_count(slong * count, slong w, slong base, slong d)
{
    while (w > base)
    {
        const slong h = WORD(1) << (FLINT_BIT_COUNT(w - 1) - 1);
        count[_dac_key(h, d)]++;
        _dac_count(count, h, base, d);
        w -= h;
    }
}

/* Whether the middle products of the recursion for the length hh of the left
 * operand use stored transforms of Ash (see
 * nmod_poly_mat_mulmid_precomp_right_init), for count of them, with A of
 * dimension m and n rows in B. The products have a left operand of length
 * hh, the right operand Ash mod x^(2 hh - 1), and the window [hh - 1, 2 hh -
 * 1): about the shape of the products of Dixon's lifting with order hh and
 * deg(A) = hh, and the thresholds started from those of _dixon_use_precomp
 * (see nmod_poly_mat_linsolve.c), with hh for deg(A); a single product does
 * not reuse the transforms.
 *
 * thresholds from a 2026-12-04 run, on five machines.
 *
 * precomp: 0 or 1 to force the choice (1: whenever the products are at least
 * 2 and stored transforms are available), -1 for the rule above */
static int _dac_use_precomp(ulong modn, slong m, slong n, slong hh, slong count, int precomp)
{
#if PML_HAVE_MACHINE_VECTORS
    (void) n;
    if (precomp == 0 || count < 2 || hh < 1)
        return 0;
    if (precomp == 1)
        return 1;

    if (hh <= 4)
        return 0;
    const slong N = WORD(1) << n_clog2(2 * hh);
    const int single = _pml_fft_small_single_transform(modn, n_clog2(N), (ulong) m * hh);
    if ((ulong) hh * m < (single ? 12 : 32))
        return 0;
    const slong np = single ? 1 : (FLINT_BIT_COUNT(modn) <= 44 ? 2 : 3);
    const ulong h2m = (ulong) hh * hh * m;
    const ulong hm = (ulong) hh * m;
    if (np == 1)
        return (h2m >= 64);
    if (np == 2)
        return (h2m >= 256 && hm >= 64);
    return (h2m >= 256);
#else
    (void) modn; (void) m; (void) n; (void) hh; (void) count; (void) precomp;
    return 0;
#endif
}

/* leaf [lo, hi), hi - lo <= base */
static void _dac_leaf(nmod_poly_mat_t X, slong lo, slong hi, _dac_struct * S)
{
    const slong n = X->r;
    const slong m = X->c;
    const slong w = hi - lo;
    const slong c = S->c;

    for (slong i = 0; i < n; i++)
    {
        nn_ptr r = nmod_mat_entry_ptr(S->R, i, 0);
        for (slong j = 0; j < m; j++)
        {
            nn_srcptr x = nmod_poly_mat_entry(X, i, j)->coeffs + lo;
            for (slong t = 0; t < w; t++)
                r[t * m + j] = x[t];
        }
    }

    nmod_mat_t Rt, Wt, Xw, Aw;
    for (slong t = 0; t < w; t++)
    {
        const slong k = FLINT_MIN(t, c);
        nmod_mat_window_init(Rt, S->R, 0, t * m, n, (t + 1) * m);
        if (k > 0)
        {
            nmod_mat_window_init(Xw, S->W, 0, (t - k) * m, n, t * m);
            nmod_mat_window_init(Aw, S->Astack, (c - k) * m, 0, c * m, m);
            nmod_mat_submul(Rt, Rt, Xw, Aw);
            nmod_mat_window_clear(Aw);
            nmod_mat_window_clear(Xw);
        }
        nmod_mat_window_init(Wt, S->W, 0, t * m, n, (t + 1) * m);
        nmod_mat_mul(Wt, Rt, S->inv0);
        nmod_mat_window_clear(Wt);
        nmod_mat_window_clear(Rt);
    }

    for (slong i = 0; i < n; i++)
    {
        nn_srcptr wr = nmod_mat_entry_ptr(S->W, i, 0);
        for (slong j = 0; j < m; j++)
        {
            nn_ptr x = nmod_poly_mat_entry(X, i, j)->coeffs + lo;
            for (slong t = 0; t < w; t++)
                x[t] = wr[t * m + j];
        }
    }
}

/* residue update after the left half of a node: X[mid, mid + L) -= ((S Ash)
 * div x^(hh-1)) mod x^L, S = X[mid - hh, mid) */
static void _dac_update(nmod_poly_mat_t X, slong mid, slong hh, slong L, slong key,
                        _dac_struct * S)
{
    nmod_poly_mat_t view;
    _nmod_poly_mat_view_init_coeffs(view, X, mid - hh, mid);
    if (S->use_pre[key])
        nmod_poly_mat_mulmid_precomp_right(S->P, view, S->pre + key, hh - 1 + L);
    else
        nmod_poly_mat_mulmid(S->P, view, S->Ash, hh - 1, hh - 1 + L);
    _nmod_poly_mat_view_clear(view);

    for (slong i = 0; i < X->r; i++)
        for (slong j = 0; j < X->c; j++)
        {
            const nmod_poly_struct * p = nmod_poly_mat_entry(S->P, i, j);
            nmod_poly_struct * x = nmod_poly_mat_entry(X, i, j);
            _nmod_vec_sub(x->coeffs + mid, x->coeffs + mid, p->coeffs, p->length, x->mod);
        }
}

static void _dac_rec(nmod_poly_mat_t X, slong lo, slong hi, _dac_struct * S)
{
    while (hi - lo > S->base)
    {
        const slong h = WORD(1) << (FLINT_BIT_COUNT(hi - lo - 1) - 1);
        const slong mid = lo + h;
        _dac_rec(X, lo, mid, S);
        const slong hh = FLINT_MIN(h, S->d);
        const slong L = FLINT_MIN(hi - mid, S->d);
        _dac_update(X, mid, hh, L, _dac_key(h, S->d), S);
        lo = mid;
    }
    _dac_leaf(X, lo, hi, S);
}

/* the divide and conquer algorithm, X not aliasing A or B, A of dimension m
 * >= 1, inv0 = A(0)^{-1}, prec >= 1, base >= 1 */
static void _solve_series_divconquer(nmod_poly_mat_t X,
                                     const nmod_poly_mat_t A,
                                     const nmod_poly_mat_t B,
                                     const nmod_mat_t inv0,
                                     slong prec, slong base, int precomp)
{
    const slong m = A->r;
    const slong n = B->r;

    if (n == 0)
        return;

    const slong d = FLINT_MIN(nmod_poly_mat_max_length(A), prec) - 1;

    /* constant A (mod x^prec): X = B inv0 mod x^prec, by the basecase */
    if (d == 0)
    {
        _nmod_poly_mat_solve_series_basecase_inv0(X, A, B, inv0, prec, -1);
        return;
    }

    /* X = B mod x^prec, with prec coefficients in each entry */
    _solve_series_fit_length(X, prec);
    for (slong i = 0; i < n; i++)
        for (slong j = 0; j < m; j++)
        {
            const nmod_poly_struct * b = nmod_poly_mat_entry(B, i, j);
            nmod_poly_struct * x = nmod_poly_mat_entry(X, i, j);
            const slong len = FLINT_MIN(b->length, prec);
            _nmod_vec_set(x->coeffs, b->coeffs, len);
            _nmod_vec_zero(x->coeffs + len, prec - len);
            _nmod_poly_set_length(x, prec);
        }

    _dac_struct S;
    S.d = d;
    S.base = FLINT_MIN(base, prec);
    S.c = FLINT_MIN(S.base - 1, d);
    S.inv0 = inv0;

    nmod_poly_mat_t Ash;
    nmod_poly_mat_init(Ash, m, m, A->modulus);
    nmod_poly_mat_shift_right_trunc(Ash, A, 1, prec - 1);
    S.Ash = Ash;

    /* Astack = [A_c; ...; A_1] */
    nmod_mat_init(S.Astack, S.c * m, m, A->modulus);
    for (slong i = 0; i < m; i++)
        for (slong j = 0; j < m; j++)
        {
            const nmod_poly_struct * a = nmod_poly_mat_entry(A, i, j);
            const slong len = FLINT_MIN(a->length, S.c + 1);
            for (slong k = 1; k < len; k++)
                nmod_mat_entry(S.Astack, (S.c - k) * m + i, j) = a->coeffs[k];
        }

    nmod_mat_init(S.R, n, S.base * m, A->modulus);
    nmod_mat_init(S.W, n, S.base * m, A->modulus);
    nmod_poly_mat_init(S.P, n, m, A->modulus);

    /* stored transforms, for the lengths of the left operands that appear in
     * at least two middle products (and pass the rule) */
    slong count[FLINT_BITS + 1];
    for (slong k = 0; k <= FLINT_BITS; k++)
    {
        count[k] = 0;
        S.use_pre[k] = 0;
    }
    _dac_count(count, prec, S.base, d);
    for (slong k = 0; k <= FLINT_BITS; k++)
    {
        /* keys k < FLINT_BITS with products have 2^k < prec */
        if (count[k] == 0)
            continue;
        const slong hh = (k == FLINT_BITS) ? d : (WORD(1) << k);
        if (_dac_use_precomp(A->modulus, m, n, hh, count[k], precomp))
        {
            /* forced: without memory bound; otherwise, the bound of
             * nmod_poly_mat_mulmid_precomp_right_init */
            _nmod_poly_mat_mulmid_precomp_right_init(S.pre + k, Ash, hh, hh - 1, 2 * hh - 1,
                                                     (precomp == 1) ? 1 : -1);
            S.use_pre[k] = 1;
        }
    }

    _dac_rec(X, 0, prec, &S);
    _solve_series_set_length(X, prec);

    for (slong k = 0; k <= FLINT_BITS; k++)
        if (S.use_pre[k])
            nmod_poly_mat_mulmid_precomp_right_clear(S.pre + k);
    nmod_poly_mat_clear(S.P);
    nmod_mat_clear(S.W);
    nmod_mat_clear(S.R);
    nmod_mat_clear(S.Astack);
    nmod_poly_mat_clear(Ash);
}

/* Default width of the leaves of the divide and conquer, for A of dimension
 * m and degree d (mod x^prec) and n rows in B. A leaf of width w costs about
 * w min(w, d) / 2 products of n x m by m x m matrices, and each level of the
 * recursion costs about prec n m^2 np pointwise products (np the number of
 * primes of the transforms) plus the transforms of the left operands and of
 * the results: the levels are cheaper relative to the leaves for a single
 * transform and large m, and the leaves are cheaper when nmod_mat_mul is
 * faster (with IFMA, below 2^52), more expensive above 2^50 without IFMA.
 *
 * thresholds from a 2026-12-04 run, on five machines; with a single
 * transform, the bound 16 of SINGLE_SMALL from the make tune runs of Dec
 * 2026 (width 16 is best at m = 16, 8 at m = 32 and 64). */
static slong _solve_series_divconquer_base(slong m, slong n, slong d, ulong modn)
{
    (void) n;
#if PML_HAVE_MACHINE_VECTORS
    const slong N = WORD(1) << n_clog2(2 * FLINT_MAX(d, 8));
    const int single = _pml_fft_small_single_transform(modn, n_clog2(N), (ulong) m * FLINT_MAX(d, 1));
#else
    const int single = 0;
    (void) d;
#endif
    const int big = (FLINT_BIT_COUNT(modn) > SOLVE_SERIES_MATMUL_BITS);
    slong w;
    if (single || big)
        w = (m <= 16) ? NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SINGLE_SMALL
            : ((m <= 64) ? NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SINGLE_MEDIUM
                         : NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SINGLE_LARGE);
    else
        w = (m < 128) ? NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SEVERAL
                      : NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SEVERAL_LARGE;
    return (SOLVE_SERIES_IFMA && !big) ? 2 * w : w;
}

int _nmod_poly_mat_solve_series_divconquer(nmod_poly_mat_t X,
                                           const nmod_poly_mat_t A,
                                           const nmod_poly_mat_t B,
                                           slong prec,
                                           slong base,
                                           int precomp)
{
    const slong m = A->r;
    const slong n = B->r;

    if (prec <= 0 || m == 0)
    {
        nmod_poly_mat_zero(X);
        return 1;
    }

    if (X == A || X == B)
    {
        nmod_poly_mat_t T;
        nmod_poly_mat_init(T, n, m, A->modulus);
        const int ok = _nmod_poly_mat_solve_series_divconquer(T, A, B, prec, base, precomp);
        if (ok)
            nmod_poly_mat_swap_entrywise(X, T);
        nmod_poly_mat_clear(T);
        return ok;
    }

    nmod_mat_t inv0;
    nmod_mat_init(inv0, m, m, A->modulus);
    const int ok = _solve_series_inv0(inv0, A);
    if (ok)
    {
        if (base <= 0)
        {
            const slong d = FLINT_MIN(nmod_poly_mat_max_length(A), prec) - 1;
            base = _solve_series_divconquer_base(m, n, d, A->modulus);
        }
        _solve_series_divconquer(X, A, B, inv0, prec, base, precomp);
    }
    nmod_mat_clear(inv0);
    return ok;
}

int nmod_poly_mat_solve_series_divconquer(nmod_poly_mat_t X,
                                          const nmod_poly_mat_t A,
                                          const nmod_poly_mat_t B,
                                          slong prec)
{
    return _nmod_poly_mat_solve_series_divconquer(X, A, B, prec, 0, -1);
}

/*------------------------------------------------------------*/
/* power series solution: general interface                   */
/*------------------------------------------------------------*/

/* Choice of the algorithm of nmod_poly_mat_solve_series, for A of dimension
 * m >= 2 and degree d >= 1 (modulo x^prec), and n >= 1 rows in B: 0 for the
 * basecase, 1 for the divide and conquer, 2 for Dixon's lifting, 3 for the
 * truncated inverse at order prec followed by one product.
 *
 * - Basecase: it costs about d blocks of n m^2 operations per coefficient of
 *   X, while the other two cost a number of pointwise products per
 *   coefficient that does not grow with d (Dixon), or only like log(d) (the
 *   divide and conquer), times the number np of primes of the transforms.
 *   So it is chosen up to a degree dB, larger for several transforms and for
 *   small m (where the transforms are short and their overheads dominate),
 *   and twice as large when nmod_mat_mul has its IFMA kernels (see
 *   SOLVE_SERIES_IFMA), smaller for big moduli where nmod_mat_mul is slower.
 *   It also costs d m^3 for the matrices Ahat_i, which is not worth it when
 *   prec n is small compared with m d (for instance prec close to d and n
 *   much smaller than m).
 * - Divide and conquer against Dixon: Dixon's lifting first computes the
 *   truncated inverse of A at order about deg(A) (several times deg(A) for
 *   several rows), about m^omega M(d) operations, and then costs fewer
 *   pointwise products per coefficient than the divide and conquer (which
 *   pays for log(d / base) levels and for its leaves): the inverse pays off
 *   when prec n is large compared with m d.
 *
 * thresholds from a 2026-12-04 run, on five machines
 *
 * - Truncated inverse at order prec, then one product: instead of the
 *   previous two, for n >= 2 m and prec / (d + 1) <= c n / m, with c = 6
 *   with IFMA (measured on one machine only, Sapphire Rapids, 2026-12) and
 *   c = 1/2 otherwise (not measured). For n >= 2, Dixon's lifting inverts at
 *   an order of about 2 d to 16 d, depending on n. Up to this order it does
 *   the same products, with more copies. Beyond, it does two products by m x
 *   m matrices for each coefficient of X instead of one, but the inverse at
 *   order prec costs more, about m^3 M(prec): the more rows, the longer the
 *   precision up to which this is worth it. With fewer rows, the divide and
 *   conquer or Dixon's lifting is as fast, except for large degrees, where
 *   the log(d) of the divide and conquer matters: for n >= m and prec <= 2
 *   (d + 1), the inverse is used from d = 512, for m <= 4, big moduli, or a
 *   single transform (for the latter, on average 5% faster than the best of
 *   the other two for m = 2 to 64, on Sapphire Rapids).
 *   For n >= 2 m, the inverse takes at most half of the memory of X.
 *
 * For prec at most NMOD_POLY_MAT_SOLVE_SERIES_NEAR (d + 1), with d =
 * min(deg(A), prec - 1) (precision close to the degree, as for the quotient
 * of a division with remainder computed on reversed matrices), three changes,
 * measured on one machine only (Sapphire Rapids, 2026-12).
 * (a) big moduli: for prec up to 4 (d + 1), the basecase is the fastest up
 *   to d of about 256 (m = 2), 128 (m = 4), 64 (m = 8), 32 (m <= 32), 16
 *   (m = 64), and its d m^3 for the Ahat_i matters only when n prec < 4 m;
 *   for longer prec, half these bounds, n <= m (or m d <= 128) and n prec
 *   at least m d / 4 (the stored transforms of the divide and conquer and
 *   Dixon's lifting are reused more); all bounds are halved for n >= 2 m
 *   and prec / (d + 1) <= c n / m, where the truncated inverse is faster
 *   than the other two;
 * (b) big moduli, m >= 32 and d <= 8 with n >= m/4: the divide and conquer
 *   is faster than the basecase, whose d m^3 dominates (at 30 bits, the
 *   basecase stays faster there);
 * (c) with the IFMA kernels of nmod_mat_mul, moduli of 33 to 52 bits needing
 *   several transforms, and n <= m: the basecase is the fastest up to d of
 *   about 128 (no gain up to 32 bits, and a loss for a single transform).
 *
 * The thresholds are knobs of make tune, with their defaults in impl.h: the
 * values in this comment are those of the defaults. */
int _nmod_poly_mat_solve_series_choice(ulong modn, slong m, slong n, slong d, slong prec)
{
#if PML_HAVE_MACHINE_VECTORS
    const slong N = WORD(1) << n_clog2(2 * FLINT_MAX(d, 8));
    const int single = _pml_fft_small_single_transform(modn, n_clog2(N), (ulong) m * d);
#else
    const int single = 0;
#endif
    const int big = (FLINT_BIT_COUNT(modn) > SOLVE_SERIES_MATMUL_BITS);
    const int fast = (SOLVE_SERIES_IFMA && !big);

    slong dB;
    if (m <= (fast ? 8 : 4))
        dB = single ? NMOD_POLY_MAT_SOLVE_SERIES_DB_SINGLE_SMALL
                    : NMOD_POLY_MAT_SOLVE_SERIES_DB_SEVERAL_SMALL;
    else
        dB = (single || big) ? NMOD_POLY_MAT_SOLVE_SERIES_DB_SINGLE
                             : NMOD_POLY_MAT_SOLVE_SERIES_DB_SEVERAL;

    /* the basecase pays d m^3 for the Ahat_i, which matters when prec n is
     * small compared with m d, more for big moduli */
    double smd = big ? NMOD_POLY_MAT_SOLVE_SERIES_DB_RATIO_BIG
                     : NMOD_POLY_MAT_SOLVE_SERIES_DB_RATIO;
    if (fast)
    {
        dB *= 2;
        smd *= 2;
    }
    /* with several rows, the pointwise products of the other methods are
     * products of matrices (this only changes the bound with IFMA) */
    if (single && n > 4)
        dB = FLINT_MIN(dB, NMOD_POLY_MAT_SOLVE_SERIES_DB_SINGLE_ROWS);

    const double sn = (double) prec * (double) n;
    const double md = (double) m * (double) d;

    /* truncated inverse at order prec, then one product: for large degrees
     * and prec close to d, or, past the basecase, for many rows */
    if (n >= m && prec <= 2 * (d + 1) && d >= NMOD_POLY_MAT_SOLVE_SERIES_INV_D1
        && (m <= 4 || big || single))
        return 3;
    const int inv = (n >= 2 * m && (double) prec * (double) m
                     <= NMOD_POLY_MAT_SOLVE_SERIES_INV_PREC * (double) n * (double) (d + 1));

    /* precision at most a few times the degree (see the comment above) */
    if (prec <= NMOD_POLY_MAT_SOLVE_SERIES_NEAR * (d + 1))
    {
        /* (b) big moduli, large dimension, tiny degree, many rows */
        if (big && m >= NMOD_POLY_MAT_SOLVE_SERIES_TINY_M
            && d <= NMOD_POLY_MAT_SOLVE_SERIES_TINY_D && 4 * n >= m)
            return 1;
        /* (a) big moduli: larger bound for the basecase; for prec up to
         * 4 (d + 1) its d m^3 for the Ahat_i only compared with its n m^2
         * prec d; for longer prec, half the bound, few rows */
        if (big)
        {
            const slong b = inv ? NMOD_POLY_MAT_SOLVE_SERIES_NEAR_BIG_DB / 2
                                : NMOD_POLY_MAT_SOLVE_SERIES_NEAR_BIG_DB;
            const slong dBn = (m <= 2) ? 8 * b : (m <= 4) ? 4 * b : (m <= 8) ? 2 * b
                              : (m <= 32) ? b : b / 2;
            if (prec <= 4 * (d + 1))
            {
                if (d <= dBn && sn >= 4.0 * m)
                    return 0;
            }
            else if (2 * d <= dBn && (n <= m || m * d <= 128) && 4.0 * sn >= md)
                return 0;
        }
        else
        {
            /* (c) larger bound for the basecase */
            if (fast && !single && FLINT_BIT_COUNT(modn) > 32 && n <= m)
                dB = FLINT_MAX(dB, NMOD_POLY_MAT_SOLVE_SERIES_NEAR_IFMA_DB);
            if (d <= dB && sn * smd >= md)
                return 0;
        }
        if (inv)
            return 3;
        return (sn <= NMOD_POLY_MAT_SOLVE_SERIES_NEAR_DIXON_FACTOR * md) ? 1 : 2;
    }

    if (d <= dB && sn * smd >= md)
        return 0;
    if (inv)
        return 3;
    return (sn <= (single ? NMOD_POLY_MAT_SOLVE_SERIES_DIXON_FACTOR_FFT
                          : NMOD_POLY_MAT_SOLVE_SERIES_DIXON_FACTOR) * md) ? 1 : 2;
}

int _nmod_poly_mat_solve_series(nmod_poly_mat_t X,
                                const nmod_poly_mat_t A,
                                const nmod_poly_mat_t B,
                                slong prec,
                                int method)
{
    const slong m = A->r;
    const slong n = B->r;

    if (method > 3)
        flint_throw(FLINT_ERROR, "Exception (_nmod_poly_mat_solve_series). Invalid method.\n");

    if (prec <= 0 || m == 0)
    {
        nmod_poly_mat_zero(X);
        return 1;
    }

    /* m == 1: each row of X is a quotient of power series (when X aliases
     * A, B has one row, and nmod_poly_div_series handles the aliasing) */
    if (m == 1)
    {
        const nmod_poly_struct * a = nmod_poly_mat_entry(A, 0, 0);
        if (a->length == 0 || a->coeffs[0] == 0)
            return 0;
        for (slong i = 0; i < n; i++)
            nmod_poly_div_series(nmod_poly_mat_entry(X, i, 0), nmod_poly_mat_entry(B, i, 0),
                                 a, prec);
        return 1;
    }

    /* constant A (mod x^prec), or no row in B: the basecase (in particular,
     * it only checks that A(0) is invertible if n == 0) */
    const slong d = FLINT_MIN(nmod_poly_mat_max_length(A), prec) - 1;
    if (d <= 0 || n == 0)
        return nmod_poly_mat_solve_series_basecase(X, A, B, prec);

    if (method < 0)
        method = _nmod_poly_mat_solve_series_choice(A->modulus, m, n, d, prec);

    switch (method)
    {
        case 0: return nmod_poly_mat_solve_series_basecase(X, A, B, prec);
        case 1: return nmod_poly_mat_solve_series_divconquer(X, A, B, prec);
        case 2: return nmod_poly_mat_solve_series_dixon(X, A, B, 0, prec);
        default:
        {
            /* X = B (A^{-1} mod x^prec) mod x^prec; X is not modified if
             * A(0) is singular */
            nmod_poly_mat_t C;
            nmod_poly_mat_init(C, m, m, A->modulus);
            const int ok = nmod_poly_mat_inv_series(C, A, prec);
            if (ok)
                nmod_poly_mat_mulmid(X, B, C, 0, prec);
            nmod_poly_mat_clear(C);
            return ok;
        }
    }
}

int nmod_poly_mat_solve_series(nmod_poly_mat_t X,
                               const nmod_poly_mat_t A,
                               const nmod_poly_mat_t B,
                               slong prec)
{
    return _nmod_poly_mat_solve_series(X, A, B, prec, -1);
}
