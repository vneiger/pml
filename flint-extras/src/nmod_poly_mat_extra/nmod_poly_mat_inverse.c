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

#include <flint/flint.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>

#include "nmod_poly_mat_inverse.h"
#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_utils.h"
#include "impl.h"  /* for _nmod_poly_mat_solve_series_basecase_inv0 */

/*------------------------------------------------------------*/
/* thresholds                                                 */
/*------------------------------------------------------------*/

/* Provisional thresholds, depending on the dimension m (see the documentation
 * in nmod_poly_mat_inverse.h).
 * \todo tuning (also depending on the modulus?) */

slong _nmod_poly_mat_inv_series_cutoff(slong m)
{
    if (m <= 8)
        return 64;
    if (m <= 16)
        return 48;
    if (m <= 32)
        return 32;
    return 24;
}

/* \todo tuning. First data points (order 8000, 60-bit prime, Intel Xeon
 * AVX-512), basecase vs Newton: for m = 4, the basecase is faster up to length
 * about 14-16 (4.1 vs 6.3 ms at length 10, 6.0 vs 6.2 ms at length 16, 8.6 vs
 * 6.8 ms at length 24), so that 9 is too small there; for m = 16, the
 * crossover is close to 9 (185 vs 172 ms at length 10); for m = 48, both are
 * within 6% at length 10 (3.41 vs 3.23 s), so that 5 may be slightly small */
slong _nmod_poly_mat_inv_series_short_length(slong m)
{
    return (m <= 32) ? 9 : 5;
}

/*------------------------------------------------------------*/
/* truncated inverse: basecase                                */
/*------------------------------------------------------------*/

/* X = A^{-1} mod x^order is the power series solution of X A = I, computed by
 * the basecase of nmod_poly_mat_solve_series (solve_series.c): each
 * coefficient of X is obtained from the previous deg(A) ones by one product of
 * constant matrices. */
void _nmod_poly_mat_inv_series_basecase(nmod_poly_mat_t imat,
                                        const nmod_poly_mat_t pmat,
                                        const nmod_mat_t inv0,
                                        slong order)
{
    const slong m = pmat->r;

    if (order <= 0 || m == 0)
    {
        nmod_poly_mat_zero(imat);
        return;
    }

    if (order == 1 || nmod_poly_mat_max_length(pmat) <= 1)
        nmod_poly_mat_set_nmod_mat(imat, inv0);
    else
        _nmod_poly_mat_solve_series_basecase_inv0(imat, pmat, NULL, inv0, order, -1);
}

/*------------------------------------------------------------*/
/* truncated inverse: Newton iteration                        */
/*------------------------------------------------------------*/

/* Newton iteration X <- X - X (A X - I), which doubles the precision.
 *
 * Used truncation order is half of the requested one, rounding up
 * (until arriving below the basecase cutoff).
 *
 * Going from precision prec_src to precision prec_tgt <= 2 prec_src, with
 * X = A^{-1} mod x^prec_src of length at most prec_src:
 *  - E = (A X)[prec_src, prec_tgt), the coefficients of degree prec_src to
 *    prec_tgt-1 of A X, so that A X = I + x^prec_src E mod x^prec_tgt (one
 *    middle product);
 *  - F = X E mod x^{prec_tgt - prec_src} (one low product);
 *  - X <- X - x^prec_src F, that is, the coefficients of degree prec_src to
 *    prec_tgt-1 of X are set to those of -F (X has length at most prec_src
 *    before this update).
 */
void _nmod_poly_mat_inv_series_newton(nmod_poly_mat_t imat,
                                      const nmod_poly_mat_t pmat,
                                      const nmod_mat_t inv0,
                                      slong order,
                                      slong cutoff)
{
    const slong m = pmat->r;

    if (order <= 0 || m == 0)
    {
        nmod_poly_mat_zero(imat);
        return;
    }

    if (cutoff < 2)
        cutoff = 2;

    if (order < cutoff)
    {
        _nmod_poly_mat_inv_series_basecase(imat, pmat, inv0, order);
        return;
    }

    /* precisions: steps[0] = order > steps[1] > ... > steps[i] < cutoff */
    slong steps[FLINT_BITS];
    slong i = 0;
    steps[0] = order;
    while (steps[i] >= cutoff)
    {
        steps[i+1] = (steps[i] + 1) / 2;
        i++;
    }

    _nmod_poly_mat_inv_series_basecase(imat, pmat, inv0, steps[i]);

    nmod_poly_mat_t E, F;
    nmod_poly_mat_init(E, m, m, pmat->modulus);
    nmod_poly_mat_init(F, m, m, pmat->modulus);

    for (i--; i >= 0; i--)
    {
        const slong prec_src = steps[i+1];
        const slong prec_tgt = steps[i];

        /* A X = I + x^prec_src E mod x^prec_tgt */
        nmod_poly_mat_mulmid(E, pmat, imat, prec_src, prec_tgt);
        /* F = X E mod x^(prec_tgt - prec_src) */
        nmod_poly_mat_mulmid(F, imat, E, 0, prec_tgt - prec_src);

        /* X = X - x^prec_src F: coefficients prec_src .. prec_tgt-1 of X set
         * to those of -F, taking the fast path without arithmetic operations
         * since X has length <= prec_src */
        nmod_poly_mat_sub_shift_left(imat, imat, F, prec_src);
    }

    nmod_poly_mat_clear(E);
    nmod_poly_mat_clear(F);
}

/*------------------------------------------------------------*/
/* truncated inverse: general interface                       */
/*------------------------------------------------------------*/

void _nmod_poly_mat_inv_series(nmod_poly_mat_t imat,
                               const nmod_poly_mat_t pmat,
                               const nmod_mat_t inv0,
                               slong order)
{
    const slong cutoff = _nmod_poly_mat_inv_series_cutoff(pmat->r);

    if (order < cutoff
        || nmod_poly_mat_max_length(pmat) <= _nmod_poly_mat_inv_series_short_length(pmat->r))
        _nmod_poly_mat_inv_series_basecase(imat, pmat, inv0, order);
    else
        _nmod_poly_mat_inv_series_newton(imat, pmat, inv0, order, cutoff);
}

/*------------------------------------------------------------*/
/* interfaces without the inverse of the constant coefficient */
/*------------------------------------------------------------*/

#define INV_SERIES_GENERAL 0
#define INV_SERIES_BASECASE 1
#define INV_SERIES_NEWTON 2

/* Common part of the interfaces below: zero output for nonpositive order or
 * empty matrix, inverse of pmat(0) (failure if singular, imat not modified),
 * aliasing between imat and pmat, then call to the variant with inv0 given */
static int _inv_series_interface(nmod_poly_mat_t imat,
                                 const nmod_poly_mat_t pmat,
                                 slong order,
                                 slong cutoff,
                                 int algo)
{
    const slong m = pmat->r;

    if (order <= 0 || m == 0)
    {
        nmod_poly_mat_zero(imat);
        return 1;
    }

    nmod_mat_t inv0;
    nmod_mat_init(inv0, m, m, pmat->modulus);
    nmod_poly_mat_get_coeff_mat(inv0, pmat, 0);
    if (! nmod_mat_inv(inv0, inv0))
    {
        nmod_mat_clear(inv0);
        return 0;
    }

    nmod_poly_mat_t tmp;
    nmod_poly_mat_struct * res = imat;
    if (imat == pmat)
    {
        nmod_poly_mat_init(tmp, m, m, pmat->modulus);
        res = tmp;
    }

    if (algo == INV_SERIES_BASECASE)
        _nmod_poly_mat_inv_series_basecase(res, pmat, inv0, order);
    else if (algo == INV_SERIES_NEWTON)
        _nmod_poly_mat_inv_series_newton(res, pmat, inv0, order, cutoff);
    else
        _nmod_poly_mat_inv_series(res, pmat, inv0, order);

    if (imat == pmat)
    {
        nmod_poly_mat_swap_entrywise(imat, tmp);
        nmod_poly_mat_clear(tmp);
    }

    nmod_mat_clear(inv0);
    return 1;
}

int nmod_poly_mat_inv_series_basecase(nmod_poly_mat_t imat,
                                      const nmod_poly_mat_t pmat,
                                      slong order)
{
    return _inv_series_interface(imat, pmat, order, 0, INV_SERIES_BASECASE);
}

int nmod_poly_mat_inv_series_newton(nmod_poly_mat_t imat,
                                    const nmod_poly_mat_t pmat,
                                    slong order,
                                    slong cutoff)
{
    if (cutoff <= 0)
        cutoff = _nmod_poly_mat_inv_series_cutoff(pmat->r);
    return _inv_series_interface(imat, pmat, order, cutoff, INV_SERIES_NEWTON);
}

int nmod_poly_mat_inv_series(nmod_poly_mat_t imat,
                             const nmod_poly_mat_t pmat,
                             slong order)
{
    return _inv_series_interface(imat, pmat, order, 0, INV_SERIES_GENERAL);
}
