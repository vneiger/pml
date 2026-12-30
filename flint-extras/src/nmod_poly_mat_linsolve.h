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

/* TODO general interface for the solution over the polynomials, choosing among
 * the algorithms below */

#include <flint/nmod_types.h>

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/* Power series solution                                      */
/*------------------------------------------------------------*/

int nmod_poly_mat_solve_series(nmod_poly_mat_t X,
                               const nmod_poly_mat_t A,
                               const nmod_poly_mat_t B,
                               slong prec);

int _nmod_poly_mat_solve_series(nmod_poly_mat_t X,
                                const nmod_poly_mat_t A,
                                const nmod_poly_mat_t B,
                                slong prec,
                                int method);

int nmod_poly_mat_solve_series_basecase(nmod_poly_mat_t X,
                                        const nmod_poly_mat_t A,
                                        const nmod_poly_mat_t B,
                                        slong prec);

int _nmod_poly_mat_solve_series_basecase(nmod_poly_mat_t X,
                                         const nmod_poly_mat_t A,
                                         const nmod_poly_mat_t B,
                                         slong prec,
                                         int dots);

int nmod_poly_mat_solve_series_divconquer(nmod_poly_mat_t X,
                                          const nmod_poly_mat_t A,
                                          const nmod_poly_mat_t B,
                                          slong prec);

int _nmod_poly_mat_solve_series_divconquer(nmod_poly_mat_t X,
                                           const nmod_poly_mat_t A,
                                           const nmod_poly_mat_t B,
                                           slong prec,
                                           slong base,
                                           int precomp);

/* TODO tuning, on several machines and moduli: the rule for stored transforms
 * and the default orders were measured on one machine (Intel Xeon with
 * AVX-512), see doc/src/algorithms/systems/series-solution.md */
int nmod_poly_mat_solve_series_dixon(nmod_poly_mat_t X,
                                     const nmod_poly_mat_t A,
                                     const nmod_poly_mat_t B,
                                     slong order,
                                     slong prec);

int _nmod_poly_mat_solve_series_dixon(nmod_poly_mat_t X,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t B,
                                      slong order,
                                      slong prec,
                                      int precomp);

/* TODO stored transforms (see nmod_poly_mat_mulmid_precomp_right_init): `A` is
 *   the right operand of three of the six products of each step, and of the
 *   products for the residues; the slice is the right operand of two products
 *   of each step; the truncated inverse, of one product of each step and of
 *   the final product.
 * TODO `B` of large degree: the chunk `B_t` only needs precision `prec - t e`,
 *   and the chunks could rather be added to the residues as they are reached
 *   (as in Dixon's lifting) than solved for separately; currently, for one row
 *   of degree and precision about `m deg(A)`, the residues have about
 *   `sqrt(m)` rows of length about `sqrt(m) deg(A)`. */
int nmod_poly_mat_solve_series_high_order_lifting(nmod_poly_mat_t X,
                                                  const nmod_poly_mat_t A,
                                                  const nmod_poly_mat_t B,
                                                  slong prec);

/*------------------------------------------------------------*/
/* Solution over the polynomials                              */
/*------------------------------------------------------------*/

int nmod_poly_mat_linsolve_via_kernel(nmod_poly_mat_t u,
                                      nmod_poly_t den,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t b);

/* computation of the denominator in nmod_poly_mat_linsolve_via_series */
typedef enum
{
    NMOD_POLY_MAT_LINSOLVE_RECONSTRUCTION = 0, /* by rational reconstruction */
    NMOD_POLY_MAT_LINSOLVE_DETERMINANT = 1,    /* as the determinant, then reduced */
} linsolve_den_t;

/* TODO sharper degree bounds: nmod_poly_mat_degree_det_bound applied to `A`
 *   for `D`, and to `[A ; b]` for `N` (the numerators of Cramer's rule are
 *   maximal minors of `[A ; b]`); these are at most the bounds above, and
 *   lower the precision of the series. For nmod_poly_mat_linsolve_geometric,
 *   fewer points than the length of the entries would then be possible, which
 *   requires evaluating entries longer than the number of points (see the
 * TODO of nmod_poly_mat_det_geometric). */
int nmod_poly_mat_linsolve_via_series(nmod_poly_mat_t u,
                                      nmod_poly_t den,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t b,
                                      linsolve_den_t den_method);

int _nmod_poly_mat_linsolve_via_series(nmod_poly_mat_t u,
                                       nmod_poly_t den,
                                       const nmod_poly_mat_t A,
                                       const nmod_poly_mat_t b,
                                       linsolve_den_t den_method,
                                       int (*series)(nmod_poly_mat_t X,
                                                     const nmod_poly_mat_t A,
                                                     const nmod_poly_mat_t B,
                                                     slong prec));

int nmod_poly_mat_linsolve_via_high_order_lifting(nmod_poly_mat_t u,
                                                  nmod_poly_t den,
                                                  const nmod_poly_mat_t A,
                                                  const nmod_poly_mat_t b,
                                                  linsolve_den_t den_method);

int nmod_poly_mat_linsolve_geometric(nmod_poly_mat_t u,
                                     nmod_poly_t den,
                                     const nmod_poly_mat_t A,
                                     const nmod_poly_mat_t b);

int _nmod_poly_mat_linsolve_geometric(nmod_poly_mat_t u,
                                      nmod_poly_t den,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t b,
                                      slong chunk);

#ifdef __cplusplus
}
#endif

#endif  /* NMOD_POLY_MAT_LINSOLVE_H */
