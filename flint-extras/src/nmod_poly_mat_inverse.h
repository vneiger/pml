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

#ifndef NMOD_POLY_MAT_INVERSE_H
#define NMOD_POLY_MAT_INVERSE_H

/* TODO implementation of inversion algorithms (see the corresponding todo in
 * ntl-extras, mat_lzz_pX_inverse.h) */

#include <flint/nmod_types.h>

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/* Truncated inverse expansion                                */
/*------------------------------------------------------------*/

/* TODO provisional values, to be tuned (also depending on the modulus) */
slong _nmod_poly_mat_inv_series_cutoff(slong m);

/* TODO provisional values, to be tuned (also depending on the modulus) */
slong _nmod_poly_mat_inv_series_short_length(slong m);

int nmod_poly_mat_inv_series(nmod_poly_mat_t imat,
                             const nmod_poly_mat_t pmat,
                             slong order);

void _nmod_poly_mat_inv_series(nmod_poly_mat_t imat,
                               const nmod_poly_mat_t pmat,
                               const nmod_mat_t inv0,
                               slong order);

int nmod_poly_mat_inv_series_basecase(nmod_poly_mat_t imat,
                                      const nmod_poly_mat_t pmat,
                                      slong order);

void _nmod_poly_mat_inv_series_basecase(nmod_poly_mat_t imat,
                                        const nmod_poly_mat_t pmat,
                                        const nmod_mat_t inv0,
                                        slong order);

int nmod_poly_mat_inv_series_newton(nmod_poly_mat_t imat,
                                    const nmod_poly_mat_t pmat,
                                    slong order,
                                    slong cutoff);

void _nmod_poly_mat_inv_series_newton(nmod_poly_mat_t imat,
                                      const nmod_poly_mat_t pmat,
                                      const nmod_mat_t inv0,
                                      slong order,
                                      slong cutoff);

#ifdef __cplusplus
}
#endif

#endif /* NMOD_POLY_MAT_INVERSE_H */
