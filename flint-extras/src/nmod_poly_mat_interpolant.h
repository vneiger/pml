/*
    Copyright (C) 2026 Gilles Villard
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include "pml.h"

#ifndef NMOD_POLY_MAT_INTERPOLANT_H
#define NMOD_POLY_MAT_INTERPOLANT_H

#include <flint/nmod_types.h>
#include <flint/nmod_poly_mat.h>

#include "nmod_poly_mat_forms.h" // for orientation_t
#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/* General interface for interpolant basis verification       */
/*------------------------------------------------------------*/

int nmod_poly_mat_is_interpolant_basis(const nmod_poly_mat_t intbas,
                                       const ulong * pts,
                                       const nmod_mat_struct * E,
                                       slong d,
                                       const slong * shift,
                                       orientation_t orient);

/*---------------------------------------------------------------*/
/* M-IntBasis algorithm (uniform number of interpolation points) */
/*---------------------------------------------------------------*/

void nmod_poly_mat_mintbasis(nmod_poly_mat_t intbas,
                             slong * shift,
                             const ulong * pts,
                             const nmod_mat_struct * E,
                             slong d);

/*----------------------------------------------------------------*/
/* PM-IntBasis algorithm (uniform number of interpolation points) */
/*----------------------------------------------------------------*/

void nmod_poly_mat_pmintbasis(nmod_poly_mat_t intbas,
                              slong * shift,
                              const ulong * pts,
                              const nmod_mat_struct * E,
                              slong d);

/*------------------------------------------------------------*/
/* PM-IntBasis algorithm, geometric points                    */
/*------------------------------------------------------------*/

void nmod_poly_mat_pmintbasis_geometric(nmod_poly_mat_t intbas,
                                        slong * shift,
                                        ulong * pts,
                                        const nmod_mat_struct * E,
                                        ulong r,
                                        slong d);

void nmod_poly_mat_pmintbasis_geometric_auto(nmod_poly_mat_t intbas,
                                             slong * shift,
                                             ulong * pts,
                                             const nmod_mat_struct * E,
                                             slong d);

/*------------------------------------------------------------*/
/* General interface for interpolant basis computation        */
/*------------------------------------------------------------*/

void nmod_poly_mat_interpolant_basis(nmod_poly_mat_t P,
                                     slong * rdeg,
                                     const nmod_mat_t V,
                                     nn_srcptr pts,
                                     const slong * shift,
                                     poly_mat_form_t form);

/*------------------------------------------------------------*/
/* Interpolant bases via Krylov matrices                      */
/*------------------------------------------------------------*/

void nmod_poly_mat_interpolant_basis_krylov(nmod_poly_mat_t P,
                                            const nmod_mat_t V,
                                            nn_srcptr pts,
                                            const slong * shift);

#ifdef __cplusplus
}
#endif

#endif // NMOD_POLY_MAT_INTERPOLANT_H
