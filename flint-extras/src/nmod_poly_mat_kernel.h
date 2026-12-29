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

#ifndef NMOD_POLY_MAT_KERNEL_H
#define NMOD_POLY_MAT_KERNEL_H

#include <flint/nmod_poly_mat.h>

#include "nmod_poly_mat_forms.h"

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/* Computing kernel bases                                     */
/*------------------------------------------------------------*/
slong nmod_poly_mat_kernel(nmod_poly_mat_t ker,
                           slong * pivind,
                           slong * shift,
                           const nmod_poly_mat_t pmat,
                           poly_mat_form_t form,
                           orientation_t orient);

slong nmod_poly_mat_kernel_via_approx(nmod_poly_mat_t ker,
                                      slong * pivind,
                                      slong * shift,
                                      const nmod_poly_mat_t pmat);

/* TODO unbalanced row degrees (e.g. a few rows of large degree) are partly
 *   handled (in particular with linear system solving instances in mind, one
 *   row of very large degree), but we expect some improvements to still be
 *   possible
 * TODO unbalanced column degrees (e.g. a few columns of large degree) are not
 *   handled specifically */

slong nmod_poly_mat_kernel_zls_approx(nmod_poly_mat_t ker,
                                      slong * pivind,
                                      slong * shift,
                                      nmod_poly_mat_t pmat);

/* FIXME not implemented yet: using interpolant basis at sufficiently many points */
/* slong nmod_poly_mat_kernel_via_interp(nmod_poly_mat_t ker, */
/*                                       slong * shift, */
/*                                       const nmod_poly_mat_t pmat); */

/* FIXME not implemented yet: ZLS algo using interpolant basis */
/* slong nmod_poly_mat_kernel_zls_interp(nmod_poly_mat_t ker, */
/*                                       slong * shift, */
/*                                       const nmod_poly_mat_t pmat); */

/* FIXME could add a "prepare pmat" function:
 * A/ compute rdeg and cdeg
 * ->suppress zero columns
 * ->trivialize zero rows
 * B/ handle case of constant matrices
 * C/ go for actual work */

/*------------------------------------------------------------*/
/* Verification                                               */
/*------------------------------------------------------------*/
int nmod_poly_mat_is_kernel(const nmod_poly_mat_t ker,
                            const slong * shift,
                            const nmod_poly_mat_t pmat,
                            poly_mat_form_t form,
                            orientation_t orient);

#ifdef __cplusplus
}
#endif

#endif
