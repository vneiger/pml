/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_RELATION_BASIS_H
#define NMOD_POLY_MAT_RELATION_BASIS_H

#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include "nmod_poly_mat_forms.h" // for poly_mat_form_t

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/* Relation bases via Krylov matrices                         */
/*------------------------------------------------------------*/

int nmod_poly_mat_krylov_kernel_basis(nmod_poly_mat_t P,
                                      const nmod_mat_t V,
                                      const nmod_mat_t M,
                                      const slong * shift,
                                      const slong * degrees);

int nmod_poly_mat_krylov_kernel_basis_jordan(nmod_poly_mat_t P,
                                             const nmod_mat_t V,
                                             nn_srcptr eig,
                                             const slong * sizes,
                                             slong nblocks,
                                             const slong * shift,
                                             const slong * degrees);

int nmod_poly_mat_krylov_kernel_basis_mosaic_companion(nmod_poly_mat_t P,
                                                       const nmod_mat_t V,
                                                       const nmod_mat_t Mtop,
                                                       const slong * sizes,
                                                       slong nchains,
                                                       const slong * perm,
                                                       const slong * shift,
                                                       const slong * degrees);

int nmod_poly_mat_krylov_kernel_basis_diag_companion(nmod_poly_mat_t P,
                                                     const nmod_mat_t V,
                                                     nn_srcptr top,
                                                     const slong * sizes,
                                                     slong nblocks,
                                                     const slong * shift,
                                                     const slong * degrees);

/*------------------------------------------------------------*/
/* Congruence bases                                           */
/*------------------------------------------------------------*/

void nmod_poly_mat_congruence_basis(nmod_poly_mat_t P,
                                    slong * rdeg,
                                    const nmod_poly_mat_t F,
                                    const nmod_poly_struct * moduli,
                                    const slong * shift,
                                    poly_mat_form_t form);

void nmod_poly_mat_congruence_basis_krylov(nmod_poly_mat_t P,
                                           const nmod_poly_mat_t F,
                                           const nmod_poly_struct * moduli,
                                           const slong * shift);

#ifdef __cplusplus
}
#endif

#endif
