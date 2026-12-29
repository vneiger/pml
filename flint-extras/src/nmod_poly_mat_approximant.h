/*
    Copyright (C) 2025 Vincent Neiger, Kevin Tran
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include "pml.h"

/* TODO */

// ** shift: modify them in place or keep them as it is done now?

// ** partial linearization for the case of few columns, at least in somehow
// generic case (way to verify result?)

// ** specific case of Pade approx [[F],[-1]]: there is some gain which can be
// obtained by tuning the higher recursion level, at least

// ** for uniform shift, implement generic case (not handling shifts/not doing
// permutations at all) and see if it is substantially faster than at least for
// some ranges of parameters

// ** shifted generic: from shift, deduce the pivot degree expected generically
// and use this as a shift instead of 'shift', then obtain directly Popov
// approx basis; skipping the first call to find the pivot degree (in addition,
// will this be more efficient because shift is nicer?)

// iterative version / mbasis / pmbasis: compare different ways of obtaining Popov
// (recompute with new shift, or maintain normal form, or work on output basis)

#ifndef NMOD_POLY_MAT_APPROXIMANT_H
#define NMOD_POLY_MAT_APPROXIMANT_H

#include <flint/nmod_types.h>

#include "nmod_poly_mat_forms.h" // for orientation_t
#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

/*-----------------------------------------------------------------------*/
/* General interfaces for approximant basis computation and verification */
/*-----------------------------------------------------------------------*/

void nmod_poly_mat_approximant_basis(nmod_poly_mat_t P,
                                     slong * rdeg,
                                     const nmod_poly_mat_t F,
                                     const slong * orders,
                                     const slong * shift,
                                     poly_mat_form_t form);

/* TODO support other forms, and right approximants */
int nmod_poly_mat_is_approximant_basis(const nmod_poly_mat_t appbas,
                                       const nmod_poly_mat_t pmat,
                                       slong order,
                                       const slong * shift,
                                       orientation_t orient);

/*------------------------------------------------------------*/
/* M-Basis algorithm (uniform approximant order)              */
/*------------------------------------------------------------*/

void nmod_poly_mat_mbasis(nmod_poly_mat_t appbas,
                          slong * shift,
                          const nmod_poly_mat_t pmat,
                          slong order);

/*------------------------------------------------------------*/
/* PM-Basis algorithm (uniform approximant order)             */
/*------------------------------------------------------------*/

/* TODO middle_product currently naive */

void nmod_poly_mat_pmbasis(nmod_poly_mat_t appbas,
                           slong * shift,
                           const nmod_poly_mat_t pmat,
                           slong order);

/*------------------------------------------------------------*/
/* Approximant and M-Pade bases via Krylov matrices           */
/*------------------------------------------------------------*/

void nmod_poly_mat_approximant_basis_krylov(nmod_poly_mat_t P,
                                            const nmod_poly_mat_t F,
                                            const slong * orders,
                                            const slong * shift);

void nmod_poly_mat_mpade_basis_krylov(nmod_poly_mat_t P,
                                      const nmod_poly_mat_t F,
                                      nn_srcptr pts,
                                      const slong * orders,
                                      const slong * shift);

#ifdef __cplusplus
}
#endif

#endif // NMOD_POLY_MAT_APPROXIMANT_H
