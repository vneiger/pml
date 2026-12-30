/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_ARITH_H
#define NMOD_POLY_MAT_ARITH_H

#include <flint/nmod_types.h>

#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

// TODO missing in FLINT:
// - add/sub nmod_mat with nmod_poly_mat 
// - add/sub x**k * nmod_mat to nmod_poly_mat (for polynomial matrices, see
//   nmod_poly_mat_add_shift_left and nmod_poly_mat_sub_shift_left in
//   nmod_poly_mat_utils.h)

/*------------------------------------------------------------*/
/* Multiplication by a constant matrix                        */
/*------------------------------------------------------------*/

void nmod_poly_mat_mul_right_nmod_mat(nmod_poly_mat_t c,
                                      const nmod_poly_mat_t a,
                                      const nmod_mat_t b);

void nmod_poly_mat_mul_left_nmod_mat(nmod_poly_mat_t c,
                                     const nmod_mat_t a,
                                     const nmod_poly_mat_t b);

#ifdef __cplusplus
}
#endif

#endif // NMOD_POLY_MAT_ARITH_H

/* -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*- */
// vim:sts=4:sw=4:ts=4:et:sr:cino=>s,f0,{0,g0,(0,\:0,t0,+0,=s
