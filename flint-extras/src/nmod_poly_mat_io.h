/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_IO_H
#define NMOD_POLY_MAT_IO_H

#include <flint/nmod_types.h>

#include "pml.h"
#include "nmod_poly_mat_forms.h" // for orientation_t

#ifdef __cplusplus
extern "C" {
#endif

/* TODO print to file
 * TODO pretty print to file */

void nmod_poly_mat_print_pretty(const nmod_poly_mat_t mat, const char * var);

void nmod_poly_mat_degree_matrix_print_pretty(const nmod_poly_mat_t mat);
void nmod_poly_mat_degree_matrix_shifted_print_pretty(const nmod_poly_mat_t mat,
                                                      const slong *shift,
                                                      orientation_t orient);

void nmod_poly_mat_leading_matrix_print_pretty(const nmod_poly_mat_t mat,
                                               const slong *shift,
                                               orientation_t orient);

#ifdef __cplusplus
}
#endif

#endif // NMOD_POLY_MAT_UTILS_H

/* -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*- */
// vim:sts=4:sw=4:ts=4:et:sr:cino=>s,f0,{0,g0,(0,\:0,t0,+0,=s
