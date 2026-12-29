/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_EXTRA_H
#define NMOD_POLY_MAT_EXTRA_H

/* TODO benchmark performance
 * TODO test for memory leaks */

// include flint's matrices
#include <flint/nmod_poly_mat.h>

#include "pml.h"

// include flint-extra's files
#include "nmod_poly_mat_utils.h"

#include "nmod_poly_mat_io.h"
#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_arith.h"

#include "nmod_poly_mat_multiply.h"

#include "nmod_poly_mat_approximant.h"
#include "nmod_poly_mat_interpolant.h"

#include "nmod_poly_mat_determinant.h"

#include "nmod_poly_mat_inverse.h"
#include "nmod_poly_mat_linsolve.h"

#include "nmod_poly_mat_kernel.h"
#include "nmod_poly_mat_relation_basis.h"

#include "nmod_poly_mat_row_basis.h"

#include "nmod_poly_mat_division.h"

// TODO implem + doc
//slong nmod_poly_mat_linsolve_mulders_storjohann(nmod_poly_mat_t mat);

#endif // NMOD_POLY_MAT_EXTRA_H
