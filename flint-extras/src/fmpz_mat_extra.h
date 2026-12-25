/*
    Copyright (C) 2025 Vincent Neiger, Éric Schost

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef __FMPZ_MAT_EXTRA_H
#define __FMPZ_MAT_EXTRA_H

#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>

#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

/** ------------------------------------------------------------ */
/** a multimodular algorithm for matrix multiplication           */
/** based on flint's fmpz_mat_mul_multi_mod implementation       */
/** uses our fmpz_multimod_CRT, and flint's nmod_mat_mul         */
/**                                                              */
/** Not used in the main algorithms of PML. FLINT: fmpz_mat_mul, */
/** which chooses the algorithm (up to 250 times faster), or     */
/** fmpz_mat_mul_multi_mod for this one (1.5 to 2.2 times faster */
/** in 10 cases out of 11, equal in the last one). December      */
/** 2026, FLINT 3.7.0-dev, one x86-64 machine with AVX-512.      */
/** ------------------------------------------------------------ */
void fmpz_mat_mul_multimod(fmpz_mat_t C, const fmpz_mat_t A, const fmpz_mat_t B);

#ifdef __cplusplus
}
#endif

#endif
