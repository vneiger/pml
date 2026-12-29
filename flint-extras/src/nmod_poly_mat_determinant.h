/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_DETERMINANT_H
#define NMOD_POLY_MAT_DETERMINANT_H

#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>

#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

slong _nmod_poly_mat_upper_triangularize_iter(nmod_poly_struct * diag, nmod_poly_mat_t mat);

void nmod_poly_mat_det_iter(nmod_poly_t det, nmod_poly_mat_t mat);

void nmod_poly_mat_det_minors(nmod_poly_t det, const nmod_poly_mat_t pmat);

/* TODO nmod_poly_mat_degree_det_bound gives a sharper bound `D`, but then the
 * entries may have degree larger than `D` and the evaluation must handle
 * inputs longer than the number of points */
int nmod_poly_mat_det_geometric(nmod_poly_t det, const nmod_poly_mat_t pmat);

/* TODO as for the Hermite diagonal, inputs with unbalanced degrees (e.g. one
 *   row of much higher degree) are slow, since the kernel basis computation
 *   then treats the long rows through many recursive calls
 * TODO for degree-1 inputs, the kernel step could be done by linear algebra:
 *   for F_R = [A2 ; x I - A1] with A2 invertible, K = [x I - S | -A2] with S =
 *   A2 A1 A2^{-1} is a minimal kernel basis and K F_L is monic (n = 800,
 *   60-bit: first step 1000 ms -> 163 ms); in general, kernel rows correspond
 *   to linear relations among the rows of A2, A2 A1, A2 A1^2, ...
 *   (observability indices of (A1, A2)), and the same holds at deeper levels
 *   for [N ; D] with D monic, via the block companion of D (an
 *   all-linear-algebra LNZ for characteristic matrices); see also the Hermite
 *   diagonal of characteristic matrices */
void nmod_poly_mat_det_lnz(nmod_poly_t det, const nmod_poly_mat_t pmat);

void _nmod_poly_mat_det_lnz(nmod_poly_t det, const nmod_poly_mat_t pmat, int hybrid);

/* TODO thresholds to be retuned on a few machines and moduli: they come from
 *   timings on an Intel Xeon with AVX-512 with a 60-bit prime, before the
 *   speed-up of the weak Popov iteration; the ratio 3 between `n*d` and `D` is
 *   the crossover observed between Mulders-Storjohann and LNZ for `n <= 256`
 * TODO a well-made degree-1 path: the characteristic polynomial of `-A^{-1} B`
 *   is computed by FLINT's `nmod_mat_charpoly` (Danilevsky), whereas
 *   _nmod_mat_charpoly_lnz_block_krylov (nmod_mat_extra.h) is 1.1 to 11 times
 *   faster on generic matrices of dimension 20 to 1024; this needs a charpoly
 *   interface with a fallback for the non-generic matrices on which it fails,
 *   and `A^{-1} B` could be applied to the Krylov blocks instead of being
 *   formed */
void nmod_poly_mat_determinant(nmod_poly_t det, const nmod_poly_mat_t pmat);

#ifdef __cplusplus
}
#endif

#endif /* NMOD_POLY_MAT_DETERMINANT_H */
