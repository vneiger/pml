/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_ROW_BASIS_H
#define NMOD_POLY_MAT_ROW_BASIS_H

#include <flint/nmod_poly_mat.h>

#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

slong nmod_poly_mat_row_basis(nmod_poly_mat_t rbas,
                              nmod_poly_mat_t lfac,
                              const nmod_poly_mat_t pmat);

slong _nmod_poly_mat_row_basis(nmod_poly_mat_t rbas,
                               nmod_poly_mat_t lfac,
                               const nmod_poly_mat_t pmat,
                               slong thres,
                               slong thres_tall);

slong _nmod_poly_mat_row_basis_weak_popov(nmod_poly_mat_t rbas,
                                          const nmod_poly_mat_t pmat);

int nmod_poly_mat_row_basis_left_factor(nmod_poly_mat_t lfac,
                                        const nmod_poly_mat_t pmat,
                                        const nmod_poly_mat_t rbas,
                                        slong r,
                                        const slong * shift,
                                        int check);

slong nmod_poly_mat_row_basis_zl(nmod_poly_mat_t rbas,
                                 nmod_poly_mat_t lfac,
                                 const nmod_poly_mat_t pmat);

slong _nmod_poly_mat_row_basis_zl_blocks(nmod_poly_mat_t rbas,
                                         const nmod_poly_mat_t pmat,
                                         slong bsize);

int _nmod_poly_mat_row_basis_certify_unimodular(const nmod_poly_mat_t pmat,
                                                const slong * shift,
                                                slong sum_t);

/* TODO in the case of unbalanced degrees, the two approximant basis
 * computations involved (in the kernel basis and in step 3) and the power
 * series computation of step 4 do not have the cost bounds of ZL13, since they
 * work at the maximum order rather than with an average order; achieving these
 * bounds requires approximant bases with non-uniform orders (or partial
 * linearization techniques), which are not available yet */
slong _nmod_poly_mat_row_basis_zl(nmod_poly_mat_t rbas,
                                  nmod_poly_mat_t lfac,
                                  const nmod_poly_mat_t pmat,
                                  const slong * shift,
                                  const nmod_poly_mat_t ker,
                                  const slong * ker_rdeg,
                                  slong nullity,
                                  int check_unimodular);

#ifdef __cplusplus
}
#endif

#endif /* NMOD_POLY_MAT_ROW_BASIS_H */
