/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_MPOLY_EXTRA_H
#define NMOD_MPOLY_EXTRA_H

#include <flint/flint.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_mpoly.h>

#include "pml.h"
#include "nmod_mat_extra.h"

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/* Groebner bases as polynomials                              */
/*------------------------------------------------------------*/

void nmod_mat_multi_krylov_get_mpoly(nmod_mpoly_struct * G,
                                     const nmod_mat_multi_krylov_t res,
                                     const nmod_mpoly_ctx_t ctx);

int nmod_mat_mulmat_set_mpoly_module_groebner(nmod_mat_mulmat_t Q,
                                              const nmod_mpoly_struct * G,
                                              slong len,
                                              slong m,
                                              module_ordering_t mord,
                                              const slong * shift,
                                              const nmod_mpoly_ctx_t ctx);

int nmod_mat_mulmat_set_mpoly_groebner(nmod_mat_mulmat_t Q,
                                       const nmod_mpoly_struct * G,
                                       slong len,
                                       const nmod_mpoly_ctx_t ctx);

int nmod_mpoly_module_groebner_change_order(nmod_mpoly_struct ** G,
                                            slong * len,
                                            const nmod_mpoly_struct * Gin,
                                            slong lenin,
                                            slong m,
                                            module_ordering_t mord,
                                            const slong * shift,
                                            module_ordering_t mordin,
                                            const slong * shiftin,
                                            const nmod_mpoly_ctx_t ctx,
                                            const nmod_mpoly_ctx_t ctxin);

int nmod_mpoly_groebner_change_order(nmod_mpoly_struct ** G,
                                     slong * len,
                                     const nmod_mpoly_struct * Gin,
                                     slong lenin,
                                     const nmod_mpoly_ctx_t ctx,
                                     const nmod_mpoly_ctx_t ctxin);

/*------------------------------------------------------------*/
/* Interpolation and approximation                            */
/*------------------------------------------------------------*/

void nmod_mpoly_module_interpolant_basis(nmod_mpoly_struct ** G,
                                       slong * len,
                                       const nmod_mat_t F,
                                       const nmod_mat_t pts,
                                       const slong * exps,
                                       const slong * sizes,
                                       module_ordering_t mord,
                                       const slong * shift,
                                       const nmod_mpoly_ctx_t ctx);

void nmod_mpoly_groebner_vanishing_ideal(nmod_mpoly_struct ** G,
                                slong * len,
                                const nmod_mat_t pts,
                                const slong * exps,
                                const slong * sizes,
                                const nmod_mpoly_ctx_t ctx);

void nmod_mpoly_module_approximant_basis_box(nmod_mpoly_struct ** G,
                                                slong * len,
                                                const nmod_mpoly_struct * f,
                                                slong m,
                                                const slong * dims,
                                                module_ordering_t mord,
                                                const slong * shift,
                                                const nmod_mpoly_ctx_t ctx);

void nmod_mpoly_module_approximant_basis_degree(nmod_mpoly_struct ** G,
                                                   slong * len,
                                                   const nmod_mpoly_struct * f,
                                                   slong m,
                                                   slong deg,
                                                   module_ordering_t mord,
                                                   const slong * shift,
                                                   const nmod_mpoly_ctx_t ctx);

int nmod_mpoly_module_approximant_basis_gens(nmod_mpoly_struct ** G,
                                                slong * len,
                                                const nmod_mpoly_struct * f,
                                                slong m,
                                                const slong * gens,
                                                slong ngens,
                                                module_ordering_t mord,
                                                const slong * shift,
                                                const nmod_mpoly_ctx_t ctx);

#ifdef __cplusplus
}
#endif

#endif /* NMOD_MPOLY_EXTRA_H */
