/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod_mat.h>
#include <flint/nmod_mpoly.h>
#include "nmod_mpoly_extra/impl.h"

/*
    The kernels of nmod_mat_extra for points with multiplicities, whose
    other arguments they check; with exps = sizes = NULL, they have the
    operators and F of nmod_mat_multi_krylov_kernel_points and
    nmod_mat_multi_krylov_ideal_points. The number of variables and the
    modulus are checked here, so that the conversion raises no exception.
*/

void
nmod_mpoly_module_interpolant_basis(nmod_mpoly_struct ** G, slong * len,
        const nmod_mat_t F, const nmod_mat_t pts, const slong * exps,
        const slong * sizes, module_ordering_t mord, const slong * shift,
        const nmod_mpoly_ctx_t ctx)
{
    nmod_mat_multi_krylov_t res;

    if (pts->r != ctx->minfo->nvars)
        flint_throw(FLINT_ERROR, "nmod_mpoly_module_interpolant_basis: pts "
                    "must have one row per variable of ctx\n");
    if (F->mod.n != ctx->mod.n || pts->mod.n != ctx->mod.n)
        flint_throw(FLINT_ERROR, "nmod_mpoly_module_interpolant_basis: F, pts "
                    "and ctx must have the same modulus\n");

    nmod_mat_multi_krylov_init(res);
    nmod_mat_multi_krylov_kernel_jordan(res, F, pts, exps, sizes,
                                        ctx->minfo->ord, mord, shift);
    _nmod_mat_multi_krylov_get_mpoly_vec(G, len, res, ctx);
    nmod_mat_multi_krylov_clear(res);
}

void
nmod_mpoly_groebner_vanishing_ideal(nmod_mpoly_struct ** G, slong * len,
        const nmod_mat_t pts, const slong * exps, const slong * sizes,
        const nmod_mpoly_ctx_t ctx)
{
    nmod_mat_multi_krylov_t res;

    if (pts->r != ctx->minfo->nvars)
        flint_throw(FLINT_ERROR, "nmod_mpoly_groebner_vanishing_ideal: pts "
                    "must have one row per variable of ctx\n");
    if (pts->mod.n != ctx->mod.n)
        flint_throw(FLINT_ERROR, "nmod_mpoly_groebner_vanishing_ideal: pts "
                    "and ctx must have the same modulus\n");

    nmod_mat_multi_krylov_init(res);
    nmod_mat_multi_krylov_ideal_jordan(res, pts, exps, sizes, ctx->minfo->ord);
    _nmod_mat_multi_krylov_get_mpoly_vec(G, len, res, ctx);
    nmod_mat_multi_krylov_clear(res);
}
