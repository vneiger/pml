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
    The staircase of J is given by the helpers of nmod_mat_extra, and the
    kernel is nmod_mat_multi_krylov_kernel_staircase for the m x D matrix
    F of the coefficients of the f_i on its monomials. The arguments of
    the kernel are checked before any allocation (the order here, the
    exponents by the helpers), so that it raises no exception.
*/

static void
_check_args(slong m, module_ordering_t mord, const slong * shift,
        const nmod_mpoly_ctx_t ctx)
{
    if (m < 0)
        flint_throw(FLINT_ERROR, "nmod_mpoly_module_approximant_basis: "
                    "m must be nonnegative\n");
    _nmod_mat_multi_krylov_check_order(ctx->minfo->nvars, ctx->minfo->ord,
                                       mord, shift, m);
}

/*
    F[i,j] is the coefficient of X^(s_j) in f_i, s_j being the row j of
    exps (D x r, any order): the terms of the f_i are looked up in a table
    of the staircase, and those which are not found are in J (an exponent
    which does not fit in an slong is not in the staircase).
*/
static void
_approximant(nmod_mpoly_struct ** G, slong * len, const nmod_mpoly_struct * f,
        slong m, const slong * exps, slong D, module_ordering_t mord,
        const slong * shift, const nmod_mpoly_ctx_t ctx)
{
    slong r = ctx->minfo->nvars, i, j, t, x;
    slong * e;
    nmod_mat_t F;
    nmod_mat_multi_krylov_t res;
    _nmod_mat_multi_krylov_table_t T;

    _nmod_mat_multi_krylov_table_init(T, r);
    for (j = 0; j < D; j++)
    {
        x = _nmod_mat_multi_krylov_table_insert(T, exps + j * r, 0);
        T->row[x] = j;
    }

    e = flint_malloc((r + 1) * sizeof(slong));
    nmod_mat_init(F, m, D, ctx->mod.n);
    for (i = 0; i < m; i++)
        for (t = 0; t < nmod_mpoly_length(f + i, ctx); t++)
        {
            if (!nmod_mpoly_term_exp_fits_si(f + i, t, ctx))
                continue;
            nmod_mpoly_get_term_exp_si(e, f + i, t, ctx);
            x = _nmod_mat_multi_krylov_table_find(T, e, 0);
            if (x >= 0)
                nmod_mat_entry(F, i, T->row[x]) =
                    nmod_mpoly_get_term_coeff_ui(f + i, t, ctx);
        }
    _nmod_mat_multi_krylov_table_clear(T);
    flint_free(e);

    nmod_mat_multi_krylov_init(res);
    nmod_mat_multi_krylov_kernel_staircase(res, F, exps, r, ctx->minfo->ord,
                                           mord, shift);
    _nmod_mat_multi_krylov_get_mpoly_vec(G, len, res, ctx);
    nmod_mat_multi_krylov_clear(res);
    nmod_mat_clear(F);
}

void
nmod_mpoly_module_approximant_basis_box(nmod_mpoly_struct ** G,
        slong * len, const nmod_mpoly_struct * f, slong m, const slong * dims,
        module_ordering_t mord, const slong * shift, const nmod_mpoly_ctx_t ctx)
{
    slong r = ctx->minfo->nvars, D;
    slong * exps;

    _check_args(m, mord, shift, ctx);

    D = nmod_mat_multi_krylov_staircase_box(NULL, dims, r);
    exps = flint_malloc((D * r + 1) * sizeof(slong));
    nmod_mat_multi_krylov_staircase_box(exps, dims, r);
    _approximant(G, len, f, m, exps, D, mord, shift, ctx);
    flint_free(exps);
}

void
nmod_mpoly_module_approximant_basis_degree(nmod_mpoly_struct ** G,
        slong * len, const nmod_mpoly_struct * f, slong m, slong deg,
        module_ordering_t mord, const slong * shift, const nmod_mpoly_ctx_t ctx)
{
    slong r = ctx->minfo->nvars, D;
    slong * exps;

    _check_args(m, mord, shift, ctx);

    D = nmod_mat_multi_krylov_staircase_degree(NULL, deg, r);
    exps = flint_malloc((D * r + 1) * sizeof(slong));
    nmod_mat_multi_krylov_staircase_degree(exps, deg, r);
    _approximant(G, len, f, m, exps, D, mord, shift, ctx);
    flint_free(exps);
}

int
nmod_mpoly_module_approximant_basis_gens(nmod_mpoly_struct ** G,
        slong * len, const nmod_mpoly_struct * f, slong m, const slong * gens,
        slong ngens, module_ordering_t mord, const slong * shift,
        const nmod_mpoly_ctx_t ctx)
{
    slong r = ctx->minfo->nvars, D;
    slong * exps;

    _check_args(m, mord, shift, ctx);

    *G = NULL;
    *len = 0;

    D = nmod_mat_multi_krylov_staircase_gens(NULL, gens, ngens, r);
    if (D < 0)
        return 0;

    exps = flint_malloc((D * r + 1) * sizeof(slong));
    nmod_mat_multi_krylov_staircase_gens(exps, gens, ngens, r);
    _approximant(G, len, f, m, exps, D, mord, shift, ctx);
    flint_free(exps);

    return 1;
}
