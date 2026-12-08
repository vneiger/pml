/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod_mpoly.h>
#include "nmod_mat_extra/multi_krylov_impl.h"
#include "nmod_mpoly_extra.h"

int
nmod_mpoly_module_groebner_change_order(nmod_mpoly_struct ** G, slong * len,
        const nmod_mpoly_struct * Gin, slong lenin, slong m,
        module_ordering_t mord, const slong * shift,
        module_ordering_t mordin, const slong * shiftin,
        const nmod_mpoly_ctx_t ctx, const nmod_mpoly_ctx_t ctxin)
{
    slong r = ctx->minfo->nvars, j, k;
    int ret;
    nmod_mat_mulmat_t Q;
    nmod_mat_multi_krylov_t res;
    _nmod_mat_krylov_op_struct * ops;
    _nmod_mat_multi_krylov_order_t O;

    if (ctx->minfo->nvars != ctxin->minfo->nvars || ctx->mod.n != ctxin->mod.n)
        flint_throw(FLINT_ERROR, "nmod_mpoly_module_groebner_change_order: the "
                    "contexts must have the same number of variables and modulus\n");
    _nmod_mat_multi_krylov_check_order(ctx->minfo->nvars, ctx->minfo->ord,
            mord, shift, m);

    *G = NULL;
    *len = 0;

    nmod_mat_mulmat_init(Q);
    ret = nmod_mat_mulmat_set_mpoly_module_groebner(Q, Gin, lenin, m,
            mordin, shiftin, ctxin);

    if (ret == 1)
    {
        /* the syzygies of eps_0, ..., eps_{m-1} for the multiplications:
           the module (nmod_mat_multi_krylov_kernel_mulmat, whose arguments
           hold by construction, with -2 instead of its exception) */
        ops = flint_malloc(r * sizeof(_nmod_mat_krylov_op_struct));
        _nmod_mat_mulmat_ops_init(ops, Q);
        _nmod_mat_multi_krylov_order_init(O, ctx->minfo->ord, r, m, mord, shift);
        nmod_mat_multi_krylov_init(res);
        if (!_nmod_mat_multi_krylov_iter(res, Q->F, ops, O, 1,
                    _NMOD_MAT_KRYLOV_KERNEL_AUTO, 0, 1, NULL))
            ret = -2;
        for (k = 0; k < r; k++)
            _nmod_mat_krylov_op_clear(ops + k);
        flint_free(ops);
        _nmod_mat_multi_krylov_order_clear(O);

        if (ret == 1)
        {
            *len = res->nlm;
            *G = flint_malloc((res->nlm * m + 1) * sizeof(nmod_mpoly_struct));
            for (j = 0; j < res->nlm * m; j++)
                nmod_mpoly_init(*G + j, ctx);
            nmod_mat_multi_krylov_get_mpoly(*G, res, ctx);
        }
        nmod_mat_multi_krylov_clear(res);
    }

    nmod_mat_mulmat_clear(Q);

    return ret;
}

int
nmod_mpoly_groebner_change_order(nmod_mpoly_struct ** G, slong * len,
        const nmod_mpoly_struct * Gin, slong lenin,
        const nmod_mpoly_ctx_t ctx, const nmod_mpoly_ctx_t ctxin)
{
    return nmod_mpoly_module_groebner_change_order(G, len, Gin, lenin, 1,
            MOD_ORD_TOP, NULL, MOD_ORD_TOP, NULL, ctx, ctxin);
}
