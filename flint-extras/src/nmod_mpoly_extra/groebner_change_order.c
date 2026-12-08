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
    The multiplication matrices are not formed beforehand: the kernel runs
    on the operators of _nmod_mat_mulmat_lazy_init, which form the top rows
    that its products need, by the border recurrence (see
    multi_krylov_impl.h). The rows formed and the products are those of
    nmod_mat_mulmat_set_mpoly_module_groebner followed by
    nmod_mat_multi_krylov_kernel_mulmat (whose arguments are checked here:
    the dimensions hold by construction), so the result is the same, for
    any input (-2 where the kernel would raise its exception); the checks
    of the input, with their return values and exceptions, are done before
    the kernel, as by nmod_mat_mulmat_set_mpoly_module_groebner.
*/
int
nmod_mpoly_module_groebner_change_order(nmod_mpoly_struct ** G, slong * len,
        const nmod_mpoly_struct * Gin, slong lenin, slong m,
        module_ordering_t mord, const slong * shift,
        module_ordering_t mordin, const slong * shiftin,
        const nmod_mpoly_ctx_t ctx, const nmod_mpoly_ctx_t ctxin)
{
    slong r = ctx->minfo->nvars, j;
    slong * lexp, * lpos;
    int ret;
    nmod_mat_mulmat_t Q;
    nmod_mat_t N;
    nmod_mat_multi_krylov_t res;
    _nmod_mat_multi_krylov_order_t Oin, O;
    _nmod_mat_mulmat_lazy_t L;

    if (ctx->minfo->nvars != ctxin->minfo->nvars || ctx->mod.n != ctxin->mod.n)
        flint_throw(FLINT_ERROR, "nmod_mpoly_module_groebner_change_order: the "
                    "contexts must have the same number of variables and modulus\n");
    _nmod_mat_multi_krylov_check_order(r, ctx->minfo->ord, mord, shift, m);

    *G = NULL;
    *len = 0;

    /* the checks of nmod_mat_mulmat_set_mpoly_module_groebner */
    _nmod_mat_multi_krylov_check_order(r, ctxin->minfo->ord, mordin, shiftin, m);
    if (m < 1)
        flint_throw(FLINT_ERROR, "nmod_mat_mulmat_set_mpoly_module_groebner: "
                    "m must be positive\n");

    lexp = flint_malloc((lenin * r + 1) * sizeof(slong));
    lpos = flint_malloc((lenin + 1) * sizeof(slong));
    _nmod_mat_multi_krylov_order_init(Oin, ctxin->minfo->ord, r, m, mordin, shiftin);
    nmod_mat_mulmat_init(Q);
    nmod_mat_init(N, 0, 0, ctx->mod.n);

    ret = _nmod_mat_mulmat_staircase_mpoly(Q, lexp, lpos, N, Gin, lenin, Oin, ctxin);

    if (ret == 1)
    {
        /* the syzygies of eps_0, ..., eps_{m-1} for the multiplications:
           the module; -2 if the kernel finds that the matrices do not
           commute */
        _nmod_mat_mulmat_lazy_init(L, Q, lexp, lpos, lenin, N);
        _nmod_mat_multi_krylov_order_init(O, ctx->minfo->ord, r, m, mord, shift);
        nmod_mat_multi_krylov_init(res);
        if (!_nmod_mat_multi_krylov_iter(res, Q->F, L->ops, O, 1,
                    _NMOD_MAT_KRYLOV_KERNEL_AUTO, 0, 1, NULL))
            ret = -2;
        _nmod_mat_mulmat_lazy_clear(L);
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

    nmod_mat_clear(N);
    nmod_mat_mulmat_clear(Q);
    _nmod_mat_multi_krylov_order_clear(Oin);
    flint_free(lexp);
    flint_free(lpos);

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
