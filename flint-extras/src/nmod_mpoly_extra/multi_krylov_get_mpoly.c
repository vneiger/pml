/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod.h>
#include <flint/nmod_mpoly.h>
#include "nmod_mpoly_extra/impl.h"

/*
    The terms are pushed by decreasing monomial for the order of the
    computation (the leading one, then the basis monomials from the last
    one, R[j,t] being zero for the b_t larger than nu_j), so that each
    coordinate is sorted if ctx has the base order of the computation, for
    any module ordering and shift; nmod_mpoly_sort_terms sorts it
    otherwise. No combination is needed: the monomials of one coordinate
    are distinct.
*/
void
nmod_mat_multi_krylov_get_mpoly(nmod_mpoly_struct * G,
        const nmod_mat_multi_krylov_t res, const nmod_mpoly_ctx_t ctx)
{
    slong r = res->nvars, m = res->m, nb = res->rank, j, i, t, k;
    ulong * ue;
    nmod_t mod = ctx->mod;

    if (ctx->minfo->nvars != r)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov_get_mpoly: "
                    "ctx must have res->nvars variables\n");
    if (res->R->r != res->nlm || res->R->c != nb)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov_get_mpoly: "
                    "res must have the relations\n");
    if (res->R->mod.n != mod.n)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov_get_mpoly: "
                    "ctx must have the modulus of res\n");

    ue = flint_malloc((r + 1) * sizeof(ulong));

    for (j = 0; j < res->nlm; j++)
    {
        nmod_mpoly_struct * Gj = G + j * m;
        nn_srcptr Rj = (nb > 0) ? nmod_mat_entry_ptr(res->R, j, 0) : NULL;

        for (i = 0; i < m; i++)
            nmod_mpoly_zero(Gj + i, ctx);

        for (k = 0; k < r; k++)
            ue[k] = res->lexp[j * r + k];
        nmod_mpoly_push_term_ui_ui(Gj + res->lpos[j], 1, ue, ctx);

        for (t = nb - 1; t >= 0; t--)
        {
            if (Rj[t] == 0)
                continue;
            for (k = 0; k < r; k++)
                ue[k] = res->bexp[t * r + k];
            nmod_mpoly_push_term_ui_ui(Gj + res->bpos[t], nmod_neg(Rj[t], mod), ue, ctx);
        }

        for (i = 0; i < m; i++)
            nmod_mpoly_sort_terms(Gj + i, ctx);
    }

    flint_free(ue);
}

void
_nmod_mat_multi_krylov_get_mpoly_vec(nmod_mpoly_struct ** G, slong * len,
        const nmod_mat_multi_krylov_t res, const nmod_mpoly_ctx_t ctx)
{
    slong n = res->nlm * res->m, j;

    *len = res->nlm;
    *G = flint_malloc((n + 1) * sizeof(nmod_mpoly_struct));
    for (j = 0; j < n; j++)
        nmod_mpoly_init(*G + j, ctx);
    nmod_mat_multi_krylov_get_mpoly(*G, res, ctx);
}
