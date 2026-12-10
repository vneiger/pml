/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include <flint/nmod.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_mpoly.h>
#include "nmod_mpoly_extra/impl.h"

/*
    The leading monomial of element j (lexp + j * r, lpos[j]) is the
    largest for O of the first terms of its nonzero coordinates; its
    coefficient is put in lc[j]. Returns 0 if some element is zero, 1
    otherwise. Throws if a first exponent does not fit in an slong.
*/
static int
_leading_terms(slong * lexp, slong * lpos, ulong * lc,
        const nmod_mpoly_struct * G, slong len, slong m,
        const _nmod_mat_multi_krylov_order_t O, const nmod_mpoly_ctx_t ctx)
{
    slong r = O->nvars, j, i;
    slong * e = flint_malloc((r + 1) * sizeof(slong));
    int ret = 1;

    for (j = 0; j < len && ret; j++)
    {
        slong * lj = lexp + j * r;

        lpos[j] = -1;
        for (i = 0; i < m; i++)
        {
            const nmod_mpoly_struct * g = G + j * m + i;

            if (nmod_mpoly_is_zero(g, ctx))
                continue;
            if (!nmod_mpoly_term_exp_fits_si(g, 0, ctx))
            {
                flint_free(e);
                flint_throw(FLINT_ERROR, "nmod_mat_mulmat_set_mpoly_module_groebner: "
                            "leading exponents must fit in an slong\n");
            }
            nmod_mpoly_get_term_exp_si(e, g, 0, ctx);
            if (lpos[j] < 0 || _nmod_mat_multi_krylov_order_cmp(O, e, i, lj, lpos[j]) > 0)
            {
                memcpy(lj, e, r * sizeof(slong));
                lpos[j] = i;
                lc[j] = nmod_mpoly_get_term_coeff_ui(g, 0, ctx);
            }
        }
        ret = (lpos[j] >= 0);
    }

    flint_free(e);
    return ret;
}

/*
    The leading monomials give the staircase and the chains
    (_nmod_mat_mulmat_set_staircase, which checks the finite codimension
    and the minimality), the other terms give the normal forms of the
    leading monomials (row j of N: the element j without its leading term,
    divided by its leading coefficient, negated; each monomial must be
    standard, found in a table of the basis).
*/
int
_nmod_mat_mulmat_staircase_mpoly(nmod_mat_mulmat_t Q, slong * lexp,
        slong * lpos, nmod_mat_t N, const nmod_mpoly_struct * G, slong len,
        const _nmod_mat_multi_krylov_order_t O, const nmod_mpoly_ctx_t ctx)
{
    slong r = O->nvars, m = O->m, D, j, i, t, x;
    slong * e;
    ulong * lc;
    int ret;
    nmod_t mod = ctx->mod;
    _nmod_mat_multi_krylov_table_t T;

    lc = flint_malloc((len + 1) * sizeof(ulong));
    e = flint_malloc((r + 1) * sizeof(slong));

    ret = _leading_terms(lexp, lpos, lc, G, len, m, O, ctx) ? 1 : -1;

    if (ret == 1)
        ret = _nmod_mat_mulmat_set_staircase(Q, lexp, lpos, len, O, mod);

    if (ret == 1)
    {
        D = Q->D;
        _nmod_mat_multi_krylov_table_init(T, r);
        for (t = 0; t < D; t++)
        {
            x = _nmod_mat_multi_krylov_table_insert(T, Q->exp + t * r, Q->pos[t]);
            T->row[x] = t;
        }

        nmod_mat_clear(N);
        nmod_mat_init(N, len, D, mod.n);
        for (j = 0; j < len && ret == 1; j++)
        {
            ulong c = nmod_neg(nmod_inv(lc[j], mod), mod);

            for (i = 0; i < m && ret == 1; i++)
            {
                const nmod_mpoly_struct * g = G + j * m + i;

                for (t = (i == lpos[j]) ? 1 : 0; t < nmod_mpoly_length(g, ctx); t++)
                {
                    if (!nmod_mpoly_term_exp_fits_si(g, t, ctx))
                    {
                        ret = -1;
                        break;
                    }
                    nmod_mpoly_get_term_exp_si(e, g, t, ctx);
                    x = _nmod_mat_multi_krylov_table_find(T, e, i);
                    if (x < 0)
                    {
                        ret = -1;
                        break;
                    }
                    nmod_mat_entry(N, j, T->row[x]) =
                        nmod_mul(nmod_mpoly_get_term_coeff_ui(g, t, ctx), c, mod);
                }
            }
        }

        _nmod_mat_multi_krylov_table_clear(T);
    }

    flint_free(lc);
    flint_free(e);

    return ret;
}

/* then the other monomials of the border by the border recurrence
   (_nmod_mat_mulmat_set_border) */
int
nmod_mat_mulmat_set_mpoly_module_groebner(nmod_mat_mulmat_t Q,
        const nmod_mpoly_struct * G, slong len, slong m,
        module_ordering_t mord, const slong * shift, const nmod_mpoly_ctx_t ctx)
{
    slong r = ctx->minfo->nvars;
    slong * lexp, * lpos;
    int ret;
    _nmod_mat_multi_krylov_order_t O;
    nmod_mat_t N;

    _nmod_mat_multi_krylov_check_order(r, ctx->minfo->ord, mord, shift, m);
    if (m < 1)
        flint_throw(FLINT_ERROR, "nmod_mat_mulmat_set_mpoly_module_groebner: "
                    "m must be positive\n");

    lexp = flint_malloc((len * r + 1) * sizeof(slong));
    lpos = flint_malloc((len + 1) * sizeof(slong));
    _nmod_mat_multi_krylov_order_init(O, ctx->minfo->ord, r, m, mord, shift);
    nmod_mat_init(N, 0, 0, ctx->mod.n);

    ret = _nmod_mat_mulmat_staircase_mpoly(Q, lexp, lpos, N, G, len, O, ctx);
    if (ret == 1)
        _nmod_mat_mulmat_set_border(Q, lexp, lpos, len, N, O);

    nmod_mat_clear(N);
    _nmod_mat_multi_krylov_order_clear(O);
    flint_free(lexp);
    flint_free(lpos);

    return ret;
}

int
nmod_mat_mulmat_set_mpoly_groebner(nmod_mat_mulmat_t Q,
        const nmod_mpoly_struct * G, slong len, const nmod_mpoly_ctx_t ctx)
{
    return nmod_mat_mulmat_set_mpoly_module_groebner(Q, G, len, 1,
            MOD_ORD_TOP, NULL, ctx);
}
