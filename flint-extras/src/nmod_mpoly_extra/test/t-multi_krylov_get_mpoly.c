/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/test_helpers.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include "nmod_poly_mat_relation_basis.h"
#include "groebner_test_utils.h"

/* v += c F_i M_0^e_0 ... M_{r-1}^e_{r-1} */
static void
_gt_addmul_row(ulong * v, ulong c, const nmod_mat_t F, slong i,
        const nmod_mat_struct * M, const ulong * e, slong r)
{
    slong D = F->c, k, u;
    nmod_mat_t w, w2;

    nmod_mat_init(w, 1, D, F->mod.n);
    nmod_mat_init(w2, 1, D, F->mod.n);
    _nmod_vec_set(nmod_mat_entry_ptr(w, 0, 0), nmod_mat_entry_ptr(F, i, 0), D);
    for (k = 0; k < r; k++)
        for (u = 0; u < (slong) e[k]; u++)
        {
            nmod_mat_mul(w2, w, M + k);
            nmod_mat_swap(w, w2);
        }
    _nmod_vec_scalar_addmul_nmod(v, nmod_mat_entry_ptr(w, 0, 0), D, c, F->mod);
    nmod_mat_clear(w);
    nmod_mat_clear(w2);
}

/*
    Groebner bases as polynomials, for random commuting matrices and F
    with m = 1 to 3 rows, random orders (TOP with or without shift, POT),
    in a context with the base order or another one: each element p
    satisfies sum_i F_i p_i(M) = 0, its leading monomial nu_j has
    coefficient 1 and there is one term per nonzero relation; for m = 1,
    TOP, no shift and the context of the base order, nu_j is the leading
    term. One variable, TOP: the rows of the shifted Popov basis of
    nmod_poly_mat_krylov_kernel_basis.
*/
TEST_FUNCTION_START(nmod_mat_multi_krylov_get_mpoly, state)
{
    slong iter;

    for (iter = 0; iter < 600 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 3), m = 1 + n_randint(state, 3), D, k, i, j, t, nnz;
        ulong p = _gt_prime(state), * e, * e2, * v;
        int kind = n_randint(state, 3), o = n_randint(state, 3);
        ordering_t ord = _gt_ord(o), cord = n_randint(state, 2) ? ord : _gt_ord(n_randint(state, 3));
        module_ordering_t mord = n_randint(state, 2) ? MOD_ORD_TOP : MOD_ORD_POT;
        slong * shift = NULL;
        nmod_mat_struct M[3];
        nmod_mat_t F;
        nmod_mat_multi_krylov_t res;
        nmod_mpoly_ctx_t ctx;
        nmod_mpoly_struct * G;

        D = 1 + n_randint(state, (r == 1) ? 20 : (r == 2) ? 12 : 8);
        if (mord == MOD_ORD_TOP && n_randint(state, 2))
        {
            shift = flint_malloc(m * r * sizeof(slong));
            for (i = 0; i < m * r; i++)
                shift[i] = n_randint(state, 4);
        }
        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        nmod_mat_init(F, m, D, p);
        _gt_rand_matrices(M, F, kind, r, state);
        nmod_mpoly_ctx_init(ctx, r, cord, p);
        nmod_mat_multi_krylov_init(res);
        nmod_mat_multi_krylov_kernel(res, F, M, r, ord, mord, shift);

        G = _gt_vec_init(res->nlm * m, ctx);
        nmod_mat_multi_krylov_get_mpoly(G, res, ctx);

        e = flint_malloc((r + 1) * sizeof(ulong));
        e2 = flint_malloc((r + 1) * sizeof(ulong));
        v = flint_malloc((D + 1) * sizeof(ulong));
        for (j = 0; j < res->nlm; j++)
        {
            slong len = 0;

            _nmod_vec_zero(v, D);
            for (i = 0; i < m; i++)
            {
                const nmod_mpoly_struct * g = G + j * m + i;
                len += nmod_mpoly_length(g, ctx);
                for (t = 0; t < nmod_mpoly_length(g, ctx); t++)
                {
                    nmod_mpoly_get_term_exp_ui(e, g, t, ctx);
                    _gt_addmul_row(v, nmod_mpoly_get_term_coeff_ui(g, t, ctx), F, i, M, e, r);
                }
            }
            if (!_nmod_vec_is_zero(v, D))
                TEST_FUNCTION_FAIL("not a syzygy\n");

            for (k = 0; k < r; k++)
                e[k] = res->lexp[j * r + k];
            if (nmod_mpoly_get_coeff_ui_ui(G + j * m + res->lpos[j], e, ctx) != 1)
                TEST_FUNCTION_FAIL("leading coefficient\n");
            for (t = 0, nnz = 1; t < res->rank; t++)
                nnz += (nmod_mat_entry(res->R, j, t) != 0);
            if (len != nnz)
                TEST_FUNCTION_FAIL("number of terms\n");

            if (m == 1 && mord == MOD_ORD_TOP && shift == NULL && cord == ord)
            {
                nmod_mpoly_get_term_exp_ui(e2, G + j, 0, ctx);
                for (k = 0; k < r; k++)
                    if (e2[k] != e[k])
                        TEST_FUNCTION_FAIL("leading term\n");
            }
        }

        /* one variable, TOP: shifted Popov basis */
        if (r == 1 && mord == MOD_ORD_TOP)
        {
            nmod_poly_mat_t P;
            nmod_poly_t u;

            nmod_poly_mat_init(P, m, m, p);
            nmod_poly_init(u, p);
            nmod_poly_mat_krylov_kernel_basis(P, F, M, shift, NULL);
            if (res->nlm != m)
                TEST_FUNCTION_FAIL("one variable: number of elements\n");
            for (j = 0; j < m; j++)
                for (i = 0; i < m; i++)
                {
                    if (!nmod_mpoly_get_nmod_poly(u, G + j * m + i, 0, ctx)
                            || !nmod_poly_equal(u, nmod_poly_mat_entry(P, res->lpos[j], i)))
                        TEST_FUNCTION_FAIL("one variable: against the shifted Popov basis\n");
                }
            nmod_poly_mat_clear(P);
            nmod_poly_clear(u);
        }

        flint_free(e);
        flint_free(e2);
        flint_free(v);
        _gt_vec_clear(G, res->nlm * m, ctx);
        nmod_mat_multi_krylov_clear(res);
        nmod_mpoly_ctx_clear(ctx);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(F);
        flint_free(shift);
    }

    TEST_FUNCTION_END(state);
}
