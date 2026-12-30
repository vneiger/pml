/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/*
    Exceptions of the functions of nmod_mpoly_extra.h: invalid calls for
    each condition which the documentation says is checked, as in the test
    t-krylov_exceptions.c of nmod_mat_extra for the functions on matrices.
*/

#include <flint/test_helpers.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_mpoly.h>
#include "nmod_mpoly_extra.h"
#include "nmod_mat_extra/test/exception_test_utils.h"

TEST_FUNCTION_START(nmod_mpoly_exceptions, state)
{
    const ulong p = 97;
    nmod_mpoly_ctx_t ctx, ctx3, ctxq;    /* two variables; three; another modulus */
    nmod_mpoly_struct G[2], * W = NULL;
    nmod_mat_t F, Fq, pts, ptsq;
    nmod_mat_struct M[2];
    nmod_mat_multi_krylov_t res;
    nmod_mat_mulmat_t Q;
    slong len = 0;
    slong s11[2] = {1, 1}, s22[2] = {2, 2}, s20[2] = {2, 0};
    slong neg[2] = {1, -1}, zero[4] = {0, 0, 0, 0};

    flint_set_throw(_mkt_throw);

    nmod_mpoly_ctx_init(ctx, 2, ORD_LEX, p);
    nmod_mpoly_ctx_init(ctx3, 3, ORD_LEX, p);
    nmod_mpoly_ctx_init(ctxq, 2, ORD_LEX, 101);
    nmod_mat_init(F, 2, 2, p);
    nmod_mat_one(F);
    nmod_mat_init(Fq, 2, 2, 101);
    nmod_mat_init(pts, 2, 2, p);
    nmod_mat_init(ptsq, 2, 2, 101);
    for (slong k = 0; k < 2; k++)
    {
        nmod_mat_init(M + k, 2, 2, p);
        nmod_mpoly_init(G + k, ctx);
    }
    nmod_mat_multi_krylov_init(res);
    nmod_mat_mulmat_init(Q);

    /* the reduced Groebner basis X_1, X_0 of an ideal */
    nmod_mpoly_gen(G + 0, 1, ctx);
    nmod_mpoly_gen(G + 1, 0, ctx);

    /* nmod_mat_multi_krylov_get_mpoly: number of variables, relations not
       computed, modulus (G is not written) */
    nmod_mat_multi_krylov_kernel(res, F, M, 2, ORD_LEX, MOD_ORD_TOP, NULL);
    _MKT_CHECK_THROWS(nmod_mat_multi_krylov_get_mpoly(G, res, ctx3), "variables");
    _MKT_CHECK_THROWS(nmod_mat_multi_krylov_get_mpoly(G, res, ctxq), "modulus");
    nmod_mat_multi_krylov_basis(res, F, M, 2, ORD_LEX, MOD_ORD_TOP, NULL);
    _MKT_CHECK_THROWS(nmod_mat_multi_krylov_get_mpoly(G, res, ctx),
            "must have the relations");

    /* multiplication matrices */
    _MKT_CHECK_THROWS(nmod_mat_mulmat_set_mpoly_module_groebner(Q, G, 2, 0, MOD_ORD_TOP,
            NULL, ctx), "m must be positive");
    _MKT_CHECK_THROWS(nmod_mat_mulmat_set_mpoly_module_groebner(Q, G, 2, 1, MOD_ORD_TOP,
            neg, ctx), "negative shift");
    _MKT_CHECK_THROWS(nmod_mat_mulmat_set_mpoly_module_groebner(Q, G, 2, 1, MOD_ORD_POT,
            zero, ctx), "no shift");
    _MKT_CHECK_THROWS(nmod_mat_mulmat_set_mpoly_module_groebner(Q, G, 2, 1,
            (module_ordering_t) 9, NULL, ctx), "mord");

    /* change of order: also the contexts, and the target order */
    _MKT_CHECK_THROWS(nmod_mpoly_groebner_change_order(&W, &len, G, 2, ctx3, ctx),
            "contexts");
    _MKT_CHECK_THROWS(nmod_mpoly_groebner_change_order(&W, &len, G, 2, ctxq, ctx),
            "contexts");
    _MKT_CHECK_THROWS(nmod_mpoly_module_groebner_change_order(&W, &len, G, 2, 0,
            MOD_ORD_TOP, NULL, MOD_ORD_TOP, NULL, ctx, ctx), "m must be positive");
    _MKT_CHECK_THROWS(nmod_mpoly_module_groebner_change_order(&W, &len, G, 2, 1,
            MOD_ORD_TOP, neg, MOD_ORD_TOP, NULL, ctx, ctx), "negative shift");
    _MKT_CHECK_THROWS(nmod_mpoly_module_groebner_change_order(&W, &len, G, 2, 1,
            MOD_ORD_POT, zero, MOD_ORD_TOP, NULL, ctx, ctx), "no shift");
    _MKT_CHECK_THROWS(nmod_mpoly_module_groebner_change_order(&W, &len, G, 2, 1,
            MOD_ORD_TOP, NULL, MOD_ORD_TOP, neg, ctx, ctx), "negative shift");
    _MKT_CHECK_THROWS(nmod_mpoly_module_groebner_change_order(&W, &len, G, 2, 1,
            MOD_ORD_TOP, NULL, MOD_ORD_POT, zero, ctx, ctx), "no shift");

    /* interpolation: dimensions and moduli, then the checks of
       nmod_mat_multi_krylov_kernel_jordan and _ideal_jordan */
    _MKT_CHECK_THROWS(nmod_mpoly_module_interpolant_basis(&W, &len, F, pts, NULL, NULL,
            MOD_ORD_TOP, NULL, ctx3), "one row per variable");
    _MKT_CHECK_THROWS(nmod_mpoly_module_interpolant_basis(&W, &len, Fq, ptsq, NULL, NULL,
            MOD_ORD_TOP, NULL, ctx), "same modulus");
    _MKT_CHECK_THROWS(nmod_mpoly_module_interpolant_basis(&W, &len, Fq, pts, NULL, NULL,
            MOD_ORD_TOP, NULL, ctx), "same modulus");
    _MKT_CHECK_THROWS(nmod_mpoly_module_interpolant_basis(&W, &len, F, ptsq, NULL, NULL,
            MOD_ORD_TOP, NULL, ctx), "same modulus");
    _MKT_CHECK_THROWS(nmod_mpoly_module_interpolant_basis(&W, &len, F, pts, zero, s22,
            MOD_ORD_TOP, NULL, ctx), "one column per functional");
    _MKT_CHECK_THROWS(nmod_mpoly_module_interpolant_basis(&W, &len, F, pts, zero, s20,
            MOD_ORD_TOP, NULL, ctx), "must be positive");
    _MKT_CHECK_THROWS(nmod_mpoly_module_interpolant_basis(&W, &len, F, pts, zero, s11,
            MOD_ORD_POT, zero, ctx), "no shift");
    _MKT_CHECK_THROWS(nmod_mpoly_groebner_vanishing_ideal(&W, &len, pts, NULL, NULL, ctx3),
            "one row per variable");
    _MKT_CHECK_THROWS(nmod_mpoly_groebner_vanishing_ideal(&W, &len, ptsq, NULL, NULL, ctx),
            "same modulus");
    _MKT_CHECK_THROWS(nmod_mpoly_groebner_vanishing_ideal(&W, &len, pts, zero, s20, ctx),
            "must be positive");

    /* approximation */
    _MKT_CHECK_THROWS(nmod_mpoly_module_approximant_basis_box(&W, &len, G, -1, s22,
            MOD_ORD_TOP, NULL, ctx), "m must be nonnegative");
    _MKT_CHECK_THROWS(nmod_mpoly_module_approximant_basis_box(&W, &len, G, 1, s22,
            MOD_ORD_TOP, neg, ctx), "negative shift");
    _MKT_CHECK_THROWS(nmod_mpoly_module_approximant_basis_degree(&W, &len, G, -1, 2,
            MOD_ORD_TOP, NULL, ctx), "m must be nonnegative");
    _MKT_CHECK_THROWS(nmod_mpoly_module_approximant_basis_degree(&W, &len, G, 2, 2,
            MOD_ORD_POT, zero, ctx), "no shift");
    _MKT_CHECK_THROWS(nmod_mpoly_module_approximant_basis_gens(&W, &len, G, -1, s22, 1,
            MOD_ORD_TOP, NULL, ctx), "m must be nonnegative");
    _MKT_CHECK_THROWS(nmod_mpoly_module_approximant_basis_gens(&W, &len, G, 2, neg, 1,
            MOD_ORD_TOP, NULL, ctx), "negative exponent");
    _MKT_CHECK_THROWS(nmod_mpoly_module_approximant_basis_gens(&W, &len, G, 2, s22, -1,
            MOD_ORD_TOP, NULL, ctx), "ngens must be nonnegative");

    if (W != NULL || len != 0)
        TEST_FUNCTION_FAIL("output modified\n");

    /* exponents which do not fit in an slong: an exception for a leading
       monomial; -1 (the input is not reduced) for another monomial, with the
       elements X_1 and X_0 + X_1^(2^(FLINT_BITS - 1)) */
    {
        ulong e[2] = {0, UWORD(1) << (FLINT_BITS - 1)};

        nmod_mpoly_set_coeff_ui_ui(G + 1, 1, e, ctx);
        if (nmod_mat_mulmat_set_mpoly_groebner(Q, G, 2, ctx) != -1)
            TEST_FUNCTION_FAIL("large exponent which is not leading\n");
        if (nmod_mpoly_groebner_change_order(&W, &len, G, 2, ctx, ctx) != -1)
            TEST_FUNCTION_FAIL("large exponent which is not leading, change of order\n");

        nmod_mpoly_zero(G + 0, ctx);
        nmod_mpoly_set_coeff_ui_ui(G + 0, 1, e, ctx);
        _MKT_CHECK_THROWS_LEAKS(nmod_mat_mulmat_set_mpoly_groebner(Q, G, 2, ctx),
                "must fit in an slong");
        _MKT_CHECK_THROWS_LEAKS(nmod_mpoly_groebner_change_order(&W, &len, G, 2, ctx, ctx),
                "must fit in an slong");
    }

    nmod_mat_clear(F);
    nmod_mat_clear(Fq);
    nmod_mat_clear(pts);
    nmod_mat_clear(ptsq);
    for (slong k = 0; k < 2; k++)
    {
        nmod_mat_clear(M + k);
        nmod_mpoly_clear(G + k, ctx);
    }
    nmod_mat_multi_krylov_clear(res);
    nmod_mat_mulmat_clear(Q);
    nmod_mpoly_ctx_clear(ctx);
    nmod_mpoly_ctx_clear(ctx3);
    nmod_mpoly_ctx_clear(ctxq);

    TEST_FUNCTION_END(state);
}
