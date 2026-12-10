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
#include "groebner_test_utils.h"

/*
    Change of order against FLINT's Buchberger algorithm: for random
    zero-dimensional ideals (generators of three kinds, or the annihilator
    of a vector for random commuting matrices: points, points with
    multiplicities, cyclic), 1 to 4 variables, all pairs of orders among
    LEX, DEGLEX, DEGREVLEX, small and large primes: the reduced Groebner
    basis for the order A (reference) changed to the order B is the
    reduced Groebner basis for B (reference); also from the input
    permuted and scaled.
*/
TEST_FUNCTION_START(nmod_mpoly_groebner_change_order, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), nf, na, nb, nc, i, Dmax;
        int fam = n_randint(state, 6), ret;
        ulong p = _gt_prime(state);
        ordering_t oa = _gt_ord(n_randint(state, 3)), ob = _gt_ord(n_randint(state, 3));
        nmod_mpoly_ctx_t ctxa, ctxb;
        nmod_mpoly_struct * F, * Fb, * GA, * GB, * G, * H;

        Dmax = (r <= 2) ? 24 : (r == 3) ? 18 : 12;
        nmod_mpoly_ctx_init(ctxa, r, oa, p);
        nmod_mpoly_ctx_init(ctxb, r, ob, p);

        if (fam < 3)
            F = _gt_rand_ideal(&nf, fam, Dmax, ctxa, state);
        else
            F = _gt_rand_kernel_ideal(&nf, fam - 3, 1 + n_randint(state, Dmax), ctxa, state);

        Fb = _gt_vec_init(nf, ctxb);
        for (i = 0; i < nf; i++)
            _gt_set_ctx(Fb + i, ctxb, F + i, ctxa);

        GA = _gt_ref_groebner(&na, F, nf, ctxa);
        GB = _gt_ref_groebner(&nb, Fb, nf, ctxb);

        /* the kernel gives the reduced Groebner basis of its ideal */
        if (fam >= 3 && !_gt_equal_sets(GA, na, F, nf, ctxa))
            TEST_FUNCTION_FAIL("kernel ideal: not the reduced Groebner basis "
                    "(r %wd, fam %d, ord %d, p %wu)\n", r, fam, (int) oa, p);

        ret = nmod_mpoly_groebner_change_order(&G, &nc, GA, na, ctxb, ctxa);
        if (ret != 1 || !_gt_is_monic_sorted(G, nc, ctxb) || !_gt_equal_sets(G, nc, GB, nb, ctxb))
        {
            flint_printf("r %wd fam %d p %wu orders %d -> %d, ret %d\n", r, fam, p,
                    (int) oa, (int) ob, ret);
            flint_printf("input:\n");
            for (i = 0; i < na; i++)
            {
                nmod_mpoly_print_pretty(GA + i, NULL, ctxa);
                flint_printf("\n");
            }
            flint_printf("output:\n");
            for (i = 0; i < nc; i++)
            {
                nmod_mpoly_print_pretty(G + i, NULL, ctxb);
                flint_printf("\n");
            }
            flint_printf("expected:\n");
            for (i = 0; i < nb; i++)
            {
                nmod_mpoly_print_pretty(GB + i, NULL, ctxb);
                flint_printf("\n");
            }
            TEST_FUNCTION_FAIL("change of order differs from the reference\n");
        }
        _gt_vec_clear(G, nc, ctxb);

        /* input in another order, not monic */
        H = _gt_vec_init(na, ctxa);
        for (i = 0; i < na; i++)
        {
            slong j = n_randint(state, i + 1);
            nmod_mpoly_scalar_mul_ui(H + i, GA + i, 1 + n_randint(state, p - 1), ctxa);
            nmod_mpoly_swap(H + i, H + j, ctxa);
        }
        ret = nmod_mpoly_groebner_change_order(&G, &nc, H, na, ctxb, ctxa);
        if (ret != 1 || !_gt_equal_sets(G, nc, GB, nb, ctxb))
            TEST_FUNCTION_FAIL("change of order from a permuted, scaled input\n");
        _gt_vec_clear(G, nc, ctxb);

        /* same order: the input, monic and sorted */
        ret = nmod_mpoly_groebner_change_order(&G, &nc, H, na, ctxa, ctxa);
        if (ret != 1 || !_gt_is_monic_sorted(G, nc, ctxa) || !_gt_equal_sets(G, nc, GA, na, ctxa))
            TEST_FUNCTION_FAIL("change of order to the same order\n");
        _gt_vec_clear(G, nc, ctxa);

        _gt_vec_clear(H, na, ctxa);
        _gt_vec_clear(F, nf, ctxa);
        _gt_vec_clear(Fb, nf, ctxb);
        _gt_vec_clear(GA, na, ctxa);
        _gt_vec_clear(GB, nb, ctxb);
        nmod_mpoly_ctx_clear(ctxa);
        nmod_mpoly_ctx_clear(ctxb);
    }

    TEST_FUNCTION_END(state);
}
