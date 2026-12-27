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
    The structured front ends of nmod_mat_extra, the polynomial layer and
    the change of order together, for random points (r = 1 to 4, D up to
    60, and up to a few hundred at one iteration in ten): the vanishing
    ideal for the order A (nmod_mat_multi_krylov_ideal_points, then
    get_mpoly) changed to the order B (nmod_mpoly_groebner_change_order)
    equals the vanishing ideal computed directly for B, and vanishes at
    the points; the same with multiplicities
    (nmod_mat_multi_krylov_ideal_jordan, block staircases of boxes and
    total degrees; the output vanishes at the points); and for submodules
    of K[X]^m, m = 2 or 3: the syzygies of random values F at the points
    (nmod_mat_multi_krylov_kernel_points) for a module order A changed to
    a module order B (nmod_mpoly_module_groebner_change_order) equal those
    computed directly for B, and satisfy sum_i F[i,j] p_i(alpha_j) = 0.
*/
TEST_FUNCTION_START(nmod_mpoly_groebner_points, state)
{
    slong iter;

    for (iter = 0; iter < 150 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), m = 1, D, t, j, i, k, na, nb, nc;
        int kind = iter % 3, ret;
        ulong p = _gt_prime(state), v[4];
        ordering_t oa, ob;
        module_ordering_t ma = MOD_ORD_TOP, mb = MOD_ORD_TOP;
        slong * sa = NULL, * sb = NULL, * exps = NULL, * sizes = NULL;
        nmod_mat_t pts, F;
        nmod_mat_multi_krylov_t res;
        nmod_mpoly_ctx_t ctxa, ctxb;
        nmod_mpoly_struct * GA, * GB, * G;

        D = 1 + n_randint(state, 60);
        if (iter % 10 == 9)
            D = 100 + n_randint(state, (r == 1) ? 300 : 200);
        oa = _gt_ord(n_randint(state, 3));
        ob = _gt_ord(n_randint(state, 3));
        nmod_mat_multi_krylov_init(res);
        nmod_mat_init(F, 0, 0, p);

        if (kind == 1)
        {
            /* t blocks with the staircases of boxes (product of the
               sides at most 6) or of total degrees (at most 2) */
            slong dims[4], o = 0;

            t = 1 + n_randint(state, FLINT_MAX(1, D / 3));
            sizes = flint_malloc(t * sizeof(slong));
            exps = flint_malloc(t * 10 * r * sizeof(slong));
            for (j = 0; j < t; j++)
            {
                if (n_randint(state, 2))
                {
                    for (k = 0; k < r; k++)
                        dims[k] = 1;
                    for (k = 0; k < 3; k++)
                    {
                        i = n_randint(state, r);
                        dims[i] += (dims[i] < 3);
                    }
                    while (nmod_mat_multi_krylov_staircase_box(NULL, dims, r) > 6)
                        dims[n_randint(state, r)] = 1;
                    sizes[j] = nmod_mat_multi_krylov_staircase_box(exps + o * r, dims, r);
                }
                else
                    sizes[j] = nmod_mat_multi_krylov_staircase_degree(exps + o * r,
                            n_randint(state, (r <= 2) ? 3 : 2), r);
                o += sizes[j];
            }
            D = o;
        }
        else
            t = D;

        nmod_mat_init(pts, r, t, p);
        _gt_rand_points(pts, state);

        if (kind == 2)
        {
            m = 2 + n_randint(state, 2);
            nmod_mat_clear(F);
            nmod_mat_init(F, m, D, p);
            for (i = 0; i < m; i++)
                for (j = 0; j < D; j++)
                    nmod_mat_entry(F, i, j) = (i == 0 && n_randint(state, 2)) ? 1 : n_randint(state, p);
            _gt_rand_module_order(&oa, &ma, &sa, r, m, 1 + n_randint(state, 5), state);
            _gt_rand_module_order(&ob, &mb, &sb, r, m, 1 + n_randint(state, 5), state);
        }

        nmod_mpoly_ctx_init(ctxa, r, oa, p);
        nmod_mpoly_ctx_init(ctxb, r, ob, p);

        if (kind == 0)
            nmod_mat_multi_krylov_ideal_points(res, pts, oa);
        else if (kind == 1)
            nmod_mat_multi_krylov_ideal_jordan(res, pts, exps, sizes, oa);
        else
            nmod_mat_multi_krylov_kernel_points(res, F, pts, oa, ma, sa);
        GA = _gt_module_get(&na, res, ctxa);

        if (kind == 0)
            nmod_mat_multi_krylov_ideal_points(res, pts, ob);
        else if (kind == 1)
            nmod_mat_multi_krylov_ideal_jordan(res, pts, exps, sizes, ob);
        else
            nmod_mat_multi_krylov_kernel_points(res, F, pts, ob, mb, sb);
        GB = _gt_module_get(&nb, res, ctxb);

        if (kind < 2)
            ret = nmod_mpoly_groebner_change_order(&G, &nc, GA, na, ctxb, ctxa);
        else
            ret = nmod_mpoly_module_groebner_change_order(&G, &nc, GA, na, m,
                    mb, sb, ma, sa, ctxb, ctxa);
        if (ret != 1 || nc != nb || !_gt_module_equal(G, GB, nb, m, ctxb))
            TEST_FUNCTION_FAIL("kind %d, r %wd, m %wd, D %wd, p %wu, orders %d -> %d: "
                    "change of order differs from the direct computation (%d)\n",
                    kind, r, m, D, p, (int) oa, (int) ob, ret);

        /* vanishing at (some of) the points */
        for (i = 0; i < 20 && t > 0; i++)
        {
            j = n_randint(state, t);
            _gt_point(v, pts, j);
            for (k = 0; k < nc; k++)
            {
                ulong s = 0;
                slong l;

                for (l = 0; l < m; l++)
                    s = nmod_add(s, nmod_mul((kind < 2) ? 1 : nmod_mat_entry(F, l, j),
                                nmod_mpoly_evaluate_all_ui(G + k * m + l, v, ctxb),
                                ctxb->mod), ctxb->mod);
                if (s != 0)
                    TEST_FUNCTION_FAIL("kind %d: element %wd does not vanish at point %wd\n",
                            kind, k, j);
            }
        }

        _gt_vec_clear(G, nc * m, ctxb);
        _gt_vec_clear(GA, na * m, ctxa);
        _gt_vec_clear(GB, nb * m, ctxb);
        nmod_mpoly_ctx_clear(ctxa);
        nmod_mpoly_ctx_clear(ctxb);
        nmod_mat_multi_krylov_clear(res);
        nmod_mat_clear(pts);
        nmod_mat_clear(F);
        flint_free(exps);
        flint_free(sizes);
        flint_free(sa);
        flint_free(sb);
    }

    TEST_FUNCTION_END(state);
}

/*
    Many variables (r = FLINT_BITS - 1, FLINT_BITS, FLINT_BITS + 1, or 100
    to 130), D <= 12 random points, half of the time with the coordinates
    of the variables X_k not in a random set of at most 3 variables
    constant, equal to c_k: the vanishing ideal for the order B
    (nmod_mpoly_groebner_vanishing_ideal) is monic and sorted, vanishes at
    the points, its leading monomials have as many standard monomials as
    there are distinct points (so that it is the reduced Groebner basis,
    nmod_mat_mulmat_set_mpoly_groebner also checking that the other
    monomials are standard), it contains the X_k - c_k, and it is the
    change of order of the vanishing ideal for the order A.
*/
TEST_FUNCTION_START(nmod_mpoly_groebner_points_many_variables, state)
{
    slong iter;

    for (iter = 0; iter < 20 * flint_test_multiplier(); iter++)
    {
        slong r, D, j, i, k, na, nb, nc, nd;
        int redundant = n_randint(state, 2), ret;
        ulong p = _gt_prime(state);
        ulong * v, * e;
        char * act;
        ordering_t oa = _gt_ord(n_randint(state, 3)), ob = _gt_ord(n_randint(state, 3));
        nmod_mat_t pts;
        nmod_mpoly_ctx_t ctxa, ctxb;
        nmod_mpoly_struct * GA, * GB, * G;
        nmod_mpoly_t g;
        nmod_mat_mulmat_t Q;

        switch (n_randint(state, 4))
        {
            case 0: r = FLINT_BITS - 1; break;
            case 1: r = FLINT_BITS; break;
            case 2: r = FLINT_BITS + 1; break;
            default: r = 100 + n_randint(state, 31);
        }
        D = 1 + n_randint(state, 12);
        nmod_mat_init(pts, r, D, p);
        _gt_rand_points(pts, state);
        act = flint_calloc(r, 1);
        if (redundant)
        {
            for (i = n_randint(state, 4); i > 0; i--)
                act[n_randint(state, r)] = 1;
            act[r - 1] |= n_randint(state, 2);
            for (k = 0; k < r; k++)
                if (!act[k])
                    for (j = 1; j < D; j++)
                        nmod_mat_entry(pts, k, j) = nmod_mat_entry(pts, k, 0);
        }

        /* number of distinct points */
        for (j = 0, nd = 0; j < D; j++)
        {
            for (i = 0; i < j; i++)
            {
                for (k = 0; k < r && nmod_mat_entry(pts, k, i) == nmod_mat_entry(pts, k, j); k++)
                    ;
                if (k == r)
                    break;
            }
            nd += (i == j);
        }

        nmod_mpoly_ctx_init(ctxa, r, oa, p);
        nmod_mpoly_ctx_init(ctxb, r, ob, p);
        nmod_mpoly_groebner_vanishing_ideal(&GA, &na, pts, NULL, NULL, ctxa);
        nmod_mpoly_groebner_vanishing_ideal(&GB, &nb, pts, NULL, NULL, ctxb);

        nmod_mat_mulmat_init(Q);
        if (!_gt_is_monic_sorted(GB, nb, ctxb)
                || nmod_mat_mulmat_set_mpoly_groebner(Q, GB, nb, ctxb) != 1 || Q->D != nd)
            TEST_FUNCTION_FAIL("r %wd, D %wd, p %wu, order %d: not a reduced Groebner "
                    "basis with %wd standard monomials\n", r, D, p, (int) ob, nd);
        nmod_mat_mulmat_clear(Q);

        v = flint_malloc(r * sizeof(ulong));
        for (j = 0; j < D; j++)
        {
            _gt_point(v, pts, j);
            for (i = 0; i < nb; i++)
                if (nmod_mpoly_evaluate_all_ui(GB + i, v, ctxb) != 0)
                    TEST_FUNCTION_FAIL("r %wd: element %wd does not vanish at point %wd\n",
                            r, i, j);
        }
        flint_free(v);

        e = flint_calloc(r, sizeof(ulong));
        nmod_mpoly_init(g, ctxb);
        for (k = 0; k < r && redundant; k++)
        {
            if (act[k])
                continue;
            e[k] = 1;
            nmod_mpoly_set_coeff_ui_ui(g, 1, e, ctxb);
            e[k] = 0;
            nmod_mpoly_sub_ui(g, g, nmod_mat_entry(pts, k, 0), ctxb);
            for (i = 0; i < nb && !nmod_mpoly_equal(g, GB + i, ctxb); i++)
                ;
            if (i == nb)
                TEST_FUNCTION_FAIL("r %wd: X_%wd - c not in the Groebner basis\n", r, k);
            nmod_mpoly_zero(g, ctxb);
        }
        nmod_mpoly_clear(g, ctxb);
        flint_free(e);

        ret = nmod_mpoly_groebner_change_order(&G, &nc, GA, na, ctxb, ctxa);
        if (ret != 1 || nc != nb || !_gt_module_equal(G, GB, nb, 1, ctxb))
            TEST_FUNCTION_FAIL("r %wd, D %wd, p %wu, orders %d -> %d: change of order "
                    "differs from the direct computation (%d)\n", r, D, p, (int) oa,
                    (int) ob, ret);

        _gt_vec_clear(G, nc, ctxb);
        _gt_vec_clear(GA, na, ctxa);
        _gt_vec_clear(GB, nb, ctxb);
        nmod_mpoly_ctx_clear(ctxa);
        nmod_mpoly_ctx_clear(ctxb);
        nmod_mat_clear(pts);
        flint_free(act);
    }

    TEST_FUNCTION_END(state);
}
