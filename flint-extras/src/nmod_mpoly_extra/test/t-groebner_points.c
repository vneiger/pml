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

/* random points, columns of pts: uniform, or with coordinates in a small
   set (repeated points, shared coordinates) */
static void
_gt_rand_points(nmod_mat_t pts, flint_rand_t st)
{
    slong i, j;
    ulong g = n_randint(st, 2) ? pts->mod.n : FLINT_MIN(pts->mod.n, 2 + n_randint(st, 4));

    for (i = 0; i < pts->r; i++)
        for (j = 0; j < pts->c; j++)
            nmod_mat_entry(pts, i, j) = n_randint(st, g);
}

/* the values of the point j of pts */
static void
_gt_point(ulong * v, const nmod_mat_t pts, slong j)
{
    slong k;
    for (k = 0; k < pts->r; k++)
        v[k] = nmod_mat_entry(pts, k, j);
}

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
