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
    t blocks with random staircases of at most smax exponents each (box,
    total degree, or monomial ideal of random generators), each with its
    rows in random order, in exps (room for t smax rows of r entries) and
    sizes; returns D, the sum of the sizes
*/
static slong
_gtp_rand_blocks(slong * exps, slong * sizes, slong t, slong r, slong smax,
        flint_rand_t st)
{
    slong b, o = 0, k, j, l, g, ng, deg, e[4], dims[4], gens[6 * 4];

    for (b = 0; b < t; b++)
    {
        slong * eb = exps + o * r;
        int kind = n_randint(st, 3);

        if (kind == 0)
        {
            for (k = 0; k < r; k++)
                dims[k] = 1 + n_randint(st, 3);
            while (nmod_mat_multi_krylov_staircase_box(NULL, dims, r) > smax)
                dims[n_randint(st, r)] = 1;
            sizes[b] = nmod_mat_multi_krylov_staircase_box(eb, dims, r);
        }
        else if (kind == 1)
        {
            deg = n_randint(st, 3);
            while (nmod_mat_multi_krylov_staircase_degree(NULL, deg, r) > smax)
                deg--;
            sizes[b] = nmod_mat_multi_krylov_staircase_degree(eb, deg, r);
        }
        else
        {
            /* X_k^(a_k), and up to two random monomials other than 1 */
            ng = r + n_randint(st, 3);
            for (g = 0; g < ng; g++)
            {
                for (k = 0; k < r; k++)
                    gens[g * r + k] = (g < r) ? ((k == g) ? 1 + n_randint(st, 3) : 0)
                                              : n_randint(st, 3);
                if (g >= r)
                    gens[g * r + n_randint(st, r)] += 1;
            }
            while (nmod_mat_multi_krylov_staircase_gens(NULL, gens, ng, r) > smax)
            {
                k = n_randint(st, r);
                gens[k * r + k] = 1;
            }
            sizes[b] = nmod_mat_multi_krylov_staircase_gens(eb, gens, ng, r);
        }

        for (j = sizes[b] - 1; j > 0; j--)
        {
            l = n_randint(st, j + 1);
            memcpy(e, eb + j * r, r * sizeof(slong));
            memcpy(eb + j * r, eb + l * r, r * sizeof(slong));
            memcpy(eb + l * r, e, r * sizeof(slong));
        }
        o += sizes[b];
    }

    return o;
}

/*
    1 if the element p (m polynomials) satisfies the conditions of the
    block b (rows o to o + sb - 1 of exps): the coefficients of the Y^s,
    s in S_b, in sum_i p_i(alpha_b + Y) f_{i,b}(Y) are zero, f_{i,b}(Y)
    being sum_s F[i,(b,s)] Y^s (by composition and products of
    polynomials); for a block of size one (S_b = {0}), the value
    sum_i F[i,o] p_i(alpha_b) is zero
*/
static int
_gtp_block_ok(const nmod_mpoly_struct * p, const nmod_mat_t F,
        const nmod_mat_t pts, const slong * exps, slong b, slong o, slong sb,
        const nmod_mpoly_ctx_t ctx)
{
    slong r = ctx->minfo->nvars, m = F->r, i, j, k;
    ulong v[4], s = 0;
    int ok = 1;
    slong e[4];
    nmod_mpoly_t c[4], q, a, f;
    nmod_mpoly_struct * C[4];

    if (sb == 1)
    {
        _gt_point(v, pts, b);
        for (i = 0; i < m; i++)
            s = nmod_add(s, nmod_mul(nmod_mat_entry(F, i, o),
                        nmod_mpoly_evaluate_all_ui(p + i, v, ctx), ctx->mod), ctx->mod);
        return s == 0;
    }

    for (k = 0; k < r; k++)
    {
        nmod_mpoly_init(c[k], ctx);
        nmod_mpoly_gen(c[k], k, ctx);
        nmod_mpoly_add_ui(c[k], c[k], nmod_mat_entry(pts, k, b), ctx);
        C[k] = c[k];
    }
    nmod_mpoly_init(q, ctx);
    nmod_mpoly_init(a, ctx);
    nmod_mpoly_init(f, ctx);

    for (i = 0; i < m && ok; i++)
    {
        ok = nmod_mpoly_compose_nmod_mpoly(a, p + i, C, ctx, ctx);
        nmod_mpoly_zero(f, ctx);
        for (j = 0; j < sb; j++)
        {
            _gt_exp(e, exps, o + j, r);
            for (k = 0; k < r; k++)
                v[k] = e[k];
            nmod_mpoly_set_coeff_ui_ui(f, nmod_mat_entry(F, i, o + j), v, ctx);
        }
        nmod_mpoly_mul(a, a, f, ctx);
        nmod_mpoly_add(q, q, a, ctx);
    }
    for (j = 0; j < sb && ok; j++)
    {
        _gt_exp(e, exps, o + j, r);
        for (k = 0; k < r; k++)
            v[k] = e[k];
        ok = (nmod_mpoly_get_coeff_ui_ui(q, v, ctx) == 0);
    }

    for (k = 0; k < r; k++)
        nmod_mpoly_clear(c[k], ctx);
    nmod_mpoly_clear(q, ctx);
    nmod_mpoly_clear(a, ctx);
    nmod_mpoly_clear(f, ctx);
    return ok;
}

/*
    Interpolation at points with nmod_mpoly_module_interpolant_basis, and the
    vanishing ideal with nmod_mpoly_groebner_vanishing_ideal (one iteration in
    three), for r = 1 to 4 variables, t = 0 to 40 points (repeated points,
    shared coordinates), or t = 0 to 12 blocks with multiplicities
    (staircases of boxes, total degrees, monomial ideals of random
    generators, exponents in random order), m = 0 to 3 rows of values
    (sometimes a zero or a dependent row), random module orders (base
    order; TOP without shift, with a random shift, or POT), primes of 2 to
    64 bits; the points without multiplicities are given with exps = sizes
    = NULL, or with exps zero or sizes one. The output equals the
    conversion by nmod_mat_multi_krylov_get_mpoly of the kernel of
    nmod_mat_extra (ideal_points, ideal_jordan, kernel_points or
    kernel_jordan); for an ideal, it is also the module of m = 1 and F one
    at the exponent 0 of each block. Its elements satisfy the conditions:
    the values at the points (all the blocks of size one), and for at most
    three random blocks of larger size, the coefficients of
    sum_i p_i(alpha_b + Y) f_{i,b}(Y) on S_b (composition and products of
    polynomials). It is a reduced Groebner basis of the dimension
    computed by _gt_local_dim (nmod_mat_mulmat_set_mpoly_module_groebner
    accepts it, with this number of standard monomials, those of the
    kernel; nmod_mat_mulmat_probably_commute), so that it generates the
    module. The output for another random order equals the change of
    order of the first one (nmod_mpoly_module_groebner_change_order).
*/
TEST_FUNCTION_START(nmod_mpoly_module_interpolant_basis, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), m = 1, t, D, b, o, j, k, sz;
        slong na, nb, nc, nh, nbig;
        int ideal = (iter % 3 == 0), mult = n_randint(state, 2), ret;
        ulong p = _gt_prime(state);
        ordering_t oa, ob;
        module_ordering_t ma = MOD_ORD_TOP, mb = MOD_ORD_TOP;
        slong * sha = NULL, * shb = NULL, * exps = NULL, * sizes = NULL;
        nmod_mat_t pts, F;
        nmod_mat_multi_krylov_t res;
        nmod_mat_mulmat_t Q;
        nmod_mpoly_ctx_t ctxa, ctxb;
        nmod_mpoly_struct * GA, * GB, * G, * H;

        /* blocks */
        t = (n_randint(state, 20) == 0) ? 0 : 1 + n_randint(state, mult ? 16 : 60);
        if (mult)
        {
            sizes = flint_malloc((t + 1) * sizeof(slong));
            exps = flint_malloc((8 * t * r + 1) * sizeof(slong));
            D = _gtp_rand_blocks(exps, sizes, t, r, 8, state);
        }
        else
        {
            D = t;
            j = n_randint(state, 4);
            if (j == 1 || j == 3)
                exps = flint_calloc(t * r + 1, sizeof(slong));
            if (j == 2 || j == 3)
            {
                sizes = flint_malloc((t + 1) * sizeof(slong));
                for (b = 0; b < t; b++)
                    sizes[b] = 1;
            }
        }
        nmod_mat_init(pts, r, t, p);
        _gt_rand_points(pts, state);

        /* values and orders */
        if (ideal)
        {
            oa = _gt_ord(n_randint(state, 3));
            ob = _gt_ord(n_randint(state, 3));
            nmod_mat_init(F, 1, D, p);
            for (b = 0, o = 0; b < t; b++)
            {
                sz = (sizes == NULL) ? 1 : sizes[b];
                for (j = o; j < o + sz; j++)
                {
                    slong e[4];
                    _gt_exp(e, exps, j, r);
                    for (k = 0; k < r && e[k] == 0; k++)
                        ;
                    if (k == r)
                        nmod_mat_entry(F, 0, j) = 1;
                }
                o += sz;
            }
        }
        else
        {
            m = (n_randint(state, 10) == 0) ? 0 : 1 + n_randint(state, 3);
            nmod_mat_init(F, m, D, p);
            for (k = 0; k < m; k++)
                for (j = 0; j < D; j++)
                    nmod_mat_entry(F, k, j) = n_randint(state, p);
            _gt_degenerate_rows(F, state);
            _gt_rand_module_order(&oa, &ma, &sha, r, m, 1 + n_randint(state, 5), state);
            _gt_rand_module_order(&ob, &mb, &shb, r, m, 1 + n_randint(state, 5), state);
        }
        nmod_mpoly_ctx_init(ctxa, r, oa, p);
        nmod_mpoly_ctx_init(ctxb, r, ob, p);

        if (ideal)
            nmod_mpoly_groebner_vanishing_ideal(&GA, &na, pts, exps, sizes, ctxa);
        else
            nmod_mpoly_module_interpolant_basis(&GA, &na, F, pts, exps, sizes, ma, sha, ctxa);

        /* the kernel of nmod_mat_extra, converted */
        nmod_mat_multi_krylov_init(res);
        if (ideal && exps == NULL && sizes == NULL)
            nmod_mat_multi_krylov_ideal_points(res, pts, oa);
        else if (ideal)
            nmod_mat_multi_krylov_ideal_jordan(res, pts, exps, sizes, oa);
        else if (exps == NULL && sizes == NULL)
            nmod_mat_multi_krylov_kernel_points(res, F, pts, oa, ma, sha);
        else
            nmod_mat_multi_krylov_kernel_jordan(res, F, pts, exps, sizes, oa, ma, sha);
        H = _gt_module_get(&nh, res, ctxa);
        if (na != nh || !_gt_module_equal(GA, H, na, m, ctxa))
            TEST_FUNCTION_FAIL("ideal %d, mult %d, r %wd, m %wd, t %wd, D %wd, p %wu: "
                    "differs from the kernel of nmod_mat_extra\n", ideal, mult, r, m, t, D, p);
        _gt_vec_clear(H, nh * m, ctxa);

        if (ideal)
        {
            nmod_mpoly_module_interpolant_basis(&G, &nc, F, pts, exps, sizes,
                    MOD_ORD_TOP, NULL, ctxa);
            if (nc != na || !_gt_module_equal(G, GA, na, 1, ctxa))
                TEST_FUNCTION_FAIL("ideal: differs from the module for m = 1\n");
            _gt_vec_clear(G, nc, ctxa);
        }

        /* the conditions: all the blocks of size one, at most three others */
        for (b = 0, o = 0, nbig = 0; b < t; b++)
        {
            sz = (sizes == NULL) ? 1 : sizes[b];
            if (sz == 1 || (nbig < 3 && n_randint(state, 3) == 0))
            {
                nbig += (sz > 1);
                for (j = 0; j < na; j++)
                    if (!_gtp_block_ok(GA + j * m, F, pts, exps, b, o, sz, ctxa))
                        TEST_FUNCTION_FAIL("ideal %d, mult %d, r %wd, m %wd, p %wu: "
                                "element %wd does not satisfy the conditions of block %wd\n",
                                ideal, mult, r, m, p, j, b);
            }
            o += sz;
        }

        /* a reduced Groebner basis of the module, with the staircase of
           the kernel */
        if (m > 0)
        {
            nmod_mat_mulmat_init(Q);
            ret = nmod_mat_mulmat_set_mpoly_module_groebner(Q, GA, na, m, ma, sha, ctxa);
            if (ret != 1 || Q->D != _gt_local_dim(F, pts, exps, sizes)
                    || Q->D != res->rank
                    || memcmp(Q->exp, res->bexp, Q->D * r * sizeof(slong))
                    || memcmp(Q->pos, res->bpos, Q->D * sizeof(slong))
                    || !nmod_mat_mulmat_probably_commute(Q, state))
                TEST_FUNCTION_FAIL("ideal %d, mult %d, r %wd, m %wd, t %wd, p %wu: "
                        "not a reduced Groebner basis of the expected dimension "
                        "(%d, D %wd, expected %wd)\n", ideal, mult, r, m, t, p,
                        ret, Q->D, _gt_local_dim(F, pts, exps, sizes));
            nmod_mat_mulmat_clear(Q);
        }

        /* another order, and the change of order */
        if (ideal)
            nmod_mpoly_groebner_vanishing_ideal(&GB, &nb, pts, exps, sizes, ctxb);
        else
            nmod_mpoly_module_interpolant_basis(&GB, &nb, F, pts, exps, sizes, mb, shb, ctxb);
        if (m > 0)
        {
            ret = nmod_mpoly_module_groebner_change_order(&G, &nc, GA, na, m,
                    mb, shb, ma, sha, ctxb, ctxa);
            if (ret != 1 || nc != nb || !_gt_module_equal(G, GB, nb, m, ctxb))
                TEST_FUNCTION_FAIL("ideal %d, mult %d, r %wd, m %wd, p %wu, orders "
                        "%d -> %d: change of order differs (%d)\n", ideal, mult,
                        r, m, p, (int) oa, (int) ob, ret);
            _gt_vec_clear(G, nc * m, ctxb);
        }
        else if (na != 0 || nb != 0)
            TEST_FUNCTION_FAIL("m = 0: nonempty basis\n");

        _gt_vec_clear(GA, na * m, ctxa);
        _gt_vec_clear(GB, nb * m, ctxb);
        nmod_mpoly_ctx_clear(ctxa);
        nmod_mpoly_ctx_clear(ctxb);
        nmod_mat_multi_krylov_clear(res);
        nmod_mat_clear(pts);
        nmod_mat_clear(F);
        flint_free(exps);
        flint_free(sizes);
        flint_free(sha);
        flint_free(shb);
    }

    TEST_FUNCTION_END(state);
}
