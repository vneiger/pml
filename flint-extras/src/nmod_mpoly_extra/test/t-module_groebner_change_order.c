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
#include "nmod_poly_mat_forms.h"
#include "groebner_test_utils.h"
#include "nmod_mpoly_extra/impl.h"

/* F: sometimes a zero row (eps_i in the module), or a row combination
   of two others */
static void
_gt_degenerate_rows(nmod_mat_t F, flint_rand_t st)
{
    slong m = F->r, D = F->c, j, i;

    if (m > 0 && n_randint(st, 4) == 0)
    {
        i = n_randint(st, m);
        for (j = 0; j < D; j++)
            nmod_mat_entry(F, i, j) = 0;
    }
    if (m > 2 && n_randint(st, 4) == 0)
    {
        ulong c1 = n_randint(st, F->mod.n), c2 = n_randint(st, F->mod.n);
        for (j = 0; j < D; j++)
            nmod_mat_entry(F, m - 1, j) = nmod_add(
                nmod_mul(c1, nmod_mat_entry(F, 0, j), F->mod),
                nmod_mul(c2, nmod_mat_entry(F, 1, j), F->mod), F->mod);
    }
}

/* H: the n elements of G (n * m polynomials) in random order, each
   multiplied by a random nonzero constant */
static nmod_mpoly_struct *
_gt_module_shuffle(const nmod_mpoly_struct * G, slong n, slong m,
        const nmod_mpoly_ctx_t ctx, flint_rand_t st)
{
    slong j, i, l;
    nmod_mpoly_struct * H = _gt_vec_init(n * m, ctx);

    for (j = 0; j < n; j++)
    {
        ulong c = 1 + n_randint(st, ctx->mod.n - 1);
        for (i = 0; i < m; i++)
            nmod_mpoly_scalar_mul_ui(H + j * m + i, G + j * m + i, c, ctx);
        l = n_randint(st, j + 1);
        for (i = 0; i < m; i++)
            nmod_mpoly_swap(H + j * m + i, H + l * m + i, ctx);
    }
    return H;
}

/*
    Submodules of K[X]^m of finite codimension, given as syzygy modules
    of random commuting matrices (points, points with multiplicities,
    cyclic) and F (m = 1 to 3 rows, sometimes a zero row or a dependent
    row): the reduced Groebner bases for two random module orders (base
    order; TOP without shift, TOP with shift, or POT) are computed by
    nmod_mat_multi_krylov_kernel; the change of order from the first one
    equals the second one, also from the input permuted and scaled, and
    the round trip gives the first one; the multiplication matrices of the
    first basis are those given by nmod_mat_multi_krylov_kernel_border.
*/
TEST_FUNCTION_START(nmod_mpoly_module_groebner_change_order, state)
{
    slong iter;

    for (iter = 0; iter < 600 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 3), m = 1 + n_randint(state, 3), D, k;
        slong na, nb, nc, nd;
        int kind = n_randint(state, 3), ret;
        ulong p = _gt_prime(state);
        ordering_t oa, ob;
        module_ordering_t ma, mb;
        slong * sa, * sb;
        nmod_mat_struct M[3];
        nmod_mat_t F;
        nmod_mat_multi_krylov_t res;
        nmod_mat_mulmat_t Q, Q2;
        nmod_mpoly_ctx_t ctxa, ctxb;
        nmod_mpoly_struct * GA, * GB, * G, * H;

        D = n_randint(state, (r == 1) ? 24 : (r == 2) ? 16 : 10);
        _gt_rand_module_order(&oa, &ma, &sa, r, m, 1 + n_randint(state, 6), state);
        _gt_rand_module_order(&ob, &mb, &sb, r, m, 1 + n_randint(state, 6), state);
        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        nmod_mat_init(F, m, D, p);
        if (D > 0)
            _gt_rand_matrices(M, F, kind, r, state);
        _gt_degenerate_rows(F, state);
        nmod_mpoly_ctx_init(ctxa, r, oa, p);
        nmod_mpoly_ctx_init(ctxb, r, ob, p);
        nmod_mat_multi_krylov_init(res);
        nmod_mat_mulmat_init(Q);
        nmod_mat_mulmat_init(Q2);

        nmod_mat_multi_krylov_kernel_border(res, Q2, F, M, r, oa, ma, sa);
        GA = _gt_module_get(&na, res, ctxa);
        nmod_mat_multi_krylov_kernel(res, F, M, r, ob, mb, sb);
        GB = _gt_module_get(&nb, res, ctxb);

        /* multiplication matrices from the polynomials (leading terms
           found by the function) */
        ret = nmod_mat_mulmat_set_mpoly_module_groebner(Q, GA, na, m, ma, sa, ctxa);
        if (ret != 1 || !nmod_mat_mulmat_equal(Q, Q2))
            TEST_FUNCTION_FAIL("set_mpoly_module_groebner (%d): not the matrices of "
                    "the kernel (r %wd m %wd D %wd kind %d ord %d mord %d p %wu)\n",
                    ret, r, m, D, kind, (int) oa, (int) ma, p);

        ret = nmod_mpoly_module_groebner_change_order(&G, &nc, GA, na, m, mb, sb,
                ma, sa, ctxb, ctxa);
        if (ret != 1 || nc != nb || !_gt_module_equal(G, GB, nb, m, ctxb))
            TEST_FUNCTION_FAIL("change of order differs from the kernel: r %wd m %wd "
                    "D %wd kind %d orders (%d, %d, %s) -> (%d, %d, %s) p %wu ret %d\n",
                    r, m, D, kind, (int) oa, (int) ma, sa ? "shift" : "-",
                    (int) ob, (int) mb, sb ? "shift" : "-", p, ret);

        /* round trip */
        ret = nmod_mpoly_module_groebner_change_order(&H, &nd, G, nc, m, ma, sa,
                mb, sb, ctxa, ctxb);
        if (ret != 1 || nd != na || !_gt_module_equal(H, GA, na, m, ctxa))
            TEST_FUNCTION_FAIL("round trip\n");
        _gt_vec_clear(H, nd * m, ctxa);
        _gt_vec_clear(G, nc * m, ctxb);

        /* input permuted and scaled */
        H = _gt_module_shuffle(GA, na, m, ctxa, state);
        ret = nmod_mpoly_module_groebner_change_order(&G, &nc, H, na, m, mb, sb,
                ma, sa, ctxb, ctxa);
        if (ret != 1 || nc != nb || !_gt_module_equal(G, GB, nb, m, ctxb))
            TEST_FUNCTION_FAIL("change of order from a permuted, scaled input\n");
        _gt_vec_clear(G, nc * m, ctxb);
        _gt_vec_clear(H, na * m, ctxa);

        _gt_vec_clear(GA, na * m, ctxa);
        _gt_vec_clear(GB, nb * m, ctxb);
        nmod_mat_mulmat_clear(Q);
        nmod_mat_mulmat_clear(Q2);
        nmod_mat_multi_krylov_clear(res);
        nmod_mpoly_ctx_clear(ctxa);
        nmod_mpoly_ctx_clear(ctxb);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(F);
        flint_free(sa);
        flint_free(sb);
    }

    TEST_FUNCTION_END(state);
}

/* ------------------------------------------------------------------ */
/* one variable: Popov and Hermite forms                              */
/* ------------------------------------------------------------------ */

/* the row rows[i] of P as element i of G (one variable) */
static void
_gt_from_poly_mat(nmod_mpoly_struct * G, const nmod_poly_mat_t P,
        const slong * rows, const nmod_mpoly_ctx_t ctx)
{
    slong m = P->c, i, j;

    for (i = 0; i < P->r; i++)
        for (j = 0; j < m; j++)
            nmod_mpoly_set_nmod_poly(G + i * m + j,
                    nmod_poly_mat_entry(P, rows[i], j), 0, ctx);
}

/* P set to the shift-Popov form (ROW_LOWER) of A, rows sorted by pivot
   index; returns the rank of A */
static slong
_gt_popov(nmod_poly_mat_t P, const nmod_poly_mat_t A, const slong * shift)
{
    slong rk, * piv = flint_malloc((A->r + 1) * sizeof(slong));

    nmod_poly_mat_set(P, A);
    rk = nmod_poly_mat_weak_popov_iter(P, shift, NULL, piv, NULL, ROW_LOWER);
    if (rk == A->r)
        nmod_poly_mat_popov_from_weak_popov(P, shift, NULL, piv, ROW_LOWER);
    flint_free(piv);
    return rk;
}

/* rows of the shift-Popov form P (pivots on the diagonal) sorted by
   increasing leading monomial for TOP: (deg P[i,i] + shift[i], i) */
static void
_gt_popov_order(slong * rows, const nmod_poly_mat_t P, const slong * shift)
{
    slong m = P->r, i, j, t;

    for (i = 0; i < m; i++)
        rows[i] = i;
    for (i = 1; i < m; i++)
        for (j = i; j > 0; j--)
        {
            slong a = rows[j - 1], b = rows[j];
            slong da = nmod_poly_degree(nmod_poly_mat_entry(P, a, a)) + (shift ? shift[a] : 0);
            slong db = nmod_poly_degree(nmod_poly_mat_entry(P, b, b)) + (shift ? shift[b] : 0);
            if (da < db || (da == db && a < b))
                break;
            t = rows[j - 1];
            rows[j - 1] = rows[j];
            rows[j] = t;
        }
}

/*
    One variable: a submodule of K[x]^m of finite codimension is the row
    space of a nonsingular m x m matrix A; its reduced Groebner basis for
    TOP with shift s is the s-Popov form of A (ROW_LOWER), for POT the
    Hermite form (ROW_LOWER, computed as the Popov form for the shift
    (0, h, 2h, ...), h larger than deg det A). Random A, shifts s and t:
    the change of order from the s-Popov form to TOP with t, to POT, and
    from the Hermite form to TOP with s, against the forms computed by
    nmod_poly_mat_weak_popov_iter and nmod_poly_mat_popov_from_weak_popov.
*/
TEST_FUNCTION_START(nmod_mpoly_module_groebner_univariate, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong m = 1 + n_randint(state, 4), dmax = 1 + n_randint(state, 4), i, j, n;
        slong * s, * t, * h, * rows;
        ulong p = _gt_prime(state);
        ordering_t ord = _gt_ord(n_randint(state, 3));
        nmod_poly_mat_t A, Ps, Pt, H;
        nmod_mpoly_ctx_t ctx;
        nmod_mpoly_struct * Gs, * Gt, * Gh, * G;
        int ret;

        nmod_poly_mat_init(A, m, m, p);
        nmod_poly_mat_init(Ps, m, m, p);
        nmod_poly_mat_init(Pt, m, m, p);
        nmod_poly_mat_init(H, m, m, p);
        s = flint_malloc(4 * m * sizeof(slong));
        t = s + m;
        h = t + m;
        rows = h + m;
        for (i = 0; i < m; i++)
        {
            s[i] = n_randint(state, 2) ? 0 : n_randint(state, 8);
            t[i] = n_randint(state, 2) ? 0 : n_randint(state, 8);
            h[i] = i * (m * dmax + 1);
            for (j = 0; j < m; j++)
                nmod_poly_randtest(nmod_poly_mat_entry(A, i, j), state,
                                   n_randint(state, dmax + 1));
        }

        if (_gt_popov(Ps, A, s) == m)
        {
            _gt_popov(Pt, A, t);
            _gt_popov(H, A, h);
            if (!nmod_poly_mat_is_popov(Ps, s, ROW_LOWER)
                    || !nmod_poly_mat_is_popov(Pt, t, ROW_LOWER)
                    || !nmod_poly_mat_is_hermite(H, ROW_LOWER))
                TEST_FUNCTION_FAIL("reference forms\n");

            nmod_mpoly_ctx_init(ctx, 1, ord, p);
            Gs = _gt_vec_init(m * m, ctx);
            Gt = _gt_vec_init(m * m, ctx);
            Gh = _gt_vec_init(m * m, ctx);
            _gt_popov_order(rows, Ps, s);
            _gt_from_poly_mat(Gs, Ps, rows, ctx);
            _gt_popov_order(rows, Pt, t);
            _gt_from_poly_mat(Gt, Pt, rows, ctx);
            for (i = 0; i < m; i++)
                rows[i] = i;
            _gt_from_poly_mat(Gh, H, rows, ctx);

            /* s-Popov -> t-Popov */
            ret = nmod_mpoly_module_groebner_change_order(&G, &n, Gs, m, m,
                    MOD_ORD_TOP, t, MOD_ORD_TOP, s, ctx, ctx);
            if (ret != 1 || n != m || !_gt_module_equal(G, Gt, m, m, ctx))
                TEST_FUNCTION_FAIL("one variable: s-Popov to t-Popov (m %wd, p %wu)\n", m, p);
            _gt_vec_clear(G, n * m, ctx);

            /* s-Popov -> Hermite */
            ret = nmod_mpoly_module_groebner_change_order(&G, &n, Gs, m, m,
                    MOD_ORD_POT, NULL, MOD_ORD_TOP, s, ctx, ctx);
            if (ret != 1 || n != m || !_gt_module_equal(G, Gh, m, m, ctx))
                TEST_FUNCTION_FAIL("one variable: s-Popov to Hermite (m %wd, p %wu)\n", m, p);
            _gt_vec_clear(G, n * m, ctx);

            /* Hermite -> s-Popov */
            ret = nmod_mpoly_module_groebner_change_order(&G, &n, Gh, m, m,
                    MOD_ORD_TOP, s, MOD_ORD_POT, NULL, ctx, ctx);
            if (ret != 1 || n != m || !_gt_module_equal(G, Gs, m, m, ctx))
                TEST_FUNCTION_FAIL("one variable: Hermite to s-Popov (m %wd, p %wu)\n", m, p);
            _gt_vec_clear(G, n * m, ctx);

            _gt_vec_clear(Gs, m * m, ctx);
            _gt_vec_clear(Gt, m * m, ctx);
            _gt_vec_clear(Gh, m * m, ctx);
            nmod_mpoly_ctx_clear(ctx);
        }

        flint_free(s);
        nmod_poly_mat_clear(A);
        nmod_poly_mat_clear(Ps);
        nmod_poly_mat_clear(Pt);
        nmod_poly_mat_clear(H);
    }

    TEST_FUNCTION_END(state);
}

/* ------------------------------------------------------------------ */
/* ideals; invalid inputs                                             */
/* ------------------------------------------------------------------ */

/*
    m = 1: a shift s_0 or POT does not change the order, and the module
    function gives the output of nmod_mpoly_groebner_change_order (random
    zero-dimensional ideals, reference basis by FLINT's Buchberger
    algorithm).
*/
TEST_FUNCTION_START(nmod_mpoly_module_groebner_ideal, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), nf, na, nc, nd;
        int fam = n_randint(state, 6), ret;
        ulong p = _gt_prime(state);
        ordering_t oa = _gt_ord(n_randint(state, 3)), ob = _gt_ord(n_randint(state, 3)), o;
        module_ordering_t ma, mb;
        slong * sa, * sb;
        nmod_mpoly_ctx_t ctxa, ctxb;
        nmod_mpoly_struct * F, * GA, * G, * H;
        nmod_mat_mulmat_t Q1, Q2;

        nmod_mpoly_ctx_init(ctxa, r, oa, p);
        nmod_mpoly_ctx_init(ctxb, r, ob, p);
        if (fam < 3)
            F = _gt_rand_ideal(&nf, fam, (r <= 2) ? 20 : 10, ctxa, state);
        else
            F = _gt_rand_kernel_ideal(&nf, fam - 3, 1 + n_randint(state, 16), ctxa, state);
        GA = _gt_ref_groebner(&na, F, nf, ctxa);
        /* module orderings and shifts (the base orders are those of the
           contexts) */
        _gt_rand_module_order(&o, &ma, &sa, r, 1, 5, state);
        _gt_rand_module_order(&o, &mb, &sb, r, 1, 5, state);

        ret = nmod_mpoly_groebner_change_order(&G, &nc, GA, na, ctxb, ctxa);
        if (ret != 1)
            TEST_FUNCTION_FAIL("ideal: %d\n", ret);
        ret = nmod_mpoly_module_groebner_change_order(&H, &nd, GA, na, 1, mb, sb,
                ma, sa, ctxb, ctxa);
        if (ret != 1 || nd != nc || !_gt_module_equal(G, H, nc, 1, ctxb))
            TEST_FUNCTION_FAIL("m = 1: differs from the ideal function\n");
        _gt_vec_clear(G, nc, ctxb);
        _gt_vec_clear(H, nd, ctxb);

        nmod_mat_mulmat_init(Q1);
        nmod_mat_mulmat_init(Q2);
        if (nmod_mat_mulmat_set_mpoly_groebner(Q1, GA, na, ctxa) != 1
                || nmod_mat_mulmat_set_mpoly_module_groebner(Q2, GA, na, 1,
                        ma, sa, ctxa) != 1
                || !nmod_mat_mulmat_equal(Q1, Q2))
            TEST_FUNCTION_FAIL("m = 1: multiplication matrices\n");
        nmod_mat_mulmat_clear(Q1);
        nmod_mat_mulmat_clear(Q2);

        _gt_vec_clear(F, nf, ctxa);
        _gt_vec_clear(GA, na, ctxa);
        nmod_mpoly_ctx_clear(ctxa);
        nmod_mpoly_ctx_clear(ctxb);
        flint_free(sa);
        flint_free(sb);
    }

    TEST_FUNCTION_END(state);
}

/*
    Invalid inputs, from the reduced Groebner basis of a random module
    (as above): not of finite codimension (the elements whose leading
    monomial is X_k^a eps_i removed, for some k and i); not reduced (a
    zero element, an element repeated and scaled, a multiple X_k g of an
    element, g_last + g_first, whose tail has the leading monomial of
    g_first). Not a Groebner basis: one coefficient of a tail changed;
    accepted, and the randomized commutation check agrees with the
    commutation of the dense matrices (0 within 40 calls if they do not
    commute, always 1 if they do).
*/
TEST_FUNCTION_START(nmod_mpoly_module_groebner_invalid, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 3), m = 1 + n_randint(state, 3), D, k, i, j, l;
        slong n, nh, nc, t, nzero;
        int kind = n_randint(state, 3), ret, comm;
        ulong p = _gt_prime(state);
        ordering_t ord;
        module_ordering_t mord;
        slong * shift;
        nmod_mat_struct M[3];
        nmod_mat_t F;
        nmod_mat_multi_krylov_t res;
        nmod_mat_mulmat_t Q;
        nmod_mpoly_ctx_t ctx;
        nmod_mpoly_struct * G, * H, * W;

        D = 1 + n_randint(state, (r == 1) ? 20 : (r == 2) ? 14 : 9);
        _gt_rand_module_order(&ord, &mord, &shift, r, m, 4, state);
        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        nmod_mat_init(F, m, D, p);
        _gt_rand_matrices(M, F, kind, r, state);
        nmod_mpoly_ctx_init(ctx, r, ord, p);
        nmod_mat_multi_krylov_init(res);
        nmod_mat_mulmat_init(Q);
        nmod_mat_multi_krylov_kernel(res, F, M, r, ord, mord, shift);
        G = _gt_module_get(&n, res, ctx);
        H = _gt_vec_init((n + 1) * m, ctx);

        /* without the leading monomials X_k^a eps_i */
        k = n_randint(state, r);
        i = n_randint(state, m);
        for (j = 0, nh = 0; j < n; j++)
        {
            for (l = 0; l < r && (l == k || res->lexp[j * r + l] == 0); l++)
                ;
            if (l == r && res->lpos[j] == i)
                continue;
            for (l = 0; l < m; l++)
                nmod_mpoly_set(H + nh * m + l, G + j * m + l, ctx);
            nh++;
        }
        if (nh == n)
            TEST_FUNCTION_FAIL("no leading monomial X_k^a eps_i\n");
        ret = nmod_mat_mulmat_set_mpoly_module_groebner(Q, H, nh, m, mord, shift, ctx);
        if (ret != 0)
            TEST_FUNCTION_FAIL("not of finite codimension: %d\n", ret);
        ret = nmod_mpoly_module_groebner_change_order(&W, &nc, H, nh, m, MOD_ORD_POT,
                NULL, mord, shift, ctx, ctx);
        if (ret != 0 || W != NULL || nc != 0)
            TEST_FUNCTION_FAIL("not of finite codimension (change of order): %d\n", ret);

        for (j = 0; j < n * m; j++)
            nmod_mpoly_set(H + j, G + j, ctx);

        /* zero element */
        for (l = 0; l < m; l++)
            nmod_mpoly_zero(H + n * m + l, ctx);
        if (nmod_mat_mulmat_set_mpoly_module_groebner(Q, H, n + 1, m, mord, shift, ctx) != -1)
            TEST_FUNCTION_FAIL("zero element not rejected\n");

        /* repeated element, scaled */
        j = n_randint(state, n);
        for (l = 0; l < m; l++)
            nmod_mpoly_scalar_mul_ui(H + n * m + l, G + j * m + l, 1 + n_randint(state, p - 1), ctx);
        if (nmod_mat_mulmat_set_mpoly_module_groebner(Q, H, n + 1, m, mord, shift, ctx) != -1)
            TEST_FUNCTION_FAIL("repeated element not rejected\n");

        /* a multiple X_k g of an element */
        nmod_mpoly_gen(H + n * m, n_randint(state, r), ctx);
        for (l = m - 1; l >= 0; l--)
            nmod_mpoly_mul(H + n * m + l, H + n * m, G + j * m + l, ctx);
        if (nmod_mat_mulmat_set_mpoly_module_groebner(Q, H, n + 1, m, mord, shift, ctx) != -1)
            TEST_FUNCTION_FAIL("multiple of an element not rejected\n");

        /* tail not reduced: g_last + g_first */
        if (n >= 2)
        {
            for (l = 0; l < m; l++)
                nmod_mpoly_add(H + (n - 1) * m + l, G + (n - 1) * m + l, G + l, ctx);
            if (nmod_mat_mulmat_set_mpoly_module_groebner(Q, H, n, m, mord, shift, ctx) != -1)
                TEST_FUNCTION_FAIL("tail not reduced not rejected\n");
            ret = nmod_mpoly_module_groebner_change_order(&W, &nc, H, n, m, MOD_ORD_POT,
                    NULL, mord, shift, ctx, ctx);
            if (ret != -1 || W != NULL || nc != 0)
                TEST_FUNCTION_FAIL("tail not reduced not rejected (change of order)\n");
            for (l = 0; l < m; l++)
                nmod_mpoly_set(H + (n - 1) * m + l, G + (n - 1) * m + l, ctx);
        }

        /* not a Groebner basis: one tail coefficient changed (an element
           with a tail, if any) */
        for (t = 0, j = -1; t < n && j < 0; t++)
        {
            slong len = 0, u = (t + n_randint(state, n)) % n;
            for (l = 0; l < m; l++)
                len += nmod_mpoly_length(G + u * m + l, ctx);
            if (len > 1)
                j = u;
        }
        if (j >= 0)
        {
            nmod_mat_struct * N;
            ulong e[3];

            /* the leading term is the term of the monomial nu_j, whose
               coefficient is 1: change another one */
            do
            {
                l = n_randint(state, m);
                t = nmod_mpoly_length(H + j * m + l, ctx);
            }
            while (t == 0 || (t == 1 && l == res->lpos[j]));
            t = (l == res->lpos[j]) ? 1 + n_randint(state, t - 1) : n_randint(state, t);
            nmod_mpoly_get_term_exp_ui(e, H + j * m + l, t, ctx);
            nmod_mpoly_set_coeff_ui_ui(H + j * m + l,
                    nmod_add(nmod_mpoly_get_term_coeff_ui(H + j * m + l, t, ctx),
                             1 + n_randint(state, p - 1), ctx->mod), e, ctx);

            if (nmod_mat_mulmat_set_mpoly_module_groebner(Q, H, n, m, mord, shift, ctx) != 1)
                TEST_FUNCTION_FAIL("perturbed basis rejected\n");
            N = flint_malloc(r * sizeof(nmod_mat_struct));
            for (k = 0; k < r; k++)
                nmod_mat_init(N + k, Q->D, Q->D, p);
            nmod_mat_mulmat_get_dense(N, Q);
            comm = _gt_commute(N, r);
            for (k = 0; k < r; k++)
                nmod_mat_clear(N + k);
            flint_free(N);
            for (t = 0, nzero = 0; t < 40 && (comm || nzero == 0); t++)
                nzero += !nmod_mat_mulmat_probably_commute(Q, state);
            if ((comm && nzero != 0) || (!comm && nzero == 0))
                TEST_FUNCTION_FAIL("commutation check: %d %wd\n", comm, nzero);
        }

        _gt_vec_clear(G, n * m, ctx);
        _gt_vec_clear(H, (n + 1) * m, ctx);
        nmod_mat_mulmat_clear(Q);
        nmod_mat_multi_krylov_clear(res);
        nmod_mpoly_ctx_clear(ctx);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(F);
        flint_free(shift);
    }

    TEST_FUNCTION_END(state);
}

/* ------------------------------------------------------------------ */
/* families which are not Groebner bases                              */
/* ------------------------------------------------------------------ */

/* 1 if the matrices of the multiplications for the len elements G (m
   positions, module order of ctx, mord and shift; the shape of a reduced
   Groebner basis) commute, 0 otherwise */
static int
_gt_family_commute(const nmod_mpoly_struct * G, slong len, slong m,
        module_ordering_t mord, const slong * shift, const nmod_mpoly_ctx_t ctx)
{
    slong r = ctx->minfo->nvars, k;
    int comm;
    nmod_mat_mulmat_t Q;
    nmod_mat_struct * N;

    nmod_mat_mulmat_init(Q);
    if (nmod_mat_mulmat_set_mpoly_module_groebner(Q, G, len, m, mord, shift, ctx) != 1)
        flint_throw(FLINT_ERROR, "_gt_family_commute: rejected\n");
    N = flint_malloc(r * sizeof(nmod_mat_struct));
    for (k = 0; k < r; k++)
        nmod_mat_init(N + k, Q->D, Q->D, ctx->mod.n);
    nmod_mat_mulmat_get_dense(N, Q);
    comm = _gt_commute(N, r);
    for (k = 0; k < r; k++)
        nmod_mat_clear(N + k);
    flint_free(N);
    nmod_mat_mulmat_clear(Q);
    return comm;
}

/*
    The change of order of H (n elements, m positions; the shape of a
    reduced Groebner basis, monic and sorted, for ctxa, ma, sa) to ctxb,
    mb, sb: 1 or -2, -2 only if the matrices of the multiplications do not
    commute (*G = NULL, *len = 0), and 1 with the round trip giving H if
    they commute (H is then a Groebner basis). Returns the value of the
    change of order, or 0 if a check fails.
*/
static int
_gt_check_not_groebner(const nmod_mpoly_struct * H, slong n, slong m,
        module_ordering_t ma, const slong * sa, module_ordering_t mb,
        const slong * sb, const nmod_mpoly_ctx_t ctxa, const nmod_mpoly_ctx_t ctxb)
{
    slong nc, nd;
    int ret, ret2, comm;
    nmod_mpoly_struct * G, * W;

    comm = _gt_family_commute(H, n, m, ma, sa, ctxa);
    ret = nmod_mpoly_module_groebner_change_order(&G, &nc, H, n, m, mb, sb, ma, sa,
            ctxb, ctxa);
    if (ret == -2)
        return (!comm && G == NULL && nc == 0) ? -2 : 0;
    if (ret != 1)
        return 0;
    if (comm)
    {
        ret2 = nmod_mpoly_module_groebner_change_order(&W, &nd, G, nc, m, ma, sa, mb, sb,
                ctxa, ctxb);
        if (ret2 != 1 || nd != n || !_gt_module_equal(W, H, n, m, ctxa))
            ret = 0;
        if (ret2 == 1)
            _gt_vec_clear(W, nd * m, ctxa);
    }
    _gt_vec_clear(G, nc * m, ctxb);
    return ret;
}

/*
    Families with the shape of a reduced Groebner basis which are not
    Groebner bases (as in nmod_mpoly_module_groebner_invalid: accepted by
    nmod_mat_mulmat_set_mpoly_module_groebner, but the matrices of the
    multiplications do not commute), checked by _gt_check_not_groebner:
    (a) the reduced Groebner basis of an ideal of K[x, y] (p = 7,
    DEGREVLEX) with one coefficient changed, found by a random search, on
    which the change of order to LEX returns -2, as an ideal and as the
    module of the elements (g, 0, ..., 0) and eps_1, ..., eps_{m-1} (m = 2,
    3, TOP or POT): this depends on the scheduling of the kernel, and
    another example is needed if it changes; (b) random reduced Groebner
    bases with one tail coefficient changed, of ideals (the kinds of
    nmod_mpoly_groebner_commutation, Buchberger reference) and of the
    syzygy modules of random commuting matrices (as in
    nmod_mpoly_module_groebner_invalid), to a random order. Coverage
    required: both values on families which are not Groebner bases.
*/
TEST_FUNCTION_START(nmod_mpoly_module_groebner_not_groebner, state)
{
    slong iter, nneg = 0, none = 0;
    const char * vars[2] = {"x", "y"};
    const char * gens[4] = {"y^4+6*y^3+y^2", "x*y^3+3*x^2",
                            "x^3*y+6*x^3+4*x^2*y+x*y^2+3*x^2", "x^5+x^4+3*x^3+4*x^2"};

    /* (a) */
    {
        slong m, i, j;
        int o, mo, ret;
        nmod_mpoly_ctx_t ctxa, ctxb;
        nmod_mpoly_struct * H;

        nmod_mpoly_ctx_init(ctxa, 2, ORD_DEGREVLEX, 7);
        for (o = 0; o < 3; o++)
        {
            nmod_mpoly_ctx_init(ctxb, 2, _gt_ord(o), 7);
            for (m = 1; m <= 3; m++)
                for (mo = 0; mo < ((m == 1) ? 1 : 2); mo++)
                {
                    H = _gt_vec_init((3 + m) * m, ctxa);
                    for (j = 0; j < 4; j++)
                        if (nmod_mpoly_set_str_pretty(H + j * m, gens[j], vars, ctxa))
                            TEST_FUNCTION_FAIL("(a): parse\n");
                    for (i = 1; i < m; i++)
                        nmod_mpoly_one(H + (3 + i) * m + i, ctxa);
                    ret = _gt_check_not_groebner(H, 3 + m, m, MOD_ORD_TOP, NULL,
                            mo ? MOD_ORD_POT : MOD_ORD_TOP, NULL, ctxa, ctxb);
                    if (ret == 0 || (o == 0 && ret != -2))
                        TEST_FUNCTION_FAIL("(a): ord %d m %wd mord %d: %d\n", o, m, mo, ret);
                    nneg += (ret == -2);
                    none += (ret == 1);
                    _gt_vec_clear(H, (3 + m) * m, ctxa);
                }
            nmod_mpoly_ctx_clear(ctxb);
        }
        nmod_mpoly_ctx_clear(ctxa);
    }

    /* (b) */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 3), m, n, k, j, l, t, u, len, nf;
        int ret;
        ulong p = _gt_prime(state), e[4];
        ordering_t oa, ob;
        module_ordering_t ma, mb;
        slong * sa, * sb, * lpos;
        nmod_mpoly_ctx_t ctxa, ctxb;
        nmod_mpoly_struct * H, * Fg = NULL;
        nmod_mat_multi_krylov_t res;

        nmod_mat_multi_krylov_init(res);
        if (n_randint(state, 2))
        {
            /* ideal */
            int fam = n_randint(state, 6);

            m = 1;
            oa = _gt_ord(n_randint(state, 3));
            ma = mb = MOD_ORD_TOP;
            sa = sb = NULL;
            ob = _gt_ord(n_randint(state, 3));
            nmod_mpoly_ctx_init(ctxa, r, oa, p);
            if (fam < 3)
                Fg = _gt_rand_ideal(&nf, fam, (r <= 2) ? 20 : 10, ctxa, state);
            else
                Fg = _gt_rand_kernel_ideal(&nf, fam - 3, 1 + n_randint(state, 16), ctxa, state);
            H = _gt_ref_groebner(&n, Fg, nf, ctxa);
            _gt_vec_clear(Fg, nf, ctxa);
            lpos = flint_calloc(n + 1, sizeof(slong));
        }
        else
        {
            /* module */
            slong D;
            int kind = n_randint(state, 3);
            nmod_mat_struct M[3];
            nmod_mat_t F;

            m = 1 + n_randint(state, 3);
            D = 1 + n_randint(state, (r == 1) ? 24 : (r == 2) ? 16 : 10);
            _gt_rand_module_order(&oa, &ma, &sa, r, m, 1 + n_randint(state, 6), state);
            _gt_rand_module_order(&ob, &mb, &sb, r, m, 1 + n_randint(state, 6), state);
            for (k = 0; k < r; k++)
                nmod_mat_init(M + k, D, D, p);
            nmod_mat_init(F, m, D, p);
            _gt_rand_matrices(M, F, kind, r, state);
            nmod_mpoly_ctx_init(ctxa, r, oa, p);
            nmod_mat_multi_krylov_kernel(res, F, M, r, oa, ma, sa);
            H = _gt_module_get(&n, res, ctxa);
            lpos = flint_malloc((n + 1) * sizeof(slong));
            for (j = 0; j < n; j++)
                lpos[j] = res->lpos[j];
            for (k = 0; k < r; k++)
                nmod_mat_clear(M + k);
            nmod_mat_clear(F);
        }
        nmod_mpoly_ctx_init(ctxb, r, ob, p);

        /* one tail coefficient changed (the leading term, of coefficient
           1, is the first term of the coordinate lpos[j]) */
        for (u = 0, j = -1; u < n && j < 0; u++)
        {
            t = (u + n_randint(state, n)) % n;
            for (l = 0, len = 0; l < m; l++)
                len += nmod_mpoly_length(H + t * m + l, ctxa);
            if (len > 1)
                j = t;
        }
        if (j >= 0)
        {
            do
            {
                l = n_randint(state, m);
                t = nmod_mpoly_length(H + j * m + l, ctxa);
            }
            while (t == 0 || (t == 1 && l == lpos[j]));
            t = (l == lpos[j]) ? 1 + n_randint(state, t - 1) : n_randint(state, t);
            nmod_mpoly_get_term_exp_ui(e, H + j * m + l, t, ctxa);
            nmod_mpoly_set_coeff_ui_ui(H + j * m + l,
                    nmod_add(nmod_mpoly_get_term_coeff_ui(H + j * m + l, t, ctxa),
                             1 + n_randint(state, p - 1), ctxa->mod), e, ctxa);

            ret = _gt_check_not_groebner(H, n, m, ma, sa, mb, sb, ctxa, ctxb);
            if (ret == 0)
                TEST_FUNCTION_FAIL("(b): r %wd m %wd p %wu orders %d %d -> %d %d\n",
                        r, m, p, (int) oa, (int) ma, (int) ob, (int) mb);
            nneg += (ret == -2);
            none += (ret == 1 && !_gt_family_commute(H, n, m, ma, sa, ctxa));
        }

        _gt_vec_clear(H, n * m, ctxa);
        nmod_mat_multi_krylov_clear(res);
        nmod_mpoly_ctx_clear(ctxa);
        nmod_mpoly_ctx_clear(ctxb);
        flint_free(lpos);
        flint_free(sa);
        flint_free(sb);
    }

    if (nneg == 0 || none == 0)
        TEST_FUNCTION_FAIL("coverage: -2 %wd times, 1 %wd times\n", nneg, none);

    TEST_FUNCTION_END(state);
}

/* ------------------------------------------------------------------ */
/* top rows on demand                                                 */
/* ------------------------------------------------------------------ */

/*
    The change of order on demand, by its internal steps, to count what
    the random inputs exercise: cnt[0] += 1 if a normal form was formed by
    the recurrence, cnt[1] if moreover a variable with chains was left
    without its matrix, cnt[2] if a variable was filled and another one
    left partial, cnt[3] if some top rows were never formed.
*/
static void
_gt_lazy_count(slong * cnt, const nmod_mpoly_struct * Gin, slong lenin, slong m,
        module_ordering_t mord, const slong * shift, module_ordering_t mordin,
        const slong * shiftin, const nmod_mpoly_ctx_t ctx, const nmod_mpoly_ctx_t ctxin)
{
    slong r = ctx->minfo->nvars, k, partial = 0;
    slong * lexp = flint_malloc((lenin * r + 1) * sizeof(slong));
    slong * lpos = flint_malloc((lenin + 1) * sizeof(slong));
    nmod_mat_mulmat_t Q;
    nmod_mat_t N;
    nmod_mat_multi_krylov_t res;
    _nmod_mat_multi_krylov_order_t Oin, O;
    _nmod_mat_mulmat_lazy_t L;

    _nmod_mat_multi_krylov_order_init(Oin, ctxin->minfo->ord, r, m, mordin, shiftin);
    nmod_mat_mulmat_init(Q);
    nmod_mat_init(N, 0, 0, ctx->mod.n);
    if (_nmod_mat_mulmat_staircase_mpoly(Q, lexp, lpos, N, Gin, lenin, Oin, ctxin) == 1)
    {
        _nmod_mat_mulmat_lazy_init(L, Q, lexp, lpos, lenin, N);
        _nmod_mat_multi_krylov_order_init(O, ctx->minfo->ord, r, m, mord, shift);
        nmod_mat_multi_krylov_init(res);
        _nmod_mat_multi_krylov_iter(res, Q->F, L->ops, O, 1,
                _NMOD_MAT_KRYLOV_KERNEL_AUTO, 0, 1, NULL);
        for (k = 0; k < r; k++)
            partial += (L->ops[k].R == NULL && L->ops[k].nblocks > 0);
        cnt[0] += (L->nrec > 0);
        cnt[1] += (L->nrec > 0 && partial > 0);
        cnt[2] += (L->nfull > 0 && partial > 0);
        cnt[3] += (L->nread + L->nrec < L->nbd);
        nmod_mat_multi_krylov_clear(res);
        _nmod_mat_multi_krylov_order_clear(O);
        _nmod_mat_mulmat_lazy_clear(L);
    }
    nmod_mat_clear(N);
    nmod_mat_mulmat_clear(Q);
    _nmod_mat_multi_krylov_order_clear(Oin);
    flint_free(lexp);
    flint_free(lpos);
}

/*
    The change of order, whose top rows are formed on demand, against the
    same with all the matrices formed beforehand (_gt_change_order_eager):
    the same return value and output, on
      - submodules (m = 1 to 3) given by random commuting matrices (points,
        points with multiplicities, cyclic) and F (sometimes a zero or a
        dependent row; D = 0 to 23), reduced Groebner basis computed by the
        kernel, random module orders (base order, TOP without or with a
        shift, POT) for the input and the output;
      - ideals from generators (the three kinds of _gt_rand_ideal, reduced
        Groebner basis by FLINT's Buchberger algorithm), 1 to 4 variables;
      - ideals of random commuting matrices, 1 to 4 variables, containing a
        linear polynomial (one matrix replaced by a M_l + b, so that a
        variable is not standard), or larger (D = 20 to 79), the points
        having repeated coordinates (not in shape position for LEX) or
        multiplicities (not radical);
    from the reduced basis, from it permuted and scaled, on invalid
    inputs (not of finite codimension: 0; a tail not reduced: -1), and on
    families which are not Groebner bases (accepted, the matrices do not
    commute): the reduced basis with one tail coefficient changed, and the
    ideal of nmod_mpoly_module_groebner_not_groebner (also as a module),
    on which both return -2 for LEX; on these, the same value, 1 or -2,
    and if 1 the same output. Primes of 2 to 64 bits. At the end, the
    inputs must have made the recurrence run with some variables left
    partial, and some top rows not formed (_gt_lazy_count).
*/
TEST_FUNCTION_START(nmod_mpoly_module_groebner_change_order_lazy, state)
{
    slong iter, cnt[4] = {0, 0, 0, 0};
    const char * vars[2] = {"x", "y"};
    const char * gens[4] = {"y^4+6*y^3+y^2", "x*y^3+3*x^2",
                            "x^3*y+6*x^3+4*x^2*y+x*y^2+3*x^2", "x^5+x^4+3*x^3+4*x^2"};

    /* the ideal of nmod_mpoly_module_groebner_not_groebner, as the module
       of the elements (g, 0, ..., 0) and eps_1, ..., eps_{m-1} */
    {
        slong m, i, j, nl, ne;
        int o, mo, ret, rete;
        nmod_mpoly_ctx_t ctxa, ctxb;
        nmod_mpoly_struct * H, * GL, * GE;

        nmod_mpoly_ctx_init(ctxa, 2, ORD_DEGREVLEX, 7);
        for (o = 0; o < 3; o++)
        {
            nmod_mpoly_ctx_init(ctxb, 2, _gt_ord(o), 7);
            for (m = 1; m <= 3; m++)
                for (mo = 0; mo < ((m == 1) ? 1 : 2); mo++)
                {
                    module_ordering_t mb = mo ? MOD_ORD_POT : MOD_ORD_TOP;

                    H = _gt_vec_init((3 + m) * m, ctxa);
                    for (j = 0; j < 4; j++)
                        nmod_mpoly_set_str_pretty(H + j * m, gens[j], vars, ctxa);
                    for (i = 1; i < m; i++)
                        nmod_mpoly_one(H + (3 + i) * m + i, ctxa);
                    ret = nmod_mpoly_module_groebner_change_order(&GL, &nl, H, 3 + m, m,
                            mb, NULL, MOD_ORD_TOP, NULL, ctxb, ctxa);
                    rete = _gt_change_order_eager(&GE, &ne, H, 3 + m, m, mb, NULL,
                            MOD_ORD_TOP, NULL, ctxb, ctxa);
                    if (ret != rete || (ret != 1 && ret != -2) || (o == 0 && ret != -2)
                            || (ret == -2 && (GL != NULL || nl != 0 || GE != NULL))
                            || (ret == 1 && (nl != ne || !_gt_module_equal(GL, GE, nl, m, ctxb))))
                        TEST_FUNCTION_FAIL("not a Groebner basis, fixed: ord %d m %wd mord %d: "
                                "%d, %d\n", o, m, mo, ret, rete);
                    if (ret == 1)
                    {
                        _gt_vec_clear(GL, nl * m, ctxb);
                        _gt_vec_clear(GE, ne * m, ctxb);
                    }
                    _gt_vec_clear(H, (3 + m) * m, ctxa);
                }
            nmod_mpoly_ctx_clear(ctxb);
        }
        nmod_mpoly_ctx_clear(ctxa);
    }

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r, m, D, k, l, i, j, na, nl, ne, nh;
        int cas, kind, ret, rete;
        ulong p = _gt_prime(state);
        ulong * e;
        ordering_t oa, ob;
        module_ordering_t ma, mb;
        slong * sa, * sb, * lpos;
        nmod_mpoly_ctx_t ctxa, ctxb;
        nmod_mpoly_struct * GA, * GL, * GE, * H;

        cas = n_randint(state, 4);
        r = 1 + n_randint(state, (cas == 0) ? 3 : 4);
        m = (cas == 0) ? 1 + n_randint(state, 3) : 1;
        _gt_rand_module_order(&oa, &ma, &sa, r, m, 1 + n_randint(state, 6), state);
        _gt_rand_module_order(&ob, &mb, &sb, r, m, 1 + n_randint(state, 6), state);
        nmod_mpoly_ctx_init(ctxa, r, oa, p);
        nmod_mpoly_ctx_init(ctxb, r, ob, p);

        if (cas == 1)
        {
            slong nf;
            nmod_mpoly_struct * F = _gt_rand_ideal(&nf, n_randint(state, 3),
                    (r <= 2) ? 24 : (r == 3) ? 18 : 12, ctxa, state);
            GA = _gt_ref_groebner(&na, F, nf, ctxa);
            _gt_vec_clear(F, nf, ctxa);
            lpos = flint_calloc(na + 1, sizeof(slong));
        }
        else
        {
            nmod_mat_struct M[4];
            nmod_mat_t F;
            nmod_mat_multi_krylov_t res;

            if (cas == 3)
                D = 20 + n_randint(state, (r == 1) ? 60 : (r == 2) ? 50 : (r == 3) ? 30 : 20);
            else
                D = n_randint(state, (r == 1) ? 24 : (r == 2) ? 16 : (r == 3) ? 10 : 8);
            kind = n_randint(state, 3);
            for (k = 0; k < r; k++)
                nmod_mat_init(M + k, D, D, p);
            nmod_mat_init(F, m, D, p);
            if (D > 0)
                _gt_rand_matrices(M, F, kind, r, state);
            if (cas == 0)
                _gt_degenerate_rows(F, state);
            if (cas == 2 && r >= 2)
            {
                /* M_k = a M_l + b: X_k - a X_l - b is in the ideal */
                nmod_mat_t I;
                k = n_randint(state, r);
                l = (k + 1 + n_randint(state, r - 1)) % r;
                nmod_mat_init(I, D, D, p);
                nmod_mat_one(I);
                nmod_mat_scalar_mul(M + k, M + l, n_randint(state, p));
                nmod_mat_scalar_addmul_ui(M + k, M + k, I, n_randint(state, p));
                nmod_mat_clear(I);
            }
            nmod_mat_multi_krylov_init(res);
            nmod_mat_multi_krylov_kernel(res, F, M, r, oa, ma, sa);
            GA = _gt_module_get(&na, res, ctxa);
            lpos = flint_malloc((na + 1) * sizeof(slong));
            for (j = 0; j < na; j++)
                lpos[j] = res->lpos[j];
            nmod_mat_multi_krylov_clear(res);
            for (k = 0; k < r; k++)
                nmod_mat_clear(M + k);
            nmod_mat_clear(F);
        }

        /* reduced Groebner basis */
        ret = nmod_mpoly_module_groebner_change_order(&GL, &nl, GA, na, m, mb, sb,
                ma, sa, ctxb, ctxa);
        rete = _gt_change_order_eager(&GE, &ne, GA, na, m, mb, sb, ma, sa, ctxb, ctxa);
        if (ret != 1 || rete != 1 || nl != ne || !_gt_module_equal(GL, GE, nl, m, ctxb))
            TEST_FUNCTION_FAIL("on demand %d, beforehand %d (case %d r %wd m %wd orders "
                    "(%d, %d, %s) -> (%d, %d, %s) p %wu)\n", ret, rete, cas, r, m,
                    (int) oa, (int) ma, sa ? "shift" : "-", (int) ob, (int) mb,
                    sb ? "shift" : "-", p);
        _gt_vec_clear(GL, nl * m, ctxb);
        _gt_vec_clear(GE, ne * m, ctxb);
        _gt_lazy_count(cnt, GA, na, m, mb, sb, ma, sa, ctxb, ctxa);

        /* permuted and scaled */
        H = _gt_module_shuffle(GA, na, m, ctxa, state);
        ret = nmod_mpoly_module_groebner_change_order(&GL, &nl, H, na, m, mb, sb,
                ma, sa, ctxb, ctxa);
        rete = _gt_change_order_eager(&GE, &ne, H, na, m, mb, sb, ma, sa, ctxb, ctxa);
        if (ret != 1 || rete != 1 || nl != ne || !_gt_module_equal(GL, GE, nl, m, ctxb))
            TEST_FUNCTION_FAIL("permuted and scaled: %d, %d\n", ret, rete);
        _gt_vec_clear(GL, nl * m, ctxb);
        _gt_vec_clear(GE, ne * m, ctxb);
        _gt_vec_clear(H, na * m, ctxa);

        H = _gt_vec_init(na * m, ctxa);

        /* not of finite codimension: without the leading monomials
           X_k^a eps_i */
        k = n_randint(state, r);
        i = n_randint(state, m);
        e = flint_malloc((r + 1) * sizeof(ulong));
        for (j = 0, nh = 0; j < na; j++)
        {
            nmod_mpoly_get_term_exp_ui(e, GA + j * m + lpos[j], 0, ctxa);
            for (l = 0; l < r && (l == k || e[l] == 0); l++)
                ;
            if (l == r && lpos[j] == i)
                continue;
            for (l = 0; l < m; l++)
                nmod_mpoly_set(H + nh * m + l, GA + j * m + l, ctxa);
            nh++;
        }
        flint_free(e);
        ret = nmod_mpoly_module_groebner_change_order(&GL, &nl, H, nh, m, mb, sb,
                ma, sa, ctxb, ctxa);
        rete = _gt_change_order_eager(&GE, &ne, H, nh, m, mb, sb, ma, sa, ctxb, ctxa);
        if (ret != 0 || rete != 0 || GL != NULL || nl != 0 || GE != NULL)
            TEST_FUNCTION_FAIL("not of finite codimension: %d, %d\n", ret, rete);

        /* tail not reduced: g_last + g_first */
        if (na >= 2)
        {
            for (j = 0; j < na * m; j++)
                nmod_mpoly_set(H + j, GA + j, ctxa);
            for (l = 0; l < m; l++)
                nmod_mpoly_add(H + (na - 1) * m + l, H + (na - 1) * m + l, GA + l, ctxa);
            ret = nmod_mpoly_module_groebner_change_order(&GL, &nl, H, na, m, mb, sb,
                    ma, sa, ctxb, ctxa);
            rete = _gt_change_order_eager(&GE, &ne, H, na, m, mb, sb, ma, sa, ctxb, ctxa);
            if (ret != -1 || rete != -1 || GL != NULL || nl != 0 || GE != NULL)
                TEST_FUNCTION_FAIL("tail not reduced: %d, %d\n", ret, rete);
        }

        /* not a Groebner basis: one tail coefficient changed (the leading
           term, of coefficient 1, is the first term of the coordinate
           lpos[j]) */
        for (j = 0; j < na * m; j++)
            nmod_mpoly_set(H + j, GA + j, ctxa);
        for (i = 0, j = -1; i < na && j < 0; i++)
        {
            slong u = (i + n_randint(state, na)) % na, len = 0;

            for (l = 0; l < m; l++)
                len += nmod_mpoly_length(H + u * m + l, ctxa);
            if (len > 1)
                j = u;
        }
        if (j >= 0)
        {
            slong t;

            do
            {
                l = n_randint(state, m);
                t = nmod_mpoly_length(H + j * m + l, ctxa);
            }
            while (t == 0 || (t == 1 && l == lpos[j]));
            t = (l == lpos[j]) ? 1 + n_randint(state, t - 1) : n_randint(state, t);
            e = flint_malloc((r + 1) * sizeof(ulong));
            nmod_mpoly_get_term_exp_ui(e, H + j * m + l, t, ctxa);
            nmod_mpoly_set_coeff_ui_ui(H + j * m + l,
                    nmod_add(nmod_mpoly_get_term_coeff_ui(H + j * m + l, t, ctxa),
                             1 + n_randint(state, p - 1), ctxa->mod), e, ctxa);
            flint_free(e);
            ret = nmod_mpoly_module_groebner_change_order(&GL, &nl, H, na, m, mb, sb,
                    ma, sa, ctxb, ctxa);
            rete = _gt_change_order_eager(&GE, &ne, H, na, m, mb, sb, ma, sa, ctxb, ctxa);
            if (ret != rete || (ret != 1 && ret != -2)
                    || (ret == -2 && (GL != NULL || nl != 0 || GE != NULL))
                    || (ret == 1 && (nl != ne || !_gt_module_equal(GL, GE, nl, m, ctxb))))
                TEST_FUNCTION_FAIL("not a Groebner basis: %d, %d (case %d r %wd m %wd p %wu)\n",
                        ret, rete, cas, r, m, p);
            if (ret == 1)
            {
                _gt_vec_clear(GL, nl * m, ctxb);
                _gt_vec_clear(GE, ne * m, ctxb);
            }
        }

        _gt_vec_clear(H, na * m, ctxa);
        _gt_vec_clear(GA, na * m, ctxa);
        flint_free(lpos);
        nmod_mpoly_ctx_clear(ctxa);
        nmod_mpoly_ctx_clear(ctxb);
        flint_free(sa);
        flint_free(sb);
    }

    if (cnt[0] == 0 || cnt[1] == 0 || cnt[2] == 0 || cnt[3] == 0)
        TEST_FUNCTION_FAIL("coverage: %wd %wd %wd %wd\n", cnt[0], cnt[1], cnt[2], cnt[3]);

    TEST_FUNCTION_END(state);
}
