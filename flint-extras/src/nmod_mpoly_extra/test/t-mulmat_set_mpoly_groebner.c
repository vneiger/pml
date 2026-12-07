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

/*
    0 if Q is the quotient by the reduced Groebner basis G (n polynomials,
    order of ctx), checked independently of the code: the basis is the
    set of monomials of the box of the pure powers not divisible by a
    leading monomial, in increasing order (FLINT's comparison); the row of
    X_k s_t in M_k is the remainder of X_k s_t by G (nmod_mpoly_divrem_ideal);
    the M_k commute; F = (1, 0, ..., 0).
*/
static int
_gt_verify_mulmat(const nmod_mat_mulmat_t Q, const nmod_mpoly_struct * G,
        slong n, const nmod_mpoly_ctx_t ctx)
{
    slong r = ctx->minfo->nvars, D = Q->D, t, k, j, i, cnt = 0;
    ulong * e, * le, * box;
    nmod_mat_struct * M;
    nmod_mpoly_struct ** Bp, ** Qp;
    nmod_mpoly_t A, R, a, b;
    int ret = 0;

    if (Q->nvars != r || Q->m != 1 || Q->F->r != 1 || Q->F->c != D)
        return 1;

    e = flint_malloc((r + 1) * sizeof(ulong));
    box = flint_malloc((r + 1) * sizeof(ulong));
    le = flint_malloc((n * r + 1) * sizeof(ulong));
    for (j = 0; j < n; j++)
        nmod_mpoly_get_term_exp_ui(le + j * r, G + j, 0, ctx);

    /* box of the pure powers (zero-dimensional input) */
    for (k = 0; k < r; k++)
    {
        box[k] = 0;
        for (j = 0; j < n; j++)
        {
            for (i = 0; i < r && (i == k || le[j * r + i] == 0); i++)
                ;
            if (i == r && (box[k] == 0 || le[j * r + k] < box[k]))
                box[k] = le[j * r + k];
        }
    }

    /* basis: standard, increasing, as many as the standard monomials */
    nmod_mpoly_init(a, ctx);
    nmod_mpoly_init(b, ctx);
    for (t = 0; t < D && !ret; t++)
    {
        for (k = 0; k < r; k++)
            e[k] = Q->exp[t * r + k];
        for (j = 0; j < n; j++)
        {
            for (k = 0; k < r && le[j * r + k] <= e[k]; k++)
                ;
            if (k == r)
                ret = 2;
        }
        nmod_mpoly_set_coeff_ui_ui(b, 1, e, ctx);
        if (t > 0 && nmod_mpoly_cmp(a, b, ctx) >= 0)
            ret = 3;
        nmod_mpoly_swap(a, b, ctx);
        nmod_mpoly_zero(b, ctx);
    }
    for (k = 0; k < r; k++)
        e[k] = 0;
    while (!ret)
    {
        for (j = 0; j < n; j++)
        {
            for (k = 0; k < r && le[j * r + k] <= e[k]; k++)
                ;
            if (k == r)
                break;
        }
        cnt += (j == n);
        for (k = r - 1; k >= 0; k--)
        {
            if (e[k] + 1 < box[k])
            {
                e[k]++;
                break;
            }
            e[k] = 0;
        }
        if (k < 0)
            break;
    }
    if (!ret && cnt != D)
        ret = 4;

    /* rows of the M_k: normal forms */
    M = flint_malloc((r + 1) * sizeof(nmod_mat_struct));
    for (k = 0; k < r; k++)
        nmod_mat_init(M + k, D, D, ctx->mod.n);
    nmod_mat_mulmat_get_dense(M, Q);
    Bp = flint_malloc((n + 1) * sizeof(nmod_mpoly_struct *));
    Qp = flint_malloc((n + 1) * sizeof(nmod_mpoly_struct *));
    for (j = 0; j < n; j++)
    {
        Bp[j] = (nmod_mpoly_struct *) (G + j);
        Qp[j] = flint_malloc(sizeof(nmod_mpoly_struct));
        nmod_mpoly_init(Qp[j], ctx);
    }
    nmod_mpoly_init(A, ctx);
    nmod_mpoly_init(R, ctx);
    for (t = 0; t < D && !ret; t++)
        for (k = 0; k < r && !ret; k++)
        {
            for (i = 0; i < r; i++)
                e[i] = Q->exp[t * r + i] + (i == k);
            nmod_mpoly_zero(A, ctx);
            nmod_mpoly_set_coeff_ui_ui(A, 1, e, ctx);
            nmod_mpoly_divrem_ideal(Qp, R, A, Bp, n, ctx);
            for (i = 0; i < D && !ret; i++)
            {
                slong l;
                ulong c;
                for (l = 0; l < r; l++)
                    e[l] = Q->exp[i * r + l];
                c = nmod_mpoly_get_coeff_ui_ui(R, e, ctx);
                if (c != nmod_mat_entry(M + k, t, i))
                    ret = 5;
            }
            /* no other monomial in the remainder */
            for (i = 0, cnt = 0; i < D; i++)
                cnt += (nmod_mat_entry(M + k, t, i) != 0);
            if (!ret && cnt != nmod_mpoly_length(R, ctx))
                ret = 6;
        }

    if (!ret && !_gt_commute(M, r))
        ret = 7;
    if (!ret && D > 0)
        for (i = 0; i < D; i++)
            if (nmod_mat_entry(Q->F, 0, i) != (i == 0))
                ret = 8;

    for (j = 0; j < n; j++)
    {
        nmod_mpoly_clear(Qp[j], ctx);
        flint_free(Qp[j]);
    }
    for (k = 0; k < r; k++)
        nmod_mat_clear(M + k);
    flint_free(M);
    flint_free(Bp);
    flint_free(Qp);
    nmod_mpoly_clear(A, ctx);
    nmod_mpoly_clear(R, ctx);
    nmod_mpoly_clear(a, ctx);
    nmod_mpoly_clear(b, ctx);
    flint_free(e);
    flint_free(box);
    flint_free(le);
    return ret;
}

/*
    Multiplication matrices from a reduced Groebner basis (border recurrence)
    against normal forms by division; the multiplication matrices given by
    the kernel (step from the order A to the order B) against the
    recurrence on the output basis, and round trip A -> B -> A.
*/
TEST_FUNCTION_START(nmod_mat_mulmat_set_mpoly_groebner, state)
{
    slong iter;

    for (iter = 0; iter < 600 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), nf, na, nb, i, Dmax, c;
        int fam = n_randint(state, 6), ret;
        ulong p = _gt_prime(state);
        ordering_t oa = _gt_ord(n_randint(state, 3)), ob = _gt_ord(n_randint(state, 3));
        nmod_mpoly_ctx_t ctxa, ctxb;
        nmod_mpoly_struct * F, * Fb, * GA, * GB, * G;
        nmod_mat_mulmat_t QA, QB, Q2;
        nmod_mat_multi_krylov_t res;

        Dmax = (r <= 2) ? 20 : (r == 3) ? 14 : 10;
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

        nmod_mat_mulmat_init(QA);
        nmod_mat_mulmat_init(QB);
        nmod_mat_mulmat_init(Q2);
        nmod_mat_multi_krylov_init(res);

        ret = nmod_mat_mulmat_set_mpoly_groebner(QA, GA, na, ctxa);
        if (ret != 1)
            TEST_FUNCTION_FAIL("reduced Groebner basis rejected (%d)\n", ret);
        if ((c = _gt_verify_mulmat(QA, GA, na, ctxa)))
            TEST_FUNCTION_FAIL("multiplication matrices (%d): r %wd fam %d ord %d p %wu\n",
                    c, r, fam, (int) oa, p);

        /* A -> B with the multiplication matrices; the recurrence on the
           output gives the same */
        nmod_mat_multi_krylov_kernel_mulmat(res, QB, QA, ob, MOD_ORD_TOP, NULL);
        G = _gt_vec_init(res->nlm, ctxb);
        nmod_mat_multi_krylov_get_mpoly(G, res, ctxb);
        if (!_gt_equal_sets(G, res->nlm, GB, nb, ctxb))
            TEST_FUNCTION_FAIL("kernel_mulmat: not the reduced Groebner basis for B\n");
        ret = nmod_mat_mulmat_set_mpoly_groebner(Q2, GB, nb, ctxb);
        if (ret != 1 || !nmod_mat_mulmat_equal(Q2, QB))
            TEST_FUNCTION_FAIL("matrices of the kernel differ from the recurrence "
                    "(r %wd fam %d orders %d -> %d p %wu)\n", r, fam, (int) oa, (int) ob, p);
        if ((c = _gt_verify_mulmat(QB, GB, nb, ctxb)))
            TEST_FUNCTION_FAIL("kernel_mulmat: multiplication matrices (%d)\n", c);
        _gt_vec_clear(G, res->nlm, ctxb);

        /* B -> A */
        nmod_mat_multi_krylov_kernel_mulmat(res, QB, QB, oa, MOD_ORD_TOP, NULL);
        G = _gt_vec_init(res->nlm, ctxa);
        nmod_mat_multi_krylov_get_mpoly(G, res, ctxa);
        if (!_gt_equal_sets(G, res->nlm, GA, na, ctxa) || !nmod_mat_mulmat_equal(QA, QB))
            TEST_FUNCTION_FAIL("round trip\n");
        _gt_vec_clear(G, res->nlm, ctxa);

        nmod_mat_multi_krylov_clear(res);
        nmod_mat_mulmat_clear(QA);
        nmod_mat_mulmat_clear(QB);
        nmod_mat_mulmat_clear(Q2);
        _gt_vec_clear(F, nf, ctxa);
        _gt_vec_clear(Fb, nf, ctxb);
        _gt_vec_clear(GA, na, ctxa);
        _gt_vec_clear(GB, nb, ctxb);
        nmod_mpoly_ctx_clear(ctxa);
        nmod_mpoly_ctx_clear(ctxb);
    }

    TEST_FUNCTION_END(state);
}

/*
    Degenerate and invalid inputs: the ideal (1); one point; one variable
    (against the univariate kernel basis); not zero-dimensional; not
    reduced (zero polynomial, repeated element, element divisible by
    another, tail with a monomial which is not standard); not a Groebner
    basis (accepted; the matrices do not commute).
*/
TEST_FUNCTION_START(nmod_mpoly_groebner_degenerate, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), n, nc, i, k;
        ulong p = _gt_prime(state), e[8];
        ordering_t oa = _gt_ord(n_randint(state, 3)), ob = _gt_ord(n_randint(state, 3));
        nmod_mpoly_ctx_t ctxa, ctxb;
        nmod_mpoly_struct * G, * H, * F;
        nmod_mat_mulmat_t Q;
        int ret;

        nmod_mpoly_ctx_init(ctxa, r, oa, p);
        nmod_mpoly_ctx_init(ctxb, r, ob, p);
        nmod_mat_mulmat_init(Q);

        /* the ideal (1): any nonzero constant */
        H = _gt_vec_init(1, ctxa);
        nmod_mpoly_set_ui(H, 1 + n_randint(state, p - 1), ctxa);
        ret = nmod_mpoly_groebner_change_order(&G, &nc, H, 1, ctxb, ctxa);
        if (ret != 1 || nc != 1 || !nmod_mpoly_is_one(G, ctxb))
            TEST_FUNCTION_FAIL("ideal (1)\n");
        _gt_vec_clear(G, nc, ctxb);
        ret = nmod_mat_mulmat_set_mpoly_groebner(Q, H, 1, ctxa);
        if (ret != 1 || Q->D != 0 || Q->F->r != 1 || Q->F->c != 0)
            TEST_FUNCTION_FAIL("ideal (1): multiplication matrices\n");
        _gt_vec_clear(H, 1, ctxa);

        /* one point: X_k - a_k */
        H = _gt_vec_init(r, ctxa);
        F = _gt_vec_init(r, ctxb);
        for (k = 0; k < r; k++)
        {
            nmod_mpoly_gen(H + k, k, ctxa);
            nmod_mpoly_sub_ui(H + k, H + k, n_randint(state, p), ctxa);
            _gt_set_ctx(F + k, ctxb, H + k, ctxa);
        }
        _gt_sort_lm(F, r, ctxb);
        ret = nmod_mpoly_groebner_change_order(&G, &nc, H, r, ctxb, ctxa);
        if (ret != 1 || !_gt_equal_sets(G, nc, F, r, ctxb) || !_gt_is_monic_sorted(G, nc, ctxb))
            TEST_FUNCTION_FAIL("one point\n");
        _gt_vec_clear(G, nc, ctxb);
        _gt_vec_clear(F, r, ctxb);

        /* not zero-dimensional: a point without one of its equations */
        if (r > 1)
        {
            k = n_randint(state, r);
            nmod_mpoly_swap(H + k, H + r - 1, ctxa);
            ret = nmod_mpoly_groebner_change_order(&G, &nc, H, r - 1, ctxb, ctxa);
            if (ret != 0 || G != NULL || nc != 0)
                TEST_FUNCTION_FAIL("not zero-dimensional: %d\n", ret);
        }
        ret = nmod_mpoly_groebner_change_order(&G, &nc, H, 0, ctxb, ctxa);
        if (ret != 0)
            TEST_FUNCTION_FAIL("zero ideal: %d\n", ret);
        _gt_vec_clear(H, r, ctxa);

        /* a random reduced Groebner basis, and invalid variants */
        F = _gt_rand_ideal(&n, n_randint(state, 3), 12, ctxa, state);
        G = _gt_ref_groebner(&nc, F, n, ctxa);
        _gt_vec_clear(F, n, ctxa);
        H = _gt_vec_init(nc + 1, ctxa);
        for (i = 0; i < nc; i++)
            nmod_mpoly_set(H + i, G + i, ctxa);

        /* not zero-dimensional: without the power of a variable X_k (the
           other leading monomials may involve X_k) */
        if (r > 1 && nc > 1)
        {
            slong l, j = -1;
            k = n_randint(state, r);
            for (i = 0; i < nc && j < 0; i++)
            {
                nmod_mpoly_get_term_exp_ui(e, G + i, 0, ctxa);
                for (l = 0; l < r && (l == k || e[l] == 0); l++)
                    ;
                if (l == r)
                    j = i;
            }
            nmod_mpoly_swap(H + j, H + nc - 1, ctxa);
            if (nmod_mat_mulmat_set_mpoly_groebner(Q, H, nc - 1, ctxa) != 0)
                TEST_FUNCTION_FAIL("without a power of X_%wd: not rejected\n", k);
            nmod_mpoly_swap(H + j, H + nc - 1, ctxa);
        }
        if (r > 1)
        {
            /* X_0 X_1, X_0^2 (and each alone) */
            nmod_mpoly_struct * W = _gt_vec_init(2, ctxa);
            nmod_mpoly_gen(W + 1, 0, ctxa);
            nmod_mpoly_gen(W + 0, 1, ctxa);
            nmod_mpoly_mul(W + 0, W + 0, W + 1, ctxa);
            nmod_mpoly_mul(W + 1, W + 1, W + 1, ctxa);
            if (nmod_mat_mulmat_set_mpoly_groebner(Q, W, 2, ctxa) != 0
                    || nmod_mat_mulmat_set_mpoly_groebner(Q, W, 1, ctxa) != 0
                    || nmod_mat_mulmat_set_mpoly_groebner(Q, W + 1, 1, ctxa) != 0)
                TEST_FUNCTION_FAIL("X_0 X_1, X_0^2: not rejected\n");
            _gt_vec_clear(W, 2, ctxa);
        }

        /* zero polynomial */
        i = n_randint(state, nc + 1);
        nmod_mpoly_swap(H + i, H + nc, ctxa);
        if (nmod_mat_mulmat_set_mpoly_groebner(Q, H, nc + 1, ctxa) != -1)
            TEST_FUNCTION_FAIL("zero polynomial not rejected\n");
        nmod_mpoly_swap(H + i, H + nc, ctxa);

        /* repeated element (scaled) */
        nmod_mpoly_scalar_mul_ui(H + nc, G + n_randint(state, nc), 1 + n_randint(state, p - 1), ctxa);
        if (nmod_mat_mulmat_set_mpoly_groebner(Q, H, nc + 1, ctxa) != -1)
            TEST_FUNCTION_FAIL("repeated element not rejected\n");

        /* element divisible by another */
        nmod_mpoly_gen(H + nc, n_randint(state, r), ctxa);
        nmod_mpoly_mul(H + nc, H + nc, G + n_randint(state, nc), ctxa);
        if (nmod_mat_mulmat_set_mpoly_groebner(Q, H, nc + 1, ctxa) != -1)
            TEST_FUNCTION_FAIL("multiple of an element not rejected\n");

        /* tail not reduced: g_last + g_first (same leading monomial) */
        if (nc >= 2)
        {
            nmod_mpoly_add(H + nc - 1, H + nc - 1, H + 0, ctxa);
            if (nmod_mat_mulmat_set_mpoly_groebner(Q, H, nc, ctxa) != -1)
                TEST_FUNCTION_FAIL("tail not reduced not rejected\n");
            ret = nmod_mpoly_groebner_change_order(&F, &n, H, nc, ctxb, ctxa);
            if (ret != -1 || F != NULL || n != 0)
                TEST_FUNCTION_FAIL("tail not reduced not rejected (change of order)\n");
        }

        /* one variable: the minimal polynomial of the companion matrix */
        if (r == 1)
        {
            nmod_mat_t V;
            nmod_mat_struct M[1];
            nmod_poly_mat_t P;
            nmod_poly_t u;

            nmod_mat_mulmat_set_mpoly_groebner(Q, G, nc, ctxa);
            nmod_mat_init(V, 1, Q->D, p);
            nmod_mat_init(M, Q->D, Q->D, p);
            nmod_poly_mat_init(P, 1, 1, p);
            nmod_poly_init(u, p);
            if (Q->D > 0)
                nmod_mat_entry(V, 0, 0) = 1;
            nmod_mat_mulmat_get_dense(M, Q);
            nmod_poly_mat_krylov_kernel_basis(P, V, M, NULL, NULL);
            /* G[0] as a univariate polynomial */
            if (nc != 1 || !nmod_mpoly_get_nmod_poly(u, G, 0, ctxa)
                    || !nmod_poly_equal(u, nmod_poly_mat_entry(P, 0, 0)))
                TEST_FUNCTION_FAIL("one variable: against the univariate kernel basis\n");
            nmod_mat_clear(V);
            nmod_mat_clear(M);
            nmod_poly_mat_clear(P);
            nmod_poly_clear(u);
        }

        _gt_vec_clear(H, nc + 1, ctxa);
        _gt_vec_clear(G, nc, ctxa);
        nmod_mat_mulmat_clear(Q);
        nmod_mpoly_ctx_clear(ctxa);
        nmod_mpoly_ctx_clear(ctxb);
    }

    /* not a Groebner basis, with the structure of a reduced one:
       X0^2 + X1, X0 X1 - 1, X1^2 (DEGREVLEX; the ideal is (1)) */
    {
        nmod_mpoly_ctx_t ctx;
        nmod_mpoly_struct * H;
        nmod_mat_mulmat_t Q;
        nmod_mat_struct M[2];
        const char * vars[2] = {"x", "y"};
        slong nc;
        nmod_mpoly_struct * G;

        nmod_mpoly_ctx_init(ctx, 2, ORD_DEGREVLEX, 101);
        H = _gt_vec_init(3, ctx);
        nmod_mpoly_set_str_pretty(H + 0, "x^2 + y", vars, ctx);
        nmod_mpoly_set_str_pretty(H + 1, "x*y - 1", vars, ctx);
        nmod_mpoly_set_str_pretty(H + 2, "y^2", vars, ctx);
        nmod_mat_mulmat_init(Q);
        if (nmod_mat_mulmat_set_mpoly_groebner(Q, H, 3, ctx) != 1 || Q->D != 3)
            TEST_FUNCTION_FAIL("not a Groebner basis: structure\n");
        nmod_mat_init(M + 0, 3, 3, 101);
        nmod_mat_init(M + 1, 3, 3, 101);
        nmod_mat_mulmat_get_dense(M, Q);
        if (_gt_commute(M, 2))
            TEST_FUNCTION_FAIL("not a Groebner basis: the matrices commute\n");
        /* no failure, unspecified output */
        if (nmod_mpoly_groebner_change_order(&G, &nc, H, 3, ctx, ctx) != 1)
            TEST_FUNCTION_FAIL("not a Groebner basis: change of order\n");
        _gt_vec_clear(G, nc, ctx);
        nmod_mat_clear(M + 0);
        nmod_mat_clear(M + 1);
        nmod_mat_mulmat_clear(Q);
        _gt_vec_clear(H, 3, ctx);
        nmod_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}

/*
    Reduced Groebner bases with one coefficient of a tail changed: such a
    family H is accepted (it has the shape of a reduced Groebner basis);
    it is a Groebner basis if and only if its reduced Groebner basis
    (reference: FLINT's Buchberger algorithm) is H, if and only if the
    multiplication matrices commute (border basis criterion), and the
    randomized check agrees (0 within 40 calls if they do not commute,
    always 1 if they do).
*/
TEST_FUNCTION_START(nmod_mpoly_groebner_commutation, state)
{
    slong iter;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 4), nf, na, nb, j, t, k, u, nzero;
        int fam = n_randint(state, 6), isgb, comm;
        ulong p = _gt_prime(state), e[4];
        ordering_t oa = _gt_ord(n_randint(state, 3));
        nmod_mpoly_ctx_t ctx;
        nmod_mpoly_struct * F, * GA, * GB;
        nmod_mat_mulmat_t Q;
        nmod_mat_struct * M;

        nmod_mpoly_ctx_init(ctx, r, oa, p);
        if (fam < 3)
            F = _gt_rand_ideal(&nf, fam, (r <= 2) ? 20 : 10, ctx, state);
        else
            F = _gt_rand_kernel_ideal(&nf, fam - 3, 1 + n_randint(state, 16), ctx, state);
        GA = _gt_ref_groebner(&na, F, nf, ctx);
        nmod_mat_mulmat_init(Q);

        /* an element with a tail */
        for (u = 0, j = -1; u < na && j < 0; u++)
        {
            t = (u + n_randint(state, na)) % na;
            if (nmod_mpoly_length(GA + t, ctx) > 1)
                j = t;
        }

        if (j >= 0)
        {
            t = 1 + n_randint(state, nmod_mpoly_length(GA + j, ctx) - 1);
            nmod_mpoly_get_term_exp_ui(e, GA + j, t, ctx);
            nmod_mpoly_set_coeff_ui_ui(GA + j, nmod_add(nmod_mpoly_get_term_coeff_ui(GA + j,
                    t, ctx), 1 + n_randint(state, p - 1), ctx->mod), e, ctx);

            if (nmod_mat_mulmat_set_mpoly_groebner(Q, GA, na, ctx) != 1)
                TEST_FUNCTION_FAIL("changed tail: rejected\n");
            GB = _gt_ref_groebner(&nb, GA, na, ctx);
            isgb = _gt_equal_sets(GB, nb, GA, na, ctx);
            _gt_vec_clear(GB, nb, ctx);

            M = flint_malloc(r * sizeof(nmod_mat_struct));
            for (k = 0; k < r; k++)
                nmod_mat_init(M + k, Q->D, Q->D, p);
            nmod_mat_mulmat_get_dense(M, Q);
            comm = _gt_commute(M, r);
            for (k = 0; k < r; k++)
                nmod_mat_clear(M + k);
            flint_free(M);

            if (isgb != comm)
                TEST_FUNCTION_FAIL("Groebner basis %d, commuting matrices %d\n", isgb, comm);
            for (u = 0, nzero = 0; u < 40 && (comm || nzero == 0); u++)
                nzero += !nmod_mat_mulmat_probably_commute(Q, state);
            if ((comm && nzero != 0) || (!comm && nzero == 0))
                TEST_FUNCTION_FAIL("commutation check: %d %wd\n", comm, nzero);
        }

        nmod_mat_mulmat_clear(Q);
        _gt_vec_clear(F, nf, ctx);
        _gt_vec_clear(GA, na, ctx);
        nmod_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
