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
    Timings of the change of order of zero-dimensional ideals
    (nmod_mpoly_groebner_change_order) and of submodules of K[X]^m
    (nmod_mpoly_module_groebner_change_order), split into its three steps.

    Usage: p-groebner_change_order [bits] [scale]

    Inputs, for which the reduced Groebner basis for DEGREVLEX is known
    without a Groebner basis engine:
      - dense: X_k^d + (random dense polynomial of total degree < d), for
        0 <= k < r; the leading monomials X_k^d are pairwise coprime, so
        this is a Groebner basis for DEGREVLEX (reduced: the tails have
        degree < d), D = d^r; generic, shape position for LEX;
      - points: D random points, the reduced Groebner basis for DEGREVLEX
        of their ideal computed by the multivariate Krylov kernel for
        diagonal operators (not timed); shape position for LEX;
      - grid: D random points of the grid g^r, g = ceil(D^(1/r)) + 1
        (distinct, with repeated coordinates): not in shape position for
        LEX;
      - module: the submodule of K[X]^2 of the (p_0, p_1) such that
        f_0(a) p_0(a) + f_1(a) p_1(a) = 0 at D random points a, for random
        values f_0(a), f_1(a), as for points (DEGREVLEX, TOP, no shift);
        changed to LEX with POT, then back.
    Change of order DEGREVLEX -> LEX, then LEX -> DEGREVLEX (back). Times
    in seconds (one run if it takes at least 0.1 s, otherwise the mean of
    repeated runs; r = 2 and 3 variables, D up to 1024 times scale^r for
    dense, scale for the others): build = multiplication matrices from the
    Groebner basis (staircase and border recurrence,
    nmod_mat_mulmat_set_mpoly_groebner, or _module_groebner), kernel =
    multivariate Krylov kernel with these mosaic companion operators and F
    the coordinates of eps_0, ..., eps_{m-1} (nmod_mat_multi_krylov_kernel_mulmat,
    without the output matrices), conv = conversion to polynomials
    (nmod_mat_multi_krylov_get_mpoly), total = the public function, which
    forms only the top rows that the kernel uses (so that it can take less
    than build + kernel + conv); formed = the normal forms of the border
    which it forms (read in the basis + by the recurrence) out of the
    monomials of the border, and the variables whose matrix it fills; rec =
    the multiplication matrices in the new basis by the border recurrence on
    the new Groebner basis in compact form (_nmod_mat_mulmat_set_staircase
    and _set_border, what nmod_mat_multi_krylov_kernel_mulmat does when they
    are asked for); dense = the same kernel with the D x D matrices given
    dense, for comparison (only for D <= 1100). Also: D, the number of
    elements in and out, the number of chains of each variable in the input
    basis. Default: 60-bit prime, scale 1.
*/

#include <stdlib.h>
#include <string.h>
#include <flint/profiler.h>
#include <flint/ulong_extras.h>
#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_mpoly.h>
#include "nmod_mpoly_extra/impl.h"

/* time of code in seconds: one run, or the mean of repeated runs until
   0.1 s (FLINT's timer has a resolution of 1 ms) */
#define TIME_IT(res, code)                                  \
    do {                                                    \
        timeit_t _t;                                        \
        slong _reps = 1;                                    \
        while (1)                                           \
        {                                                   \
            slong _i;                                       \
            timeit_start(_t);                               \
            for (_i = 0; _i < _reps; _i++) { code; }        \
            timeit_stop(_t);                                \
            if (_t->wall >= 100) break;                     \
            _reps *= (_t->wall < 10) ? 10 : 2;              \
        }                                                   \
        (res) = 0.001 * _t->wall / _reps;                   \
    } while (0)

static nmod_mpoly_struct *
_vec_init(slong n, const nmod_mpoly_ctx_t ctx)
{
    slong i;
    nmod_mpoly_struct * G = flint_malloc((n + 1) * sizeof(nmod_mpoly_struct));
    for (i = 0; i < n; i++)
        nmod_mpoly_init(G + i, ctx);
    return G;
}

static void
_vec_clear(nmod_mpoly_struct * G, slong n, const nmod_mpoly_ctx_t ctx)
{
    slong i;
    for (i = 0; i < n; i++)
        nmod_mpoly_clear(G + i, ctx);
    flint_free(G);
}

/* dense family: X_k^d + random terms of total degree < d */
static nmod_mpoly_struct *
_dense(slong * n, slong d, const nmod_mpoly_ctx_t ctx, flint_rand_t st)
{
    slong r = ctx->minfo->nvars, k, j;
    ulong * a = flint_calloc(r + 1, sizeof(ulong));
    nmod_mpoly_struct * G = _vec_init(r, ctx);

    for (k = 0; k < r; k++)
    {
        slong tot = 0;

        for (j = 0; j < r; j++)
            a[j] = 0;
        while (1)
        {
            if (tot < d)
                nmod_mpoly_push_term_ui_ui(G + k, n_randint(st, ctx->mod.n), a, ctx);
            for (j = r - 1; j >= 0; j--)
            {
                if ((slong) a[j] + 1 < d)
                {
                    a[j]++;
                    tot++;
                    break;
                }
                tot -= a[j];
                a[j] = 0;
            }
            if (j < 0)
                break;
        }
        for (j = 0; j < r; j++)
            a[j] = (j == k) ? d : 0;
        nmod_mpoly_push_term_ui_ui(G + k, 1, a, ctx);
        nmod_mpoly_sort_terms(G + k, ctx);
        nmod_mpoly_combine_like_terms(G + k, ctx);
    }

    flint_free(a);
    *n = r;
    return G;
}

/* points (grid = 0: random coordinates; grid = 1: distinct points of
   the grid g^r): reduced Groebner basis of their ideal (m = 1), or of
   the module of the syzygies of m random rows of values (m > 1), for the
   order of ctx with TOP and no shift, by the kernel with diagonal
   operators */
static nmod_mpoly_struct *
_points(slong * n, slong D, int grid, slong m, const nmod_mpoly_ctx_t ctx,
        flint_rand_t st)
{
    slong r = ctx->minfo->nvars, k, i, g = 2;
    nn_ptr * pts = flint_malloc(r * sizeof(nn_ptr));
    _nmod_mat_krylov_op_struct * ops = flint_malloc(r * sizeof(_nmod_mat_krylov_op_struct));
    _nmod_mat_multi_krylov_order_t O;
    nmod_mat_multi_krylov_t res;
    nmod_mat_t F;
    nmod_mpoly_struct * G;

    while (n_pow(g - 1, r) < (ulong) D)
        g++;

    for (k = 0; k < r; k++)
        pts[k] = _nmod_vec_init(D);

    for (i = 0; i < D; i++)
    {
        int fresh = 0;
        while (!fresh)
        {
            slong j;
            for (k = 0; k < r; k++)
                pts[k][i] = grid ? n_randint(st, g) : n_randint(st, ctx->mod.n);
            fresh = 1;
            for (j = 0; j < i && fresh; j++)
            {
                for (k = 0; k < r && pts[k][i] == pts[k][j]; k++)
                    ;
                fresh = (k < r);
            }
        }
    }

    for (k = 0; k < r; k++)
        _nmod_mat_krylov_op_init_jordan(ops + k, pts[k], NULL, D, ctx->mod);
    nmod_mat_init(F, m, D, ctx->mod.n);
    for (i = 0; i < D; i++)
        nmod_mat_entry(F, 0, i) = (m == 1) ? 1 : n_randint(st, ctx->mod.n);
    for (k = 1; k < m; k++)
        for (i = 0; i < D; i++)
            nmod_mat_entry(F, k, i) = n_randint(st, ctx->mod.n);
    _nmod_mat_multi_krylov_order_init(O, ctx->minfo->ord, r, m, MOD_ORD_TOP, NULL);
    nmod_mat_multi_krylov_init(res);
    _nmod_mat_multi_krylov_iter(res, F, ops, O, 1, 0, 0, 1, NULL);
    *n = res->nlm;
    G = _vec_init(res->nlm * m, ctx);
    nmod_mat_multi_krylov_get_mpoly(G, res, ctx);

    nmod_mat_multi_krylov_clear(res);
    _nmod_mat_multi_krylov_order_clear(O);
    nmod_mat_clear(F);
    for (k = 0; k < r; k++)
    {
        _nmod_mat_krylov_op_clear(ops + k);
        _nmod_vec_clear(pts[k]);
    }
    flint_free(ops);
    flint_free(pts);
    return G;
}

static const char *
_ordname(ordering_t o, module_ordering_t mord, slong m)
{
    if (m > 1 && mord == MOD_ORD_POT)
        return (o == ORD_LEX) ? "lexP" : (o == ORD_DEGLEX) ? "dlxP" : "drlP";
    return (o == ORD_LEX) ? "lex" : (o == ORD_DEGLEX) ? "dlex" : "drl";
}

/* what the change of order Gin (ctxin, mordin) -> ctx, mord (no shifts)
   forms, by its internal steps: normal forms read in the basis (*nread)
   and by the recurrence (*nrec), monomials of the border (*nbd),
   variables filled (*nfull) */
static void
_formed(slong * nread, slong * nrec, slong * nbd, slong * nfull,
        const nmod_mpoly_struct * Gin, slong nin, slong m,
        module_ordering_t mord, module_ordering_t mordin,
        const nmod_mpoly_ctx_t ctx, const nmod_mpoly_ctx_t ctxin)
{
    slong r = ctx->minfo->nvars;
    slong * lexp = flint_malloc((nin * r + 1) * sizeof(slong));
    slong * lpos = flint_malloc((nin + 1) * sizeof(slong));
    nmod_mat_mulmat_t Q;
    nmod_mat_t N;
    nmod_mat_multi_krylov_t res;
    _nmod_mat_multi_krylov_order_t Oin, O;
    _nmod_mat_mulmat_lazy_t L;

    _nmod_mat_multi_krylov_order_init(Oin, ctxin->minfo->ord, r, m, mordin, NULL);
    _nmod_mat_multi_krylov_order_init(O, ctx->minfo->ord, r, m, mord, NULL);
    nmod_mat_mulmat_init(Q);
    nmod_mat_init(N, 0, 0, ctx->mod.n);
    nmod_mat_multi_krylov_init(res);
    if (_nmod_mat_mulmat_staircase_mpoly(Q, lexp, lpos, N, Gin, nin, Oin, ctxin) != 1)
        flint_abort();
    _nmod_mat_mulmat_lazy_init(L, Q, lexp, lpos, nin, N);
    _nmod_mat_multi_krylov_iter(res, Q->F, L->ops, O, 1,
            _NMOD_MAT_KRYLOV_KERNEL_AUTO, 0, 1, NULL);
    *nread = L->nread;
    *nrec = L->nrec;
    *nbd = L->nbd;
    *nfull = L->nfull;
    _nmod_mat_mulmat_lazy_clear(L);
    nmod_mat_multi_krylov_clear(res);
    nmod_mat_clear(N);
    nmod_mat_mulmat_clear(Q);
    _nmod_mat_multi_krylov_order_clear(Oin);
    _nmod_mat_multi_krylov_order_clear(O);
    flint_free(lexp);
    flint_free(lpos);
}

/* one change of order, Gin (ctxin, mordin) -> order of ctx with mord (no
   shifts; m = 1: the ideal functions); returns the output in *Gout,
   *nout */
static void
_run(nmod_mpoly_struct ** Gout, slong * nout, const char * fam,
        const nmod_mpoly_struct * Gin, slong nin, slong m,
        module_ordering_t mord, module_ordering_t mordin,
        const nmod_mpoly_ctx_t ctx, const nmod_mpoly_ctx_t ctxin)
{
    slong r = ctx->minfo->nvars, k, D, nread, nrec, nbd, nfull;
    double tb, tk, tc, tt, trec, tdense = -1.0;
    nmod_mat_mulmat_t Q, Q2, Q3;
    nmod_mat_multi_krylov_t res;
    nmod_mpoly_struct * G;
    _nmod_mat_multi_krylov_order_t O;
    char chains[256];
    int ret;

    nmod_mat_mulmat_init(Q);
    nmod_mat_mulmat_init(Q2);
    nmod_mat_mulmat_init(Q3);
    nmod_mat_multi_krylov_init(res);

    if (m == 1)
        TIME_IT(tb, ret = nmod_mat_mulmat_set_mpoly_groebner(Q, Gin, nin, ctxin));
    else
        TIME_IT(tb, ret = nmod_mat_mulmat_set_mpoly_module_groebner(Q, Gin, nin, m,
                    mordin, NULL, ctxin));
    if (ret != 1)
    {
        flint_printf("input rejected (%d)\n", ret);
        flint_abort();
    }
    D = Q->D;

    TIME_IT(tk, nmod_mat_multi_krylov_kernel_mulmat(res, NULL, Q, ctx->minfo->ord, mord, NULL));

    G = _vec_init(res->nlm * m, ctx);
    TIME_IT(tc, nmod_mat_multi_krylov_get_mpoly(G, res, ctx));
    _vec_clear(G, res->nlm * m, ctx);

    if (m == 1)
        TIME_IT(tt, if (*Gout != NULL) _vec_clear(*Gout, *nout, ctx);
                    nmod_mpoly_groebner_change_order(Gout, nout, Gin, nin, ctx, ctxin));
    else
        TIME_IT(tt, if (*Gout != NULL) _vec_clear(*Gout, *nout * m, ctx);
                    nmod_mpoly_module_groebner_change_order(Gout, nout, Gin, nin, m,
                        mord, NULL, mordin, NULL, ctx, ctxin));

    /* multiplication matrices in the new basis, by the recurrence (as
       nmod_mat_multi_krylov_kernel_mulmat with Qout) */
    _nmod_mat_multi_krylov_order_init(O, ctx->minfo->ord, r, m, mord, NULL);
    TIME_IT(trec, _nmod_mat_mulmat_set_staircase(Q3, res->lexp, res->lpos, res->nlm, O, ctx->mod);
                  _nmod_mat_mulmat_set_border(Q3, res->lexp, res->lpos, res->nlm, res->R, O));
    _nmod_mat_multi_krylov_order_clear(O);
    nmod_mat_multi_krylov_kernel_mulmat(res, Q2, Q, ctx->minfo->ord, mord, NULL);
    if (!nmod_mat_mulmat_equal(Q2, Q3))
    {
        flint_printf("recurrence: not the matrices of the kernel\n");
        flint_abort();
    }

    if (D <= 1100)
    {
        nmod_mat_struct * M = flint_malloc(r * sizeof(nmod_mat_struct));
        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, ctx->mod.n);
        nmod_mat_mulmat_get_dense(M, Q);
        TIME_IT(tdense, nmod_mat_multi_krylov_kernel(res, Q->F, M, r, ctx->minfo->ord, mord, NULL));
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        flint_free(M);
    }

    _formed(&nread, &nrec, &nbd, &nfull, Gin, nin, m, mord, mordin, ctx, ctxin);

    chains[0] = '\0';
    for (k = 0; k < r; k++)
        flint_sprintf(chains + strlen(chains), "%s%wd", k ? "," : "", Q->nchains[k]);

    flint_printf("%-6s r=%wd %4s->%-4s D=%5wd in=%5wd out=%5wd chains=%-14s "
                 "build %8.4f kernel %8.4f conv %8.4f total %8.4f | formed %5wd+%-5wd/%5wd "
                 "full %wd | rec %8.4f | dense ",
                 fam, r, _ordname(ctxin->minfo->ord, mordin, m),
                 _ordname(ctx->minfo->ord, mord, m), D, nin, *nout, chains,
                 tb, tk, tc, tt, nread, nrec, nbd, nfull, trec);
    if (tdense >= 0)
        flint_printf("%8.4f\n", tdense);
    else
        flint_printf("       -\n");
    fflush(stdout);

    nmod_mat_multi_krylov_clear(res);
    nmod_mat_mulmat_clear(Q);
    nmod_mat_mulmat_clear(Q2);
    nmod_mat_mulmat_clear(Q3);
}

/* DEGREVLEX (TOP) -> LEX (POT for modules) -> DEGREVLEX (TOP) */
static void
_both_ways(const char * fam, const nmod_mpoly_struct * G, slong n, slong m,
        const nmod_mpoly_ctx_t drl, const nmod_mpoly_ctx_t lex)
{
    nmod_mpoly_struct * L = NULL, * B = NULL;
    slong nl = 0, nb = 0;
    module_ordering_t ml = (m == 1) ? MOD_ORD_TOP : MOD_ORD_POT;

    _run(&L, &nl, fam, G, n, m, ml, MOD_ORD_TOP, lex, drl);
    _run(&B, &nb, fam, L, nl, m, MOD_ORD_TOP, ml, drl, lex);
    _vec_clear(L, nl * m, lex);
    _vec_clear(B, nb * m, drl);
}

int
main(int argc, char ** argv)
{
    slong bits = (argc > 1) ? atol(argv[1]) : 60;
    slong scale = (argc > 2) ? atol(argv[2]) : 1;
    slong r, i, n;
    ulong p;
    flint_rand_t st;

    flint_rand_init(st);
    p = n_randprime(st, bits, 1);
    flint_printf("p-groebner_change_order: %wd-bit prime %wu, scale %wd\n", bits, p, scale);

    for (r = 2; r <= 3; r++)
    {
        nmod_mpoly_ctx_t drl, lex;
        slong dd2[3] = {16, 23, 32}, dd3[3] = {6, 8, 10};
        slong pp[3] = {256, 512, 1024};

        nmod_mpoly_ctx_init(drl, r, ORD_DEGREVLEX, p);
        nmod_mpoly_ctx_init(lex, r, ORD_LEX, p);

        for (i = 0; i < 3; i++)
        {
            slong d = ((r == 2) ? dd2[i] : dd3[i]) * scale;
            nmod_mpoly_struct * G = _dense(&n, d, drl, st);
            _both_ways("dense", G, n, 1, drl, lex);
            _vec_clear(G, n, drl);
        }

        for (i = 0; i < 3; i++)
        {
            nmod_mpoly_struct * G = _points(&n, pp[i] * scale, 0, 1, drl, st);
            _both_ways("points", G, n, 1, drl, lex);
            _vec_clear(G, n, drl);
        }

        for (i = 0; i < 3; i++)
        {
            nmod_mpoly_struct * G = _points(&n, pp[i] * scale, 1, 1, drl, st);
            _both_ways("grid", G, n, 1, drl, lex);
            _vec_clear(G, n, drl);
        }

        nmod_mpoly_ctx_clear(drl);
        nmod_mpoly_ctx_clear(lex);
    }

    /* modules, after the ideals (same random instances for the ideals
       with or without them) */
    for (r = 2; r <= 3; r++)
    {
        nmod_mpoly_ctx_t drl, lex;
        slong pp[3] = {256, 512, 1024};

        nmod_mpoly_ctx_init(drl, r, ORD_DEGREVLEX, p);
        nmod_mpoly_ctx_init(lex, r, ORD_LEX, p);

        for (i = 0; i < 3; i++)
        {
            nmod_mpoly_struct * G = _points(&n, pp[i] * scale, 0, 2, drl, st);
            _both_ways("module", G, n, 2, drl, lex);
            _vec_clear(G, 2 * n, drl);
        }

        nmod_mpoly_ctx_clear(drl);
        nmod_mpoly_ctx_clear(lex);
    }

    flint_rand_clear(st);
    flint_cleanup_master();
    return 0;
}
