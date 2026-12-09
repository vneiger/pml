/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_MPOLY_EXTRA_GROEBNER_TEST_UTILS_H
#define NMOD_MPOLY_EXTRA_GROEBNER_TEST_UTILS_H

/*
    Helpers of the tests of nmod_mpoly_extra: random zero-dimensional
    ideals, the reference reduced Groebner bases (FLINT's Buchberger
    algorithm over fmpz_mod_mpoly, then its autoreduction), comparisons;
    random points and the dimension of the quotient for points with
    multiplicities; random module orders; univariate polynomial matrices
    as elements.
*/

#include <string.h>
#include <flint/ulong_extras.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include <flint/nmod_mpoly.h>
#include <flint/fmpz_mod_mpoly.h>
#include "nmod_mat_extra/multi_krylov_impl.h"
#include "nmod_mpoly_extra.h"

static ordering_t
_gt_ord(int o)
{
    return (o == 0) ? ORD_LEX : (o == 1) ? ORD_DEGLEX : ORD_DEGREVLEX;
}

static ulong
_gt_prime(flint_rand_t st)
{
    switch (n_randint(st, 7))
    {
        case 0: return n_randint(st, 2) ? 2 : 3;
        case 1: return 7;
        case 2: return 101;
        case 3: return n_randprime(st, 30, 1);
        case 4: return n_randprime(st, 50, 1);
        case 5: return n_randprime(st, 60 + n_randint(st, 4), 1);
        default: return n_randprime(st, 64, 1);
    }
}

/* ------------------------------------------------------------------ */
/* polynomial lists                                                   */
/* ------------------------------------------------------------------ */

static nmod_mpoly_struct *
_gt_vec_init(slong n, const nmod_mpoly_ctx_t ctx)
{
    slong i;
    nmod_mpoly_struct * G = flint_malloc((n + 1) * sizeof(nmod_mpoly_struct));
    for (i = 0; i < n; i++)
        nmod_mpoly_init(G + i, ctx);
    return G;
}

static void
_gt_vec_clear(nmod_mpoly_struct * G, slong n, const nmod_mpoly_ctx_t ctx)
{
    slong i;
    for (i = 0; i < n; i++)
        nmod_mpoly_clear(G + i, ctx);
    flint_free(G);
}

/* sign of LM(A) - LM(B) for the order of ctx (A, B nonzero), through
   FLINT's comparison of monomials */
static int
_gt_lm_cmp(const nmod_mpoly_t A, const nmod_mpoly_t B, const nmod_mpoly_ctx_t ctx)
{
    slong r = ctx->minfo->nvars;
    ulong * e = flint_malloc((r + 1) * sizeof(ulong));
    nmod_mpoly_t a, b;
    int c;

    nmod_mpoly_init(a, ctx);
    nmod_mpoly_init(b, ctx);
    nmod_mpoly_get_term_exp_ui(e, A, 0, ctx);
    nmod_mpoly_set_coeff_ui_ui(a, 1, e, ctx);
    nmod_mpoly_get_term_exp_ui(e, B, 0, ctx);
    nmod_mpoly_set_coeff_ui_ui(b, 1, e, ctx);
    c = nmod_mpoly_cmp(a, b, ctx);
    nmod_mpoly_clear(a, ctx);
    nmod_mpoly_clear(b, ctx);
    flint_free(e);
    return c;
}

/* insertion sort by increasing leading monomial */
static void
_gt_sort_lm(nmod_mpoly_struct * G, slong n, const nmod_mpoly_ctx_t ctx)
{
    slong i, j;
    for (i = 1; i < n; i++)
        for (j = i; j > 0 && _gt_lm_cmp(G + j - 1, G + j, ctx) > 0; j--)
            nmod_mpoly_swap(G + j - 1, G + j, ctx);
}

/* 1 if the n polynomials G (in ctx) are nonzero, monic and sorted by
   strictly increasing leading monomial */
static int
_gt_is_monic_sorted(const nmod_mpoly_struct * G, slong n, const nmod_mpoly_ctx_t ctx)
{
    slong i;
    for (i = 0; i < n; i++)
    {
        if (nmod_mpoly_is_zero(G + i, ctx) || nmod_mpoly_get_term_coeff_ui(G + i, 0, ctx) != 1)
            return 0;
        if (i > 0 && _gt_lm_cmp(G + i - 1, G + i, ctx) >= 0)
            return 0;
    }
    return 1;
}

/* A (context actx) = B (context bctx, same variables and modulus) */
static void
_gt_set_ctx(nmod_mpoly_t A, const nmod_mpoly_ctx_t actx, const nmod_mpoly_t B,
        const nmod_mpoly_ctx_t bctx)
{
    slong i, r = bctx->minfo->nvars;
    ulong * e = flint_malloc((r + 1) * sizeof(ulong));

    nmod_mpoly_zero(A, actx);
    for (i = 0; i < nmod_mpoly_length(B, bctx); i++)
    {
        nmod_mpoly_get_term_exp_ui(e, B, i, bctx);
        nmod_mpoly_push_term_ui_ui(A, nmod_mpoly_get_term_coeff_ui(B, i, bctx), e, actx);
    }
    nmod_mpoly_sort_terms(A, actx);
    flint_free(e);
}

/* 1 if the lists are equal as sets (each one without repetition) */
static int
_gt_equal_sets(const nmod_mpoly_struct * A, slong na, const nmod_mpoly_struct * B,
        slong nb, const nmod_mpoly_ctx_t ctx)
{
    slong i, j;

    if (na != nb)
        return 0;
    for (i = 0; i < na; i++)
    {
        for (j = 0; j < nb && !nmod_mpoly_equal(A + i, B + j, ctx); j++)
            ;
        if (j == nb)
            return 0;
    }
    return 1;
}

/* 1 if the r dense matrices commute */
static int
_gt_commute(const nmod_mat_struct * M, slong r)
{
    slong j, k, D = M->r;
    int ok = 1;
    nmod_mat_t A, B;

    nmod_mat_init(A, D, D, M->mod.n);
    nmod_mat_init(B, D, D, M->mod.n);
    for (j = 0; j < r && ok; j++)
        for (k = j + 1; k < r && ok; k++)
        {
            nmod_mat_mul(A, M + j, M + k);
            nmod_mat_mul(B, M + k, M + j);
            ok = nmod_mat_equal(A, B);
        }
    nmod_mat_clear(A);
    nmod_mat_clear(B);
    return ok;
}

/* ------------------------------------------------------------------ */
/* reference: FLINT's Buchberger algorithm over fmpz_mod_mpoly        */
/* ------------------------------------------------------------------ */

static void
_gt_to_fmpz_mod(fmpz_mod_mpoly_t A, const nmod_mpoly_t B,
        const fmpz_mod_mpoly_ctx_t actx, const nmod_mpoly_ctx_t ctx)
{
    slong i, r = ctx->minfo->nvars;
    ulong * e = flint_malloc((r + 1) * sizeof(ulong));

    fmpz_mod_mpoly_zero(A, actx);
    for (i = 0; i < nmod_mpoly_length(B, ctx); i++)
    {
        nmod_mpoly_get_term_exp_ui(e, B, i, ctx);
        fmpz_mod_mpoly_push_term_ui_ui(A, nmod_mpoly_get_term_coeff_ui(B, i, ctx), e, actx);
    }
    fmpz_mod_mpoly_sort_terms(A, actx);
    flint_free(e);
}

static void
_gt_from_fmpz_mod(nmod_mpoly_t A, const fmpz_mod_mpoly_t B,
        const nmod_mpoly_ctx_t ctx, const fmpz_mod_mpoly_ctx_t actx)
{
    slong i, r = ctx->minfo->nvars;
    ulong * e = flint_malloc((r + 1) * sizeof(ulong));
    fmpz_t c;

    fmpz_init(c);
    nmod_mpoly_zero(A, ctx);
    for (i = 0; i < fmpz_mod_mpoly_length(B, actx); i++)
    {
        fmpz_mod_mpoly_get_term_exp_ui(e, B, i, actx);
        fmpz_mod_mpoly_get_term_coeff_fmpz(c, B, i, actx);
        nmod_mpoly_push_term_ui_ui(A, fmpz_get_ui(c), e, ctx);
    }
    nmod_mpoly_sort_terms(A, ctx);
    fmpz_clear(c);
    flint_free(e);
}

/* reduced Groebner basis of the ideal of the n polynomials F, for the
   order of ctx, monic, sorted by increasing leading monomial */
static nmod_mpoly_struct *
_gt_ref_groebner(slong * len, const nmod_mpoly_struct * F, slong n,
        const nmod_mpoly_ctx_t ctx)
{
    slong i, r = ctx->minfo->nvars;
    fmpz_t p;
    fmpz_mod_mpoly_ctx_t actx;
    fmpz_mod_mpoly_vec_t A, B, H;
    nmod_mpoly_struct * G;

    fmpz_init_set_ui(p, ctx->mod.n);
    fmpz_mod_mpoly_ctx_init(actx, r, ctx->minfo->ord, p);
    fmpz_mod_mpoly_vec_init(A, n, actx);
    fmpz_mod_mpoly_vec_init(B, 0, actx);
    fmpz_mod_mpoly_vec_init(H, 0, actx);
    for (i = 0; i < n; i++)
        _gt_to_fmpz_mod(fmpz_mod_mpoly_vec_entry(A, i), F + i, actx, ctx);
    fmpz_mod_mpoly_buchberger_naive(B, A, actx);
    fmpz_mod_mpoly_vec_autoreduction_groebner(H, B, actx);

    *len = H->length;
    G = _gt_vec_init(H->length, ctx);
    for (i = 0; i < H->length; i++)
        _gt_from_fmpz_mod(G + i, fmpz_mod_mpoly_vec_entry(H, i), ctx, actx);
    _gt_sort_lm(G, *len, ctx);

    fmpz_mod_mpoly_vec_clear(A, actx);
    fmpz_mod_mpoly_vec_clear(B, actx);
    fmpz_mod_mpoly_vec_clear(H, actx);
    fmpz_mod_mpoly_ctx_clear(actx);
    fmpz_clear(p);
    return G;
}

/* ------------------------------------------------------------------ */
/* random zero-dimensional ideals                                     */
/* ------------------------------------------------------------------ */

/* d[0..r) >= 1 with product at most Dmax (Dmax >= 1) */
static void
_gt_rand_degs(slong * d, slong r, slong Dmax, flint_rand_t st)
{
    slong k, prod = 1;
    for (k = 0; k < r; k++)
        d[k] = 1;
    for (k = 0; k < 4 * r; k++)
    {
        slong j = n_randint(st, r);
        if (prod / d[j] * (d[j] + 1) <= Dmax)
        {
            prod = prod / d[j] * (d[j] + 1);
            d[j]++;
        }
    }
}

/* adds c X^a to A for each a in the box d (a_j < d_j) with a_j = 0 for
   j < k0 and |a| < dmax, with probability about 1/2 */
static void
_gt_add_rand_terms(nmod_mpoly_t A, const slong * d, slong k0, slong dmax,
        const nmod_mpoly_ctx_t ctx, flint_rand_t st)
{
    slong r = ctx->minfo->nvars, k, tot = 0;
    ulong * a = flint_calloc(r + 1, sizeof(ulong));

    while (1)
    {
        if (tot < dmax && n_randint(st, 2))
            nmod_mpoly_set_coeff_ui_ui(A, nmod_add(nmod_mpoly_get_coeff_ui_ui(A, a, ctx),
                        n_randint(st, ctx->mod.n), ctx->mod), a, ctx);
        /* next a */
        for (k = r - 1; k >= k0; k--)
        {
            if ((slong) a[k] + 1 < d[k])
            {
                a[k]++;
                tot++;
                break;
            }
            tot -= a[k];
            a[k] = 0;
        }
        if (k < k0)
            break;
    }
    flint_free(a);
}

/*
    Generators of a zero-dimensional ideal, n of them (returned), kind:
    0: triangular, X_k^d_k + terms in X_k, ..., X_{r-1} (a reduced
    Groebner basis for LEX); 1: X_k^d_k + terms of total degree < d_k in
    the box d (a reduced Groebner basis for DEGLEX and DEGREVLEX);
    2: the same, plus a few products of random polynomials by them.
*/
static nmod_mpoly_struct *
_gt_rand_ideal(slong * n, int kind, slong Dmax, const nmod_mpoly_ctx_t ctx,
        flint_rand_t st)
{
    slong r = ctx->minfo->nvars, k, d[64];
    ulong e[64];
    nmod_mpoly_struct * G;

    _gt_rand_degs(d, r, Dmax, st);
    *n = r + ((kind == 2) ? 1 + n_randint(st, 2) : 0);
    G = _gt_vec_init(*n, ctx);
    for (k = 0; k < r; k++)
    {
        slong j;
        for (j = 0; j < r; j++)
            e[j] = 0;
        e[k] = d[k];
        nmod_mpoly_set_coeff_ui_ui(G + k, 1, e, ctx);
        if (kind == 0)
            _gt_add_rand_terms(G + k, d, k, WORD_MAX, ctx, st);
        else
            _gt_add_rand_terms(G + k, d, 0, d[k], ctx, st);
    }
    for (k = r; k < *n; k++)
    {
        nmod_mpoly_t a;
        nmod_mpoly_init(a, ctx);
        nmod_mpoly_randtest_bound(a, st, 3, 2, ctx);
        nmod_mpoly_mul(G + k, a, G + n_randint(st, r), ctx);
        nmod_mpoly_randtest_bound(a, st, 3, 2, ctx);
        nmod_mpoly_mul(a, a, G + n_randint(st, r), ctx);
        nmod_mpoly_add(G + k, G + k, a, ctx);
        nmod_mpoly_clear(a, ctx);
    }
    return G;
}

/*
    Commuting D x D matrices M_0, ..., M_{r-1} and F (m x D): for m = 1,
    the annihilator of F is a zero-dimensional ideal. kind 0: points
    (diagonal, coordinates in a set of size g, so that some points share
    coordinates or coincide), with the first row of F all ones (the ideal
    of the distinct points); 1: points with multiplicities, block diagonal
    with blocks x_k I + N_k(Z), Z the nilpotent shift of the block and N_k
    without constant term, conjugated by a random matrix; 2: polynomials
    in one random matrix (cyclic). The other rows of F are random.
*/
static void
_gt_rand_matrices(nmod_mat_struct * M, nmod_mat_t F, int kind, slong r,
        flint_rand_t st)
{
    slong D = F->c, k, i, j, b, s;
    ulong p = F->mod.n;

    for (k = 0; k < r; k++)
        nmod_mat_zero(M + k);

    for (i = 0; i < F->r; i++)
        for (j = 0; j < D; j++)
            nmod_mat_entry(F, i, j) = n_randint(st, p);

    if (kind == 0)
    {
        ulong g = 1 + n_randint(st, FLINT_MIN(p, (ulong) D + 2));
        for (i = 0; i < D; i++)
        {
            for (k = 0; k < r; k++)
                nmod_mat_entry(M + k, i, i) = n_randint(st, g);
            nmod_mat_entry(F, 0, i) = 1;
        }
        return;
    }

    if (kind == 1)
    {
        nmod_mat_t P, Pi, T;

        for (b = 0; b < D; b += s)
        {
            s = 1 + n_randint(st, FLINT_MIN(4, D - b));
            for (k = 0; k < r; k++)
            {
                ulong x = n_randint(st, p);
                ulong c[4];
                slong t;
                for (t = 1; t < s; t++)
                    c[t] = n_randint(st, p);
                for (i = 0; i < s; i++)
                {
                    nmod_mat_entry(M + k, b + i, b + i) = x;
                    for (t = 1; i + t < s; t++)
                        nmod_mat_entry(M + k, b + i, b + i + t) = c[t];
                }
            }
        }
        nmod_mat_init(P, D, D, p);
        nmod_mat_init(Pi, D, D, p);
        nmod_mat_init(T, D, D, p);
        do
            nmod_mat_randfull(P, st);
        while (!nmod_mat_inv(Pi, P));
        for (k = 0; k < r; k++)
        {
            nmod_mat_mul(T, Pi, M + k);
            nmod_mat_mul(M + k, T, P);
        }
        nmod_mat_clear(P);
        nmod_mat_clear(Pi);
        nmod_mat_clear(T);
    }
    else
    {
        nmod_mat_t A, Pw;
        nmod_mat_init(A, D, D, p);
        nmod_mat_init(Pw, D, D, p);
        nmod_mat_randfull(A, st);
        for (k = 0; k < r; k++)
        {
            nmod_mat_one(Pw);
            for (j = 0; j < 3; j++)
            {
                nmod_mat_scalar_addmul_ui(M + k, M + k, Pw, n_randint(st, p));
                nmod_mat_mul(Pw, Pw, A);
            }
        }
        nmod_mat_clear(A);
        nmod_mat_clear(Pw);
    }
}

/*
    Reduced Groebner basis of the annihilator of a random F for random
    commuting matrices (see _gt_rand_matrices), for the order of ctx, by
    the multivariate Krylov kernel; D: dimension of the matrices.
*/
static nmod_mpoly_struct *
_gt_rand_kernel_ideal(slong * n, int kind, slong D, const nmod_mpoly_ctx_t ctx,
        flint_rand_t st)
{
    slong r = ctx->minfo->nvars, k;
    nmod_mat_struct * M = flint_malloc(r * sizeof(nmod_mat_struct));
    nmod_mat_t F;
    nmod_mat_multi_krylov_t res;
    nmod_mpoly_struct * G;

    for (k = 0; k < r; k++)
        nmod_mat_init(M + k, D, D, ctx->mod.n);
    nmod_mat_init(F, 1, D, ctx->mod.n);
    _gt_rand_matrices(M, F, kind, r, st);
    nmod_mat_multi_krylov_init(res);
    nmod_mat_multi_krylov_kernel(res, F, M, r, ctx->minfo->ord, MOD_ORD_TOP, NULL);
    *n = res->nlm;
    G = _gt_vec_init(*n, ctx);
    nmod_mat_multi_krylov_get_mpoly(G, res, ctx);

    nmod_mat_multi_krylov_clear(res);
    for (k = 0; k < r; k++)
        nmod_mat_clear(M + k);
    flint_free(M);
    nmod_mat_clear(F);
    return G;
}

/* ------------------------------------------------------------------ */
/* points                                                             */
/* ------------------------------------------------------------------ */

/* random points, columns of pts: uniform, or with coordinates in a small
   set (repeated points, shared coordinates) */
static void
_gt_rand_points(nmod_mat_t pts, flint_rand_t st)
{
    slong i, j;
    ulong g = pts->mod.n, c;

    /* not in FLINT_MIN, which would draw it twice */
    if (n_randint(st, 2) == 0)
    {
        c = 2 + n_randint(st, 4);
        g = FLINT_MIN(g, c);
    }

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

/* the exponent of the row j of exps (r columns; NULL: zero) */
static void
_gt_exp(slong * e, const slong * exps, slong j, slong r)
{
    slong k;
    for (k = 0; k < r; k++)
        e[k] = (exps == NULL) ? 0 : exps[j * r + k];
}

/*
    The dimension of K[X]^m / N, N being the module of the points with
    multiplicities given by F (m x D), pts (r x t), exps and sizes (as for
    nmod_mpoly_module_interpolant_basis), computed without the Krylov
    functions. By the Chinese remainder theorem, p -> (p(a + Y) mod
    J(U_a))_a is onto the product over the distinct points a of K[Y] /
    J(U_a), U_a being the union of the staircases S_b of the blocks b at
    a and J(U_a) its monomial ideal; the dimension is the sum over a of
    the rank of (q_0, ..., q_{m-1}) -> (sum_i q_i f_{i,b} mod J(S_b))_b,
    the q_i in K[Y] / J(U_a) and b ranging over the blocks at a: the
    matrix with a row for each (i, u), u in U_a, a column for each (b, s),
    s in S_b, and the entry F[i,(b, s - u)] if s - u >= 0 (then in S_b),
    zero otherwise. For one block at the point 0, this is the dimension
    for the approximants of the f_i = sum_j F[i,j] Y^(s_j) modulo J(S).
*/
static slong
_gt_local_dim(const nmod_mat_t F, const nmod_mat_t pts, const slong * exps,
        const slong * sizes)
{
    slong r = pts->r, t = pts->c, m = F->r, dim = 0, nU, nB, col;
    slong a, b, i, j, jj, k, l, u;
    slong * off = flint_malloc((2 * t + 2) * sizeof(slong));
    slong * blocks = off + t + 1;
    slong * U = flint_malloc((F->c * r + 1) * sizeof(slong));
    slong * e = flint_malloc((3 * r + 1) * sizeof(slong));
    slong * d = e + r, * s = d + r;
    char * done = flint_calloc(t + 1, 1);
    nmod_mat_t A;

    off[0] = 0;
    for (b = 0; b < t; b++)
        off[b + 1] = off[b] + ((sizes == NULL) ? 1 : sizes[b]);

    for (a = 0; a < t; a++)
    {
        if (done[a])
            continue;

        /* the blocks at the point a, the union U of their staircases */
        nB = nU = 0;
        for (b = a; b < t; b++)
        {
            for (k = 0; k < r && nmod_mat_entry(pts, k, b) == nmod_mat_entry(pts, k, a); k++)
                ;
            if (k < r)
                continue;
            done[b] = 1;
            blocks[nB++] = b;
            for (j = off[b]; j < off[b + 1]; j++)
            {
                _gt_exp(e, exps, j, r);
                for (u = 0; u < nU && memcmp(U + u * r, e, r * sizeof(slong)); u++)
                    ;
                if (u == nU)
                    memcpy(U + r * nU++, e, r * sizeof(slong));
            }
        }

        col = 0;
        for (l = 0; l < nB; l++)
            col += off[blocks[l] + 1] - off[blocks[l]];
        nmod_mat_init(A, m * nU, col, F->mod.n);

        col = 0;
        for (l = 0; l < nB; l++)
            for (b = blocks[l], j = off[b]; j < off[b + 1]; j++, col++)
            {
                _gt_exp(e, exps, j, r);
                for (u = 0; u < nU; u++)
                {
                    for (k = 0; k < r && e[k] >= U[u * r + k]; k++)
                        d[k] = e[k] - U[u * r + k];
                    if (k < r)
                        continue;
                    for (jj = off[b]; jj < off[b + 1]; jj++)
                    {
                        _gt_exp(s, exps, jj, r);
                        if (!memcmp(s, d, r * sizeof(slong)))
                            break;
                    }
                    for (i = 0; i < m && jj < off[b + 1]; i++)
                        nmod_mat_entry(A, i * nU + u, col) = nmod_mat_entry(F, i, jj);
                }
            }

        dim += nmod_mat_rank(A);
        nmod_mat_clear(A);
    }

    flint_free(off);
    flint_free(U);
    flint_free(e);
    flint_free(done);
    return dim;
}

/* ------------------------------------------------------------------ */
/* modules                                                            */
/* ------------------------------------------------------------------ */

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

/* random module order for m positions: base order, then TOP without
   shift, TOP with a shift in [0, smax]^r (*shift allocated) or POT */
static void
_gt_rand_module_order(ordering_t * ord, module_ordering_t * mord,
        slong ** shift, slong r, slong m, slong smax, flint_rand_t st)
{
    slong i;
    int c = n_randint(st, 3);

    *ord = _gt_ord(n_randint(st, 3));
    *mord = (c == 2) ? MOD_ORD_POT : MOD_ORD_TOP;
    *shift = NULL;
    if (c == 1)
    {
        *shift = flint_malloc((m * r + 1) * sizeof(slong));
        for (i = 0; i < m * r; i++)
            (*shift)[i] = n_randint(st, smax + 1);
    }
}

/* 1 if the n elements A and B of K[X]^m (n * m polynomials) are equal */
static int
_gt_module_equal(const nmod_mpoly_struct * A, const nmod_mpoly_struct * B,
        slong n, slong m, const nmod_mpoly_ctx_t ctx)
{
    slong i;
    for (i = 0; i < n * m; i++)
        if (!nmod_mpoly_equal(A + i, B + i, ctx))
            return 0;
    return 1;
}

/* the reduced Groebner basis of the syzygy module given by res (with
   the relations), as res->nlm elements in ctx (get_mpoly) */
static nmod_mpoly_struct *
_gt_module_get(slong * n, const nmod_mat_multi_krylov_t res, const nmod_mpoly_ctx_t ctx)
{
    nmod_mpoly_struct * G = _gt_vec_init(res->nlm * res->m, ctx);
    nmod_mat_multi_krylov_get_mpoly(G, res, ctx);
    *n = res->nlm;
    return G;
}

/* ------------------------------------------------------------------ */
/* one variable                                                       */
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

/* ------------------------------------------------------------------ */
/* change of order with the matrices formed beforehand                */
/* ------------------------------------------------------------------ */

/*
    The change of order of nmod_mpoly_module_groebner_change_order (same
    arguments and outputs) with all the multiplication matrices formed
    before the kernel: nmod_mat_mulmat_set_mpoly_module_groebner, the
    kernel on their operators (_nmod_mat_mulmat_ops_init,
    _nmod_mat_multi_krylov_iter: nmod_mat_multi_krylov_kernel_mulmat, -2
    instead of its exception), nmod_mat_multi_krylov_get_mpoly (the
    function before its top rows were formed on demand); the checks of the
    contexts and of the target order are left to the caller.
*/
static int
_gt_change_order_eager(nmod_mpoly_struct ** G, slong * len,
        const nmod_mpoly_struct * Gin, slong lenin, slong m,
        module_ordering_t mord, const slong * shift,
        module_ordering_t mordin, const slong * shiftin,
        const nmod_mpoly_ctx_t ctx, const nmod_mpoly_ctx_t ctxin)
{
    slong r = ctx->minfo->nvars, k;
    int ret;
    nmod_mat_mulmat_t Q;
    nmod_mat_multi_krylov_t res;
    _nmod_mat_krylov_op_struct * ops;
    _nmod_mat_multi_krylov_order_t O;

    *G = NULL;
    *len = 0;
    nmod_mat_mulmat_init(Q);
    ret = nmod_mat_mulmat_set_mpoly_module_groebner(Q, Gin, lenin, m, mordin,
            shiftin, ctxin);
    if (ret == 1)
    {
        ops = flint_malloc(r * sizeof(_nmod_mat_krylov_op_struct));
        _nmod_mat_mulmat_ops_init(ops, Q);
        _nmod_mat_multi_krylov_order_init(O, ctx->minfo->ord, r, m, mord, shift);
        nmod_mat_multi_krylov_init(res);
        if (_nmod_mat_multi_krylov_iter(res, Q->F, ops, O, 1,
                    _NMOD_MAT_KRYLOV_KERNEL_AUTO, 0, 1, NULL))
        {
            *len = res->nlm;
            *G = _gt_vec_init(res->nlm * m, ctx);
            nmod_mat_multi_krylov_get_mpoly(*G, res, ctx);
        }
        else
            ret = -2;
        nmod_mat_multi_krylov_clear(res);
        _nmod_mat_multi_krylov_order_clear(O);
        for (k = 0; k < r; k++)
            _nmod_mat_krylov_op_clear(ops + k);
        flint_free(ops);
    }
    nmod_mat_mulmat_clear(Q);

    return ret;
}

#endif
