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
    Timings of the multivariate Krylov kernels for structured matrices
    against the dense route.

    Usage: p-multi_krylov_structured [bits] [D]

    For each family, the public function for the structure (operators
    built from the description, then the kernel) against
    nmod_mat_multi_krylov_kernel on the same matrices given dense (built
    beforehand, not timed), DEGREVLEX-TOP, zero shift, times in seconds:
      - points: r random points (uniform), F = (1, ..., 1) (vanishing
        ideal) or m = 3 random rows (interpolation); also the points as
        operators of the diagonal (Jordan) kind;
      - box: staircase of a box of D monomials with balanced sides, m = 2
        random rows (Hermite-Pade); also the box as mosaic companion
        operators (R = 0, as p-multi_krylov);
      - degree: staircase of the monomials of degree at most t, the
        largest t with at most D of them, m = 2 random rows;
      - jordan: D / 8 blocks, random points, each with the staircase of
        a box of 8 monomials (2 x 4 or 2 x 2 x 2), vanishing ideal with
        multiplicities;
      - kron: d = floor(sqrt(D)), commuting N_k (r = 2: A and A^2 + c A,
        A random), F = vec(I_d) (ideal of the relations) or m = 2 random
        rows; dimension d^2.
    The columns: structured time, dense time, their ratio, the other
    structured kind if any (time and ratio dense / other), rank and number
    of minimal monomials. With PML compiled with
    NMOD_MAT_MULTI_KRYLOV_TIMINGS defined, a second line gives the split of
    one call of each route (generation of the rows, elimination,
    relations, bookkeeping; seconds, clock()).

    The dense matrices and F are allocated by _nmod_mat_krylov_work_init
    (rows on 64 bytes), as in p-multi_krylov.
*/

#include <stdlib.h>
#include <string.h>
#include <flint/profiler.h>
#include <flint/ulong_extras.h>
#include <flint/nmod.h>
#include <flint/nmod_mat.h>
#include "nmod_mat_extra/multi_krylov_impl.h"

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

#define FAM_POINTS 0
#define FAM_BOX 1
#define FAM_DEGREE 2
#define FAM_JORDAN 3
#define FAM_KRON 4

static const char * fam_name[] = {"points", "box", "degree", "jordan", "kron"};

typedef struct
{
    int fam;
    slong r, m, D, nb, d;
    nmod_t mod;
    nmod_mat_t F, Fraw, pts;
    slong * exps, * sizes;
    nmod_mat_struct N[4];       /* kron */
    nmod_mat_struct M[4], Mraw[4];
    _nmod_mat_krylov_op_struct ops[4], opd[4], opo[4];
    nmod_mat_struct Z[4], Zraw[4];  /* mosaic companion: R = 0 */
    int other;                  /* opo set */
}
_inst_struct;

static int
_res_equal(const nmod_mat_multi_krylov_t a, const nmod_mat_multi_krylov_t b)
{
    slong r = a->nvars;

    return a->rank == b->rank && a->nlm == b->nlm
        && !memcmp(a->bexp, b->bexp, a->rank * r * sizeof(slong))
        && !memcmp(a->bpos, b->bpos, a->rank * sizeof(slong))
        && !memcmp(a->lexp, b->lexp, a->nlm * r * sizeof(slong))
        && !memcmp(a->lpos, b->lpos, a->nlm * sizeof(slong))
        && nmod_mat_equal(a->B, b->B) && nmod_mat_equal(a->R, b->R);
}

/* balanced sides d_0 >= ... of a box of D monomials (D's prime factors) */
static void
_box_dims(slong * dims, slong D, slong r)
{
    slong f[64], nf = 0, x = D, q, k, i;

    for (q = 2; q * q <= x; q++)
        while (x % q == 0)
        {
            f[nf++] = q;
            x /= q;
        }
    if (x > 1)
        f[nf++] = x;
    for (k = 0; k < r; k++)
        dims[k] = 1;
    for (i = nf - 1; i >= 0; i--)
    {
        slong b = 0;
        for (k = 1; k < r; k++)
            if (dims[k] < dims[b])
                b = k;
        dims[b] *= f[i];
    }
}

/* mosaic companion operator of the shift matrix M (R = 0), as
   p-multi_krylov: chains of the rows i -> j with M[i, j] = 1 */
static void
_box_mosaic(_nmod_mat_krylov_op_struct * op, nmod_mat_t Z, nmod_mat_t Zraw,
        const nmod_mat_t M)
{
    slong D = M->r, i, j, b, y, s;
    slong * sizes = flint_malloc((D + 1) * sizeof(slong));
    slong * perm = flint_malloc((D + 1) * sizeof(slong));
    slong * nxt = flint_malloc((D + 1) * sizeof(slong));
    char * hasprev = flint_calloc(D + 1, 1);

    for (i = 0; i < D; i++)
    {
        nxt[i] = -1;
        for (j = 0; j < D; j++)
            if (nmod_mat_entry(M, i, j) == 1)
            {
                nxt[i] = j;
                hasprev[j] = 1;
            }
    }
    for (i = 0, b = 0, j = 0; i < D; i++)
        if (!hasprev[i])
        {
            for (y = i, s = 0; y >= 0; y = nxt[y], s++)
                perm[j++] = y;
            sizes[b++] = s;
        }
    _nmod_mat_krylov_work_init(Z, Zraw, b, D, M->mod);
    nmod_mat_zero(Z);
    _nmod_mat_krylov_op_init_mosaic_companion(op, Z, sizes, b, perm);
    flint_free(sizes);
    flint_free(perm);
    flint_free(nxt);
    flint_free(hasprev);
}

static void
_inst_init(_inst_struct * I, int fam, slong r, slong m, slong D, ulong p,
        flint_rand_t st)
{
    slong k, j, b;

    I->fam = fam;
    I->r = r;
    I->m = m;
    I->other = 0;
    I->exps = I->sizes = NULL;
    I->nb = 0;
    nmod_init(&I->mod, p);
    nmod_mat_init(I->pts, r, 0, p);

    if (fam == FAM_POINTS)
    {
        I->nb = D;
        nmod_mat_clear(I->pts);
        nmod_mat_init(I->pts, r, D, p);
        nmod_mat_rand(I->pts, st);
    }
    else if (fam == FAM_BOX || fam == FAM_DEGREE)
    {
        slong dims[4], t;

        if (fam == FAM_BOX)
        {
            _box_dims(dims, D, r);
            D = nmod_mat_multi_krylov_staircase_box(NULL, dims, r);
            I->exps = flint_malloc(D * r * sizeof(slong));
            nmod_mat_multi_krylov_staircase_box(I->exps, dims, r);
        }
        else
        {
            for (t = 0; nmod_mat_multi_krylov_staircase_degree(NULL, t + 1, r) <= D; t++)
                ;
            D = nmod_mat_multi_krylov_staircase_degree(NULL, t, r);
            I->exps = flint_malloc(D * r * sizeof(slong));
            nmod_mat_multi_krylov_staircase_degree(I->exps, t, r);
        }
        I->nb = 1;
        I->sizes = flint_malloc(sizeof(slong));
        I->sizes[0] = D;
    }
    else if (fam == FAM_JORDAN)
    {
        slong dims[3] = {2, 4, 0}, s, o;

        if (r == 3)
            dims[1] = dims[2] = 2;
        I->nb = D / 8;
        D = 8 * I->nb;
        I->sizes = flint_malloc(I->nb * sizeof(slong));
        I->exps = flint_malloc(D * r * sizeof(slong));
        for (b = 0, o = 0; b < I->nb; b++, o += 8)
        {
            s = nmod_mat_multi_krylov_staircase_box(I->exps + o * r, dims, r);
            I->sizes[b] = s;
        }
        nmod_mat_clear(I->pts);
        nmod_mat_init(I->pts, r, I->nb, p);
        nmod_mat_rand(I->pts, st);
    }
    else
    {
        nmod_mat_t T;

        for (I->d = 1; (I->d + 1) * (I->d + 1) <= D; I->d++)
            ;
        D = I->d * I->d;
        nmod_mat_init(T, I->d, I->d, p);
        for (k = 0; k < r; k++)
            nmod_mat_init(I->N + k, I->d, I->d, p);
        nmod_mat_rand(I->N + 0, st);
        for (k = 1; k < r; k++)
        {
            /* N_k = N_{k-1} A + c A */
            nmod_mat_mul(I->N + k, I->N + k - 1, I->N + 0);
            nmod_mat_scalar_mul(T, I->N + 0, n_randint(st, p));
            nmod_mat_add(I->N + k, I->N + k, T);
        }
        nmod_mat_clear(T);
    }

    I->D = D;

    /* structured operators, then the dense matrices from them */
    if (fam == FAM_KRON)
        for (k = 0; k < r; k++)
            _nmod_mat_krylov_op_init_kronecker(I->ops + k, I->N + k);
    else
        _nmod_mat_multi_krylov_ops_init_local(I->ops, r,
                (fam == FAM_POINTS || fam == FAM_JORDAN) ? I->pts : NULL,
                I->exps, I->sizes, I->nb, I->mod);

    for (k = 0; k < r; k++)
    {
        _nmod_mat_krylov_work_init(I->M + k, I->Mraw + k, D, D, I->mod);
        _nmod_mat_krylov_op_get_dense(I->M + k, I->ops + k);
        _nmod_mat_krylov_op_init_dense(I->opd + k, I->M + k);
    }

    if (fam == FAM_POINTS)
    {
        I->other = 1;
        for (k = 0; k < r; k++)
            _nmod_mat_krylov_op_init_jordan(I->opo + k,
                    nmod_mat_entry_ptr(I->pts, k, 0), NULL, D, I->mod);
    }
    else if (fam == FAM_BOX)
    {
        I->other = 1;
        for (k = 0; k < r; k++)
            _box_mosaic(I->opo + k, I->Z + k, I->Zraw + k, I->M + k);
    }

    /* F: implicit row of the ideal (m = 1), random rows otherwise */
    _nmod_mat_krylov_work_init(I->F, I->Fraw, m, D, I->mod);
    if (m > 1)
        nmod_mat_rand(I->F, st);
    else
    {
        nmod_mat_zero(I->F);
        if (fam == FAM_POINTS)
            for (j = 0; j < D; j++)
                nmod_mat_entry(I->F, 0, j) = 1;
        else if (fam == FAM_KRON)
            for (j = 0; j < I->d; j++)
                nmod_mat_entry(I->F, 0, j * I->d + j) = 1;
        else
            for (j = 0; j < D; j++)
            {
                for (k = 0; k < r && I->exps[j * r + k] == 0; k++)
                    ;
                nmod_mat_entry(I->F, 0, j) = (k == r);
            }
    }
}

static void
_inst_clear(_inst_struct * I)
{
    slong k;

    for (k = 0; k < I->r; k++)
    {
        _nmod_mat_krylov_op_clear(I->ops + k);
        _nmod_mat_krylov_op_clear(I->opd + k);
        if (I->other)
            _nmod_mat_krylov_op_clear(I->opo + k);
        if (I->other && I->fam == FAM_BOX)
            _nmod_mat_krylov_work_clear(I->Z + k, I->Zraw + k);
        _nmod_mat_krylov_work_clear(I->M + k, I->Mraw + k);
        if (I->fam == FAM_KRON)
            nmod_mat_clear(I->N + k);
    }
    _nmod_mat_krylov_work_clear(I->F, I->Fraw);
    nmod_mat_clear(I->pts);
    flint_free(I->exps);
    flint_free(I->sizes);
}

/* the public function of the family (builds the operators) */
static void
_structured(nmod_mat_multi_krylov_t res, const _inst_struct * I)
{
    ordering_t ord = ORD_DEGREVLEX;
    module_ordering_t mord = MOD_ORD_TOP;

    switch (I->fam)
    {
        case FAM_POINTS:
            if (I->m == 1)
                nmod_mat_multi_krylov_ideal_points(res, I->pts, ord);
            else
                nmod_mat_multi_krylov_kernel_points(res, I->F, I->pts, ord, mord, NULL);
            break;
        case FAM_BOX:
        case FAM_DEGREE:
            nmod_mat_multi_krylov_kernel_staircase(res, I->F, I->exps, I->r, ord, mord, NULL);
            break;
        case FAM_JORDAN:
            if (I->m == 1)
                nmod_mat_multi_krylov_ideal_jordan(res, I->pts, I->exps, I->sizes, ord);
            else
                nmod_mat_multi_krylov_kernel_jordan(res, I->F, I->pts, I->exps,
                                                    I->sizes, ord, mord, NULL);
            break;
        default:
            if (I->m == 1)
                nmod_mat_multi_krylov_ideal_kronecker(res, I->N, I->r, ord);
            else
                nmod_mat_multi_krylov_kernel_kronecker(res, I->F, I->N, I->r, ord, mord, NULL);
    }
}

static void
_split(const _inst_struct * I, const _nmod_mat_krylov_op_struct * ops,
        double * t)
{
    _nmod_mat_multi_krylov_order_t O;
    _nmod_mat_multi_krylov_stats_struct s;
    nmod_mat_multi_krylov_t res;

    nmod_mat_multi_krylov_init(res);
    _nmod_mat_multi_krylov_order_init(O, ORD_DEGREVLEX, I->r, I->m, MOD_ORD_TOP, NULL);
    _nmod_mat_multi_krylov_stats_init(&s);
    _nmod_mat_multi_krylov_iter(res, I->F, ops, O, 1, 0, 0, 1, &s);
    t[0] = s.t_gen;
    t[1] = s.t_elim;
    t[2] = s.t_rel;
    t[3] = s.t_book;
    _nmod_mat_multi_krylov_stats_clear(&s);
    _nmod_mat_multi_krylov_order_clear(O);
    nmod_mat_multi_krylov_clear(res);
}

static void
_run(int fam, slong r, slong m, slong D, ulong p, flint_rand_t st)
{
    _inst_struct I;
    nmod_mat_multi_krylov_t rs, rd, ro;
    _nmod_mat_multi_krylov_order_t O;
    double ts, td, to = 0.0, sp[4], dp[4];
    int same;

    _inst_init(&I, fam, r, m, D, p, st);
    nmod_mat_multi_krylov_init(rs);
    nmod_mat_multi_krylov_init(rd);
    nmod_mat_multi_krylov_init(ro);
    _nmod_mat_multi_krylov_order_init(O, ORD_DEGREVLEX, r, m, MOD_ORD_TOP, NULL);

    TIME_IT(ts, _structured(rs, &I));
    TIME_IT(td, nmod_mat_multi_krylov_kernel(rd, I.F, I.M, r, ORD_DEGREVLEX, MOD_ORD_TOP, NULL));
    same = _res_equal(rs, rd);
    if (I.other)
    {
        TIME_IT(to, _nmod_mat_multi_krylov_iter(ro, I.F, I.opo, O, 1, 0, 0, 1, NULL));
        same = same && _res_equal(ro, rd);
    }

    flint_printf("%-6s %5wd %wd %wd  %.3e  %.3e %7.2f", fam_name[fam], I.D, r, m, ts, td, td / ts);
    if (I.other)
        flint_printf("  %-8s %.3e %7.2f", (fam == FAM_POINTS) ? "diagonal" : "mosaic", to, td / to);
    else
        flint_printf("  %-8s %9s %7s", "-", "-", "-");
    flint_printf("  %5wd %5wd%s\n", rs->rank, rs->nlm, same ? "" : "  MISMATCH");

    _split(&I, I.ops, sp);
    if (sp[0] + sp[1] + sp[2] + sp[3] > 0)
    {
        _split(&I, I.opd, dp);
        flint_printf("       split structured (gen %.3f elim %.3f rel %.3f book %.3f)"
                     "  dense (gen %.3f elim %.3f rel %.3f book %.3f)\n",
                     sp[0], sp[1], sp[2], sp[3], dp[0], dp[1], dp[2], dp[3]);
    }
    fflush(stdout);

    _nmod_mat_multi_krylov_order_clear(O);
    nmod_mat_multi_krylov_clear(rs);
    nmod_mat_multi_krylov_clear(rd);
    nmod_mat_multi_krylov_clear(ro);
    _inst_clear(&I);
}

int
main(int argc, char ** argv)
{
    flint_bitcnt_t bits = (argc > 1) ? atoi(argv[1]) : 30;
    slong D = (argc > 2) ? atol(argv[2]) : 512;
    flint_rand_t st;
    ulong p;

    flint_rand_init(st);
    p = n_randprime(st, bits, 1);

    flint_printf("multivariate Krylov, structured against dense, %wu-bit prime, D = %wd, "
                 "DEGREVLEX-TOP (times in seconds)\n", bits, D);
    flint_printf("family     D r m  structured  dense    ratio  other        time   ratio   rank   nlm\n");

    _run(FAM_POINTS, 2, 1, D, p, st);
    _run(FAM_POINTS, 3, 1, D, p, st);
    _run(FAM_POINTS, 2, 3, D, p, st);
    _run(FAM_BOX, 2, 2, D, p, st);
    _run(FAM_BOX, 3, 2, D, p, st);
    _run(FAM_DEGREE, 2, 2, D, p, st);
    _run(FAM_DEGREE, 3, 2, D, p, st);
    _run(FAM_JORDAN, 2, 1, D, p, st);
    _run(FAM_JORDAN, 3, 1, D, p, st);
    _run(FAM_KRON, 2, 1, D, p, st);
    _run(FAM_KRON, 2, 2, D, p, st);

    flint_rand_clear(st);
    flint_cleanup_master();
    return 0;
}
