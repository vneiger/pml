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
    Timings of the multivariate Krylov basis and kernel.

    Usage: p-multi_krylov [bits] [D] [full]

    For the families of the multivariate prototype (A: polynomials in one
    random matrix, cyclic; B: points, diagonalizable; Cconj: box
    K[X]/(X_k^d_k), conjugated by a random matrix), dense random F with
    m rows: times of the basis and of the kernel (default method),
    relative to unit = one D x D nmod_mat_mul; the products (number,
    median size), rows wasted and taken speculatively. Configurations:
    (r, m) in {(2, 1), (3, 3)} and the orders DEGREVLEX-TOP, LEX-TOP,
    DEGLEX-POT, or with "full" (r, m) in {2, 3} x {1, 3} and the six
    orders. Then: points and box with structured operators (diagonal,
    mosaic companion) against the same matrices given dense; r = 1 against
    nmod_mat_krylov_kernel. Times in seconds.

    The input matrices of the timed calls (the operators M_k, the matrices
    Z_k = 0 of the mosaic companion operators, and F) are allocated by
    _nmod_mat_krylov_work_init, which puts each of their rows on 64 bytes,
    as for the workspaces of the library, and does not zero them: each is
    written in full before it is read (random entries, a sum or a product,
    or nmod_mat_zero and then the nonzero entries). With nmod_mat_init,
    their alignment would depend on the earlier allocations of the
    process.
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

static void
_rand_mat(nmod_mat_t A, flint_rand_t st)
{
    nmod_mat_rand(A, st);
}

static void
_rand_inv(nmod_mat_t Q, nmod_mat_t Qi, flint_rand_t st)
{
    do
        _rand_mat(Q, st);
    while (!nmod_mat_inv(Qi, Q));
}

/* fam 0: cyclic, 1: points (diag(x) in Q-coordinates, or diagonal if
   noconj), 2: box (conjugated unless noconj); M_k is written in full */
static void
_gen(nmod_mat_struct * M, slong D, slong r, ulong p, int fam, int noconj,
        flint_rand_t st, ulong ** pts)
{
    slong k, i, j;
    nmod_mat_t Q, Qi, T;

    nmod_mat_init(Q, D, D, p);
    nmod_mat_init(Qi, D, D, p);
    nmod_mat_init(T, D, D, p);

    if (fam == 0)
    {
        nmod_mat_t A, P;
        nmod_mat_init(A, D, D, p);
        nmod_mat_init(P, D, D, p);
        _rand_mat(A, st);
        nmod_mat_set(P, A);
        for (k = 0; k < r; k++)
        {
            /* M_k = A^(k+1) + c A */
            if (k > 0)
            {
                nmod_mat_mul(T, P, A);
                nmod_mat_swap(T, P);
            }
            nmod_mat_scalar_mul(T, A, n_randint(st, p));
            nmod_mat_add(M + k, P, T);
        }
        nmod_mat_clear(A);
        nmod_mat_clear(P);
    }
    else if (fam == 1)
    {
        if (!noconj)
            _rand_inv(Q, Qi, st);
        for (k = 0; k < r; k++)
        {
            for (i = 0; i < D; i++)
                pts[k][i] = n_randint(st, p);
            if (noconj)
            {
                nmod_mat_zero(M + k);
                for (i = 0; i < D; i++)
                    nmod_mat_entry(M + k, i, i) = pts[k][i];
            }
            else
            {
                for (i = 0; i < D; i++)
                    for (j = 0; j < D; j++)
                        nmod_mat_entry(T, i, j) = nmod_mul(pts[k][i],
                                nmod_mat_entry(Q, i, j), Q->mod);
                nmod_mat_mul(M + k, Qi, T);
            }
        }
    }
    else
    {
        slong d[8], stride[8], idx, f[64], nf = 0, x = D, q;

        for (q = 2; q * q <= x; q++)
            while (x % q == 0)
            {
                f[nf++] = q;
                x /= q;
            }
        if (x > 1)
            f[nf++] = x;
        for (k = 0; k < r; k++)
            d[k] = 1;
        for (i = nf - 1; i >= 0; i--)
        {
            slong b = 0;
            for (k = 1; k < r; k++)
                if (d[k] < d[b])
                    b = k;
            d[b] *= f[i];
        }
        stride[0] = 1;
        for (k = 1; k < r; k++)
            stride[k] = stride[k - 1] * d[k - 1];
        if (!noconj)
            _rand_inv(Q, Qi, st);
        for (k = 0; k < r; k++)
        {
            nmod_mat_zero(M + k);
            for (idx = 0; idx < D; idx++)
                if ((idx / stride[k]) % d[k] + 1 < d[k])
                    nmod_mat_entry(M + k, idx, idx + stride[k]) = 1;
            if (!noconj)
            {
                nmod_mat_mul(T, Qi, M + k);
                nmod_mat_mul(M + k, T, Q);
            }
        }
    }

    nmod_mat_clear(Q);
    nmod_mat_clear(Qi);
    nmod_mat_clear(T);
}

static int
_slong_cmp(const void * a, const void * b)
{
    slong x = *(const slong *) a, y = *(const slong *) b;
    return (x > y) - (x < y);
}

static void
_run(slong D, slong r, slong m, ulong p, int fam, ordering_t ord,
        module_ordering_t mord, double unit, flint_rand_t st)
{
    const char * fname[] = {"A", "B", "Cconj"};
    const char * oname[] = {"lex", "dlex", "drl"};
    slong k, med;
    nmod_mat_struct M[4], Mraw[4];
    nmod_mat_t F, Fraw;
    nmod_t mod;
    _nmod_mat_krylov_op_struct ops[4];
    _nmod_mat_multi_krylov_order_t O;
    _nmod_mat_multi_krylov_stats_struct s;
    nmod_mat_multi_krylov_t res;
    ulong * pts[4];
    double tb, tk;

    nmod_init(&mod, p);
    for (k = 0; k < r; k++)
    {
        _nmod_mat_krylov_work_init(M + k, Mraw + k, D, D, mod);
        pts[k] = flint_malloc(D * sizeof(ulong));
    }
    _nmod_mat_krylov_work_init(F, Fraw, m, D, mod);
    nmod_mat_rand(F, st);
    _gen(M, D, r, p, fam, 0, st, pts);
    for (k = 0; k < r; k++)
        _nmod_mat_krylov_op_init_dense(ops + k, M + k);
    _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, NULL);
    nmod_mat_multi_krylov_init(res);

    TIME_IT(tb, _nmod_mat_multi_krylov_iter(res, F, ops, O, 0, 0, 0, 1, NULL));
    TIME_IT(tk, _nmod_mat_multi_krylov_iter(res, F, ops, O, 1, 0, 0, 1, NULL));

    _nmod_mat_multi_krylov_stats_init(&s);
    _nmod_mat_multi_krylov_iter(res, F, ops, O, 1, 0, 0, 1, &s);
    qsort(s.gsize, s.nprod, sizeof(slong), _slong_cmp);
    med = (s.nprod > 0) ? s.gsize[s.nprod / 2] : 0;

    flint_printf("%-5s %5wd %wd %wd %4s-%s  %.2e  %.2e %6.2f  %.2e %6.2f  %5wd %5wd  %5wd %4wd  %5wd %5wd",
        fname[fam], D, r, m, oname[ord], (mord == MOD_ORD_POT) ? "pot" : "top",
        unit, tb, tb / unit,
        tk, tk / unit, res->rank, res->nlm, s.nprod, med, s.wasted, s.spec);
    if (s.t_gen + s.t_elim + s.t_rel + s.t_book > 0)
        flint_printf("  (gen %.2f elim %.2f rel %.2f book %.2f)",
            s.t_gen, s.t_elim, s.t_rel, s.t_book);
    flint_printf("\n");
    fflush(stdout);

    _nmod_mat_multi_krylov_stats_clear(&s);
    nmod_mat_multi_krylov_clear(res);
    _nmod_mat_multi_krylov_order_clear(O);
    for (k = 0; k < r; k++)
    {
        _nmod_mat_krylov_op_clear(ops + k);
        _nmod_mat_krylov_work_clear(M + k, Mraw + k);
        flint_free(pts[k]);
    }
    _nmod_mat_krylov_work_clear(F, Fraw);
}

/* structured operators against the same matrices given dense: points
   (diagonal kind) and box (mosaic companion kind, R = 0), DEGREVLEX-TOP */
static void
_run_structured(slong D, slong r, slong m, ulong p, int fam, flint_rand_t st)
{
    slong k, i, j, b;
    nmod_mat_struct M[4], Mraw[4], Z[4], Zraw[4];
    nmod_mat_t F, Fraw;
    nmod_t mod;
    _nmod_mat_krylov_op_struct ops[4], opc[4];
    _nmod_mat_multi_krylov_order_t O;
    nmod_mat_multi_krylov_t r1, r2;
    ulong * pts[4];
    double td, ts;
    int same;

    nmod_init(&mod, p);
    for (k = 0; k < r; k++)
    {
        _nmod_mat_krylov_work_init(M + k, Mraw + k, D, D, mod);
        pts[k] = flint_malloc(D * sizeof(ulong));
    }
    _nmod_mat_krylov_work_init(F, Fraw, m, D, mod);
    nmod_mat_rand(F, st);
    _gen(M, D, r, p, fam, 1, st, pts);

    for (k = 0; k < r; k++)
    {
        _nmod_mat_krylov_op_init_dense(ops + k, M + k);
        if (fam == 1)
        {
            _nmod_mat_krylov_op_init_jordan(opc + k, pts[k], NULL, D, F->mod);
        }
        else
        {
            /* chains of X_k: the rows idx -> idx + stride of M_k */
            slong * sizes = flint_malloc((D + 1) * sizeof(slong));
            slong * perm = flint_malloc((D + 1) * sizeof(slong));
            slong * nxt = flint_malloc((D + 1) * sizeof(slong));
            char * hasprev = flint_calloc(D + 1, 1);

            for (i = 0; i < D; i++)
            {
                nxt[i] = -1;
                for (j = 0; j < D; j++)
                    if (nmod_mat_entry(M + k, i, j) == 1)
                    {
                        nxt[i] = j;
                        hasprev[j] = 1;
                    }
            }
            for (i = 0, b = 0, j = 0; i < D; i++)
                if (!hasprev[i])
                {
                    slong y = i, s = 0;
                    while (y >= 0)
                    {
                        perm[j++] = y;
                        s++;
                        y = nxt[y];
                    }
                    sizes[b++] = s;
                }
            _nmod_mat_krylov_work_init(Z + k, Zraw + k, b, D, mod);
            nmod_mat_zero(Z + k);
            _nmod_mat_krylov_op_init_mosaic_companion(opc + k, Z + k, sizes, b, perm);
            flint_free(sizes);
            flint_free(perm);
            flint_free(nxt);
            flint_free(hasprev);
        }
    }
    _nmod_mat_multi_krylov_order_init(O, ORD_DEGREVLEX, r, m, 0, NULL);
    nmod_mat_multi_krylov_init(r1);
    nmod_mat_multi_krylov_init(r2);

    TIME_IT(td, _nmod_mat_multi_krylov_iter(r1, F, ops, O, 1, 0, 0, 1, NULL));
    TIME_IT(ts, _nmod_mat_multi_krylov_iter(r2, F, opc, O, 1, 0, 0, 1, NULL));
    same = r1->rank == r2->rank && r1->nlm == r2->nlm && nmod_mat_equal(r1->B, r2->B)
           && nmod_mat_equal(r1->R, r2->R);

    flint_printf("%-6s %5wd %wd %wd  kernel dense %.2e  structured %.2e  dense/structured %6.2f%s\n",
        fam == 1 ? "points" : "box", D, r, m, td, ts, td / ts, same ? "" : "  MISMATCH");
    fflush(stdout);

    nmod_mat_multi_krylov_clear(r1);
    nmod_mat_multi_krylov_clear(r2);
    _nmod_mat_multi_krylov_order_clear(O);
    for (k = 0; k < r; k++)
    {
        _nmod_mat_krylov_op_clear(ops + k);
        _nmod_mat_krylov_op_clear(opc + k);
        if (fam != 1)
            _nmod_mat_krylov_work_clear(Z + k, Zraw + k);
        _nmod_mat_krylov_work_clear(M + k, Mraw + k);
        flint_free(pts[k]);
    }
    _nmod_mat_krylov_work_clear(F, Fraw);
}

/* r = 1, zero shift: the multivariate kernel against nmod_mat_krylov_kernel */
static void
_run_univariate(slong D, slong m, ulong p, flint_rand_t st)
{
    nmod_mat_t M, Mraw, F, Fraw, R;
    nmod_t mod;
    nmod_mat_multi_krylov_t res;
    slong * rows = flint_malloc(D * sizeof(slong)), * exps = flint_malloc(D * sizeof(slong));
    slong * deltas = flint_malloc(m * sizeof(slong));
    double tm, tu, tb, tub;

    nmod_init(&mod, p);
    _nmod_mat_krylov_work_init(M, Mraw, D, D, mod);
    _nmod_mat_krylov_work_init(F, Fraw, m, D, mod);
    nmod_mat_init(R, m, D, p);
    nmod_mat_rand(M, st);
    nmod_mat_rand(F, st);
    nmod_mat_multi_krylov_init(res);

    TIME_IT(tm, nmod_mat_multi_krylov_kernel(res, F, M, 1, ORD_LEX, 0, NULL));
    TIME_IT(tu, nmod_mat_krylov_kernel(R, rows, exps, deltas, F, M, NULL, NULL));
    TIME_IT(tb, nmod_mat_multi_krylov_basis(res, F, M, 1, ORD_LEX, 0, NULL));
    {
        nmod_mat_t B;
        nmod_mat_init(B, D, D, p);
        TIME_IT(tub, nmod_mat_krylov_basis(B, rows, exps, F, M, NULL, NULL));
        nmod_mat_clear(B);
    }

    flint_printf("r=1   %5wd   m=%wd  kernel multi %.2e  univariate %.2e  ratio %5.2f   "
                 "basis multi %.2e  univariate %.2e  ratio %5.2f\n",
                 D, m, tm, tu, tm / tu, tb, tub, tb / tub);
    fflush(stdout);

    nmod_mat_multi_krylov_clear(res);
    _nmod_mat_krylov_work_clear(M, Mraw);
    _nmod_mat_krylov_work_clear(F, Fraw);
    nmod_mat_clear(R);
    flint_free(rows);
    flint_free(exps);
    flint_free(deltas);
}

int
main(int argc, char ** argv)
{
    flint_bitcnt_t bits = (argc > 1) ? atoi(argv[1]) : 30;
    slong D = (argc > 2) ? atol(argv[2]) : 512;
    int full = (argc > 3) && !strcmp(argv[3], "full");
    flint_rand_t st;
    ulong p;
    double unit;
    slong rm[4][2] = {{2, 1}, {3, 3}, {2, 3}, {3, 1}};
    ordering_t ords[3] = {ORD_DEGREVLEX, ORD_LEX, ORD_DEGLEX};
    module_ordering_t mords[3] = {MOD_ORD_TOP, MOD_ORD_TOP, MOD_ORD_POT};
    slong c, fam, o;

    flint_rand_init(st);
    p = n_randprime(st, bits, 1);

    {
        nmod_mat_t A, B, C;
        nmod_mat_init(A, D, D, p);
        nmod_mat_init(B, D, D, p);
        nmod_mat_init(C, D, D, p);
        nmod_mat_rand(A, st);
        nmod_mat_rand(B, st);
        TIME_IT(unit, nmod_mat_mul(C, A, B));
        nmod_mat_clear(A);
        nmod_mat_clear(B);
        nmod_mat_clear(C);
    }

    flint_printf("multivariate Krylov, %wu-bit prime, D = %wd (unit = D x D product)\n", bits, D);
    flint_printf("fam       D r m order     unit       basis   /unit   kernel   /unit   delta   nlm  prods  med  wasted  spec\n");

    for (c = 0; c < (full ? 4 : 2); c++)
        for (fam = 0; fam < 3; fam++)
        {
            if (full)
            {
                for (o = 0; o < 6; o++)
                    _run(D, rm[c][0], rm[c][1], p, fam, (ordering_t) (o % 3),
                         o / 3 ? MOD_ORD_POT : MOD_ORD_TOP,
                         unit, st);
            }
            else
            {
                for (o = 0; o < 3; o++)
                    _run(D, rm[c][0], rm[c][1], p, fam, ords[o], mords[o],
                         unit, st);
            }
        }

    _run_structured(D, 2, 1, p, 1, st);
    _run_structured(D, 3, 1, p, 1, st);
    _run_structured(D, 2, 1, p, 2, st);
    _run_structured(D, 3, 1, p, 2, st);
    _run_univariate(D, 1, p, st);
    _run_univariate(D, 3, p, st);

    flint_rand_clear(st);
    flint_cleanup_master();
    return 0;
}
