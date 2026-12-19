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
    Timings of the Krylov functions.

    Usage: p-krylov [mode] [bits]

      mode = dense   (default) multiplication matrix dense random: Krylov
                     basis (iterative, doubling), compact kernel, with
                     uniform and "Hermite" shifts, for 1, D/8 and D rows
                     (V is m x D, M is D x D)
      mode = hp      Hermite-Pade: approximant basis of an m x n matrix at
                     order d in each column (Jordan matrix with n nilpotent
                     blocks of size d, D = n d), in shifted Popov form
      mode = interp  interpolation at D points (diagonal matrix)
      mode = chunk   effect of the chunk size (Hermite-Pade, m = D)
      mode = kernel  the two methods for the relations of the compact kernel
                     (reduced basis and G, or row echelon basis and
                     triangular solves) for m / D from 1/16 to 4,
                     Hermite-Pade (one nilpotent block) and dense M
      mode = pow     dense random M, generation of the rows from powers
                     M^(2^t) (Keller-Gehrig-type doubling), D up to Dmax:
                     p-krylov pow [bits] [Dmax]
      mode = budget  budget of the indices in a chunk (op->predict): from
                     the generic profile (default) against max(1, f_i)
                     alone, uniform, staggered, random and Hermite shifts,
                     D up to Dmax: p-krylov budget [bits] [Dmax]
      mode = mosaic  mosaic companion operator against the same
                     matrix given dense, for balanced chains (D/t = 4, 16,
                     64) and the chains of complete intersections, D up to
                     Dmax: p-krylov mosaic [bits] [Dmax]
      mode = diagcomp  block diagonal matrix of t companion matrices of
                     size D/t (relations modulo t polynomials):
                     p-krylov diagcomp [bits] [Dmax]
      mode = jordan  Jordan matrix with t blocks of size D/t (M-Pade with t
                     points of multiplicity D/t): p-krylov jordan [bits] [Dmax]

    Times in seconds; "mul" is the time of nmod_mat_mul for D x D
    matrices.

    The input matrices of the timed Krylov calls (M and V, and the matrix R
    of the mosaic companion operator in mode mosaic) are allocated by
    _nmod_mat_krylov_work_init, which puts each of their rows on 64 bytes,
    as for the workspaces of the library, and does not zero them: each is
    written in full before it is read, by nmod_mat_rand (or, for M in mode
    mosaic, by _nmod_mat_krylov_op_get_dense). With nmod_mat_init, their
    alignment depended on the earlier allocations of the process, and some
    timings differed by up to 15% between two builds doing the same
    arithmetic.
*/

#include <stdlib.h>
#include <string.h>
#include <flint/profiler.h>
#include <flint/ulong_extras.h>
#include <flint/perm.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include "nmod_mat_extra.h"
#include "nmod_mat_extra/krylov_impl.h"
#include "nmod_poly_mat_approximant.h"
#include "nmod_poly_mat_interpolant.h"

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

static double
_time_mul(slong D, ulong p, flint_rand_t state)
{
    nmod_mat_t A, B, C;
    double t;

    nmod_mat_init(A, D, D, p);
    nmod_mat_init(B, D, D, p);
    nmod_mat_init(C, D, D, p);
    nmod_mat_rand(A, state);
    nmod_mat_rand(B, state);
    TIME_IT(t, nmod_mat_mul(C, A, B));
    nmod_mat_clear(A);
    nmod_mat_clear(B);
    nmod_mat_clear(C);

    return t;
}

/* time of c x D times D x D */
static double
_time_mul_rows(slong c, slong D, ulong p, flint_rand_t state)
{
    nmod_mat_t A, B, C;
    double t;

    nmod_mat_init(A, c, D, p);
    nmod_mat_init(B, D, D, p);
    nmod_mat_init(C, c, D, p);
    nmod_mat_rand(A, state);
    nmod_mat_rand(B, state);
    TIME_IT(t, nmod_mat_mul(C, A, B));
    nmod_mat_clear(A);
    nmod_mat_clear(B);
    nmod_mat_clear(C);

    return t;
}

static void
profile_dense(flint_bitcnt_t bits, flint_rand_t state)
{
    slong Ds[] = {50, 100, 200, 400, 800, 0};
    slong k, j, s;
    ulong p = n_randprime(state, bits, 1);
    nmod_t mod;

    nmod_init(&mod, p);

    flint_printf("dense random M, %wu-bit prime\n", bits);
    flint_printf("    D     m  shift     mul    basis  doubling  kernel   (basis/mul  kernel/mul  doubling/basis)\n");

    for (k = 0; Ds[k] != 0; k++)
    {
        slong D = Ds[k];
        slong ms[3];
        double tmul = _time_mul(D, p, state);

        ms[0] = 1;
        ms[1] = FLINT_MAX(1, D / 8);
        ms[2] = D;

        for (j = 0; j < 3; j++)
        {
            for (s = 0; s < 2; s++)
            {
                slong m = ms[j], i, r = 0;
                slong * shift = flint_malloc(m * sizeof(slong));
                slong * rows = flint_malloc(D * sizeof(slong));
                slong * exps = flint_malloc(D * sizeof(slong));
                slong * deltas = flint_malloc(m * sizeof(slong));
                nmod_mat_t V, Vraw, M, Mraw, B, R;
                _nmod_mat_krylov_op_t op;
                double tb, td, tk;
                int ok;

                if (s == 1 && m == 1)
                {
                    flint_free(shift); flint_free(rows); flint_free(exps); flint_free(deltas);
                    continue;
                }

                for (i = 0; i < m; i++)
                    shift[i] = (s == 0) ? 0 : i * (D + 1);

                _nmod_mat_krylov_work_init(V, Vraw, m, D, mod);
                _nmod_mat_krylov_work_init(M, Mraw, D, D, mod);
                nmod_mat_init(B, D, D, p);
                nmod_mat_init(R, m, D, p);
                nmod_mat_rand(V, state);
                nmod_mat_rand(M, state);
                _nmod_mat_krylov_op_init_dense(op, M);

                TIME_IT(tb, r = _nmod_mat_krylov_basis_iter_lu(B, rows, exps, NULL,
                            NULL, NULL, NULL, NULL, &ok, V, op, shift, NULL, 0));
                TIME_IT(td, _nmod_mat_krylov_basis_doubling(B, rows, exps, NULL,
                            &ok, V, op, shift, NULL));
                TIME_IT(tk, _nmod_mat_krylov_kernel(R, rows, exps, deltas, V, op,
                            shift, NULL, 0, _NMOD_MAT_KRYLOV_KERNEL_AUTO));

                flint_printf("%5wd %5wd  %s  %.2e %.2e %.2e %.2e   (%6.2f %6.2f %6.2f)   rank %wd\n",
                    D, m, s == 0 ? "unif" : "herm", tmul, tb, td, tk,
                    tb / tmul, tk / tmul, td / tb, r);

                _nmod_mat_krylov_op_clear(op);
                _nmod_mat_krylov_work_clear(V, Vraw);
                _nmod_mat_krylov_work_clear(M, Mraw);
                nmod_mat_clear(B);
                nmod_mat_clear(R);
                flint_free(shift);
                flint_free(rows);
                flint_free(exps);
                flint_free(deltas);
            }
        }
    }
}

/*
    Generation of the rows from powers M^(2^t) (op->logpow), dense random
    M: Hermite shift (the iterates of each row of V in turn), or uniform
    shift with few rows. Times relative to logpow = 0; "KG" uses chunks of
    up to m + D rows and all the powers needed (Keller-Gehrig doubling with
    incremental elimination); "auto" is the default (automatic choice);
    "paper" is _nmod_mat_krylov_basis_doubling.
*/
static void
profile_pow(flint_bitcnt_t bits, slong Dmax, flint_rand_t state)
{
    slong Ds[] = {200, 400, 800, 1600, 3200, 6400, 0};
    slong cfg_m[] = {1, 4, 2, 4, 16};
    int cfg_herm[] = {0, 1, 0, 0, 0};
    slong lps[] = {1, 2, 3, 4, 5, 7};
    slong nlp = 6, k, c, l, i;
    ulong p = n_randprime(state, bits, 1);
    nmod_t mod;

    nmod_init(&mod, p);

    flint_printf("powers of M for generating rows, dense random M, %wu-bit prime\n", bits);
    flint_printf("rho1, rho8: time of D rows as products of 1 or 8 rows by M, relative to mul\n");
    flint_printf("    D     m shift      mul  logpow=0  | ratio for logpow =");
    for (l = 0; l < nlp; l++)
        flint_printf(" %4wd", lps[l]);
    flint_printf("    KG  auto  paper\n");

    for (k = 0; Ds[k] != 0 && Ds[k] <= Dmax; k++)
    {
        slong D = Ds[k];
        double tmul = _time_mul(D, p, state);
        double rho1 = D * _time_mul_rows(1, D, p, state) / tmul;
        double rho8 = (D / 8) * _time_mul_rows(8, D, p, state) / tmul;

        flint_printf("D = %wd: rho1 = %.2f, rho8 = %.2f\n", D, rho1, rho8);

        for (c = 0; c < 5; c++)
        {
            slong m = cfg_m[c], r0, r;
            slong * shift = flint_malloc(m * sizeof(slong));
            slong * rows0 = flint_malloc(D * sizeof(slong));
            slong * exps0 = flint_malloc(D * sizeof(slong));
            slong * rows = flint_malloc(D * sizeof(slong));
            slong * exps = flint_malloc(D * sizeof(slong));
            nmod_mat_t V, Vraw, M, Mraw, B;
            _nmod_mat_krylov_op_t op;
            double t0, t;
            int ok, bad = 0;

            for (i = 0; i < m; i++)
                shift[i] = cfg_herm[c] ? i * (D + 1) : 0;

            _nmod_mat_krylov_work_init(V, Vraw, m, D, mod);
            _nmod_mat_krylov_work_init(M, Mraw, D, D, mod);
            nmod_mat_init(B, D, D, p);
            nmod_mat_rand(V, state);
            nmod_mat_rand(M, state);
            _nmod_mat_krylov_op_init_dense(op, M);

            op->logpow = 0;
            TIME_IT(t0, r0 = _nmod_mat_krylov_basis_iter_lu(B, rows0, exps0, NULL,
                        NULL, NULL, NULL, NULL, &ok, V, op, shift, NULL, 0));

            flint_printf("%5wd %5wd  %s  %.2e  %.2e  |                  ",
                    D, m, cfg_herm[c] ? "herm" : "unif", tmul, t0);

            for (l = 0; l <= nlp + 1; l++)
            {
                slong chunk = (l == nlp) ? m + D : 0;

                op->logpow = (l < nlp) ? lps[l] : (l == nlp) ? FLINT_BITS : -1;
                TIME_IT(t, r = _nmod_mat_krylov_basis_iter_lu(B, rows, exps, NULL,
                            NULL, NULL, NULL, NULL, &ok, V, op, shift, NULL, chunk));
                flint_printf(" %5.2f", t / t0);
                fflush(stdout);

                if (r != r0)
                    bad = 1;
                for (i = 0; i < r && !bad; i++)
                    if (rows[i] != rows0[i] || exps[i] != exps0[i])
                        bad = 1;
            }

            if (D <= 1600)
            {
                TIME_IT(t, r = _nmod_mat_krylov_basis_doubling(B, rows, exps, NULL,
                            &ok, V, op, shift, NULL));
                flint_printf("  %5.2f", t / t0);
                if (r != r0)
                    bad = 1;
            }
            else
                flint_printf("      -");

            flint_printf("%s\n", bad ? "  MISMATCH" : "");

            _nmod_mat_krylov_op_clear(op);
            _nmod_mat_krylov_work_clear(V, Vraw);
            _nmod_mat_krylov_work_clear(M, Mraw);
            nmod_mat_clear(B);
            flint_free(shift);
            flint_free(rows0);
            flint_free(exps0);
            flint_free(rows);
            flint_free(exps);
        }
    }
}

/*
    Methods for the relations (_NMOD_MAT_KRYLOV_KERNEL_TRACK: reduced row
    echelon basis and transformation G; _LU: row echelon basis and
    triangular solves) and the automatic choice, for m / D from 1/16 to 4:
    Hermite-Pade (one nilpotent block of size D, uniform shift) and dense
    random M. The methods are run in turn, and the minimum of three runs of
    each is kept.
*/
static void
profile_kernel(flint_bitcnt_t bits, flint_rand_t state)
{
    slong Ds[] = {64, 256, 1024, 0};
    slong num[] = {1, 1, 1, 1, 1, 2, 4, 0};
    slong den[] = {16, 8, 4, 2, 1, 1, 1, 0};
    slong k, c, kind;
    ulong p = n_randprime(state, bits, 1);
    nmod_t mod;

    nmod_init(&mod, p);

    flint_printf("compact kernel: reduced (G) vs row echelon basis (LU), %wu-bit prime\n", bits);
    flint_printf(" kind     D     m        track           lu     lu/track  auto/track\n");

    for (kind = 0; kind < 2; kind++)
    {
        for (k = 0; Ds[k] != 0; k++)
        {
            slong D = Ds[k];

            if (kind == 1 && D > 256)
                continue;

            for (c = 0; num[c] != 0; c++)
            {
                slong m = FLINT_MAX(1, (D * num[c]) / den[c]);
                slong * rows = flint_malloc(D * sizeof(slong));
                slong * exps = flint_malloc(D * sizeof(slong));
                slong * deltas = flint_malloc(m * sizeof(slong));
                nmod_mat_t V, Vraw, M, Mraw, R;
                _nmod_mat_krylov_op_t op;
                double t1, t2, t0;

                /* M is only read with the dense operator, after
                   nmod_mat_rand */
                _nmod_mat_krylov_work_init(V, Vraw, m, D, mod);
                _nmod_mat_krylov_work_init(M, Mraw, D, D, mod);
                nmod_mat_init(R, m, D, p);
                nmod_mat_rand(V, state);
                if (kind == 0)
                {
                    slong sz = D;
                    _nmod_mat_krylov_op_init_jordan(op, NULL, &sz, 1, V->mod);
                }
                else
                {
                    nmod_mat_rand(M, state);
                    _nmod_mat_krylov_op_init_dense(op, M);
                }

                {
                    double u0, u1, u2;
                    slong rep;
                    t0 = t1 = t2 = 1e300;
                    for (rep = 0; rep < 3; rep++)
                    {
                        TIME_IT(u1, _nmod_mat_krylov_kernel(R, rows, exps, deltas, V, op,
                                    NULL, NULL, 0, _NMOD_MAT_KRYLOV_KERNEL_TRACK));
                        TIME_IT(u2, _nmod_mat_krylov_kernel(R, rows, exps, deltas, V, op,
                                    NULL, NULL, 0, _NMOD_MAT_KRYLOV_KERNEL_LU));
                        TIME_IT(u0, _nmod_mat_krylov_kernel(R, rows, exps, deltas, V, op,
                                    NULL, NULL, 0, _NMOD_MAT_KRYLOV_KERNEL_AUTO));
                        t0 = FLINT_MIN(t0, u0);
                        t1 = FLINT_MIN(t1, u1);
                        t2 = FLINT_MIN(t2, u2);
                    }
                }

                flint_printf("%5s %5wd %5wd  %.3e  %.3e  %11.2f  %10.2f\n",
                    kind == 0 ? "hp" : "dense", D, m, t1, t2, t2 / t1, t0 / t1);

                _nmod_mat_krylov_op_clear(op);
                _nmod_mat_krylov_work_clear(V, Vraw);
                _nmod_mat_krylov_work_clear(M, Mraw);
                nmod_mat_clear(R);
                flint_free(rows);
                flint_free(exps);
                flint_free(deltas);
            }
        }
    }
}

/*
    Budget of the indices in a chunk: from the generic profile until an
    index stops early (op->predict = 1, the default) against max(1, f_i)
    alone (op->predict = 0), for the compact kernel (automatic method) and
    the basis (row echelon form). Shifts: uniform, staggered s_i = i
    ceil(D / 2m), random in [0, 2D / m], Hermite s_i = i (D + 1); M dense
    random, one nilpotent Jordan block of size D (Hermite-Pade with one
    column), or 4 nilpotent blocks of size D / 4 (four columns, not
    cyclic). Ratios time(predict = 0) / time(predict = 1) (above 1: the
    default is faster), best of 3 interleaved runs; the outputs of both are
    compared.
*/
static void
profile_budget(flint_bitcnt_t bits, slong Dmax, flint_rand_t state)
{
    slong Ds[] = {256, 512, 1024, 2048, 0};
    const char * kinds[] = {"dense", "hp", "hp4"};
    const char * shname[] = {"unif", "stag", "rand", "herm"};
    slong k, kind, c, sh, i;
    ulong p = n_randprime(state, bits, 1);
    nmod_t mod;

    nmod_init(&mod, p);

    flint_printf("budget from the generic profile (default) against max(1, f_i), %wu-bit prime\n", bits);
    flint_printf(" kind     D     m shift   kernel     basis   (time predict=0 / predict=1)\n");

    for (k = 0; Ds[k] != 0 && Ds[k] <= Dmax; k++)
    for (kind = 0; kind < 3; kind++)
    {
        slong D = Ds[k];
        slong ms[4];
        nmod_mat_t M, Mraw;
        _nmod_mat_krylov_op_t op;

        ms[0] = 1; ms[1] = D / 16; ms[2] = D / 4; ms[3] = D;

        /* M is only read with the dense operator, after nmod_mat_rand */
        _nmod_mat_krylov_work_init(M, Mraw, D, D, mod);
        if (kind == 0)
        {
            nmod_mat_rand(M, state);
            _nmod_mat_krylov_op_init_dense(op, M);
        }
        else
        {
            slong sz[4];
            slong nb = (kind == 1) ? 1 : 4;
            for (i = 0; i < nb; i++)
                sz[i] = D / nb;
            _nmod_mat_krylov_op_init_jordan(op, NULL, sz, nb, M->mod);
        }

        for (c = 0; c < 4; c++)
        for (sh = 0; sh < 4; sh++)
        {
            slong m = ms[c], q, rep, r0 = 0, r1 = 0;
            slong * shift, * rows0, * exps0, * deltas0, * rows1, * exps1, * deltas1;
            nmod_mat_t V, Vraw, R0, R1, B;
            double tk[2] = {1e300, 1e300}, tb[2] = {1e300, 1e300}, t;
            int bad = 0;

            if (m == 1 && sh != 0)
                continue;

            shift = flint_malloc(m * sizeof(slong));
            deltas0 = flint_malloc(m * sizeof(slong));
            deltas1 = flint_malloc(m * sizeof(slong));
            rows0 = flint_malloc(D * sizeof(slong));
            exps0 = flint_malloc(D * sizeof(slong));
            rows1 = flint_malloc(D * sizeof(slong));
            exps1 = flint_malloc(D * sizeof(slong));
            q = FLINT_MAX(1, (D + 2 * m - 1) / (2 * m));
            for (i = 0; i < m; i++)
                shift[i] = (sh == 0) ? 0 : (sh == 1) ? i * q
                         : (sh == 2) ? (slong) n_randint(state, 2 * D / m + 1) : i * (D + 1);

            _nmod_mat_krylov_work_init(V, Vraw, m, D, mod);
            nmod_mat_init(R0, m, D, p);
            nmod_mat_init(R1, m, D, p);
            nmod_mat_init(B, D, D, p);
            nmod_mat_rand(V, state);

            for (rep = 0; rep < 3; rep++)
            {
                op->predict = 0;
                TIME_IT(t, r0 = _nmod_mat_krylov_kernel(R0, rows0, exps0, deltas0, V, op,
                            shift, NULL, 0, _NMOD_MAT_KRYLOV_KERNEL_AUTO));
                tk[0] = FLINT_MIN(tk[0], t);
                op->predict = 1;
                TIME_IT(t, r1 = _nmod_mat_krylov_kernel(R1, rows1, exps1, deltas1, V, op,
                            shift, NULL, 0, _NMOD_MAT_KRYLOV_KERNEL_AUTO));
                tk[1] = FLINT_MIN(tk[1], t);
                op->predict = 0;
                TIME_IT(t, _nmod_mat_krylov_basis_iter_lu(B, rows0, exps0, NULL, NULL,
                            NULL, NULL, NULL, NULL, V, op, shift, NULL, 0));
                tb[0] = FLINT_MIN(tb[0], t);
                op->predict = 1;
                TIME_IT(t, _nmod_mat_krylov_basis_iter_lu(B, rows1, exps1, NULL, NULL,
                            NULL, NULL, NULL, NULL, V, op, shift, NULL, 0));
                tb[1] = FLINT_MIN(tb[1], t);
            }

            if (r0 != r1 || (r0 > 0 && !nmod_mat_equal(R0, R1)))
                bad = 1;
            for (i = 0; i < r0 && !bad; i++)
                if (rows0[i] != rows1[i] || exps0[i] != exps1[i])
                    bad = 1;
            for (i = 0; i < m && !bad; i++)
                if (deltas0[i] != deltas1[i])
                    bad = 1;

            flint_printf("%5s %5wd %5wd  %s  %8.2f  %8.2f%s\n", kinds[kind], D, m,
                    shname[sh], tk[0] / tk[1], tb[0] / tb[1], bad ? "  MISMATCH" : "");
            fflush(stdout);

            _nmod_mat_krylov_work_clear(V, Vraw);
            nmod_mat_clear(R0);
            nmod_mat_clear(R1);
            nmod_mat_clear(B);
            flint_free(shift);
            flint_free(deltas0);
            flint_free(deltas1);
            flint_free(rows0);
            flint_free(exps0);
            flint_free(rows1);
            flint_free(exps1);
        }

        _nmod_mat_krylov_op_clear(op);
        _nmod_mat_krylov_work_clear(M, Mraw);
    }
}

/*
    Chains of the generic complete intersection of r forms of degree d
    (Lefschetz strings of its Hilbert function h, the coefficients of
    ((1 - z^d) / (1 - z))^r, of degree s = r (d - 1)): for i <= s / 2,
    h_i - h_{i-1} chains of length s - 2 i + 1. Writes the sizes, returns
    the number of chains (sizes NULL: only counts); *D receives the sum.
*/
static slong
_ci_chains(slong * sizes, slong * D, slong d, slong r)
{
    slong s = r * (d - 1), i, j, k, t = 0;
    slong * h = flint_calloc(s + 2, sizeof(slong));

    h[0] = 1;
    for (k = 0; k < r; k++)
        for (i = s; i >= 0; i--)
            for (j = 1; j < d && j <= i; j++)
                h[i] += h[i - j];

    *D = 0;
    for (i = 0; 2 * i <= s; i++)
    {
        slong n = h[i] - ((i > 0) ? h[i - 1] : 0);
        for (k = 0; k < n; k++)
        {
            if (sizes != NULL)
                sizes[t] = s - 2 * i + 1;
            t++;
            *D += s - 2 * i + 1;
        }
    }

    flint_free(h);
    return t;
}

/*
    Mosaic companion operator (random R, contiguous or randomly permuted
    chains) against the same matrix given dense (default parameters): basis
    (row echelon form) and kernel (automatic method), uniform shift with
    m = 1 and m = 4, Hermite shift with m = 4. Times in seconds, and
    dense / mosaic companion; the outputs of both are compared.
*/
static void
profile_mosaic(flint_bitcnt_t bits, slong Dmax, flint_rand_t state)
{
    /* balanced: D, D/t; complete intersections: d, r */
    slong bal[][2] = {{256, 4}, {256, 16}, {256, 64}, {1024, 4}, {1024, 16},
                      {1024, 64}};
    slong ci[][2] = {{2, 8}, {4, 4}, {16, 2}, {2, 10}, {4, 5}, {10, 3},
                     {32, 2}};
    slong nbal = 6, nci = 7;
    slong k, lay, cfg, i;
    ulong p = n_randprime(state, bits, 1);
    nmod_t mod;

    nmod_init(&mod, p);

    flint_printf("mosaic companion operator against dense, %wu-bit prime\n",
                 bits);
    flint_printf("profile          D     t layout   m shift   basis: dense    comp  ratio"
                 "   kernel: dense    comp  ratio\n");

    for (k = 0; k < nbal + nci; k++)
    {
        slong D, t, * sizes;
        char name[32];

        if (k < nbal)
        {
            D = bal[k][0];
            t = D / bal[k][1];
            flint_sprintf(name, "D/t=%wd", bal[k][1]);
        }
        else
        {
            t = _ci_chains(NULL, &D, ci[k - nbal][0], ci[k - nbal][1]);
            flint_sprintf(name, "CI(%wd,%wd)", ci[k - nbal][0], ci[k - nbal][1]);
        }

        if (D > Dmax)
            continue;

        sizes = flint_malloc(t * sizeof(slong));
        if (k < nbal)
            for (i = 0; i < t; i++)
                sizes[i] = bal[k][1];
        else
            _ci_chains(sizes, &D, ci[k - nbal][0], ci[k - nbal][1]);

        for (lay = 0; lay < 2; lay++)
        {
            slong * perm = NULL;
            nmod_mat_t R, Rraw, M, Mraw;
            _nmod_mat_krylov_op_t opc, opd;

            if (lay == 1)
            {
                perm = flint_malloc(D * sizeof(slong));
                _perm_randtest(perm, D, state);
            }

            _nmod_mat_krylov_work_init(R, Rraw, t, D, mod);
            _nmod_mat_krylov_work_init(M, Mraw, D, D, mod);
            nmod_mat_rand(R, state);
            _nmod_mat_krylov_op_init_mosaic_companion(opc, R, sizes, t, perm);
            _nmod_mat_krylov_op_get_dense(M, opc);
            _nmod_mat_krylov_op_init_dense(opd, M);

            for (cfg = 0; cfg < 3; cfg++)
            {
                slong m = (cfg == 0) ? 1 : 4, r1 = 0, r2 = 0;
                slong * shift = flint_malloc(m * sizeof(slong));
                slong * rows = flint_malloc(2 * D * sizeof(slong));
                slong * exps = flint_malloc(2 * D * sizeof(slong));
                slong * deltas = flint_malloc(2 * m * sizeof(slong));
                nmod_mat_t V, Vraw, B, K1, K2;
                double tbd, tbc, tkd, tkc;
                int ok, bad;

                for (i = 0; i < m; i++)
                    shift[i] = (cfg == 2) ? i * (D + 1) : 0;
                _nmod_mat_krylov_work_init(V, Vraw, m, D, mod);
                nmod_mat_init(B, D, D, p);
                nmod_mat_init(K1, m, D, p);
                nmod_mat_init(K2, m, D, p);
                nmod_mat_rand(V, state);

                TIME_IT(tbd, _nmod_mat_krylov_basis_iter_lu(B, rows, exps, NULL, NULL,
                            NULL, NULL, NULL, &ok, V, opd, shift, NULL, 0));
                TIME_IT(tbc, _nmod_mat_krylov_basis_iter_lu(B, rows, exps, NULL, NULL,
                            NULL, NULL, NULL, &ok, V, opc, shift, NULL, 0));
                TIME_IT(tkd, r1 = _nmod_mat_krylov_kernel(K1, rows, exps, deltas, V, opd,
                            shift, NULL, 0, _NMOD_MAT_KRYLOV_KERNEL_AUTO));
                TIME_IT(tkc, r2 = _nmod_mat_krylov_kernel(K2, rows + D, exps + D,
                            deltas + m, V, opc, shift, NULL, 0,
                            _NMOD_MAT_KRYLOV_KERNEL_AUTO));

                bad = (r1 != r2) || !nmod_mat_equal(K1, K2);
                for (i = 0; i < r1 && !bad; i++)
                    bad = rows[i] != rows[D + i] || exps[i] != exps[D + i];
                for (i = 0; i < m && !bad; i++)
                    bad = deltas[i] != deltas[m + i];

                flint_printf("%-12s %5wd %5wd %-6s %3wd %s   %.2e %.2e %6.2f   %.2e %.2e %6.2f%s\n",
                    name, D, t, lay ? "perm" : "contig", m, cfg == 2 ? "herm " : "unif ",
                    tbd, tbc, tbd / tbc, tkd, tkc, tkd / tkc, bad ? "  MISMATCH" : "");
                fflush(stdout);

                _nmod_mat_krylov_work_clear(V, Vraw);
                nmod_mat_clear(B);
                nmod_mat_clear(K1);
                nmod_mat_clear(K2);
                flint_free(shift);
                flint_free(rows);
                flint_free(exps);
                flint_free(deltas);
            }

            _nmod_mat_krylov_op_clear(opc);
            _nmod_mat_krylov_op_clear(opd);
            _nmod_mat_krylov_work_clear(R, Rraw);
            _nmod_mat_krylov_work_clear(M, Mraw);
            if (perm != NULL)
                flint_free(perm);
        }

        flint_free(sizes);
    }
}

/*
    Modes diagcomp (kind = 0) and jordan (kind = 1): t blocks of size D/t,
    t = 1, 4, 16, 64, 256 with D/t >= 2 (blocks of size one are the
    diagonal matrix of mode interp), D = 256, 1024, 2048 up to Dmax, m =
    D/16, D/4 and D rows of random V. The blocks are distinct (random
    moduli, or random distinct eigenvalues), or equal (the same modulus, or
    the same eigenvalue), which lowers the degree of the minimal polynomial
    from D to D/t; uniform shift, and the Hermite shift (0, D + 1, 2 (D +
    1), ...) for distinct blocks. Public functions (operator set up
    included): basis and compact kernel, times in seconds, and kernel /
    mul, where mul is the time of nmod_mat_mul for D x D matrices.
*/
static void
profile_blocks(flint_bitcnt_t bits, slong Dmax, int kind, flint_rand_t state)
{
    slong Ds[] = {256, 1024, 2048, 0};
    slong ts[] = {1, 4, 16, 64, 256, 0};
    slong a, k, l, v, b, i;
    ulong p = n_randprime(state, bits, 1);
    nmod_t mod;

    nmod_init(&mod, p);

    flint_printf("%s, %wu-bit prime\n", kind == 0 ? "block diagonal of companion matrices"
                 : "Jordan matrix", bits);
    flint_printf("    D     t  size     m blocks shift       mul      basis     kernel  (kernel/mul)\n");

    for (a = 0; Ds[a] != 0 && Ds[a] <= Dmax; a++)
    {
        const slong D = Ds[a];
        double tmul = _time_mul(D, p, state);

        for (k = 0; ts[k] != 0 && 2 * ts[k] <= D; k++)
        {
            const slong t = ts[k], size = D / t;
            slong * sizes = flint_malloc(t * sizeof(slong));
            nn_ptr top = _nmod_vec_init(D);
            nn_ptr eig = _nmod_vec_init(t);

            for (b = 0; b < t; b++)
                sizes[b] = size;

            /* v = 0: distinct blocks, uniform shift; 1: distinct, Hermite
             * shift; 2: equal blocks, uniform shift (t > 1) */
            for (v = 0; v < 3; v++)
            {
                if (v == 2 && t == 1)
                    continue;

                if (kind == 0)
                {
                    _nmod_vec_rand(top, state, size, mod);
                    for (b = 1; b < t; b++)
                    {
                        if (v == 2)
                            _nmod_vec_set(top + b * size, top, size);
                        else
                            _nmod_vec_rand(top + b * size, state, size, mod);
                    }
                }
                else
                {
                    /* distinct eigenvalues: consecutive values from a
                     * random start (p > t here) */
                    ulong e0 = n_randint(state, p);
                    for (b = 0; b < t; b++)
                        eig[b] = (v == 2) ? e0 : nmod_add(e0, b % p, mod);
                }

                for (l = 0; l < 3; l++)
                {
                    const slong m = (l == 0) ? D / 16 : ((l == 1) ? D / 4 : D);
                    slong * shift = flint_malloc(m * sizeof(slong));
                    slong * rows = flint_malloc(D * sizeof(slong));
                    slong * exps = flint_malloc(D * sizeof(slong));
                    slong * deltas = flint_malloc(m * sizeof(slong));
                    nmod_mat_t V, Vraw, B, R;
                    double tb, tk;

                    for (i = 0; i < m; i++)
                        shift[i] = (v == 1) ? i * (D + 1) : 0;
                    _nmod_mat_krylov_work_init(V, Vraw, m, D, mod);
                    nmod_mat_rand(V, state);
                    nmod_mat_init(B, D, D, p);
                    nmod_mat_init(R, m, D, p);

                    if (kind == 0)
                    {
                        TIME_IT(tb, nmod_mat_krylov_basis_diag_companion(B, rows, exps, V,
                                    top, sizes, t, shift, NULL));
                        TIME_IT(tk, nmod_mat_krylov_kernel_diag_companion(R, rows, exps,
                                    deltas, V, top, sizes, t, shift, NULL));
                    }
                    else
                    {
                        TIME_IT(tb, nmod_mat_krylov_basis_jordan(B, rows, exps, V,
                                    eig, sizes, t, shift, NULL));
                        TIME_IT(tk, nmod_mat_krylov_kernel_jordan(R, rows, exps,
                                    deltas, V, eig, sizes, t, shift, NULL));
                    }

                    flint_printf("%5wd %5wd %5wd %5wd %-6s %-5s  %.2e  %.2e  %.2e  (%6.2f)\n",
                        D, t, size, m, (v == 2) ? "equal" : "dist",
                        (v == 1) ? "herm" : "unif", tmul, tb, tk, tk / tmul);
                    fflush(stdout);

                    _nmod_mat_krylov_work_clear(V, Vraw);
                    nmod_mat_clear(B);
                    nmod_mat_clear(R);
                    flint_free(shift);
                    flint_free(rows);
                    flint_free(exps);
                    flint_free(deltas);
                }
            }

            flint_free(sizes);
            _nmod_vec_clear(top);
            _nmod_vec_clear(eig);
        }
    }
}

static void
profile_hp(flint_bitcnt_t bits, flint_rand_t state)
{
    /* m, n, d */
    slong cases[][3] = {
        {16, 1, 16}, {32, 1, 32}, {64, 1, 64}, {128, 1, 128}, {256, 1, 256},
        {512, 1, 512}, {64, 1, 256}, {256, 1, 64}, {1024, 1, 256},
        {64, 2, 64}, {64, 4, 32}, {64, 8, 16}, {64, 32, 2}, {64, 64, 1},
        {0, 0, 0}};
    slong k, i, j, c;
    ulong p = n_randprime(state, bits, 1);

    flint_printf("Hermite-Pade approximation (shifted Popov basis), %wu-bit prime\n", bits);
    flint_printf("    m     n     d      D      mul   approximant_basis_krylov  (/mul)\n");

    for (k = 0; cases[k][0] != 0; k++)
    {
        slong m = cases[k][0], n = cases[k][1], d = cases[k][2];
        slong * orders = flint_malloc(n * sizeof(slong));
        nmod_poly_mat_t F, P;
        double t, tmul;

        nmod_poly_mat_init(F, m, n, p);
        nmod_poly_mat_init(P, m, m, p);
        for (i = 0; i < m; i++)
            for (j = 0; j < n; j++)
            {
                nmod_poly_struct * f = nmod_poly_mat_entry(F, i, j);
                nmod_poly_fit_length(f, d);
                for (c = 0; c < d; c++)
                    f->coeffs[c] = n_randint(state, p);
                _nmod_poly_set_length(f, d);
                _nmod_poly_normalise(f);
            }
        for (j = 0; j < n; j++)
            orders[j] = d;

        tmul = _time_mul(n * d, p, state);
        TIME_IT(t, nmod_poly_mat_approximant_basis_krylov(P, F, orders, NULL));

        flint_printf("%5wd %5wd %5wd %6wd  %.2e  %.2e  (%6.2f)\n",
            m, n, d, n * d, tmul, t, t / tmul);

        nmod_poly_mat_clear(F);
        nmod_poly_mat_clear(P);
        flint_free(orders);
    }
}

static void
profile_interp(flint_bitcnt_t bits, flint_rand_t state)
{
    slong cases[][2] = {{16, 16}, {64, 64}, {256, 256}, {16, 256}, {64, 512},
                        {512, 128}, {0, 0}};
    slong k, j;
    ulong p = n_randprime(state, bits, 1);
    nmod_t mod;

    nmod_init(&mod, p);

    flint_printf("interpolation at D points (shifted Popov basis), %wu-bit prime\n", bits);
    flint_printf("    m      D      mul   interpolant_basis_krylov  (/mul)\n");

    for (k = 0; cases[k][0] != 0; k++)
    {
        slong m = cases[k][0], D = cases[k][1];
        nn_ptr pts = _nmod_vec_init(D);
        nmod_mat_t V, Vraw;
        nmod_poly_mat_t P;
        double t, tmul;

        _nmod_mat_krylov_work_init(V, Vraw, m, D, mod);
        nmod_mat_rand(V, state);
        nmod_poly_mat_init(P, m, m, p);
        for (j = 0; j < D; j++)
            pts[j] = n_randint(state, p);

        tmul = _time_mul(D, p, state);
        TIME_IT(t, nmod_poly_mat_interpolant_basis_krylov(P, V, pts, NULL));

        flint_printf("%5wd %6wd  %.2e  %.2e  (%6.2f)\n", m, D, tmul, t, t / tmul);

        _nmod_mat_krylov_work_clear(V, Vraw);
        nmod_poly_mat_clear(P);
        _nmod_vec_clear(pts);
    }
}

static void
profile_chunk(flint_bitcnt_t bits, flint_rand_t state)
{
    slong Ds[] = {64, 128, 256, 512, 1024, 0};
    slong chunks[] = {16, 32, 64, 128, 256, 0};
    slong k, c, i;
    ulong p = n_randprime(state, bits, 1);
    nmod_t mod;

    nmod_init(&mod, p);

    flint_printf("chunk size, Hermite-Pade with m = D (compact kernel), %wu-bit prime\n", bits);
    flint_printf("    D");
    for (c = 0; chunks[c] != 0; c++)
        flint_printf("   chunk %3wd", chunks[c]);
    flint_printf("\n");

    for (k = 0; Ds[k] != 0; k++)
    {
        slong D = Ds[k], m = Ds[k];
        slong * rows = flint_malloc(D * sizeof(slong));
        slong * exps = flint_malloc(D * sizeof(slong));
        slong * deltas = flint_malloc(m * sizeof(slong));
        nmod_mat_t V, Vraw, R;
        _nmod_mat_krylov_op_t op;

        _nmod_mat_krylov_work_init(V, Vraw, m, D, mod);
        nmod_mat_init(R, m, D, p);
        nmod_mat_rand(V, state);
        i = D;
        _nmod_mat_krylov_op_init_jordan(op, NULL, &i, 1, V->mod);

        flint_printf("%5wd", D);
        for (c = 0; chunks[c] != 0; c++)
        {
            double t;
            TIME_IT(t, _nmod_mat_krylov_kernel(R, rows, exps, deltas, V, op,
                        NULL, NULL, chunks[c], _NMOD_MAT_KRYLOV_KERNEL_AUTO));
            flint_printf("   %.3e", t);
        }
        flint_printf("\n");

        _nmod_mat_krylov_op_clear(op);
        _nmod_mat_krylov_work_clear(V, Vraw);
        nmod_mat_clear(R);
        flint_free(rows);
        flint_free(exps);
        flint_free(deltas);
    }
}

int
main(int argc, char ** argv)
{
    const char * mode = (argc > 1) ? argv[1] : "dense";
    flint_bitcnt_t bits = (argc > 2) ? atoi(argv[2]) : 60;
    flint_rand_t state;

    flint_rand_init(state);

    if (!strcmp(mode, "dense"))
        profile_dense(bits, state);
    else if (!strcmp(mode, "hp"))
        profile_hp(bits, state);
    else if (!strcmp(mode, "interp"))
        profile_interp(bits, state);
    else if (!strcmp(mode, "chunk"))
        profile_chunk(bits, state);
    else if (!strcmp(mode, "kernel"))
        profile_kernel(bits, state);
    else if (!strcmp(mode, "pow"))
        profile_pow(bits, (argc > 3) ? atol(argv[3]) : 1600, state);
    else if (!strcmp(mode, "budget"))
        profile_budget(bits, (argc > 3) ? atol(argv[3]) : 1024, state);
    else if (!strcmp(mode, "mosaic"))
        profile_mosaic(bits, (argc > 3) ? atol(argv[3]) : 1024, state);
    else if (!strcmp(mode, "diagcomp"))
        profile_blocks(bits, (argc > 3) ? atol(argv[3]) : 1024, 0, state);
    else if (!strcmp(mode, "jordan"))
        profile_blocks(bits, (argc > 3) ? atol(argv[3]) : 1024, 1, state);
    else
        flint_printf("unknown mode %s (dense, hp, interp, chunk, kernel, pow, "
                     "budget, mosaic, diagcomp, jordan)\n", mode);

    flint_rand_clear(state);
    flint_cleanup_master();
    return 0;
}
