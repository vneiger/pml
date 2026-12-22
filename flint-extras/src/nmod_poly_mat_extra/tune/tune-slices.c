/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Tuner of the rules that cut the long operand of a product or middle
 * product into slices (impl.h: the knobs NMOD_POLY_MAT_*SLICES_*), for a
 * short square or rectangular operand times a long and thin one. It runs
 * after the tables of tune-mul.c, since the slices end in the dispatchers
 * that these tables steer.
 *
 * The knobs are fitted by pml_tune_rule (pml_tune.h) on random shapes:
 * dimensions 4 to 512, lengths and windows log-uniform, long operand on
 * either side, primes of 30, 50 and 60 bits. Each is timed without slices
 * and with slices of the lengths the rules can choose, for the length
 * factors 1 and 2; for middle products, in both forms (a) and (b). Products
 * and middle products are fitted together since they share two knobs. What
 * slices lose against no slices counts twice: a product that they slow down
 * is worse than one that they could have sped up. The rules are evaluated by
 * the functions of the library (_nmod_poly_mat_mul_slices_wanted,
 * _nmod_poly_mat_mulmid_slices_wanted).
 *
 * Included by main.c, after tune-mul.c (tune_point_struct, tune_opbytes). */

#include <math.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/nmod_poly_mat.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_extra/impl.h"
#include "tune/pml_tune.h"

/* the variants: without slices, slices of length factor 1 and 2; for middle
   products these two in form (a), then in form (b) */
#define TS_NVARS 5
static const char * const _ts_vars[TS_NVARS] = { "no slices", "a1", "a2", "b1", "b2" };

#define TS_MAXDIM 512
#define TS_MAXSHORT 128      /* of the length of the short operand */
#define TS_NPRIMES 3

/* largest cost of a shape, by level: m k n (len1 + len2) plus 256 for each
   entry of the operands */
static const double _ts_ops[3] = { 33554432.0, 67108864.0, 268435456.0 };

/* a shape: A (d1 x d2, len1) times B (d2 x d3, len2), coefficients nlo to
   nhi - 1 */
typedef struct
{
    tune_point_struct P;
    int mid;                    /* middle product */
    int rows;                   /* the long operand is A */
    ulong modn;
    slong d[TS_NVARS];          /* slice length of each variant, -1 if none */
}
_ts_shape_struct;

typedef struct
{
    nmod_poly_mat_struct * C;
    const nmod_poly_mat_struct * A;
    const nmod_poly_mat_struct * B;
    const _ts_shape_struct * S;
    int v;
}
_ts_arg_struct;

static void _ts_run(void * p)
{
    const _ts_arg_struct * a = p;
    const tune_point_struct * P = &a->S->P;
    const slong d = a->S->d[a->v];

    if (!a->S->mid)
    {
        if (a->v == 0)
            _nmod_poly_mat_multiply_dispatch(a->C, a->A, P->len1, a->B, P->len2);
        else if (a->S->rows)
            _nmod_poly_mat_mul_slices_rows(a->C, a->A, P->len1, a->B, d);
        else
            _nmod_poly_mat_mul_slices_columns(a->C, a->A, a->B, P->len2, d);
    }
    else if (a->v == 0)
        _nmod_poly_mat_mulmid_dispatch(a->C, a->A, P->len1, a->B, P->len2, P->nlo, P->nhi);
    else if (a->v <= 2)
        (a->S->rows ? _nmod_poly_mat_mulmid_slices_rows : _nmod_poly_mat_mulmid_slices_columns)
            (a->C, a->A, P->len1, a->B, P->len2, P->nlo, P->nhi, d);
    else
        (a->S->rows ? _nmod_poly_mat_mulmid_mul_slices_rows
                    : _nmod_poly_mat_mulmid_mul_slices_columns)
            (a->C, a->A, P->len1, a->B, P->len2, P->nlo, P->nhi, d);
}

static void _ts_time(double * t, const void * item, unsigned which, flint_rand_t state,
                     const pml_tune_options_struct * opt)
{
    const _ts_shape_struct * S = item;
    const tune_point_struct * P = &S->P;
    nmod_poly_mat_t A, B, C;
    _ts_arg_struct arg[TS_NVARS];
    pml_tune_fn fns[TS_NVARS];
    void * args[TS_NVARS];
    pml_tune_timing_struct tt[TS_NVARS];
    slong k = 0, i, v;

    /* the same slice length for both factors: timed once, as the first */
    const int same = (S->d[1] == S->d[2]);
    const unsigned run = same ? ((which | ((which & 0x14) >> 1)) & 0x0B) : which;

    nmod_poly_mat_init(A, P->d1, P->d2, S->modn);
    nmod_poly_mat_init(B, P->d2, P->d3, S->modn);
    nmod_poly_mat_init(C, P->d1, P->d3, S->modn);
    nmod_poly_mat_rand(A, state, P->len1);
    nmod_poly_mat_rand(B, state, P->len2);

    for (v = 0; v < TS_NVARS; v++)
        if (S->d[v] >= 0 && (run & (1u << v)))
        {
            const _ts_arg_struct a = { C, A, B, S, v };
            arg[k] = a;
            args[k] = &arg[k];
            fns[k] = _ts_run;
            k++;
        }
    /* half the budget: more shapes rather than more precise timings */
    pml_tune_time_interleaved(tt, k, fns, args, opt->budget / 2);
    for (i = 0; i < k; i++)
        t[arg[i].v] = tt[i].time;
    if (same)
    {
        t[2] = t[1];
        t[4] = t[3];
    }

    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(C);
}

/*------------------------------------------------------------*/
/* shapes                                                     */
/*------------------------------------------------------------*/

/* the slice lengths of the variants of S, -1 if a variant is not one: the
   slice lengths of the rules for the length factors 1 and 2 */
static void _ts_variants(_ts_shape_struct * S)
{
    const tune_point_struct * P = &S->P;
    const slong lenshort = FLINT_MIN(P->len1, P->len2);
    const slong lenlong = FLINT_MAX(P->len1, P->len2);
    const slong nthin = S->rows ? P->d1 : P->d3;
    const slong dk = (nthin * lenlong + P->d2 - 1) / P->d2;
    /* what the slices cut: the long operand, or the window */
    const slong total = S->mid ? P->nhi - P->nlo : lenlong;
    slong c;

    S->d[0] = 0;
    for (c = 1; c <= 2; c++)
    {
        slong d = c * lenshort;
        if (!S->mid)
            d = FLINT_MAX(d, dk);
        if (d >= total)     /* a single slice */
            d = -1;
        S->d[c] = d;
        S->d[c + 2] = S->mid ? d : -1;
    }
}

/* products and middle products in turn */
static void _ts_random(void * item, slong i, flint_rand_t state,
                       const pml_tune_options_struct * opt)
{
    _ts_shape_struct * S = item;
    const int mid = i % 2;
    static const int bits[TS_NPRIMES] = { 30, 50, 60 };
    tune_point_struct * P = &S->P;

    S->mid = mid;
    S->modn = pml_tune_prime(bits[n_randint(state, TS_NPRIMES)]);
    do
    {
        /* the short operand is m x k or k x m, the long one k x n or n x k */
        const slong k = pml_tune_rand_log(state, 4, TS_MAXDIM);
        const slong m = n_randint(state, 2) ? k : pml_tune_rand_log(state, 4, TS_MAXDIM);
        const slong n = n_randint(state, 4) ? pml_tune_rand_log(state, 1, k) : 1;
        const slong lenshort = pml_tune_rand_log(state, 2, TS_MAXSHORT);
        const slong w = pml_tune_rand_log(state, 1.5 * lenshort, 64 * lenshort);
        slong lenlong = w;

        P->nlo = 0;
        P->nhi = lenshort + lenlong - 1;
        if (mid)
        {
            /* a window of w coefficients: two thirds of the time past the
               short operand, as for the residuals of solvers, or a low one */
            if (n_randint(state, 3))
            {
                lenlong = w + lenshort - 1;
                P->nlo = lenshort - 1;
            }
            P->nhi = lenlong;
        }

        S->rows = n_randint(state, 2);
        P->d1 = S->rows ? n : m;
        P->d2 = k;
        P->d3 = S->rows ? m : n;
        P->len1 = S->rows ? lenlong : lenshort;
        P->len2 = S->rows ? lenshort : lenlong;
    }
    while ((double) P->d1 * P->d2 * P->d3 * (P->len1 + P->len2)
               + 256.0 * (P->d1 + P->d3) * P->d2 > _ts_ops[opt->level]
           || tune_opbytes(P) > opt->mem);

    _ts_variants(S);
}

static void _ts_label(char * buf, size_t len, const void * item)
{
    const _ts_shape_struct * S = item;
    snprintf(buf, len, "%s,%d,%ld,%ld,%ld,%ld,%ld,%ld,%ld", S->mid ? "mulmid" : "mul",
             (int) FLINT_BIT_COUNT(S->modn), (long) S->P.d1, (long) S->P.d2, (long) S->P.d3,
             (long) S->P.len1, (long) S->P.len2, (long) S->P.nlo, (long) S->P.nhi);
}

static slong _ts_group(const void * item)
{
    return ((const _ts_shape_struct *) item)->mid;
}

/*------------------------------------------------------------*/
/* rule                                                       */
/*------------------------------------------------------------*/

/* the variant chosen by the rules of the library, at the current values of
   the knobs */
static int _ts_choice(const void * item)
{
    const _ts_shape_struct * S = item;
    const tune_point_struct * P = &S->P;
    int rows, v;
    slong d;

    if (S->mid)
        d = _nmod_poly_mat_mulmid_slices_wanted(&rows, P->d1, P->d2, P->d3, P->len1,
                                                P->len2, P->nlo, P->nhi, S->modn);
    else
        d = _nmod_poly_mat_mul_slices_wanted(&rows, P->d1, P->d2, P->d3, P->len1,
                                             P->len2, S->modn);
    if (d == 0)
        return 0;
    /* a build value above 2 of a length factor stands for 2 */
    v = (d == S->d[1]) ? 1 : 2;
    if (S->mid && _nmod_poly_mat_mulmid_slices_via_mul(P->len1, P->len2, P->nlo))
        v += 2;
    return v;
}

static int _ts_knob(double * hi, pml_knob_srcptr knob)
{
    /* the length factors timed are 1 and 2 */
    *hi = (strstr(knob->name, "LENGTH_FACTOR") != NULL) ? 2.0 : knob->max;
    return strstr(knob->name, "SLICES_") != NULL;
}

static const char * const _ts_groups[2] = { "products", "middle products" };

static const pml_tune_rule_struct _ts_rule = {
    .name = "slices", .prefix = "NMOD_POLY_MAT_", .size = sizeof(_ts_shape_struct),
    .nvars = TS_NVARS, .vars = _ts_vars, .reference = 0,
    .ngroups = 2, .groups = _ts_groups,
    .nitems = { 600, 2000, 5000 }, .ncheck = { 60, 200, 500 },
    .knob = _ts_knob, .random = _ts_random, .choice = _ts_choice, .time = _ts_time,
    .label = _ts_label, .group = _ts_group };

static void tune_slices(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_ts_rule, opt);
}
