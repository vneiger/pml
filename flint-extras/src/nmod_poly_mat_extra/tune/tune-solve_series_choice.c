/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Tuner of the choice of the method in nmod_poly_mat_solve_series
 * (_nmod_poly_mat_solve_series_choice): the basecase, the divide and conquer,
 * Dixon's lifting, or the truncated inverse followed by one product.
 *
 * It fits the knobs NMOD_POLY_MAT_SOLVE_SERIES_* that this choice reads,
 * except the two factors between the divide and conquer and Dixon for large
 * precisions (DIXON_FACTOR and DIXON_FACTOR_FFT): tune-solve_series.c fits
 * them with the leaf widths of the divide and conquer, on a grid of inputs
 * where these two methods compete. It runs before this tuner, since the time
 * of the divide and conquer depends on the leaf widths, and the bound NEAR on
 * prec / (d + 1) on these factors.
 *
 * The knobs are fitted by pml_tune_rule (pml_tune.h) on random inputs: A of
 * dimension m = 2 to 128 and degree d = 1 to 1024, B with n = 1 to 8 m rows
 * (for a quarter of the inputs, n = 1, for another one, n >= m), primes of
 * 30, 50 and 60 bits and an FFT prime. Half of the precisions are from (d +
 * 3) / 2 (then A is truncated) to 12 (d + 1), half from d + 1 to 32 (d + 1),
 * or to 8 m d / n or 16 n d / m if larger, to go past the bounds on prec / d
 * of Dixon's lifting (in m / n) and of the truncated inverse (in n / m). The
 * truncated inverse is timed for n >= m only, since the rule does not choose
 * it otherwise.
 *
 * Included by main.c. */

#include <string.h>
#include <flint/flint.h>
#include <flint/nmod_poly_mat.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_linsolve.h"
#include "nmod_poly_mat_extra/impl.h"
#include "tune/pml_tune.h"

/* the methods, numbered as in _nmod_poly_mat_solve_series */
#define TC_NVARS 4
static const char * const _tc_vars[TC_NVARS] = { "basecase", "divconquer", "dixon", "inverse" };

#define TC_NPRIMES 4
static const char * const _tc_groups[TC_NPRIMES] = { "30 bits", "50 bits", "50-bit FFT prime",
                                                     "60 bits" };

#define TC_MAXDIM 128
#define TC_MAXDEG 1024

/* largest cost of an input, by level (see _tc_cost) */
static const double _tc_ops[3] = { 8388608.0, 16777216.0, 67108864.0 };

typedef struct
{
    int prime;                  /* index in _tc_groups */
    ulong modn;
    slong m, n;                 /* A is m x m, B is n x m */
    slong lenA, lenB, prec;
}
_tc_input_struct;

typedef struct
{
    nmod_poly_mat_struct * X;
    const nmod_poly_mat_struct * A;
    const nmod_poly_mat_struct * B;
    slong prec;
    int method;
}
_tc_arg_struct;

static void _tc_run(void * p)
{
    const _tc_arg_struct * a = p;
    _nmod_poly_mat_solve_series(a->X, a->A, a->B, a->prec, a->method);
}

static void _tc_time(double * t, const void * item, unsigned which, flint_rand_t state,
                     const pml_tune_options_struct * opt)
{
    const _tc_input_struct * S = item;
    nmod_poly_mat_t A, B, X;
    _tc_arg_struct arg[TC_NVARS];
    pml_tune_fn fns[TC_NVARS];
    void * args[TC_NVARS];
    pml_tune_timing_struct tt[TC_NVARS];
    slong k = 0, i;
    int v;

    nmod_poly_mat_init(A, S->m, S->m, S->modn);
    nmod_poly_mat_init(B, S->n, S->m, S->modn);
    nmod_poly_mat_init(X, S->n, S->m, S->modn);
    nmod_poly_mat_rand(A, state, S->lenA);
    nmod_poly_mat_rand(B, state, S->lenB);

    for (v = 0; v < TC_NVARS; v++)
        if ((which & (1u << v)) && (v != 3 || S->n >= S->m))
        {
            const _tc_arg_struct a = { X, A, B, S->prec, v };
            arg[k] = a;
            args[k] = &arg[k];
            fns[k] = _tc_run;
            k++;
        }
    /* a quarter of the budget: more inputs rather than more precise timings */
    pml_tune_time_interleaved(tt, k, fns, args, opt->budget / 4);
    for (i = 0; i < k; i++)
        t[arg[i].method] = tt[i].time;

    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(X);
}

/*------------------------------------------------------------*/
/* inputs                                                     */
/*------------------------------------------------------------*/

/* the degree of A modulo x^prec, as in _nmod_poly_mat_solve_series */
static slong _tc_degree(const _tc_input_struct * S)
{
    return FLINT_MIN(S->lenA, S->prec) - 1;
}

/* a rough cost, to bound the time of a call: the pointwise products and the
   transforms of the last three methods, or a 16th of the products of the
   basecase, whichever is larger */
static double _tc_cost(const _tc_input_struct * S)
{
    const double m = (double) S->m, d = (double) _tc_degree(S);
    const double np = (double) S->n * (double) S->prec;
    return FLINT_MAX(m * (np + m * d) * (m + 32.0), m * m * d * (np + m) / 16.0);
}

/* the four moduli in turn */
static void _tc_random(void * item, slong i, flint_rand_t state,
                       const pml_tune_options_struct * opt)
{
    static const int bits[TC_NPRIMES] = { 30, 50, 0, 60 };
    _tc_input_struct * S = item;

    S->prime = i % TC_NPRIMES;
    S->modn = bits[S->prime] ? pml_tune_prime(bits[S->prime]) : pml_tune_fft_prime();
    do
    {
        const slong m = pml_tune_rand_log(state, 2, TC_MAXDIM);
        const ulong r = n_randint(state, 4);
        const slong n = r ? pml_tune_rand_log(state, (r == 1) ? m : 1, 8 * m) : 1;
        const slong d = pml_tune_rand_log(state, 1, TC_MAXDEG);

        S->m = m;
        S->n = n;
        S->lenA = d + 1;
        S->prec = n_randint(state, 2)
                  ? pml_tune_rand_log(state, (d + 3) / 2, 12 * (d + 1))
                  : pml_tune_rand_log(state, d + 1,
                                      FLINT_MAX(FLINT_MAX(8 * m * d / n, 16 * n * d / m),
                                                32 * (d + 1)));
        S->lenB = n_randint(state, 2) ? S->prec : FLINT_MIN(S->prec, d + 1);
    }
    while (_tc_cost(S) > _tc_ops[opt->level]);
}

static void _tc_label(char * buf, size_t len, const void * item)
{
    const _tc_input_struct * S = item;
    snprintf(buf, len, "%s,%ld,%ld,%ld,%ld,%ld", _tc_groups[S->prime], (long) S->m,
             (long) S->n, (long) S->lenA, (long) S->lenB, (long) S->prec);
}

static slong _tc_group(const void * item)
{
    return ((const _tc_input_struct *) item)->prime;
}

/*------------------------------------------------------------*/
/* rule                                                       */
/*------------------------------------------------------------*/

static int _tc_choice(const void * item)
{
    const _tc_input_struct * S = item;
    return _nmod_poly_mat_solve_series_choice(S->modn, S->m, S->n, _tc_degree(S), S->prec);
}

/* the knobs of the choice, without those of tune-solve_series.c */
static int _tc_knob(double * hi, pml_knob_srcptr knob)
{
    *hi = knob->max;
    return strstr(knob->name, "SOLVE_SERIES_") != NULL
           && strstr(knob->name, "SERIES_LEAF_") == NULL
           && strstr(knob->name, "SERIES_DIXON_FACTOR") == NULL;
}

static const pml_tune_rule_struct _tc_rule = {
    .name = "series", .prefix = "NMOD_POLY_MAT_SOLVE_SERIES_",
    .size = sizeof(_tc_input_struct),
    .nvars = TC_NVARS, .vars = _tc_vars, .reference = -1,
    .ngroups = TC_NPRIMES, .groups = _tc_groups,
    .nitems = { 1200, 3200, 8000 }, .ncheck = { 80, 200, 500 },
    .knob = _tc_knob, .random = _tc_random, .choice = _tc_choice, .time = _tc_time,
    .label = _tc_label, .group = _tc_group };

static void tune_solve_series_choice(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_tc_rule, opt);
}
