/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Tuners of the division with remainder (division.c; rules and defaults in
 * impl.h: the knobs NMOD_POLY_MAT_DIVREM_*). They run after those of the
 * products and of the series solution, which the division calls.
 *
 * The knobs are fitted by pml_tune_rule (pml_tune.h) on random divisions of
 * a k x m matrix A by an m x m column-reduced matrix B, for primes of 30, 50
 * and 60 bits and the FFT prime of pml_tune_fft_prime:
 *
 * 1. schoolbook or series solution, when the remainder is wanted, then when
 *    only the quotient is;
 * 2. m = 1: nmod_poly_divrem on each entry, or the matrix code, with the
 *    values of 1;
 * 3. fixed divisor: series with stored transforms, no precomputation, or
 *    schoolbook. The times are those of one division, without the
 *    initialization;
 * 4. groups of rows of close quotient lengths in the series solution, and
 *    groups of columns of close degrees in the remainder. The variants are
 *    the values of the knob, the minimal length of the groups.
 *
 * The degrees are balanced, except the column degrees of a quarter of the
 * inputs of 1 and those of the last item. The rules are evaluated by the
 * functions of the library (_nmod_poly_mat_divrem_*_wanted,
 * _nmod_poly_mat_divrem_precomp_choice, _nmod_poly_mat_divrem_groups).
 *
 * Included by main.c. */

#include <stdlib.h>  /* for atoi */
#include <string.h>
#include <flint/flint.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>

#include "nmod_poly_mat_division.h"
#include "nmod_poly_mat_utils.h"
#include "nmod_poly_mat_extra/impl.h"
#include "tune/pml_tune.h"

#define TD_MAXDIM 128
#define TD_MAXLEN 4096

/* largest cost of a division, by level (see _td_too_long) */
static const double _td_ops[3] = { 16777216.0, 134217728.0, 536870912.0 };

#define TD_NPRIMES 4
static const char * const _td_primes[TD_NPRIMES] = { "30", "50", "fft50", "60" };

/* a division: the quotient of row i of A has length qlen[i] */
typedef struct
{
    int prime;              /* index in _td_primes */
    ulong modn;
    int quo;                /* only the quotient is wanted */
    slong k, m;
    slong deg, S;           /* maximum and sum of the column degrees of B */
    slong sigma;            /* largest quotient length */
    slong cdeg[TD_MAXDIM];
    slong qlen[TD_MAXDIM];
}
_td_item_struct;

typedef struct
{
    nmod_poly_mat_struct * Q;
    nmod_poly_mat_struct * R;                       /* or NULL */
    const nmod_poly_mat_struct * A;
    const nmod_poly_mat_struct * B;
    int method;                                     /* of the division */
    const nmod_poly_mat_divrem_precomp_struct * pre;
    pml_knob_srcptr knob;                           /* a knob to set, or NULL */
    double value;
}
_td_arg_struct;

/*------------------------------------------------------------*/
/* inputs                                                     */
/*------------------------------------------------------------*/

static void _td_set_prime(_td_item_struct * S, int i)
{
    S->prime = i;
    S->modn = (i == 2) ? pml_tune_fft_prime() : pml_tune_prime(atoi(_td_primes[i]));
}

static void _td_rand_prime(_td_item_struct * S, flint_rand_t state)
{
    _td_set_prime(S, n_randint(state, TD_NPRIMES));
}

/* v[0], ..., v[n-1] with v[0] = max: all equal; or max for about half of
   them and another value for the others; or log-uniform up to max */
enum { TD_EQUAL, TD_TWO, TD_SPREAD };
static void _td_rand_lengths(slong * v, slong n, slong max, int shape, flint_rand_t state)
{
    const slong x = pml_tune_rand_log(state, 1, max);
    slong i;
    for (i = 0; i < n; i++)
        v[i] = (i == 0 || shape == TD_EQUAL) ? max
               : (shape == TD_SPREAD) ? pml_tune_rand_log(state, 1, max)
               : n_randint(state, 2) ? max : x;
}

/* the fields deg, S and sigma, from the lengths */
static void _td_set_sums(_td_item_struct * S)
{
    slong i;
    S->deg = S->S = S->sigma = 0;
    for (i = 0; i < S->m; i++)
    {
        S->deg = FLINT_MAX(S->deg, S->cdeg[i]);
        S->S += S->cdeg[i];
    }
    for (i = 0; i < S->k; i++)
        S->sigma = FLINT_MAX(S->sigma, S->qlen[i]);
}

/* whether a division costs too much for this level, given rough costs of the
   schoolbook, if it is timed, and of the series solution and remainder (a
   smaller bound if the schoolbook is not timed) */
static int _td_too_long(const _td_item_struct * S, int schoolbook,
                        const pml_tune_options_struct * opt)
{
    const double k = S->k, m = S->m, s = S->sigma, d = S->deg;
    const double series = 2.0 * m * m * (m * FLINT_MIN(d, s) + (k + 1) * (d + s));
    if (schoolbook)
        return k * m * (m + S->S) * s + series > _td_ops[opt->level];
    return 16.0 * series > _td_ops[opt->level];
}

/* k rows: one, as many as columns, or any number */
static slong _td_rand_rows(slong m, flint_rand_t state)
{
    const slong c = n_randint(state, 3);
    return (c == 0) ? 1 : (c == 1) ? m
           : pml_tune_rand_log(state, 1, FLINT_MIN(4 * m, TD_MAXDIM));
}

static void _td_input_init(nmod_poly_mat_t A, nmod_poly_mat_t B, const _td_item_struct * S,
                           flint_rand_t state)
{
    slong clen[TD_MAXDIM], i, j;

    nmod_poly_mat_init(A, S->k, S->m, S->modn);
    nmod_poly_mat_init(B, S->m, S->m, S->modn);
    for (j = 0; j < S->m; j++)
        clen[j] = S->cdeg[j] + 1;
    nmod_poly_mat_rand_column_degree(B, state, clen);
    for (i = 0; i < S->k; i++)
        for (j = 0; j < S->m; j++)
            nmod_poly_rand(nmod_poly_mat_entry(A, i, j), state, S->cdeg[j] + S->qlen[i]);
}

static void _td_label(char * buf, size_t len, const void * item)
{
    const _td_item_struct * S = item;
    slong i, L = 0;
    for (i = 0; i < S->k; i++)
        L += S->qlen[i];
    /* bits, k, m, then the maximum and the sum of the column degrees and of
       the quotient lengths */
    snprintf(buf, len, "%s,%s,%ld,%ld,%ld,%ld,%ld,%ld", S->quo ? "quo" : "divrem",
             _td_primes[S->prime], (long) S->k, (long) S->m, (long) S->deg, (long) S->S,
             (long) S->sigma, (long) L);
}

/*------------------------------------------------------------*/
/* timings                                                    */
/*------------------------------------------------------------*/

static void _td_run(void * p)
{
    const _td_arg_struct * a = p;
    if (a->knob != NULL)
        pml_knob_try(a->knob, a->value);
    if (a->pre != NULL)
        nmod_poly_mat_divrem_precomp(a->Q, a->R, a->A, a->pre);
    else
        _nmod_poly_mat_divrem_right_column_reduced(a->Q, a->R, a->A, a->B, a->method, -1);
}

/* times the variants v whose bit is set in which, given by arg[v] (method,
   pre, knob and value) */
static void _td_time_args(double * t, _td_arg_struct * arg, slong nvars, unsigned which,
                          const nmod_poly_mat_t A, const nmod_poly_mat_t B, int quo,
                          const pml_tune_options_struct * opt)
{
    pml_tune_fn fns[PML_TUNE_MAXVARS];
    void * args[PML_TUNE_MAXVARS];
    pml_tune_timing_struct tt[PML_TUNE_MAXVARS];
    nmod_poly_mat_t Q, R;
    slong k = 0, v;

    nmod_poly_mat_init(Q, A->r, A->c, A->modulus);
    nmod_poly_mat_init(R, A->r, A->c, A->modulus);
    for (v = 0; v < nvars; v++)
        if (which & (1u << v))
        {
            arg[v].Q = Q;
            arg[v].R = quo ? NULL : R;
            arg[v].A = A;
            arg[v].B = B;
            fns[k] = _td_run;
            args[k++] = arg + v;
        }
    /* half the budget: more inputs rather than more precise timings */
    pml_tune_time_interleaved(tt, k, fns, args, opt->budget / 2);
    while (k > 0)
    {
        k--;
        t[(_td_arg_struct *) args[k] - arg] = tt[k].time;
    }
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(R);
}

/*------------------------------------------------------------*/
/* 1. schoolbook or series                                    */
/*------------------------------------------------------------*/

static const char * const _td_sb_vars[2] = { "series", "schoolbook" };

/* D sigma log-uniform up to maxDs, for D the average column degree of B, or up
   to what the cost allows. The dimensions are kept for a few draws of the
   degrees, so that the large ones are not only seen with the smallest
   degrees. With the remainder, half of the inputs have a 60-bit prime: two of
   the thresholds are for more than 52 bits */
static void _td_sb_random(_td_item_struct * S, int quo, double maxDs, flint_rand_t state,
                          const pml_tune_options_struct * opt)
{
    slong tries = 0;

    if (!quo && n_randint(state, 3) == 0)
        _td_set_prime(S, 3);
    else
        _td_rand_prime(S, state);
    S->quo = quo;
    do
    {
        const slong Ds = pml_tune_rand_log(state, 4, maxDs);
        const slong D = pml_tune_rand_log(state, 1, FLINT_MIN(Ds, TD_MAXLEN));
        const slong shape = n_randint(state, 8);
        slong j;

        if (tries++ % 8 == 0)
        {
            S->m = pml_tune_rand_log(state, 2, TD_MAXDIM);
            S->k = _td_rand_rows(S->m, state);
        }
        /* column degrees D, or from 0 to 2 D, or half 0 and half 2 D */
        for (j = 0; j < S->m; j++)
            S->cdeg[j] = (shape == 0) ? 2 * D * j / (S->m - 1)
                         : (shape == 1) ? ((j < S->m / 2) ? 0 : 2 * D) : D;
        _td_rand_lengths(S->qlen, S->k, FLINT_MIN(Ds / D, TD_MAXLEN), TD_EQUAL, state);
        _td_set_sums(S);
    }
    while (_td_too_long(S, 1, opt));
}

static void _td_rem_random(void * item, slong i, flint_rand_t state,
                           const pml_tune_options_struct * opt)
{
    (void) i;
    _td_sb_random(item, 0, 32768, state, opt);
}

static void _td_quo_random(void * item, slong i, flint_rand_t state,
                           const pml_tune_options_struct * opt)
{
    (void) i;
    _td_sb_random(item, 1, 4096, state, opt);
}

static void _td_sb_time(double * t, const void * item, unsigned which, flint_rand_t state,
                        const pml_tune_options_struct * opt)
{
    const _td_item_struct * S = item;
    _td_arg_struct arg[2] = { { .method = 0 }, { .method = 2 } };
    nmod_poly_mat_t A, B;

    _td_input_init(A, B, S, state);
    _td_time_args(t, arg, 2, which, A, B, S->quo, opt);
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
}

static int _td_sb_choice(const void * item)
{
    const _td_item_struct * S = item;
    return _nmod_poly_mat_divrem_schoolbook_wanted(S->m, S->k, S->S, S->sigma,
                                                   S->modn, S->quo);
}

static int _td_rem_knob(double * hi, pml_knob_srcptr knob)
{
    *hi = knob->max;
    return strstr(knob->name, "DIVREM_SCHOOLBOOK") != NULL
           && strstr(knob->name, "QUO_THRES") == NULL;
}

static int _td_quo_knob(double * hi, pml_knob_srcptr knob)
{
    *hi = knob->max;
    return strstr(knob->name, "DIVREM_SCHOOLBOOK_QUO_THRES") != NULL;
}

static slong _td_rem_group(const void * item)
{
    return ((const _td_item_struct *) item)->k > 1;
}

static const char * const _td_rem_groups[2] = { "one row", "several rows" };

static const pml_tune_rule_struct _td_rem_rule = {
    .name = "divrem", .prefix = "NMOD_POLY_MAT_DIVREM_", .size = sizeof(_td_item_struct),
    .nvars = 2, .vars = _td_sb_vars, .reference = -1,
    .ngroups = 2, .groups = _td_rem_groups,
    .nitems = { 600, 1000, 3000 }, .ncheck = { 60, 100, 300 },
    .knob = _td_rem_knob, .random = _td_rem_random, .choice = _td_sb_choice,
    .time = _td_sb_time, .label = _td_label, .group = _td_rem_group };

static const pml_tune_rule_struct _td_quo_rule = {
    .name = "divrem-quo", .prefix = "NMOD_POLY_MAT_DIVREM_", .size = sizeof(_td_item_struct),
    .nvars = 2, .vars = _td_sb_vars, .reference = -1,
    .nitems = { 300, 600, 1500 }, .ncheck = { 40, 80, 200 },
    .knob = _td_quo_knob, .random = _td_quo_random, .choice = _td_sb_choice,
    .time = _td_sb_time, .label = _td_label };

/*------------------------------------------------------------*/
/* 2. m = 1: entrywise or matrix code                         */
/*------------------------------------------------------------*/

static const char * const _td_entry_vars[2] = { "entrywise", "matrix" };

static void _td_entry_random(void * item, slong i, flint_rand_t state,
                             const pml_tune_options_struct * opt)
{
    _td_item_struct * S = item;
    (void) i;
    _td_rand_prime(S, state);
    S->quo = 0;
    S->m = 1;
    do
    {
        /* half of the quotients around the lengths where nmod_poly_divrem is
           a schoolbook division; one row for a third of the inputs */
        const slong maxlq = n_randint(state, 2) ? 128 : 4 * TD_MAXLEN;
        S->k = (n_randint(state, 3) == 0) ? 1 : pml_tune_rand_log(state, 1, TD_MAXDIM);
        S->cdeg[0] = pml_tune_rand_log(state, 32, 4 * TD_MAXLEN);
        _td_rand_lengths(S->qlen, S->k, pml_tune_rand_log(state, 1, maxlq), TD_EQUAL, state);
        _td_set_sums(S);
    }
    while (S->sigma > 8 * S->deg || _td_too_long(S, 0, opt));
}

static void _td_entry_time(double * t, const void * item, unsigned which,
                           flint_rand_t state, const pml_tune_options_struct * opt)
{
    const _td_item_struct * S = item;
    const pml_knob_srcptr knob = pml_knob_find("NMOD_POLY_MAT_DIVREM_ENTRYWISE_DEG");
    const double old = pml_knob_get(knob);
    /* entrywise: the default method, with the entrywise rule always true */
    _td_arg_struct arg[2] = { { .method = -1, .knob = knob, .value = knob->max },
                              { .method = _td_sb_choice(S) ? 2 : 0 } };
    nmod_poly_mat_t A, B;

    _td_input_init(A, B, S, state);
    _td_time_args(t, arg, 2, which, A, B, S->quo, opt);
    pml_knob_try(knob, old);
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
}

static int _td_entry_choice(const void * item)
{
    const _td_item_struct * S = item;
    return !_nmod_poly_mat_divrem_entrywise_wanted(S->k, S->deg, S->sigma, S->modn);
}

static int _td_entry_knob(double * hi, pml_knob_srcptr knob)
{
    *hi = knob->max;
    return strstr(knob->name, "DIVREM_ENTRYWISE") != NULL;
}

static const pml_tune_rule_struct _td_entry_rule = {
    .name = "divrem-entrywise", .prefix = "NMOD_POLY_MAT_DIVREM_",
    .size = sizeof(_td_item_struct),
    .nvars = 2, .vars = _td_entry_vars, .reference = -1,
    .nitems = { 300, 600, 1500 }, .ncheck = { 40, 80, 200 },
    .knob = _td_entry_knob, .random = _td_entry_random, .choice = _td_entry_choice,
    .time = _td_entry_time, .label = _td_label };

/*------------------------------------------------------------*/
/* 3. fixed divisor                                           */
/*------------------------------------------------------------*/

/* by value of the method of _nmod_poly_mat_divrem_precomp_init */
static const char * const _td_pre_vars[3] = { "series", "none", "schoolbook" };

/* one input out of four with m = 1; one with a short quotient, large degree
   and small dimension, where no precomputation may be better; the other ones
   with D sigma log-uniform */
static void _td_pre_random(void * item, slong i, flint_rand_t state,
                           const pml_tune_options_struct * opt)
{
    _td_item_struct * S = item;
    const int kind = i % 4;
    _td_rand_prime(S, state);
    S->quo = 0;
    do
    {
        const slong Ds = pml_tune_rand_log(state, 4, 8192);
        const slong D = (kind <= 1) ? pml_tune_rand_log(state, 32, TD_MAXLEN)
                                    : pml_tune_rand_log(state, 1, FLINT_MIN(Ds, TD_MAXLEN));
        const slong s = (kind <= 1) ? pml_tune_rand_log(state, 1, (kind == 0) ? TD_MAXLEN : 64)
                                    : FLINT_MIN(Ds / D, TD_MAXLEN);
        S->m = (kind == 0) ? 1 : pml_tune_rand_log(state, 2, (kind == 1) ? 16 : TD_MAXDIM);
        S->k = (kind == 0 && n_randint(state, 2)) ? pml_tune_rand_log(state, 1, TD_MAXDIM)
                                                  : _td_rand_rows(S->m, state);
        _td_rand_lengths(S->cdeg, S->m, D, TD_EQUAL, state);
        _td_rand_lengths(S->qlen, S->k, s, TD_EQUAL, state);
        _td_set_sums(S);
    }
    while (_td_too_long(S, 1, opt));
}

static void _td_pre_time(double * t, const void * item, unsigned which, flint_rand_t state,
                         const pml_tune_options_struct * opt)
{
    const _td_item_struct * S = item;
    nmod_poly_mat_divrem_precomp_t pre[3];
    _td_arg_struct arg[3] = { { .pre = pre[0] }, { .pre = pre[1] }, { .pre = pre[2] } };
    nmod_poly_mat_t A, B;
    int v;

    _td_input_init(A, B, S, state);
    /* B is column reduced but with probability about 1/p */
    for (v = 0; v < 3; v++)
        if ((which & (1u << v))
            && !_nmod_poly_mat_divrem_precomp_init(pre[v], B, S->sigma, v))
            which &= ~(1u << v);
    which &= 7;
    if (which)
        _td_time_args(t, arg, 3, which, A, B, S->quo, opt);
    for (v = 0; v < 3; v++)
        if (which & (1u << v))
            nmod_poly_mat_divrem_precomp_clear(pre[v]);
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
}

static int _td_pre_choice(const void * item)
{
    const _td_item_struct * S = item;
    return _nmod_poly_mat_divrem_precomp_choice(S->m, S->S, S->deg, S->sigma, S->modn);
}

static int _td_pre_knob(double * hi, pml_knob_srcptr knob)
{
    *hi = knob->max;
    return strstr(knob->name, "DIVREM_PRECOMP") != NULL;
}

static slong _td_pre_group(const void * item)
{
    return ((const _td_item_struct *) item)->m > 1;
}

static const char * const _td_pre_groups[2] = { "m = 1", "m > 1" };

static const pml_tune_rule_struct _td_pre_rule = {
    .name = "divrem-precomp", .prefix = "NMOD_POLY_MAT_DIVREM_",
    .size = sizeof(_td_item_struct),
    .nvars = 3, .vars = _td_pre_vars, .reference = -1,
    .ngroups = 2, .groups = _td_pre_groups,
    .nitems = { 600, 1000, 3000 }, .ncheck = { 60, 100, 300 },
    .knob = _td_pre_knob, .random = _td_pre_random, .choice = _td_pre_choice,
    .time = _td_pre_time, .label = _td_label, .group = _td_pre_group };

/*------------------------------------------------------------*/
/* 4. groups of rows and of columns                           */
/*------------------------------------------------------------*/

/* the variants: the values of the knob that pml_tune_rule tries up to
   TD_MAXGMIN */
#define TD_NGMINS 16
#define TD_MAXGMIN 256
static const char * const _td_gmin_vars[TD_NGMINS] = { "1", "2", "3", "4", "6", "8", "12",
    "16", "24", "32", "48", "64", "96", "128", "192", "256" };

/* the groups for the minimal length gmin: their number and starts */
static slong _td_groups(slong * start, const _td_item_struct * S, int cols, slong gmin)
{
    _divrem_key_struct v[TD_MAXDIM];
    const slong * len = cols ? S->cdeg : S->qlen;
    const slong n = cols ? S->m : S->k;
    slong i;
    for (i = 0; i < n; i++)
    {
        v[i].key = len[i];
        v[i].idx = i;
    }
    return _nmod_poly_mat_divrem_groups(start, v, n, 1, gmin);
}

/* same[v]: the first variant with the same groups as the variant v; returns
   the number of different ones */
static slong _td_groups_same(int * same, const _td_item_struct * S, int cols)
{
    slong start[2][TD_MAXDIM + 1], ng = 0, num = 0;
    int v;
    for (v = 0; v < TD_NGMINS; v++)
    {
        const slong g = _td_groups(start[v % 2], S, cols, atoi(_td_gmin_vars[v]));
        if (v > 0 && g == ng && memcmp(start[0], start[1], (g + 1) * sizeof(slong)) == 0)
            same[v] = same[v - 1];
        else
        {
            same[v] = v;
            num++;
        }
        ng = g;
    }
    return num;
}

/* a division by the series solution, where the choice of the groups matters */
static void _td_groups_random(_td_item_struct * S, int cols, flint_rand_t state,
                              const pml_tune_options_struct * opt)
{
    int same[TD_NGMINS];
    _td_rand_prime(S, state);
    /* the groups of rows act on the quotient, those of columns on the
       remainder */
    S->quo = cols ? 0 : n_randint(state, 2);
    do
    {
        const int shape = n_randint(state, 2) ? TD_TWO : TD_SPREAD;
        const slong D = pml_tune_rand_log(state, cols ? 8 : 1, 1024);
        const slong s = pml_tune_rand_log(state, cols ? 1 : 8, 1024);
        S->m = pml_tune_rand_log(state, 2, TD_MAXDIM);
        S->k = cols ? _td_rand_rows(S->m, state) : pml_tune_rand_log(state, 2, TD_MAXDIM);
        _td_rand_lengths(S->cdeg, S->m, D, cols ? shape : TD_EQUAL, state);
        _td_rand_lengths(S->qlen, S->k, s, cols ? TD_EQUAL : shape, state);
        _td_set_sums(S);
    }
    while (_td_too_long(S, 0, opt) || _td_sb_choice(S)
           || _td_groups_same(same, S, cols) == 1);
}

static void _td_groups_time(double * t, const _td_item_struct * S, int cols, unsigned which,
                            flint_rand_t state, const pml_tune_options_struct * opt)
{
    const pml_knob_srcptr knob = pml_knob_find(cols ? "NMOD_POLY_MAT_DIVREM_GROUP_MIN_COLS"
                                                    : "NMOD_POLY_MAT_DIVREM_GROUP_MIN_ROWS");
    const double old = pml_knob_get(knob);
    _td_arg_struct arg[TD_NGMINS];
    nmod_poly_mat_t A, B;
    unsigned run = 0;
    int same[TD_NGMINS], v;

    _td_groups_same(same, S, cols);
    for (v = 0; v < TD_NGMINS; v++)
    {
        const _td_arg_struct a = { .method = 0, .knob = knob, .value = atoi(_td_gmin_vars[v]) };
        arg[v] = a;
        if (which & (1u << v))
            run |= 1u << same[v];
    }
    _td_input_init(A, B, S, state);
    _td_time_args(t, arg, TD_NGMINS, run, A, B, S->quo, opt);
    pml_knob_try(knob, old);
    for (v = 0; v < TD_NGMINS; v++)
        t[v] = t[same[v]];
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
}

/* the variant closest to the value of the knob */
static int _td_groups_choice(slong gmin)
{
    int v, best = 0;
    for (v = 1; v < TD_NGMINS; v++)
        if (pml_tune_logdist(atoi(_td_gmin_vars[v]), gmin)
            < pml_tune_logdist(atoi(_td_gmin_vars[best]), gmin))
            best = v;
    return best;
}

static void _td_rows_random(void * item, slong i, flint_rand_t state,
                            const pml_tune_options_struct * opt)
{
    (void) i;
    _td_groups_random(item, 0, state, opt);
}

static void _td_cols_random(void * item, slong i, flint_rand_t state,
                            const pml_tune_options_struct * opt)
{
    (void) i;
    _td_groups_random(item, 1, state, opt);
}

static void _td_rows_time(double * t, const void * item, unsigned which, flint_rand_t state,
                          const pml_tune_options_struct * opt)
{
    _td_groups_time(t, item, 0, which, state, opt);
}

static void _td_cols_time(double * t, const void * item, unsigned which, flint_rand_t state,
                          const pml_tune_options_struct * opt)
{
    _td_groups_time(t, item, 1, which, state, opt);
}

static int _td_rows_choice(const void * item)
{
    (void) item;
    return _td_groups_choice(NMOD_POLY_MAT_DIVREM_GROUP_MIN_ROWS);
}

static int _td_cols_choice(const void * item)
{
    (void) item;
    return _td_groups_choice(NMOD_POLY_MAT_DIVREM_GROUP_MIN_COLS);
}

static int _td_rows_knob(double * hi, pml_knob_srcptr knob)
{
    *hi = TD_MAXGMIN;
    return strstr(knob->name, "DIVREM_GROUP_MIN_ROWS") != NULL;
}

static int _td_cols_knob(double * hi, pml_knob_srcptr knob)
{
    *hi = TD_MAXGMIN;
    return strstr(knob->name, "DIVREM_GROUP_MIN_COLS") != NULL;
}

static const pml_tune_rule_struct _td_rows_rule = {
    .name = "divrem-rows", .prefix = "NMOD_POLY_MAT_DIVREM_", .size = sizeof(_td_item_struct),
    .nvars = TD_NGMINS, .vars = _td_gmin_vars, .reference = -1,
    .nitems = { 300, 400, 1200 }, .ncheck = { 40, 60, 150 },
    .knob = _td_rows_knob, .random = _td_rows_random, .choice = _td_rows_choice,
    .time = _td_rows_time, .label = _td_label };

static const pml_tune_rule_struct _td_cols_rule = {
    .name = "divrem-cols", .prefix = "NMOD_POLY_MAT_DIVREM_", .size = sizeof(_td_item_struct),
    .nvars = TD_NGMINS, .vars = _td_gmin_vars, .reference = -1,
    .nitems = { 300, 400, 1200 }, .ncheck = { 40, 60, 150 },
    .knob = _td_cols_knob, .random = _td_cols_random, .choice = _td_cols_choice,
    .time = _td_cols_time, .label = _td_label };

/*------------------------------------------------------------*/
/* the tuners                                                 */
/*------------------------------------------------------------*/

static void tune_divrem_schoolbook(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_td_rem_rule, opt);
    pml_tune_rule(&_td_quo_rule, opt);
}

static void tune_divrem_entrywise(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_td_entry_rule, opt);
}

static void tune_divrem_precomp(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_td_pre_rule, opt);
}

static void tune_divrem_groups(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_td_rows_rule, opt);
    pml_tune_rule(&_td_cols_rule, opt);
}
