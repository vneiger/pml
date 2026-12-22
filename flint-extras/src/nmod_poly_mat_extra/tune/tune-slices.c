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
 * 1. Random shapes are drawn (fixed seed, dimensions 4 to 512, lengths and
 *    windows log-uniform, long operand on either side, primes of 30, 50 and
 *    60 bits; as many as TUNE_TIME says), and each is timed without slices
 *    and with slices of the lengths the rules can choose, for the length
 *    factors 1 and 2; for middle products, in both forms (a) and (b).
 * 2. The knobs are fitted by coordinate descent, products and middle
 *    products together since they share two of them, on the sum over the
 *    shapes of log(time of the variant chosen / best time), the ratio capped
 *    at 16; what slices lose against no slices counts twice, since a product
 *    that they slow down is worse than one that they could have sped up. The
 *    rules are evaluated by the functions of the library
 *    (_nmod_poly_mat_mul_slices_wanted, _nmod_poly_mat_mulmid_slices_wanted),
 *    with the knobs set to the values tried. A change has to gain
 *    significantly, given the spread of the gains over the shapes it affects,
 *    or the knob stays (_ts_gain); at the end, a knob goes back to its build
 *    value if this does not lose significantly. The descent starts from the
 *    build values and from the defaults.
 * 3. The new values are kept if they are at least 0.5% faster on these
 *    shapes (geometric mean), and not slower on other random shapes, timed
 *    where the old and the new values choose different variants.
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
static const char * const _ts_vars[TS_NVARS] = { "none", "a1", "a2", "b1", "b2" };

#define TS_MAXKNOBS 64
#define TS_MAXDIM 512
#define TS_MAXSHORT 128      /* of the length of the short operand */
#define TS_NPRIMES 3

/* shapes timed for each of products and middle products, shapes timed in the
   check of step 3, and largest cost of a shape, by level: m k n (len1 + len2)
   plus 256 for each entry of the operands */
static const slong _ts_nshapes[3] = { 300, 1000, 2500 };
static const slong _ts_ncheck[3] = { 60, 200, 500 };
static const double _ts_ops[3] = { 33554432.0, 67108864.0, 268435456.0 };

/* how many standard deviations a change of a knob has to gain */
#define TS_NSIGMAS 1.5

/* a shape: A (d1 x d2, len1) times B (d2 x d3, len2), coefficients nlo to
   nhi - 1; t[v] the time of variant v, negative if it does not apply */
typedef struct
{
    tune_point_struct P;
    int mid;                    /* middle product */
    int rows;                   /* the long operand is A */
    ulong modn;
    slong d[TS_NVARS];          /* slice length of each variant */
    double t[TS_NVARS];
    double loss[TS_NVARS];      /* log(t[v] / best), at most log(16) */
    double cost[TS_NVARS];      /* what the fit minimises, see _ts_measure */
}
_ts_shape_struct;

/*------------------------------------------------------------*/
/* the routines                                               */
/*------------------------------------------------------------*/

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

/* times the variants `which` (a bit per variant) of S, those that apply */
static void _ts_time(_ts_shape_struct * S, unsigned which, flint_rand_t state,
                     const pml_tune_options_struct * opt)
{
    const tune_point_struct * P = &S->P;
    nmod_poly_mat_t A, B, C;
    _ts_arg_struct arg[TS_NVARS];
    pml_tune_fn fns[TS_NVARS];
    void * args[TS_NVARS];
    pml_tune_timing_struct tt[TS_NVARS];
    slong k = 0, i, v;

    nmod_poly_mat_init(A, P->d1, P->d2, S->modn);
    nmod_poly_mat_init(B, P->d2, P->d3, S->modn);
    nmod_poly_mat_init(C, P->d1, P->d3, S->modn);
    nmod_poly_mat_rand(A, state, P->len1);
    nmod_poly_mat_rand(B, state, P->len2);

    for (v = 0; v < TS_NVARS; v++)
        if (S->d[v] >= 0 && (which & (1u << v)))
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
        S->t[arg[i].v] = tt[i].time;

    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(C);
}

/*------------------------------------------------------------*/
/* step 1: shapes and measurements                            */
/*------------------------------------------------------------*/

/* a random integer in [a, b], log-uniform, a >= 1 */
static slong _ts_rand_log(flint_rand_t state, double a, double b)
{
    const double u = (double) n_randint(state, UWORD(1) << 30) / (double) (UWORD(1) << 30);
    return (slong) (a * exp(u * log((b + 1.0) / a)));
}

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
    for (c = 0; c < TS_NVARS; c++)
        S->t[c] = -1.0;
}

static void _ts_random_shape(_ts_shape_struct * S, int mid, flint_rand_t state,
                             const pml_tune_options_struct * opt)
{
    static const int bits[TS_NPRIMES] = { 30, 50, 60 };
    tune_point_struct * P = &S->P;

    S->mid = mid;
    S->modn = pml_tune_prime(bits[n_randint(state, TS_NPRIMES)]);
    do
    {
        /* the short operand is m x k or k x m, the long one k x n or n x k */
        const slong k = _ts_rand_log(state, 4, TS_MAXDIM);
        const slong m = n_randint(state, 2) ? k : _ts_rand_log(state, 4, TS_MAXDIM);
        const slong n = n_randint(state, 4) ? _ts_rand_log(state, 1, k) : 1;
        const slong lenshort = _ts_rand_log(state, 2, TS_MAXSHORT);
        const slong w = _ts_rand_log(state, 1.5 * lenshort, 64 * lenshort);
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

static void _ts_measure(_ts_shape_struct * S, slong num, flint_rand_t state,
                        const pml_tune_options_struct * opt)
{
    slong i, v;

    for (i = 0; i < num; i++)
    {
        const tune_point_struct * P = &S[i].P;
        double best = HUGE_VAL;

        /* products and middle products in turn, all through the run */
        _ts_random_shape(S + i, i % 2, state, opt);
        /* the same slice length for both factors: not timed twice */
        _ts_time(S + i, (S[i].d[1] == S[i].d[2]) ? 0x0B : 0x1F, state, opt);
        if (S[i].d[1] == S[i].d[2])
        {
            S[i].t[2] = S[i].t[1];
            S[i].t[4] = S[i].t[3];
        }

        for (v = 0; v < TS_NVARS; v++)
            if (S[i].t[v] > 0.0)
                best = FLINT_MIN(best, S[i].t[v]);
        for (v = 0; v < TS_NVARS; v++)
            S[i].loss[v] = log((S[i].t[v] > 0.0) ? FLINT_MIN(S[i].t[v] / best, 16.0) : 16.0);
        for (v = 0; v < TS_NVARS; v++)
            S[i].cost[v] = S[i].loss[v] + FLINT_MAX(S[i].loss[v] - S[i].loss[0], 0.0);

        for (v = 0; v < TS_NVARS; v++)
            if (S[i].t[v] > 0.0)
                pml_tune_csv(opt, "slices,%s,%d,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%s,%ld,%.3e",
                             S[i].mid ? "mulmid" : "mul", (int) FLINT_BIT_COUNT(S[i].modn),
                             (long) P->d1, (long) P->d2, (long) P->d3, (long) P->len1,
                             (long) P->len2, (long) P->nlo, (long) P->nhi, _ts_vars[v],
                             (long) S[i].d[v], S[i].t[v]);
    }
}

/*------------------------------------------------------------*/
/* step 2: fit                                                */
/*------------------------------------------------------------*/

/* the variant chosen by the rules of the library, at the current values of
   the knobs */
static int _ts_choice(const _ts_shape_struct * S)
{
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

static void _ts_choices(unsigned char * ch, const _ts_shape_struct * S, slong num)
{
    slong i;
    for (i = 0; i < num; i++)
        ch[i] = (unsigned char) _ts_choice(S + i);
}

/* The gain in going from the choices c0 to c1, minus TS_NSIGMAS times
   sqrt(sum of the squared gains) over the shapes where the two differ: the
   change is worth it if > 0. The shapes being a random sample, this asks for
   a mean gain that neither the noise of the timings nor the choice of the
   sample explains, and for more than TS_NSIGMAS^2 shapes. */
static double _ts_gain(const _ts_shape_struct * S, slong num,
                       const unsigned char * c0, const unsigned char * c1)
{
    double gain = 0.0, sq = 0.0;
    slong i;
    for (i = 0; i < num; i++)
        if (c0[i] != c1[i])
        {
            const double g = S[i].cost[c0[i]] - S[i].cost[c1[i]];
            gain += g;
            sq += g * g;
        }
    return gain - TS_NSIGMAS * sqrt(sq);
}

static void _ts_try(const pml_knob_srcptr * knob, slong nk, const double * val)
{
    slong c;
    for (c = 0; c < nk; c++)
        pml_knob_try(knob[c], val[c]);
}

/* Coordinate descent from val, which receives the values found; ch receives
   the corresponding choices. The candidates of a knob: 0, 2^i and 3 2^i in
   its range, its bounds, and the build value; for a length factor, 1 and 2.
   Among candidates of equal gain, the closest to the current value. */
static void _ts_fit(double * val, unsigned char * ch, const pml_knob_srcptr * knob,
                    slong nk, const _ts_shape_struct * S, slong num)
{
    unsigned char * tmp = flint_malloc(num);
    int sweep, changed = 1;
    slong c, i;

    _ts_try(knob, nk, val);
    _ts_choices(ch, S, num);

    for (sweep = 0; sweep < 10 && changed; sweep++)
    {
        changed = 0;
        for (c = 0; c < nk; c++)
        {
            const int factor = (strstr(knob[c]->name, "LENGTH_FACTOR") != NULL);
            const double lo = knob[c]->min, hi = factor ? 2.0 : knob[c]->max;
            double best = 1e-9, vbest = val[c];

            for (i = 0; i < 64; i++)
            {
                /* lo, hi, build value, then 1, 2, 3, 4, 6, 8, 12, ... */
                const double v = (i == 0) ? lo : (i == 1) ? hi
                                 : (i == 2) ? knob[c]->build_value : (i == 3) ? 1.0
                                 : ldexp((i % 2) ? 3.0 : 2.0, (int) (i - 4) / 2);
                double g;
                if (i > 3 && v >= hi)
                    break;
                if (v < lo || v > hi || v == val[c])
                    continue;
                pml_knob_try(knob[c], v);
                _ts_choices(tmp, S, num);
                g = _ts_gain(S, num, ch, tmp);
                if (g > best + 1e-9
                    || (g > best - 1e-9 && vbest != val[c]
                        && _tm_logdist((slong) v, (slong) val[c])
                           < _tm_logdist((slong) vbest, (slong) val[c])))
                {
                    best = g;
                    vbest = v;
                }
            }
            pml_knob_try(knob[c], vbest);
            if (vbest != val[c])
            {
                val[c] = vbest;
                _ts_choices(ch, S, num);
                changed = 1;
            }
        }
    }

    /* back to the build value where it costs no more than the noise */
    for (c = 0; c < nk; c++)
        if (val[c] != knob[c]->build_value)
        {
            pml_knob_try(knob[c], knob[c]->build_value);
            _ts_choices(tmp, S, num);
            if (_ts_gain(S, num, tmp, ch) <= 0.0)
            {
                val[c] = knob[c]->build_value;
                memcpy(ch, tmp, num);
            }
            else
                pml_knob_try(knob[c], val[c]);
        }

    flint_free(tmp);
}

/*------------------------------------------------------------*/
/* step 3: check on other shapes                              */
/*------------------------------------------------------------*/

/* the sum of log(time with the values new / time with old) over random
   shapes not used by the fit where the two choose different variants, and
   the number of these shapes in *ndiff */
static double _ts_check(slong * ndiff, const pml_knob_srcptr * knob, slong nk,
                        const double * old, const double * new,
                        const pml_tune_options_struct * opt)
{
    const slong want = _ts_ncheck[opt->level];
    flint_rand_t state;
    double sum = 0.0;
    slong i;

    flint_rand_init(state);
    flint_rand_set_seed(state, 8765, 4321);
    *ndiff = 0;
    for (i = 0; i < 100 * want && *ndiff < want; i++)
    {
        _ts_shape_struct S;
        int v0, v1;

        _ts_random_shape(&S, i % 2, state, opt);
        _ts_try(knob, nk, old);
        v0 = _ts_choice(&S);
        _ts_try(knob, nk, new);
        v1 = _ts_choice(&S);
        if (S.d[v0] == S.d[v1] && (v0 + 1) / 2 == (v1 + 1) / 2)
            continue;       /* the same computation */
        _ts_time(&S, (1u << v0) | (1u << v1), state, opt);
        sum += log(S.t[v1] / S.t[v0]);
        ++*ndiff;
        pml_tune_csv(opt, "slices-check,%s,%d,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%s,%.3e,%s,%.3e",
                     S.mid ? "mulmid" : "mul", (int) FLINT_BIT_COUNT(S.modn),
                     (long) S.P.d1, (long) S.P.d2, (long) S.P.d3, (long) S.P.len1,
                     (long) S.P.len2, (long) S.P.nlo, (long) S.P.nhi,
                     _ts_vars[v0], S.t[v0], _ts_vars[v1], S.t[v1]);
    }
    flint_rand_clear(state);
    return sum;
}

/*------------------------------------------------------------*/
/* tuner                                                      */
/*------------------------------------------------------------*/

/* prints the quality of the choices c0 (old) and c1 (new) on the products or
   middle products of S */
static void _ts_print_quality(const _ts_shape_struct * S, slong num, int mid,
                              const unsigned char * c0, const unsigned char * c1)
{
    double l0 = 0.0, l1 = 0.0, lnone = 0.0;
    slong i, n = 0, s0 = 0, s1 = 0;

    for (i = 0; i < num; i++)
        if (S[i].mid == mid)
        {
            n++;
            lnone += S[i].loss[0];
            l0 += S[i].loss[c0[i]];
            l1 += S[i].loss[c1[i]];
            s0 += (S[i].t[c0[i]] > 1.25 * S[i].t[0]);
            s1 += (S[i].t[c1[i]] > 1.25 * S[i].t[0]);
        }
    if (n > 0)
        fprintf(stderr, "  %s: %ld shapes; over the best: build rule %.3f, fitted %.3f, "
                        "without slices %.3f\n    at least 1.25 times slower than without "
                        "slices: build rule %ld shapes, fitted %ld\n",
                mid ? "middle products" : "products", (long) n, exp(l0 / n), exp(l1 / n),
                exp(lnone / n), (long) s0, (long) s1);
}

static void tune_slices(const pml_tune_options_struct * opt)
{
    const slong num = 2 * _ts_nshapes[opt->level];
    _ts_shape_struct * S = flint_malloc(num * sizeof(_ts_shape_struct));
    unsigned char * ch0 = flint_malloc(num);
    unsigned char * ch1 = flint_malloc(num);
    unsigned char * ch2 = flint_malloc(num);
    pml_knob_srcptr knob[TS_MAXKNOBS];
    double build[TS_MAXKNOBS], val[TS_MAXKNOBS], val2[TS_MAXKNOBS];
    double gain = 0.0, chk = 0.0;
    slong nk = 0, c, i, ndiff = 0, nchanged = 0;
    int keep = 0;
    flint_rand_t state;

    for (i = 0; i < pml_knobs_num && nk < TS_MAXKNOBS; i++)
        if (strcmp(pml_knobs[i].module, opt->module) == 0
            && strstr(pml_knobs[i].name, "SLICES_") != NULL)
        {
            knob[nk] = pml_knobs + i;
            build[nk] = val[nk] = pml_knob_get(knob[nk]);
            val2[nk] = pml_knob_family_default(knob[nk], pml_build_family);
            nk++;
        }

    flint_rand_init(state);
    flint_rand_set_seed(state, 1234, 5678);
    _ts_measure(S, num, state, opt);
    flint_rand_clear(state);

    _ts_choices(ch0, S, num);
    _ts_fit(val, ch1, knob, nk, S, num);
    if (memcmp(build, val2, nk * sizeof(double)) != 0)
    {
        _ts_fit(val2, ch2, knob, nk, S, num);
        if (_ts_gain(S, num, ch1, ch2) > 0.0)
        {
            memcpy(val, val2, nk * sizeof(double));
            memcpy(ch1, ch2, num);
        }
    }

    for (i = 0; i < num; i++)
        gain += S[i].loss[ch0[i]] - S[i].loss[ch1[i]];
    for (c = 0; c < nk; c++)
        nchanged += (val[c] != build[c]);

    if (nchanged > 0 && exp(gain / num) >= 1.005)
    {
        chk = _ts_check(&ndiff, knob, nk, build, val, opt);
        keep = (ndiff > 0 && chk <= 0.0);
    }
    _ts_try(knob, nk, build);

    _ts_print_quality(S, num, 0, ch0, ch1);
    _ts_print_quality(S, num, 1, ch0, ch1);
    if (nchanged == 0)
        fprintf(stderr, "  same values\n");
    else
    {
        fprintf(stderr, "    fitted:");
        for (c = 0; c < nk; c++)
            if (val[c] != build[c])
                fprintf(stderr, " %s %g -> %g",
                        knob[c]->name + strlen("NMOD_POLY_MAT_"), build[c], val[c]);
        if (ndiff > 0)
            fprintf(stderr, "\n    other shapes: %.3f of the build rule (%ld shapes): %s\n",
                    exp(chk / ndiff), (long) ndiff, keep ? "kept" : "dropped");
        else
            fprintf(stderr, "\n    dropped (gain below 0.5%%)\n");
    }
    for (c = 0; c < nk; c++)
        pml_tune_csv(opt, "slices-knob,%s,build,%g,fitted,%g,%s", knob[c]->name,
                     build[c], val[c], keep ? "kept" : "dropped");

    /* set as a whole, the unchanged ones included, as a row of the tables */
    if (keep)
        for (c = 0; c < nk; c++)
            pml_knob_set(knob[c], val[c]);

    flint_free(S);
    flint_free(ch0);
    flint_free(ch1);
    flint_free(ch2);
}
