/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Fit of the knobs of a rule on random inputs: see pml_tune_rule in
 * pml_tune.h. */

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "tune/pml_tune.h"

/* how many standard deviations a change of a knob has to gain */
#define PTR_NSIGMAS 1.5
/* cap of the ratio time / best time */
#define PTR_MAXRATIO 16.0

typedef struct
{
    const pml_tune_rule_struct * R;
    slong num;
    char * items;       /* num items of size R->size */
    double * loss;      /* num x nvars: log(time / best), at most log 16 */
    double * cost;      /* the same, minimised by the fit */
}
_ptr_data_struct;

#define _PTR_ITEM(D, i) ((void *) ((D)->items + (i) * (D)->R->size))

double pml_tune_logdist(double a, double b)
{
    double la = (a >= 9223372036854775807.0) ? 64.0 : log2(a + 1.0);
    double lb = (b >= 9223372036854775807.0) ? 64.0 : log2(b + 1.0);
    return fabs(la - lb);
}

slong pml_tune_rand_log(flint_rand_t state, double a, double b)
{
    const double u = (double) n_randint(state, UWORD(1) << 30) / (double) (UWORD(1) << 30);
    return (slong) (a * exp(u * log((b + 1.0) / a)));
}

static void _ptr_log(const pml_tune_rule_struct * R, const char * what, const void * item,
                     const double * t, const pml_tune_options_struct * opt)
{
    char label[256];
    slong v;
    if (opt->csv == NULL)
        return;
    R->label(label, sizeof(label), item);
    for (v = 0; v < R->nvars; v++)
        if (t[v] > 0.0)
            pml_tune_csv(opt, "%s,%s,%s,%s,%.3e", R->name, what, label, R->vars[v], t[v]);
}

static void _ptr_measure(_ptr_data_struct * D, flint_rand_t state,
                         const pml_tune_options_struct * opt)
{
    const pml_tune_rule_struct * R = D->R;
    double t[PML_TUNE_MAXVARS];
    slong i, v;

    for (i = 0; i < D->num; i++)
    {
        double * loss = D->loss + i * R->nvars;
        double * cost = D->cost + i * R->nvars;
        double best = HUGE_VAL;

        for (v = 0; v < R->nvars; v++)
            t[v] = -1.0;
        R->random(_PTR_ITEM(D, i), i, state, opt);
        R->time(t, _PTR_ITEM(D, i), ~0u, state, opt);

        for (v = 0; v < R->nvars; v++)
            if (t[v] > 0.0)
                best = FLINT_MIN(best, t[v]);
        for (v = 0; v < R->nvars; v++)
            loss[v] = log((t[v] > 0.0) ? FLINT_MIN(t[v] / best, PTR_MAXRATIO) : PTR_MAXRATIO);
        for (v = 0; v < R->nvars; v++)
        {
            cost[v] = loss[v];
            if (R->reference >= 0 && t[R->reference] > 0.0)
                cost[v] += FLINT_MAX(loss[v] - loss[R->reference], 0.0);
        }
        _ptr_log(R, "fit", _PTR_ITEM(D, i), t, opt);
    }
}

static void _ptr_choices(unsigned char * ch, const _ptr_data_struct * D)
{
    slong i;
    for (i = 0; i < D->num; i++)
        ch[i] = (unsigned char) D->R->choice(_PTR_ITEM(D, i));
}

/* The gain in going from the choices c0 to c1, minus PTR_NSIGMAS times
   sqrt(sum of the squared gains) over the items where the two differ: the
   change is worth it if > 0. The items being a random sample, this asks for
   a mean gain that neither the noise of the timings nor the choice of the
   sample explains, and for more than PTR_NSIGMAS^2 items. */
static double _ptr_gain(const _ptr_data_struct * D, const unsigned char * c0,
                        const unsigned char * c1)
{
    const slong nv = D->R->nvars;
    double gain = 0.0, sq = 0.0;
    slong i;
    for (i = 0; i < D->num; i++)
        if (c0[i] != c1[i])
        {
            const double g = D->cost[i * nv + c0[i]] - D->cost[i * nv + c1[i]];
            gain += g;
            sq += g * g;
        }
    return gain - PTR_NSIGMAS * sqrt(sq);
}

static void _ptr_try(const pml_knob_srcptr * knob, slong nk, const double * val)
{
    slong c;
    for (c = 0; c < nk; c++)
        pml_knob_try(knob[c], val[c]);
}

/* Coordinate descent from val, which receives the values found; ch receives
   the corresponding choices. The candidates of a knob: 2^i and 3 2^i in its
   range (also with i < 0 for a double), the bounds of the range, and the
   build value. Among candidates of equal gain, the closest to the current
   value. */
static void _ptr_fit(double * val, unsigned char * ch, const pml_knob_srcptr * knob,
                     const double * hi, slong nk, const _ptr_data_struct * D)
{
    unsigned char * tmp = flint_malloc(D->num);
    int sweep, changed = 1;
    slong c, i;

    _ptr_try(knob, nk, val);
    _ptr_choices(ch, D);

    for (sweep = 0; sweep < 10 && changed; sweep++)
    {
        changed = 0;
        for (c = 0; c < nk; c++)
        {
            const int e0 = (knob[c]->type == PML_KNOB_TYPE_slong) ? 0 : -8;
            double best = 1e-9, vbest = val[c];

            for (i = 0; i < 160; i++)
            {
                const double v = (i == 0) ? knob[c]->min : (i == 1) ? hi[c]
                                 : (i == 2) ? knob[c]->build_value
                                 : ldexp((i % 2) ? 1.0 : 1.5, e0 + (int) (i - 3) / 2);
                double g;
                if (i > 2 && v >= hi[c])
                    break;
                if (v < knob[c]->min || v > hi[c] || v == val[c]
                    || (e0 == 0 && v != floor(v)))
                    continue;
                pml_knob_try(knob[c], v);
                _ptr_choices(tmp, D);
                g = _ptr_gain(D, ch, tmp);
                if (g > best + 1e-9
                    || (g > best - 1e-9 && vbest != val[c]
                        && pml_tune_logdist(v, val[c]) < pml_tune_logdist(vbest, val[c])))
                {
                    best = g;
                    vbest = v;
                }
            }
            pml_knob_try(knob[c], vbest);
            if (vbest != val[c])
            {
                val[c] = vbest;
                _ptr_choices(ch, D);
                changed = 1;
            }
        }
    }

    /* back to the build value where this loses nothing significant */
    for (c = 0; c < nk; c++)
        if (val[c] != knob[c]->build_value)
        {
            pml_knob_try(knob[c], knob[c]->build_value);
            _ptr_choices(tmp, D);
            if (_ptr_gain(D, tmp, ch) <= 0.0)
            {
                val[c] = knob[c]->build_value;
                memcpy(ch, tmp, D->num);
            }
            else
                pml_knob_try(knob[c], val[c]);
        }

    flint_free(tmp);
}

/* the sum of log(time with the values new / time with old) over random items
   not used by the fit where the two choose different variants, and the
   number of these items in *ndiff */
static double _ptr_check(slong * ndiff, const pml_tune_rule_struct * R,
                         const pml_knob_srcptr * knob, slong nk,
                         const double * old, const double * new,
                         const pml_tune_options_struct * opt)
{
    const slong want = R->ncheck[opt->level];
    void * item = flint_malloc(R->size);
    double t[PML_TUNE_MAXVARS], sum = 0.0;
    flint_rand_t state;
    slong i, v;

    flint_rand_init(state);
    flint_rand_set_seed(state, 8765, 4321);
    *ndiff = 0;
    for (i = 0; i < 100 * want && *ndiff < want; i++)
    {
        int v0, v1;

        R->random(item, i, state, opt);
        _ptr_try(knob, nk, old);
        v0 = R->choice(item);
        _ptr_try(knob, nk, new);
        v1 = R->choice(item);
        if (v0 == v1)
            continue;
        for (v = 0; v < R->nvars; v++)
            t[v] = -1.0;
        R->time(t, item, (1u << v0) | (1u << v1), state, opt);
        if (t[v0] <= 0.0 || t[v1] <= 0.0 || t[v0] == t[v1])
            continue;       /* the same computation, or not timed */
        sum += log(t[v1] / t[v0]);
        ++*ndiff;
        _ptr_log(R, "check", item, t, opt);
    }
    flint_rand_clear(state);
    flint_free(item);
    return sum;
}

/* prints the quality of the choices c0 (build) and c1 (fitted) on group g */
static void _ptr_print_quality(const _ptr_data_struct * D, slong g,
                               const unsigned char * c0, const unsigned char * c1)
{
    const pml_tune_rule_struct * R = D->R;
    double l0 = 0.0, l1 = 0.0, lr = 0.0;
    slong i, n = 0, s0 = 0, s1 = 0;

    for (i = 0; i < D->num; i++)
        if (R->ngroups <= 1 || R->group(_PTR_ITEM(D, i)) == g)
        {
            const double * loss = D->loss + i * R->nvars;
            n++;
            l0 += loss[c0[i]];
            l1 += loss[c1[i]];
            if (R->reference >= 0)
            {
                lr += loss[R->reference];
                s0 += (loss[c0[i]] > loss[R->reference] + log(1.25));
                s1 += (loss[c1[i]] > loss[R->reference] + log(1.25));
            }
        }
    if (n == 0)
        return;
    fprintf(stderr, "  %s: %ld inputs; over the best: build rule %.3f, fitted %.3f",
            (R->ngroups <= 1) ? R->name : R->groups[g], (long) n, exp(l0 / n), exp(l1 / n));
    if (R->reference >= 0)
        fprintf(stderr, ", always \"%s\" %.3f\n    at least 1.25 times slower than \"%s\": "
                        "build rule %ld inputs, fitted %ld", R->vars[R->reference],
                exp(lr / n), R->vars[R->reference], (long) s0, (long) s1);
    fprintf(stderr, "\n");
}

void pml_tune_rule(const pml_tune_rule_struct * R, const pml_tune_options_struct * opt)
{
    _ptr_data_struct D[1];
    unsigned char * ch0, * ch1, * ch2;
    pml_knob_srcptr * knob;
    double * build, * val, * val2, * hi;
    double gain = 0.0, chk = 0.0;
    slong nk = 0, c, i, g, ndiff = 0, nchanged = 0;
    int keep = 0;
    flint_rand_t state;

    D->R = R;
    D->num = R->nitems[opt->level];
    D->items = flint_malloc(D->num * R->size);
    D->loss = flint_malloc(D->num * R->nvars * sizeof(double));
    D->cost = flint_malloc(D->num * R->nvars * sizeof(double));
    ch0 = flint_malloc(D->num);
    ch1 = flint_malloc(D->num);
    ch2 = flint_malloc(D->num);

    knob = flint_malloc(pml_knobs_num * sizeof(pml_knob_srcptr));
    build = flint_malloc(4 * pml_knobs_num * sizeof(double));
    val = build + pml_knobs_num;
    val2 = val + pml_knobs_num;
    hi = val2 + pml_knobs_num;
    for (i = 0; i < pml_knobs_num; i++)
        if (strcmp(pml_knobs[i].module, opt->module) == 0 && R->knob(hi + nk, pml_knobs + i))
        {
            knob[nk] = pml_knobs + i;
            build[nk] = val[nk] = pml_knob_get(knob[nk]);
            val2[nk] = pml_knob_family_default(knob[nk], pml_build_family);
            nk++;
        }

    flint_rand_init(state);
    flint_rand_set_seed(state, 1234, 5678);
    _ptr_measure(D, state, opt);
    flint_rand_clear(state);

    /* from the build values, then from the defaults if they differ */
    _ptr_choices(ch0, D);
    _ptr_fit(val, ch1, knob, hi, nk, D);
    if (memcmp(build, val2, nk * sizeof(double)) != 0)
    {
        _ptr_fit(val2, ch2, knob, hi, nk, D);
        if (_ptr_gain(D, ch1, ch2) > 0.0)
        {
            memcpy(val, val2, nk * sizeof(double));
            memcpy(ch1, ch2, D->num);
        }
    }

    for (i = 0; i < D->num; i++)
        gain += D->loss[i * R->nvars + ch0[i]] - D->loss[i * R->nvars + ch1[i]];
    for (c = 0; c < nk; c++)
        nchanged += (val[c] != build[c]);

    if (nchanged > 0 && exp(gain / D->num) >= 1.005)
    {
        chk = _ptr_check(&ndiff, R, knob, nk, build, val, opt);
        keep = (ndiff > 0 && chk <= 0.0);
    }
    _ptr_try(knob, nk, build);

    for (g = 0; g < FLINT_MAX(R->ngroups, 1); g++)
        _ptr_print_quality(D, g, ch0, ch1);
    if (nchanged == 0)
        fprintf(stderr, "  same values\n");
    else
    {
        fprintf(stderr, "    fitted:");
        for (c = 0; c < nk; c++)
            if (val[c] != build[c])
                fprintf(stderr, " %s %g -> %g", knob[c]->name + strlen(R->prefix),
                        build[c], val[c]);
        if (ndiff > 0)
            fprintf(stderr, "\n    other inputs: %.3f of the build rule (%ld inputs): %s\n",
                    exp(chk / ndiff), (long) ndiff, keep ? "kept" : "dropped");
        else
            fprintf(stderr, "\n    dropped (%s)\n", (exp(gain / D->num) >= 1.005)
                    ? "no other input differs" : "gain below 0.5%");
    }
    for (c = 0; c < nk; c++)
        pml_tune_csv(opt, "%s,knob,%s,build,%g,fitted,%g,%s", R->name, knob[c]->name,
                     build[c], val[c], keep ? "kept" : "dropped");

    /* set as a whole, the unchanged ones included */
    if (keep)
        for (c = 0; c < nk; c++)
            pml_knob_set(knob[c], val[c]);

    flint_free(knob);
    flint_free(build);
    flint_free(D->items);
    flint_free(D->loss);
    flint_free(D->cost);
    flint_free(ch0);
    flint_free(ch1);
    flint_free(ch2);
}
