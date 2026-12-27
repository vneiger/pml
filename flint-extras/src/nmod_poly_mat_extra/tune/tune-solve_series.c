/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Tuner of nmod_poly_mat_solve_series past its basecase (solve_series.c):
 *
 * 1. the leaf widths of the divide and conquer
 *    (NMOD_POLY_MAT_SOLVE_SERIES_LEAF_*): the divide and conquer timed with
 *    leaf widths 2 to 256, one row at precision 2 m d, each knob set to the
 *    width with the smallest geometric mean of time / best over the inputs
 *    it applies to;
 * 2. the factor c of the rule "divide and conquer if prec n <= c m d, else
 *    Dixon", with the leaf widths of step 1: both methods timed at
 *    prec n / (m d) = 0.75 to 4, and c set to the candidate with the
 *    smallest geometric mean of time / best, or to the build value if it is
 *    within 0.5% of it. There are two factors, each fitted on its own moduli:
 *    NMOD_POLY_MAT_SOLVE_SERIES_DIXON_FACTOR_FFT on the FFT prime (a single
 *    transform), NMOD_POLY_MAT_SOLVE_SERIES_DIXON_FACTOR on the others;
 * 3. a check on other degrees, at two values of prec n / (m d) between the
 *    build value and the new factor, where the two choose different methods:
 *    the new factor is kept only if it is not slower there.
 *
 * The rule reads other knobs for prec <= NMOD_POLY_MAT_SOLVE_SERIES_NEAR
 * (d + 1): these precisions are left out of steps 2 and 3.
 *
 * The inputs are past the default bounds of the basecase in
 * _nmod_poly_mat_solve_series_choice (at most 96, for m <= 8 with IFMA, when
 * prec is large next to d): d >= 128 for m <= 8, d >= 64 above. Moduli:
 * 30 and 60 bits, the fft_small-sized prime c 2^k + 1 below 2^50, and with
 * TUNE_TIME=normal or long 50 bits. Included by main.c. */

#include <math.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_linsolve.h"
#include "nmod_poly_mat_extra/impl.h"
#include "tune/pml_tune.h"

typedef struct
{
    nmod_poly_mat_struct * X;
    const nmod_poly_mat_struct * A;
    const nmod_poly_mat_struct * B;
    slong prec;
    slong base;
}
_ss_arg_struct;

static void _ss_run_divconquer(void * p)
{
    _ss_arg_struct * a = p;
    _nmod_poly_mat_solve_series_divconquer(a->X, a->A, a->B, a->prec, a->base, -1);
}

static void _ss_run_dixon(void * p)
{
    _ss_arg_struct * a = p;
    nmod_poly_mat_solve_series_dixon(a->X, a->A, a->B, 0, a->prec);
}

/* A m x m of degree d with A(0) invertible, B n x m of degree d */
static void _ss_inputs(nmod_poly_mat_t A, nmod_poly_mat_t B, slong d,
                       flint_rand_t state)
{
    nmod_mat_t A0;
    nmod_mat_init(A0, A->r, A->c, A->modulus);
    do
    {
        nmod_poly_mat_randtest(A, state, d + 1);
        nmod_poly_mat_evaluate_nmod(A0, A, 0);
    }
    while (nmod_mat_rank(A0) < A->r);
    nmod_mat_clear(A0);
    nmod_poly_mat_randtest(B, state, d + 1);
}

/* the leaf-width knob that applies to (m, d, p), as in
   _solve_series_divconquer_base, and the factor it is multiplied by */
static pml_knob_srcptr _ss_leaf_knob(slong * twice, slong m, slong d, ulong p)
{
#if PML_HAVE_MACHINE_VECTORS
    const slong N = WORD(1) << n_clog2(2 * FLINT_MAX(d, 8));
    const int single = _pml_fft_small_single_transform(p, n_clog2(N), (ulong) m * FLINT_MAX(d, 1));
#else
    const int single = 0;
#endif
    const int big = (FLINT_BIT_COUNT(p) > SOLVE_SERIES_MATMUL_BITS);
    const char * name;

    if (single || big)
        name = (m <= 16) ? "NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SINGLE_SMALL"
               : ((m <= 64) ? "NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SINGLE_MEDIUM"
                            : "NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SINGLE_LARGE");
    else
        name = (m < 128) ? "NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SEVERAL"
                         : "NMOD_POLY_MAT_SOLVE_SERIES_LEAF_SEVERAL_LARGE";
    *twice = (SOLVE_SERIES_IFMA && !big) ? 2 : 1;
    return pml_knob_find(name);
}

/* the moduli of the grid; fft: whether it is the FFT prime */
static slong _ss_primes(ulong * p, const char ** label, int * fft, int level)
{
    slong np = 0;
    p[np] = pml_tune_prime(30), fft[np] = 0, label[np++] = "30";
    if (level >= 1)
        p[np] = pml_tune_prime(50), fft[np] = 0, label[np++] = "50";
    p[np] = pml_tune_fft_prime(), fft[np] = 1, label[np++] = "fft50";
    p[np] = pml_tune_prime(60), fft[np] = 0, label[np++] = "60";
    return np;
}

/* dimensions m of the grid, and the degrees used for each */
static slong _ss_dims(slong * m, int level)
{
    slong k = 0;
    if (level == 0)
    {
        m[k++] = 16; m[k++] = 32;
    }
    else
    {
        m[k++] = 4; m[k++] = 8; m[k++] = 16; m[k++] = 32; m[k++] = 64;
        if (level >= 2)
            m[k++] = 128;
    }
    return k;
}

static slong _ss_degree(slong m, int level, slong which)
{
    const slong d0 = (m <= 8) ? 128 : 64;
    (void) level;
    return d0 << which;
}

#define SS_NBASES 8
#define SS_NRATIOS 8
#define SS_NCAND 12

static void tune_solve_series(const pml_tune_options_struct * opt)
{
    static const double ratios[SS_NRATIOS] = { 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4 };
    static const double cand[SS_NCAND] = { 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2, 2.5, 3, 3.5, 4, 5 };
    const int level = opt->level;
    const double cap = 40 * opt->budget;   /* skip timings expected above */
    ulong primes[4];
    const char * plabel[4];
    int fft[4];
    slong dims[8];
    const slong np = _ss_primes(primes, plabel, fft, level);
    const slong nm = _ss_dims(dims, level);
    const slong nd = (level == 0) ? 1 : 2;
    const slong nn = (level == 0) ? 1 : 3;
    const slong rows[3] = { 1, 2, 4 };
    /* the two factors, indexed by fft[ip] */
    const pml_knob_srcptr kfac[2] = {
        pml_knob_find("NMOD_POLY_MAT_SOLVE_SERIES_DIXON_FACTOR"),
        pml_knob_find("NMOD_POLY_MAT_SOLVE_SERIES_DIXON_FACTOR_FFT") };
    flint_rand_t state;
    slong ip, im, id, in, ir, i, j, f;

    /* leaf-width knobs: log(time / best) summed per knob and candidate
       width 2^(j+1), and the number of inputs */
    pml_knob_srcptr leaf_knob[8];
    double leaf_loss[8][SS_NBASES];
    slong leaf_count[8], nleaf = 0;

    /* factors: log(time / best) of each candidate, and the number of points,
       for each factor and per modulus; the index of the candidate chosen */
    double fac_loss[2][SS_NCAND], fac_loss_p[4][SS_NCAND];
    slong fac_count[2] = { 0, 0 }, fac_count_p[4] = { 0, 0, 0, 0 };
    slong fac_best[2] = { 0, 0 };

    /* check: build value against the new one */
    double chk_old[2] = { 0.0, 0.0 }, chk_new[2] = { 0.0, 0.0 };
    slong chk_count[2] = { 0, 0 };

    flint_rand_init(state);
    memset(fac_loss, 0, sizeof(fac_loss));
    memset(fac_loss_p, 0, sizeof(fac_loss_p));

    pml_tune_csv(opt, "step,bits,m,d,n,prec,variant,seconds,faults");

    /* 1. leaf widths, one row at precision 2 m d */
    for (ip = 0; ip < np; ip++)
    for (im = 0; im < nm; im++)
    {
        const slong m = dims[im], d = _ss_degree(dims[im], level, 0);
        const slong prec = 2 * m * d;
        nmod_poly_mat_t A, B, X;
        _ss_arg_struct arg[SS_NBASES];
        pml_tune_fn fn[SS_NBASES];
        void * args[SS_NBASES];
        pml_tune_timing_struct t[SS_NBASES];
        slong twice, k;
        double best = HUGE_VAL;
        pml_knob_srcptr knob = _ss_leaf_knob(&twice, m, d, primes[ip]);

        nmod_poly_mat_init(A, m, m, primes[ip]);
        nmod_poly_mat_init(B, 1, m, primes[ip]);
        nmod_poly_mat_init(X, 1, m, primes[ip]);
        _ss_inputs(A, B, d, state);

        /* widths 2, 4, ..., 256 */
        for (j = 0; j < SS_NBASES; j++)
        {
            arg[j].X = X; arg[j].A = A; arg[j].B = B;
            arg[j].prec = prec;
            arg[j].base = WORD(2) << j;
            fn[j] = _ss_run_divconquer;
            args[j] = arg + j;
        }
        /* one call at the default width first: skip inputs too slow for
           the budget */
        {
            double w = pml_tune_wtime();
            _nmod_poly_mat_solve_series_divconquer(X, A, B, prec, 0, -1);
            w = pml_tune_wtime() - w;
            if (w * SS_NBASES * 4 > cap)
            {
                pml_tune_csv(opt, "leaf,%s,%ld,%ld,1,%ld,skipped,%g,", plabel[ip],
                             (long) m, (long) d, (long) prec, w);
                nmod_poly_mat_clear(A); nmod_poly_mat_clear(B); nmod_poly_mat_clear(X);
                continue;
            }
        }
        pml_tune_time_interleaved(t, SS_NBASES, fn, args, opt->budget);
        for (j = 0; j < SS_NBASES; j++)
        {
            best = FLINT_MIN(best, t[j].time);
            pml_tune_csv(opt, "leaf,%s,%ld,%ld,1,%ld,base %ld,%.6g,%.3g", plabel[ip],
                         (long) m, (long) d, (long) prec, (long) arg[j].base,
                         t[j].time, t[j].faults);
        }

        /* the knob takes the width w; this input then uses w * twice */
        for (k = 0; k < nleaf && leaf_knob[k] != knob; k++)
            ;
        if (k == nleaf)
        {
            leaf_knob[nleaf] = knob;
            leaf_count[nleaf] = 0;
            memset(leaf_loss[nleaf], 0, sizeof(leaf_loss[nleaf]));
            nleaf++;
        }
        for (j = 0; j < SS_NBASES; j++)
        {
            /* knob width 2^(j+1): base 2^(j+1) * twice, measured if <= 256 */
            const slong jb = j + ((twice == 2) ? 1 : 0);
            leaf_loss[k][j] += (jb < SS_NBASES) ? log(t[jb].time / best) : 1.0;
        }
        leaf_count[k]++;

        nmod_poly_mat_clear(A); nmod_poly_mat_clear(B); nmod_poly_mat_clear(X);
    }

    for (i = 0; i < nleaf; i++)
    {
        slong jbest = 0;
        for (j = 1; j < SS_NBASES; j++)
            if (leaf_loss[i][j] < leaf_loss[i][jbest])
                jbest = j;
        /* keep the build value if it is within 2% of the best, or if fewer
           than two inputs were measured for this knob */
        {
            const double bv = leaf_knob[i]->build_value;
            const slong jbv = (slong) floor(log2(bv) + 0.5) - 1;
            if (jbv >= 0 && jbv < SS_NBASES && (double) (WORD(2) << jbv) == bv
                && (leaf_count[i] < 2
                    || leaf_loss[i][jbv] <= leaf_loss[i][jbest] + leaf_count[i] * log(1.02)))
                jbest = jbv;
        }
        /* a knob measured on a single input is left unset */
        if (leaf_count[i] >= 2)
            pml_knob_set(leaf_knob[i], (double) (WORD(2) << jbest));
        fprintf(stderr, "  %s: %ld (geometric mean %.3f of the best, %ld inputs)\n",
                leaf_knob[i]->name, (long) (WORD(2) << jbest),
                exp(leaf_loss[i][jbest] / leaf_count[i]), (long) leaf_count[i]);
    }

    /* 2. factors: both methods at prec n / (m d) = ratios[ir] */
    for (ip = 0; ip < np; ip++)
    for (im = 0; im < nm; im++)
    for (id = 0; id < nd; id++)
    for (in = 0; in < nn; in++)
    {
        const slong m = dims[im], n = rows[in];
        const slong d = _ss_degree(m, level, id);
        nmod_poly_mat_t A, B, X;
        int skip = 0;

        nmod_poly_mat_init(A, m, m, primes[ip]);
        nmod_poly_mat_init(B, n, m, primes[ip]);
        nmod_poly_mat_init(X, n, m, primes[ip]);
        _ss_inputs(A, B, d, state);

        /* the whole input is skipped if its largest precision would exceed
           the cap: dropping only the largest ratios, where Dixon tends to
           win, would bias the factor upwards */
        {
            const slong prec = (slong) ceil(ratios[SS_NRATIOS - 1] * m * d / n);
            _ss_arg_struct a = { X, A, B, prec, 0 };
            double w = pml_tune_wtime();
            _ss_run_divconquer(&a);
            w = pml_tune_wtime() - w;
            if (w * 2 * 4 > cap)
            {
                pml_tune_csv(opt, "factor,%s,%ld,%ld,%ld,%ld,skipped,%g,", plabel[ip],
                             (long) m, (long) d, (long) n, (long) prec, w);
                skip = 1;
            }
        }

        for (ir = 0; ir < SS_NRATIOS && !skip; ir++)
        {
            const slong prec = (slong) ceil(ratios[ir] * m * d / n);
            _ss_arg_struct a = { X, A, B, prec, 0 };
            pml_tune_fn fn[2] = { _ss_run_divconquer, _ss_run_dixon };
            void * args[2] = { &a, &a };
            pml_tune_timing_struct t[2];
            double best;

            if (prec <= NMOD_POLY_MAT_SOLVE_SERIES_NEAR * (d + 1))
                continue;
            pml_tune_time_interleaved(t, 2, fn, args, opt->budget);
            best = FLINT_MIN(t[0].time, t[1].time);
            pml_tune_csv(opt, "factor,%s,%ld,%ld,%ld,%ld,divconquer,%.6g,%.3g", plabel[ip],
                         (long) m, (long) d, (long) n, (long) prec, t[0].time, t[0].faults);
            pml_tune_csv(opt, "factor,%s,%ld,%ld,%ld,%ld,dixon,%.6g,%.3g", plabel[ip],
                         (long) m, (long) d, (long) n, (long) prec, t[1].time, t[1].faults);
            for (j = 0; j < SS_NCAND; j++)
            {
                const double l = log(((ratios[ir] <= cand[j]) ? t[0].time : t[1].time) / best);
                fac_loss[fft[ip]][j] += l;
                fac_loss_p[ip][j] += l;
            }
            fac_count[fft[ip]]++;
            fac_count_p[ip]++;
        }

        nmod_poly_mat_clear(A); nmod_poly_mat_clear(B); nmod_poly_mat_clear(X);
    }

    for (f = 0; f < 2; f++)
    {
        const char * name = kfac[f]->name + strlen("NMOD_POLY_MAT_SOLVE_SERIES_");
        const double bv = kfac[f]->build_value;
        slong jbest = 0;

        if (fac_count[f] == 0)
            continue;
        for (j = 1; j < SS_NCAND; j++)
            if (fac_loss[f][j] < fac_loss[f][jbest])
                jbest = j;
        fprintf(stderr, "  %s: best candidate %g (geometric mean %.3f of the best, "
                        "%ld points)\n", name, cand[jbest],
                exp(fac_loss[f][jbest] / fac_count[f]), (long) fac_count[f]);
        for (j = 0; j < SS_NCAND; j++)
            if (cand[j] == bv)
            {
                fprintf(stderr, "  %s: build value %g (geometric mean %.3f)\n", name,
                        bv, exp(fac_loss[f][j] / fac_count[f]));
                if (fac_loss[f][j] <= fac_loss[f][jbest] + fac_count[f] * log(1.005))
                    jbest = j;
            }
        fac_best[f] = jbest;
    }

    /* diagnostic: the best factor for each modulus alone, which says whether
       one factor fits all the moduli it is used for */
    for (ip = 0; ip < np; ip++)
    {
        slong jp = 0;
        if (fac_count_p[ip] == 0)
            continue;
        for (j = 1; j < SS_NCAND; j++)
            if (fac_loss_p[ip][j] < fac_loss_p[ip][jp])
                jp = j;
        fprintf(stderr, "  factor at %s bits alone: %g (%.3f of the best; with %g: "
                        "%.3f, %ld points)\n", plabel[ip], cand[jp],
                exp(fac_loss_p[ip][jp] / fac_count_p[ip]), cand[fac_best[fft[ip]]],
                exp(fac_loss_p[ip][fac_best[fft[ip]]] / fac_count_p[ip]),
                (long) fac_count_p[ip]);
    }

    /* 3. check on other degrees between the build value and the candidate */
    for (ip = 0; ip < np; ip++)
    for (im = 0; im < nm; im++)
    {
        const slong m = dims[im], n = 1;
        const slong d = 3 * _ss_degree(m, level, 0) / 2;   /* not in the grid */
        const double c0 = kfac[fft[ip]]->build_value, c1 = cand[fac_best[fft[ip]]];
        const slong precs[2] = { (slong) ceil((2 * c0 + c1) / 3 * m * d),
                                 (slong) ceil((c0 + 2 * c1) / 3 * m * d) };
        nmod_poly_mat_t A, B, X;

        f = fft[ip];
        if (fac_count[f] == 0 || c0 == c1)
            continue;
        nmod_poly_mat_init(A, m, m, primes[ip]);
        nmod_poly_mat_init(B, n, m, primes[ip]);
        nmod_poly_mat_init(X, n, m, primes[ip]);
        _ss_inputs(A, B, d, state);
        for (ir = 0; ir < 2; ir++)
        {
            const slong prec = precs[ir];
            const double r = (double) prec * n / ((double) m * d);
            _ss_arg_struct a = { X, A, B, prec, 0 };
            pml_tune_fn fn[2] = { _ss_run_divconquer, _ss_run_dixon };
            void * args[2] = { &a, &a };
            pml_tune_timing_struct t[2];
            double w = pml_tune_wtime(), best;

            if (prec <= NMOD_POLY_MAT_SOLVE_SERIES_NEAR * (d + 1))
                continue;
            _ss_run_divconquer(&a);
            w = pml_tune_wtime() - w;
            if (w * 2 * 4 > cap)
                continue;
            pml_tune_time_interleaved(t, 2, fn, args, opt->budget);
            best = FLINT_MIN(t[0].time, t[1].time);
            pml_tune_csv(opt, "check,%s,%ld,%ld,%ld,%ld,divconquer,%.6g,%.3g", plabel[ip],
                         (long) m, (long) d, (long) n, (long) prec, t[0].time, t[0].faults);
            pml_tune_csv(opt, "check,%s,%ld,%ld,%ld,%ld,dixon,%.6g,%.3g", plabel[ip],
                         (long) m, (long) d, (long) n, (long) prec, t[1].time, t[1].faults);
            chk_old[f] += log(((r <= c0) ? t[0].time : t[1].time) / best);
            chk_new[f] += log(((r <= c1) ? t[0].time : t[1].time) / best);
            chk_count[f]++;
        }
        nmod_poly_mat_clear(A); nmod_poly_mat_clear(B); nmod_poly_mat_clear(X);
    }

    for (f = 0; f < 2; f++)
    {
        const char * name = kfac[f]->name + strlen("NMOD_POLY_MAT_SOLVE_SERIES_");
        const double c = cand[fac_best[f]];

        if (fac_count[f] == 0)
            continue;
        if (c == kfac[f]->build_value)
        {
            pml_knob_set(kfac[f], c);
            fprintf(stderr, "  %s: %g (build value)\n", name, c);
        }
        else if (chk_count[f] == 0)
            fprintf(stderr, "  %s: build value kept (no other input to check %g)\n",
                    name, c);
        else if (chk_new[f] <= chk_old[f] + 1e-12)
        {
            pml_knob_set(kfac[f], c);
            fprintf(stderr, "  %s: %g (check on %ld other inputs: %.3f of the best, "
                            "build value %.3f)\n", name, c, (long) chk_count[f],
                    exp(chk_new[f] / chk_count[f]), exp(chk_old[f] / chk_count[f]));
        }
        else
            fprintf(stderr, "  %s: build value kept (check on %ld other inputs: "
                            "%.3f against %.3f for %g)\n", name, (long) chk_count[f],
                    exp(chk_old[f] / chk_count[f]), exp(chk_new[f] / chk_count[f]), c);
    }

    flint_rand_clear(state);
}
