/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Tuning framework: timings, page faults, primes and the CSV log shared by
 * the tuners (see pml_tune.h). */

/* clock_gettime and getrusage with -std=c11; clock_gettime_nsec_np and
   CLOCK_UPTIME_RAW on macOS */
#if defined(__APPLE__)
# define _DARWIN_C_SOURCE
#elif !defined(_POSIX_C_SOURCE)
# define _POSIX_C_SOURCE 200809L
#endif

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>
#include <time.h>
#include <sys/resource.h>

#include <flint/flint.h>
#include <flint/ulong_extras.h>

#include "tune/pml_tune.h"

/* CLOCK_MONOTONIC ticks in microseconds on macOS; CLOCK_UPTIME_RAW, read
   in nanoseconds, follows the timebase of the processor (41.7 ns on Apple
   silicon) */
double pml_tune_wtime(void)
{
#if defined(__APPLE__)
    return 1e-9 * (double) clock_gettime_nsec_np(CLOCK_UPTIME_RAW);
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double) ts.tv_sec + 1e-9 * (double) ts.tv_nsec;
#endif
}

/* the smallest step of pml_tune_wtime seen in a few tries: its resolution,
   or the cost of a call if that is larger */
double pml_tune_wtick(void)
{
    static double tick = 0.0;
    if (tick == 0.0)
    {
        double best = HUGE_VAL, a, b;
        int i;
        for (i = 0; i < 20; i++)
        {
            a = pml_tune_wtime();
            while ((b = pml_tune_wtime()) == a)
                ;
            best = FLINT_MIN(best, b - a);
        }
        tick = best;
    }
    return tick;
}

static double _pml_tune_faults(void)
{
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return (double) ru.ru_minflt + (double) ru.ru_majflt;
}

/* The number of calls of fn per timing, so that very short calls are
   timed in batches: the smallest power of 2 whose total time is at least
   1/1000 of the budget, 10 microseconds and 1000 ticks of the clock. The
   time per call comes from `per_call`, a warm call, or, when that lasts
   less than 100 ticks, from batches of 2, 4, ... calls timed until one
   lasts that long. */
static slong _pml_tune_batch(pml_tune_fn fn, void * arg, double budget, double per_call)
{
    const double tick = pml_tune_wtick();
    const double target = FLINT_MAX(FLINT_MAX(budget * 1e-3, 1e-5), 1000 * tick);
    slong b, j;

    for (b = 1; per_call * b < 100 * tick && b < (WORD(1) << 20); )
    {
        double w;
        b *= 2;
        w = pml_tune_wtime();
        for (j = 0; j < b; j++)
            fn(arg);
        w = pml_tune_wtime() - w;
        per_call = w / (double) b;
    }
    if (per_call <= 0.0)
        per_call = 1e-9;

    for (b = 1; b * per_call < target && b < (WORD(1) << 20); )
        b *= 2;
    return b;
}

void pml_tune_time_interleaved(pml_tune_timing_struct * t, slong k,
                               const pml_tune_fn * fns, void * const * args,
                               double budget)
{
    slong i, r, j;
    slong * batch;
    double * faults, * calls;
    int * islong, * once;
    double start, best = HUGE_VAL;
    slong nclose = 0;

    batch = flint_malloc(k * sizeof(slong));
    faults = flint_malloc(k * sizeof(double));
    calls = flint_malloc(k * sizeof(double));
    islong = flint_malloc(k * sizeof(int));
    once = flint_malloc(k * sizeof(int));

    /* warm-up: one call each. A call of at least half the budget is long:
       its first-call costs are small next to it, so the warm-up counts as
       its first timing, and one round follows, two calls in all. For the
       others, a second call, without the first-call
       costs, gives the batch size. Calls of PML_TUNE_ONCE seconds or more
       have no round, see below */
    for (i = 0; i < k; i++)
    {
        double f0 = _pml_tune_faults(), w = pml_tune_wtime();
        fns[i](args[i]);
        w = pml_tune_wtime() - w;
        f0 = _pml_tune_faults() - f0;
        once[i] = (w >= PML_TUNE_ONCE);
        islong[i] = (w >= budget / 2);
        t[i].time = islong[i] ? w : HUGE_VAL;
        t[i].reps = islong[i] ? 1 : 0;
        if (islong[i])
            batch[i] = 1;
        else
        {
            double w2 = pml_tune_wtime();
            fns[i](args[i]);
            w2 = pml_tune_wtime() - w2;
            batch[i] = _pml_tune_batch(fns[i], args[i], budget / k, FLINT_MIN(w, w2));
            if (batch[i] == 1)      /* long enough to count as a timing */
            {
                t[i].time = w2;
                t[i].reps = 1;
            }
        }
        faults[i] = once[i] ? f0 : 0.0;
        calls[i] = once[i] ? 1.0 : 0.0;
    }

    /* rounds: each function in turn; a long one for one round, the others
       for at least 3 rounds, then until the budget is spent */
    start = pml_tune_wtime();
    for (r = 0; r < 1000; r++)
    {
        int active = 0;

        for (i = 0; i < k; i++)
        {
            double f0, w;

            if (once[i] ? 1 : islong[i] ? (r >= 1)
                          : (r >= 3 && pml_tune_wtime() - start >= budget))
                continue;
            active = 1;

            f0 = _pml_tune_faults();
            w = pml_tune_wtime();
            for (j = 0; j < batch[i]; j++)
                fns[i](args[i]);
            w = (pml_tune_wtime() - w) / (double) batch[i];
            faults[i] += _pml_tune_faults() - f0;
            calls[i] += (double) batch[i];
            if (w < t[i].time)
                t[i].time = w;
            t[i].reps++;
        }
        if (!active)
            break;
    }

    /* very long calls ran once: those close to the fastest run again if there
       are two such functions */
    for (i = 0; i < k; i++)
        best = FLINT_MIN(best, t[i].time);
    for (i = 0; i < k; i++)
        nclose += (t[i].time <= 1.05 * best);
    for (i = 0; i < k && nclose >= 2; i++)
        if (once[i] && t[i].time <= 1.05 * best)
        {
            double f0 = _pml_tune_faults(), w = pml_tune_wtime();
            fns[i](args[i]);
            w = pml_tune_wtime() - w;
            faults[i] += _pml_tune_faults() - f0;
            calls[i] += 1.0;
            t[i].reps++;
            if (w < t[i].time)
                t[i].time = w;
        }
    for (i = 0; i < k; i++)
        t[i].faults = faults[i] / calls[i];

    flint_free(batch);
    flint_free(faults);
    flint_free(calls);
    flint_free(islong);
    flint_free(once);
}

void pml_tune_time(pml_tune_timing_struct * t, pml_tune_fn fn, void * arg,
                   double budget)
{
    pml_tune_time_interleaved(t, 1, &fn, &arg, budget);
}

ulong pml_tune_prime(int bits)
{
    ulong p = (bits >= FLINT_BITS) ? UWORD_MAX : (UWORD(1) << bits) - 1;
    while (p > 2 && !n_is_prime(p))
        p -= 2;
    return p;
}

/* c 2^k + 1 with k as large as possible, below 2^50: the size of the primes
   of fft_small, with many roots of unity of order a power of 2 */
ulong pml_tune_fft_prime(void)
{
    int k;
    ulong c;
    for (k = 44; k >= 30; k--)
        for (c = (UWORD(1) << (50 - k)) - 1; c >= 1; c -= 2)
            if (n_is_prime((c << k) + 1))
                return (c << k) + 1;
    return pml_tune_prime(50);
}

void pml_tune_csv(const pml_tune_options_struct * opt, const char * fmt, ...)
{
    va_list ap;
    if (opt->csv == NULL)
        return;
    va_start(ap, fmt);
    vfprintf(opt->csv, fmt, ap);
    va_end(ap);
    fputc('\n', opt->csv);
    fflush(opt->csv);
}

double pml_tune_loss(double chosen, double best)
{
    return (best > 0.0) ? chosen / best : 1.0;
}
