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
   Shared by the profiles p-approximant_basis and p-kernel: the wall-clock
   time in milliseconds, and the interleaved timing of a few variants of
   one computation. (Not in tune_impl.h, whose static functions would be
   reported unused by -Wall in these profiles.)
*/

#ifndef NMOD_POLY_MAT_EXTRA_TIMING_IMPL_H
#define NMOD_POLY_MAT_EXTRA_TIMING_IMPL_H

#include <time.h>

#include <flint/flint.h>

#define TIMING_MAX_VARIANTS 16

static inline double
_now_ms(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1e3 + ts.tv_nsec * 1e-6;
}

/* times per run of nv <= TIMING_MAX_VARIANTS variants of a computation
 * (run(v, ctx) runs variant v once), interleaved: for each variant, batches
 * of runs whose size is doubled until a batch takes at least 20 ms (or a run
 * 1 s); then two more rounds of one batch per variant (variants beyond 1 s
 * excepted); t[v] is the best time per run of variant v, in ms */
static inline void
_time_variants(double * t, int nv, void (* run)(int, void *), void * ctx)
{
    slong reps[TIMING_MAX_VARIANTS];

    FLINT_ASSERT(nv <= TIMING_MAX_VARIANTS);

    for (int v = 0; v < nv; v++)
    {
        reps[v] = 1;
        for (;;)
        {
            double t0 = _now_ms();
            for (slong i = 0; i < reps[v]; i++)
                run(v, ctx);
            t[v] = _now_ms() - t0;
            if (t[v] >= 20 || reps[v] >= (WORD(1) << 20))
                break;
            reps[v] *= 2;
        }
        t[v] /= reps[v];
    }
    for (int r = 0; r < 2; r++)
        for (int v = 0; v < nv; v++)
        {
            double t0, tt;
            if (t[v] >= 1000)
                continue;
            t0 = _now_ms();
            for (slong i = 0; i < reps[v]; i++)
                run(v, ctx);
            tt = (_now_ms() - t0) / reps[v];
            if (tt < t[v])
                t[v] = tt;
        }
}

#endif
