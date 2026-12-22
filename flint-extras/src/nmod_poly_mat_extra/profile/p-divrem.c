/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* clock_gettime with -std=c11 (glibc), clock_gettime_nsec_np (macOS) */
#if defined(__APPLE__)
# ifndef _DARWIN_C_SOURCE
#  define _DARWIN_C_SOURCE
# endif
#elif !defined(_POSIX_C_SOURCE)
# define _POSIX_C_SOURCE 200809L
#endif

#include <stdlib.h>  // for atoi, getenv
#include <string.h>  // for strcmp
#include <time.h>    // for clock_gettime, clock_gettime_nsec_np

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/profiler.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_division.h"
#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_utils.h"

/* times the division with remainder of a random k x n matrix A of degree
 * < degA by an m x n matrix B (with the options method and rem of the
 * underscore variants, default -1 and -1: the remainder by a full product,
 * then as given by rem), for the input types:
 *  0 -> divrem_right, B m x m random of degree degB (column reduced)
 *  1 -> divrem_right, B m x m column reduced, column degrees increasing
 *       from about 0 to about 2 degB (unbalanced)
 *  2 -> reduce, B m x n in Popov form (zero shift, ROW_LOWER), pivots on
 *       the last m columns, pivot degrees degB
 *  3 -> reduce, B as in 2 with pivot degrees from 0 to 2 degB
 *  4 -> reduce, B in s-Popov form for s = (0, degB, 2 degB, ...), pivot
 *       degrees degB (the entries left of the pivots have large degree)
 *  5 -> reduce, B m x n random of degree degB (includes the weak Popov form
 *       and its normalization)
 *  6 -> fixed divisor B m x m random of degree degB (column reduced), quotient
 *       length bound degA - degB + 1: times the initialization (with clear),
 *       one division with the precomputation, one without
 *       (divrem_right_column_reduced), and prints the break-even number of
 *       divisions
 *  7 -> divrem_right, B m x m random with a random degree pattern (entry
 *       lengths uniform in [1, 2 degB + 1], about one in eight entries zero),
 *       neither column nor row reduced: shifts from the potentials of the
 *       assignment problem, then the column reduction
 * prints the times in seconds (best of 3 batches of at least 50 ms) */

#define TIME_IT(call, res)                                      \
    do {                                                        \
        double best = 0.0;                                      \
        for (slong rep = 0; rep < 3; rep++)                     \
        {                                                       \
            slong reps = 1;                                     \
            double el;                                          \
            timeit_t t;                                         \
            while (1)                                           \
            {                                                   \
                timeit_start(t);                                \
                for (slong r = 0; r < reps; r++)                \
                    call;                                       \
                timeit_stop(t);                                 \
                if (t->wall >= 50)                              \
                {                                               \
                    el = t->wall / 1000.0 / reps;               \
                    break;                                      \
                }                                               \
                reps *= 2;                                      \
            }                                                   \
            if (rep == 0 || el < best)                          \
                best = el;                                      \
        }                                                       \
        res = best;                                             \
    } while (0)

static void _build_input(nmod_poly_mat_t B, slong ** shift, slong type, slong degB,
                         flint_rand_t state)
{
    const slong m = B->r, n = B->c;
    *shift = NULL;
    if (type == 0 || type == 5)
        nmod_poly_mat_rand(B, state, degB + 1);
    else if (type == 1)
    {
        slong * clen = flint_malloc(n * sizeof(slong));
        for (slong j = 0; j < n; j++)
            clen[j] = 1 + (2 * degB * j) / FLINT_MAX(n - 1, 1);
        nmod_poly_mat_rand_column_degree(B, state, clen);
        flint_free(clen);
    }
    else
    {
        slong * piv = flint_malloc(2 * m * sizeof(slong));
        slong * pdeg = piv + m;
        for (slong i = 0; i < m; i++)
        {
            piv[i] = n - m + i;
            pdeg[i] = (type == 3) ? (2 * degB * i) / FLINT_MAX(m - 1, 1) : degB;
        }
        if (type == 4)
        {
            *shift = flint_malloc(n * sizeof(slong));
            for (slong j = 0; j < n; j++)
                (*shift)[j] = j * degB;
        }
        nmod_poly_mat_rand_popov(B, state, piv, pdeg, *shift, ROW_LOWER);
        flint_free(piv);
    }
}

/*------------------------------------------------------------*/
/* grid mode, for tuning the thresholds                       */
/*------------------------------------------------------------*/

/* `p-divrem grid test nbits k m degB degA x`: times several configurations
 * on the same inputs (fixed seed), interleaved: PDIVREM_REPS rounds (default
 * 5), each configuration being timed in each round by a batch of at least
 * PDIVREM_MS milliseconds (default 20); keeps the minimum per configuration.
 * Prints one line per configuration, `T,test,nbits,k,m,degB,degA,x,config,
 * seconds`, and `T,...,MISMATCH,0` if two configurations which should give
 * the same output differ. The modulus is nextprime(2^(nbits-1)), or, if
 * nbits ends with f (such as 50f), the smallest prime p = c 2^(nbits-12) + 1
 * with p > 2^(nbits-1) (a prime which supports the direct fft_small
 * transforms when nbits <= 50). The tests (B is m x m, A is k x m, deg(A) <
 * degA, except where said):
 *  sb       series (method 0), schoolbook (method 2), auto (rule), with the
 *           quotient length sigma = degA - degB and deg(A[:,j]) < cdeg(B)[j] +
 *           sigma; x = 0: B random of degree degB; x = 1: column degrees of B
 *           increasing linearly from 0 to 2 degB; x = 2: half of the column
 *           degrees 0, half 2 degB; x = 3: B = identity with its last column
 *           replaced by a column of degree m degB (Hermite-like); in all
 *           cases, the average column degree is about degB;
 *  rowgrp   B random of degree degB, the first k/2 rows of A of degree <
 *           degA, the others of degree < x: one series solution for all
 *           rows (method 1), or one per half (two calls with method 1;
 *           quotients and remainders in both cases);
 *  colgrp   R = A - Q B by _nmod_poly_mat_sub_mul_wrap, Q of length degA, B
 *           with columns of degree degB (first half) and x (second half): one
 *           product at N = x, or one per half at N = degB and x, by the rule
 *           (*_rule) or by low products (*_low);
 *  entry    m = 1, B of degree degB: nmod_poly_divrem on each entry (flint),
 *           the matrix code (matrix), auto;
 *  precomp  fixed divisor B random of degree degB, quotient length bound
 *           degA - degB: initialization (with clear) and one division for the
 *           series (init0, with0) and the schoolbook (init2, with2; only if
 *           degB (degA - degB) <= 4096), one division without
 *           precomputation (without, which is also the choice none), and the
 *           choice of the rule (config choice, value 0, 1 or 2);
 *  wrap     rem 2 (low products) and rem 3 (rule of the wrapped products),
 *           default method; x = 0: B random of degree degB; x = 1: B =
 *           identity with its last column replaced by a column of degree degB
 *           (Hermite-like, one long column), quotient length degA (deg(A[:,j])
 *           < cdeg(B)[j] + degA); x = 2: as 0, with the rows k/2.. of A of
 *           degree degB + 2; x = 3: column degrees (degB/8, ..., degB/8,
 *           degB), quotient length degA as for x = 1;
 *  path     end to end, x = the input type of the usual mode (0 to 5, 7;
 *           n = 2m for the types 2 to 5): auto, and every (method, rem) in
 *           {0, 1, 2} x {0, 2, 3} (cMR); for type 7, the potentials (auto)
 *           and the column reduction (colred). */

typedef struct
{
    const char * test;
    slong x;
    slong nconf;
    const char * names[16];
    int opt[16][2];
    nmod_poly_mat_t A, B, A1, A2, B1, B2, Q, P1, P2;
    slong * shift;
    slong sigma;
    nmod_poly_mat_divrem_precomp_t pre[3];
}
_grid_struct;

/* runs configuration c, output in (Q, R) when meaningful */
static void _grid_call(_grid_struct * G, slong c, nmod_poly_mat_t Q, nmod_poly_mat_t R)
{
    const char * t = G->test;
    const char * name = G->names[c];
    if (!strcmp(t, "sb") || !strcmp(t, "wrap"))
        _nmod_poly_mat_divrem_right_column_reduced(Q, R, G->A, G->B, G->opt[c][0], G->opt[c][1]);
    else if (!strcmp(t, "path") && G->x <= 1)
        _nmod_poly_mat_divrem_right(Q, R, G->A, G->B, G->opt[c][0], G->opt[c][1], 1, NULL);
    else if (!strcmp(t, "path") && G->x == 7)
        _nmod_poly_mat_divrem_right(Q, R, G->A, G->B, -1, -1, G->opt[c][0], NULL);
    else if (!strcmp(t, "path"))
        _nmod_poly_mat_reduce(R, Q, G->A, G->B, G->shift, ROW_LOWER, G->opt[c][0], G->opt[c][1]);
    else if (!strcmp(t, "rowgrp"))
    {
        if (c == 0)
            _nmod_poly_mat_divrem_right_column_reduced(Q, R, G->A, G->B, 1, -1);
        else
        {
            _nmod_poly_mat_divrem_right_column_reduced(G->P1, G->B1, G->A1, G->B, 1, -1);
            _nmod_poly_mat_divrem_right_column_reduced(G->P2, G->B2, G->A2, G->B, 1, -1);
        }
    }
    else if (!strcmp(t, "colgrp"))
    {
        const int method = (c % 2 == 0) ? -1 : 0;
        if (c < 2)
            _nmod_poly_mat_sub_mul_wrap(R, G->A, G->Q, G->B, G->x, method);
        else
        {
            _nmod_poly_mat_sub_mul_wrap(G->P1, G->A1, G->Q, G->B1, G->sigma, method);
            _nmod_poly_mat_sub_mul_wrap(G->P2, G->A2, G->Q, G->B2, G->x, method);
        }
    }
    else if (!strcmp(t, "entry"))
    {
        if (c == 0)
            for (slong i = 0; i < G->A->r; i++)
                nmod_poly_divrem(nmod_poly_mat_entry(Q, i, 0), nmod_poly_mat_entry(R, i, 0),
                                 nmod_poly_mat_entry(G->A, i, 0), nmod_poly_mat_entry(G->B, 0, 0));
        else
            _nmod_poly_mat_divrem_right_column_reduced(Q, R, G->A, G->B, G->opt[c][0], -1);
    }
    else if (!strcmp(t, "precomp"))
    {
        if (!strncmp(name, "init", 4))
        {
            _nmod_poly_mat_divrem_precomp_init(G->pre[1], G->B, G->sigma, G->opt[c][0]);
            nmod_poly_mat_divrem_precomp_clear(G->pre[1]);
        }
        else if (!strncmp(name, "with", 4) && strcmp(name, "without"))
            nmod_poly_mat_divrem_precomp(Q, R, G->A, G->pre[G->opt[c][0]]);
        else
            nmod_poly_mat_divrem_right_column_reduced(Q, R, G->A, G->B);
    }
}

/* wall-clock time in seconds, with a resolution of one nanosecond (on
 * macOS, clock_gettime(CLOCK_MONOTONIC) only has one microsecond) */
static double _grid_now(void)
{
#if defined(__APPLE__)
    return 1e-9 * (double) clock_gettime_nsec_np(CLOCK_UPTIME_RAW);
#else
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
#endif
}

/* time of one call of configuration c, by batches of at least minms
 * milliseconds (at least 1 ms, that is, 10^6 clock ticks) */
static double _grid_time(_grid_struct * G, slong c, nmod_poly_mat_t Q, nmod_poly_mat_t R,
                         double minms)
{
    const double minsec = FLINT_MAX(minms, 1.0) / 1000.0;
    slong reps = 1;
    while (1)
    {
        const double t0 = _grid_now();
        for (slong r = 0; r < reps; r++)
            _grid_call(G, c, Q, R);
        const double el = _grid_now() - t0;
        if (el >= minsec)
            return el / reps;
        reps *= 2;
    }
}

static void _grid_conf(_grid_struct * G, const char * name, int o0, int o1)
{
    G->names[G->nconf] = name;
    G->opt[G->nconf][0] = o0;
    G->opt[G->nconf][1] = o1;
    G->nconf++;
}

/* nextprime(2^(bits-1)), or, if fft is nonzero, the smallest prime c
 * 2^(bits-12) + 1 above 2^(bits-1) (bits >= 14) */
static ulong _grid_prime(slong bits, int fft)
{
    if (!fft)
        return n_nextprime(UWORD(1) << (bits - 1), 0);
    for (ulong c = UWORD(1) << 11; ; c++)
    {
        const ulong p = (c << (bits - 12)) + 1;
        if (n_is_prime(p))
            return p;
    }
}

static int _grid_main(int argc, char ** argv)
{
    if (argc != 7)
    {
        flint_printf("Usage: `p-divrem grid [test] [nbits] [k] [m] [degB] [degA] [x]`, see the source\n");
        return 1;
    }
    _grid_struct G[1];
    G->test = argv[0];
    const char * sbits = argv[1];
    const slong bits = atoi(sbits);
    const slong k = atoi(argv[2]);
    const slong m = !strcmp(G->test, "entry") ? 1 : atoi(argv[3]);
    const slong degB = atoi(argv[4]);
    const slong degA = atoi(argv[5]);
    G->x = atoi(argv[6]);
    const slong n = (!strcmp(G->test, "path") && G->x >= 2 && G->x <= 5) ? 2 * m : m;
    const ulong p = _grid_prime(bits, sbits[strlen(sbits) - 1] == 'f');
    const slong reps = getenv("PDIVREM_REPS") ? atoi(getenv("PDIVREM_REPS")) : 5;
    const double minms = getenv("PDIVREM_MS") ? atof(getenv("PDIVREM_MS")) : 20.0;
    const char * t = G->test;
    int compare = 1;  /* whether all configurations give the same (Q, R) */

    flint_rand_t state;
    flint_rand_init(state);
    flint_rand_set_seed(state, 1234, 5678);

    G->nconf = 0;
    G->shift = NULL;
    G->sigma = 0;
    nmod_poly_mat_init(G->A, k, n, p);
    nmod_poly_mat_init(G->B, m, n, p);
    nmod_poly_mat_init(G->Q, k, m, p);
    nmod_poly_mat_init(G->A1, 0, 0, p);
    nmod_poly_mat_init(G->A2, 0, 0, p);
    nmod_poly_mat_init(G->B1, 0, 0, p);
    nmod_poly_mat_init(G->B2, 0, 0, p);
    nmod_poly_mat_init(G->P1, 0, 0, p);
    nmod_poly_mat_init(G->P2, 0, 0, p);

    if (!strcmp(t, "sb") || (!strcmp(t, "wrap") && (G->x == 1 || G->x == 3)))
    {
        /* B with the column degrees of the shape x, deg(A[:,j]) < cdeg(B)[j] +
         * sigma */
        const slong sigma = !strcmp(t, "sb") ? FLINT_MAX(degA - degB, 1) : degA;
        slong * clen = FLINT_ARRAY_ALLOC(m, slong);
        const int hermite = (!strcmp(t, "sb") && G->x == 3) || (!strcmp(t, "wrap") && G->x == 1);
        for (slong j = 0; j < m; j++)
        {
            if (!strcmp(t, "wrap"))
                clen[j] = 1 + ((j == m - 1) ? degB : (G->x == 3) ? degB / 8 : 0);
            else if (G->x == 1)
                clen[j] = 1 + (2 * degB * j) / FLINT_MAX(m - 1, 1);
            else if (G->x == 2)
                clen[j] = 1 + ((j < m / 2) ? 0 : 2 * degB);
            else if (G->x == 3)
                clen[j] = 1 + ((j == m - 1) ? m * degB : 0);
            else
                clen[j] = degB + 1;
        }
        if (hermite)
        {
            /* identity, with the last column of length clen[m-1], monic
             * diagonal entry */
            nmod_poly_mat_one(G->B);
            for (slong i = 0; i < m; i++)
                nmod_poly_rand(nmod_poly_mat_entry(G->B, i, m - 1), state, clen[m - 1] - 1);
            nmod_poly_set_coeff_ui(nmod_poly_mat_entry(G->B, m - 1, m - 1), clen[m - 1] - 1, 1);
        }
        else
            nmod_poly_mat_rand_column_degree(G->B, state, clen);
        for (slong i = 0; i < k; i++)
            for (slong j = 0; j < m; j++)
                nmod_poly_rand(nmod_poly_mat_entry(G->A, i, j), state, clen[j] - 1 + sigma);
        flint_free(clen);
    }
    else if (!strcmp(t, "entry") || !strcmp(t, "precomp") || !strcmp(t, "rowgrp")
             || !strcmp(t, "wrap"))
    {
        nmod_poly_mat_rand(G->B, state, degB + 1);
        for (slong i = 0; i < k; i++)
            for (slong j = 0; j < m; j++)
            {
                slong len = degA;
                if (!strcmp(t, "rowgrp") && i >= k / 2)
                    len = G->x;
                else if (!strcmp(t, "wrap") && G->x == 2 && i >= k / 2)
                    len = degB + 3;
                nmod_poly_rand(nmod_poly_mat_entry(G->A, i, j), state, len);
            }
    }

    if (!strcmp(t, "sb"))
    {
        _grid_conf(G, "series", 0, -1);
        _grid_conf(G, "schoolbook", 2, -1);
        _grid_conf(G, "auto", -1, -1);
    }
    else if (!strcmp(t, "rowgrp"))
    {
        const slong h = k / 2;
        nmod_poly_mat_clear(G->A1);
        nmod_poly_mat_clear(G->A2);
        nmod_poly_mat_clear(G->P1);
        nmod_poly_mat_clear(G->P2);
        nmod_poly_mat_init(G->A1, h, m, p);
        nmod_poly_mat_init(G->A2, k - h, m, p);
        nmod_poly_mat_init(G->P1, h, m, p);
        nmod_poly_mat_init(G->P2, k - h, m, p);
        /* B1, B2: the remainders of the halves */
        nmod_poly_mat_clear(G->B1);
        nmod_poly_mat_clear(G->B2);
        nmod_poly_mat_init(G->B1, h, m, p);
        nmod_poly_mat_init(G->B2, k - h, m, p);
        for (slong i = 0; i < k; i++)
            for (slong j = 0; j < m; j++)
                nmod_poly_set((i < h) ? nmod_poly_mat_entry(G->A1, i, j)
                                      : nmod_poly_mat_entry(G->A2, i - h, j),
                              nmod_poly_mat_entry(G->A, i, j));
        _grid_conf(G, "one", 1, -1);
        _grid_conf(G, "split", 1, -1);
        compare = 0;
    }
    else if (!strcmp(t, "colgrp"))
    {
        /* columns 0..h-1 of degree degB, h..m-1 of degree x */
        const slong h = m / 2;
        slong * clen = FLINT_ARRAY_ALLOC(m, slong);
        for (slong j = 0; j < m; j++)
            clen[j] = (j < h) ? degB + 1 : G->x + 1;
        nmod_poly_mat_rand_column_degree(G->B, state, clen);
        flint_free(clen);
        nmod_poly_mat_rand(G->Q, state, degA);
        nmod_poly_mat_rand(G->A, state, G->x);
        G->sigma = degB;
        nmod_poly_mat_clear(G->A1);
        nmod_poly_mat_clear(G->A2);
        nmod_poly_mat_clear(G->B1);
        nmod_poly_mat_clear(G->B2);
        nmod_poly_mat_clear(G->P1);
        nmod_poly_mat_clear(G->P2);
        nmod_poly_mat_init(G->A1, k, h, p);
        nmod_poly_mat_init(G->A2, k, m - h, p);
        nmod_poly_mat_init(G->B1, m, h, p);
        nmod_poly_mat_init(G->B2, m, m - h, p);
        nmod_poly_mat_init(G->P1, k, h, p);
        nmod_poly_mat_init(G->P2, k, m - h, p);
        for (slong j = 0; j < m; j++)
        {
            for (slong i = 0; i < k; i++)
                nmod_poly_set((j < h) ? nmod_poly_mat_entry(G->A1, i, j)
                                      : nmod_poly_mat_entry(G->A2, i, j - h),
                              nmod_poly_mat_entry(G->A, i, j));
            for (slong i = 0; i < m; i++)
                nmod_poly_set((j < h) ? nmod_poly_mat_entry(G->B1, i, j)
                                      : nmod_poly_mat_entry(G->B2, i, j - h),
                              nmod_poly_mat_entry(G->B, i, j));
        }
        _grid_conf(G, "one_rule", 0, 0);
        _grid_conf(G, "one_low", 0, 0);
        _grid_conf(G, "split_rule", 0, 0);
        _grid_conf(G, "split_low", 0, 0);
        compare = 0;
    }
    else if (!strcmp(t, "entry"))
    {
        _grid_conf(G, "flint", 0, 0);
        _grid_conf(G, "matrix", 0, 0);
        _grid_conf(G, "auto", -1, 0);
    }
    else if (!strcmp(t, "precomp"))
    {
        G->sigma = FLINT_MAX(degA - degB, 1);
        _nmod_poly_mat_divrem_precomp_init(G->pre[0], G->B, G->sigma, 0);
        _grid_conf(G, "init0", 0, 0);
        _grid_conf(G, "with0", 0, 0);
        if (degB * G->sigma <= 4096)
        {
            _nmod_poly_mat_divrem_precomp_init(G->pre[2], G->B, G->sigma, 2);
            _grid_conf(G, "init2", 2, 0);
            _grid_conf(G, "with2", 2, 0);
        }
        _grid_conf(G, "without", 0, 0);
    }
    else if (!strcmp(t, "wrap"))
    {
        _grid_conf(G, "rem2", -1, 2);
        _grid_conf(G, "rem3", -1, 3);
    }
    else if (!strcmp(t, "path"))
    {
        static const char * cname[12] = {"c00", "c01", "c02", "c03", "c10", "c11",
                                         "c12", "c13", "c20", "c21", "c22", "c23"};
        if (G->x == 7)
        {
            fmpz_mat_t lens;
            fmpz_mat_init(lens, m, m);
            for (slong i = 0; i < m; i++)
                for (slong j = 0; j < m; j++)
                    fmpz_set_si(fmpz_mat_entry(lens, i, j),
                                (n_randint(state, 8) == 0) ? 0 : 1 + n_randint(state, 2 * degB + 1));
            nmod_poly_mat_rand_degree_matrix(G->B, state, lens);
            fmpz_mat_clear(lens);
            _grid_conf(G, "auto", 1, 0);
            _grid_conf(G, "colred", 0, 0);
        }
        else
        {
            _build_input(G->B, &G->shift, G->x, degB, state);
            _grid_conf(G, "auto", -1, -1);
            for (int c = 0; c < 12; c++)
                if (c % 4 != 1)
                    _grid_conf(G, cname[c], c / 4, c % 4);
        }
        nmod_poly_mat_rand(G->A, state, degA);
    }
    else
    {
        flint_printf("unknown test %s\n", t);
        return 1;
    }

    nmod_poly_mat_struct * Qc = flint_malloc(G->nconf * sizeof(nmod_poly_mat_struct));
    nmod_poly_mat_struct * Rc = flint_malloc(G->nconf * sizeof(nmod_poly_mat_struct));
    double * best = flint_malloc(G->nconf * sizeof(double));
    for (slong c = 0; c < G->nconf; c++)
    {
        nmod_poly_mat_init(Qc + c, k, m, p);
        nmod_poly_mat_init(Rc + c, k, n, p);
        best[c] = -1.0;
    }

    for (slong r = 0; r < reps; r++)
        for (slong c = 0; c < G->nconf; c++)
        {
            const double el = _grid_time(G, c, Qc + c, Rc + c, minms);
            if (best[c] < 0 || el < best[c])
                best[c] = el;
        }

    for (slong c = 0; c < G->nconf; c++)
        flint_printf("T,%s,%s,%wd,%wd,%wd,%wd,%wd,%s,%.4e\n",
                     t, sbits, k, m, degB, degA, G->x, G->names[c], best[c]);

    if (!strcmp(t, "precomp"))
    {
        nmod_poly_mat_divrem_precomp_t pre;
        nmod_poly_mat_divrem_precomp_init(pre, G->B, G->sigma);
        flint_printf("T,%s,%s,%wd,%wd,%wd,%wd,%wd,choice,%d\n",
                     t, sbits, k, m, degB, degA, G->x, pre->method);
        nmod_poly_mat_divrem_precomp_clear(pre);
        nmod_poly_mat_divrem_precomp_clear(G->pre[0]);
        if (degB * G->sigma <= 4096)
            nmod_poly_mat_divrem_precomp_clear(G->pre[2]);
    }

    /* outputs: all configurations against the last one, except the
     * initializations of precomp */
    int same = 1;
    if (compare)
        for (slong c = 0; c + 1 < G->nconf; c++)
            if (strncmp(G->names[c], "init", 4))
                same = same && nmod_poly_mat_equal(Qc + c, Qc + G->nconf - 1)
                            && nmod_poly_mat_equal(Rc + c, Rc + G->nconf - 1);
    if (!same)
        flint_printf("T,%s,%s,%wd,%wd,%wd,%wd,%wd,MISMATCH,0\n",
                     t, sbits, k, m, degB, degA, G->x);

    for (slong c = 0; c < G->nconf; c++)
    {
        nmod_poly_mat_clear(Qc + c);
        nmod_poly_mat_clear(Rc + c);
    }
    flint_free(Qc);
    flint_free(Rc);
    flint_free(best);
    flint_free(G->shift);
    nmod_poly_mat_clear(G->A);
    nmod_poly_mat_clear(G->B);
    nmod_poly_mat_clear(G->Q);
    nmod_poly_mat_clear(G->A1);
    nmod_poly_mat_clear(G->A2);
    nmod_poly_mat_clear(G->B1);
    nmod_poly_mat_clear(G->B2);
    nmod_poly_mat_clear(G->P1);
    nmod_poly_mat_clear(G->P2);
    flint_rand_clear(state);
    return 0;
}

int main(int argc, char ** argv)
{
    if (argc >= 2 && !strcmp(argv[1], "grid"))
        return _grid_main(argc - 2, argv + 2);

    if (argc < 8 || argc > 10)
    {
        flint_printf("Usage: `%s [nbits] [k] [m] [n] [degB] [degA] [type] [method] [rem]`\n", argv[0]);
        flint_printf("   - nbits: number of bits in [2..64] for the modulus, chosen as nextprime(2**(nbits-1))\n");
        flint_printf("   - k: A is k x n, of degree < degA\n");
        flint_printf("   - m, n: B is m x n (n is ignored for types 0 and 1, where B is m x m)\n");
        flint_printf("   - degB: degree parameter of B (see the types)\n");
        flint_printf("   - type: 0 divrem_right, column reduced B; 1 divrem_right, unbalanced column degrees;\n"
                     "     2 reduce, Popov B; 3 reduce, Popov B with unbalanced pivot degrees;\n"
                     "     4 reduce, shifted Popov B; 5 reduce, random B; 6 fixed divisor;\n"
                     "     7 divrem_right, random degree pattern (potentials, column reduction)\n");
        flint_printf("   - method, rem: optional, the options of the underscore variants (default -1, -1)\n");
        flint_printf("Prints the time (in seconds) with the remainder by a full product, then with the option rem\n");
        flint_printf("Grid mode (tuning): `%s grid [test] [nbits] [k] [m] [degB] [degA] [x]`, see the source\n", argv[0]);
        return 0;
    }

    const slong bits = atoi(argv[1]);
    const slong k = atoi(argv[2]);
    const slong m = atoi(argv[3]);
    const slong type = atoi(argv[7]);
    const slong n = (type <= 1 || type >= 6) ? m : FLINT_MAX(atoi(argv[4]), m);
    const slong degB = atoi(argv[5]);
    const slong degA = atoi(argv[6]);
    const ulong p = n_nextprime(UWORD(1) << (bits - 1), 0);
    const int method = (argc >= 9) ? atoi(argv[8]) : -1;
    const int rem = (argc >= 10) ? atoi(argv[9]) : -1;

    flint_rand_t state;
    flint_rand_init(state);
    flint_rand_set_seed(state, 1234, 5678);

    nmod_poly_mat_t A, B, Q, R, Q2, R2;
    nmod_poly_mat_init(A, k, n, p);
    nmod_poly_mat_init(B, m, n, p);
    nmod_poly_mat_init(Q, k, m, p);
    nmod_poly_mat_init(R, k, n, p);
    nmod_poly_mat_init(Q2, k, m, p);
    nmod_poly_mat_init(R2, k, n, p);
    slong * shift = NULL;
    if (type == 6)
        nmod_poly_mat_rand(B, state, degB + 1);
    else if (type == 7)
    {
        fmpz_mat_t lens;
        fmpz_mat_init(lens, m, m);
        for (slong i = 0; i < m; i++)
            for (slong j = 0; j < m; j++)
                fmpz_set_si(fmpz_mat_entry(lens, i, j),
                            (n_randint(state, 8) == 0) ? 0 : 1 + n_randint(state, 2 * degB + 1));
        nmod_poly_mat_rand_degree_matrix(B, state, lens);
        fmpz_mat_clear(lens);
    }
    else
        _build_input(B, &shift, type, degB, state);
    nmod_poly_mat_rand(A, state, degA);

    if (type == 6)
    {
        nmod_poly_mat_divrem_precomp_t pre;
        const slong sigma = FLINT_MAX(degA - degB, 1);
        double ti, tw, to;
        TIME_IT((_nmod_poly_mat_divrem_precomp_init(pre, B, sigma, method),
                 nmod_poly_mat_divrem_precomp_clear(pre)), ti);
        _nmod_poly_mat_divrem_precomp_init(pre, B, sigma, method);
        TIME_IT(nmod_poly_mat_divrem_precomp(Q, R, A, pre), tw);
        TIME_IT(nmod_poly_mat_divrem_right_column_reduced(Q2, R2, A, B), to);
        flint_printf("bits %wd, k %wd, m %wd, degB %wd, degA %wd, %s:  init %.3e  with %.3e  "
                     "without %.3e  break-even %.1f%s\n",
                     bits, k, m, degB, degA, (pre->method == 2) ? "schoolbook" : (pre->method == 1) ? "none" : "series",
                     ti, tw, to, (to > tw) ? ti / (to - tw) : -1.0,
                     (nmod_poly_mat_equal(Q, Q2) && nmod_poly_mat_equal(R, R2)) ? "" : "  MISMATCH");
        nmod_poly_mat_divrem_precomp_clear(pre);
    }
    else if (type == 7)
    {
        double t0, t1;
        int path0, path1;
        TIME_IT(_nmod_poly_mat_divrem_right(Q, R, A, B, method, rem, 1, &path0), t0);
        TIME_IT(_nmod_poly_mat_divrem_right(Q2, R2, A, B, method, rem, 0, &path1), t1);
        flint_printf("bits %wd, k %wd, m %wd, degB %wd, degA %wd:  path %d %.3e  path %d %.3e%s\n",
                     bits, k, m, degB, degA, path0, t0, path1, t1,
                     (nmod_poly_mat_equal(Q, Q2) && nmod_poly_mat_equal(R, R2)) ? "" : "  MISMATCH");
    }
    else
    {
        double t0, t1;
        if (type <= 1)
        {
            TIME_IT(_nmod_poly_mat_divrem_right(Q, R, A, B, method, 0, 1, NULL), t0);
            TIME_IT(_nmod_poly_mat_divrem_right(Q2, R2, A, B, method, rem, 1, NULL), t1);
        }
        else
        {
            TIME_IT(_nmod_poly_mat_reduce(R, Q, A, B, shift, ROW_LOWER, method, 0), t0);
            TIME_IT(_nmod_poly_mat_reduce(R2, Q2, A, B, shift, ROW_LOWER, method, rem), t1);
        }

        flint_printf("bits %wd, k %wd, m %wd, n %wd, degB %wd, degA %wd, type %wd, method %d:  full %.3e  rem %d %.3e%s\n",
                     bits, k, m, n, degB, degA, type, method, t0, rem, t1,
                     (nmod_poly_mat_equal(Q, Q2) && nmod_poly_mat_equal(R, R2)) ? "" : "  MISMATCH");
    }

    flint_free(shift);
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(R);
    nmod_poly_mat_clear(Q2);
    nmod_poly_mat_clear(R2);
    flint_rand_clear(state);
    return 0;
}
