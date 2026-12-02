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
    Krylov in the approximant and interpolant bases: pmbasis and pmintbasis
    with and without Krylov leaves, and the divide and conquer behind
    nmod_poly_mat_approximant_basis and nmod_poly_mat_interpolant_basis with
    several values of its parameters. Times in ms (best of up to 3 runs, one
    run beyond 1 s); each line ends with "ok", or with "MISMATCH" if two
    variants give different shifted row degrees.

        p-approximant_basis mulmid BITS [MMAX]
            middle products (m x m, length len1) times (m x n, window of L
            coefficients) as in the residual of the approximant bases: the
            dispatcher, the products of coefficient matrices, and the other
            routines (naive, sd_fft_direct, sd_fft_matmul, vandermonde1,
            vandermonde2; -1 if not applicable); m = 2 .. MMAX, n = 1 .. 16
            (at most m/2), len1 = 2 .. 64, L = len1, 8 len1, 64 len1
        p-approximant_basis leaf BITS [MMAX] [RMAX] [SHIFT] [FORM]
            pmbasis on random m x n matrices at order d, D = n d, with the
            Krylov cutoff c = 0 (no leaf), 3, 4, 6, 8, 12, 16, 24, 32; m = 4
            .. MMAX (default 256), n = 1, 2, 4, 8, m/8, m/4, m/2 (below m),
            D = m/4 .. RMAX m (default 32, at most 16 for m = 128, 8 for
            m = 256). SHIFT: zero (default), rand4 (random in [0, d/4]),
            rand (random in [0, d]), hermite (i (d + 1) for row i), high1
            (row 0 far above the others), low1 (row 0 far below), two (the
            last m/2 rows at d/2), or all (one line per kind, same input).
            FORM: weak (default), or popov (then the Popov step of the
            general interfaces after pmbasis, its second basis if any with
            the same cutoff). Each line ends with the library's cutoff (per m
            for weak, the general interfaces' one for popov, raised by
            _nmod_poly_mat_krylov_cutoff_shift for the shift), its time over
            the best time, and the best cutoff; then the spread sigma of the
            shift, the largest pivot degree predicted from the shift (water
            filling) over ceil(D/m), and the degree of the basis computed.
            Times per run, in batches of at least 20 ms, best of 3 batches,
            the batches of the cutoffs interleaved.
        p-approximant_basis ileaf BITS [MMAX] [RMAX] [SHIFT] [FORM]
            the same with pmintbasis, at d distinct points
        p-approximant_basis orders BITS [MMAX] [RMAX]
            nmod_poly_mat_approximant_basis on m x n matrices with an order
            per column (profiles below), against pmbasis on the input raised
            to the largest order and the direct Krylov function (D <= 8m);
            divide and conquer with the defaults (direct cutoff 8,
            quasi-uniform cut, eps = 0.25), then with direct cutoff 4, 16;
            with the split in half of each order; with eps = -1 (never the
            emulation), 0.5, 1
        p-approximant_basis interp BITS [MMAX] [RMAX]
            nmod_poly_mat_interpolant_basis with one point per column, against
            the direct Krylov function (D <= 8m); the default (direct
            cutoff 8), then direct cutoff 4, 16
        p-approximant_basis popov BITS [MMAX]
            cost of the shift-Popov form: nmod_poly_mat_approximant_basis
            (order d on each of the n columns) and
            nmod_poly_mat_interpolant_basis (d points, n columns each) with
            ORD_WEAK_POPOV, the first basis of POPOV alone (its Krylov
            cutoff, NMOD_POLY_MAT_PMBASIS_KRYLOV_CUTOFF_POPOV, may differ
            from the one of ORD_WEAK_POPOV), with POPOV, and the Popov form
            by a second basis whenever the first one is not Popov (the
            method used before nmod_poly_mat_popov_from_weak_popov); fifteen
            shapes m x n, D/m with m <= MMAX (default 256); generic inputs
            and degenerate ones (rank 1, and a common factor for n = 1),
            shifts zero, rand and hermite as above. Each line ends with how
            the Popov form was obtained (0 the first basis is Popov, 1 a
            constant transformation, 2 simple transformations, 3 a second
            basis), and "ok" if both Popov forms are equal. Times per run as
            for leaf, the four variants interleaved.
*/

#include <stdlib.h>
#include <string.h>
#include <time.h>

#include <flint/flint.h>
#include <flint/ulong_extras.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>

#include "nmod_poly_mat_utils.h"
#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_approximant.h"
#include "nmod_poly_mat_interpolant.h"
#include "nmod_poly_mat_extra/impl.h"

static double
_now_ms(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1e3 + ts.tv_nsec * 1e-6;
}

/* best of up to 3 runs, one run if it takes more than 1 s; CODE is run with
 * the shift reset to SH0 (m entries) in SH */
#define BEST(res, sh, sh0, m, code)                                   \
    do {                                                              \
        double _b = 1e300, _tot = 0;                                  \
        for (int _r = 0; _r < 3 && _tot < 1000; _r++)                 \
        {                                                             \
            memcpy(sh, sh0, (m) * sizeof(slong));                     \
            double _t0 = _now_ms();                                   \
            code;                                                     \
            double _t = _now_ms() - _t0;                              \
            _tot += _t;                                               \
            if (_t < _b) _b = _t;                                     \
        }                                                             \
        res = _b;                                                     \
    } while (0)

static int
_same(const slong * a, const slong * b, slong m)
{
    for (slong i = 0; i < m; i++)
        if (a[i] != b[i])
            return 0;
    return 1;
}

static slong
_rmax_for(slong m, slong rmax)
{
    if (m >= 256)
        return FLINT_MIN(rmax, 8);
    if (m >= 128)
        return FLINT_MIN(rmax, 16);
    return rmax;
}

/*------------------------------------------------------------*/
/* mulmid                                                     */
/*------------------------------------------------------------*/

/* best of up to 3 runs of CODE, one run if it takes more than 0.5 s */
#define BEST0(res, code)                                              \
    do {                                                              \
        double _b = 1e300, _tot = 0;                                  \
        for (int _r = 0; _r < 3 && _tot < 500; _r++)                  \
        {                                                             \
            double _t0 = _now_ms();                                   \
            code;                                                     \
            double _t = _now_ms() - _t0;                              \
            _tot += _t;                                               \
            if (_t < _b) _b = _t;                                     \
        }                                                             \
        res = _b;                                                     \
    } while (0)

static void
profile_mulmid(ulong p, slong mmax, flint_rand_t state)
{
    const slong ms[5] = {2, 4, 16, 64, 256};
    const slong ns[5] = {1, 2, 4, 8, 16};
    const slong lens[6] = {2, 4, 8, 16, 32, 64};
    const slong facs[3] = {1, 8, 64};

    flint_printf("# mulmid; m n len1 L | ms: dispatch coeffs | naive sd_fft_direct sd_fft_matmul vandermonde1 vandermonde2\n");

    for (int a = 0; a < 5 && ms[a] <= mmax; a++)
    for (int b = 0; b < 5; b++)
    for (int c = 0; c < 6; c++)
    for (int e = 0; e < 3; e++)
    {
        const slong m = ms[a], n = ns[b], len1 = lens[c], L = len1 * facs[e];
        const slong nlo = len1 - 1 + L / 2, nhi = nlo + L, len2 = nhi;
        const slong npts = len1 + L - 1;
        double t[7];
        nmod_poly_mat_t A, B, R, R2;
        int ok = 1;

        if (n > FLINT_MAX(1, m / 2) || L > 4096
            || (double) m * m * n * L * len1 > 2e10)
            continue;

        nmod_poly_mat_init(A, m, m, p);
        nmod_poly_mat_init(B, m, n, p);
        nmod_poly_mat_init(R, m, n, p);
        nmod_poly_mat_init(R2, m, n, p);
        nmod_poly_mat_rand(A, state, len1);
        nmod_poly_mat_rand(B, state, len2);

        BEST0(t[0], nmod_poly_mat_mulmid(R, A, B, nlo, nhi));
        BEST0(t[1], _nmod_poly_mat_mulmid_coeffs(R2, A, len1, B, len2, nlo, nhi));
        ok = ok && nmod_poly_mat_equal(R, R2);
        BEST0(t[2], _nmod_poly_mat_mulmid_naive(R2, A, len1, B, len2, nlo, nhi));
        ok = ok && nmod_poly_mat_equal(R, R2);
        BEST0(t[3], _nmod_poly_mat_mulmid_sd_fft_direct(R2, A, len1, B, len2, nlo, nhi));
        ok = ok && nmod_poly_mat_equal(R, R2);
        BEST0(t[4], _nmod_poly_mat_mulmid_sd_fft_matmul(R2, A, len1, B, len2, nlo, nhi));
        ok = ok && nmod_poly_mat_equal(R, R2);
        t[5] = t[6] = -1;
        if (NMOD_POLY_CAN_USE_VANDERMONDE1(p, npts))
        {
            BEST0(t[5], _nmod_poly_mat_mulmid_vandermonde1(R2, A, len1, B, len2, nlo, nhi));
            ok = ok && nmod_poly_mat_equal(R, R2);
        }
        if (NMOD_POLY_CAN_USE_VANDERMONDE2(p, npts))
        {
            BEST0(t[6], _nmod_poly_mat_mulmid_vandermonde2(R2, A, len1, B, len2, nlo, nhi));
            ok = ok && nmod_poly_mat_equal(R, R2);
        }

        flint_printf("mulmid %wd %wd %wd %wd | %.4f %.4f | %.4f %.4f %.4f %.4f %.4f %s\n",
                     m, n, len1, L, t[0], t[1], t[2], t[3], t[4], t[5], t[6],
                     ok ? "ok" : "MISMATCH");
        fflush(stdout);

        nmod_poly_mat_clear(A);
        nmod_poly_mat_clear(B);
        nmod_poly_mat_clear(R);
        nmod_poly_mat_clear(R2);
    }
}

/*------------------------------------------------------------*/
/* leaf, ileaf, popov                                         */
/*------------------------------------------------------------*/

/* times per run of nv variants of a computation (run(v, ctx) runs variant v
 * once), interleaved: for each variant, batches of runs whose size is
 * doubled until a batch takes at least 20 ms (or a run 1 s); then two more
 * rounds of one batch per variant (variants beyond 1 s excepted); t[v] is the
 * best time per run of variant v, in ms */
static void
_time_variants(double * t, int nv, void (* run)(int, void *), void * ctx)
{
    slong reps[16];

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

/* kinds of shifts, for m rows and an order d (or d points) per column:
 * zero; random in [0, d/4]; random in [0, d]; i (d + 1) for row i, a
 * Hermite-like shift (its amplitude exceeds the degree of any basis at
 * order d, so that larger amplitudes give the same bases); high1: row 0 at
 * (m + 1)(d + 1), the others at 0; low1: row 0 at -(m + 1)(d + 1), the others
 * at 0; two: the first m/2 rows at 0, the others at d/2 */
#define NSHIFT 7
static const char * shift_name[NSHIFT] = {"zero", "rand4", "rand", "hermite",
                                          "high1", "low1", "two"};

static void
_rand_shift(slong * s, int kind, slong m, slong d, flint_rand_t state)
{
    for (slong i = 0; i < m; i++)
    {
        if (kind == 0)
            s[i] = 0;
        else if (kind == 1)
            s[i] = n_randint(state, d / 4 + 1);
        else if (kind == 2)
            s[i] = n_randint(state, d + 1);
        else if (kind == 3)
            s[i] = i * (d + 1);
        else if (kind == 4)
            s[i] = (i == 0) ? (m + 1) * (d + 1) : 0;
        else if (kind == 5)
            s[i] = (i == 0) ? -(m + 1) * (d + 1) : 0;
        else
            s[i] = (i < m / 2) ? 0 : d / 2;
    }
}

/* the largest pivot degree predicted for a generic m x n input at order d
 * (D = n d), with the shift s: the pivot degrees are min(max(t - s_i, 0), d)
 * for the smallest level t at which they sum to at least D (water filling);
 * returned over ceil(D/m), so 1 for a constant shift and up to about m/n */
static double
_pivdeg_ratio(const slong * s, slong m, slong n, slong d)
{
    const slong D = n * d;
    slong smin = s[0], smax = s[0], lo, hi, dmax = 0;

    for (slong i = 1; i < m; i++)
    {
        smin = FLINT_MIN(smin, s[i]);
        smax = FLINT_MAX(smax, s[i]);
    }
    /* sum_i min(max(t - s_i, 0), d) is nondecreasing in t, 0 at t = smin
     * and m d >= D at t = smax + d */
    lo = smin;
    hi = smax + d;
    while (lo < hi)
    {
        const slong t = lo + (hi - lo) / 2;
        slong sum = 0;
        for (slong i = 0; i < m; i++)
            sum += FLINT_MIN(FLINT_MAX(t - s[i], 0), d);
        if (sum >= D)
            hi = t;
        else
            lo = t + 1;
    }
    for (slong i = 0; i < m; i++)
        dmax = FLINT_MAX(dmax, FLINT_MIN(FLINT_MAX(lo - s[i], 0), d));
    return (D > 0) ? (double) dmax / ((D + m - 1) / m) : 1.0;
}

/* sigma of _nmod_poly_mat_krylov_cutoff_shift */
static double
_shift_spread(const slong * s, slong m, slong d)
{
    slong smin = s[0];
    double sum = 0.0;
    for (slong i = 1; i < m; i++)
        smin = FLINT_MIN(smin, s[i]);
    for (slong i = 0; i < m; i++)
        sum += (double) FLINT_MIN(s[i] - smin, d);
    return sum / ((double) m * d);
}

/* index of the shift kind NAME, -1 for "all", -2 if unknown */
static int
_shift_kind(const char * name)
{
    if (!strcmp(name, "all"))
        return -1;
    for (int k = 0; k < NSHIFT; k++)
        if (!strcmp(name, shift_name[k]))
            return k;
    return -2;
}

/* pmbasis (F != NULL) or pmintbasis with a given Krylov cutoff, with the
 * contract of the callback of _nmod_poly_mat_relation_basis_popov */
typedef struct
{
    const nmod_poly_mat_struct * F;
    const ulong * pts;
    const nmod_mat_struct * E;
    slong d;
    double cutoff;
    slong thres;
}
_leaf_data_struct;

static void
_leaf_basis(nmod_poly_mat_t P, slong * shift, const void * data)
{
    const _leaf_data_struct * ld = data;
    if (ld->F != NULL)
        _nmod_poly_mat_pmbasis(P, shift, ld->F, ld->d, ld->cutoff, ld->thres);
    else
        _nmod_poly_mat_pmintbasis(P, shift, ld->pts, ld->E, ld->d, ld->cutoff, ld->thres);
}

/* the basis; for POPOV, then the Popov step of the general interfaces, whose
 * second basis (if any) uses the same cutoff; sh0 is the input shift, sh the
 * shifted row degree on output */
static void
_leaf_call(nmod_poly_mat_t P, slong * sh, const slong * sh0, int popov,
           slong D, const _leaf_data_struct * ld)
{
    _leaf_basis(P, sh, ld);
    if (popov && !nmod_poly_mat_is_popov(P, sh0, ROW_LOWER))
        _nmod_poly_mat_relation_basis_popov(P, sh0, sh,
                _nmod_poly_mat_relation_basis_popov_max_ops(P->r, D),
                _leaf_basis, ld);
}

#define NCUT 9

/* variant v of a leaf line: the cutoff cutoffs[v], output in P[v] and in
 * the v-th m entries of sh */
typedef struct
{
    nmod_poly_mat_struct * P;
    slong * sh;
    const slong * sh0;
    const double * cutoffs;
    int popov;
    slong D;
    _leaf_data_struct * ld;
}
_leaf_run_struct;

static void
_leaf_run(int v, void * ctx)
{
    _leaf_run_struct * lr = ctx;
    const slong m = lr->P->r;
    slong * sh = lr->sh + v * m;

    memcpy(sh, lr->sh0, m * sizeof(slong));
    lr->ld->cutoff = lr->cutoffs[v];
    _leaf_call(lr->P + v, sh, lr->sh0, lr->popov, lr->D, lr->ld);
}

static void
profile_leaf(int interp, ulong p, slong mmax, slong rmax, int skind, int popov,
             flint_rand_t state)
{
    const double cutoffs[NCUT] = {0.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0};
    const double fr[8] = {0.25, 0.5, 1, 2, 4, 8, 16, 32};
    const int k0 = (skind < 0) ? 0 : skind;
    const int k1 = (skind < 0) ? NSHIFT : skind + 1;

    flint_printf("# %s, %s form; mode shift form m n d D/m | ms: cutoff",
                 interp ? "pmintbasis (ileaf)" : "pmbasis (leaf)",
                 popov ? "Popov" : "weak Popov");
    for (int j = 0; j < NCUT; j++)
        flint_printf(" %g", cutoffs[j]);
    flint_printf(" | rule: cutoff, time / best, best cutoff | sigma, predicted max pivot degree / ceil(D/m), degree of the basis\n");

    for (slong m = 4; m <= mmax; m *= 2)
    {
        slong ns[7] = {1, 2, 4, 8, m / 8, m / 4, m / 2};
        /* the base cutoff of the library: per m for pmbasis and
         * pmintbasis, the one of the general interfaces for POPOV; then
         * raised according to the shift (_nmod_poly_mat_krylov_cutoff_shift) */
        const double base = popov ? NMOD_POLY_MAT_PMBASIS_KRYLOV_CUTOFF_POPOV
                                  : _nmod_poly_mat_pmbasis_krylov_cutoff(m);
        for (int a = 0; a < 7; a++)
        {
            const slong n = ns[a];
            int dup = 0;
            for (int b = 0; b < a; b++)
                if (ns[b] == n)
                    dup = 1;
            if (dup || n < 1 || n >= m)
                continue;

            for (int c = 0; c < 8 && fr[c] <= _rmax_for(m, rmax); c++)
            {
                const slong d = (slong) (fr[c] * m / n + 0.5);
                nmod_poly_mat_t F;
                nmod_poly_mat_struct P[NCUT];
                nmod_mat_struct * E = NULL;
                ulong * pts = NULL;
                slong * sh0, * sh;
                _leaf_data_struct ld = {NULL, NULL, NULL, 0, 0.0, 1};
                _leaf_run_struct lr;

                if (d < 1 || (fr[c] < 1 && n * d > 1.5 * fr[c] * m))
                    continue;
                if (interp && (ulong) d >= p)
                    continue;

                sh0 = flint_calloc(m, sizeof(slong));
                sh = flint_calloc(NCUT * m, sizeof(slong));
                for (int j = 0; j < NCUT; j++)
                    nmod_poly_mat_init(P + j, m, m, p);
                if (!interp)
                {
                    nmod_poly_mat_init(F, m, n, p);
                    nmod_poly_mat_rand(F, state, d);
                    ld.F = F;
                    ld.thres = _nmod_poly_mat_pmbasis_threshold(m, n, p);
                }
                else
                {
                    E = flint_malloc(d * sizeof(nmod_mat_struct));
                    pts = flint_malloc(d * sizeof(ulong));
                    for (slong k = 0; k < d; k++)
                    {
                        nmod_mat_init(E + k, m, n, p);
                        nmod_mat_rand(E + k, state);
                        pts[k] = k + 1;  /* distinct since d < p */
                    }
                    ld.F = NULL;
                    ld.pts = pts;
                    ld.E = E;
                    ld.thres = _nmod_poly_mat_pmintbasis_threshold(m, n, p);
                }
                ld.d = d;
                lr.P = P;
                lr.sh = sh;
                lr.sh0 = sh0;
                lr.cutoffs = cutoffs;
                lr.popov = popov;
                lr.D = n * d;
                lr.ld = &ld;

                for (int k = k0; k < k1; k++)
                {
                    double t[NCUT], rule;
                    int ok = 1, jb = 0, jr = -1;

                    _rand_shift(sh0, k, m, d, state);
                    rule = _nmod_poly_mat_krylov_cutoff_shift(base, sh0, m, d);
                    _time_variants(t, NCUT, _leaf_run, &lr);
                    for (int j = 0; j < NCUT; j++)
                    {
                        if (j > 0 && (!_same(sh, sh + j * m, m)
                                      || (popov && !nmod_poly_mat_equal(P, P + j))))
                            ok = 0;
                        if (t[j] < t[jb])
                            jb = j;
                        if (cutoffs[j] == rule)
                            jr = j;
                    }

                    flint_printf("%s %s %s %wd %wd %wd %g |",
                                 interp ? "ileaf" : "leaf", shift_name[k], popov ? "popov" : "weak",
                                 m, n, d, (double) n * d / m);
                    for (int j = 0; j < NCUT; j++)
                        flint_printf(" %.4g", t[j]);
                    flint_printf(" | %g %.3f %g %s | %.4f %.3f %wd\n",
                                 rule, (jr >= 0) ? t[jr] / t[jb] : -1.0, cutoffs[jb],
                                 ok ? "ok" : "MISMATCH",
                                 _shift_spread(sh0, m, d), _pivdeg_ratio(sh0, m, n, d),
                                 nmod_poly_mat_degree(P));
                    fflush(stdout);
                }

                if (!interp)
                    nmod_poly_mat_clear(F);
                else
                {
                    for (slong k = 0; k < d; k++)
                        nmod_mat_clear(E + k);
                    flint_free(E);
                    flint_free(pts);
                }
                for (int j = 0; j < NCUT; j++)
                    nmod_poly_mat_clear(P + j);
                flint_free(sh0);
                flint_free(sh);
            }
        }
    }
}

/* the general interfaces with an order d on each of the n columns
 * (approximants) or d points with n columns each (interpolants): weak Popov
 * form, Popov form, and the Popov form by a second basis whenever the first
 * one is not Popov (the method before the Popov step of
 * _nmod_poly_mat_relation_basis_popov); returns in *path how the Popov form
 * is obtained: 0 the first basis is Popov, 1 a constant transformation, 2
 * simple transformations, 3 a second basis */
typedef struct
{
    const nmod_poly_mat_struct * F;
    const slong * orders;
    const nmod_mat_struct * V;
    const ulong * pts;
    const _nmod_poly_mat_relation_basis_dac_params_struct * prm;
}
_gen_data_struct;

static void
_gen_basis(nmod_poly_mat_t P, slong * shift, const void * data)
{
    const _gen_data_struct * gd = data;
    if (gd->F != NULL)
        _nmod_poly_mat_approximant_basis(P, shift, gd->F, gd->orders, gd->prm);
    else
        _nmod_poly_mat_interpolant_basis(P, shift, gd->V, gd->pts, gd->prm);
}

static void
_gen_call(nmod_poly_mat_t P, slong * sh, const slong * sh0,
          poly_mat_form_t form, const _gen_data_struct * gd)
{
    if (gd->F != NULL)
        nmod_poly_mat_approximant_basis(P, sh, gd->F, gd->orders, sh0, form);
    else
        nmod_poly_mat_interpolant_basis(P, sh, gd->V, gd->pts, sh0, form);
}

/* the Popov form by a second basis, as before; s2 has m entries */
static void
_gen_call_second(nmod_poly_mat_t P, slong * sh, const slong * sh0, slong * s2,
                 const _gen_data_struct * gd)
{
    const slong m = P->r;
    _gen_basis(P, sh, gd);
    if (!nmod_poly_mat_is_popov(P, sh0, ROW_LOWER))
    {
        for (slong i = 0; i < m; i++)
            s2[i] = sh0[i] - sh[i];
        _gen_basis(P, s2, gd);
        for (slong i = 0; i < m; i++)
            s2[i] = sh0[i] - sh[i];
        nmod_poly_mat_popov_from_weak_popov(P, s2, NULL, NULL, ROW_LOWER);
    }
}

static int
_gen_path(const nmod_poly_mat_t P, const slong * sh, const slong * sh0, slong D)
{
    const slong m = P->r;
    nmod_poly_mat_t C;
    slong * piv, * pdeg, e;

    if (nmod_poly_mat_is_popov(P, sh0, ROW_LOWER))
        return 0;
    piv = flint_malloc(m * sizeof(slong));
    pdeg = flint_malloc(m * sizeof(slong));
    for (slong i = 0; i < m; i++)
    {
        piv[i] = i;
        pdeg[i] = sh[i] - sh0[i];
    }
    nmod_poly_mat_init_set(C, P);
    e = _nmod_poly_mat_popov_from_weak_popov(C, sh0, NULL, piv, pdeg,
            _nmod_poly_mat_relation_basis_popov_max_ops(m, D), ROW_LOWER);
    nmod_poly_mat_clear(C);
    flint_free(piv);
    flint_free(pdeg);
    return (e == 0) ? 1 : (e > 0) ? 2 : 3;
}

/* variant v of a popov line: weak Popov form, first basis of POPOV, POPOV,
 * second basis; output in P[v] and in the v-th m entries of sh */
typedef struct
{
    nmod_poly_mat_struct * P;
    slong * sh;
    const slong * sh0;
    slong * s2;
    const _gen_data_struct * gd;
}
_gen_run_struct;

static void
_gen_run(int v, void * ctx)
{
    _gen_run_struct * gr = ctx;
    const slong m = gr->P->r;
    slong * sh = gr->sh + v * m;

    memcpy(sh, gr->sh0, m * sizeof(slong));
    if (v == 0)
        _gen_call(gr->P, sh, gr->sh0, ORD_WEAK_POPOV, gr->gd);
    else if (v == 1)
        _gen_basis(gr->P + 1, sh, gr->gd);
    else if (v == 2)
        _gen_call(gr->P + 2, sh, gr->sh0, POPOV, gr->gd);
    else
        _gen_call_second(gr->P + 3, sh, gr->sh0, gr->s2, gr->gd);
}

static void
profile_popov(ulong p, slong mmax, flint_rand_t state)
{
    /* m, n, D/m */
    const slong shapes[][3] = {
        {4, 1, 4}, {4, 2, 16}, {8, 1, 16}, {16, 1, 4}, {16, 4, 1}, {16, 4, 4},
        {16, 8, 16}, {32, 1, 16}, {32, 8, 4}, {32, 16, 1}, {64, 1, 4},
        {64, 16, 4}, {64, 32, 16}, {128, 32, 4}, {128, 64, 1}};
    const int nshapes = sizeof(shapes) / sizeof(shapes[0]);
    const int kinds[3] = {0, 2, 3};  /* zero, rand, hermite */
    const char * input_name[2] = {"generic", "degenerate"};

    flint_printf("# popov; basis input shift m n d D/m | ms: weak first popov second | popov/weak popov/first second/weak | path (0 Popov, 1 constant, 2 simple, 3 second basis)\n");

    for (int interp = 0; interp < 2; interp++)
    for (int a = 0; a < nshapes; a++)
    for (int in = 0; in < 2; in++)
    {
        const slong m = shapes[a][0], n = shapes[a][1];
        const slong D = shapes[a][2] * m, d = D / n;
        nmod_poly_mat_t F;
        nmod_poly_mat_struct P[4];
        nmod_mat_t V;
        slong * orders, * sh0, * sh, * s2;
        ulong * pts;
        _nmod_poly_mat_relation_basis_dac_params_t prm;
        _gen_data_struct gd;
        _gen_run_struct gr;

        if (m > mmax || (interp && (ulong) d >= p))
            continue;

        orders = flint_malloc(n * sizeof(slong));
        pts = flint_malloc(D * sizeof(ulong));
        sh0 = flint_malloc(m * sizeof(slong));
        sh = flint_malloc(4 * m * sizeof(slong));
        s2 = flint_malloc(m * sizeof(slong));
        nmod_poly_mat_init(F, m, n, p);
        for (int v = 0; v < 4; v++)
            nmod_poly_mat_init(P + v, m, m, p);
        nmod_mat_init(V, m, D, p);

        /* generic: random; degenerate: rank 1, the first column G times a
         * random row H of degree d/2 (with a common factor of degree d/2 for
         * n = 1); interpolants: the values of these matrices at d points,
         * each point repeated n times */
        if (in == 0)
            nmod_poly_mat_rand(F, state, d);
        else
        {
            nmod_poly_mat_t G, H;
            nmod_poly_mat_init(G, m, 1, p);
            nmod_poly_mat_init(H, 1, n, p);
            nmod_poly_mat_rand(G, state, d / 2 + 1);
            nmod_poly_mat_rand(H, state, d / 2 + 1);
            nmod_poly_mat_mul(F, G, H);
            nmod_poly_mat_clear(G);
            nmod_poly_mat_clear(H);
        }
        for (slong b = 0; b < n; b++)
            orders[b] = d;
        for (slong k = 0; k < d; k++)
            for (slong b = 0; b < n; b++)
            {
                pts[k * n + b] = k + 1;
                for (slong i = 0; i < m; i++)
                    nmod_mat_entry(V, i, k * n + b) =
                        nmod_poly_evaluate_nmod(nmod_poly_mat_entry(F, i, b), k + 1);
            }

        /* the first basis as in the Popov form of the general interfaces */
        _nmod_poly_mat_relation_basis_dac_params_init(prm);
        prm->leaf_cutoff = NMOD_POLY_MAT_PMBASIS_KRYLOV_CUTOFF_POPOV;
        gd.F = interp ? NULL : F;
        gd.orders = orders;
        gd.V = V;
        gd.pts = pts;
        gd.prm = prm;
        gr.P = P;
        gr.sh = sh;
        gr.sh0 = sh0;
        gr.s2 = s2;
        gr.gd = &gd;

        for (int k = 0; k < 3; k++)
        {
            double t[4];
            int path;

            _rand_shift(sh0, kinds[k], m, d, state);
            _time_variants(t, 4, _gen_run, &gr);
            /* P[1], with sh + m, is the first basis of POPOV */
            path = _gen_path(P + 1, sh + m, sh0, D);

            flint_printf("%s %s %s %wd %wd %wd %wd | %.4g %.4g %.4g %.4g | %.3f %.3f %.3f | %d %s\n",
                         interp ? "interp" : "approx", input_name[in],
                         shift_name[kinds[k]], m, n, d, D / m,
                         t[0], t[1], t[2], t[3], t[2] / t[0], t[2] / t[1], t[3] / t[0], path,
                         (nmod_poly_mat_equal(P + 2, P + 3)
                          && nmod_poly_mat_is_popov(P + 2, sh0, ROW_LOWER)) ? "ok" : "MISMATCH");
            fflush(stdout);
        }

        nmod_poly_mat_clear(F);
        for (int v = 0; v < 4; v++)
            nmod_poly_mat_clear(P + v);
        nmod_mat_clear(V);
        flint_free(orders);
        flint_free(pts);
        flint_free(sh0);
        flint_free(sh);
        flint_free(s2);
    }
}

/*------------------------------------------------------------*/
/* orders                                                     */
/*------------------------------------------------------------*/

#define NPROF 6
static const char * prof_name[NPROF] = {"geo", "one", "hp", "steps", "close", "wide"};

/* orders of profile k for about D = target conditions; returns n */
static slong
_profile_orders(slong * orders, int k, slong m, double target, flint_rand_t state)
{
    double w[64];
    slong n = 0;
    double sw = 0;

    if (k == 0)        /* geometric: d, d/4, d/16, d/64 */
    {
        n = 4; w[0] = 1; w[1] = 0.25; w[2] = 1.0 / 16; w[3] = 1.0 / 64;
    }
    else if (k == 1)   /* one column at d, seven at d/8 */
    {
        n = 8; w[0] = 1;
        for (slong b = 1; b < n; b++) w[b] = 0.125;
    }
    else if (k == 2)   /* one column at d, fifteen at d/32 */
    {
        n = 16; w[0] = 1;
        for (slong b = 1; b < n; b++) w[b] = 1.0 / 32;
    }
    else if (k == 3)   /* d, d, d/2, d/2 */
    {
        n = 4; w[0] = w[1] = 1; w[2] = w[3] = 0.5;
    }
    else if (k == 4)   /* close: 8 columns in [0.85 d, d] */
    {
        n = 8;
        for (slong b = 0; b < n; b++) w[b] = 0.85 + 0.15 * b / (n - 1);
    }
    else               /* wide: m/2 columns in [d/4, d] (many columns) */
    {
        n = FLINT_MIN(m / 2, 64);
        for (slong b = 0; b < n; b++) w[b] = 0.25 + 0.75 * b / (n - 1);
    }

    for (slong b = 0; b < n; b++)
        sw += w[b];
    for (slong b = 0; b < n; b++)
        orders[b] = FLINT_MAX(1, (slong) (w[b] * target / sw + 0.5));
    (void) state;
    return n;
}

static void
profile_orders(ulong p, slong mmax, slong rmax, flint_rand_t state)
{
    const double fr[6] = {1, 2, 4, 8, 16, 32};
    /* variants of the divide and conquer: direct cutoff, split, eps (the
     * default first: NMOD_POLY_MAT_APPROXIMANT_BASIS_KRYLOV_CUTOFF,
     * quasi-uniform cut, NMOD_POLY_MAT_APPROXIMANT_BASIS_ORDER_SLACK) */
    const double va[7] = {-1, 4, 16, -1, -1, -1, -1};
    const int vs[7] = {0, 0, 0, 1, 0, 0, 0};
    const double ve[7] = {-2, -2, -2, -2, -1.0, 0.5, 1.0};

    flint_printf("# orders; prof m n dmax D/m D Demul | ms: emul krylov | dac default, direct cutoff 4 16, half, eps -1 0.5 1 | emul/default\n");

    for (int k = 0; k < NPROF; k++)
    for (slong m = 16; m <= mmax; m *= 4)
    for (int c = 0; c < 6 && fr[c] <= _rmax_for(m, rmax); c++)
    {
        slong orders[64], n, D = 0, dmax = 0;
        double te, tk = -1, t[7];
        slong * sh0, * sh, * ref;
        nmod_poly_mat_t F, Fe, P;
        _nmod_poly_mat_relation_basis_dac_params_t prm;
        int ok = 1;

        n = _profile_orders(orders, k, m, fr[c] * m, state);
        if (k == 5 && n < 2)
            continue;
        for (slong b = 0; b < n; b++)
        {
            D += orders[b];
            dmax = FLINT_MAX(dmax, orders[b]);
        }

        sh0 = flint_calloc(m, sizeof(slong));
        sh = flint_calloc(m, sizeof(slong));
        ref = flint_calloc(m, sizeof(slong));
        nmod_poly_mat_init(F, m, n, p);
        nmod_poly_mat_init(Fe, m, n, p);
        nmod_poly_mat_init(P, m, m, p);
        for (slong i = 0; i < m; i++)
            for (slong b = 0; b < n; b++)
            {
                nmod_poly_struct * f = nmod_poly_mat_entry(F, i, b);
                nmod_poly_fit_length(f, orders[b]);
                for (slong l = 0; l < orders[b]; l++)
                    f->coeffs[l] = n_randint(state, p);
                _nmod_poly_set_length(f, orders[b]);
                _nmod_poly_normalise(f);
                nmod_poly_shift_left(nmod_poly_mat_entry(Fe, i, b), f, dmax - orders[b]);
            }

        BEST(te, sh, sh0, m, nmod_poly_mat_pmbasis(P, sh, Fe, dmax));
        memcpy(ref, sh, m * sizeof(slong));
        if (D <= 8 * m)
        {
            BEST(tk, sh, sh0, m, _nmod_poly_mat_approximant_basis_krylov_leaf(P, sh, F, orders));
            if (!_same(ref, sh, m))
                ok = 0;
        }
        for (int v = 0; v < 7; v++)
        {
            _nmod_poly_mat_relation_basis_dac_params_init(prm);
            if (va[v] > 0)
                prm->direct_cutoff = va[v];
            prm->split = vs[v];
            if (ve[v] > -2)
                prm->order_slack = ve[v];
            if (v == 0)  /* warm-up run, not timed */
            {
                memcpy(sh, sh0, m * sizeof(slong));
                _nmod_poly_mat_approximant_basis(P, sh, F, orders, prm);
            }
            BEST(t[v], sh, sh0, m, _nmod_poly_mat_approximant_basis(P, sh, F, orders, prm));
            if (!_same(ref, sh, m))
                ok = 0;
        }

        flint_printf("orders %s %wd %wd %wd %g %wd %wd | %.3f %.3f | %.3f %.3f %.3f %.3f %.3f %.3f %.3f | %.2f %s\n",
                     prof_name[k], m, n, dmax, fr[c], D, n * dmax, te, tk,
                     t[0], t[1], t[2], t[3], t[4], t[5], t[6], te / t[0], ok ? "ok" : "MISMATCH");
        fflush(stdout);

        nmod_poly_mat_clear(F);
        nmod_poly_mat_clear(Fe);
        nmod_poly_mat_clear(P);
        flint_free(sh0);
        flint_free(sh);
        flint_free(ref);
    }
}

/*------------------------------------------------------------*/
/* interp                                                     */
/*------------------------------------------------------------*/

#define NIPROF 4
static const char * iprof_name[NIPROF] = {"twice", "pool", "hp", "pairs"};

/* points of profile k for D columns, sorted: twice (D/2 points, each twice,
 * except one once), pool (D/4 points, random multiplicities), hp (one point
 * with D/2 columns, the others distinct), pairs (D/2 points twice, D/4 once,
 * mixed) */
static void
_profile_points(ulong * pts, int k, slong D, ulong p, flint_rand_t state)
{
    slong b = 0;
    if (k == 0)
    {
        ulong x = 1;
        for (b = 0; b + 1 < D; b += 2, x++)
            pts[b] = pts[b + 1] = x;
        if (b < D)
            pts[b] = x;
    }
    else if (k == 1)
    {
        const slong np = FLINT_MAX(1, D / 4);
        for (b = 0; b < D; b++)
            pts[b] = 1 + n_randint(state, np);
        /* sort */
        for (slong i = 1; i < D; i++)
        {
            ulong x = pts[i];
            slong j = i;
            while (j > 0 && pts[j - 1] > x)
            {
                pts[j] = pts[j - 1];
                j--;
            }
            pts[j] = x;
        }
    }
    else if (k == 2)
    {
        for (b = 0; b < D / 2; b++)
            pts[b] = 1;
        for (ulong x = 2; b < D; b++, x++)
            pts[b] = x;
    }
    else
    {
        ulong x = 1;
        while (b < D)
        {
            const slong c = (x % 3 == 0) ? 1 : 2;
            for (slong l = 0; l < c && b < D; l++)
                pts[b++] = x;
            x++;
        }
    }
    (void) p;
}

static void
profile_interp(ulong p, slong mmax, slong rmax, flint_rand_t state)
{
    const double fr[6] = {1, 2, 4, 8, 16, 32};
    /* variants: the direct cutoff (the default first) */
    const double va[3] = {-1, 4, 16};

    flint_printf("# interp; prof m D/m D | ms: krylov | dac default, direct cutoff 4 16\n");

    for (int k = 0; k < NIPROF; k++)
    for (slong m = 16; m <= mmax; m *= 4)
    for (int c = 0; c < 6 && fr[c] <= _rmax_for(m, rmax); c++)
    {
        const slong D = (slong) (fr[c] * m);
        double tk = -1, t[3];
        slong * sh0, * sh, * ref;
        ulong * pts;
        nmod_mat_t V;
        nmod_poly_mat_t P;
        _nmod_poly_mat_relation_basis_dac_params_t prm;
        int ok = 1;

        if ((ulong) D + 2 >= p)
            continue;

        sh0 = flint_calloc(m, sizeof(slong));
        sh = flint_calloc(m, sizeof(slong));
        ref = flint_calloc(m, sizeof(slong));
        pts = flint_malloc(D * sizeof(ulong));
        nmod_mat_init(V, m, D, p);
        nmod_poly_mat_init(P, m, m, p);
        nmod_mat_rand(V, state);
        _profile_points(pts, k, D, p, state);

        for (int v = 0; v < 3; v++)
        {
            _nmod_poly_mat_relation_basis_dac_params_init(prm);
            if (va[v] > 0)
                prm->direct_cutoff = va[v];
            if (v == 0)  /* warm-up run, not timed */
            {
                memcpy(sh, sh0, m * sizeof(slong));
                _nmod_poly_mat_interpolant_basis(P, sh, V, pts, prm);
            }
            BEST(t[v], sh, sh0, m, _nmod_poly_mat_interpolant_basis(P, sh, V, pts, prm));
            if (v == 0)
                memcpy(ref, sh, m * sizeof(slong));
            else if (!_same(ref, sh, m))
                ok = 0;
        }
        if (D <= 8 * m)
        {
            BEST(tk, sh, sh0, m, _nmod_poly_mat_interpolant_basis_krylov_leaf(P, sh, V, pts));
            if (!_same(ref, sh, m))
                ok = 0;
        }

        flint_printf("interp %s %wd %g %wd | %.3f | %.3f %.3f %.3f %s\n",
                     iprof_name[k], m, fr[c], D, tk, t[0], t[1], t[2],
                     ok ? "ok" : "MISMATCH");
        fflush(stdout);

        nmod_mat_clear(V);
        nmod_poly_mat_clear(P);
        flint_free(pts);
        flint_free(sh0);
        flint_free(sh);
        flint_free(ref);
    }
}

int main(int argc, char ** argv)
{
    flint_rand_t state;
    const char * mode;
    slong bits, mmax, rmax;
    int skind = 0, popov = 0;
    ulong p;

    if (argc < 3)
    {
        flint_printf("usage: %s mulmid|leaf|ileaf|orders|interp|popov BITS [MMAX] [RMAX] [SHIFT] [FORM]\n", argv[0]);
        flint_printf("       SHIFT (leaf, ileaf): zero (default), rand4, rand, hermite, high1, low1, two or all\n");
        flint_printf("       FORM (leaf, ileaf): weak (default) or popov\n");
        return 1;
    }
    mode = argv[1];
    bits = atol(argv[2]);
    mmax = (argc > 3) ? atol(argv[3]) : 256;
    rmax = (argc > 4) ? atol(argv[4]) : 32;
    if (argc > 5)
    {
        skind = _shift_kind(argv[5]);
        if (skind == -2)
        {
            flint_printf("unknown shift kind %s\n", argv[5]);
            return 1;
        }
    }
    if (argc > 6)
    {
        if (strcmp(argv[6], "weak") && strcmp(argv[6], "popov"))
        {
            flint_printf("unknown form %s\n", argv[6]);
            return 1;
        }
        popov = !strcmp(argv[6], "popov");
    }

    flint_rand_init(state);
    p = n_nextprime(UWORD(1) << (bits - 1), 1);
    flint_printf("# %s, %wd-bit prime %wu, MMAX %wd, RMAX %wd\n", mode, bits, p, mmax, rmax);

    if (!strcmp(mode, "mulmid"))
        profile_mulmid(p, mmax, state);
    else if (!strcmp(mode, "leaf"))
        profile_leaf(0, p, mmax, rmax, skind, popov, state);
    else if (!strcmp(mode, "ileaf"))
        profile_leaf(1, p, mmax, rmax, skind, popov, state);
    else if (!strcmp(mode, "orders"))
        profile_orders(p, mmax, rmax, state);
    else if (!strcmp(mode, "interp"))
        profile_interp(p, mmax, rmax, state);
    else if (!strcmp(mode, "popov"))
        profile_popov(p, mmax, state);
    else
    {
        flint_printf("unknown mode %s\n", mode);
        return 1;
    }

    flint_rand_clear(state);
    return 0;
}
