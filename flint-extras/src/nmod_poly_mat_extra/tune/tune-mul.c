/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Tuners of the dispatch tables of nmod_poly_mat_multiply and
 * _nmod_poly_mat_mulmid (impl.h: NMOD_POLY_MAT_MUL_K<kind>_<column> and
 * NMOD_POLY_MAT_MULMID_K<kind>_<column>), one row per kind of modulus,
 * with one prime per kind: those of the runs behind the defaults (a 21-bit
 * and a 50-bit fft_small prime, the largest primes below 2^30 and 2^60),
 * and the largest prime below 2^50.
 *
 * 1. Square products dim x dim times dim x dim are timed with each routine
 *    the rule can choose (the fft_small ones, and the Vandermonde ones
 *    where they apply), over a grid of dimensions and lengths that
 *    TUNE_TIME widens; for mulmid the balanced middle products of the
 *    profile p-mulmid_tune (nlo = nhi / 2, len1 = nlo + 1, len2 = nhi).
 *    The lengths are at four positions per octave. Around
 *    this grid, dimensions go up to 1024 and lengths up to 4095, with one
 *    length per octave, as far as a call takes at most TUNE_MAXCALL seconds:
 *    these sizes decide MM_LONG_DIM, MM_LEN and the long Vandermonde tiers.
 *    A routine is not run at a point where the points already timed predict
 *    that it exceeds this time, or, from a neighbouring point, that it is 6
 *    times slower than another one (1.5 times at the larger sizes); see
 *    _tm_predict, with
 *    tune_extrapolate of profile/tune_impl.h. The prediction stands for its
 *    time there, capped by the times measured at larger sizes once the grid
 *    is done.
 * 2. The row of each kind is fitted by coordinate descent from the values
 *    the library was built with: one column at a time, the candidate values
 *    (those of the grid, the next one beyond it, "never", and the build
 *    value) that minimise the sum over the points of log(time of the routine
 *    chosen / best time), the ratio capped at 16; among equivalent values,
 *    the one closest to the current value, so that a column the grid says
 *    nothing about keeps its build value. The descent also starts from the
 *    default rows of the other families of machines (PML_FAMILY_DEFAULT in
 *    impl.h). After each descent, the columns whose build value does as well
 *    go back to it. The best of the results is kept.
 * 3. The new row is kept if it is at least 0.5% faster on the grid
 *    (geometric mean), and not slower on points outside the grid (other
 *    dimensions and lengths, within its sizes), timed wherever the two rows
 *    choose different routines; if they choose the same routines at all these
 *    points, it is kept only if at least 1% faster on the grid.
 *
 * The rules are the ones of the library (_nmod_poly_mat_mul_choice and
 * _nmod_poly_mat_mulmid_choice in impl.h). Only with
 * PML_HAVE_MACHINE_VECTORS. Included by main.c. */

#include <math.h>
#include <string.h>
#include <flint/flint.h>
#include <flint/nmod_poly_mat.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_extra/impl.h"
#include "tune/pml_tune.h"

/* tune_point_struct, tune_opbytes, tune_extrapolate and TUNE_FFT_PRIME of
   the tuning profiles; the rest of the header is not used here */
#if defined(__GNUC__)
# pragma GCC diagnostic push
# pragma GCC diagnostic ignored "-Wunused-function"
# pragma GCC diagnostic ignored "-Wunused-const-variable"
#endif
#include "../profile/tune_impl.h"
#if defined(__GNUC__)
# pragma GCC diagnostic pop
#endif

#if PML_HAVE_MACHINE_VECTORS

#define TM_NALGS 5      /* routines of a rule (the enums of impl.h) */
#define TM_MAXCOLS 11   /* columns of a row */
#define TM_NKINDS 5
#define TM_MAXCAND 128

/* a point: the product (or middle product) of square matrices of dimension
   dim; x is what the rule reads (the result length for mul, nhi for
   mulmid); t[a] the time of routine a, negative if it does not apply or
   was not timed, and pred[a] set if t[a] is a prediction */
typedef struct
{
    tune_point_struct P;
    slong dim, x;
    double t[TM_NALGS];
    int pred[TM_NALGS];
}
_tm_point_struct;

/* what differs between mul and mulmid */
typedef struct
{
    const char * name;          /* "mul" or "mulmid" */
    const char * prefix;        /* of the knob names */
    slong ncols;
    const char * const * cols;
    const int * colkind;        /* candidates of a column, see _tm_candidates */
    const char * const * algs;  /* names of the routines, by enum value */
    /* the rule, for a row r of the table */
    int (* choice)(const slong * r, const _tm_point_struct * pt, ulong modn);
    /* the point of dimension dim and abscissa x */
    void (* point)(tune_point_struct * P, slong dim, slong x);
    /* the routine a, NULL if it does not apply or is not timed at P */
    pml_tune_fn (* routine)(int a, const tune_point_struct * P, ulong modn);
    /* whether fft_small uses a single transform at P */
    int (* single_prime)(const tune_point_struct * P, ulong modn);
}
_tm_table_struct;

/* candidates of a column: dimensions, abscissas, short abscissas (at most
   64), the slopes A2 of mulmid; with 0 and/or WORD_MAX ("never") */
enum { TM_DIMS = 0, TM_XS = 1, TM_XS_SHORT = 2, TM_SLOPES = 3 };
#define TM_WITH0 4
#define TM_WITHN 8

/*------------------------------------------------------------*/
/* the routines                                               */
/*------------------------------------------------------------*/

typedef struct
{
    nmod_poly_mat_struct * C;
    const nmod_poly_mat_struct * A;
    const nmod_poly_mat_struct * B;
    slong len1, len2, nlo, nhi;
}
_tm_arg_struct;

#define TM_MUL(name, call)                                              \
    static void name(void * p)                                          \
    { _tm_arg_struct * a = p; call(a->C, a->A, a->B); }
TM_MUL(_tm_mul_vdm1, nmod_poly_mat_mul_vandermonde1)
TM_MUL(_tm_mul_vdm2, nmod_poly_mat_mul_vandermonde2)
TM_MUL(_tm_mul_matmul, nmod_poly_mat_mul_sd_fft_matmul)
TM_MUL(_tm_mul_direct, nmod_poly_mat_mul_sd_fft_direct)
#undef TM_MUL

#define TM_MULMID(name, call)                                           \
    static void name(void * p)                                          \
    {                                                                   \
        _tm_arg_struct * a = p;                                         \
        call(a->C, a->A, a->len1, a->B, a->len2, a->nlo, a->nhi);       \
    }
TM_MULMID(_tm_mulmid_vdm1, _nmod_poly_mat_mulmid_vandermonde1)
TM_MULMID(_tm_mulmid_vdm2, _nmod_poly_mat_mulmid_vandermonde2)
TM_MULMID(_tm_mulmid_matmul, _nmod_poly_mat_mulmid_sd_fft_matmul)
TM_MULMID(_tm_mulmid_direct, _nmod_poly_mat_mulmid_sd_fft_direct)
#undef TM_MULMID

/*------------------------------------------------------------*/
/* nmod_poly_mat_multiply                                     */
/*------------------------------------------------------------*/

static const char * const _tm_mul_cols[] = {
    "VDM1_LEN", "VDM2_DIM_31", "VDM2_DIM_63", "VDM2_DIM_127", "VDM2_DIM_255",
    "VDM2_DIM_511", "VDM2_DIM_1023", "VDM2_DIM_2047", "MM_DIM", "MM_LEN",
    "MM_LONG_DIM" };
static const int _tm_mul_colkind[] = {
    TM_XS_SHORT | TM_WITH0, TM_DIMS | TM_WITHN, TM_DIMS | TM_WITHN,
    TM_DIMS | TM_WITHN, TM_DIMS | TM_WITHN, TM_DIMS | TM_WITHN,
    TM_DIMS | TM_WITHN, TM_DIMS | TM_WITHN, TM_DIMS | TM_WITHN,
    TM_XS | TM_WITHN, TM_DIMS | TM_WITH0 | TM_WITHN };
static const char * const _tm_mul_algs[] = {
    "flint", "vandermonde1", "vandermonde2", "sd_fft_matmul", "sd_fft_direct" };

static int _tm_mul_choice(const slong * r, const _tm_point_struct * pt, ulong modn)
{
    _pml_mul_thr_t t;
    slong i;

    t.vdm1_len = r[0];
    for (i = 0; i < 7; i++)
        t.vdm2_dim[i] = r[1 + i];
    t.mm_dim = r[8];
    t.mm_len = r[9];
    t.mm_long_dim = r[10];
    return _nmod_poly_mat_mul_choice(&t, pt->dim, pt->x, modn);
}

/* x is the result length, odd: both operands of length (x + 1) / 2 */
static void _tm_mul_point(tune_point_struct * P, slong dim, slong x)
{
    P->d1 = P->d2 = P->d3 = dim;
    P->len1 = P->len2 = (x + 1) / 2;
    P->nlo = 0;
    P->nhi = P->len1 + P->len2 - 1;
}

static pml_tune_fn _tm_mul_routine(int a, const tune_point_struct * P, ulong modn)
{
    const slong len = P->len1 + P->len2 - 1;

    switch (a)
    {
        case _PML_MUL_VANDERMONDE1:
            /* above 63, beyond any value of VDM1_LEN that is fitted */
            return (len <= 63 && NMOD_POLY_CAN_USE_VANDERMONDE1(modn, len))
                   ? _tm_mul_vdm1 : NULL;
        case _PML_MUL_VANDERMONDE2:
            return (len <= 2047 && NMOD_POLY_CAN_USE_VANDERMONDE2(modn, len))
                   ? _tm_mul_vdm2 : NULL;
        case _PML_MUL_SD_FFT_MATMUL:
            return _tm_mul_matmul;
        case _PML_MUL_SD_FFT_DIRECT:
            return _tm_mul_direct;
        default:
            return NULL;    /* FLINT: dimension at most 4, not tuned here */
    }
}

/* as in nmod_poly_mat_multiply (mul.c) */
static int _tm_mul_single_prime(const tune_point_struct * P, ulong modn)
{
    const slong len = P->len1 + P->len2 - 1;
    return _pml_fft_small_single_transform(modn, FLINT_BIT_COUNT((ulong) len + 3),
                                           (ulong) P->d2 * FLINT_MIN(P->len1, P->len2));
}

static const _tm_table_struct _tm_mul_table = {
    "mul", "NMOD_POLY_MAT_MUL", 11, _tm_mul_cols, _tm_mul_colkind, _tm_mul_algs,
    _tm_mul_choice, _tm_mul_point, _tm_mul_routine, _tm_mul_single_prime };

/*------------------------------------------------------------*/
/* _nmod_poly_mat_mulmid                                      */
/*------------------------------------------------------------*/

static const char * const _tm_mulmid_cols[] = {
    "LO", "A2", "CAP", "VDM1", "MM_DIM", "MM_NHI", "MM_LONG_DIM" };
static const int _tm_mulmid_colkind[] = {
    TM_XS | TM_WITH0, TM_SLOPES | TM_WITH0, TM_XS | TM_WITH0 | TM_WITHN,
    TM_XS_SHORT | TM_WITH0, TM_DIMS | TM_WITHN, TM_XS | TM_WITHN,
    TM_DIMS | TM_WITH0 | TM_WITHN };
static const char * const _tm_mulmid_algs[] = {
    "vandermonde1", "vandermonde2", "naive", "sd_fft_matmul", "sd_fft_direct" };

static int _tm_mulmid_choice(const slong * r, const _tm_point_struct * pt, ulong modn)
{
    _pml_mulmid_thr_t t;

    t.lo = r[0];
    t.a2 = r[1];
    t.cap = r[2];
    t.vdm1 = r[3];
    t.mm_dim = r[4];
    t.mm_nhi = r[5];
    t.mm_long_dim = r[6];
    return _nmod_poly_mat_mulmid_choice(&t, pt->dim, pt->P.len1, pt->P.len2,
                                        pt->P.nlo, pt->P.nhi, modn);
}

/* x = nhi, even: the balanced middle product of the profile p-mulmid_tune,
   nlo = nhi / 2, len1 = nlo + 1, len2 = nhi */
static void _tm_mulmid_point(tune_point_struct * P, slong dim, slong x)
{
    P->d1 = P->d2 = P->d3 = dim;
    P->nhi = x;
    P->nlo = x / 2;
    P->len1 = P->nlo + 1;
    P->len2 = P->nhi;
}

static pml_tune_fn _tm_mulmid_routine(int a, const tune_point_struct * P, ulong modn)
{
    const slong npts = FLINT_MIN(P->len1, P->len2)
                       + FLINT_MIN(P->nhi, P->len1 + P->len2 - 1) - P->nlo - 1;

    switch (a)
    {
        case _PML_MULMID_VANDERMONDE1:
            return (P->nhi <= 64 && NMOD_POLY_CAN_USE_VANDERMONDE1(modn, npts))
                   ? _tm_mulmid_vdm1 : NULL;
        case _PML_MULMID_VANDERMONDE2:
            return NMOD_POLY_CAN_USE_VANDERMONDE2(modn, npts) ? _tm_mulmid_vdm2 : NULL;
        case _PML_MULMID_SD_FFT_MATMUL:
            return _tm_mulmid_matmul;
        case _PML_MULMID_SD_FFT_DIRECT:
            return _tm_mulmid_direct;
        default:
            return NULL;    /* naive: only for composite moduli */
    }
}

/* as in _nmod_poly_mat_mulmid (mulmid.c) */
static int _tm_mulmid_single_prime(const tune_point_struct * P, ulong modn)
{
    return _pml_fft_small_single_transform(modn,
                FLINT_BIT_COUNT((ulong) (P->len1 + P->len2 + 2)),
                (ulong) P->d2 * FLINT_MIN(P->len1, P->len2));
}

static const _tm_table_struct _tm_mulmid_table = {
    "mulmid", "NMOD_POLY_MAT_MULMID", 7, _tm_mulmid_cols, _tm_mulmid_colkind,
    _tm_mulmid_algs, _tm_mulmid_choice, _tm_mulmid_point, _tm_mulmid_routine,
    _tm_mulmid_single_prime };

/*------------------------------------------------------------*/
/* grids                                                      */
/*------------------------------------------------------------*/

/* dimensions, then abscissas (result lengths for mul, odd; nhi for mulmid,
   the same plus one), each prefix by TUNE_TIME level. The abscissas are at
   1.25, 1.5, 1.75 and 2 times 2^k, minus one: the fft_small routines cost
   about the same within (2^k, 2^(k+1)], the Vandermonde ones grow with the
   length, so that a crossover depends on where the length falls between
   two powers of two, and the grid samples that as lengths in actual use
   would. */
static const slong _tm_dims[] = { 6, 8, 12, 16, 24, 32, 48, 64, 96, 128,
                                  192, 256, 384, 512, 768, 1024 };
static const slong _tm_ndims[3] = { 6, 8, 10 };
#define TM_NDIMS ((slong) (sizeof(_tm_dims) / sizeof(_tm_dims[0])))
static const slong _tm_xs[] = {
    7, 9, 11, 13, 15, 19, 23, 27, 31, 39, 47, 55, 63, 79, 95, 111, 127,
    159, 191, 223, 255, 319, 383, 447, 511, 639, 767, 895, 1023,
    1279, 1535, 1791, 2047, 2559, 3071, 3583, 4095 };
static const slong _tm_nxs[3] = { 25, 33, 37 };
/* outside the grid: points for the check of step 3, at 1.375 and 1.875
   times 2^k, minus one, and dimensions between those of the grid */
static const slong _tm_check_dims[] = { 10, 20, 40, 80, 160, 320, 640 };
#define TM_NCHECK_DIMS ((slong) (sizeof(_tm_check_dims) / sizeof(_tm_check_dims[0])))
static const slong _tm_check_xs[] = { 21, 29, 43, 59, 87, 119, 175, 239, 351, 479,
                                      703, 959, 1407, 1919, 2815, 3839 };
static const slong _tm_check_nxs[3] = { 10, 14, 16 };
static const slong _tm_slopes[] = { 1, 2, 4, 8, 16, 32, 64, 128 };

/* The grid of a run. The first nd0 dimensions and nx0 abscissas, by level,
   are its dense part, with all the points. Around it, one abscissa per
   octave, at 1.5 times 2^k (_tm_grid_octave). At these last points, in the
   dense part as well, a routine may take up to opt->maxcall seconds per call
   (TUNE_MAXCALL); at the other ones, up to _tm_cap. So each dimension is
   timed up to the lengths that this time allows, within TUNE_MEM. */
#define TM_NX ((slong) (sizeof(_tm_xs) / sizeof(_tm_xs[0])))
typedef struct
{
    slong nd, nx, nd0, nx0;
}
_tm_grid_struct;

static const double _tm_cap[3] = { 0.05, 0.25, 1.5 };

/* a routine is not run where it is predicted slower than another one by this
   factor (from a neighbouring point): 6 in the dense part, 1.5 outside it
   and for a call above _tm_cap, where the predictions rest on more points
   and each call is expensive; TM_SLOWER_LARGE_FAR is for a prediction from
   further away */
#define TM_SLOWER 6.0
#define TM_SLOWER_LARGE 1.5
#define TM_SLOWER_LARGE_FAR 3.0

static void _tm_grid_init(_tm_grid_struct * G, const pml_tune_options_struct * opt)
{
    G->nd0 = _tm_ndims[opt->level];
    G->nx0 = _tm_nxs[opt->level];
    G->nd = TM_NDIMS;
    G->nx = TM_NX;
}

/* whether (i, j) is in the dense part */
static int _tm_grid_small(const _tm_grid_struct * G, slong i, slong j)
{
    return i < G->nd0 && j < G->nx0;
}

static int _tm_grid_octave(slong j)
{
    return j % 4 == 2;
}

static slong _tm_x(const _tm_table_struct * T, slong x)
{
    return (strcmp(T->name, "mulmid") == 0) ? x + 1 : x;
}

/*------------------------------------------------------------*/
/* step 1: measurements                                       */
/*------------------------------------------------------------*/

/* whether routine a was timed at grid point (i, j) */
#define _TM_MEASURED(pts, nx, i, j, a)                                  \
    ((pts)[(i) * (nx) + (j)].dim != 0 && (pts)[(i) * (nx) + (j)].t[a] > 0.0 \
     && !(pts)[(i) * (nx) + (j)].pred[a])

/* The time of routine a at grid point (i, j), extrapolated in each of two
   directions from the two nearest points below where a was timed: along
   the dimensions, at the same abscissa; along the abscissas, an octave
   apart (j - 4, j - 8, ...), i.e. at the same position between two powers
   of two, since the fft_small routines cost about the same over (2^k,
   2^(k+1)] and extrapolating across a power of two would be wrong. The
   growth rates are clamped as in tune_extrapolate (tune_impl.h). *lo and
   *hi receive the smaller and the larger of the two predictions, 0 if
   there is none; *near the smaller of those whose nearest point is the
   neighbour of (i, j) in its direction (dimension i - 1, abscissa j - 4),
   0 if there is none. Predictions are never made from predictions.

   Only *near may keep a routine from running for being slower than another
   one: from a point further away the default growth rate can be far off
   (on Ice Lake, sd_fft_direct at dimension 6 was predicted from length 7
   up to length 2047, 2 to 24 times too slow, and never timed). */
static void _tm_predict(const _tm_point_struct * pts, slong nx, slong i, slong j,
                        int a, double * lo, double * hi, double * near)
{
    double p;
    slong i0, i1, j0, j1;
    int fitted;

    *lo = HUGE_VAL;
    *hi = 0.0;
    *near = HUGE_VAL;

    for (i1 = i - 1; i1 >= 0 && !_TM_MEASURED(pts, nx, i1, j, a); i1--) ;
    if (i1 >= 0)
    {
        for (i0 = i1 - 1; i0 >= 0 && !_TM_MEASURED(pts, nx, i0, j, a); i0--) ;
        p = tune_extrapolate(i0 >= 0 ? pts[i0 * nx + j].t[a] : -1.0,
                             pts[i1 * nx + j].t[a],
                             i0 >= 0 ? pts[i0 * nx + j].dim : 0,
                             pts[i1 * nx + j].dim, pts[i * nx + j].dim,
                             3.0, 2.0, 3.5, &fitted);
        *lo = FLINT_MIN(*lo, p);
        *hi = FLINT_MAX(*hi, p);
        if (i1 == i - 1)
            *near = FLINT_MIN(*near, p);
    }

    for (j1 = j - 4; j1 >= 0 && !_TM_MEASURED(pts, nx, i, j1, a); j1 -= 4) ;
    if (j1 >= 0)
    {
        for (j0 = j1 - 4; j0 >= 0 && !_TM_MEASURED(pts, nx, i, j0, a); j0 -= 4) ;
        p = tune_extrapolate(j0 >= 0 ? pts[i * nx + j0].t[a] : -1.0,
                             pts[i * nx + j1].t[a],
                             j0 >= 0 ? pts[i * nx + j0].x : 0,
                             pts[i * nx + j1].x, pts[i * nx + j].x,
                             1.5, 0.5, 2.5, &fitted);
        *lo = FLINT_MIN(*lo, p);
        *hi = FLINT_MAX(*hi, p);
        if (j1 == j - 4)
            *near = FLINT_MIN(*near, p);
    }

    if (*lo == HUGE_VAL)
        *lo = 0.0;
    if (*near == HUGE_VAL)
        *near = 0.0;
}

/* After the grid of a kind: a predicted time is at most the time measured
   for the same routine at the next larger abscissa (same dimension) or at
   the next larger dimension (same abscissa), since the time grows with
   both; this corrects the predictions that were too high. */
static void _tm_cap_predictions(_tm_point_struct * pts, slong nd, slong nx)
{
    slong i, j, k, a;

    for (i = 0; i < nd; i++)
        for (j = 0; j < nx; j++)
        {
            _tm_point_struct * pt = pts + i * nx + j;
            if (pt->dim == 0)
                continue;
            for (a = 0; a < TM_NALGS; a++)
            {
                if (!pt->pred[a] || pt->t[a] <= 0.0)
                    continue;
                for (k = j + 1; k < nx; k++)
                    if (_TM_MEASURED(pts, nx, i, k, a))
                    {
                        pt->t[a] = FLINT_MIN(pt->t[a], pts[i * nx + k].t[a]);
                        break;
                    }
                for (k = i + 1; k < nd; k++)
                    if (_TM_MEASURED(pts, nx, k, j, a))
                    {
                        pt->t[a] = FLINT_MIN(pt->t[a], pts[k * nx + j].t[a]);
                        break;
                    }
            }
        }
}

/* times the routines `which` (a bit per routine) at P, into t; the others
   are left alone */
static void _tm_time_point(const _tm_table_struct * T, const tune_point_struct * P,
                           ulong modn, unsigned which, double * t,
                           const pml_tune_options_struct * opt)
{
    flint_rand_t state;
    nmod_poly_mat_t A, B, C;
    _tm_arg_struct arg;
    pml_tune_fn fns[TM_NALGS];
    void * args[TM_NALGS];
    pml_tune_timing_struct tt[TM_NALGS];
    int idx[TM_NALGS];
    slong k = 0, a;

    for (a = 0; a < TM_NALGS; a++)
        if (which & (1u << a))
        {
            fns[k] = T->routine(a, P, modn);
            args[k] = &arg;
            idx[k] = a;
            k++;
        }
    if (k == 0)
        return;

    flint_rand_init(state);
    flint_rand_set_seed(state, 1234 + P->d1, 5678 + P->nhi);
    nmod_poly_mat_init(A, P->d1, P->d2, modn);
    nmod_poly_mat_init(B, P->d2, P->d3, modn);
    nmod_poly_mat_init(C, P->d1, P->d3, modn);
    nmod_poly_mat_rand(A, state, P->len1);
    nmod_poly_mat_rand(B, state, P->len2);
    arg.C = C;
    arg.A = A;
    arg.B = B;
    arg.len1 = P->len1;
    arg.len2 = P->len2;
    arg.nlo = P->nlo;
    arg.nhi = P->nhi;

    pml_tune_time_interleaved(tt, k, fns, args, opt->budget);
    for (a = 0; a < k; a++)
    {
        t[idx[a]] = tt[a].time;
        if (tt[a].faults >= 1.0)
            pml_tune_csv(opt, "%s,faults,%ld,%ld,%s,%.3e,%.1f,", T->name,
                         (long) P->d1, (long) P->nhi, T->algs[idx[a]],
                         tt[a].time, tt[a].faults);
    }

    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(C);
    flint_rand_clear(state);
}

/* the grid of one kind: pts has nd * nx entries; returns the number of
   points where something was timed */
static slong _tm_measure(const _tm_table_struct * T, int kind, ulong modn,
                         _tm_point_struct * pts, const _tm_grid_struct * G,
                         const pml_tune_options_struct * opt)
{
    const slong nd = G->nd, nx = G->nx;
    slong i, j, a, kept = 0;

    for (i = 0; i < nd; i++)
        for (j = 0; j < nx; j++)
        {
            _tm_point_struct * pt = pts + i * nx + j;
            const int small = _tm_grid_small(G, i, j);
            const double cap0 = FLINT_MIN(_tm_cap[opt->level], opt->maxcall);
            const double cap = _tm_grid_octave(j) ? opt->maxcall : cap0;
            double lo[TM_NALGS], hi[TM_NALGS], near[TM_NALGS];
            unsigned which = 0;

            pt->dim = _tm_dims[i];
            pt->x = _tm_x(T, _tm_xs[j]);
            T->point(&pt->P, pt->dim, pt->x);
            for (a = 0; a < TM_NALGS; a++)
            {
                pt->t[a] = -1.0;
                pt->pred[a] = 0;
            }

            if ((!small && !_tm_grid_octave(j)) || tune_opbytes(&pt->P) > opt->mem
                || _pml_mul_modulus_kind(modn, T->single_prime(&pt->P, modn)) != kind)
            {
                pt->dim = 0;    /* not used */
                continue;
            }

            /* lo[a], hi[a], near[a]: predictions, -1 if a does not apply */
            for (a = 0; a < TM_NALGS; a++)
            {
                lo[a] = hi[a] = near[a] = -1.0;
                if (T->routine(a, &pt->P, modn) == NULL)
                    continue;
                _tm_predict(pts, nx, i, j, a, lo + a, hi + a, near + a);
                /* too long at the next smaller dimension or length: too long
                   here, whatever an extrapolation from further away says */
                if (!small)
                {
                    if (i >= 1 && pts[(i - 1) * nx + j].dim != 0
                        && pts[(i - 1) * nx + j].t[a] > opt->maxcall)
                        lo[a] = FLINT_MAX(lo[a], pts[(i - 1) * nx + j].t[a]);
                    if (j >= 4 && pts[i * nx + j - 4].dim != 0
                        && pts[i * nx + j - 4].t[a] > opt->maxcall)
                        lo[a] = FLINT_MAX(lo[a], pts[i * nx + j - 4].t[a]);
                }
            }
            /* not run: predicted above the cap (even the smaller prediction,
               or the larger one far above it), or slower by a factor
               TM_SLOWER than another routine, its prediction from a
               neighbouring point against the larger prediction of the
               other; then the smaller prediction stands for its time */
            for (a = 0; a < TM_NALGS; a++)
            {
                double minhi = HUGE_VAL;
                slong b;
                int slower, large;

                if (lo[a] < 0.0)
                    continue;
                for (b = 0; b < TM_NALGS; b++)
                    if (b != a && hi[b] > 0.0)
                        minhi = FLINT_MIN(minhi, hi[b]);
                large = !small || lo[a] > cap0;
                if (near[a] > 0.0)
                    slower = near[a] > (large ? TM_SLOWER_LARGE : TM_SLOWER) * minhi;
                else
                    slower = large && lo[a] > TM_SLOWER_LARGE_FAR * minhi;
                if (lo[a] > 0.0 && (lo[a] > cap || hi[a] > 20 * cap || slower))
                {
                    pt->t[a] = lo[a];
                    pt->pred[a] = 1;
                }
                else
                    which |= 1u << a;
            }

            _tm_time_point(T, &pt->P, modn, which, pt->t, opt);
            kept += (which != 0);
        }

    _tm_cap_predictions(pts, nd, nx);

    for (i = 0; i < nd * nx; i++)
        if (pts[i].dim != 0)
            for (a = 0; a < TM_NALGS; a++)
                if (pts[i].t[a] > 0.0)
                    pml_tune_csv(opt, "%s,%d,%ld,%ld,%s,%.3e,%s", T->name, kind,
                                 (long) pts[i].dim, (long) pts[i].x, T->algs[a],
                                 pts[i].t[a], pts[i].pred[a] ? "predicted" : "measured");

    return kept;
}

/*------------------------------------------------------------*/
/* step 2: fit                                                */
/*------------------------------------------------------------*/

/* sum over the points of log(time of the routine chosen / best time), the
   best among the routines timed, and their number in *npts. The ratio is
   capped at 16, which also stands for a routine with no time at a point
   (outside the lengths where it is timed, see the routine callbacks): a
   predicted time is only an estimate, and the cap keeps a bad one from
   outweighing all the other points. */
static double _tm_loss(const _tm_table_struct * T, const slong * row, ulong modn,
                       const _tm_point_struct * pts, slong n, slong * npts)
{
    double loss = 0.0;
    slong i, a, count = 0;

    for (i = 0; i < n; i++)
    {
        const _tm_point_struct * pt = pts + i;
        double best = HUGE_VAL;
        int c;

        if (pt->dim == 0)
            continue;
        for (a = 0; a < TM_NALGS; a++)
            if (pt->t[a] > 0.0 && !pt->pred[a])
                best = FLINT_MIN(best, pt->t[a]);
        if (best == HUGE_VAL)
            continue;
        c = T->choice(row, pt, modn);
        loss += (pt->t[c] > 0.0) ? log(FLINT_MIN(FLINT_MAX(pt->t[c], best) / best, 16.0))
                                 : log(16.0);
        count++;
    }
    if (npts != NULL)
        *npts = count;
    return loss;
}

/* the candidates of column c: returns their number. Each value g of the
   grid comes with g - 1 and g + 1, so that a threshold that has to move past
   a point of the grid moves just past it, and the choice between two points
   of the grid stays the build one, which was not measured against; and the
   next value beyond the grid comes as well, so that a threshold the grid
   only bounds from below lands just past it rather than at "never". */
#define _TM_ADD3(g)                     \
    do {                                \
        if ((g) >= 1)                   \
            cand[n++] = (g) - 1;        \
        cand[n++] = (g);                \
        cand[n++] = (g) + 1;            \
    } while (0)
static slong _tm_candidates(slong * cand, const _tm_table_struct * T, slong c,
                            slong build, slong start, const _tm_grid_struct * G)
{
    const int kind = T->colkind[c];
    slong n = 0, i;

    switch (kind & 3)
    {
        case TM_DIMS:
            for (i = 0; i < G->nd; i++)
                _TM_ADD3(_tm_dims[i]);
            cand[n++] = (i < TM_NDIMS) ? _tm_dims[i] : 2 * _tm_dims[i - 1];
            break;
        case TM_XS:
            for (i = 0; i < G->nx; i++)
                _TM_ADD3(_tm_x(T, _tm_xs[i]));
            cand[n++] = _tm_x(T, (i < _tm_nxs[2]) ? _tm_xs[i] : 2 * _tm_xs[i - 1] + 1);
            break;
        case TM_XS_SHORT:
            /* the Vandermonde routine is timed up to 64 only */
            for (i = 0; i < G->nx; i++)
                if (_tm_x(T, _tm_xs[i]) <= 64)
                    _TM_ADD3(_tm_x(T, _tm_xs[i]));
            break;
        default:
            for (i = 0; i < (slong) (sizeof(_tm_slopes) / sizeof(_tm_slopes[0])); i++)
                cand[n++] = _tm_slopes[i];
            break;
    }
    if (kind & TM_WITH0)
        cand[n++] = 0;
    if (kind & TM_WITHN)
        cand[n++] = WORD_MAX;
    cand[n++] = build;
    if (start != build)
        cand[n++] = start;
    return n;
#undef _TM_ADD3
}

/* coordinate descent from row, in place; returns the loss of the result */
static double _tm_fit(const _tm_table_struct * T, slong * row, const slong * build,
                      ulong modn, const _tm_point_struct * pts,
                      const _tm_grid_struct * G)
{
    const slong n = G->nd * G->nx;
    slong sweep, c, i, start[TM_MAXCOLS];
    double cur = _tm_loss(T, row, modn, pts, n, NULL);

    for (c = 0; c < T->ncols; c++)
        start[c] = row[c];

    for (sweep = 0; sweep < 6; sweep++)
    {
        int changed = 0;

        for (c = 0; c < T->ncols; c++)
        {
            slong cand[TM_MAXCAND], ncand, keep = row[c];
            double loss[TM_MAXCAND], best = HUGE_VAL;
            slong choice = row[c];

            ncand = _tm_candidates(cand, T, c, build[c], start[c], G);
            for (i = 0; i < ncand; i++)
            {
                row[c] = cand[i];
                loss[i] = _tm_loss(T, row, modn, pts, n, NULL);
                best = FLINT_MIN(best, loss[i]);
            }
            row[c] = keep;

            /* move only on a gain; then, the closest of the best values */
            if (best < cur - 1e-9)
            {
                double dist = HUGE_VAL;
                for (i = 0; i < ncand; i++)
                    if (loss[i] <= best + 1e-9 && pml_tune_logdist(cand[i], keep) < dist)
                    {
                        dist = pml_tune_logdist(cand[i], keep);
                        choice = cand[i];
                    }
                row[c] = choice;
                cur = _tm_loss(T, row, modn, pts, n, NULL);
                changed = 1;
            }
        }
        if (!changed)
            break;
    }

    /* back to the build value where this loses nothing: a column that no
       timing decides, when the descent started from the defaults of another
       family, or one that the later moves of other columns made useless */
    for (c = 0; c < T->ncols; c++)
        if (row[c] != build[c])
        {
            const slong keep = row[c];
            double loss;
            row[c] = build[c];
            loss = _tm_loss(T, row, modn, pts, n, NULL);
            if (loss <= cur + 1e-9)
                cur = loss;
            else
                row[c] = keep;
        }
    return cur;
}

/* The descent changes one column at a time and can stop at a row worse than
   one it cannot reach that way (on Ice Lake, mul at 60 bits: 1.042 of the
   best, against 1.014 for the default row of its family, which moves
   VDM1_LEN and VDM2_DIM_31 together). So it also starts from the default
   rows of the families (pml_knob_family_default), and the best result is
   kept, the one from the build row on a tie. Returns the family whose
   default row the result comes from, or -1 for the build row. */
static int _tm_fit_multi(const _tm_table_struct * T, slong * row, const slong * build,
                          pml_knob_srcptr * knob, ulong modn,
                          const _tm_point_struct * pts, const _tm_grid_struct * G)
{
    slong c, f, g, other[TM_MAXCOLS], starts[PML_NUM_FAMILIES][TM_MAXCOLS];
    double best = _tm_fit(T, row, build, modn, pts, G), loss;
    int from = -1;

    for (f = 0; f < PML_NUM_FAMILIES; f++)
    {
        int seen = 1;
        for (c = 0; c < T->ncols; c++)
        {
            double v = pml_knob_family_default(knob[c], (int) f);
            starts[f][c] = (v >= 9223372036854775807.0) ? WORD_MAX : (slong) v;
        }
        /* skip the build row and the starts already tried */
        if (memcmp(starts[f], build, T->ncols * sizeof(slong)) != 0)
        {
            seen = 0;
            for (g = 0; g < f && !seen; g++)
                seen = (memcmp(starts[f], starts[g], T->ncols * sizeof(slong)) == 0);
        }
        if (seen)
            continue;
        for (c = 0; c < T->ncols; c++)
            other[c] = starts[f][c];
        loss = _tm_fit(T, other, build, modn, pts, G);
        if (loss < best - 1e-9)
        {
            best = loss;
            from = (int) f;
            for (c = 0; c < T->ncols; c++)
                row[c] = other[c];
        }
    }
    return from;
}

/*------------------------------------------------------------*/
/* step 3: check outside the grid                             */
/*------------------------------------------------------------*/

/* log(time with row new / time with row old), summed over the check points
   where the two choose different routines, whose number is returned in
   *ndiff. The check points are within the sizes of the grid; outside its
   dense part they are one per octave, and only where the grid
   timed both routines at the next larger dimension and abscissa, so that
   the time of a check point is bounded by theirs. */
static double _tm_check(const _tm_table_struct * T, int kind, ulong modn,
                        const slong * old, const slong * new, slong * ndiff,
                        const _tm_point_struct * pts, const _tm_grid_struct * G,
                        const pml_tune_options_struct * opt)
{
    double sum = 0.0;
    slong i, j;

    *ndiff = 0;
    for (i = 0; i < TM_NCHECK_DIMS && _tm_check_dims[i] < _tm_dims[G->nd - 1]; i++)
        for (j = 0; j < _tm_check_nxs[2]; j++)
        {
            const int large = (_tm_check_dims[i] > _tm_dims[G->nd0 - 1]
                               || j >= _tm_check_nxs[opt->level]);
            _tm_point_struct pt;
            double t[TM_NALGS];
            int co, cn, a;

            if (large && j % 2 != 0)
                continue;

            pt.dim = _tm_check_dims[i];
            pt.x = _tm_x(T, _tm_check_xs[j]);
            T->point(&pt.P, pt.dim, pt.x);
            if (tune_opbytes(&pt.P) > opt->mem
                || _pml_mul_modulus_kind(modn, T->single_prime(&pt.P, modn)) != kind)
                continue;
            co = T->choice(old, &pt, modn);
            cn = T->choice(new, &pt, modn);
            if (co == cn || T->routine(co, &pt.P, modn) == NULL
                || T->routine(cn, &pt.P, modn) == NULL)
                continue;
            if (large)
            {
                slong i1, j1;
                for (i1 = 0; _tm_dims[i1] < pt.dim; i1++) ;
                for (j1 = 0; _tm_x(T, _tm_xs[j1]) < pt.x || !_tm_grid_octave(j1); j1++) ;
                if (pts[i1 * G->nx + j1].dim == 0
                    || !_TM_MEASURED(pts, G->nx, i1, j1, co)
                    || !_TM_MEASURED(pts, G->nx, i1, j1, cn))
                    continue;
            }

            for (a = 0; a < TM_NALGS; a++)
                t[a] = -1.0;
            _tm_time_point(T, &pt.P, modn, (1u << co) | (1u << cn), t, opt);
            sum += log(t[cn] / t[co]);
            (*ndiff)++;
            pml_tune_csv(opt, "%s-check,%d,%ld,%ld,%s,%.3e,%s,%.3e", T->name, kind,
                         (long) pt.dim, (long) pt.x, T->algs[co], t[co],
                         T->algs[cn], t[cn]);
        }
    return sum;
}

/*------------------------------------------------------------*/
/* the tuner                                                  */
/*------------------------------------------------------------*/

static void _tm_print_value(slong v)
{
    if (v == WORD_MAX)
        fprintf(stderr, "never");
    else
        fprintf(stderr, "%ld", (long) v);
}

static void _tm_tune_table(const _tm_table_struct * T,
                           const pml_tune_options_struct * opt)
{
    const ulong primes[TM_NKINDS] = { UWORD(1179649), TUNE_FFT_PRIME,
                                      pml_tune_prime(30), pml_tune_prime(50),
                                      pml_tune_prime(60) };
    const char * const plabel[TM_NKINDS] = { "21-bit fft", "50-bit fft", "30-bit",
                                             "50-bit", "60-bit" };
    _tm_grid_struct G[1];
    _tm_point_struct * pts;
    slong npts;
    int kind;

    _tm_grid_init(G, opt);
    npts = G->nd * G->nx;
    pts = flint_malloc(npts * sizeof(_tm_point_struct));
    fprintf(stderr, "  %s: calls up to %g s, operands and result up to %.3g GB\n",
            T->name, opt->maxcall, opt->mem / (1024.0 * 1024 * 1024));

    for (kind = 0; kind < TM_NKINDS; kind++)
    {
        const ulong modn = primes[kind];
        pml_knob_srcptr knob[TM_MAXCOLS];
        slong build[TM_MAXCOLS], row[TM_MAXCOLS], c, kept, nb, nn, ndiff = 0;
        double lb, ln, chk = 0.0;
        int keep, from;

        for (c = 0; c < T->ncols; c++)
        {
            char name[96];
            flint_sprintf(name, "%s_K%d_%s", T->prefix, kind, T->cols[c]);
            knob[c] = pml_knob_find(name);
            if (knob[c] == NULL)
            {
                fprintf(stderr, "  %s: knob %s not found\n", T->name, name);
                flint_free(pts);
                return;
            }
            build[c] = (pml_knob_get(knob[c]) >= 9223372036854775807.0) ? WORD_MAX
                       : (slong) pml_knob_get(knob[c]);
            row[c] = build[c];
        }

        kept = _tm_measure(T, kind, modn, pts, G, opt);
        from = _tm_fit_multi(T, row, build, knob, modn, pts, G);
        lb = _tm_loss(T, build, modn, pts, npts, &nb);
        ln = _tm_loss(T, row, modn, pts, npts, &nn);

        /* kept: at least 0.5% faster on the grid and not slower outside it;
           when no point outside the grid tells the two rows apart, at least
           1% faster on the grid (a row may differ from the build one only at
           a few points of the grid) */
        keep = 0;
        if (memcmp(row, build, T->ncols * sizeof(slong)) != 0 && nb > 0
            && exp((lb - ln) / nb) >= 1.005)
        {
            chk = _tm_check(T, kind, modn, build, row, &ndiff, pts, G, opt);
            keep = (ndiff > 0) ? (chk <= 0.0) : (exp((lb - ln) / nb) >= 1.01);
        }

        fprintf(stderr, "  %s, kind %d (%s prime): %ld points, build row %.3f of the best, "
                        "fitted %.3f", T->name, kind, plabel[kind], (long) kept,
                nb ? exp(lb / nb) : 1.0, nn ? exp(ln / nn) : 1.0);
        if (memcmp(row, build, T->ncols * sizeof(slong)) == 0)
            fprintf(stderr, " (same row)\n");
        else
        {
            if (from >= 0)
                fprintf(stderr, " (from the default row of the %s family)",
                        pml_family_names[from]);
            fprintf(stderr, "\n    fitted:");
            for (c = 0; c < T->ncols; c++)
                if (row[c] != build[c])
                {
                    fprintf(stderr, " %s ", T->cols[c]);
                    _tm_print_value(build[c]);
                    fprintf(stderr, " -> ");
                    _tm_print_value(row[c]);
                }
            if (ndiff > 0)
                fprintf(stderr, "\n    outside the grid %.3f of the build row (%ld points): %s\n",
                        exp(chk / ndiff), (long) ndiff, keep ? "kept" : "dropped");
            else
                fprintf(stderr, "\n    %s\n",
                        keep ? "kept (no other point differs, gain at least 1%)"
                             : ((nb > 0 && exp((lb - ln) / nb) >= 1.005)
                                ? "dropped (no other point differs, gain below 1%)"
                                : "dropped (gain below 0.5%)"));
        }

        /* how far the large dimensions went */
        fprintf(stderr, "    longest timed (dimension:length)");
        for (c = 0; c < G->nd; c++)
            if (_tm_dims[c] >= 64)
            {
                slong j = G->nx;
                int a, timed = 0;
                while (!timed && --j >= 0)
                    for (a = 0; a < TM_NALGS; a++)
                        timed |= _TM_MEASURED(pts, G->nx, c, j, a);
                if (timed)
                    fprintf(stderr, " %ld:%ld", (long) _tm_dims[c],
                            (long) pts[c * G->nx + j].x);
            }
        fprintf(stderr, "\n");

        /* both rows in the CSV log, for an analysis across machines */
        if (opt->csv != NULL)
        {
            char buf[2 * TM_MAXCOLS * 24 + 64];
            slong len = 0;
            for (c = 0; c < T->ncols; c++)
                len += flint_sprintf(buf + len, "%s%wd", c ? ";" : "", build[c]);
            len += flint_sprintf(buf + len, ",fitted,");
            for (c = 0; c < T->ncols; c++)
                len += flint_sprintf(buf + len, "%s%wd", c ? ";" : "", row[c]);
            pml_tune_csv(opt, "%s-row,%d,build,%s,%s", T->name, kind, buf,
                         keep ? "kept" : "dropped");
        }

        /* a row kept is set as a whole, its unchanged columns included */
        if (keep)
            for (c = 0; c < T->ncols; c++)
                pml_knob_set(knob[c], (double) row[c]);
    }

    flint_free(pts);
}

static void tune_mul(const pml_tune_options_struct * opt)
{
    _tm_tune_table(&_tm_mul_table, opt);
}

static void tune_mulmid(const pml_tune_options_struct * opt)
{
    _tm_tune_table(&_tm_mulmid_table, opt);
}

#else  /* PML_HAVE_MACHINE_VECTORS */

static void tune_mul(const pml_tune_options_struct * opt)
{
    (void) opt;
    fprintf(stderr, "  nothing to tune: the tables apply with fft_small only\n");
}

static void tune_mulmid(const pml_tune_options_struct * opt)
{
    tune_mul(opt);
}

#endif  /* PML_HAVE_MACHINE_VECTORS */
