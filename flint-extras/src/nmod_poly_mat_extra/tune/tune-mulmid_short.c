/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Tuners of the rules of the middle products with short or thin operands,
 * and of A - Q B by wrapped products (impl.h, mulmid.c):
 *
 * 1. thin shapes of _nmod_poly_mat_mulmid_dispatch, pmat1 with one row or
 *    one column (NMOD_POLY_MAT_MULMID_K<kind>_THIN_NPTS, _THIN_NAIVE_LEN,
 *    _THIN_NAIVE_LEN_LARGE, _ROW_NAIVE_LEN, _ROW_DIRECT_LEN): vandermonde1,
 *    naive and sd_fft_direct;
 * 2. short left operands, other shapes (NMOD_POLY_MAT_MULMID_COEFFS_K,
 *    _COEFFS_K_LARGE, _COEFFS_MAX_LARGE, _K<kind>_SHORT_LEFT_A and _B,
 *    _SHORT_LEFT_LARGE_DIM, _NHI, _LEN1, _SHORT_LEFT_FLINT_MAX_DIM): FLINT's
 *    product followed by a truncation, the products of coefficient
 *    matrices, and the routine of the table of tune-mul.c, which the
 *    dispatcher takes when neither applies;
 * 3. A - Q B by a wrapped or a low product (NMOD_POLY_MAT_WRAP_*, except
 *    FIXED_RATIO);
 * 4. middle products by a fixed right operand, with or without its stored
 *    transforms (NMOD_POLY_MAT_MULMID_PRECOMP_MIN_LEN1, _ROW_LEN1,
 *    _ROW_LEN2, _K<kind>_SHORT_LEFT_FLINT_STORED);
 * 5. A - Q B with B fixed, stored transforms of the wrapped product or of
 *    the low one (NMOD_POLY_MAT_WRAP_FIXED_RATIO).
 *
 * Each rule is fitted by pml_tune_rule (pml_tune.h) on random inputs:
 * dimensions and lengths log-uniform, windows of the shapes met in the
 * library (low products, middle products of a short operand by a long one,
 * the balanced middle products of the approximant bases), one prime per
 * kind of modulus of the dispatcher (a 21-bit and a 50-bit prime with a
 * direct transform, the largest primes below 2^30, 2^50 and 2^60), and one
 * input in eight from shapes where the defaults were seen to be weak. The choices are made
 * by the functions of the library: _nmod_poly_mat_mulmid_dispatch_choice,
 * _nmod_poly_mat_wrap_wanted, _nmod_poly_mat_mulmid_precomp_right_stored
 * and _nmod_poly_mat_mulmid_precomp_right_plain. Rules 1 and 2 are timed at
 * the level of the dispatcher (_nmod_poly_mat_mulmid_routine), on inputs
 * that nmod_poly_mat_mulmid leaves unreduced and that do not go by slices;
 * the routine of the table is the choice of the dispatcher with the
 * branches of rule 2 turned off by their knobs. Rules 4 and 5 time one
 * product, the transforms being stored beforehand.
 *
 * Not fitted: NMOD_POLY_MAT_MULMID_COEFFS_BITS, which other rules read.
 * Only with PML_HAVE_MACHINE_VECTORS. Included by main.c, after
 * tune-mul.c (tune_point_struct, tune_opbytes). */

#include <string.h>
#include <flint/flint.h>
#include <flint/nmod_poly_mat.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_extra/impl.h"
#include "tune/pml_tune.h"

#if PML_HAVE_MACHINE_VECTORS

/* the moduli: one per kind of _pml_mul_modulus_kind for the inputs below */
#define TMS_NPRIMES 5
static const char * const _tms_groups[TMS_NPRIMES] = {
    "21-bit fft prime", "50-bit fft prime", "30-bit prime", "50-bit prime", "60-bit prime" };

static ulong _tms_prime(int i)
{
    static ulong p[TMS_NPRIMES];
    if (p[TMS_NPRIMES - 1] == 0)
    {
        p[0] = UWORD(1179649);      /* 9 * 2^17 + 1 */
        p[1] = pml_tune_fft_prime();
        p[2] = pml_tune_prime(30);
        p[3] = pml_tune_prime(50);
        p[4] = pml_tune_prime(60);
    }
    return p[i];
}

/* an input: pmat1 m x k of length len1 times pmat2 k x n of length len2,
   the window [nlo, nhi); for A - Q B, Q is pmat1, B is pmat2 and N is nhi */
typedef struct
{
    slong m, k, n;
    slong len1, len2;
    slong nlo, nhi;
    int p;          /* index of the prime */
    int table;      /* rule 2: the routine of the table */
    unsigned ok;    /* rules 1 and 2: the variants that the knobs can choose */
}
_tms_item_struct;

/* largest cost of an input, by level (about 2 ns each here): the pointwise
   products, m k n (len1 + len2), and the transforms of the entries of the
   operands and of the result, 16 (m k + k n + m n) (len1 + len2), plus 256
   for each entry; the same with the stored transforms, which also bound
   their memory */
static const double _tms_maxops[3] = { 8388608.0, 33554432.0, 134217728.0 };
static const double _tms_maxops_fixed[3] = { 4194304.0, 16777216.0, 33554432.0 };

static double _tms_ops(const _tms_item_struct * I)
{
    const double ent = (double) I->m * I->k + (double) I->k * I->n + (double) I->m * I->n;
    return ((double) I->m * I->k * I->n + 16.0 * ent) * (I->len1 + I->len2) + 256.0 * ent;
}

static int _tms_too_large(const _tms_item_struct * I, const double * maxops,
                          const pml_tune_options_struct * opt)
{
    tune_point_struct P;
    P.d1 = I->m;
    P.d2 = I->k;
    P.d3 = I->n;
    P.len1 = I->len1;
    P.len2 = I->len2;
    P.nlo = I->nlo;
    P.nhi = I->nhi;
    return _tms_ops(I) > maxops[opt->level] || tune_opbytes(&P) > opt->mem;
}

/* whether nmod_poly_mat_mulmid passes the operands unchanged to
   _nmod_poly_mat_mulmid (no coefficient dropped); with left = 0, pmat1 may
   lose low coefficients, as in nmod_poly_mat_mulmid_precomp_right_init,
   which leaves it alone */
static int _tms_unreduced(const _tms_item_struct * I, int left)
{
    slong k1, h1, k2, h2;
    _nmod_poly_mat_mulmid_reduce_operands(&k1, &h1, &k2, &h2, I->len1, I->len2,
                                          I->nlo, I->nhi, 0);
    return (k1 == 0 || !left) && k2 == 0 && h1 == I->len1 && h2 == I->len2
           && I->nlo < I->nhi && I->nhi <= I->len1 + I->len2 - 1;
}

/* the routine of the dispatcher for I */
static int _tms_choice_dispatch(const _tms_item_struct * I)
{
    return _nmod_poly_mat_mulmid_dispatch_choice(I->m, I->k, I->n, I->len1, I->len2,
                                                 I->nlo, I->nhi, _tms_prime(I->p));
}

/* whether _nmod_poly_mat_mulmid sends the input to the slices rather than
   to the dispatcher */
static int _tms_sliced(const _tms_item_struct * I)
{
    int rows;
    return _nmod_poly_mat_mulmid_slices_wanted(&rows, I->m, I->k, I->n, I->len1, I->len2,
                                               I->nlo, I->nhi, _tms_prime(I->p)) > 0;
}

/* the window of operands of lengths s (short) and l (long), as met in the
   library: c = 0, a low product up to the long length; 1, the full
   product; 2, the middle product of the short operand by the long one */
static void _tms_window(_tms_item_struct * I, int c, slong s, slong l)
{
    I->nlo = (c == 2) ? s - 1 : 0;
    I->nhi = (c == 1) ? s + l - 1 : l;
}

static void _tms_label(char * buf, size_t len, const void * item)
{
    const _tms_item_struct * I = item;
    snprintf(buf, len, "%llu,%ld,%ld,%ld,%ld,%ld,%ld,%ld",
             (unsigned long long) _tms_prime(I->p), (long) I->m, (long) I->k,
             (long) I->n, (long) I->len1, (long) I->len2, (long) I->nlo, (long) I->nhi);
}

static slong _tms_group(const void * item)
{
    return ((const _tms_item_struct *) item)->p;
}

/* the knobs of a rule, and the largest value to try for each */
typedef struct
{
    const char * name;
    double hi;
}
_tms_knob_struct;

static int _tms_knob_find(double * hi, pml_knob_srcptr knob,
                          const _tms_knob_struct * K, slong nk)
{
    slong i;
    for (i = 0; i < nk; i++)
        if (strcmp(knob->name, K[i].name) == 0)
        {
            *hi = FLINT_MIN(K[i].hi, knob->max);
            return 1;
        }
    return 0;
}

/* the choice of the dispatcher for I with each knob K[c] at val[c], if
   val[c] >= 0 */
static int _tms_choice_with(const _tms_item_struct * I, const _tms_knob_struct * K,
                            const double * val, slong nk)
{
    pml_knob_srcptr knob[PML_TUNE_MAXVARS * 2];
    double save[PML_TUNE_MAXVARS * 2];
    slong c;
    int r;

    for (c = 0; c < nk; c++)
    {
        knob[c] = pml_knob_find(K[c].name);
        save[c] = pml_knob_get(knob[c]);
        if (val[c] >= 0.0)
            pml_knob_try(knob[c], val[c]);
    }
    r = _tms_choice_dispatch(I);
    for (c = 0; c < nk; c++)
        pml_knob_try(knob[c], save[c]);
    return r;
}

/* times the variants v of which, by fns[v](args[v]) (NULL: not timed),
   into t[v]; at half the budget, as tune-slices.c */
static void _tms_time_fns(double * t, slong nv, unsigned which, pml_tune_fn * fns,
                          void * const * args, const pml_tune_options_struct * opt)
{
    pml_tune_fn f[PML_TUNE_MAXVARS];
    void * a[PML_TUNE_MAXVARS];
    pml_tune_timing_struct tt[PML_TUNE_MAXVARS];
    slong idx[PML_TUNE_MAXVARS];
    slong k = 0, v;

    for (v = 0; v < nv; v++)
        if ((which & (1u << v)) && fns[v] != NULL)
        {
            f[k] = fns[v];
            a[k] = args[v];
            idx[k++] = v;
        }
    if (k == 0)
        return;
    pml_tune_time_interleaved(tt, k, f, a, opt->budget / 2);
    for (v = 0; v < k; v++)
        t[idx[v]] = tt[v].time;
}

/*------------------------------------------------------------*/
/* rules 1 and 2: the dispatcher                              */
/*------------------------------------------------------------*/

typedef struct
{
    nmod_poly_mat_struct * C;
    const nmod_poly_mat_struct * A;
    const nmod_poly_mat_struct * B;
    const _tms_item_struct * I;
    int routine;
}
_tms_dispatch_arg_struct;

static void _tms_run_routine(void * p)
{
    const _tms_dispatch_arg_struct * a = p;
    const _tms_item_struct * I = a->I;
    _nmod_poly_mat_mulmid_routine(a->C, a->A, I->len1, a->B, I->len2, I->nlo, I->nhi,
                                  a->routine);
}

/* times the routines routine[v] for the variants v of which */
static void _tms_time_routines(double * t, const _tms_item_struct * I, slong nv,
                               const int * routine, unsigned which,
                               flint_rand_t state, const pml_tune_options_struct * opt)
{
    const ulong modn = _tms_prime(I->p);
    _tms_dispatch_arg_struct arg[PML_TUNE_MAXVARS];
    pml_tune_fn fns[PML_TUNE_MAXVARS];
    void * args[PML_TUNE_MAXVARS];
    nmod_poly_mat_t A, B, C;
    slong v;

    nmod_poly_mat_init(A, I->m, I->k, modn);
    nmod_poly_mat_init(B, I->k, I->n, modn);
    nmod_poly_mat_init(C, I->m, I->n, modn);
    nmod_poly_mat_rand(A, state, I->len1);
    nmod_poly_mat_rand(B, state, I->len2);
    for (v = 0; v < nv; v++)
    {
        arg[v].C = C;
        arg[v].A = A;
        arg[v].B = B;
        arg[v].I = I;
        arg[v].routine = routine[v];
        args[v] = arg + v;
        fns[v] = _tms_run_routine;
    }
    _tms_time_fns(t, nv, which, fns, args, opt);
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(C);
}

/* rule 1: thin shapes */

#define TMS_THIN_NVARS 3
static const char * const _tms_thin_vars[TMS_THIN_NVARS] = {
    "vandermonde1", "naive", "sd_fft_direct" };
static const int _tms_thin_routine[TMS_THIN_NVARS] = {
    _PML_MULMID_VANDERMONDE1, _PML_MULMID_NAIVE, _PML_MULMID_SD_FFT_DIRECT };

/* vandermonde1 is timed up to this number of points */
#define TMS_THIN_MAXNPTS 64

static const _tms_knob_struct _tms_thin_knobs[] = {
    { "NMOD_POLY_MAT_MULMID_K0_THIN_NPTS", TMS_THIN_MAXNPTS },
    { "NMOD_POLY_MAT_MULMID_K1_THIN_NPTS", TMS_THIN_MAXNPTS },
    { "NMOD_POLY_MAT_MULMID_K2_THIN_NPTS", TMS_THIN_MAXNPTS },
    { "NMOD_POLY_MAT_MULMID_K3_THIN_NPTS", TMS_THIN_MAXNPTS },
    { "NMOD_POLY_MAT_MULMID_K4_THIN_NPTS", TMS_THIN_MAXNPTS },
    { "NMOD_POLY_MAT_MULMID_THIN_NAIVE_LEN", 1024 },
    { "NMOD_POLY_MAT_MULMID_THIN_NAIVE_LEN_LARGE", 1024 },
    { "NMOD_POLY_MAT_MULMID_ROW_NAIVE_LEN", 1024 },
    { "NMOD_POLY_MAT_MULMID_ROW_DIRECT_LEN", 1024 } };

static int _tms_thin_knob(double * hi, pml_knob_srcptr knob)
{
    return _tms_knob_find(hi, knob, _tms_thin_knobs,
                          sizeof(_tms_thin_knobs) / sizeof(_tms_thin_knobs[0]));
}

/* one row (two times in three) or inner dimension 1; dimensions up to 512,
   the short length up to 256, the long one up to 64 times longer, or the
   balanced middle product of the approximant bases; one input in eight is
   one row times k x k with a left operand of length 4, or inner dimension
   1 with lengths 16 or 32 and 129, modulo the 50-bit prime */
static void _tms_thin_random(void * item, slong i, flint_rand_t state,
                             const pml_tune_options_struct * opt)
{
    _tms_item_struct * I = item;
    do
    {
        const int weak = (i % 8 == 7);
        const int row = weak ? (int) ((i / 8) % 2) : (n_randint(state, 3) != 0);
        const int c = (int) n_randint(state, 4);
        int left_short = (int) n_randint(state, 2);
        slong s, l;

        I->p = weak ? 3 : (int) n_randint(state, TMS_NPRIMES);
        if (row)
        {
            I->m = 1;
            I->k = pml_tune_rand_log(state, weak ? 2 : 1, 512);
            I->n = n_randint(state, 2) ? I->k : pml_tune_rand_log(state, 1, 512);
        }
        else
        {
            I->m = pml_tune_rand_log(state, 2, 512);
            I->k = 1;
            I->n = pml_tune_rand_log(state, 1, 512);
        }
        s = pml_tune_rand_log(state, 1, 256);
        l = FLINT_MIN(pml_tune_rand_log(state, s, 64 * s), 16384);
        if (weak && row)
        {
            s = 4;
            l = pml_tune_rand_log(state, 8, 1024);
            left_short = 1;
        }
        else if (weak)
        {
            s = n_randint(state, 2) ? 16 : 32;
            l = 129;
        }
        I->len1 = left_short ? s : l;
        I->len2 = left_short ? l : s;
        if (c < 3 || weak)
            _tms_window(I, c % 3, s, l);
        else
        {
            /* balanced: nlo = nhi / 2, the short operand of length nlo + 1 */
            I->nhi = pml_tune_rand_log(state, 2, 512);
            I->nlo = I->nhi / 2;
            I->len1 = left_short ? I->nlo + 1 : I->nhi;
            I->len2 = left_short ? I->nhi : I->nlo + 1;
        }
    }
    while (_tms_too_large(I, _tms_maxops, opt) || !_tms_unreduced(I, 1) || _tms_sliced(I));

    /* vandermonde1 can be chosen if it is with THIN_NPTS at its value hi */
    {
        const double hi[5] = { TMS_THIN_MAXNPTS, TMS_THIN_MAXNPTS, TMS_THIN_MAXNPTS,
                               TMS_THIN_MAXNPTS, TMS_THIN_MAXNPTS };
        I->ok = 6u | ((_tms_choice_with(I, _tms_thin_knobs, hi, 5)
                       == _PML_MULMID_VANDERMONDE1) ? 1u : 0u);
    }
}

static int _tms_thin_choice(const void * item)
{
    const int r = _tms_choice_dispatch(item);
    int v;
    for (v = 0; v < TMS_THIN_NVARS - 1; v++)
        if (r == _tms_thin_routine[v])
            return v;
    return TMS_THIN_NVARS - 1;
}

static void _tms_thin_time(double * t, const void * item, unsigned which, flint_rand_t state,
                           const pml_tune_options_struct * opt)
{
    const _tms_item_struct * I = item;
    _tms_time_routines(t, I, TMS_THIN_NVARS, _tms_thin_routine, which & I->ok, state, opt);
}

static const pml_tune_rule_struct _tms_thin_rule = {
    .name = "mulmid_thin", .prefix = "NMOD_POLY_MAT_MULMID_",
    .size = sizeof(_tms_item_struct),
    .nvars = TMS_THIN_NVARS, .vars = _tms_thin_vars, .reference = -1,
    .ngroups = TMS_NPRIMES, .groups = _tms_groups,
    .nitems = { 600, 1000, 2500 }, .ncheck = { 60, 100, 250 },
    .knob = _tms_thin_knob, .random = _tms_thin_random, .choice = _tms_thin_choice,
    .time = _tms_thin_time, .label = _tms_label, .group = _tms_group };

static void tune_mulmid_thin(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_tms_thin_rule, opt);
}

/* rule 2: short left operands */

#define TMS_SHORT_NVARS 3
static const char * const _tms_short_vars[TMS_SHORT_NVARS] = { "flint", "coeffs", "table" };

static const _tms_knob_struct _tms_short_knobs[] = {
    { "NMOD_POLY_MAT_MULMID_COEFFS_K", 1024 },
    { "NMOD_POLY_MAT_MULMID_COEFFS_K_LARGE", 1024 },
    { "NMOD_POLY_MAT_MULMID_COEFFS_MAX_LARGE", 1024 },
    { "NMOD_POLY_MAT_MULMID_K0_SHORT_LEFT_A", 64 },
    { "NMOD_POLY_MAT_MULMID_K1_SHORT_LEFT_A", 64 },
    { "NMOD_POLY_MAT_MULMID_K2_SHORT_LEFT_A", 64 },
    { "NMOD_POLY_MAT_MULMID_K3_SHORT_LEFT_A", 64 },
    { "NMOD_POLY_MAT_MULMID_K4_SHORT_LEFT_A", 64 },
    { "NMOD_POLY_MAT_MULMID_K0_SHORT_LEFT_B", 1024 },
    { "NMOD_POLY_MAT_MULMID_K1_SHORT_LEFT_B", 1024 },
    { "NMOD_POLY_MAT_MULMID_K2_SHORT_LEFT_B", 1024 },
    { "NMOD_POLY_MAT_MULMID_K3_SHORT_LEFT_B", 1024 },
    { "NMOD_POLY_MAT_MULMID_K4_SHORT_LEFT_B", 1024 },
    { "NMOD_POLY_MAT_MULMID_SHORT_LEFT_LARGE_DIM", 512 },
    { "NMOD_POLY_MAT_MULMID_SHORT_LEFT_LARGE_NHI", 16384 },
    { "NMOD_POLY_MAT_MULMID_SHORT_LEFT_LARGE_LEN1", 64 },
    { "NMOD_POLY_MAT_MULMID_SHORT_LEFT_FLINT_MAX_DIM", 512 } };
/* the first 16 knobs: the branch of the coefficient matrices, which they
   turn off at 0 and allow the most at their value hi; the last one: the
   branch of FLINT's product, the same */
#define TMS_SHORT_NCOEFFS 16

static int _tms_short_knob(double * hi, pml_knob_srcptr knob)
{
    return _tms_knob_find(hi, knob, _tms_short_knobs,
                          sizeof(_tms_short_knobs) / sizeof(_tms_short_knobs[0]));
}

/* the choice of the dispatcher for I with the knobs of the branch of the
   coefficient matrices at 0 (coeffs = 0) or at their value hi (coeffs = 1),
   and the knob of FLINT's product at 0 or at its value hi (flint = 0, 1);
   SHORT_LEFT_LARGE_DIM turns the exception off at its value hi, and
   SHORT_LEFT_LARGE_NHI and _LEN1 are left alone */
static int _tms_short_eval(const _tms_item_struct * I, int coeffs, int flint)
{
    const slong nk = sizeof(_tms_short_knobs) / sizeof(_tms_short_knobs[0]);
    double val[sizeof(_tms_short_knobs) / sizeof(_tms_short_knobs[0])];
    slong c;

    for (c = 0; c < nk; c++)
        val[c] = ((c < TMS_SHORT_NCOEFFS) ? coeffs : flint) ? _tms_short_knobs[c].hi : 0.0;
    val[TMS_SHORT_NCOEFFS - 2] = val[TMS_SHORT_NCOEFFS - 1] = -1.0;
    return _tms_choice_with(I, _tms_short_knobs, val, nk);
}

/* pmat1 m x k, m, k >= 2, of length up to 64 times pmat2 k x n with few
   columns half of the time; windows: the middle product of pmat1 by a
   longer pmat2, a low product, or the balanced middle product; one input
   in eight is 32 x 32 times 32 x 16 with len1 = 2 to 4. The cost bound
   includes the coefficient matrices, len1 m k n (nhi - nlo) / 8 */
static void _tms_short_random(void * item, slong i, flint_rand_t state,
                              const pml_tune_options_struct * opt)
{
    _tms_item_struct * I = item;
    do
    {
        const int weak = (i % 8 == 7);
        const int c = (int) n_randint(state, 8);
        slong w;

        I->p = (int) n_randint(state, TMS_NPRIMES);
        I->k = weak ? 32 : pml_tune_rand_log(state, 2, 256);
        I->m = (weak || n_randint(state, 2)) ? I->k : pml_tune_rand_log(state, 2, 256);
        I->n = weak ? 16 : (n_randint(state, 2) ? pml_tune_rand_log(state, 1, 16)
                                               : pml_tune_rand_log(state, 1, 256));
        I->len1 = weak ? 2 + (slong) n_randint(state, 3) : pml_tune_rand_log(state, 1, 64);
        w = pml_tune_rand_log(state, FLINT_MAX(I->len1, 4), FLINT_MAX(64 * I->len1, 1024));
        if (c < 3)
        {
            /* middle product, window of length w */
            I->nlo = I->len1 - 1;
            I->nhi = I->nlo + w;
            I->len2 = I->nhi;
        }
        else if (c < 6)
        {
            /* low product */
            I->len2 = w;
            I->nlo = 0;
            I->nhi = w;
        }
        else
        {
            /* balanced */
            I->nlo = I->len1 - 1;
            I->nhi = FLINT_MAX(2 * I->nlo, 1);
            I->len2 = I->nhi;
        }
    }
    while (_tms_too_large(I, _tms_maxops, opt) || !_tms_unreduced(I, 1) || _tms_sliced(I)
           || (double) I->len1 * I->m * I->k * I->n * (I->nhi - I->nlo) / 8.0
              > _tms_maxops[opt->level]);
    /* the routine of the table: both branches off; whether each branch can
       be chosen: on at its most */
    I->table = _tms_short_eval(I, 0, 0);
    I->ok = 4u | ((_tms_short_eval(I, 0, 1) == _PML_MULMID_FLINT) ? 1u : 0u)
               | ((_tms_short_eval(I, 1, 0) == _PML_MULMID_COEFFS) ? 2u : 0u);
}

static int _tms_short_choice(const void * item)
{
    const int r = _tms_choice_dispatch(item);
    return (r == _PML_MULMID_FLINT) ? 0 : (r == _PML_MULMID_COEFFS) ? 1 : 2;
}

static void _tms_short_time(double * t, const void * item, unsigned which, flint_rand_t state,
                            const pml_tune_options_struct * opt)
{
    const _tms_item_struct * I = item;
    const int routine[TMS_SHORT_NVARS] = { _PML_MULMID_FLINT, _PML_MULMID_COEFFS, I->table };
    /* only the branches that the knobs can choose */
    _tms_time_routines(t, I, TMS_SHORT_NVARS, routine, which & I->ok, state, opt);
}

static const pml_tune_rule_struct _tms_short_rule = {
    .name = "mulmid_short", .prefix = "NMOD_POLY_MAT_MULMID_",
    .size = sizeof(_tms_item_struct),
    .nvars = TMS_SHORT_NVARS, .vars = _tms_short_vars, .reference = 2,
    .ngroups = TMS_NPRIMES, .groups = _tms_groups,
    .nitems = { 600, 1000, 2500 }, .ncheck = { 60, 100, 250 },
    .knob = _tms_short_knob, .random = _tms_short_random, .choice = _tms_short_choice,
    .time = _tms_short_time, .label = _tms_label, .group = _tms_group };

static void tune_mulmid_short(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_tms_short_rule, opt);
}

/*------------------------------------------------------------*/
/* rule 3: A - Q B, wrapped or low product                    */
/*------------------------------------------------------------*/

#define TMS_WRAP_NVARS 2
static const char * const _tms_wrap_vars[TMS_WRAP_NVARS] = { "low", "wrapped" };

static const _tms_knob_struct _tms_wrap_knobs[] = {
    { "NMOD_POLY_MAT_WRAP_MIN_N", 4096 },
    { "NMOD_POLY_MAT_WRAP_ROW_LEN", 4096 },
    { "NMOD_POLY_MAT_WRAP_SHORT_LEN", 4096 },
    { "NMOD_POLY_MAT_WRAP_SHORT_LEN_LARGE", 4096 },
    { "NMOD_POLY_MAT_WRAP_SHORT_LEN_BIG", 4096 },
    { "NMOD_POLY_MAT_WRAP_THIN_RATIO", 256 },
    { "NMOD_POLY_MAT_WRAP_THIN_RATIO_K3", 256 },
    { "NMOD_POLY_MAT_WRAP_THIN_RATIO_K3_ROW", 256 } };

static int _tms_wrap_knob(double * hi, pml_knob_srcptr knob)
{
    return _tms_knob_find(hi, knob, _tms_wrap_knobs,
                          sizeof(_tms_wrap_knobs) / sizeof(_tms_wrap_knobs[0]));
}

/* N from 12 to 2048 (64 with weak) and B of length N + 1 (three times in
   four), as the divisor of a division with remainder whose column degrees
   are N, and Q long enough for the wrapped product to be shorter than the
   low one: min(lenQ, N) + min(lenB, N) - 1 > L, with L the length of the
   wrapped product; returns 0 if that fails */
static int _tms_wrap_dims(_tms_item_struct * I, int weak, flint_rand_t state)
{
    const slong N = weak ? 64 : pml_tune_rand_log(state, 12, 2048);
    const slong L = _nmod_poly_mat_wrap_length(N);
    slong lb;

    I->len2 = (weak || n_randint(state, 4)) ? N + 1
                                            : pml_tune_rand_log(state, FLINT_MAX(N / 2, 1), N + 1);
    lb = FLINT_MIN(I->len2, N);
    I->len1 = pml_tune_rand_log(state, FLINT_MAX(L - lb + 2, 1), 4 * N);
    I->nlo = 0;
    I->nhi = N;
    return FLINT_MIN(I->len1, N) + lb - 1 > L;
}

/* Q k x m and B m x n: one row of Q a time in three, B square half of the
   time, or one column */
static void _tms_wrap_random(void * item, slong i, flint_rand_t state,
                             const pml_tune_options_struct * opt)
{
    _tms_item_struct * I = item;
    int ok;
    (void) i;
    do
    {
        const int c = (int) n_randint(state, 4);
        I->p = (int) n_randint(state, TMS_NPRIMES);
        I->m = (n_randint(state, 3) == 0) ? 1 : pml_tune_rand_log(state, 2, 256);
        I->k = pml_tune_rand_log(state, 1, 256);
        I->n = (c < 2) ? I->k : ((c == 2) ? 1 : pml_tune_rand_log(state, 1, 256));
        ok = _tms_wrap_dims(I, 0, state);
    }
    while (!ok || _tms_too_large(I, _tms_maxops, opt));
}

static int _tms_wrap_choice(const void * item)
{
    const _tms_item_struct * I = item;
    return _nmod_poly_mat_wrap_wanted(I->m, I->k, I->n, I->len1, I->len2, I->nhi,
                                      _tms_prime(I->p), 0);
}

typedef struct
{
    nmod_poly_mat_struct * R;
    const nmod_poly_mat_struct * A;
    const nmod_poly_mat_struct * Q;
    const nmod_poly_mat_struct * B;
    const _tms_item_struct * I;
    int method;
    const _nmod_poly_mat_sub_mul_wrap_precomp_struct * pre;
}
_tms_wrap_arg_struct;

static void _tms_run_wrap(void * p)
{
    const _tms_wrap_arg_struct * a = p;
    _nmod_poly_mat_sub_mul_wrap(a->R, a->A, a->Q, a->B, a->I->nhi, a->method);
}

static void _tms_run_wrap_precomp(void * p)
{
    const _tms_wrap_arg_struct * a = p;
    _nmod_poly_mat_sub_mul_wrap_precomp(a->R, a->A, a->Q, a->pre);
}

/* A - Q B with A of length lenQ + lenB - 1, as a dividend; fixed: with
   the stored transforms of B */
static void _tms_wrap_time_any(double * t, const _tms_item_struct * I, unsigned which,
                               int fixed, flint_rand_t state,
                               const pml_tune_options_struct * opt)
{
    const ulong modn = _tms_prime(I->p);
    _tms_wrap_arg_struct arg[TMS_WRAP_NVARS];
    _nmod_poly_mat_sub_mul_wrap_precomp_t pre[TMS_WRAP_NVARS];
    pml_tune_fn fns[TMS_WRAP_NVARS];
    void * args[TMS_WRAP_NVARS];
    nmod_poly_mat_t A, Q, B, R;
    int v, same = 0;

    nmod_poly_mat_init(Q, I->m, I->k, modn);
    nmod_poly_mat_init(B, I->k, I->n, modn);
    nmod_poly_mat_init(A, I->m, I->n, modn);
    nmod_poly_mat_init(R, I->m, I->n, modn);
    nmod_poly_mat_rand(Q, state, I->len1);
    nmod_poly_mat_rand(B, state, I->len2);
    nmod_poly_mat_rand(A, state, I->len1 + I->len2 - 1);
    for (v = 0; v < TMS_WRAP_NVARS; v++)
    {
        arg[v].R = R;
        arg[v].A = A;
        arg[v].Q = Q;
        arg[v].B = B;
        arg[v].I = I;
        arg[v].method = v;
        arg[v].pre = pre[v];
        args[v] = arg + v;
        fns[v] = fixed ? _tms_run_wrap_precomp : _tms_run_wrap;
        if (fixed)
            _nmod_poly_mat_sub_mul_wrap_precomp_init(pre[v], B, I->len1, I->nhi, v);
    }
    /* stored transforms at the wrapped length not available: the low ones */
    if (fixed && pre[1]->L == 0)
    {
        same = 1;
        fns[1] = NULL;
        which |= 1u;
    }
    _tms_time_fns(t, TMS_WRAP_NVARS, which, fns, args, opt);
    if (same)
        t[1] = t[0];
    if (fixed)
        for (v = 0; v < TMS_WRAP_NVARS; v++)
            _nmod_poly_mat_sub_mul_wrap_precomp_clear(pre[v]);
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(Q);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(R);
}

static void _tms_wrap_time(double * t, const void * item, unsigned which, flint_rand_t state,
                           const pml_tune_options_struct * opt)
{
    _tms_wrap_time_any(t, item, which, 0, state, opt);
}

static const pml_tune_rule_struct _tms_wrap_rule = {
    .name = "wrap", .prefix = "NMOD_POLY_MAT_WRAP_", .size = sizeof(_tms_item_struct),
    .nvars = TMS_WRAP_NVARS, .vars = _tms_wrap_vars, .reference = 0,
    .ngroups = TMS_NPRIMES, .groups = _tms_groups,
    .nitems = { 500, 800, 2000 }, .ncheck = { 50, 80, 200 },
    .knob = _tms_wrap_knob, .random = _tms_wrap_random, .choice = _tms_wrap_choice,
    .time = _tms_wrap_time, .label = _tms_label, .group = _tms_group };

static void tune_wrap(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_tms_wrap_rule, opt);
}

/*------------------------------------------------------------*/
/* rules 4 and 5: a fixed right operand                       */
/*------------------------------------------------------------*/

#define TMS_FIXED_NVARS 2
static const char * const _tms_fixed_vars[TMS_FIXED_NVARS] = { "plain", "stored" };

static const _tms_knob_struct _tms_fixed_knobs[] = {
    { "NMOD_POLY_MAT_MULMID_PRECOMP_MIN_LEN1", 256 },
    { "NMOD_POLY_MAT_MULMID_PRECOMP_ROW_LEN1", 1024 },
    { "NMOD_POLY_MAT_MULMID_PRECOMP_ROW_LEN2", 16384 },
    { "NMOD_POLY_MAT_MULMID_K0_SHORT_LEFT_FLINT_STORED", 16384 },
    { "NMOD_POLY_MAT_MULMID_K1_SHORT_LEFT_FLINT_STORED", 16384 },
    { "NMOD_POLY_MAT_MULMID_K2_SHORT_LEFT_FLINT_STORED", 16384 },
    { "NMOD_POLY_MAT_MULMID_K3_SHORT_LEFT_FLINT_STORED", 16384 },
    { "NMOD_POLY_MAT_MULMID_K4_SHORT_LEFT_FLINT_STORED", 16384 } };

static int _tms_fixed_knob(double * hi, pml_knob_srcptr knob)
{
    return _tms_knob_find(hi, knob, _tms_fixed_knobs,
                          sizeof(_tms_fixed_knobs) / sizeof(_tms_fixed_knobs[0]));
}

/* the products by a fixed operand of the library: pmat1 with one row half
   of the time, otherwise m x k with m up to 64, times pmat2 k x k (three
   times in four) or k x n; windows: a low product (Dixon's lifting, len1 at
   most len2 = nhi, and divisions, len1 = len2 = nhi), the window
   [h - 1, 2 h - 1) for len1 = h and len2 from h to 2 h - 1 (divide and
   conquer of series solving), or [l - 1, l + len2 - 1) for len1 = l and
   len2 from l / 2 to 2 l (residuals of Dixon's lifting) */
static void _tms_fixed_random(void * item, slong i, flint_rand_t state,
                              const pml_tune_options_struct * opt)
{
    _tms_item_struct * I = item;
    (void) i;
    do
    {
        const int c = (int) n_randint(state, 3);
        const slong s = pml_tune_rand_log(state, 1, 256);

        I->p = (int) n_randint(state, TMS_NPRIMES);
        I->m = n_randint(state, 2) ? 1 : pml_tune_rand_log(state, 2, 64);
        I->k = pml_tune_rand_log(state, 1, 256);
        I->n = n_randint(state, 4) ? I->k : pml_tune_rand_log(state, 1, 256);
        I->len1 = s;
        if (c == 0)
        {
            I->len2 = n_randint(state, 4) ? FLINT_MIN(pml_tune_rand_log(state, s, 32 * s), 8192)
                                          : s;
            I->nlo = 0;
            I->nhi = I->len2;
        }
        else if (c == 1)
        {
            I->len2 = pml_tune_rand_log(state, s, 2 * s - 1);
            I->nlo = s - 1;
            I->nhi = 2 * s - 1;
        }
        else
        {
            I->len2 = pml_tune_rand_log(state, FLINT_MAX(s / 2, 1), 2 * s);
            I->nlo = s - 1;
            I->nhi = s + I->len2 - 1;
        }
    }
    while (_tms_too_large(I, _tms_maxops_fixed, opt) || !_tms_unreduced(I, 0));
}

static int _tms_fixed_choice(const void * item)
{
    const _tms_item_struct * I = item;
    const ulong modn = _tms_prime(I->p);
    slong row_len1;
    /* the lengths are those that the initialization compares (see
       _tms_unreduced) */
    if (!_nmod_poly_mat_mulmid_precomp_right_stored(&row_len1, modn, I->k, I->len1, I->len2,
                                                    I->nlo))
        return 0;
    return !_nmod_poly_mat_mulmid_precomp_right_plain(row_len1, I->m, I->k, I->n, I->len1,
                                                      I->len2, I->nlo, I->nhi, modn);
}

typedef struct
{
    nmod_poly_mat_struct * C;
    const nmod_poly_mat_struct * A;
    const nmod_poly_mat_struct * B;
    const _tms_item_struct * I;
    const nmod_poly_mat_mulmid_precomp_right_struct * pre;
}
_tms_fixed_arg_struct;

static void _tms_run_fixed_plain(void * p)
{
    const _tms_fixed_arg_struct * a = p;
    nmod_poly_mat_mulmid(a->C, a->A, a->B, a->I->nlo, a->I->nhi);
}

static void _tms_run_fixed_stored(void * p)
{
    const _tms_fixed_arg_struct * a = p;
    nmod_poly_mat_mulmid_precomp_right(a->C, a->A, a->pre, a->I->nhi);
}

static void _tms_fixed_time(double * t, const void * item, unsigned which, flint_rand_t state,
                            const pml_tune_options_struct * opt)
{
    const _tms_item_struct * I = item;
    const ulong modn = _tms_prime(I->p);
    _tms_fixed_arg_struct arg;
    nmod_poly_mat_mulmid_precomp_right_t pre;
    pml_tune_fn fns[TMS_FIXED_NVARS] = { _tms_run_fixed_plain, _tms_run_fixed_stored };
    void * args[TMS_FIXED_NVARS] = { &arg, &arg };
    nmod_poly_mat_t A, B, C;
    int same;

    nmod_poly_mat_init(A, I->m, I->k, modn);
    nmod_poly_mat_init(B, I->k, I->n, modn);
    nmod_poly_mat_init(C, I->m, I->n, modn);
    nmod_poly_mat_rand(A, state, I->len1);
    nmod_poly_mat_rand(B, state, I->len2);
    _nmod_poly_mat_mulmid_precomp_right_init(pre, B, I->len1, I->nlo, I->nhi, 1);
    arg.C = C;
    arg.A = A;
    arg.B = B;
    arg.I = I;
    arg.pre = pre;
    /* no stored transforms (no plan): the plain product */
    same = !nmod_poly_mat_mulmid_precomp_right_is_fft(pre);
    if (same)
    {
        fns[1] = NULL;
        which |= 1u;
    }
    _tms_time_fns(t, TMS_FIXED_NVARS, which, fns, args, opt);
    if (same)
        t[1] = t[0];
    nmod_poly_mat_mulmid_precomp_right_clear(pre);
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(C);
}

static const pml_tune_rule_struct _tms_fixed_rule = {
    .name = "mulmid_fixed", .prefix = "NMOD_POLY_MAT_MULMID_",
    .size = sizeof(_tms_item_struct),
    .nvars = TMS_FIXED_NVARS, .vars = _tms_fixed_vars, .reference = -1,
    .ngroups = TMS_NPRIMES, .groups = _tms_groups,
    .nitems = { 400, 600, 1500 }, .ncheck = { 40, 60, 150 },
    .knob = _tms_fixed_knob, .random = _tms_fixed_random, .choice = _tms_fixed_choice,
    .time = _tms_fixed_time, .label = _tms_label, .group = _tms_group };

static void tune_mulmid_fixed(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_tms_fixed_rule, opt);
}

/* rule 5: A - Q B with B fixed */

static int _tms_wrap_fixed_knob(double * hi, pml_knob_srcptr knob)
{
    *hi = FLINT_MIN(256.0, knob->max);
    return strcmp(knob->name, "NMOD_POLY_MAT_WRAP_FIXED_RATIO") == 0;
}

/* B m x m (or m x n), Q with one row half of the time, otherwise up to 32
   rows; N and the lengths as in rule 3; one input in eight has N = 64
   modulo the 50-bit prime */
static void _tms_wrap_fixed_random(void * item, slong i, flint_rand_t state,
                                   const pml_tune_options_struct * opt)
{
    _tms_item_struct * I = item;
    int ok;
    do
    {
        const int weak = (i % 8 == 7);
        I->p = weak ? 3 : (int) n_randint(state, TMS_NPRIMES);
        I->m = n_randint(state, 2) ? 1 : pml_tune_rand_log(state, 2, 32);
        I->k = pml_tune_rand_log(state, 1, 256);
        I->n = n_randint(state, 4) ? I->k : pml_tune_rand_log(state, 1, 256);
        ok = _tms_wrap_dims(I, weak, state);
    }
    while (!ok || _tms_too_large(I, _tms_maxops_fixed, opt));
}

static int _tms_wrap_fixed_choice(const void * item)
{
    const _tms_item_struct * I = item;
    /* as _nmod_poly_mat_sub_mul_wrap_precomp_init, which does not know the
       rows of Q */
    return _nmod_poly_mat_wrap_wanted(1, I->k, I->n, I->len1, I->len2, I->nhi,
                                      _tms_prime(I->p), 1);
}

static void _tms_wrap_fixed_time(double * t, const void * item, unsigned which,
                                 flint_rand_t state, const pml_tune_options_struct * opt)
{
    _tms_wrap_time_any(t, item, which, 1, state, opt);
}

static const pml_tune_rule_struct _tms_wrap_fixed_rule = {
    .name = "wrap_fixed", .prefix = "NMOD_POLY_MAT_WRAP_", .size = sizeof(_tms_item_struct),
    .nvars = TMS_WRAP_NVARS, .vars = _tms_wrap_vars, .reference = 0,
    .ngroups = TMS_NPRIMES, .groups = _tms_groups,
    .nitems = { 250, 300, 800 }, .ncheck = { 30, 40, 100 },
    .knob = _tms_wrap_fixed_knob, .random = _tms_wrap_fixed_random,
    .choice = _tms_wrap_fixed_choice, .time = _tms_wrap_fixed_time,
    .label = _tms_label, .group = _tms_group };

static void tune_wrap_fixed(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_tms_wrap_fixed_rule, opt);
}

#else  /* PML_HAVE_MACHINE_VECTORS */

static void tune_mulmid_thin(const pml_tune_options_struct * opt)
{
    (void) opt;
    fprintf(stderr, "  nothing to tune: these rules apply with fft_small only\n");
}

static void tune_mulmid_short(const pml_tune_options_struct * opt)
{
    tune_mulmid_thin(opt);
}

static void tune_wrap(const pml_tune_options_struct * opt)
{
    tune_mulmid_thin(opt);
}

static void tune_mulmid_fixed(const pml_tune_options_struct * opt)
{
    tune_mulmid_thin(opt);
}

static void tune_wrap_fixed(const pml_tune_options_struct * opt)
{
    tune_mulmid_thin(opt);
}

#endif  /* PML_HAVE_MACHINE_VECTORS */
