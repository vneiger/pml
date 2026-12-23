/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Tuners of the use of FLINT's nmod_poly_mat_mul for small dimensions
 * (impl.h: the knobs NMOD_POLY_MAT_MUL_*SMALL_* and
 * NMOD_POLY_MAT_MULMID_*SMALL_*), for products and for middle products. They
 * run after the tables of tune-mul.c, which choose the routine otherwise.
 *
 * Each rule is fitted by pml_tune_rule (pml_tune.h) on random inputs: m x k
 * times k x n with m, k, n from 2 to 10, half of the time equal, the shorter
 * length up to 192 and the longer one up to 8 times that, one prime per kind
 * of modulus. The two variants are FLINT's product and what the dispatcher
 * does with SMALL_DIM = 0.
 *
 * Only with PML_HAVE_MACHINE_VECTORS. Included by main.c, after
 * tune-mulmid_short.c, whose inputs and helpers are used (_tms_*). */

#if PML_HAVE_MACHINE_VECTORS

#define TSM_NVARS 2
static const char * const _tsm_vars[TSM_NVARS] = { "table", "flint" };

#define TSM_MAXDIM 10
#define TSM_MAXLEN 192

typedef struct
{
    nmod_poly_mat_struct * C;
    const nmod_poly_mat_struct * A;
    const nmod_poly_mat_struct * B;
    const _tms_item_struct * I;
}
_tsm_arg_struct;

static void _tsm_run_mul(void * p)
{
    const _tsm_arg_struct * a = p;
    _nmod_poly_mat_multiply_dispatch(a->C, a->A, a->I->len1, a->B, a->I->len2);
}

static void _tsm_run_mul_flint(void * p)
{
    const _tsm_arg_struct * a = p;
    nmod_poly_mat_mul(a->C, a->A, a->B);
}

static void _tsm_run_mulmid(void * p)
{
    const _tsm_arg_struct * a = p;
    _nmod_poly_mat_mulmid_dispatch(a->C, a->A, a->I->len1, a->B, a->I->len2,
                                   a->I->nlo, a->I->nhi);
}

static void _tsm_run_mulmid_flint(void * p)
{
    const _tsm_arg_struct * a = p;
    _nmod_poly_mat_mulmid_routine(a->C, a->A, a->I->len1, a->B, a->I->len2,
                                  a->I->nlo, a->I->nhi, _PML_MULMID_FLINT);
}

/* mul: products, otherwise middle products */
static void _tsm_time(double * t, const _tms_item_struct * I, int mul, unsigned which,
                      flint_rand_t state, const pml_tune_options_struct * opt)
{
    pml_knob_srcptr knob = pml_knob_find(mul ? "NMOD_POLY_MAT_MUL_SMALL_DIM"
                                             : "NMOD_POLY_MAT_MULMID_SMALL_DIM");
    const double save = pml_knob_get(knob);
    const ulong modn = _tms_prime(I->p);
    nmod_poly_mat_t A, B, C;
    _tsm_arg_struct arg = { C, A, B, I };
    pml_tune_fn fns[TSM_NVARS] = { mul ? _tsm_run_mul : _tsm_run_mulmid,
                                   mul ? _tsm_run_mul_flint : _tsm_run_mulmid_flint };
    void * args[TSM_NVARS] = { &arg, &arg };

    nmod_poly_mat_init(A, I->m, I->k, modn);
    nmod_poly_mat_init(B, I->k, I->n, modn);
    nmod_poly_mat_init(C, I->m, I->n, modn);
    nmod_poly_mat_rand(A, state, I->len1);
    nmod_poly_mat_rand(B, state, I->len2);
    pml_knob_try(knob, 0);
    _tms_time_fns(t, TSM_NVARS, which, fns, args, opt);
    pml_knob_try(knob, save);
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(C);
}

static void _tsm_random(_tms_item_struct * I, int mul, flint_rand_t state)
{
    int skip, rows;
    do
    {
        const int square = (int) n_randint(state, 2);
        const slong s = pml_tune_rand_log(state, 2, TSM_MAXLEN);
        const slong l = n_randint(state, 2) ? s : pml_tune_rand_log(state, s, 8 * s);
        const int left_short = (int) n_randint(state, 2);

        I->p = (int) n_randint(state, TMS_NPRIMES);
        I->k = pml_tune_rand_log(state, 2, TSM_MAXDIM);
        I->m = square ? I->k : pml_tune_rand_log(state, 2, TSM_MAXDIM);
        I->n = square ? I->k : pml_tune_rand_log(state, 2, TSM_MAXDIM);
        I->len1 = left_short ? s : l;
        I->len2 = left_short ? l : s;
        _tms_window(I, mul ? 1 : (int) n_randint(state, 3), s, l);
        if (mul)
            skip = _nmod_poly_mat_mul_slices_wanted(&rows, I->m, I->k, I->n, I->len1,
                                                    I->len2, _tms_prime(I->p)) > 0;
        else
            skip = !_tms_unreduced(I, 1) || _tms_sliced(I);
    }
    while (skip);
}

static void _tsm_mul_random(void * item, slong i, flint_rand_t state,
                            const pml_tune_options_struct * opt)
{
    (void) i;
    (void) opt;
    _tsm_random(item, 1, state);
}

static void _tsm_mulmid_random(void * item, slong i, flint_rand_t state,
                               const pml_tune_options_struct * opt)
{
    (void) i;
    (void) opt;
    _tsm_random(item, 0, state);
}

static void _tsm_mul_time(double * t, const void * item, unsigned which, flint_rand_t state,
                          const pml_tune_options_struct * opt)
{
    _tsm_time(t, item, 1, which, state, opt);
}

static void _tsm_mulmid_time(double * t, const void * item, unsigned which, flint_rand_t state,
                             const pml_tune_options_struct * opt)
{
    _tsm_time(t, item, 0, which, state, opt);
}

static int _tsm_mul_choice(const void * item)
{
    const _tms_item_struct * I = item;
    const ulong modn = _tms_prime(I->p);
    /* the kind as in _nmod_poly_mat_multiply_dispatch */
    const int kind = _pml_mul_modulus_kind(modn,
                        _pml_fft_small_single_transform(modn,
                            FLINT_BIT_COUNT((ulong) (I->len1 + I->len2 + 2)),
                            (ulong) I->k * FLINT_MIN(I->len1, I->len2)));
    return _nmod_poly_mat_mul_small_flint(kind, I->m, I->k, I->n, I->len1, I->len2);
}

static int _tsm_mulmid_choice(const void * item)
{
    const _tms_item_struct * I = item;
    return _nmod_poly_mat_mulmid_small_flint(
                _nmod_poly_mat_mulmid_kind(_tms_prime(I->p), I->k, I->len1, I->len2),
                I->m, I->k, I->n, I->len1, I->len2, I->nhi);
}

static int _tsm_knob(double * hi, pml_knob_srcptr knob, const char * prefix)
{
    if (strncmp(knob->name, prefix, strlen(prefix)) != 0 || strstr(knob->name, "SMALL_") == NULL)
        return 0;
    /* dimensions up to TSM_MAXDIM are timed */
    *hi = (strstr(knob->name, "SMALL_DIM") != NULL) ? TSM_MAXDIM
          : (strstr(knob->name, "SMALL_RATIO") != NULL) ? 64 : 2 * TSM_MAXLEN;
    return 1;
}

static int _tsm_mul_knob(double * hi, pml_knob_srcptr knob)
{
    return _tsm_knob(hi, knob, "NMOD_POLY_MAT_MUL_");
}

static int _tsm_mulmid_knob(double * hi, pml_knob_srcptr knob)
{
    return _tsm_knob(hi, knob, "NMOD_POLY_MAT_MULMID_");
}

static const pml_tune_rule_struct _tsm_mul_rule = {
    .name = "mul_small", .prefix = "NMOD_POLY_MAT_", .size = sizeof(_tms_item_struct),
    .nvars = TSM_NVARS, .vars = _tsm_vars, .reference = -1,
    .ngroups = TMS_NPRIMES, .groups = _tms_groups,
    .nitems = { 600, 1200, 3000 }, .ncheck = { 60, 100, 250 },
    .knob = _tsm_mul_knob, .random = _tsm_mul_random, .choice = _tsm_mul_choice,
    .time = _tsm_mul_time, .label = _tms_label, .group = _tms_group };

static const pml_tune_rule_struct _tsm_mulmid_rule = {
    .name = "mulmid_small", .prefix = "NMOD_POLY_MAT_", .size = sizeof(_tms_item_struct),
    .nvars = TSM_NVARS, .vars = _tsm_vars, .reference = -1,
    .ngroups = TMS_NPRIMES, .groups = _tms_groups,
    .nitems = { 600, 1200, 3000 }, .ncheck = { 60, 100, 250 },
    .knob = _tsm_mulmid_knob, .random = _tsm_mulmid_random, .choice = _tsm_mulmid_choice,
    .time = _tsm_mulmid_time, .label = _tms_label, .group = _tms_group };

static void tune_mul_small(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_tsm_mul_rule, opt);
}

static void tune_mulmid_small(const pml_tune_options_struct * opt)
{
    pml_tune_rule(&_tsm_mulmid_rule, opt);
}

#else  /* PML_HAVE_MACHINE_VECTORS */

static void tune_mul_small(const pml_tune_options_struct * opt)
{
    (void) opt;
    fprintf(stderr, "  nothing to tune: the rule applies with fft_small only\n");
}

static void tune_mulmid_small(const pml_tune_options_struct * opt)
{
    tune_mul_small(opt);
}

#endif  /* PML_HAVE_MACHINE_VECTORS */
