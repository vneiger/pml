/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/flint.h>
#include <flint/nmod_poly.h>
#include <stdlib.h>  // for atoi
#include <string.h>
#include <time.h>

#include <flint/ulong_extras.h>
#include <flint/profiler.h>
#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_poly_mat.h>

#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_utils.h"
#include "nmod_poly_mat_kernel.h"

#define MEASURE_SAMPLE 0

/* Shift types are:
 * -1 -> [TODO not implemented yet] negative shift that represents known degree bound on a kernel basis
 * 0 -> input degrees: shift == row degrees of input matrix
 * 1 -> uniform: shift == (0,...,0)
 * 100 -> [TODO not implemented yet] shift that yields the kernel basis Hermite form
 * */

typedef struct
{
    slong rdim;  /* row dimension */
    slong cdim;  /* column dimension */
    slong deg;   /* degree */
    slong rank;  /* rank */
    slong stype; /* shift type */
    slong modn;  /* modulus */
}
time_args;

#define TIME_KER(fun)                                   \
void time_##fun(time_args targs, flint_rand_t state)    \
{                                                       \
    const slong rdim = targs.rdim;                      \
    const slong cdim = targs.cdim;                      \
    const slong deg = targs.deg;                        \
    /* const slong rank = targs.rank; */ /* TODO */     \
    const slong stype = targs.stype;                    \
    const slong n = targs.modn;                         \
                                                        \
    nmod_t mod;                                         \
    nmod_init(&mod, n);                                 \
                                                        \
    nmod_poly_mat_t pmat;                               \
    nmod_poly_mat_init(pmat, rdim, cdim, n);            \
    nmod_poly_mat_rand(pmat, state, deg);               \
                                                        \
    slong * pivind = FLINT_ARRAY_ALLOC(rdim, slong);    \
    slong * shift = FLINT_ARRAY_ALLOC(rdim, slong);     \
                                                        \
    if (stype != 0 && stype != 1)                       \
        flint_printf("~warning~ unsupported stype\n");  \
                                                        \
    nmod_poly_mat_t ker;                                \
    nmod_poly_mat_init(ker, rdim, rdim, n);             \
                                                        \
    double FLINT_SET_BUT_UNUSED(tcpu), twall;           \
                                                        \
    TIMEIT_START;                                       \
    nmod_poly_mat_t copy_pmat;                          \
    nmod_poly_mat_init_set(copy_pmat, pmat);            \
    if (stype == 1)                                     \
        for (slong i = 0; i < rdim; i++)                \
            shift[i] = 0;                               \
    else if (stype == 0)                                \
        nmod_poly_mat_row_degree_zero(shift,            \
                                      pmat, NULL);      \
                                                        \
    nmod_poly_mat_##fun(ker, pivind, shift, copy_pmat); \
    nmod_poly_mat_clear(copy_pmat);                     \
    TIMEIT_STOP_VALUES(tcpu, twall);                    \
                                                        \
    flint_printf("%.2e", twall);                        \
                                                        \
    flint_free(pivind);                                 \
    flint_free(shift);                                  \
    nmod_poly_mat_clear(pmat);                          \
    nmod_poly_mat_clear(ker);                           \
}

/* similar function, but creating matrix with unbalanced row degrees */
#define TIME_KER_UNBALANCED(fun)                                    \
void time_##fun##_unbalanced(time_args targs, flint_rand_t state)     \
{                                                                   \
    const slong rdim = targs.rdim;                                  \
    const slong cdim = targs.cdim;                                  \
    const slong deg = targs.deg;                                    \
    /* const slong rank = targs.rank; */ /* TODO */                 \
    const slong stype = targs.stype;                                \
    const slong n = targs.modn;                                     \
                                                                    \
    nmod_t mod;                                                     \
    nmod_init(&mod, n);                                             \
                                                                    \
    nmod_poly_mat_t pmat;                                           \
    nmod_poly_mat_init(pmat, rdim, cdim, n);                        \
    for (slong i = 0; i < rdim; i++)                                \
    {                                                               \
        slong d = n_randint(state, deg);                            \
        for (slong j = 0; j < cdim; j++)                            \
            nmod_poly_randtest(nmod_poly_mat_entry(pmat, i, j),     \
                               state, d);                           \
    }                                                               \
                                                                    \
    slong * pivind = FLINT_ARRAY_ALLOC(rdim, slong);                \
    slong * shift = FLINT_ARRAY_ALLOC(rdim, slong);                 \
                                                                    \
    if (stype != 0 && stype != 1)                                   \
        flint_printf("~warning~ unsupported stype\n");              \
                                                                    \
    nmod_poly_mat_t ker;                                            \
    nmod_poly_mat_init(ker, rdim, rdim, n);                         \
                                                                    \
    double FLINT_SET_BUT_UNUSED(tcpu), twall;                       \
                                                                    \
    TIMEIT_START;                                                   \
    nmod_poly_mat_t copy_pmat;                                      \
    nmod_poly_mat_init_set(copy_pmat, pmat);                        \
    if (stype == 1)                                                 \
        for (slong i = 0; i < rdim; i++)                            \
            shift[i] = 0;                                           \
    else if (stype == 0)                                            \
        nmod_poly_mat_row_degree_zero(shift, pmat, NULL);           \
    nmod_poly_mat_##fun(ker, pivind, shift, copy_pmat);             \
    nmod_poly_mat_clear(copy_pmat);                                 \
    TIMEIT_STOP_VALUES(tcpu, twall);                                \
                                                                    \
    flint_printf("%.2e", twall);                                    \
                                                                    \
    flint_free(pivind);                                             \
    flint_free(shift);                                              \
    nmod_poly_mat_clear(pmat);                                      \
    nmod_poly_mat_clear(ker);                                       \
}

void time_nullspace(time_args targs, flint_rand_t state)
{
    const slong rdim = targs.rdim;
    const slong cdim = targs.cdim;
    const slong deg = targs.deg;
    /* const slong rank = targs.rank; */ /* TODO */
    const slong n = targs.modn;

    nmod_t mod;
    nmod_init(&mod, n);

    nmod_poly_mat_t pmat;
    nmod_poly_mat_init(pmat, cdim, rdim, n);
    nmod_poly_mat_rand(pmat, state, deg);

    nmod_poly_mat_t ker;
    nmod_poly_mat_init(ker, rdim, rdim, n);

    double FLINT_SET_BUT_UNUSED(tcpu), twall;

    TIMEIT_START;
    nmod_poly_mat_nullspace(ker, pmat);
    TIMEIT_STOP_VALUES(tcpu, twall);

    flint_printf("%.2e", twall);

    nmod_poly_mat_clear(pmat);
    nmod_poly_mat_clear(ker);
}

void time_nullspace_unbalanced(time_args targs, flint_rand_t state)
{
    const slong rdim = targs.rdim;
    const slong cdim = targs.cdim;
    const slong deg = targs.deg;
    /* const slong rank = targs.rank; */ /* TODO */
    const slong n = targs.modn;

    nmod_t mod;
    nmod_init(&mod, n);

    nmod_poly_mat_t pmat;
    nmod_poly_mat_init(pmat, cdim, rdim, n);
    for (slong j = 0; j < rdim; j++)
    {
        slong d = n_randint(state, deg);
        for (slong i = 0; i < cdim; i++)
            nmod_poly_randtest(nmod_poly_mat_entry(pmat, i, j),
                               state, d);
    }

    nmod_poly_mat_t ker;
    nmod_poly_mat_init(ker, rdim, rdim, n);

    double FLINT_SET_BUT_UNUSED(tcpu), twall;

    TIMEIT_START;
    nmod_poly_mat_nullspace(ker, pmat);
    TIMEIT_STOP_VALUES(tcpu, twall);

    flint_printf("%.2e", twall);

    nmod_poly_mat_clear(pmat);
    nmod_poly_mat_clear(ker);
}

TIME_KER(kernel_via_approx)
TIME_KER(kernel_zls_approx)
TIME_KER_UNBALANCED(kernel_via_approx)
TIME_KER_UNBALANCED(kernel_zls_approx)

/*-------------------------*/
/*  Popov form             */
/*-------------------------*/

/* `p-kernel popov BITS`: cost of the shift-Popov form in nmod_poly_mat_kernel
 * (left kernel, ROW_LOWER), ORD_WEAK_POPOV against POPOV, on ten shapes
 * m x n of degree d; inputs: generic (random of degree d), and unbalanced
 * rows (row degrees random in [0, d], two of them 4d); shifts: rdeg (the row
 * degree of the input, the default), zero, rand (random in [0, d]), and
 * wide (random in [0, m d]). Times per run in ms, in batches of at least
 * 20 ms, best of 3 batches, the two forms interleaved. Each line ends with the nullity, the degree of
 * the transformation from the weak Popov kernel basis to the Popov one (0: a
 * constant transformation, also when the former is already Popov), and "ok"
 * if the Popov output is a Popov kernel basis (nmod_poly_mat_is_kernel). */

static double
_now_ms(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1e3 + ts.tv_nsec * 1e-6;
}

/* variant v: ORD_WEAK_POPOV (v = 0) or POPOV (v = 1), output in ker[v] and
 * in the v-th m entries of sh */
typedef struct
{
    nmod_poly_mat_struct * ker;
    slong * sh;
    const slong * sh0;
    const nmod_poly_mat_struct * pmat;
    slong nullity;
}
_kernel_run_struct;

static void
_kernel_run(int v, void * ctx)
{
    _kernel_run_struct * kr = ctx;
    const slong m = kr->pmat->r;
    slong * sh = kr->sh + v * m;

    for (slong j = 0; j < m; j++)
        sh[j] = kr->sh0[j];
    kr->nullity = nmod_poly_mat_kernel(kr->ker + v, NULL, sh, kr->pmat,
                                       (v == 0) ? ORD_WEAK_POPOV : POPOV, ROW_LOWER);
}

/* times per run of the two variants, interleaved: for each, batches of runs
 * whose size is doubled until a batch takes at least 20 ms (or a run 1 s);
 * then two more rounds of one batch per variant; t[v] is the best time per
 * run of variant v, in ms */
static void
_time_kernel(double * t, _kernel_run_struct * kr)
{
    slong reps[2];

    for (int v = 0; v < 2; v++)
    {
        reps[v] = 1;
        for (;;)
        {
            double t0 = _now_ms();
            for (slong i = 0; i < reps[v]; i++)
                _kernel_run(v, kr);
            t[v] = _now_ms() - t0;
            if (t[v] >= 20 || reps[v] >= (WORD(1) << 20))
                break;
            reps[v] *= 2;
        }
        t[v] /= reps[v];
    }
    for (int r = 0; r < 2; r++)
        for (int v = 0; v < 2; v++)
        {
            double t0, tt;
            if (t[v] >= 1000)
                continue;
            t0 = _now_ms();
            for (slong i = 0; i < reps[v]; i++)
                _kernel_run(v, kr);
            tt = (_now_ms() - t0) / reps[v];
            if (tt < t[v])
                t[v] = tt;
        }
}

static void
profile_popov(slong bits)
{
    /* m, n, d */
    const slong shapes[10][3] = {
        {4, 1, 64}, {8, 2, 32}, {16, 1, 64}, {16, 4, 32}, {16, 8, 16},
        {32, 1, 128}, {32, 8, 32}, {32, 16, 16}, {64, 16, 8}, {64, 32, 8}};
    const char * input_name[2] = {"generic", "unbalanced"};
    const char * shift_name[4] = {"rdeg", "zero", "rand", "wide"};
    const ulong p = n_nextprime(UWORD(1) << (bits - 1), 1);
    flint_rand_t state;

    flint_rand_init(state);
    flint_rand_set_seed(state, 1234, 5678);
    flint_printf("# kernel popov, %wd-bit prime %wu\n", bits, p);
    flint_printf("# input shift m n d | ms: weak popov | popov/weak | nullity, degree of the transformation\n");

    for (int a = 0; a < 10; a++)
    for (int in = 0; in < 2; in++)
    for (int sk = 0; sk < 4; sk++)
    {
        const slong m = shapes[a][0], n = shapes[a][1], d = shapes[a][2];
        nmod_poly_mat_t pmat, W;
        nmod_poly_mat_struct ker[2];
        slong * sh0 = FLINT_ARRAY_ALLOC(m, slong);
        slong * sh = FLINT_ARRAY_ALLOC(2 * m, slong);
        double t[2];
        slong nullity, e;
        int ok;
        _kernel_run_struct kr;

        nmod_poly_mat_init(pmat, m, n, p);
        nmod_poly_mat_init(ker + 0, m, m, p);
        nmod_poly_mat_init(ker + 1, m, m, p);
        if (in == 0)
            nmod_poly_mat_rand(pmat, state, d + 1);
        else
        {
            slong * rlen = FLINT_ARRAY_ALLOC(m, slong);
            for (slong i = 0; i < m; i++)
                rlen[i] = 1 + n_randint(state, d + 1);
            rlen[n_randint(state, m)] = 4 * d + 1;
            rlen[n_randint(state, m)] = 4 * d + 1;
            nmod_poly_mat_rand_row_degree(pmat, state, rlen);
            flint_free(rlen);
        }
        if (sk == 0)
            nmod_poly_mat_row_degree_zero(sh0, pmat, NULL);
        for (slong i = 0; i < m; i++)
        {
            if (sk == 1)
                sh0[i] = 0;
            else if (sk == 2)
                sh0[i] = n_randint(state, d + 1);
            else if (sk == 3)
                sh0[i] = n_randint(state, m * d + 1);
        }

        kr.ker = ker;
        kr.sh = sh;
        kr.sh0 = sh0;
        kr.pmat = pmat;
        _time_kernel(t, &kr);

        /* the degree of the transformation, from the weak Popov kernel basis */
        nullity = kr.nullity;
        nmod_poly_mat_window_init(W, ker + 0, 0, 0, nullity, m);
        e = nmod_poly_mat_popov_from_weak_popov(W, sh0, NULL, NULL, ROW_LOWER);
        nmod_poly_mat_window_clear(W);
        nmod_poly_mat_window_init(W, ker + 1, 0, 0, nullity, m);
        ok = nmod_poly_mat_is_kernel(W, sh0, pmat, POPOV, ROW_LOWER);
        nmod_poly_mat_window_clear(W);

        flint_printf("%s %s %wd %wd %wd | %.4g %.4g | %.3f | %wd %wd %s\n",
                     input_name[in], shift_name[sk], m, n, d, t[0], t[1], t[1] / t[0],
                     nullity, e, ok ? "ok" : "MISMATCH");
        fflush(stdout);

        nmod_poly_mat_clear(pmat);
        nmod_poly_mat_clear(ker + 0);
        nmod_poly_mat_clear(ker + 1);
        flint_free(sh0);
        flint_free(sh);
    }
    flint_rand_clear(state);
}

/*-------------------------*/
/*  main                   */
/*-------------------------*/

int main(int argc, char ** argv)
{
    flint_rand_t state;
    flint_rand_init(state);
    /* fixed seed: the same inputs at each run, e.g. to compare versions */
    flint_rand_set_seed(state, 1234, 5678);

    /* TODO rank */

    // bench functions
    const slong nfuns = 6;
    typedef void (*timefun) (time_args, flint_rand_t);
    const timefun funs[] = {
        time_nullspace,                       // 0
        time_kernel_via_approx,               // 1
        time_kernel_zls_approx,               // 2
        time_nullspace_unbalanced,            // 3
        time_kernel_via_approx_unbalanced,    // 4
        time_kernel_zls_approx_unbalanced,    // 5
    };

    // TODO
    //typedef void (*samplefun) (void*, ulong);
    //const samplefun sfuns[] = {
    //    sample_mul,                      // 0
    //    sample_mul_geometric,            // 1
    //};
    //#if MEASURE_SAMPLE
    //                        const samplefun sfun = sfuns[ifun];
    //                        double min, max;
    //                        prof_repeat(&min, &max, sfun, (void*) &targs);
    //                        flint_printf("%.2e", min/1000000);
    //#else
    //                        const timefun tfun = funs[ifun];
    //                        tfun(targs, state);
    //#endif

    const char * description[] = {
        "#0  --> FLINT's nullspace                            ",
        "#1  --> via approx                                   ",
        "#2  --> ZLS via approx                               ",
        "#3  --> FLINT's nullspace, unbalanced row degrees    ",
        "#4  --> via approx, unbalanced row degrees           ",
        "#5  --> ZLS via approx, unbalanced row degrees       ",
    };

    if (argc == 3 && !strcmp(argv[1], "popov"))
    {
        flint_rand_clear(state);
        profile_popov(atoi(argv[2]));
        return 0;
    }

    if (argc != 7)  // show usage
    {
        flint_printf("Usage: `%s [fun] [nbits] [rdim] [cdim] [deg] [shift] [rank]`\n", argv[0]);
        flint_printf("   or `%s popov [nbits]`: the shift-Popov form against the weak Popov form\n", argv[0]);
        flint_printf("   in nmod_poly_mat_kernel, on a few shapes, inputs and shifts\n");
        flint_printf("   No argument shows this help.\n");
        flint_printf("   All arguments are mandatory (except the unsupported rank).\n");
        flint_printf("   [rank] not supported yet.\n");
        flint_printf("   - fun: id number of the timed function (see list below, -1 times all)\n");
        flint_printf("   - nbits: number of bits in [2..64] for the modulus, chosen as nextprime(2**(nbits-1))\n");
        flint_printf("   - rdim, cdim: input matrix is rdim x cdim\n");
        flint_printf("   - deg: matrix is random of degree < deg\n");
        flint_printf("   - shift: type of shift (0 : row degree | 1 : (0,..,0))\n");
        flint_printf("   - rank: [unsupported] matrix is random of this rank\n");
        flint_printf("\nAvailable functions:\n");
        for (slong j = 0; j < nfuns; j++)
            flint_printf("   %s\n", description[j]);

        return 0;
    }

    if (argc == 7)  // fun + nbits + rdim + cdim + deg + shift given
    {
        const slong ifun  = atoi(argv[1]);
        const slong bits  = atoi(argv[2]);
        const slong rdim  = atoi(argv[3]);
        const slong cdim  = atoi(argv[4]);
        const slong deg   = atoi(argv[5]);
        const slong stype = atoi(argv[6]);
        const ulong n = n_nextprime(UWORD(1) << (bits-1), 0);
        if (ifun >= 0)
        {
            flint_printf("bits fun rdim cdim deg stype\n");
            flint_printf("%-5ld#%-3ld%-5ld%-5ld%-8ld%-2ld", bits, ifun, rdim, cdim, deg, stype);
            const timefun tfun = funs[ifun];
            /* rdim; cdim; deg; rank; stype; modn; */
            time_args targs = {rdim, cdim, deg, FLINT_MIN(rdim, cdim), stype, n};
            tfun(targs, state);
            flint_printf("\n");
        }
        else if (ifun == -1)
        {
            flint_printf("bits fun rdim cdim deg stype    flint   approx  zls-app  u_flint    u_app  u_zls-a   \n");
            flint_printf("%-5ld#%-3ld%-5ld%-5ld%-8ld%-2ld", bits, ifun, rdim, cdim, deg, stype);
            for (slong i = 0; i < nfuns; i++)
            {
                const timefun tfun = funs[i];
                time_args targs = {rdim, cdim, deg, FLINT_MIN(rdim, cdim), stype, n};
                tfun(targs, state);
                flint_printf(" ");
            }
            flint_printf("\n");
        }
    }

    flint_rand_clear(state);
    return 0;
}
