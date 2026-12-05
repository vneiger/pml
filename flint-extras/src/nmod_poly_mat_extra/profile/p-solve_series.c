/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <stdlib.h>  // for atoi, strtoul
#include <string.h>  // for strchr

#include <flint/flint.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include <flint/profiler.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_linsolve.h"

/* times the power series solution X = B A^{-1} mod x^prec, for a random
 * dim x dim matrix A of degree < deg (with A(0) invertible) and a random
 * rdim x dim matrix B of degree < degB (default: deg), by the methods given
 * as letters:
 *  - G: nmod_poly_mat_solve_series (general interface)
 *  - B: nmod_poly_mat_solve_series_basecase
 *  - C: nmod_poly_mat_solve_series_divconquer (with the given base, 0 for
 *       the default; and the given precomp, -1 for the default)
 *  - D: nmod_poly_mat_solve_series_dixon, default order
 *  - H: nmod_poly_mat_solve_series_high_order_lifting
 * prints the times in seconds (best of 3 batches of at least 50 ms), and
 * checks that all methods give the same result */

#define TIME_SOLVE(call)                                        \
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
        flint_printf("  %c %.3e", letter, best);                \
    } while (0)

int main(int argc, char ** argv)
{
    if (argc < 7 || argc > 10)
    {
        flint_printf("Usage: `%s [nbits] [dim] [rdim] [deg] [prec] [methods] [degB] [base] [precomp]`\n", argv[0]);
        flint_printf("   - nbits: number of bits in [2..64] for the modulus, chosen as nextprime(2**(nbits-1));\n"
                     "     a value larger than 64 is taken as the modulus itself (e.g. the FFT prime 1108307720798209)\n");
        flint_printf("   - dim: A is dim x dim\n");
        flint_printf("   - rdim: B is rdim x dim\n");
        flint_printf("   - deg: A is random of degree < deg\n");
        flint_printf("   - prec: the solution is computed modulo x^prec\n");
        flint_printf("   - methods: letters among G (general interface), B (basecase), C (divide and conquer),\n"
                     "     D (Dixon, default order), H (high-order lifting)\n");
        flint_printf("   - degB: optional, B is random of degree < degB (default: deg)\n");
        flint_printf("   - base: optional, width of the leaves of the divide and conquer (default: 0, automatic)\n");
        flint_printf("   - precomp: optional, stored transforms in the divide and conquer (-1: automatic, default)\n");
        flint_printf("Prints the time (in seconds) of each method, in the order of the letters\n");
        return 0;
    }

    const ulong b = strtoul(argv[1], NULL, 10);
    const slong dim = atoi(argv[2]);
    const slong rdim = atoi(argv[3]);
    const slong deg = atoi(argv[4]);
    const slong prec = atoi(argv[5]);
    const char * methods = argv[6];
    const slong degB = (argc >= 8) ? atoi(argv[7]) : deg;
    const slong base = (argc >= 9) ? atoi(argv[8]) : 0;
    const int precomp = (argc >= 10) ? atoi(argv[9]) : -1;
    const ulong n = (b > 64) ? b : n_nextprime(UWORD(1) << (b-1), 0);

    flint_rand_t state;
    flint_rand_init(state);
    flint_rand_set_seed(state, 1234, 5678);

    nmod_poly_mat_t A, B, X, Y;
    nmod_poly_mat_init(A, dim, dim, n);
    nmod_poly_mat_init(B, rdim, dim, n);
    nmod_poly_mat_init(X, rdim, dim, n);
    nmod_poly_mat_init(Y, rdim, dim, n);
    nmod_mat_t A0;
    nmod_mat_init(A0, dim, dim, n);
    do
    {
        nmod_poly_mat_rand(A, state, deg);
        nmod_poly_mat_get_coeff_mat(A0, A, 0);
    } while (nmod_mat_rank(A0) < dim);
    nmod_poly_mat_rand(B, state, degB);

    flint_printf("modulus %wu (%wu bits), dim %wd, rdim %wd, deg %wd, prec %wd, degB %wd:",
                 n, FLINT_BIT_COUNT(n), dim, rdim, deg, prec, degB);

    int have_ref = 0, same = 1;
    for (const char * c = methods; *c; c++)
    {
        const char letter = *c;
        switch (letter)
        {
            case 'G': TIME_SOLVE(nmod_poly_mat_solve_series(X, A, B, prec)); break;
            case 'B': TIME_SOLVE(nmod_poly_mat_solve_series_basecase(X, A, B, prec)); break;
            case 'C': TIME_SOLVE(_nmod_poly_mat_solve_series_divconquer(X, A, B, prec, base, precomp)); break;
            case 'D': TIME_SOLVE(nmod_poly_mat_solve_series_dixon(X, A, B, 0, prec)); break;
            case 'H': TIME_SOLVE(nmod_poly_mat_solve_series_high_order_lifting(X, A, B, prec)); break;
            default: continue;
        }
        if (have_ref)
            same = same && nmod_poly_mat_equal(X, Y);
        else
        {
            nmod_poly_mat_swap(X, Y);
            have_ref = 1;
        }
    }
    flint_printf("%s\n", same ? "" : "  MISMATCH");

    nmod_mat_clear(A0);
    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(B);
    nmod_poly_mat_clear(X);
    nmod_poly_mat_clear(Y);
    flint_rand_clear(state);
    return 0;
}
