/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <stdlib.h>
#include <string.h>

#include <flint/flint.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_relation_basis.h"
#include "timing_impl.h"

/* Notation as in nmod_poly_mat_relation_basis.h (congruence denominator
 * bases): F is m x n, moduli f_j = moduli[j], bounds dden (length m) and dnum
 * (length n), solution p, solution basis P; B2 is the Popov basis of the dual
 * method.
 *
 * Congruence denominator bases (simultaneous Hermite-Pade approximation):
 * direct, intersection (divide and conquer) and dual methods, and the general
 * function ("auto", ROW_LOWER), on random instances with F of size m x n and
 *   - "power" moduli: f_j = x^d for all j, or
 *   - "common" modulus: f_j = f_0 for all j, f_0 random monic of degree d, or
 *   - "distinct" moduli: f_j random monic of degree d,
 * and the bounds
 *   dden[i] = dden0 = ceil(n d / (n + m)) + 1         for all i,
 *   dnum[j] = dnum0 = d - floor((m dden0 - 1) / n)    for all j.
 * The number of linear conditions on the m dden0 coefficients of p is n (d -
 * dnum0), so that (for random F) the solution space has dimension m dden0 -
 * n (d - dnum0) = m dden0 - n floor((m dden0 - 1) / n), which is between 1
 * and n; and dnum0 is close to dden0 (balanced bounds), so that the solution
 * basis has few rows. The columns dden and dnum of the output are dden0 and
 * dnum0.
 *
 * For the dual method, the time is also split into: the 2 x 2 bases (not
 * for power moduli), the residual, the Popov basis B2, and the rest (partial
 * linearization, series solution, extraction); these are averages over all
 * the timed runs, and add up to about the total of the dual method (which is
 * the best time over a few batches of runs, see _time_variants).
 *
 * A method is skipped (printed as "-") when its time for the previous d
 * (same m and n), times 5, is more than LIMIT seconds (default 30). */

#define NMETHODS 6

/* auto: nmod_poly_mat_congruence_denom_basis (the method chosen by its
 * provisional rule); dualgen: the general algorithm of the dual method (power
 * moduli only); noexp: the dual method without the expansion of the rows of
 * small shift in the computation of B2 */
static const char * method_names[NMETHODS] = {"direct", "inter", "dual", "auto", "dualgen", "noexp"};

typedef struct
{
    nmod_poly_mat_struct * F;
    nmod_poly_struct * moduli;
    slong * dden;
    slong * dnum;
    nmod_poly_mat_struct * P;
    slong * rdeg;
    slong * pivind;
    int active[NMETHODS];  /* active[v] = method run as variant v */
    int nv;
    slong ell[NMETHODS];          /* output of the last run of each method */
    slong rd[NMETHODS][256];      /* its first degrees */
    slong split[4];               /* sum of the timings of the dual method */
    slong nsplit;                 /* number of runs of the dual method */
}
sp_ctx;

static slong
_run_method(int method, sp_ctx * ctx, slong * timings)
{
    if (method == 0)
        return nmod_poly_mat_congruence_denom_basis_direct(ctx->P, ctx->rdeg, ctx->pivind,
                                                           ctx->F, ctx->moduli, ctx->dden, ctx->dnum);
    else if (method == 1)
        return nmod_poly_mat_congruence_denom_basis_intersection(ctx->P, ctx->rdeg, ctx->pivind,
                                                                 ctx->F, ctx->moduli, ctx->dden, ctx->dnum);
    else if (method == 3)
        return nmod_poly_mat_congruence_denom_basis(ctx->P, ctx->rdeg, ctx->pivind,
                                                    ctx->F, ctx->moduli, ctx->dden, ctx->dnum, ROW_LOWER);
    else
        return _nmod_poly_mat_congruence_denom_basis_dual(ctx->P, ctx->rdeg, ctx->pivind,
                                                          ctx->F, ctx->moduli, ctx->dden, ctx->dnum,
                                                          (method == 4) ? 1 : (method == 5) ? 2 : 0,
                                                          timings);
}

static void
_run(int v, void * vctx)
{
    sp_ctx * ctx = (sp_ctx *) vctx;
    const int me = ctx->active[v];
    slong tt[4];

    ctx->ell[me] = _run_method(me, ctx, (me == 2) ? tt : NULL);
    for (slong k = 0; k < ctx->ell[me] && k < 256; k++)
        ctx->rd[me][k] = ctx->rdeg[k];
    if (me == 2)
    {
        for (int k = 0; k < 4; k++)
            ctx->split[k] += tt[k];
        ctx->nsplit++;
    }
}

/* one configuration; prev[method] is the time of the previous d (or a
 * negative value), updated */
/* kind: 0 power, 1 common, 2 distinct */
static int
_shown(int me, int kind, int with_general, int with_noexp)
{
    return (me < 4) || (me == 4 && kind == 0 && with_general) || (me == 5 && with_noexp);
}

static void
profile_one(slong m, slong n, slong d, int kind, ulong prime, double limit,
            int with_general, int with_noexp, double * prev, flint_rand_t state)
{
    sp_ctx ctx;
    nmod_poly_mat_t F, P;
    slong dden0, dnum0, dim;
    double tm[NMETHODS];
    double tv[TIMING_MAX_VARIANTS];
    int consistent = 1;

    dden0 = (n * d + n + m - 1) / (n + m) + 1;
    dnum0 = d - (m * dden0 - 1) / n;
    dim = m * dden0 - n * (d - dnum0);

    nmod_poly_mat_init(F, m, n, prime);
    nmod_poly_mat_init(P, n + m, m, prime);
    ctx.moduli = FLINT_ARRAY_ALLOC(n, nmod_poly_struct);
    ctx.dden = FLINT_ARRAY_ALLOC(m, slong);
    ctx.dnum = FLINT_ARRAY_ALLOC(n, slong);
    ctx.rdeg = FLINT_ARRAY_ALLOC(n + m, slong);
    ctx.pivind = FLINT_ARRAY_ALLOC(n + m, slong);
    for (slong j = 0; j < n; j++)
    {
        nmod_poly_init(ctx.moduli + j, prime);
        if (kind == 0)
            nmod_poly_set_coeff_ui(ctx.moduli + j, d, 1);
        else if (kind == 2 || j == 0)
        {
            /* uniformly random monic of degree d (nmod_poly_randtest_monic
             * sometimes returns sparse polynomials, even x^d) */
            nmod_poly_rand(ctx.moduli + j, state, d);
            nmod_poly_set_coeff_ui(ctx.moduli + j, d, 1);
        }
        else
            nmod_poly_set(ctx.moduli + j, ctx.moduli);
        ctx.dnum[j] = dnum0;
    }
    for (slong i = 0; i < m; i++)
        ctx.dden[i] = dden0;
    nmod_poly_mat_rand(F, state, d);
    ctx.F = F;
    ctx.P = P;

    /* methods to run */
    ctx.nv = 0;
    ctx.nsplit = 0;
    for (int k = 0; k < 4; k++)
        ctx.split[k] = 0;
    for (int me = 0; me < NMETHODS; me++)
    {
        tm[me] = -1;
        ctx.ell[me] = -1;
        if (!_shown(me, kind, with_general, with_noexp))
            continue;
        if (prev[me] >= 0 && 5 * prev[me] > 1000 * limit)
            continue;
        ctx.active[ctx.nv++] = me;
    }

    _time_variants(tv, ctx.nv, _run, &ctx);
    for (int v = 0; v < ctx.nv; v++)
        tm[ctx.active[v]] = tv[v];

    /* consistency of the outputs (number of rows and degrees) */
    for (int v = 1; v < ctx.nv; v++)
    {
        const int me = ctx.active[v], me0 = ctx.active[0];
        if (ctx.ell[me] != ctx.ell[me0])
            consistent = 0;
        for (slong k = 0; k < ctx.ell[me] && k < 256 && consistent; k++)
            if (ctx.rd[me][k] != ctx.rd[me0][k])
                consistent = 0;
    }

    flint_printf("%2wd %3wd %5wd %5wd %5wd %4wd %3wd |", m, n, d, dden0, dnum0, dim,
                 ctx.ell[ctx.active[0]]);
    for (int me = 0; me < NMETHODS; me++)
    {
        if (!_shown(me, kind, with_general, with_noexp))
            continue;
        if (tm[me] >= 0)
            flint_printf(" %9.2f", tm[me]);
        else
            flint_printf(" %9s", "-");
    }
    if (tm[2] >= 0)
        flint_printf(" | %8.2f %8.2f %8.2f %8.2f",
                     ctx.split[0] * 1e-3 / ctx.nsplit, ctx.split[1] * 1e-3 / ctx.nsplit,
                     ctx.split[2] * 1e-3 / ctx.nsplit, ctx.split[3] * 1e-3 / ctx.nsplit);
    flint_printf("%s\n", consistent ? "" : "  INCONSISTENT");
    fflush(stdout);

    /* a skipped method stays skipped for the next d */
    for (int me = 0; me < NMETHODS; me++)
        prev[me] = (tm[me] >= 0) ? tm[me] : 1e30;

    for (slong j = 0; j < n; j++)
        nmod_poly_clear(ctx.moduli + j);
    flint_free(ctx.moduli);
    flint_free(ctx.dden);
    flint_free(ctx.dnum);
    flint_free(ctx.rdeg);
    flint_free(ctx.pivind);
    nmod_poly_mat_clear(F);
    nmod_poly_mat_clear(P);
}

static void
print_header(int kind, int with_general, int with_noexp)
{
    flint_printf("#  m   n     d  dden  dnum  dim ell |");
    for (int me = 0; me < NMETHODS; me++)
    {
        if (!_shown(me, kind, with_general, with_noexp))
            continue;
        flint_printf(" %9s", method_names[me]);
    }
    flint_printf(" | %8s %8s %8s %8s\n", "bases", "resid", "popovB2", "solve");
    flint_printf("# (times in ms; the last four columns split the dual method)\n");
}

int main(int argc, char ** argv)
{
    flint_rand_t state;
    slong bits;
    int kind, with_general = 0, with_noexp = 0;
    double limit = 30;
    ulong prime;

    if (argc < 3 || (strcmp(argv[2], "power") && strcmp(argv[2], "common") && strcmp(argv[2], "distinct")))
    {
        flint_printf("usage: %s BITS power|common|distinct [LIMIT] [VARIANTS] [m [n [d]]]\n", argv[0]);
        flint_printf("       LIMIT: skip a method when its predicted time exceeds LIMIT seconds (default 30)\n");
        flint_printf("       VARIANTS: - (none), or a list containing gen (also time the dual method with its\n");
        flint_printf("       general algorithm, power moduli) and/or noexp (also time the dual method without\n");
        flint_printf("       the expansion of the rows of small shift), e.g. gen,noexp\n");
        flint_printf("       m n d: restrict the grid m in {1,2,4}, n in {4,16,64}, d in {64,256,1024} to the given m, n, d\n");
        return 1;
    }
    bits = atol(argv[1]);
    kind = !strcmp(argv[2], "power") ? 0 : !strcmp(argv[2], "common") ? 1 : 2;
    if (argc > 3)
        limit = atof(argv[3]);
    if (argc > 4)
    {
        with_general = (strstr(argv[4], "gen") != NULL);
        with_noexp = (strstr(argv[4], "noexp") != NULL);
    }

    flint_rand_init(state);
    prime = n_nextprime(UWORD(1) << (bits - 1), 1);
    flint_printf("# congruence denominator bases, %s moduli, %wd-bit prime %wu\n",
                 argv[2], bits, prime);
    print_header(kind, with_general, with_noexp);

    {
        const slong ms[3] = {1, 2, 4};
        const slong ns[3] = {4, 16, 64};
        const slong ds[3] = {64, 256, 1024};
        for (int a = 0; a < 3; a++)
        {
            const slong m = (argc > 5) ? atol(argv[5]) : ms[a];
            for (int b = 0; b < 3; b++)
            {
                const slong n = (argc > 6) ? atol(argv[6]) : ns[b];
                double prev[NMETHODS] = {-1, -1, -1, -1, -1, -1};
                for (int c = 0; c < 3; c++)
                {
                    const slong d = (argc > 7) ? atol(argv[7]) : ds[c];
                    profile_one(m, n, d, kind, prime, limit, with_general, with_noexp, prev, state);
                    if (argc > 7)
                        break;
                }
                if (argc > 6)
                    break;
            }
            if (argc > 5)
                break;
        }
    }

    flint_rand_clear(state);
    return 0;
}
