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
    Profile of the congruence bases (congruence_basis.c).

    p-congruence_basis BITS M N D SHIFT MODULI [KMAX [INPUT]]

    F is M x N; SHIFT: 0 uniform, 1 (0, 1, 2, ...), 2 (0, D, 2D, ...) with D
    the sum of the degrees, 3 random in [0, D/M], 4 (0, ..., 0, D/M) one row
    far above; MODULI: 0 random monic of degree D each, 1 all equal (degree
    D), 2 divisibility chain (f_j = g_1 ... g_{N-j}, deg(g) = ceil(D/N)), 3
    x^D each, 4 the chain of 2 in reverse order (increasing degrees).
    KMAX: the Krylov method is run when the sum of the degrees is at most
    KMAX (default 1500). INPUT: 0 random F (default), 1 the second half of
    the rows of F is zero, 2 each row of F is a constant multiple of the
    first one.

    One line per call, times in seconds (best of the runs within 0.3 s):
    kry     Popov basis by linear algebra
    app     approximant basis of [F; diag], generic orders (tries: number of
            rows completed by a kernel basis of the residual)
    safe    same at the orders that always work
    dac     divide and conquer on the columns, leaves of one column and
            Krylov leaves
    dac2    same with leaves of at most two columns
    dac0    same as dac without the Krylov leaves
    ker     kernel basis of [F; diag]
    crt     (MODULI = 0) one column modulo the product of the moduli
    pop     nmod_poly_mat_congruence_basis with POPOV
    apx     (MODULI = 3) nmod_poly_mat_approximant_basis
*/

#include <stdlib.h>
#include <flint/flint.h>
#include <flint/profiler.h>
#include <flint/ulong_extras.h>
#include <flint/nmod.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>

#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_utils.h"
#include "nmod_poly_mat_approximant.h"
#include "nmod_poly_mat_relation_basis.h"
#include "nmod_poly_mat_extra/impl.h"

#define MINTIME 0.3

static double
_wall(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

#define BEST(t, CODE)                                   \
do {                                                    \
    double _tot = 0.0, _t0, _t1;                        \
    slong _k = 0;                                       \
    (t) = 1e100;                                        \
    while (_tot < MINTIME && _k < 20)                   \
    {                                                   \
        _t0 = _wall();                                  \
        CODE;                                           \
        _t1 = _wall() - _t0;                            \
        (t) = FLINT_MIN((t), _t1);                      \
        _tot += _t1;                                    \
        _k++;                                           \
    }                                                   \
} while (0)

int main(int argc, char ** argv)
{
    slong bits, m, n, d, stype, mtype, kmax, ftype, i, j, D, tries = 0;
    ulong p;
    nmod_poly_mat_t F, P;
    nmod_poly_struct * moduli;
    slong * shift, * s;
    double tk = -1.0, ta, ts, td, td2, td0, tker, tc = -1.0, tp, tx = -1.0;
    _nmod_poly_mat_relation_basis_dac_params_t prm;
    flint_rand_t state;

    if (argc < 7)
    {
        flint_printf("usage: %s BITS M N D SHIFT MODULI [KMAX]\n", argv[0]);
        return 1;
    }
    bits = atol(argv[1]);
    m = atol(argv[2]);
    n = atol(argv[3]);
    d = atol(argv[4]);
    stype = atol(argv[5]);
    mtype = atol(argv[6]);
    kmax = (argc > 7) ? atol(argv[7]) : 1500;
    ftype = (argc > 8) ? atol(argv[8]) : 0;

    flint_rand_init(state);
    p = n_randprime(state, bits, 1);
    _nmod_poly_mat_relation_basis_dac_params_init(prm);

    moduli = flint_malloc(n * sizeof(nmod_poly_struct));
    for (j = 0; j < n; j++)
        nmod_poly_init(moduli + j, p);

    if (mtype == 2 || mtype == 4)
    {
        nmod_poly_t g;
        slong dg = (d + n - 1) / n;
        nmod_poly_init(g, p);
        nmod_poly_one(moduli + n - 1);
        for (j = n - 1; j >= 0; j--)
        {
            nmod_poly_rand_monic(g, state, dg + 1);
            if (j < n - 1)
                nmod_poly_mul(moduli + j, moduli + j + 1, g);
            else
                nmod_poly_set(moduli + j, g);
        }
        nmod_poly_clear(g);
        if (mtype == 4)
            for (j = 0; 2 * j < n - 1; j++)
                nmod_poly_swap(moduli + j, moduli + n - 1 - j);
    }
    else
        for (j = 0; j < n; j++)
        {
            if (mtype == 1 && j > 0)
                nmod_poly_set(moduli + j, moduli);
            else if (mtype == 3)
                nmod_poly_set_coeff_ui(moduli + j, d, 1);
            else
                nmod_poly_rand_monic(moduli + j, state, d + 1);
        }

    D = 0;
    for (j = 0; j < n; j++)
        D += nmod_poly_degree(moduli + j);

    nmod_poly_mat_init(F, m, n, p);
    for (i = 0; i < m; i++)
        for (j = 0; j < n; j++)
            nmod_poly_rand(nmod_poly_mat_entry(F, i, j), state, nmod_poly_degree(moduli + j));

    if (ftype == 1)
        for (i = (m + 1) / 2; i < m; i++)
            for (j = 0; j < n; j++)
                nmod_poly_zero(nmod_poly_mat_entry(F, i, j));
    if (ftype == 2)
        for (i = 1; i < m; i++)
        {
            ulong c = n_randint(state, p);
            for (j = 0; j < n; j++)
                nmod_poly_scalar_mul_nmod(nmod_poly_mat_entry(F, i, j), nmod_poly_mat_entry(F, 0, j), c);
        }

    shift = flint_malloc(2 * m * sizeof(slong));
    s = shift + m;
    for (i = 0; i < m; i++)
    {
        if (stype == 1)
            shift[i] = i;
        else if (stype == 2)
            shift[i] = i * D;
        else if (stype == 3)
            shift[i] = n_randint(state, D / m + 1);
        else if (stype == 4)
            shift[i] = (i == m - 1) ? D / m : 0;
        else
            shift[i] = 0;
    }

    nmod_poly_mat_init(P, m, m, p);

    if (D <= kmax)
        BEST(tk, _nmod_poly_mat_congruence_basis_krylov(P, shift, F, moduli));

    BEST(ta, for (i = 0; i < m; i++) s[i] = shift[i];
             tries = _nmod_poly_mat_congruence_basis_approx(P, s, F, moduli, -1, prm));
    /* skipped when the basis at these orders is large */
    ts = -1.0;
    if ((double) (m + n) * (double) (m + n) * (double) (shift[m - 1] - shift[0] + 2 * D) < 3e7)
        BEST(ts, for (i = 0; i < m; i++) s[i] = shift[i];
                 _nmod_poly_mat_congruence_basis_approx(P, s, F, moduli, WORD_MAX / 4, prm));
    BEST(td, for (i = 0; i < m; i++) s[i] = shift[i];
             _nmod_poly_mat_congruence_basis_dac(P, s, F, moduli, 1, prm));
    BEST(td2, for (i = 0; i < m; i++) s[i] = shift[i];
              _nmod_poly_mat_congruence_basis_dac(P, s, F, moduli, 2, prm));
    prm->leaf_cutoff = 0.0;
    BEST(td0, for (i = 0; i < m; i++) s[i] = shift[i];
              _nmod_poly_mat_congruence_basis_dac(P, s, F, moduli, 1, prm));
    prm->leaf_cutoff = -1.0;
    BEST(tker, for (i = 0; i < m; i++) s[i] = shift[i];
               _nmod_poly_mat_congruence_basis_kernel(P, s, F, moduli));
    BEST(tp, nmod_poly_mat_congruence_basis(P, NULL, F, moduli, shift, POPOV));

    if (mtype == 0 && n > 1)
    {
        /* one column modulo the product (the moduli are coprime with high
         * probability; not checked) */
        nmod_poly_t f, c, e;
        nmod_poly_mat_t G;
        nmod_poly_init(f, p);
        nmod_poly_init(c, p);
        nmod_poly_init(e, p);
        nmod_poly_mat_init(G, m, 1, p);
        nmod_poly_one(f);
        for (j = 0; j < n; j++)
            nmod_poly_mul(f, f, moduli + j);
        for (j = 0; j < n; j++)
        {
            /* e = c (c^(-1) mod f_j), c = f / f_j */
            nmod_poly_div(c, f, moduli + j);
            nmod_poly_rem(e, c, moduli + j);
            if (!nmod_poly_invmod(e, e, moduli + j))
                flint_printf("~warning~ moduli not coprime\n");
            nmod_poly_mul(e, e, c);
            for (i = 0; i < m; i++)
            {
                nmod_poly_mulmod(c, e, nmod_poly_mat_entry(F, i, j), f);
                nmod_poly_add(nmod_poly_mat_entry(G, i, 0), nmod_poly_mat_entry(G, i, 0), c);
            }
        }
        BEST(tc, for (i = 0; i < m; i++) s[i] = shift[i];
                 _nmod_poly_mat_congruence_basis_approx(P, s, G, f, -1, prm));
        nmod_poly_mat_clear(G);
        nmod_poly_clear(f);
        nmod_poly_clear(c);
        nmod_poly_clear(e);
    }

    if (mtype == 3)
    {
        slong * orders = flint_malloc(n * sizeof(slong));
        for (j = 0; j < n; j++)
            orders[j] = d;
        BEST(tx, nmod_poly_mat_approximant_basis(P, NULL, F, orders, shift, ORD_WEAK_POPOV));
        flint_free(orders);
    }

    flint_printf("bits %wd m %wd n %wd d %wd D %wd shift %wd moduli %wd input %wd | kry %.5f app %.5f tries %wd safe %.5f dac %.5f dac2 %.5f dac0 %.5f ker %.5f crt %.5f pop %.5f apx %.5f\n",
                 bits, m, n, d, D, stype, mtype, ftype, tk, ta, tries, ts, td, td2, td0, tker, tc, tp, tx);

    nmod_poly_mat_clear(P);
    nmod_poly_mat_clear(F);
    for (j = 0; j < n; j++)
        nmod_poly_clear(moduli + j);
    flint_free(moduli);
    flint_free(shift);
    flint_rand_clear(state);
    return 0;
}
