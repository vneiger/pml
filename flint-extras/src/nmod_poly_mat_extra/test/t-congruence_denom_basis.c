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
#include <flint/nmod_poly_mat.h>
#include <flint/test_helpers.h>

#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_relation_basis.h"
#include "nmod_poly_mat_extra/impl.h"  /* for the clamp */

/* Notation as in nmod_poly_mat_relation_basis.h (congruence denominator
 * bases): F is m x n, moduli f_j = moduli[j] of degree d_j, sigma = d_0 + ...
 * + d_{n-1}, bounds dden (length m) and dnum (length n), solution basis P
 * (ell x m); i indexes the rows of F, j its columns. */

#define NMETHODS 10

/* all methods on one instance, with their variants (the two intersection
 * steps; for the dual method, the flags of
 * _nmod_poly_mat_congruence_denom_basis_dual; the general function): each
 * output must be a solution basis, and all must have the same degrees and
 * pivot indices, since these do not depend on the basis. The outputs are
 * checked by _nmod_poly_mat_is_congruence_denom_basis with the dimension
 * count `count` (1: rank count, the reference; 2: congruence count; 0: no
 * check); with count = 1, the output of the direct method is also checked
 * with the congruence count: both counts must accept it, and reject it
 * without its last row. If ell0 is not NULL, the output of the direct method
 * is copied to ell0, P0 (initialized with n + m rows), rdeg0, pivind0. */
static int
_test_congruence_denom_basis_one(const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                                 const slong * dden, const slong * dnum, slong base_n, int count,
                                 slong * ell0, nmod_poly_mat_t P0, slong * rdeg0, slong * pivind0)
{
    const slong m = F->r, n = F->c;
    int res = 1;
    nmod_poly_mat_t P, Pw;
    slong * rdeg = FLINT_ARRAY_ALLOC(n + m + 1, slong);
    slong * pivind = FLINT_ARRAY_ALLOC(n + m + 1, slong);
    slong * rdegd = FLINT_ARRAY_ALLOC(n + m + 1, slong);
    slong * pivindd = FLINT_ARRAY_ALLOC(n + m + 1, slong);
    slong elld = 0;

    for (int method = 0; method < NMETHODS && res; method++)
    {
        slong ell;
        nmod_poly_mat_init(P, n + m, m, F->modulus);
        if (method == 0)
            ell = nmod_poly_mat_congruence_denom_basis_direct(P, rdeg, pivind, F, moduli, dden, dnum);
        else if (method <= 2)
            ell = _nmod_poly_mat_congruence_denom_basis_intersection(P, rdeg, pivind, F, moduli, dden, dnum, base_n, method == 2);
        else if (method == 3)
            ell = nmod_poly_mat_congruence_denom_basis_dual(P, rdeg, pivind, F, moduli, dden, dnum);
        else if (method <= 8)
            ell = _nmod_poly_mat_congruence_denom_basis_dual(P, rdeg, pivind, F, moduli, dden, dnum, method - 3, NULL);
        else
            ell = nmod_poly_mat_congruence_denom_basis(P, rdeg, pivind, F, moduli, dden, dnum, ROW_LOWER);

        if (ell < 0 || ell > n + m)
            res = 0;
        else if (count > 0)
        {
            nmod_poly_mat_window_init(Pw, P, 0, 0, ell, m);
            if (!_nmod_poly_mat_is_congruence_denom_basis(Pw, rdeg, pivind, F, moduli, dden, dnum, count))
                res = 0;
            if (method == 0 && count == 1
                && !_nmod_poly_mat_is_congruence_denom_basis(Pw, rdeg, pivind, F, moduli, dden, dnum, 2))
            {
                flint_printf("failed congruence count\n");
                res = 0;
            }
            nmod_poly_mat_window_clear(Pw);
        }

        /* the checker must reject the basis without its last row (with both
         * counts), with a wrong degree, with a wrong pivot index */
        if (method == 0 && res && ell > 0 && count > 0)
        {
            nmod_poly_mat_window_init(Pw, P, 0, 0, ell - 1, m);
            if (_nmod_poly_mat_is_congruence_denom_basis(Pw, rdeg, pivind, F, moduli, dden, dnum, count)
                || (count == 1 && _nmod_poly_mat_is_congruence_denom_basis(Pw, rdeg, pivind, F, moduli, dden, dnum, 2)))
                res = 0;
            nmod_poly_mat_window_clear(Pw);
            nmod_poly_mat_window_init(Pw, P, 0, 0, ell, m);
            rdeg[ell - 1] -= 1;
            if (_nmod_poly_mat_is_congruence_denom_basis(Pw, rdeg, NULL, F, moduli, dden, dnum, count))
                res = 0;
            rdeg[ell - 1] += 1;
            pivind[0] += 1;
            if (_nmod_poly_mat_is_congruence_denom_basis(Pw, NULL, pivind, F, moduli, dden, dnum, count))
                res = 0;
            pivind[0] -= 1;
            nmod_poly_mat_window_clear(Pw);
            if (!res)
                flint_printf("failed checker rejections\n");
        }

        if (method == 0)
        {
            elld = ell;
            for (slong k = 0; k < ell && res; k++)
            {
                rdegd[k] = rdeg[k];
                pivindd[k] = pivind[k];
            }
            if (ell0 != NULL && res)
            {
                *ell0 = ell;
                for (slong k = 0; k < ell; k++)
                {
                    rdeg0[k] = rdeg[k];
                    pivind0[k] = pivind[k];
                }
                nmod_poly_mat_set(P0, P);
            }
        }
        else if (res)
        {
            if (ell != elld)
                res = 0;
            for (slong k = 0; k < ell && res; k++)
                if (rdegd[k] != rdeg[k] || pivindd[k] != pivind[k])
                    res = 0;
        }
        if (!res)
            flint_printf("failed method %d (0: direct, 1: intersection, 2: intersection with the "
                         "step of the references, 3 to 8: dual with flags 0 to 5, 9: general)\n", method);
        nmod_poly_mat_clear(P);
    }

    flint_free(rdeg);
    flint_free(pivind);
    flint_free(rdegd);
    flint_free(pivindd);
    return res;
}

/* the clamp of the bounds, by _nmod_poly_mat_congruence_denom_basis_clamp:
 * with the bounds sorted in decreasing order (stable), the reduced bounds
 * dden - red are positive and nonincreasing, the reductions red are
 * nonnegative and nonincreasing, each reduced bound d'(k) is at most sigma +
 * 1 + max(g, d'(k+1)), with equality when red(k) > red(k+1) (a step at k);
 * and bounds at most sigma + 1 + g are not changed. Returns the number of
 * steps, -1 if a condition fails; red receives the reductions. */
static slong
_test_congruence_denom_basis_clamp_steps(slong * red, const nmod_poly_struct * moduli,
                                         const slong * dden, const slong * dnum, slong m, slong n)
{
    slong sigma = 0, g = 0, tau = 0, steps = 0;
    slong * cl = _nmod_poly_mat_congruence_denom_basis_clamp(moduli, dden, dnum, m, n);
    slong * idx = FLINT_ARRAY_ALLOC(m + 1, slong);

    for (slong j = 0; j < n; j++)
    {
        sigma += nmod_poly_degree(moduli + j);
        g = FLINT_MAX(g, dnum[j]);
    }
    for (slong i = 0; i < m; i++)
    {
        tau = FLINT_MAX(tau, dden[i]);
        red[i] = (cl == NULL) ? 0 : cl[m + i];
        if (red[i] < 0 || dden[i] - red[i] < 1 || (cl != NULL && cl[i] != dden[i] - red[i])
            || (dden[i] <= sigma + 1 + g && red[i] != 0))
            steps = -1;
    }
    if (tau <= sigma + 1 + g && cl != NULL)
        steps = -1;

    /* insertion sort, stable */
    for (slong i = 0; i < m; i++)
    {
        slong k = i;
        for ( ; k > 0 && dden[idx[k - 1]] < dden[i]; k--)
            idx[k] = idx[k - 1];
        idx[k] = i;
    }
    for (slong k = 0; k < m && steps >= 0; k++)
    {
        const slong a = dden[idx[k]] - red[idx[k]];
        const slong b = (k + 1 < m) ? dden[idx[k + 1]] - red[idx[k + 1]] : 0;
        const slong rb = (k + 1 < m) ? red[idx[k + 1]] : 0;
        if (a < b || red[idx[k]] < rb || a > sigma + 1 + FLINT_MAX(g, b))
            steps = -1;
        else if (red[idx[k]] > rb)
            steps = (a == sigma + 1 + FLINT_MAX(g, b)) ? steps + 1 : -1;
    }

    flint_free(cl);
    flint_free(idx);
    return steps;
}

/* random instance; kind of moduli:
 *   0: all equal to x^d;  1: x^(d_j);  2: all equal to one random modulus;
 *   3: random moduli of various degrees (possibly constant);
 *   4: each modulus is of one of the kinds 1 and 3;
 * planted: for m = 1 (if the random denominator is invertible modulo all
 * moduli), F is built from a random solution with small numerators, and the
 * bounds are set so that this solution fits;
 * bounds: 0 for random bounds up to dmax + 2; otherwise the bounds are then
 * changed for the clamp, with T = sigma + 1 + max(dnum) the threshold:
 *   1: one bound above T and above the others plus T - sigma, the others at
 *      most T: only the largest bound is reduced;
 *   2: from a bound at most T, each one larger than the previous one by more
 *      than T, in random order: one step for each bound except possibly the
 *      smallest;
 *   3: all bounds in T + 1, ..., 3 T: all are reduced;
 *   4: one bound around 2^40;
 *   5: one bound around 2^40 and one at most WORD_MAX / 4;
 *   6: all bounds in 2^40 ... WORD_MAX / 4, some equal;
 *   7: all bounds in WORD_MAX - 2^20 ... WORD_MAX, some equal (the checker
 *      is not used: its condition on the integers does not hold; the outputs
 *      must be those for the bounds minus WORD_MAX / 2, which are checked,
 *      with the degrees decreased by WORD_MAX / 2 for denominator pivots).
 * The outputs are checked with the rank count for bounds 0 to 3 (on the
 * original bounds), and with the congruence count for 4 to 6. */
static int
_test_congruence_denom_basis_random(flint_rand_t state, ulong prime, slong m, slong n,
                                    slong dmax, int kind, int planted, int bounds)
{
    int res = 1;
    slong sigma = 0, g = 0, T, steps;
    nmod_poly_mat_t F;
    nmod_poly_struct * moduli = FLINT_ARRAY_ALLOC(n + 1, nmod_poly_struct);
    slong * dden = FLINT_ARRAY_ALLOC(m + 1, slong);
    slong * dnum = FLINT_ARRAY_ALLOC(n + 1, slong);
    slong * red = FLINT_ARRAY_ALLOC(m + 1, slong);
    const slong base_n = n_randint(state, n + 2);

    nmod_poly_mat_init(F, m, n, prime);
    for (slong j = 0; j < n; j++)
    {
        slong d = (kind == 0 || kind == 2) ? dmax : n_randint(state, dmax + 1);
        nmod_poly_init(moduli + j, prime);
        if (kind <= 1 || (kind == 4 && n_randint(state, 2)))
            nmod_poly_set_coeff_ui(moduli + j, d, 1 + n_randint(state, prime - 1));
        else if (kind == 2 && j > 0)
            nmod_poly_set(moduli + j, moduli);
        else
        {
            nmod_poly_randtest(moduli + j, state, d + 1);
            nmod_poly_set_coeff_ui(moduli + j, d, 1 + n_randint(state, prime - 1));
        }
        for (slong i = 0; i < m; i++)
        {
            /* sometimes not reduced modulo the modulus, sometimes sparse */
            slong len = n_randint(state, 8) ? d : d + 1 + n_randint(state, 4);
            if (n_randint(state, 8))
                nmod_poly_randtest(nmod_poly_mat_entry(F, i, j), state, len);
        }
    }

    for (slong i = 0; i < m; i++)
        dden[i] = 1 + n_randint(state, dmax + 2);
    for (slong j = 0; j < n; j++)
    {
        const slong d = nmod_poly_degree(moduli + j);
        /* small bounds (few or no solutions), large ones, or anything */
        switch (n_randint(state, 3))
        {
        case 0:
            dnum[j] = n_randint(state, d + 1);
            break;
        case 1:
            dnum[j] = d - n_randint(state, FLINT_MIN(d, 2) + 1);
            break;
        default:
            dnum[j] = (d * (n - 1 + m)) / (n + m) + n_randint(state, 2);
            dnum[j] = FLINT_MIN(dnum[j], d);
        }
    }

    if (planted && m == 1 && n > 0 && dmax > 0)
    {
        nmod_poly_t den, inv, num;
        int ok = 1;
        nmod_poly_init(den, prime);
        nmod_poly_init(inv, prime);
        nmod_poly_init(num, prime);
        dden[0] = 1 + n_randint(state, dmax + 1);
        nmod_poly_randtest_not_zero(den, state, dden[0]);
        for (slong j = 0; j < n && ok; j++)
            if (nmod_poly_degree(moduli + j) > 0)
                ok = nmod_poly_invmod(inv, den, moduli + j);
        for (slong j = 0; j < n && ok; j++)
        {
            const slong d = nmod_poly_degree(moduli + j);
            if (d == 0)
                continue;
            dnum[j] = n_randint(state, d + 1);
            nmod_poly_randtest(num, state, dnum[j]);
            nmod_poly_invmod(inv, den, moduli + j);
            nmod_poly_mulmod(nmod_poly_mat_entry(F, 0, j), num, inv, moduli + j);
        }
        nmod_poly_clear(den);
        nmod_poly_clear(inv);
        nmod_poly_clear(num);
    }

    /* bounds for the clamp */
    for (slong j = 0; j < n; j++)
    {
        sigma += nmod_poly_degree(moduli + j);
        g = FLINT_MAX(g, dnum[j]);
    }
    T = sigma + 1 + g;
    if (bounds == 1)
    {
        const slong i0 = n_randint(state, m);
        slong other = 0;
        for (slong i = 0; i < m; i++)
        {
            if (i != i0)
            {
                dden[i] = 1 + n_randint(state, T);
                other = FLINT_MAX(other, dden[i]);
            }
        }
        dden[i0] = sigma + 2 + FLINT_MAX(g, other) + n_randint(state, 20);
    }
    else if (bounds == 2)
    {
        slong prev = 1 + n_randint(state, T);
        const slong start = n_randint(state, m);
        for (slong k = 0; k < m; k++)
        {
            dden[(start + k) % m] = prev;
            prev += T + 1 + n_randint(state, T);
        }
    }
    else if (bounds == 3)
    {
        for (slong i = 0; i < m; i++)
            dden[i] = T + 1 + n_randint(state, 2 * T);
    }
    else if (bounds == 4 || bounds == 5)
    {
        const slong i0 = n_randint(state, m);
        dden[i0] = (WORD(1) << 40) + n_randint(state, WORD(1) << 20);
        if (bounds == 5)
            dden[(i0 + 1) % m] = WORD_MAX / 4 - n_randint(state, 2);
    }
    else if (bounds >= 6)
    {
        for (slong i = 0; i < m; i++)
        {
            if (i > 0 && n_randint(state, 3) == 0)
                dden[i] = dden[i - 1];
            else if (bounds == 6)
                dden[i] = (WORD(1) << 40) + n_randint(state, WORD_MAX / 4 - (WORD(1) << 40));
            else
                dden[i] = WORD_MAX - n_randint(state, WORD(1) << 20);
        }
    }

    /* the steps of the clamp */
    steps = _test_congruence_denom_basis_clamp_steps(red, moduli, dden, dnum, m, n);
    if (steps < 0
        || (bounds == 0 && T >= dmax + 2 && steps != 0)
        || (bounds == 1 && steps != 1)
        || (bounds == 2 && steps < m - 1)
        || (bounds == 3 && steps < 1))
    {
        flint_printf("failed clamp, bounds %d, steps %wd\n", bounds, steps);
        res = 0;
    }
    for (slong i = 0; i < m && res; i++)
        if ((bounds == 1 && (red[i] > 0) != (dden[i] > T))
            || (bounds == 3 && red[i] == 0))
        {
            flint_printf("failed clamp, bounds %d, bound %wd\n", bounds, i);
            res = 0;
        }

    if (res && bounds <= 6)
        res = _test_congruence_denom_basis_one(F, moduli, dden, dnum, base_n, (bounds <= 3) ? 1 : 2,
                                               NULL, NULL, NULL, NULL);
    else if (res)
    {
        /* the bounds minus WORD_MAX / 2 give the same reduced bounds */
        const slong c = WORD_MAX / 2;
        slong ell0 = 0, ell1 = 0;
        nmod_poly_mat_t P0, P1;
        slong * rdeg0 = FLINT_ARRAY_ALLOC(n + m, slong);
        slong * pivind0 = FLINT_ARRAY_ALLOC(n + m, slong);
        slong * rdeg1 = FLINT_ARRAY_ALLOC(n + m, slong);
        slong * pivind1 = FLINT_ARRAY_ALLOC(n + m, slong);
        slong * dden1 = FLINT_ARRAY_ALLOC(m, slong);

        nmod_poly_mat_init(P0, n + m, m, prime);
        nmod_poly_mat_init(P1, n + m, m, prime);
        for (slong i = 0; i < m; i++)
            dden1[i] = dden[i] - c;
        res = _test_congruence_denom_basis_one(F, moduli, dden1, dnum, base_n, 2, &ell1, P1, rdeg1, pivind1)
              && _test_congruence_denom_basis_one(F, moduli, dden, dnum, base_n, 0, &ell0, P0, rdeg0, pivind0)
              && ell0 == ell1;
        for (slong k = 0; k < ell0 && res; k++)
        {
            res = (pivind0[k] == pivind1[k])
                  && (rdeg0[k] == ((pivind1[k] < n) ? rdeg1[k] : rdeg1[k] - c));
            for (slong i = 0; i < m && res; i++)
                res = nmod_poly_equal(nmod_poly_mat_entry(P0, k, i), nmod_poly_mat_entry(P1, k, i));
        }
        if (!res)
            flint_printf("failed bounds near WORD_MAX\n");

        nmod_poly_mat_clear(P0);
        nmod_poly_mat_clear(P1);
        flint_free(rdeg0);
        flint_free(pivind0);
        flint_free(rdeg1);
        flint_free(pivind1);
        flint_free(dden1);
    }

    nmod_poly_mat_clear(F);
    for (slong j = 0; j < n; j++)
        nmod_poly_clear(moduli + j);
    flint_free(moduli);
    flint_free(dden);
    flint_free(dnum);
    flint_free(red);
    return res;
}

/* the general function with COL_UPPER, on a random instance with F of size
 * n x m (one modulus per row): the output is the transpose of the ROW_LOWER
 * output for F^T, with the same ell, rdeg and pivind; [Q; P] is COL_UPPER
 * ordered weak Popov for -(dnum | dden), with column degree rdeg and pivot
 * index pivind, where Q is the transpose of the numerators of P^T for F^T */
static int
_test_congruence_denom_basis_col_upper(flint_rand_t state, ulong prime, slong m, slong n, slong dmax)
{
    int res = 1;
    slong ellc, ellr;
    nmod_poly_mat_t F, Ft, Pc, Pr, Pcw, Prw, PcT, Qr, M;
    nmod_poly_struct * moduli = FLINT_ARRAY_ALLOC(n + 1, nmod_poly_struct);
    slong * dden = FLINT_ARRAY_ALLOC(m + 1, slong);
    slong * dnum = FLINT_ARRAY_ALLOC(n + 1, slong);
    slong * shift = FLINT_ARRAY_ALLOC(n + m, slong);
    slong * rdc = FLINT_ARRAY_ALLOC(n + m, slong);
    slong * pvc = FLINT_ARRAY_ALLOC(n + m, slong);
    slong * rdr = FLINT_ARRAY_ALLOC(n + m, slong);
    slong * pvr = FLINT_ARRAY_ALLOC(n + m, slong);
    slong * buf = FLINT_ARRAY_ALLOC(n + m, slong);
    const int power = n_randint(state, 2);

    nmod_poly_mat_init(F, n, m, prime);
    nmod_poly_mat_init(Ft, m, n, prime);
    for (slong j = 0; j < n; j++)
    {
        const slong d = n_randint(state, dmax + 1);
        nmod_poly_init(moduli + j, prime);
        if (power)
            nmod_poly_set_coeff_ui(moduli + j, d, 1 + n_randint(state, prime - 1));
        else
        {
            nmod_poly_randtest(moduli + j, state, d + 1);
            nmod_poly_set_coeff_ui(moduli + j, d, 1 + n_randint(state, prime - 1));
        }
        dnum[j] = n_randint(state, d + 1);
        for (slong i = 0; i < m; i++)
            nmod_poly_randtest(nmod_poly_mat_entry(F, j, i), state, d + 1);
    }
    for (slong i = 0; i < m; i++)
        dden[i] = 1 + n_randint(state, dmax + 2);
    for (slong j = 0; j < n; j++)
        shift[j] = -dnum[j];
    for (slong i = 0; i < m; i++)
        shift[n + i] = -dden[i];

    nmod_poly_mat_init(Pc, m, n + m, prime);
    nmod_poly_mat_init(Pr, n + m, m, prime);
    nmod_poly_mat_transpose(Ft, F);
    ellc = nmod_poly_mat_congruence_denom_basis(Pc, rdc, pvc, F, moduli, dden, dnum, COL_UPPER);
    ellr = nmod_poly_mat_congruence_denom_basis(Pr, rdr, pvr, Ft, moduli, dden, dnum, ROW_LOWER);

    if (ellc != ellr)
        res = 0;
    for (slong k = 0; k < ellc && res; k++)
    {
        res = (rdc[k] == rdr[k] && pvc[k] == pvr[k]);
        for (slong i = 0; i < m && res; i++)
            res = nmod_poly_equal(nmod_poly_mat_entry(Pc, i, k), nmod_poly_mat_entry(Pr, k, i));
    }

    if (res)
    {
        nmod_poly_mat_window_init(Prw, Pr, 0, 0, ellr, m);
        res = nmod_poly_mat_is_congruence_denom_basis(Prw, rdr, pvr, Ft, moduli, dden, dnum);
        nmod_poly_mat_window_clear(Prw);
    }

    if (res && ellc > 0)
    {
        nmod_poly_mat_window_init(Pcw, Pc, 0, 0, m, ellc);
        nmod_poly_mat_init(PcT, ellc, m, prime);
        nmod_poly_mat_init(Qr, ellc, n, prime);
        nmod_poly_mat_init(M, n + m, ellc, prime);
        nmod_poly_mat_transpose(PcT, Pcw);
        nmod_poly_mat_congruence_numerators(Qr, PcT, Ft, moduli);
        for (slong k = 0; k < ellc; k++)
        {
            for (slong j = 0; j < n; j++)
                nmod_poly_set(nmod_poly_mat_entry(M, j, k), nmod_poly_mat_entry(Qr, k, j));
            for (slong i = 0; i < m; i++)
                nmod_poly_set(nmod_poly_mat_entry(M, n + i, k), nmod_poly_mat_entry(Pc, i, k));
        }
        res = nmod_poly_mat_is_ordered_weak_popov(M, shift, COL_UPPER);
        nmod_poly_mat_pivot_index(buf, M, shift, COL_UPPER);
        for (slong k = 0; k < ellc && res; k++)
            res = (buf[k] == pvc[k]);
        nmod_poly_mat_column_degree(buf, M, shift);
        for (slong k = 0; k < ellc && res; k++)
            res = (buf[k] == rdc[k]);
        nmod_poly_mat_window_clear(Pcw);
        nmod_poly_mat_clear(PcT);
        nmod_poly_mat_clear(Qr);
        nmod_poly_mat_clear(M);
    }

    nmod_poly_mat_clear(F);
    nmod_poly_mat_clear(Ft);
    nmod_poly_mat_clear(Pc);
    nmod_poly_mat_clear(Pr);
    for (slong j = 0; j < n; j++)
        nmod_poly_clear(moduli + j);
    flint_free(moduli);
    flint_free(dden);
    flint_free(dnum);
    flint_free(shift);
    flint_free(rdc);
    flint_free(pvc);
    flint_free(rdr);
    flint_free(pvr);
    flint_free(buf);
    return res;
}

/* [RS21, Examples 1.2 and 1.6], over GF(2): moduli x^5 - 1, bounds dden =
 * (5, 3) and dnum = (2, 3, 4, 4); two solutions of degree -1, which generate
 * all solutions. With numerators first and ROW_LOWER pivots, the solution
 * basis has pivot indices 3 and 5, and its first row is (x^3 + x, x). The
 * last method is the general function with COL_UPPER, on F^T (output
 * transposed). */
static int
_test_congruence_denom_basis_rs21(void)
{
    const char * str[2][4] = {{"5 2  1 0 1 0 1", "5 2  0 1 0 0 1", "5 2  0 0 1 0 1", "5 2  1 1 1 0 1"},
                              {"5 2  1 1 0 0 1", "5 2  1 0 0 1 1", "5 2  1 1 1 0 1", "5 2  1 0 1 1 1"}};
    const slong dden[2] = {5, 3}, dnum[4] = {2, 3, 4, 4};
    int res = 1;
    nmod_poly_mat_t F, Ft, P;
    nmod_poly_struct moduli[4];
    slong rdeg[6], pivind[6];

    nmod_poly_mat_init(F, 2, 4, 2);
    nmod_poly_mat_init(Ft, 4, 2, 2);
    for (slong j = 0; j < 4; j++)
    {
        nmod_poly_init(moduli + j, 2);
        nmod_poly_set_coeff_ui(moduli + j, 5, 1);
        nmod_poly_set_coeff_ui(moduli + j, 0, 1);
        for (slong i = 0; i < 2; i++)
            nmod_poly_set_str(nmod_poly_mat_entry(F, i, j), str[i][j]);
    }
    nmod_poly_mat_transpose(Ft, F);
    for (int method = 0; method < 6 && res; method++)
    {
        slong ell;
        nmod_poly_mat_init(P, 6, 2, 2);
        if (method == 0)
            ell = nmod_poly_mat_congruence_denom_basis_direct(P, rdeg, pivind, F, moduli, dden, dnum);
        else if (method <= 2)
            ell = _nmod_poly_mat_congruence_denom_basis_intersection(P, rdeg, pivind, F, moduli, dden, dnum, 1, method == 2);
        else if (method == 3)
            ell = _nmod_poly_mat_congruence_denom_basis_dual(P, rdeg, pivind, F, moduli, dden, dnum, 4, NULL);
        else if (method == 4)
            ell = nmod_poly_mat_congruence_denom_basis(P, rdeg, pivind, F, moduli, dden, dnum, ROW_LOWER);
        else
        {
            nmod_poly_mat_t Pc;
            nmod_poly_mat_init(Pc, 2, 6, 2);
            ell = nmod_poly_mat_congruence_denom_basis(Pc, rdeg, pivind, Ft, moduli, dden, dnum, COL_UPPER);
            nmod_poly_mat_transpose(P, Pc);
            nmod_poly_mat_clear(Pc);
        }
        res = (ell == 2 && rdeg[0] == -1 && rdeg[1] == -1 && pivind[0] == 3 && pivind[1] == 5
               && nmod_poly_degree(nmod_poly_mat_entry(P, 0, 0)) == 3
               && nmod_poly_degree(nmod_poly_mat_entry(P, 0, 1)) == 1
               && nmod_poly_degree(nmod_poly_mat_entry(P, 1, 0)) == 4
               && nmod_poly_degree(nmod_poly_mat_entry(P, 1, 1)) == 2);
        nmod_poly_mat_clear(P);
    }
    nmod_poly_mat_clear(F);
    nmod_poly_mat_clear(Ft);
    for (slong j = 0; j < 4; j++)
        nmod_poly_clear(moduli + j);
    return res;
}

/* no row in F (no solution basis element), NULL output arrays, huge bounds */
static int
_test_congruence_denom_basis_degenerate(flint_rand_t state)
{
    int res = 1;
    const ulong prime = n_randprime(state, 20, 1);
    const slong n = 3;
    const slong dden[2] = {3, 4}, dnum[3] = {2, 0, 3};
    const slong ddenh[2] = {WORD_MAX / 2, WORD_MAX / 3};
    const int nm = 4;  /* direct, intersection, dual, general */
    nmod_poly_mat_t F, P, Pw;
    nmod_poly_struct moduli[3];

    for (slong j = 0; j < n; j++)
    {
        nmod_poly_init(moduli + j, prime);
        nmod_poly_randtest_monic(moduli + j, state, 4);
    }

    nmod_poly_mat_init(F, 0, n, prime);
    nmod_poly_mat_init(P, n, 0, prime);
    if (nmod_poly_mat_congruence_denom_basis_direct(P, NULL, NULL, F, moduli, dden, dnum) != 0
        || nmod_poly_mat_congruence_denom_basis_intersection(P, NULL, NULL, F, moduli, dden, dnum) != 0
        || nmod_poly_mat_congruence_denom_basis_dual(P, NULL, NULL, F, moduli, dden, dnum) != 0
        || nmod_poly_mat_congruence_denom_basis(P, NULL, NULL, F, moduli, dden, dnum, ROW_LOWER) != 0)
        res = 0;
    nmod_poly_mat_clear(F);
    nmod_poly_mat_clear(P);
    nmod_poly_mat_init(F, n, 0, prime);
    nmod_poly_mat_init(P, 0, n, prime);
    if (nmod_poly_mat_congruence_denom_basis(P, NULL, NULL, F, moduli, dden, dnum, COL_UPPER) != 0)
        res = 0;
    nmod_poly_mat_clear(F);
    nmod_poly_mat_clear(P);

    /* small bounds, then huge ones */
    nmod_poly_mat_init(F, 2, n, prime);
    nmod_poly_mat_randtest(F, state, 3);
    for (int method = 0; method < 2 * nm && res; method++)
    {
        slong ell;
        const slong * dd = (method < nm) ? dden : ddenh;
        nmod_poly_mat_init(P, n + 2, 2, prime);
        if (method % nm == 0)
            ell = nmod_poly_mat_congruence_denom_basis_direct(P, NULL, NULL, F, moduli, dd, dnum);
        else if (method % nm == 1)
            ell = nmod_poly_mat_congruence_denom_basis_intersection(P, NULL, NULL, F, moduli, dd, dnum);
        else if (method % nm == 2)
            ell = nmod_poly_mat_congruence_denom_basis_dual(P, NULL, NULL, F, moduli, dd, dnum);
        else
            ell = nmod_poly_mat_congruence_denom_basis(P, NULL, NULL, F, moduli, dd, dnum, ROW_LOWER);
        nmod_poly_mat_window_init(Pw, P, 0, 0, ell, 2);
        res = _nmod_poly_mat_is_congruence_denom_basis(Pw, NULL, NULL, F, moduli, dd, dnum, (method < nm) ? 1 : 2);
        nmod_poly_mat_window_clear(Pw);
        nmod_poly_mat_clear(P);
    }
    nmod_poly_mat_clear(F);
    for (slong j = 0; j < n; j++)
        nmod_poly_clear(moduli + j);
    return res;
}

TEST_FUNCTION_START(nmod_poly_mat_congruence_denom_basis, state)
{
    if (!_test_congruence_denom_basis_rs21())
        TEST_FUNCTION_FAIL("example of [RS21]\n");
    if (!_test_congruence_denom_basis_degenerate(state))
        TEST_FUNCTION_FAIL("degenerate cases\n");

    for (slong iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        const ulong nbits = 2 + n_randint(state, 63);
        const ulong prime = n_randprime(state, nbits, 1);
        const slong m = 1 + n_randint(state, 4);
        const slong n = n_randint(state, (iter % 20 == 0) ? 30 : 10);
        const slong dmax = n_randint(state, (iter % 10 == 0) ? 40 : 12);
        const int kind = n_randint(state, 5);
        const int planted = n_randint(state, 2);

        if (!_test_congruence_denom_basis_random(state, prime, m, n, dmax, kind, planted, 0))
            TEST_FUNCTION_FAIL("prime = %wu, m = %wd, n = %wd, dmax = %wd, kind = %d, planted = %d\n",
                               prime, m, n, dmax, kind, planted);
    }

    /* larger n: n > m, partial linearization in the dual method and many
     * trivial columns in its basis when m d < n, deeper recursions */
    for (slong iter = 0; iter < 10 * flint_test_multiplier(); iter++)
    {
        const ulong nbits = 2 + n_randint(state, 63);
        const ulong prime = n_randprime(state, nbits, 1);
        const slong m = 1 + n_randint(state, 3);
        const slong n = 10 + n_randint(state, 30);
        const slong dmax = 1 + n_randint(state, (iter % 2 == 0) ? 40 : 6);
        const int kind = n_randint(state, 5);
        const int planted = n_randint(state, 2);

        if (!_test_congruence_denom_basis_random(state, prime, m, n, dmax, kind, planted, 0))
            TEST_FUNCTION_FAIL("(larger n) prime = %wu, m = %wd, n = %wd, dmax = %wd, kind = %d, planted = %d\n",
                               prime, m, n, dmax, kind, planted);
    }

    /* the clamp of the bounds: bounds above the threshold, huge bounds */
    for (slong iter = 0; iter < 70 * flint_test_multiplier(); iter++)
    {
        const ulong nbits = 2 + n_randint(state, 63);
        const ulong prime = n_randprime(state, nbits, 1);
        const slong m = 1 + n_randint(state, 4);
        const slong n = n_randint(state, 7);
        const slong dmax = n_randint(state, 9);
        const int kind = n_randint(state, 5);
        const int planted = n_randint(state, 2);
        const int bounds = 1 + iter % 7;

        if (!_test_congruence_denom_basis_random(state, prime, m, n, dmax, kind, planted, bounds))
            TEST_FUNCTION_FAIL("(clamp) prime = %wu, m = %wd, n = %wd, dmax = %wd, kind = %d, planted = %d, bounds = %d\n",
                               prime, m, n, dmax, kind, planted, bounds);
    }

    /* the general function with COL_UPPER */
    for (slong iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        const ulong nbits = 2 + n_randint(state, 63);
        const ulong prime = n_randprime(state, nbits, 1);
        const slong m = 1 + n_randint(state, 4);
        const slong n = n_randint(state, 10);
        const slong dmax = n_randint(state, 12);

        if (!_test_congruence_denom_basis_col_upper(state, prime, m, n, dmax))
            TEST_FUNCTION_FAIL("(COL_UPPER) prime = %wu, m = %wd, n = %wd, dmax = %wd\n",
                               prime, m, n, dmax);
    }

    TEST_FUNCTION_END(state);
}
