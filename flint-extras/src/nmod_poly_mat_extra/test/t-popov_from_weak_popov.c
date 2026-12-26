/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* nmod_poly_mat_popov_from_weak_popov on P = U Q, with Q a random
 * shift-Popov matrix (ROW_LOWER, k x m) and U a random unimodular matrix
 * which keeps the pivot profile: in the order of increasing shift-row degree
 * of Q, ties by increasing pivot index, U is lower triangular with constant
 * diagonal and deg U[i,l] + rdeg(Q_l) <= rdeg(Q_i), strictly if the pivot of
 * Q_l is right of that of Q_i. Every shift-weak Popov matrix with the pivot
 * profile of Q and the same row space is such a U Q. The output must be Q,
 * the transformation U^(-1), the returned value deg(U). The other
 * orientations by reversing rows and columns (ROW_UPPER) and transposition
 * (COL_UPPER, COL_LOWER); also with unordered rows, on a window, and the
 * cost bound of the underscore variant. */

#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>
#include <flint/nmod_poly_mat.h>

#include "nmod_poly_mat_utils.h"
#include "nmod_poly_mat_forms.h"

/* Q random shift-Popov k x m (ROW_LOWER) with random pivot index, P = U Q,
 * returns deg(U) */
static slong
_rand_weak_popov(nmod_poly_mat_t P, nmod_poly_mat_t Q, slong * shift,
                 slong dmax, slong eU, flint_rand_t state)
{
    const slong k = Q->r, m = Q->c;
    slong * cols = flint_malloc(m * sizeof(slong));
    slong * piv = flint_malloc(k * sizeof(slong));
    slong * pdeg = flint_malloc(k * sizeof(slong));
    slong * key = flint_malloc(k * sizeof(slong));
    slong * udeg = flint_malloc(k * sizeof(slong));
    slong degU = 0;
    nmod_poly_mat_t U;

    /* k distinct pivot columns, increasing */
    for (slong j = 0; j < m; j++)
        cols[j] = j;
    for (slong a = 0; a < k; a++)
    {
        const slong b = a + n_randint(state, m - a);
        FLINT_SWAP(slong, cols[a], cols[b]);
    }
    for (slong a = 0; a < k; a++)
        piv[a] = cols[a];
    for (slong a = 1; a < k; a++)
        for (slong b = a; b > 0 && piv[b - 1] > piv[b]; b--)
            FLINT_SWAP(slong, piv[b - 1], piv[b]);

    for (slong j = 0; j < m; j++)
    {
        const int kind = n_randint(state, 4);
        if (kind == 0)
            shift[j] = 0;
        else if (kind == 1)
            shift[j] = n_randint(state, dmax + 1);
        else if (kind == 2)
            shift[j] = (slong) n_randint(state, 5 * dmax + 1) - 2 * dmax;
        else
            shift[j] = j * (dmax + 1);
    }
    for (slong a = 0; a < k; a++)
        pdeg[a] = n_randint(state, 4) ? (slong) n_randint(state, dmax + 1) : 0;
    nmod_poly_mat_rand_popov(Q, state, piv, pdeg, shift, ROW_LOWER);

    for (slong a = 0; a < k; a++)
        key[a] = pdeg[a] + shift[piv[a]];
    nmod_poly_mat_init(U, k, k, Q->modulus);
    for (slong i = 0; i < k; i++)
        for (slong l = 0; l < k; l++)
        {
            nmod_poly_struct * u = nmod_poly_mat_entry(U, i, l);
            if (l == i)
                nmod_poly_set_coeff_ui(u, 0, 1 + n_randint(state, Q->modulus - 1));
            else if ((key[l] < key[i] || (key[l] == key[i] && piv[l] < piv[i]))
                     && n_randint(state, 3))
            {
                const slong dg = FLINT_MIN(eU, key[i] - key[l] - (piv[l] > piv[i]));
                if (dg >= 0)
                    nmod_poly_rand(u, state, dg + 1);
            }
        }
    nmod_poly_mat_mul(P, U, Q);
    nmod_poly_mat_row_degree(udeg, U, NULL);
    for (slong i = 0; i < k; i++)
        degU = FLINT_MAX(degU, udeg[i]);

    nmod_poly_mat_clear(U);
    flint_free(cols);
    flint_free(piv);
    flint_free(pdeg);
    flint_free(key);
    flint_free(udeg);
    return degU;
}

/* ROW_LOWER -> ROW_UPPER: rows and columns reversed, shift reversed */
static void
_mirror(nmod_poly_mat_t A, slong * shift)
{
    nmod_poly_mat_invert_rows(A, NULL);
    nmod_poly_mat_invert_columns(A, NULL);
    if (shift != NULL)
        for (slong j = 0; j < A->c / 2; j++)
            FLINT_SWAP(slong, shift[j], shift[A->c - 1 - j]);
}

TEST_FUNCTION_START(nmod_poly_mat_popov_from_weak_popov, state)
{
    for (slong iter = 0; iter < 400 * flint_test_multiplier(); iter++)
    {
        const ulong p = n_randtest_prime(state, 0);
        const slong m = 1 + n_randint(state, 9);
        const slong k = 1 + n_randint(state, m);
        const slong dmax = n_randint(state, 12);
        const slong eU = n_randint(state, 4) ? (slong) n_randint(state, 6) : 0;
        const int orient_kind = n_randint(state, 4);
        orientation_t orient = ROW_LOWER;
        nmod_poly_mat_t P, Q, P0, T, TP;
        slong * shift = flint_malloc(m * sizeof(slong));
        slong * piv = flint_malloc(m * sizeof(slong));
        slong degU, e;
        int ok = 1;

        nmod_poly_mat_init(P, k, m, p);
        nmod_poly_mat_init(Q, k, m, p);
        degU = _rand_weak_popov(P, Q, shift, dmax, eU, state);

        /* other orientations */
        if (orient_kind == 1 || orient_kind == 3)
        {
            slong * sh = flint_malloc(m * sizeof(slong));
            for (slong j = 0; j < m; j++)
                sh[j] = shift[j];
            _mirror(P, NULL);
            _mirror(Q, sh);
            for (slong j = 0; j < m; j++)
                shift[j] = sh[j];
            flint_free(sh);
            orient = ROW_UPPER;
        }
        if (orient_kind >= 2)
        {
            nmod_poly_mat_t Pt, Qt;
            nmod_poly_mat_init(Pt, m, k, p);
            nmod_poly_mat_init(Qt, m, k, p);
            nmod_poly_mat_transpose(Pt, P);
            nmod_poly_mat_transpose(Qt, Q);
            nmod_poly_mat_swap(P, Pt);
            nmod_poly_mat_swap(Q, Qt);
            nmod_poly_mat_clear(Pt);
            nmod_poly_mat_clear(Qt);
            orient = (orient == ROW_LOWER) ? COL_UPPER : COL_LOWER;
        }

        if (!nmod_poly_mat_is_popov(Q, shift, orient)
            || !nmod_poly_mat_is_weak_popov(P, shift, orient))
            TEST_FUNCTION_FAIL("generator: orient = %d, k = %wd, m = %wd\n", orient, k, m);

        /* with the transformation (rows or columns of T), on a copy of P */
        nmod_poly_mat_init_set(P0, P);
        if (orient == ROW_LOWER || orient == ROW_UPPER)
        {
            nmod_poly_mat_init(T, k, k, p);
            nmod_poly_mat_init(TP, k, m, p);
        }
        else
        {
            nmod_poly_mat_init(T, k, k, p);
            nmod_poly_mat_init(TP, m, k, p);
        }
        nmod_poly_mat_one(T);
        e = nmod_poly_mat_popov_from_weak_popov(P, shift, T, piv, orient);
        if (orient == ROW_LOWER || orient == ROW_UPPER)
            nmod_poly_mat_mul(TP, T, P0);
        else
            nmod_poly_mat_mul(TP, P0, T);
        if (!nmod_poly_mat_equal(P, Q) || !nmod_poly_mat_equal(TP, Q) || e != degU)
            ok = 0;
        {
            slong * pq = flint_malloc(k * sizeof(slong));
            nmod_poly_mat_pivot_index(pq, Q, shift, orient);
            for (slong i = 0; i < k; i++)
                if (piv[i] != pq[i])
                    ok = 0;
            flint_free(pq);
        }
        if (!ok)
            TEST_FUNCTION_FAIL("orient = %d, k = %wd, m = %wd, dmax = %wd, deg U = %wd, returned %wd, p = %wu\n",
                               orient, k, m, dmax, degU, e, p);

        /* row-wise: unordered rows, on a window, and the cost bound */
        if (orient == ROW_LOWER || orient == ROW_UPPER)
        {
            nmod_poly_mat_t B, W, B0;
            slong * perm = flint_malloc(k * sizeof(slong));
            slong * pv = flint_malloc(k * sizeof(slong));
            slong * pd = flint_malloc(k * sizeof(slong));
            const slong r0 = n_randint(state, 3);

            /* P0 with permuted rows, as rows r0 .. r0+k-1 of B */
            for (slong i = 0; i < k; i++)
                perm[i] = i;
            for (slong i = 0; i < k; i++)
            {
                const slong b = i + n_randint(state, k - i);
                FLINT_SWAP(slong, perm[i], perm[b]);
            }
            nmod_poly_mat_init(B, k + 3, m, p);
            nmod_poly_mat_randtest(B, state, 4);
            for (slong i = 0; i < k; i++)
                for (slong j = 0; j < m; j++)
                    nmod_poly_set(nmod_poly_mat_entry(B, r0 + i, j), nmod_poly_mat_entry(P0, perm[i], j));
            nmod_poly_mat_init_set(B0, B);
            nmod_poly_mat_window_init(W, B, r0, 0, r0 + k, m);
            nmod_poly_mat_one(T);
            nmod_poly_mat_popov_from_weak_popov(W, shift, T, NULL, orient);
            nmod_poly_mat_window_clear(W);
            nmod_poly_mat_window_init(W, B0, r0, 0, r0 + k, m);
            nmod_poly_mat_mul(TP, T, W);
            if (!nmod_poly_mat_equal(TP, Q))
                ok = 0;
            for (slong i = 0; i < k && ok; i++)
                for (slong j = 0; j < m; j++)
                    if (!nmod_poly_equal(nmod_poly_mat_entry(B, r0 + i, j), nmod_poly_mat_entry(Q, i, j)))
                        ok = 0;
            for (slong i = 0; i < k + 3 && ok; i++)
                if (i < r0 || i >= r0 + k)
                    for (slong j = 0; j < m; j++)
                        if (!nmod_poly_equal(nmod_poly_mat_entry(B, i, j), nmod_poly_mat_entry(B0, i, j)))
                            ok = 0;
            if (!ok)
                TEST_FUNCTION_FAIL("window or unordered: orient = %d, k = %wd, m = %wd\n", orient, k, m);
            nmod_poly_mat_window_clear(W);

            /* cost bound 0: only the constant transformation is applied */
            nmod_poly_mat_set(P, P0);
            nmod_poly_mat_pivot_profile(pv, pd, P, shift, orient);
            e = _nmod_poly_mat_popov_from_weak_popov(P, shift, NULL, pv, pd, 0, orient);
            if (degU == 0 ? (e != 0 || !nmod_poly_mat_equal(P, Q))
                          : (e != -1 || !nmod_poly_mat_equal(P, P0)))
                TEST_FUNCTION_FAIL("cost bound: orient = %d, k = %wd, m = %wd, deg U = %wd, returned %wd\n",
                                   orient, k, m, degU, e);

            nmod_poly_mat_clear(B);
            nmod_poly_mat_clear(B0);
            flint_free(perm);
            flint_free(pv);
            flint_free(pd);
        }

        nmod_poly_mat_clear(T);
        nmod_poly_mat_clear(TP);
        nmod_poly_mat_clear(P0);
        nmod_poly_mat_clear(P);
        nmod_poly_mat_clear(Q);
        flint_free(shift);
        flint_free(piv);
    }

    TEST_FUNCTION_END(state);
}
