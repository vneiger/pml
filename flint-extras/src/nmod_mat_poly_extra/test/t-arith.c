/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/**
 * Tests the functions of nmod_mat_poly.h which are not covered by t-mem.c and
 * t-set_from_poly_mat.c: initialization functions, constant matrices, access
 * to coefficients, shift, permutation of rows, coefficient of a product,
 * evaluation.
 *
 * The matrices A and B are converted to nmod_poly_mat_t (see
 * t-set_from_mat_poly.c for this conversion), and each result is compared with
 * the one of the corresponding function of FLINT for nmod_poly_mat_t, or
 * with the definition. The outputs hold random data beforehand.
 */

#include <flint/test_helpers.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include <flint/perm.h>

#include "nmod_mat_poly.h"
#include "nmod_poly_mat_utils.h"   /* nmod_poly_mat_set_from_mat_poly */

/* one of the initialization functions, then random coefficients */
static void _arithtest_init_rand(nmod_mat_poly_t A, slong r, slong c, nmod_t mod,
                                 slong len, flint_rand_t state)
{
    switch (n_randint(state, 6))
    {
        case 0: nmod_mat_poly_init(A, r, c, mod.n); break;
        case 1: nmod_mat_poly_init_preinv(A, r, c, mod.n, mod.ninv); break;
        case 2: nmod_mat_poly_init2(A, r, c, mod.n, n_randint(state, 10)); break;
        case 3: nmod_mat_poly_init2_preinv(A, r, c, mod.n, mod.ninv, n_randint(state, 10)); break;
        case 4: nmod_mat_poly_init_mod(A, r, c, mod); break;
        default: nmod_mat_poly_init(A, r, c, 2); nmod_mat_poly_set_mod(A, mod);
    }

    if (n_randint(state, 2))
        nmod_mat_poly_rand(A, state, len);
    else
        nmod_mat_poly_randtest(A, state, len);
}

/* whether A is normalised and equal to P */
static int _arithtest_equal(const nmod_mat_poly_t A, const nmod_poly_mat_t P)
{
    nmod_mat_poly_t T;
    nmod_mat_poly_init(T, P->r, P->c, P->modulus);
    nmod_mat_poly_set_from_poly_mat(T, P);
    int res = (A->length == T->length) && nmod_mat_poly_equal(A, T);
    nmod_mat_poly_clear(T);
    return res;
}

TEST_FUNCTION_START(nmod_mat_poly_arith, state)
{
    for (slong iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        const slong m = n_randint(state, 6);
        const slong n = n_randint(state, 6);
        const slong k = n_randint(state, 6);
        const slong lenA = n_randint(state, 8);
        const slong lenB = n_randint(state, 8);
        nmod_t mod;
        nmod_init(&mod, n_randprime(state, 2 + n_randint(state, 63), 1));

        nmod_mat_poly_t A, B, C;
        nmod_poly_mat_t PA, PB, PC;
        nmod_mat_t M, R;
        const char * failed = NULL;

        _arithtest_init_rand(A, m, n, mod, lenA, state);
        _arithtest_init_rand(B, n, k, mod, lenB, state);
        _arithtest_init_rand(C, m, n, mod, n_randint(state, 12), state);
        if (A->length > lenA || A->mod.n != mod.n || A->mod.ninv != mod.ninv
                || A->mod.norm != mod.norm)
            failed = "init";

        nmod_poly_mat_init(PA, m, n, mod.n);
        nmod_poly_mat_init(PB, n, k, mod.n);
        nmod_poly_mat_init(PC, m, n, mod.n);
        nmod_poly_mat_set_from_mat_poly(PA, A);
        nmod_poly_mat_set_from_mat_poly(PB, B);

        /* is_constant, equal */
        if (nmod_mat_poly_is_constant(A) != (nmod_poly_mat_degree(PA) <= 0))
            failed = "is_constant";
        nmod_mat_poly_set(C, A);
        if (!_arithtest_equal(C, PA) || !nmod_mat_poly_equal(C, A))
            failed = "set, equal";
        if (A->length > 0)
        {
            /* change one entry of the copy */
            const slong d = n_randint(state, A->length), i = n_randint(state, m), j = n_randint(state, n);
            nmod_mat_poly_set_entry(C, d, i, j,
                                    nmod_add(nmod_mat_poly_get_entry(A, d, i, j), 1, mod));
            if (nmod_mat_poly_equal(C, A) || nmod_mat_poly_equal(A, C))
                failed = "set_entry, equal";
        }

        /* one: also without row or column, where it is zero */
        nmod_mat_poly_one(C);
        nmod_poly_mat_one(PC);
        if (!_arithtest_equal(C, PC) || !nmod_mat_poly_is_one(C)
                || (m == n && nmod_mat_poly_is_one(A) != nmod_poly_mat_is_one(PA)))
            failed = "one";

        /* coefficients, constant matrices */
        nmod_mat_init(M, m, n, mod.n);
        nmod_mat_init(R, m, n, mod.n);
        const slong d = n_randint(state, lenA + 3);
        nmod_mat_randtest(M, state);
        nmod_mat_poly_get_coeff(M, A, d);
        nmod_poly_mat_get_coeff_mat(R, PA, d);
        if (!nmod_mat_equal(M, R))
            failed = "get_coeff";

        nmod_mat_poly_t D;
        nmod_mat_poly_init_set_from_nmod_mat(D, M);
        nmod_mat_poly_rand(C, state, n_randint(state, 8));
        nmod_mat_poly_set_from_nmod_mat(C, M);
        nmod_poly_mat_set_nmod_mat(PC, M);
        if (!_arithtest_equal(C, PC) || !_arithtest_equal(D, PC))
            failed = "set_from_nmod_mat";
        nmod_mat_poly_clear(D);

        /* evaluation */
        const ulong pt = n_randint(state, 4) ? n_randint(state, mod.n) : 0;
        nmod_mat_randtest(M, state);
        nmod_mat_poly_evaluate_nmod(M, A, pt);
        nmod_poly_mat_evaluate_nmod(R, PA, pt);
        if (!nmod_mat_equal(M, R))
            failed = "evaluate_nmod";
        nmod_mat_clear(M);
        nmod_mat_clear(R);

        /* coefficient of a product, also beyond its degree */
        nmod_mat_init(M, m, k, mod.n);
        nmod_mat_init(R, m, k, mod.n);
        nmod_poly_mat_t PAB;
        nmod_poly_mat_init(PAB, m, k, mod.n);
        nmod_poly_mat_mul(PAB, PA, PB);
        for (slong e = 0; e < lenA + lenB + 2; e++)
        {
            nmod_mat_randtest(M, state);
            nmod_mat_poly_mul_coeff(M, A, B, e);
            nmod_poly_mat_get_coeff_mat(R, PAB, e);
            if (!nmod_mat_equal(M, R))
                failed = "mul_coeff";
        }
        nmod_poly_mat_clear(PAB);
        nmod_mat_clear(M);
        nmod_mat_clear(R);

        /* left shift, without and with aliasing */
        const slong s = n_randint(state, 10);
        nmod_poly_mat_shift_left(PC, PA, s);
        nmod_mat_poly_rand(C, state, n_randint(state, 20));
        nmod_mat_poly_shift_left(C, A, s);
        if (!_arithtest_equal(C, PC) || !_arithtest_equal(A, PA))
            failed = "shift_left";
        nmod_mat_poly_set(C, A);
        nmod_mat_poly_shift_left(C, C, s);
        if (!_arithtest_equal(C, PC))
            failed = "shift_left, aliasing";

        /* permutation of the rows: row i <- row act[i], same for store */
        slong * act = _perm_init(m);
        slong * store = _perm_init(m);
        slong * store0 = _perm_init(m);
        _perm_randtest(act, m, state);
        _perm_randtest(store0, m, state);
        _perm_set(store, store0, m);
        nmod_mat_poly_set(C, A);
        const int with_store = n_randint(state, 2);
        nmod_mat_poly_permute_rows(C, act, with_store ? store : NULL);
        for (slong i = 0; i < m; i++)
        {
            if (store[i] != store0[with_store ? act[i] : i])
                failed = "permute_rows, perm_store";
            for (slong j = 0; j < n; j++)
                nmod_poly_set(nmod_poly_mat_entry(PC, i, j), nmod_poly_mat_entry(PA, act[i], j));
        }
        if (!_arithtest_equal(C, PC))
            failed = "permute_rows";
        _perm_clear(act);
        _perm_clear(store);
        _perm_clear(store0);

        if (failed != NULL)
            TEST_FUNCTION_FAIL("%s: prime = %wu, m = %wd, n = %wd, k = %wd, lenA = %wd, lenB = %wd\n",
                               failed, mod.n, m, n, k, lenA, lenB);

        nmod_mat_poly_clear(A);
        nmod_mat_poly_clear(B);
        nmod_mat_poly_clear(C);
        nmod_poly_mat_clear(PA);
        nmod_poly_mat_clear(PB);
        nmod_poly_mat_clear(PC);
    }

    TEST_FUNCTION_END(state);
}
