/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>
#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_relation_basis.h"
#include "nmod_poly_mat_extra/impl.h"
#include "window_test_utils.h"

/* dimension of the span of the x^e F[i,:] mod moduli, e >= 0: the degree of
 * the determinant of any basis of the module of relations */
static slong
_cb_quotient_dimension(const nmod_poly_mat_t F, const nmod_poly_struct * moduli)
{
    const slong m = F->r, n = F->c;
    slong i, j, e, k, D, off, r;
    nmod_mat_t K;
    nmod_poly_t t;

    D = 0;
    for (j = 0; j < n; j++)
        D += FLINT_MAX(nmod_poly_degree(moduli + j), 0);
    if (D == 0 || m == 0)
        return 0;

    nmod_mat_init(K, m * D, D, F->modulus);
    nmod_poly_init(t, F->modulus);
    for (i = 0; i < m; i++)
    {
        off = 0;
        for (j = 0; j < n; j++)
        {
            slong d = nmod_poly_degree(moduli + j);
            if (d <= 0)
                continue;
            nmod_poly_rem(t, nmod_poly_mat_entry(F, i, j), moduli + j);
            for (e = 0; e < D; e++)
            {
                for (k = 0; k < d; k++)
                    nmod_mat_entry(K, i * D + e, off + k) = nmod_poly_get_coeff_ui(t, k);
                nmod_poly_shift_left(t, t, 1);
                nmod_poly_rem(t, t, moduli + j);
            }
            off += d;
        }
    }
    r = nmod_mat_rank(K);
    nmod_poly_clear(t);
    nmod_mat_clear(K);
    return r;
}

static int
_cb_is_relation(const nmod_poly_mat_t P, const nmod_poly_mat_t F, const nmod_poly_struct * moduli)
{
    slong i, j;
    int ok = 1;
    nmod_poly_mat_t PF;
    nmod_poly_t t;

    nmod_poly_mat_init(PF, P->r, F->c, F->modulus);
    nmod_poly_init(t, F->modulus);
    nmod_poly_mat_mul(PF, P, F);
    for (i = 0; i < PF->r && ok; i++)
        for (j = 0; j < PF->c && ok; j++)
        {
            nmod_poly_rem(t, nmod_poly_mat_entry(PF, i, j), moduli + j);
            ok = nmod_poly_is_zero(t);
        }
    nmod_poly_clear(t);
    nmod_poly_mat_clear(PF);
    return ok;
}

TEST_FUNCTION_START(nmod_poly_mat_congruence_basis, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        slong m, n, i, j, k, dim, sumdeg, dmax;
        ulong p;
        nmod_poly_mat_t F, P, Q, wholeF, wholeP, wholeQ;
        nmod_poly_struct * moduli;
        slong * shift, * rdeg, * rdeg2;
        int use_shift, kind, meth;
        const int methods[5] = {_NMOD_POLY_MAT_CONGRUENCE_BASIS_AUTO,
                                _NMOD_POLY_MAT_CONGRUENCE_BASIS_APPROX,
                                _NMOD_POLY_MAT_CONGRUENCE_BASIS_DAC,
                                _NMOD_POLY_MAT_CONGRUENCE_BASIS_DAC,
                                _NMOD_POLY_MAT_CONGRUENCE_BASIS_KERNEL};
        const slong nleafs[5] = {1, 1, 1, 2, 1};

        m = 1 + n_randint(state, 6);
        n = n_randint(state, 5);
        dmax = 1 + n_randint(state, 8);
        if (iter % 8 == 7)
        {
            /* more rows, small degrees: Krylov leaves */
            m = 5 + n_randint(state, 20);
            n = 1 + n_randint(state, 6);
            dmax = 1 + n_randint(state, 12);
        }
        p = n_randprime(state, 2 + n_randint(state, (iter % 3 == 0) ? 4 : 62), 1);

        /* input and outputs: sometimes windows of larger matrices */
        _window_test_init(F, wholeF, m, n, p, n_randint(state, 3) == 0);
        _window_test_init(P, wholeP, m, m, p, n_randint(state, 3) == 0);
        _window_test_init(Q, wholeQ, m, m, p, n_randint(state, 3) == 0);
        moduli = flint_malloc((n + 1) * sizeof(nmod_poly_struct));
        shift = flint_malloc(3 * (m + 1) * sizeof(slong));
        rdeg = shift + m + 1;
        rdeg2 = rdeg + m + 1;

        /* moduli: random, equal, divisibility chain, powers of x, split,
         * Smith form built by products */
        kind = n_randint(state, 6);
        for (j = 0; j < n; j++)
        {
            nmod_poly_struct * f = moduli + j;
            nmod_poly_init(f, p);
            if (kind == 1 && j > 0)
                nmod_poly_set(f, moduli + 0);
            else if (kind == 2 && j > 0)
            {
                /* f_j divides f_{j-1}: gcd with a random polynomial, or the same */
                nmod_poly_randtest(f, state, dmax + 1);
                nmod_poly_gcd(f, f, moduli + j - 1);
                if (nmod_poly_degree(f) <= 0 && n_randint(state, 2))
                    nmod_poly_set(f, moduli + j - 1);
            }
            else if (kind == 3)
            {
                nmod_poly_one(f);
                nmod_poly_shift_left(f, f, n_randint(state, dmax + 1));
            }
            else if (kind == 4)
            {
                nmod_poly_t l;
                nmod_poly_init(l, p);
                nmod_poly_one(f);
                for (k = n_randint(state, dmax + 1); k > 0; k--)
                {
                    nmod_poly_zero(l);
                    nmod_poly_set_coeff_ui(l, 1, 1);
                    nmod_poly_set_coeff_ui(l, 0, n_randint(state, p));
                    nmod_poly_mul(f, f, l);
                }
                nmod_poly_clear(l);
            }
            else
            {
                do
                    nmod_poly_randtest(f, state, dmax + 2);
                while (nmod_poly_is_zero(f));
            }
            /* not always monic */
            if (n_randint(state, 2))
                nmod_poly_scalar_mul_nmod(f, f, 1 + n_randint(state, p - 1));
        }

        /* Smith form: f_j = f_{j+1} g_j, deg(g_j) <= 2 (0: equal moduli) */
        if (kind == 5 && n > 0)
        {
            nmod_poly_t g;
            nmod_poly_init(g, p);
            nmod_poly_randtest_monic(moduli + n - 1, state, 1 + n_randint(state, dmax / 2 + 2));
            for (j = n - 2; j >= 0; j--)
            {
                nmod_poly_randtest_monic(g, state, 1 + n_randint(state, 3));
                nmod_poly_mul(moduli + j, moduli + j + 1, g);
            }
            for (j = 0; j < n; j++)
                if (n_randint(state, 2))
                    nmod_poly_scalar_mul_nmod(moduli + j, moduli + j, 1 + n_randint(state, p - 1));
            nmod_poly_clear(g);
        }

        /* F: sometimes not reduced, sparse, or of low rank */
        k = n_randint(state, 4);
        if (k == 0)
            nmod_poly_mat_randtest_sparse(F, state, dmax + 3, 0.4);
        else if (k == 1 && m >= 2)
        {
            nmod_poly_mat_randtest(F, state, dmax + 1);
            for (j = 0; j < n; j++)
                nmod_poly_set(nmod_poly_mat_entry(F, m - 1, j), nmod_poly_mat_entry(F, 0, j));
        }
        else
            nmod_poly_mat_randtest(F, state, (k == 2) ? dmax + 4 : dmax);

        use_shift = n_randint(state, 5);
        for (i = 0; i < m; i++)
        {
            if (use_shift == 1)
                shift[i] = (slong) n_randint(state, 5) - 2;
            else if (use_shift == 2)
                shift[i] = (slong) n_randint(state, 60) - 30;
            else if (use_shift == 4)  /* large amplitude */
                shift[i] = ((slong) n_randint(state, 7) - 3) * WORD(1000000000000) + (slong) n_randint(state, 3);
            else if (use_shift == 3)
                shift[i] = (n_randint(state, 2) ? i : m - i) * (slong) (1 + n_randint(state, n * dmax + 1));
            else
                shift[i] = 0;
        }

        dim = _cb_quotient_dimension(F, moduli);

        /* reference: Popov basis by linear algebra */
        _nmod_poly_mat_congruence_basis_method(Q, rdeg, F, moduli, use_shift ? shift : NULL,
                                               POPOV, _NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV, 1);
        if (!nmod_poly_mat_is_popov(Q, shift, ROW_LOWER))
            TEST_FUNCTION_FAIL("krylov: not Popov (iter %wd, m = %wd, n = %wd, kind %d)\n", iter, m, n, kind);
        if (!_cb_is_relation(Q, F, moduli))
            TEST_FUNCTION_FAIL("krylov: not relations (iter %wd, m = %wd, n = %wd, kind %d)\n", iter, m, n, kind);
        sumdeg = 0;
        for (i = 0; i < m; i++)
        {
            sumdeg += nmod_poly_degree(nmod_poly_mat_entry(Q, i, i));
            if (rdeg[i] != shift[i] + nmod_poly_degree(nmod_poly_mat_entry(Q, i, i)))
                TEST_FUNCTION_FAIL("krylov: rdeg (iter %wd)\n", iter);
        }
        if (sumdeg != dim)
            TEST_FUNCTION_FAIL("krylov: degree of determinant %wd, expected %wd (iter %wd, m = %wd, n = %wd, kind %d)\n",
                               sumdeg, dim, iter, m, n, kind);

        for (meth = 0; meth < 5; meth++)
        {
            /* ordered weak Popov */
            _nmod_poly_mat_congruence_basis_method(P, rdeg2, F, moduli, use_shift ? shift : NULL,
                                                   ORD_WEAK_POPOV, methods[meth], nleafs[meth]);
            if (!nmod_poly_mat_is_ordered_weak_popov(P, shift, ROW_LOWER))
                TEST_FUNCTION_FAIL("method %d: not ordered weak Popov (iter %wd, m = %wd, n = %wd, kind %d)\n",
                                   meth, iter, m, n, kind);
            if (!_cb_is_relation(P, F, moduli))
                TEST_FUNCTION_FAIL("method %d: not relations (iter %wd, m = %wd, n = %wd, kind %d)\n",
                                   meth, iter, m, n, kind);
            for (i = 0; i < m; i++)
                if (rdeg2[i] != rdeg[i] || nmod_poly_degree(nmod_poly_mat_entry(P, i, i)) != rdeg[i] - shift[i])
                    TEST_FUNCTION_FAIL("method %d: degrees (iter %wd, m = %wd, n = %wd, kind %d)\n",
                                       meth, iter, m, n, kind);

            /* Popov; rdeg aliasing shift */
            for (i = 0; i < m; i++)
                rdeg2[i] = shift[i];
            _nmod_poly_mat_congruence_basis_method(P, use_shift ? rdeg2 : NULL, F, moduli, use_shift ? rdeg2 : NULL,
                                                   POPOV, methods[meth], nleafs[meth]);
            if (!nmod_poly_mat_equal(P, Q))
                TEST_FUNCTION_FAIL("method %d: Popov basis differs (iter %wd, m = %wd, n = %wd, kind %d)\n",
                                   meth, iter, m, n, kind);
            if (use_shift)
                for (i = 0; i < m; i++)
                    if (rdeg2[i] != rdeg[i])
                        TEST_FUNCTION_FAIL("method %d: rdeg, Popov (iter %wd)\n", meth, iter);
        }

        /* same basis when a constant is added to the shift; without rdeg, its
         * entries can go up to WORD_MAX */
        if (use_shift)
        {
            k = shift[0];
            for (i = 1; i < m; i++)
                k = FLINT_MAX(k, shift[i]);
            for (i = 0; i < m; i++)
                rdeg2[i] = WORD_MAX - (k - shift[i]);
            nmod_poly_mat_congruence_basis(P, NULL, F, moduli, rdeg2, POPOV);
            if (!nmod_poly_mat_equal(P, Q))
                TEST_FUNCTION_FAIL("shift up to WORD_MAX (iter %wd, m = %wd, n = %wd, kind %d)\n", iter, m, n, kind);
        }

        if (!_window_test_unchanged(F, wholeF) || !_window_test_unchanged(P, wholeP)
            || !_window_test_unchanged(Q, wholeQ))
            TEST_FUNCTION_FAIL("entries outside of a window (iter %wd, m = %wd, n = %wd)\n", iter, m, n);

        for (j = 0; j < n; j++)
            nmod_poly_clear(moduli + j);
        flint_free(moduli);
        flint_free(shift);
        nmod_poly_mat_clear(wholeF);
        nmod_poly_mat_clear(wholeP);
        nmod_poly_mat_clear(wholeQ);
    }

    /* medium sizes (D up to 600): the default against the Popov basis by
     * linear algebra, which is checked as above */
    for (iter = 0; iter < 4 * flint_test_multiplier(); iter++)
    {
        slong m, n, i, j, dim, sumdeg;
        ulong p;
        nmod_poly_mat_t F, P, Q, wholeF, wholeP, wholeQ;
        nmod_poly_struct * moduli;
        slong * shift, * rdeg;
        int kind, stype;

        m = 2 + n_randint(state, 19);
        n = 1 + n_randint(state, 4);
        p = n_randprime(state, (iter % 2) ? 60 : 30, 1);
        kind = n_randint(state, 3);    /* random, equal, Smith form */
        stype = n_randint(state, 3);   /* uniform, (0, 1, ..., m-1), random in [0, 50] */

        moduli = flint_malloc(n * sizeof(nmod_poly_struct));
        for (j = 0; j < n; j++)
            nmod_poly_init(moduli + j, p);
        nmod_poly_randtest_monic(moduli + n - 1, state, 31 + n_randint(state, 120));
        for (j = n - 2; j >= 0; j--)
        {
            if (kind == 1)
                nmod_poly_set(moduli + j, moduli + n - 1);
            else if (kind == 2)
            {
                nmod_poly_t g;
                nmod_poly_init(g, p);
                nmod_poly_randtest_monic(g, state, 1 + n_randint(state, 40));
                nmod_poly_mul(moduli + j, moduli + j + 1, g);
                nmod_poly_clear(g);
            }
            else
                nmod_poly_randtest_monic(moduli + j, state, 31 + n_randint(state, 120));
        }

        /* input and outputs: sometimes windows of larger matrices */
        _window_test_init(F, wholeF, m, n, p, n_randint(state, 3) == 0);
        _window_test_init(P, wholeP, m, m, p, n_randint(state, 3) == 0);
        _window_test_init(Q, wholeQ, m, m, p, n_randint(state, 3) == 0);
        for (i = 0; i < m; i++)
            for (j = 0; j < n; j++)
                nmod_poly_rand(nmod_poly_mat_entry(F, i, j), state, nmod_poly_degree(moduli + j));
        /* sometimes rows which are not generic */
        if (n_randint(state, 3) == 0)
            for (i = m / 2; i < m; i++)
                for (j = 0; j < n; j++)
                    nmod_poly_scalar_mul_nmod(nmod_poly_mat_entry(F, i, j), nmod_poly_mat_entry(F, 0, j),
                                              n_randint(state, p));

        shift = flint_malloc(2 * m * sizeof(slong));
        rdeg = shift + m;
        for (i = 0; i < m; i++)
            shift[i] = (stype == 0) ? 0 : ((stype == 1) ? i : (slong) n_randint(state, 51));

        dim = _cb_quotient_dimension(F, moduli);
        nmod_poly_mat_congruence_basis_krylov(Q, F, moduli, shift);
        if (!nmod_poly_mat_is_popov(Q, shift, ROW_LOWER) || !_cb_is_relation(Q, F, moduli))
            TEST_FUNCTION_FAIL("medium: krylov (iter %wd, m = %wd, n = %wd, kind %d)\n", iter, m, n, kind);
        sumdeg = 0;
        for (i = 0; i < m; i++)
            sumdeg += nmod_poly_degree(nmod_poly_mat_entry(Q, i, i));
        if (sumdeg != dim)
            TEST_FUNCTION_FAIL("medium: degree of determinant (iter %wd)\n", iter);

        nmod_poly_mat_congruence_basis(P, rdeg, F, moduli, shift, POPOV);
        if (!nmod_poly_mat_equal(P, Q))
            TEST_FUNCTION_FAIL("medium: Popov basis differs (iter %wd, m = %wd, n = %wd, kind %d, shift %d)\n",
                               iter, m, n, kind, stype);
        nmod_poly_mat_congruence_basis(P, rdeg, F, moduli, shift, ORD_WEAK_POPOV);
        if (!nmod_poly_mat_is_ordered_weak_popov(P, shift, ROW_LOWER) || !_cb_is_relation(P, F, moduli))
            TEST_FUNCTION_FAIL("medium: ordered weak Popov (iter %wd)\n", iter);
        for (i = 0; i < m; i++)
            if (rdeg[i] != shift[i] + nmod_poly_degree(nmod_poly_mat_entry(Q, i, i)))
                TEST_FUNCTION_FAIL("medium: degrees (iter %wd)\n", iter);

        if (!_window_test_unchanged(F, wholeF) || !_window_test_unchanged(P, wholeP)
            || !_window_test_unchanged(Q, wholeQ))
            TEST_FUNCTION_FAIL("medium: entries outside of a window (iter %wd, m = %wd, n = %wd)\n", iter, m, n);

        for (j = 0; j < n; j++)
            nmod_poly_clear(moduli + j);
        flint_free(moduli);
        flint_free(shift);
        nmod_poly_mat_clear(wholeF);
        nmod_poly_mat_clear(wholeP);
        nmod_poly_mat_clear(wholeQ);
    }

    TEST_FUNCTION_END(state);
}
