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
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>

#include "nmod_poly_mat_interpolant.h"
#include "nmod_poly_mat_arith.h"
#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_extra/impl.h"
#include "window_test_utils.h"

/* P(pts[b]) V[:,b] = 0 for every column b */
static int
_ib_is_interpolant(const nmod_poly_mat_t P, const nmod_mat_t V, nn_srcptr pts)
{
    const slong m = V->r;
    nmod_mat_t E, v, w;
    int ok = 1;

    nmod_mat_init(E, m, m, V->mod.n);
    nmod_mat_init(w, m, 1, V->mod.n);
    for (slong b = 0; b < V->c && ok; b++)
    {
        nmod_poly_mat_evaluate_nmod(E, P, pts[b]);
        nmod_mat_window_init(v, V, 0, b, m, b + 1);
        nmod_mat_mul(w, E, v);
        nmod_mat_window_clear(v);
        if (!nmod_mat_is_zero(w))
            ok = 0;
    }
    nmod_mat_clear(w);
    nmod_mat_clear(E);
    return ok;
}

/* P is an interpolant basis, shift-ordered weak Popov, with shifted row
 * degree rdeg equal to rdeg_ref (see t-approximant_basis.c) */
static int
_ib_check(const nmod_poly_mat_t P, const slong * rdeg, const nmod_mat_t V,
          nn_srcptr pts, const slong * shift, const slong * rdeg_ref)
{
    const slong m = V->r;
    slong * rd = flint_malloc((m + 1) * sizeof(slong));
    int ok = 1;

    if (!nmod_poly_mat_is_ordered_weak_popov(P, shift, ROW_LOWER))
        ok = 0;
    if (ok && !_ib_is_interpolant(P, V, pts))
        ok = 0;
    if (ok)
    {
        nmod_poly_mat_row_degree(rd, P, shift);
        for (slong i = 0; i < m; i++)
            if (rd[i] != rdeg[i] || rdeg[i] != rdeg_ref[i])
                ok = 0;
    }
    flint_free(rd);
    return ok;
}

/* the basis computation given to the Popov step, counting its calls */
typedef struct
{
    const nmod_mat_struct * V;
    nn_srcptr pts;
    const _nmod_poly_mat_relation_basis_dac_params_struct * prm;
    slong * calls;
}
_ib_basis_data_struct;

static void
_ib_basis(nmod_poly_mat_t P, slong * shift, const void * data)
{
    const _ib_basis_data_struct * dt = data;
    (*dt->calls)++;
    _nmod_poly_mat_interpolant_basis(P, shift, dt->V, dt->pts, dt->prm);
}

/* The Popov step on its own, on (V, pts) with points sorted, as in
 * t-approximant_basis.c: with the cost bound 0 (second basis exactly when the
 * weak Popov basis does not have (-delta)-row degree 0) and without bound
 * (never a second basis), same basis as the second-basis path done here and
 * as the reference Q */
static int
_ib_check_popov_step(const nmod_mat_t V, nn_srcptr pts, const slong * shift,
                     const nmod_poly_mat_t Q)
{
    const slong m = V->r;
    slong * sh = flint_malloc((m + 1) * sizeof(slong));
    slong * md = flint_malloc((m + 1) * sizeof(slong));
    slong * rd = flint_malloc((m + 1) * sizeof(slong));
    slong calls = 0;
    int cst = 1, ok = 1;
    nmod_poly_mat_t P, R;
    nmod_mat_t L, Linv;
    _nmod_poly_mat_relation_basis_dac_params_t prm;
    _ib_basis_data_struct dt;

    _nmod_poly_mat_relation_basis_dac_params_init(prm);
    dt.V = V;
    dt.pts = pts;
    dt.prm = prm;
    dt.calls = &calls;
    nmod_poly_mat_init(P, m, m, V->mod.n);
    nmod_poly_mat_init(R, m, m, V->mod.n);
    nmod_mat_init(L, m, m, V->mod.n);
    nmod_mat_init(Linv, m, m, V->mod.n);

    for (slong i = 0; i < m; i++)
        sh[i] = shift[i];
    _nmod_poly_mat_interpolant_basis(P, sh, V, pts, prm);
    for (slong i = 0; i < m; i++)
        md[i] = shift[i] - sh[i];
    nmod_poly_mat_row_degree(rd, P, md);
    for (slong i = 0; i < m; i++)
        if (rd[i] != 0)
            cst = 0;
    if (cst)
    {
        nmod_poly_mat_leading_matrix(L, P, md, ROW_LOWER);
        if (nmod_mat_rank(L) != m)
            ok = 0;
    }

    /* second-basis path */
    for (slong i = 0; i < m; i++)
        rd[i] = md[i];
    _nmod_poly_mat_interpolant_basis(R, rd, V, pts, prm);
    nmod_poly_mat_leading_matrix(L, R, md, ROW_LOWER);
    if (!nmod_mat_inv(Linv, L))
        ok = 0;
    else
        nmod_poly_mat_mul_left_nmod_mat(R, Linv, R);

    {
        nmod_poly_mat_t P2;
        nmod_poly_mat_init_set(P2, P);
        _nmod_poly_mat_relation_basis_popov(P, shift, sh, 0, _ib_basis, &dt);
        if (calls != !cst)
            ok = 0;
        calls = 0;
        _nmod_poly_mat_relation_basis_popov(P2, shift, sh, WORD_MAX, _ib_basis, &dt);
        if (calls != 0 || !nmod_poly_mat_equal(P2, R))
            ok = 0;
        nmod_poly_mat_clear(P2);
    }
    if (!nmod_poly_mat_equal(P, R) || !nmod_poly_mat_equal(P, Q))
        ok = 0;

    nmod_mat_clear(Linv);
    nmod_mat_clear(L);
    nmod_poly_mat_clear(R);
    nmod_poly_mat_clear(P);
    flint_free(rd);
    flint_free(md);
    flint_free(sh);
    return ok;
}

TEST_FUNCTION_START(nmod_poly_mat_interpolant_basis, state)
{
    for (slong iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong m, D, pool;
        ulong p;
        nmod_mat_t V, Vs;
        nmod_poly_mat_t P, Q, wholeP, wholeQ;
        nn_ptr pts, spts;
        slong * shift, * rdeg, * rdeg_ref, * sh, * perm;
        int shift_kind, ok = 1;
        _nmod_poly_mat_relation_basis_dac_params_t prm;

        /* m up to 20: the residual from the coefficients needs 16 n <= m */
        if (n_randint(state, 2))
        {
            m = 1 + n_randint(state, 20);
            D = n_randint(state, 120);
        }
        else
        {
            m = 1 + n_randint(state, 4);
            D = n_randint(state, 250);
        }

        if (n_randint(state, 4) == 0)
            p = n_nth_prime(1 + n_randint(state, 5));
        else
            p = n_randtest_prime(state, 0);

        /* points from a pool: all distinct, few distinct, or one */
        if (n_randint(state, 3) == 0)
            pool = 1 + n_randint(state, 4);
        else
            pool = 1 + n_randint(state, D + 1);
        pool = FLINT_MIN(pool, (slong) FLINT_MIN(p, (ulong) WORD_MAX));

        pts = _nmod_vec_init(D + 1);
        spts = _nmod_vec_init(D + 1);
        perm = flint_malloc((D + 1) * sizeof(slong));
        {
            nn_ptr pl = _nmod_vec_init(pool);
            for (slong k = 0; k < pool; k++)
                pl[k] = n_randint(state, p);
            for (slong b = 0; b < D; b++)
                pts[b] = pl[n_randint(state, pool)];
            /* some inputs with as many columns at each point (pmintbasis) */
            if (n_randint(state, 4) == 0 && pool > 0)
                for (slong b = 0; b < D; b++)
                    pts[b] = pl[b % pool];
            _nmod_vec_clear(pl);
        }

        shift = flint_malloc(m * sizeof(slong));
        rdeg = flint_malloc(m * sizeof(slong));
        rdeg_ref = flint_malloc(m * sizeof(slong));
        sh = flint_malloc(m * sizeof(slong));
        shift_kind = n_randint(state, 3);
        for (slong i = 0; i < m; i++)
        {
            if (shift_kind == 0)
                shift[i] = 0;
            else if (shift_kind == 1)
                shift[i] = (slong) n_randint(state, 41) - 20;
            else
                shift[i] = i * (D + 1);
        }

        nmod_mat_init(V, m, D, p);
        nmod_mat_randtest(V, state);
        if (m > 1 && n_randint(state, 4) == 0)
        {
            /* rank 1 */
            nmod_mat_t g, h;
            nmod_mat_init(g, m, 1, p);
            nmod_mat_init(h, 1, D, p);
            nmod_mat_randtest(g, state);
            nmod_mat_randtest(h, state);
            nmod_mat_mul(V, g, h);
            nmod_mat_clear(h);
            nmod_mat_clear(g);
        }
        if (m > 1 && n_randint(state, 4) == 0)
            for (slong b = 0; b < D; b++)  /* dependent rows */
                nmod_mat_entry(V, m - 1, b) = nmod_mat_entry(V, 0, b);

        /* outputs: sometimes windows of larger matrices */
        _window_test_init(P, wholeP, m, m, p, n_randint(state, 3) == 0);
        _window_test_init(Q, wholeQ, m, m, p, n_randint(state, 3) == 0);

        /* reference: the s-Popov basis by one Krylov call */
        nmod_poly_mat_interpolant_basis_krylov(Q, V, pts, shift);
        for (slong i = 0; i < m; i++)
            rdeg_ref[i] = shift[i] + nmod_poly_degree(nmod_poly_mat_entry(Q, i, i));

        /* general interface */
        for (int form = 0; form < 2 && ok; form++)
        {
            const int mode = n_randint(state, 3);
            const int zero = (shift_kind == 0) && n_randint(state, 2);

            for (slong i = 0; i < m; i++)
                sh[i] = shift[i];

            if (mode == 0)
            {
                nmod_poly_mat_interpolant_basis(P, NULL, V, pts, zero ? NULL : sh,
                                                form ? POPOV : ORD_WEAK_POPOV);
                for (slong i = 0; i < m; i++)
                    rdeg[i] = rdeg_ref[i];
            }
            else if (mode == 1)
                nmod_poly_mat_interpolant_basis(P, rdeg, V, pts, zero ? NULL : sh,
                                                form ? POPOV : ORD_WEAK_POPOV);
            else
            {
                nmod_poly_mat_interpolant_basis(P, sh, V, pts, sh,
                                                form ? POPOV : ORD_WEAK_POPOV);
                for (slong i = 0; i < m; i++)
                    rdeg[i] = sh[i];
            }

            if (!_ib_check(P, rdeg, V, pts, shift, rdeg_ref))
                ok = 0;
            if (ok && form && !nmod_poly_mat_equal(P, Q))
                ok = 0;
            if (!ok)
                TEST_FUNCTION_FAIL("general interface, form %d, mode %d: m = %wd, D = %wd, pool = %wd, p = %wu\n",
                                   form, mode, m, D, pool, p);
        }

        /* the divide and conquer with other parameters, on the columns
         * sorted by point */
        for (slong b = 0; b < D; b++)
            perm[b] = b;
        for (slong b = 1; b < D; b++)  /* insertion sort by point */
        {
            slong c = perm[b], l = b;
            while (l > 0 && pts[perm[l - 1]] > pts[c])
            {
                perm[l] = perm[l - 1];
                l--;
            }
            perm[l] = c;
        }
        nmod_mat_init(Vs, m, D, p);
        for (slong b = 0; b < D; b++)
        {
            spts[b] = pts[perm[b]];
            for (slong i = 0; i < m; i++)
                nmod_mat_entry(Vs, i, b) = nmod_mat_entry(V, i, perm[b]);
        }

        for (int variant = 0; variant < 2 && ok; variant++)
        {
            _nmod_poly_mat_relation_basis_dac_params_init(prm);
            prm->leaf_cutoff = n_randint(state, 2) ? 0.0 : 6.0;
            prm->direct_cutoff = variant ? 0.0 : 0.5 + n_randint(state, 64);

            for (slong i = 0; i < m; i++)
                sh[i] = shift[i];
            _nmod_poly_mat_interpolant_basis(P, sh, Vs, spts, prm);

            if (!_ib_check(P, sh, Vs, spts, shift, rdeg_ref))
                TEST_FUNCTION_FAIL("divide and conquer, variant %d: m = %wd, D = %wd, pool = %wd, p = %wu\n",
                                   variant, m, D, pool, p);
        }

        if (ok && !_ib_check_popov_step(Vs, spts, shift, Q))
            TEST_FUNCTION_FAIL("Popov step: m = %wd, D = %wd, pool = %wd, p = %wu\n", m, D, pool, p);

        if (!_window_test_unchanged(P, wholeP) || !_window_test_unchanged(Q, wholeQ))
            TEST_FUNCTION_FAIL("entries outside of a window: m = %wd, D = %wd, pool = %wd, p = %wu\n", m, D, pool, p);

        nmod_mat_clear(Vs);
        nmod_mat_clear(V);
        nmod_poly_mat_clear(wholeP);
        nmod_poly_mat_clear(wholeQ);
        _nmod_vec_clear(pts);
        _nmod_vec_clear(spts);
        flint_free(perm);
        flint_free(shift);
        flint_free(rdeg);
        flint_free(rdeg_ref);
        flint_free(sh);
    }

    /* the second basis of the form POPOV, in the general interface with its
     * default parameters: see the same case in t-approximant_basis.c; here, the
     * columns are the values of a tall matrix F of small degree at d points */
    for (slong iter = 0; iter < 5 * flint_test_multiplier(); iter++)
    {
        const slong m = 3 + n_randint(state, 3);
        const slong n = 2, d = 400 + n_randint(state, 30);
        const ulong p = n_randprime(state, 20 + n_randint(state, 45), 1);
        slong shift[5], rdeg[5], sum = 0;

        nmod_poly_mat_t F, P, wholeP;
        nmod_mat_t V, E;
        nmod_poly_mat_init(F, m, n, p);
        nmod_poly_mat_rand(F, state, 5 + n_randint(state, 30));
        _window_test_init(P, wholeP, m, m, p, iter % 2);
        nmod_mat_init(V, m, n * d, p);
        nn_ptr pts = _nmod_vec_init(n * d);
        for (slong k = 0; k < d; k++)
        {
            pts[2 * k] = pts[2 * k + 1] = 3 * k + 1;
            nmod_mat_window_init(E, V, 0, 2 * k, m, 2 * k + 2);
            nmod_poly_mat_evaluate_nmod(E, F, pts[2 * k]);
            nmod_mat_window_clear(E);
        }
        for (slong i = 0; i < m; i++)
            shift[i] = 0;

        nmod_poly_mat_interpolant_basis(P, rdeg, V, pts, shift, POPOV);
        for (slong i = 0; i < m; i++)
            sum += rdeg[i];

        /* interpolants in Popov form, whose degrees add up to the number of
         * conditions, which are independent up to negligible probability */
        if (!_ib_check(P, rdeg, V, pts, shift, rdeg) || sum != n * d
            || !nmod_poly_mat_is_popov(P, shift, ROW_LOWER) || !_window_test_unchanged(P, wholeP))
            TEST_FUNCTION_FAIL("second basis: m = %wd, d = %wd, p = %wu\n", m, d, p);

        nmod_poly_mat_clear(F);
        nmod_poly_mat_clear(wholeP);
        nmod_mat_clear(V);
        _nmod_vec_clear(pts);
    }

    /* _nmod_poly_mat_evaluate_mul_columns against one evaluation per column,
       for any modulus (the rule of the residual sends few shapes to it above
       52 bits) */
    for (slong iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        const ulong p = 2 + n_randtest(state) % (UWORD_MAX - 1);
        const slong m = 1 + n_randint(state, 10);
        const slong k = 1 + n_randint(state, 10);
        const slong c = n_randint(state, 20);
        nmod_poly_mat_t P;
        nmod_mat_t V, R, Pe, col, prod;
        nn_ptr pts = _nmod_vec_init(FLINT_MAX(c, 1));

        nmod_poly_mat_init(P, m, k, p);
        nmod_poly_mat_randtest(P, state, n_randint(state, 12));
        nmod_mat_init(V, k, c, p);
        nmod_mat_randtest(V, state);
        for (slong b = 0; b < c; b++)
            pts[b] = n_randint(state, p);

        nmod_mat_init(R, m, c, p);
        _nmod_poly_mat_evaluate_mul_columns(R, P, V, pts);

        nmod_mat_init(Pe, m, k, p);
        nmod_mat_init(col, k, 1, p);
        nmod_mat_init(prod, m, 1, p);
        for (slong b = 0; b < c; b++)
        {
            nmod_poly_mat_evaluate_nmod(Pe, P, pts[b]);
            for (slong j = 0; j < k; j++)
                nmod_mat_entry(col, j, 0) = nmod_mat_entry(V, j, b);
            nmod_mat_mul(prod, Pe, col);
            for (slong r = 0; r < m; r++)
                if (nmod_mat_entry(prod, r, 0) != nmod_mat_entry(R, r, b))
                    TEST_FUNCTION_FAIL("evaluate_mul_columns: m = %wd, k = %wd, c = %wd, p = %wu\n",
                                       m, k, c, p);
        }

        nmod_mat_clear(prod);
        nmod_mat_clear(col);
        nmod_mat_clear(Pe);
        nmod_mat_clear(R);
        nmod_mat_clear(V);
        nmod_poly_mat_clear(P);
        _nmod_vec_clear(pts);
    }

    TEST_FUNCTION_END(state);
}
