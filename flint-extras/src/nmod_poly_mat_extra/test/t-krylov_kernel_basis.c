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
#include "nmod_mat_extra/krylov_impl.h"
#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_relation_basis.h"
#include "window_test_utils.h"

/* whether every row p of P satisfies sum_c p_c(M) applied to V_c = 0 */
static int
_is_kernel(const nmod_poly_mat_t P, const nmod_mat_t V, const nmod_mat_t M)
{
    slong m = V->r, D = V->c, i, c, t;
    nmod_mat_t acc, w;
    int res = 1;

    nmod_mat_init(acc, 1, D, V->mod.n);
    nmod_mat_init(w, 1, D, V->mod.n);

    for (i = 0; i < m && res; i++)
    {
        nmod_mat_zero(acc);
        for (c = 0; c < m; c++)
        {
            const nmod_poly_struct * p = nmod_poly_mat_entry(P, i, c);
            nmod_mat_zero(w);
            /* Horner: w = w M + p_t V_c */
            for (t = p->length - 1; t >= 0; t--)
            {
                nmod_mat_mul(w, w, M);
                _nmod_vec_scalar_addmul_nmod(nmod_mat_entry_ptr(w, 0, 0),
                        nmod_mat_entry_ptr(V, c, 0), D, p->coeffs[t], V->mod);
            }
            nmod_mat_add(acc, acc, w);
        }
        res = nmod_mat_is_zero(acc);
    }

    nmod_mat_clear(acc);
    nmod_mat_clear(w);

    return res;
}

static void
_sage_examples(void)
{
    ulong Vv[9] = {27, 49, 29, 50, 58, 0, 77, 10, 29};
    slong sh[3][3] = {{0, 0, 0}, {0, 3, 6}, {3, 0, 2}};
    /* expected coefficients, low degree first, rows of P, -1 terminates */
    slong expected[3][9][5] = {
        {{82, 40, 1, -1}, {76, -1}, {-1}, {13, 3, -1}, {57, 1, -1}, {-1}, {96, -1}, {96, -1}, {1, -1}},
        {{0, 0, 0, 1, -1}, {-1}, {-1}, {70, 72, 60, -1}, {1, -1}, {-1}, {69, 72, 60, -1}, {-1}, {1, -1}},
        {{1, -1}, {79, 49, 26, -1}, {-1}, {-1}, {0, 0, 0, 1, -1}, {-1}, {-1}, {78, 49, 26, -1}, {1, -1}}};
    slong s, i, j, t, sz = 3;
    nmod_mat_t V, M;
    nmod_poly_mat_t P;

    nmod_mat_init(V, 3, 3, 97);
    nmod_mat_init(M, 3, 3, 97);
    nmod_poly_mat_init(P, 3, 3, 97);

    for (i = 0; i < 9; i++)
        nmod_mat_entry(V, i / 3, i % 3) = Vv[i];
    nmod_mat_entry(M, 0, 1) = 1;
    nmod_mat_entry(M, 1, 2) = 1;

    for (s = 0; s < 3; s++)
    {
        for (int jordan = 0; jordan < 2; jordan++)
        {
            int ok = jordan ? nmod_poly_mat_krylov_kernel_basis_jordan(P, V, NULL, &sz, 1, sh[s], NULL)
                            : nmod_poly_mat_krylov_kernel_basis(P, V, M, sh[s], NULL);
            if (!ok)
                flint_throw(FLINT_TEST_FAIL, "Sage example %wd: failure\n", s);

            for (i = 0; i < 3; i++)
            {
                for (j = 0; j < 3; j++)
                {
                    const nmod_poly_struct * p = nmod_poly_mat_entry(P, i, j);
                    for (t = 0; expected[s][3 * i + j][t] != -1; t++)
                        if (nmod_poly_get_coeff_ui(p, t) != (ulong) expected[s][3 * i + j][t])
                            flint_throw(FLINT_TEST_FAIL, "Sage example %wd\n", s);
                    if (p->length != t)
                        flint_throw(FLINT_TEST_FAIL, "Sage example %wd: length\n", s);
                }
            }
        }
    }

    nmod_mat_clear(V);
    nmod_mat_clear(M);
    nmod_poly_mat_clear(P);
}

TEST_FUNCTION_START(nmod_poly_mat_krylov_kernel_basis, state)
{
    slong iter;

    _sage_examples();

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        slong m, D, i, r, rnaive, sumdeg, nb, t, k;
        ulong p;
        nmod_mat_t V, M, B, R, Rel;
        nmod_poly_mat_t P, P2, wholeP, wholeP2;
        slong * shift, * rows, * exps, * deltas, * beta, * sizes;
        ulong * eig;
        int use_shift, use_jordan, res;
        _nmod_mat_krylov_op_t op;

        m = n_randint(state, 8);
        D = n_randint(state, 10);
        if (n_randint(state, 10) == 0)
        {
            m = n_randint(state, 40);
            D = n_randint(state, 40);
        }

        if (n_randint(state, 3) == 0)
            p = n_nth_prime(1 + n_randint(state, 4));
        else
            p = n_randtest_prime(state, 0);

        nmod_mat_init(V, m, D, p);
        nmod_mat_init(M, D, D, p);
        nmod_mat_init(B, D, D, p);
        nmod_mat_init(R, m, D, p);
        /* outputs: sometimes windows of larger matrices */
        _window_test_init(P, wholeP, m, m, p, n_randint(state, 3) == 0);
        _window_test_init(P2, wholeP2, m, m, p, n_randint(state, 3) == 0);

        shift = flint_malloc((m + 1) * sizeof(slong));
        beta = flint_malloc((m + 1) * sizeof(slong));
        deltas = flint_malloc((m + 1) * sizeof(slong));
        rows = flint_malloc((D + 1) * sizeof(slong));
        exps = flint_malloc((D + 1) * sizeof(slong));
        sizes = flint_malloc((D + 1) * sizeof(slong));
        eig = flint_malloc((D + 1) * sizeof(ulong));

        /* input: random matrix with a random rank, sometimes zero */
        if (m > 0 && D > 0 && n_randint(state, 4) != 0)
        {
            nmod_mat_randrank(V, state, n_randint(state, FLINT_MIN(m, D) + 1));
            nmod_mat_randops(V, state, n_randint(state, 2 * m * D + 1));
        }
        else
            nmod_mat_randtest(V, state);

        for (i = 0; i < m; i++)
        {
            switch (iter % 4)
            {
                case 0: shift[i] = 0; break;
                case 1: shift[i] = n_randint(state, 7) - 3; break;
                case 2: shift[i] = i * (D + 1); break;
                default: shift[i] = (slong) n_randint(state, 100) - 50;
            }
        }
        use_shift = n_randint(state, 5) != 0;

        /* multiplication matrix: Jordan, possibly with a similarity
           transform, or random */
        use_jordan = n_randint(state, 2);
        {
            slong left = D;
            ulong vals[2];
            int kind = n_randint(state, 3);
            vals[0] = n_randint(state, p);
            vals[1] = n_randint(state, p);
            nb = 0;
            while (left > 0)
            {
                slong lim = 1 + n_randint(state, 5);
                lim = FLINT_MIN(left, lim);
                sizes[nb] = (kind == 2) ? 1 : 1 + n_randint(state, lim);
                eig[nb] = (kind == 1) ? 0 : vals[n_randint(state, 2)];
                left -= sizes[nb];
                nb++;
            }
            nmod_mat_zero(M);
            t = 0;
            for (k = 0; k < nb; k++)
            {
                for (i = 0; i < sizes[k]; i++)
                {
                    nmod_mat_entry(M, t + i, t + i) = eig[k];
                    if (i + 1 < sizes[k])
                        nmod_mat_entry(M, t + i, t + i + 1) = 1;
                }
                t += sizes[k];
            }
        }

        if (!use_jordan && n_randint(state, 2))
            nmod_mat_randtest(M, state);

        if (use_jordan)
        {
            res = nmod_poly_mat_krylov_kernel_basis_jordan(P, V, eig, sizes, nb,
                    use_shift ? shift : NULL, NULL);
            _nmod_mat_krylov_op_init_jordan(op, eig, sizes, nb, V->mod);
        }
        else
        {
            res = nmod_poly_mat_krylov_kernel_basis(P, V, M,
                    use_shift ? shift : NULL, NULL);
            _nmod_mat_krylov_op_init_dense(op, M);
        }

        if (!res)
            TEST_FUNCTION_FAIL("failure with default degree bounds\n");

        if (!nmod_poly_mat_is_popov(P, use_shift ? shift : NULL, ROW_LOWER))
            TEST_FUNCTION_FAIL("not in shifted Popov form\nV = %{nmod_mat}\nM = %{nmod_mat}\n", V, M);

        if (!_is_kernel(P, V, M))
            TEST_FUNCTION_FAIL("not in the kernel\nV = %{nmod_mat}\nM = %{nmod_mat}\n", V, M);

        /* the sum of the diagonal degrees is the rank of the Krylov matrix:
           the rows generate the whole kernel (JNSV 2017, Lemma 7.22); P is
           in s-Popov form (checked above), so its column degrees are its
           diagonal degrees */
        rnaive = _nmod_mat_krylov_basis_naive(B, rows, exps, V, op,
                    use_shift ? shift : NULL, NULL);
        nmod_poly_mat_column_degree_sum(&sumdeg, P, NULL);
        if (sumdeg != rnaive)
            TEST_FUNCTION_FAIL("sum of degrees %wd != rank %wd\n", sumdeg, rnaive);

        /* dense version of the Jordan matrix gives the same basis */
        if (use_jordan)
        {
            res = nmod_poly_mat_krylov_kernel_basis(P2, V, M,
                    use_shift ? shift : NULL, NULL);
            if (!res || !nmod_poly_mat_equal(P, P2))
                TEST_FUNCTION_FAIL("jordan vs dense\n");
        }

        /* compact form: R * B = rows V_i M^{delta_i} */
        if (use_jordan)
            r = nmod_mat_krylov_kernel_jordan(R, rows, exps, deltas, V, eig, sizes, nb,
                    use_shift ? shift : NULL, NULL);
        else
            r = nmod_mat_krylov_kernel(R, rows, exps, deltas, V, M,
                    use_shift ? shift : NULL, NULL);
        if (r != rnaive)
            TEST_FUNCTION_FAIL("compact kernel: rank\n");
        if (r > 0)
        {
            nmod_mat_t Rw, Bw, Mp, row, rowM;
            r = _nmod_mat_krylov_basis_naive(B, rows, exps, V, op,
                    use_shift ? shift : NULL, NULL);
            nmod_mat_init(Rel, m, D, p);
            nmod_mat_window_init(Rw, R, 0, 0, m, r);
            nmod_mat_window_init(Bw, B, 0, 0, r, D);
            nmod_mat_mul(Rel, Rw, Bw);
            nmod_mat_init(Mp, D, D, p);
            nmod_mat_init(row, 1, D, p);
            nmod_mat_init(rowM, 1, D, p);
            for (i = 0; i < m; i++)
            {
                for (t = 0; t < D; t++)
                    nmod_mat_entry(row, 0, t) = nmod_mat_entry(V, i, t);
                nmod_mat_pow(Mp, M, deltas[i]);
                nmod_mat_mul(rowM, row, Mp);
                for (t = 0; t < D; t++)
                    if (nmod_mat_entry(rowM, 0, t) != nmod_mat_entry(Rel, i, t))
                        TEST_FUNCTION_FAIL("compact kernel: relation\n");
            }
            nmod_mat_clear(Mp);
            nmod_mat_clear(row);
            nmod_mat_clear(rowM);
            nmod_mat_window_clear(Rw);
            nmod_mat_window_clear(Bw);
            nmod_mat_clear(Rel);
        }

        /* compact kernel with small chunks gives the same relations */
        if (r >= 0)
        {
            nmod_mat_t R2;
            slong * rows2 = flint_malloc((D + 1) * sizeof(slong));
            slong * exps2 = flint_malloc((D + 1) * sizeof(slong));
            slong * deltas2 = flint_malloc((m + 1) * sizeof(slong));
            slong r2, chunk = 1 + n_randint(state, n_randint(state, 2) ? 6 : 64);
            int method;

            /* dense operator: rows generated from powers M^(2^t), t <= logpow */
            op->logpow = (slong) n_randint(state, 6) - 1;
            op->powruns = n_randint(state, 4);
            op->predict = n_randint(state, 3);

            nmod_mat_init(R2, m, D, p);
            /* both methods for the relations give the same output */
            method = n_randint(state, 3);
            r2 = _nmod_mat_krylov_kernel(R2, rows2, exps2, deltas2, V, op,
                    use_shift ? shift : NULL, NULL, chunk, method);
            if (r2 != r)
                TEST_FUNCTION_FAIL("compact kernel, chunk, method %wd, method %d: rank\n", chunk, method);
            for (i = 0; i < m; i++)
            {
                if (deltas2[i] != deltas[i])
                    TEST_FUNCTION_FAIL("compact kernel, chunk, method %wd, method %d: deltas\n", chunk, method);
                for (t = 0; t < r; t++)
                    if (nmod_mat_entry(R2, i, t) != nmod_mat_entry(R, i, t))
                        TEST_FUNCTION_FAIL("compact kernel, chunk, method %wd, method %d: relations\n", chunk, method);
            }
            nmod_mat_clear(R2);
            flint_free(rows2);
            flint_free(exps2);
            flint_free(deltas2);
        }

        /* degree bounds: valid ones give the same basis, the function
           fails exactly when they are not valid */
        for (i = 0; i < m; i++)
            beta[i] = n_randint(state, D + 2);
        {
            int valid = 1;
            for (i = 0; i < rnaive; i++)
                if (exps[i] >= FLINT_MIN(beta[rows[i]], D))
                    valid = 0;

            if (use_jordan)
                res = nmod_poly_mat_krylov_kernel_basis_jordan(P2, V, eig, sizes, nb,
                        use_shift ? shift : NULL, beta);
            else
                res = nmod_poly_mat_krylov_kernel_basis(P2, V, M,
                        use_shift ? shift : NULL, beta);

            if (res != valid)
                TEST_FUNCTION_FAIL("degree bounds: res = %d, valid = %d\n", res, valid);
            if (res && !nmod_poly_mat_equal(P, P2))
                TEST_FUNCTION_FAIL("degree bounds: different basis\n");
        }

        if (!_window_test_unchanged(P, wholeP) || !_window_test_unchanged(P2, wholeP2))
            TEST_FUNCTION_FAIL("entries outside of a window: m = %wd, D = %wd\n", m, D);

        _nmod_mat_krylov_op_clear(op);
        nmod_mat_clear(V);
        nmod_mat_clear(M);
        nmod_mat_clear(B);
        nmod_mat_clear(R);
        nmod_poly_mat_clear(wholeP);
        nmod_poly_mat_clear(wholeP2);
        flint_free(shift);
        flint_free(beta);
        flint_free(deltas);
        flint_free(rows);
        flint_free(exps);
        flint_free(sizes);
        flint_free(eig);
    }

    /*
        Block diagonal matrix of companion matrices: P is the relation basis
        of F modulo diag(f_0, ..., f_{nb-1}), checked on the polynomials (P
        F[:, b] = 0 mod f_b), for the shifted Popov form and the sum of the
        degrees (the rank), and against the same matrix given dense and as
        a mosaic companion matrix; the f_b are random, powers of x, all
        equal, or in Smith form (f_{b+1} divides f_b).
    */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong m, nb, D, b, i, k, o, rnaive, sumdeg;
        ulong p;
        int fkind, res, use_shift;
        slong * sizes, * shift, * beta, * rows, * exps;
        const slong * sz;
        nn_ptr top;
        nmod_poly_struct * f;
        nmod_poly_t rem;
        nmod_poly_mat_t F, P, P2, PF, wholeP, wholeP2;
        nmod_mat_t V, M, Mtop, B;
        _nmod_mat_krylov_op_t op;

        m = n_randint(state, 7);
        nb = n_randint(state, 5);
        if (n_randint(state, 3) == 0)
            p = n_nth_prime(1 + n_randint(state, 4));
        else
            p = n_randtest_prime(state, 0);
        fkind = n_randint(state, 4);

        /* the moduli, monic of positive degrees */
        f = flint_malloc((nb + 1) * sizeof(nmod_poly_struct));
        sizes = flint_malloc((nb + 1) * sizeof(slong));
        for (b = 0; b < nb; b++)
            nmod_poly_init(f + b, p);
        for (b = (fkind == 3) ? nb - 1 : 0; b >= 0 && b < nb; b += (fkind == 3) ? -1 : 1)
        {
            slong d = 1 + n_randint(state, n_randint(state, 5) ? 6 : 20);

            if (fkind == 1)
            {
                nmod_poly_zero(f + b);
                nmod_poly_set_coeff_ui(f + b, d, 1);
            }
            else if (fkind == 2 && b > 0)
                nmod_poly_set(f + b, f);
            else if (fkind == 3 && b < nb - 1)
            {
                nmod_poly_randtest_monic(f + b, state, 1 + n_randint(state, 4));
                nmod_poly_mul(f + b, f + b, f + b + 1);
            }
            else
                nmod_poly_randtest_monic(f + b, state, d + 1);
        }

        D = 0;
        for (b = 0; b < nb; b++)
        {
            sizes[b] = nmod_poly_degree(f + b);
            D += sizes[b];
        }

        top = _nmod_vec_init(D + 1);
        nmod_mat_init(Mtop, nb, D, p);
        for (b = 0, o = 0; b < nb; o += sizes[b], b++)
            for (k = 0; k < sizes[b]; k++)
            {
                top[o + k] = nmod_neg(nmod_poly_get_coeff_ui(f + b, k), Mtop->mod);
                nmod_mat_entry(Mtop, b, o + k) = top[o + k];
            }
        sz = (D == nb && n_randint(state, 2)) ? NULL : sizes;

        /* F, with entries of degree less than d_b in column b, and V */
        nmod_poly_mat_init(F, m, nb, p);
        nmod_mat_init(V, m, D, p);
        for (i = 0; i < m; i++)
            for (b = 0, o = 0; b < nb; o += sizes[b], b++)
            {
                nmod_poly_struct * g = nmod_poly_mat_entry(F, i, b);

                if (n_randint(state, 8) != 0)
                    nmod_poly_randtest(g, state, sizes[b]);
                for (k = 0; k < sizes[b]; k++)
                    nmod_mat_entry(V, i, o + k) = nmod_poly_get_coeff_ui(g, k);
            }

        shift = flint_malloc((m + 1) * sizeof(slong));
        beta = flint_malloc((m + 1) * sizeof(slong));
        rows = flint_malloc((D + 1) * sizeof(slong));
        exps = flint_malloc((D + 1) * sizeof(slong));
        for (i = 0; i < m; i++)
        {
            switch (iter % 4)
            {
                case 0: shift[i] = 0; break;
                case 1: shift[i] = i; break;
                case 2: shift[i] = i * (D + 1); break;
                default: shift[i] = (slong) n_randint(state, 100) - 50;
            }
        }
        use_shift = n_randint(state, 5) != 0;

        _window_test_init(P, wholeP, m, m, p, n_randint(state, 3) == 0);
        _window_test_init(P2, wholeP2, m, m, p, n_randint(state, 3) == 0);
        nmod_poly_mat_init(PF, m, nb, p);
        nmod_poly_init(rem, p);
        nmod_mat_init(M, D, D, p);
        nmod_mat_init(B, D, D, p);

        res = nmod_poly_mat_krylov_kernel_basis_diag_companion(P, V, top, sz, nb,
                use_shift ? shift : NULL, NULL);
        if (!res)
            TEST_FUNCTION_FAIL("diag companion: failure with default degree bounds\n");

        if (!nmod_poly_mat_is_popov(P, use_shift ? shift : NULL, ROW_LOWER))
            TEST_FUNCTION_FAIL("diag companion: not in shifted Popov form\n");

        /* P F[:, b] = 0 mod f_b */
        if (m > 0 && nb > 0)
            nmod_poly_mat_mul(PF, P, F);
        for (i = 0; i < m; i++)
            for (b = 0; b < nb; b++)
            {
                nmod_poly_rem(rem, nmod_poly_mat_entry(PF, i, b), f + b);
                if (!nmod_poly_is_zero(rem))
                    TEST_FUNCTION_FAIL("diag companion: row %wd not a relation "
                            "modulo f_%wd (fkind %d)\n", i, b, fkind);
            }

        /* the sum of the degrees is the rank of the Krylov matrix of the
           dense matrix, and the dense and mosaic companion versions give
           the same basis */
        _nmod_mat_krylov_op_init_diag_companion(op, top, sz, nb, V->mod);
        _nmod_mat_krylov_op_get_dense(M, op);
        _nmod_mat_krylov_op_clear(op);
        _nmod_mat_krylov_op_init_dense(op, M);
        rnaive = _nmod_mat_krylov_basis_naive(B, rows, exps, V, op,
                use_shift ? shift : NULL, NULL);
        nmod_poly_mat_column_degree_sum(&sumdeg, P, NULL);
        if (sumdeg != rnaive)
            TEST_FUNCTION_FAIL("diag companion: sum of degrees %wd != rank %wd\n",
                    sumdeg, rnaive);
        _nmod_mat_krylov_op_clear(op);

        res = nmod_poly_mat_krylov_kernel_basis(P2, V, M, use_shift ? shift : NULL, NULL);
        if (!res || !nmod_poly_mat_equal(P, P2))
            TEST_FUNCTION_FAIL("diag companion vs dense\n");
        res = nmod_poly_mat_krylov_kernel_basis_mosaic_companion(P2, V, Mtop, sz, nb,
                NULL, use_shift ? shift : NULL, NULL);
        if (!res || !nmod_poly_mat_equal(P, P2))
            TEST_FUNCTION_FAIL("diag companion vs mosaic companion\n");

        /* degree bounds: the function fails exactly when they are not
           valid, and otherwise gives the same basis */
        for (i = 0; i < m; i++)
            beta[i] = n_randint(state, D + 2);
        {
            int valid = 1;

            for (k = 0; k < rnaive; k++)
                if (exps[k] >= FLINT_MIN(beta[rows[k]], D))
                    valid = 0;

            res = nmod_poly_mat_krylov_kernel_basis_diag_companion(P2, V, top, sz, nb,
                    use_shift ? shift : NULL, beta);
            if (res != valid)
                TEST_FUNCTION_FAIL("diag companion, degree bounds: res = %d, "
                        "valid = %d\n", res, valid);
            if (res && !nmod_poly_mat_equal(P, P2))
                TEST_FUNCTION_FAIL("diag companion, degree bounds: different basis\n");
        }

        if (!_window_test_unchanged(P, wholeP) || !_window_test_unchanged(P2, wholeP2))
            TEST_FUNCTION_FAIL("diag companion: entries outside of a window: m = %wd, D = %wd\n", m, D);

        for (b = 0; b < nb; b++)
            nmod_poly_clear(f + b);
        flint_free(f);
        flint_free(sizes);
        flint_free(shift);
        flint_free(beta);
        flint_free(rows);
        flint_free(exps);
        _nmod_vec_clear(top);
        nmod_poly_clear(rem);
        nmod_poly_mat_clear(F);
        nmod_poly_mat_clear(wholeP);
        nmod_poly_mat_clear(wholeP2);
        nmod_poly_mat_clear(PF);
        nmod_mat_clear(V);
        nmod_mat_clear(M);
        nmod_mat_clear(Mtop);
        nmod_mat_clear(B);
    }

    TEST_FUNCTION_END(state);
}
