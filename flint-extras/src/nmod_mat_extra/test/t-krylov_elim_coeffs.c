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
#include <flint/nmod_mat.h>
#include "nmod_mat_extra/krylov_impl.h"

/* the property of nmod_mat_ple used by _nmod_mat_krylov_elim_chunk_coeffs,
   then the coefficients of the dependent rows of the chunks against those
   of _nmod_mat_krylov_elim_wcoeffs, and the relations from them against
   _nmod_mat_krylov_elim_relations */
TEST_FUNCTION_START(nmod_mat_krylov_elim_coeffs, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        slong k, n, rk, t, s, j;
        ulong p;
        nmod_mat_t A, A0;
        slong * P, * Q;

        k = n_randint(state, 30);
        n = n_randint(state, 30);
        p = (n_randint(state, 2)) ? n_nth_prime(1 + n_randint(state, 4))
                                  : n_randtest_prime(state, 0);

        nmod_mat_init(A, k, n, p);
        if (k > 0 && n > 0 && n_randint(state, 2))
        {
            nmod_mat_randrank(A, state, n_randint(state, FLINT_MIN(k, n) + 1));
            nmod_mat_randops(A, state, n_randint(state, 2 * k * n + 1));
        }
        else
            nmod_mat_randtest(A, state);
        nmod_mat_init_set(A0, A);
        P = flint_malloc((k + 1) * sizeof(slong));
        Q = flint_malloc((n + 1) * sizeof(slong));

        rk = nmod_mat_ple(P, Q, A, 0);

        /* rows without pivot: increasing, L in their first rk columns
           and zeros elsewhere, and row P[t] of A is sum_s L[t, s] E_s */
        for (t = rk; t < k; t++)
        {
            if (t > rk && P[t] <= P[t - 1])
                TEST_FUNCTION_FAIL("ple: rows without pivot not increasing\n");
            for (j = rk; j < n; j++)
                if (nmod_mat_entry(A, t, j) != 0)
                    TEST_FUNCTION_FAIL("ple: nonzero entry beyond L\n");
            for (j = 0; j < n; j++)
            {
                ulong v = 0;
                for (s = 0; s < rk; s++)
                    if (j >= Q[s])
                        v = nmod_add(v, nmod_mul(nmod_mat_entry(A, t, s),
                                     nmod_mat_entry(A, s, j), A->mod), A->mod);
                if (v != nmod_mat_entry(A0, P[t], j))
                    TEST_FUNCTION_FAIL("ple: multipliers of a row without pivot\n");
            }
        }

        nmod_mat_clear(A);
        nmod_mat_clear(A0);
        flint_free(P);
        flint_free(Q);
    }

    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
    {
        slong D, chunk, nsrc, a, i, j, n, nd, rk;
        ulong p;
        int track = n_randint(state, 4) != 0;
        nmod_t mod;
        nmod_mat_t S, T, C, R1, R2, Cw, U, Z;
        slong * bpos;
        char * indep;
        _nmod_mat_krylov_elim_t E;

        D = n_randint(state, 30);
        chunk = 1 + n_randint(state, 12);
        p = (n_randint(state, 3) == 0) ? n_nth_prime(1 + n_randint(state, 4))
                                       : n_randtest_prime(state, 0);

        bpos = flint_malloc((D + 1) * sizeof(slong));
        indep = flint_malloc(chunk + 1);
        nmod_init(&mod, p);
        _nmod_mat_krylov_elim_init_lu(E, D, mod, chunk, track ? bpos : NULL, NULL);

        rk = n_randint(state, D + 1);
        nsrc = n_randint(state, 3 * D + 6);
        nmod_mat_init(S, nsrc, D, p);
        if (rk > 0)
        {
            nmod_mat_init(U, rk, D, p);
            nmod_mat_init(Z, nsrc, rk, p);
            nmod_mat_randtest(U, state);
            nmod_mat_randtest(Z, state);
            nmod_mat_mul(S, Z, U);
            nmod_mat_clear(U);
            nmod_mat_clear(Z);
        }

        /* dependent rows and their coefficients on W, padded with zeros */
        nmod_mat_init(T, nsrc, D, p);
        nmod_mat_init(C, nsrc, D, p);
        nd = 0;

        for (a = 0; a < nsrc; a += n)
        {
            nmod_mat_t X;
            n = 1 + n_randint(state, chunk);
            n = FLINT_MIN(n, nsrc - a);
            nmod_mat_window_init(X, S, a, 0, a + n, D);
            _nmod_mat_krylov_elim_reduce(indep, E, X);

            /* before or after the append */
            if (n_randint(state, 2))
                _nmod_mat_krylov_elim_append(E);
            for (i = 0; i < n; i++)
            {
                if (indep[i])
                    continue;
                _nmod_vec_set(nmod_mat_entry_ptr(T, nd, 0),
                              nmod_mat_entry_ptr(X, i, 0), D);
                _nmod_mat_krylov_elim_chunk_coeffs(nmod_mat_entry_ptr(C, nd, 0), E, i);
                nd++;
            }
            if (E->pending)
                _nmod_mat_krylov_elim_append(E);
            nmod_mat_window_clear(X);
        }

        /* against _wcoeffs on the final basis (in place in a copy of T,
           whose columns beyond the rank are not written) */
        {
            nmod_mat_t Tw, Cf, Cwr, Tr;
            slong r = E->r;

            nmod_mat_window_init(Tw, T, 0, 0, nd, D);
            nmod_mat_init_set(Cw, Tw);
            _nmod_mat_krylov_elim_wcoeffs(Cw, E);
            nmod_mat_window_init(Cwr, Cw, 0, 0, nd, r);
            nmod_mat_window_init(Cf, C, 0, 0, nd, r);
            if (!nmod_mat_equal(Cwr, Cf))
                TEST_FUNCTION_FAIL("chunk coefficients against wcoeffs (D %wd, chunk %wd)\n",
                        D, chunk);
            for (i = 0; i < nd; i++)
                for (j = r; j < D; j++)
                    if (nmod_mat_entry(C, i, j) != 0
                        || nmod_mat_entry(Cw, i, j) != nmod_mat_entry(Tw, i, j))
                        TEST_FUNCTION_FAIL("coefficients beyond the rank\n");

            if (track && r > 0)
            {
                nmod_mat_init(R1, nd, r, p);
                nmod_mat_init(R2, nd, r, p);
                nmod_mat_init_set(Tr, Tw);
                _nmod_mat_krylov_elim_relations(R1, E, Tr);
                _nmod_mat_krylov_elim_relations_wcoeffs(R2, E, Cf);
                if (!nmod_mat_equal(R1, R2))
                    TEST_FUNCTION_FAIL("relations from the chunk coefficients\n");
                nmod_mat_clear(R1);
                nmod_mat_clear(R2);
                nmod_mat_clear(Tr);
            }

            nmod_mat_window_clear(Tw);
            nmod_mat_window_clear(Cf);
            nmod_mat_window_clear(Cwr);
            nmod_mat_clear(Cw);
        }

        _nmod_mat_krylov_elim_clear(E);
        nmod_mat_clear(S);
        nmod_mat_clear(T);
        nmod_mat_clear(C);
        flint_free(bpos);
        flint_free(indep);
    }

    TEST_FUNCTION_END(state);
}
