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
#include "nmod_mat_extra/krylov_impl.h"

/* the elimination engine on its own: chunks of random rows of low rank,
   compared with ranks of stacked matrices; chunks reduced and not
   appended; relations after each append; G or L U at the end; storage
   allocated by the engine or given as a window with random entries */
TEST_FUNCTION_START(nmod_mat_krylov_elim, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * flint_test_multiplier(); iter++)
    {
        slong D, chunk, nsrc, n, a, i, j, r, rk, rb, kk, nchunks, c;
        ulong p;
        int lumode, track, all = 1;
        nmod_mat_t S, X, B, Bt, G, A, T, R, C, P, Ws, Ww;
        slong * bpos, * piv;
        char * indep;
        _nmod_mat_krylov_elim_t E;

        D = n_randint(state, 30);
        if (n_randint(state, 8) == 0)
            D = n_randint(state, 80);
        chunk = 1 + n_randint(state, 20);

        if (n_randint(state, 3) == 0)
            p = n_nth_prime(1 + n_randint(state, 4));   /* 2, 3, 5, 7 */
        else
            p = n_randtest_prime(state, 0);

        lumode = n_randint(state, 2);
        track = n_randint(state, 4) != 0;

        nmod_mat_init(B, D, D, p);   /* the basis rows, in order */
        nmod_mat_init(G, D, D, p);   /* G, or L U */
        bpos = flint_malloc((D + 1) * sizeof(slong));
        piv = flint_malloc((D + 1) * sizeof(slong));
        indep = flint_malloc(chunk + 1);

        /* storage: none, or a window of a larger matrix with random
           entries */
        c = _nmod_mat_krylov_elim_nrows(D, chunk, !lumode && track);
        nmod_mat_init(Ws, c + 1 + n_randint(state, 3), D + n_randint(state, 3), p);
        nmod_mat_randtest(Ws, state);
        i = n_randint(state, Ws->r - c + 1);
        j = n_randint(state, Ws->c - D + 1);
        nmod_mat_window_init(Ww, Ws, i, j, i + c, j + D);

        if (lumode)
            _nmod_mat_krylov_elim_init_lu(E, D, B->mod, chunk,
                    track ? bpos : NULL, (j = n_randint(state, 2)) ? Ww : NULL);
        else
            _nmod_mat_krylov_elim_init_rref(E, D, B->mod, chunk,
                    track ? G : NULL, (j = n_randint(state, 2)) ? Ww : NULL);

        /* blocks allocated by the engine: rows on 64 bytes */
        for (i = 0; i < D; i++)
            if (!j && ((size_t) nmod_mat_entry_ptr(E->W, i, 0) & 63) != 0)
                TEST_FUNCTION_FAIL("alignment of W\n");
        for (i = 0; i < chunk; i++)
            if ((!j || E->aug) && D > 0
                    && ((size_t) nmod_mat_entry_ptr(E->Xp, i, 0) & 63) != 0)
                TEST_FUNCTION_FAIL("alignment of Xp\n");

        /* source rows: combinations of rk random rows, with zero and
           repeated rows */
        rk = n_randint(state, D + 1);
        nsrc = 1 + n_randint(state, 3 * D + 4);
        nmod_mat_init(S, nsrc, D, p);
        if (rk > 0)
        {
            nmod_mat_t U, Z;
            nmod_mat_init(U, rk, D, p);
            nmod_mat_init(Z, nsrc, rk, p);
            nmod_mat_randtest(U, state);
            nmod_mat_randtest(Z, state);
            nmod_mat_mul(S, Z, U);
            nmod_mat_clear(U);
            nmod_mat_clear(Z);
        }
        for (a = 0; a < nsrc; a++)
        {
            if (n_randint(state, 8) == 0)
                for (j = 0; j < D; j++)
                    nmod_mat_entry(S, a, j) = 0;
            else if (a > 0 && n_randint(state, 8) == 0)
                for (j = 0; j < D; j++)
                    nmod_mat_entry(S, a, j) = nmod_mat_entry(S, a - 1, j);
        }

        r = 0;
        nchunks = 0;
        for (a = 0; a < nsrc; a += n)
        {
            int append = n_randint(state, 8) != 0;

            all = all && append;

            n = 1 + n_randint(state, chunk);
            n = FLINT_MIN(n, nsrc - a);
            nmod_mat_window_init(X, S, a, 0, a + n, D);

            kk = _nmod_mat_krylov_elim_reduce(indep, E, X);

            /* reference: row b is independent iff it raises the rank of
               the basis and of the rows of the chunk before it */
            rb = 0;
            for (i = 0; i < n; i++)
            {
                slong r0, r1;
                nmod_mat_t Aw;
                nmod_mat_init(A, r + i + 1, D, p);
                for (j = 0; j < r; j++)
                    _nmod_vec_set(nmod_mat_entry_ptr(A, j, 0),
                                  nmod_mat_entry_ptr(B, j, 0), D);
                for (j = 0; j <= i; j++)
                    _nmod_vec_set(nmod_mat_entry_ptr(A, r + j, 0),
                                  nmod_mat_entry_ptr(X, j, 0), D);
                r1 = nmod_mat_rank(A);
                nmod_mat_window_init(Aw, A, 0, 0, r + i, D);
                r0 = nmod_mat_rank(Aw);
                nmod_mat_window_clear(Aw);
                nmod_mat_clear(A);

                if (indep[i] != (r1 > r0))
                    TEST_FUNCTION_FAIL("independence (lumode %d, track %d, "
                            "D %wd, chunk %wd)\n", lumode, track, D, chunk);
                rb += indep[i];
            }
            if (rb != kk || E->r != r)
                TEST_FUNCTION_FAIL("rank of the chunk\n");

            if (append)
            {
                _nmod_mat_krylov_elim_append(E);
                for (i = 0; i < n; i++)
                    if (indep[i])
                        _nmod_vec_set(nmod_mat_entry_ptr(B, r++, 0),
                                      nmod_mat_entry_ptr(X, i, 0), D);
                if (E->r != r)
                    TEST_FUNCTION_FAIL("rank after append\n");
            }

            nmod_mat_window_clear(X);
            nchunks++;

            /* relations of random combinations of the basis rows, on the
               current basis; the other columns of R are not written */
            if (track && r > 0 && n_randint(state, 2))
            {
                slong nt = n_randint(state, 6);
                nmod_mat_t Cf, Rw, T2, Tw, T2w;

                nmod_mat_init(Cf, nt, r, p);
                nmod_mat_init(T, nt, D, p);
                nmod_mat_init(R, nt, r + 2, p);
                nmod_mat_randtest(Cf, state);
                nmod_mat_window_init(Bt, B, 0, 0, r, D);
                nmod_mat_mul(T, Cf, Bt);
                nmod_mat_window_clear(Bt);
                nmod_mat_init_set(T2, T);
                for (i = 0; i < nt; i++)
                    for (j = r; j < r + 2; j++)
                        nmod_mat_entry(R, i, j) = 1;

                _nmod_mat_krylov_elim_relations(R, E, T);

                nmod_mat_window_init(Rw, R, 0, 0, nt, r);
                if (!nmod_mat_equal(Rw, Cf))
                    TEST_FUNCTION_FAIL("relations (lumode %d, D %wd, r %wd)\n",
                            lumode, D, r);
                nmod_mat_window_clear(Rw);
                for (i = 0; i < nt; i++)
                    for (j = r; j < r + 2; j++)
                        if (nmod_mat_entry(R, i, j) != 1)
                            TEST_FUNCTION_FAIL("relations: columns beyond r written\n");

                /* T is only used in its first r columns */
                nmod_mat_window_init(Tw, T, 0, r, nt, D);
                nmod_mat_window_init(T2w, T2, 0, r, nt, D);
                if (!nmod_mat_equal(Tw, T2w))
                    TEST_FUNCTION_FAIL("relations: columns of T beyond r written\n");
                nmod_mat_window_clear(Tw);
                nmod_mat_window_clear(T2w);

                nmod_mat_clear(Cf);
                nmod_mat_clear(T);
                nmod_mat_clear(T2);
                nmod_mat_clear(R);
            }
        }

        rk = nmod_mat_rank(S);
        if (r > rk || (all && r != rk))
            TEST_FUNCTION_FAIL("rank of the rows (r = %wd, rank %wd, %wd chunks)\n",
                    r, rk, nchunks);

        /* pivots, and G or L U */
        _nmod_mat_krylov_elim_export(piv, (track && lumode) ? G : NULL, E);
        nmod_mat_init(C, r, r, p);
        nmod_mat_init(P, r, r, p);
        for (i = 0; i < r; i++)
            for (j = 0; j < r; j++)
                nmod_mat_entry(C, i, j) = nmod_mat_entry(B, i, piv[j]);
        if (nmod_mat_rank(C) != r)
            TEST_FUNCTION_FAIL("pivot columns\n");
        if (track && !lumode)
        {
            nmod_mat_t Gw;
            nmod_mat_window_init(Gw, G, 0, 0, r, r);
            nmod_mat_mul(P, Gw, C);
            nmod_mat_window_clear(Gw);
            if (!nmod_mat_is_one(P))
                TEST_FUNCTION_FAIL("transformation G\n");
        }
        else if (track)
        {
            nmod_mat_t Lm, Um;
            nmod_mat_init(Lm, r, r, p);
            nmod_mat_init(Um, r, r, p);
            for (i = 0; i < r; i++)
            {
                for (j = 0; j < r; j++)
                {
                    if (j < i)
                        nmod_mat_entry(Lm, i, j) = nmod_mat_entry(G, i, j);
                    else
                        nmod_mat_entry(Um, i, j) = nmod_mat_entry(G, i, j);
                }
                nmod_mat_entry(Lm, i, i) = 1;
            }
            nmod_mat_mul(P, Lm, Um);
            for (i = 0; i < r; i++)
                for (c = 0; c < r; c++)
                    if (bpos[i] < 0 || bpos[i] >= r || nmod_mat_entry(P, i, c)
                                            != nmod_mat_entry(C, bpos[i], c))
                        TEST_FUNCTION_FAIL("factorization L U\n");
            nmod_mat_clear(Lm);
            nmod_mat_clear(Um);
        }

        _nmod_mat_krylov_elim_clear(E);
        nmod_mat_window_clear(Ww);
        nmod_mat_clear(Ws);
        nmod_mat_clear(S);
        nmod_mat_clear(B);
        nmod_mat_clear(G);
        nmod_mat_clear(C);
        nmod_mat_clear(P);
        flint_free(bpos);
        flint_free(piv);
        flint_free(indep);
    }

    TEST_FUNCTION_END(state);
}
