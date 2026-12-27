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
#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include <flint/mpoly.h>
#include "nmod_mat_extra/multi_krylov_impl.h"
#include "krylov_test_utils.h"

/* ------------------------------------------------------------------ */
/* oracle, with its own order code (sort keys)                        */
/* ------------------------------------------------------------------ */

typedef struct
{
    const slong * keys;
    slong len;
}
_mkt_keyctx;

static int
_mkt_key_cmp(const void * x, const void * y, void * data)
{
    const _mkt_keyctx * c = data;
    slong a = *(const slong *) x, b = *(const slong *) y, k;
    const slong * ka = c->keys + a * c->len, * kb = c->keys + b * c->len;

    for (k = 0; k < c->len; k++)
        if (ka[k] != kb[k])
            return (ka[k] < kb[k]) ? -1 : 1;
    return 0;
}

/*
    All X^e eps_i with e_k <= D, sorted by the keys; rows by explicit
    powers and plain vector-matrix loops; row by row Gaussian elimination
    in that order, tracking the coefficients on the basis rows.
*/
static void
_mkt_oracle(nmod_mat_multi_krylov_t res, const nmod_mat_struct * M, const nmod_mat_t F,
        slong r, ordering_t ord, module_ordering_t mord, const slong * shift)
{
    slong m = F->r, D = F->c, k, j, a, t, N, side = D + 1, g, nb, ne, nl, l;
    nmod_t mod = F->mod;
    slong * E, * I, * perm, * piv, * bpos, * keys, * lst;
    ulong * rows, * ech, * coef, * v, * c, * tmp, * dep;
    char * inb;
    nmod_mat_struct ** P;
    _mkt_keyctx kc;

    N = m;
    for (k = 0; k < r; k++)
        N *= side;

    P = flint_malloc(r * sizeof(nmod_mat_struct *));
    for (k = 0; k < r; k++)
    {
        P[k] = flint_malloc((D + 1) * sizeof(nmod_mat_struct));
        nmod_mat_init(P[k] + 0, D, D, mod.n);
        nmod_mat_one(P[k] + 0);
        for (j = 1; j <= D; j++)
        {
            nmod_mat_init(P[k] + j, D, D, mod.n);
            nmod_mat_mul(P[k] + j, P[k] + j - 1, M + k);
        }
    }

    E = flint_malloc((N * r + 1) * sizeof(slong));
    I = flint_malloc((N + 1) * sizeof(slong));
    for (a = 0; a < N; a++)
    {
        slong q = a;
        for (k = 0; k < r; k++)
        {
            E[a * r + k] = q % side;
            q /= side;
        }
        I[a] = q;
    }

    kc.len = r + 3;
    keys = flint_malloc((N * kc.len + 1) * sizeof(slong));
    for (a = 0; a < N; a++)
        _mkt_key(keys + a * kc.len, ord, mord, shift, r, E + a * r, I[a]);
    kc.keys = keys;
    perm = flint_malloc((N + 1) * sizeof(slong));
    for (a = 0; a < N; a++)
        perm[a] = a;
    flint_sort(perm, N, sizeof(slong), _mkt_key_cmp, &kc);

    rows = flint_malloc((N * D + 1) * sizeof(ulong));
    tmp = flint_malloc((D + 1) * sizeof(ulong));
    for (a = 0; a < N; a++)
    {
        ulong * w = rows + a * D;
        _nmod_vec_set(w, nmod_mat_entry_ptr(F, I[a], 0), D);
        for (k = 0; k < r; k++)
            if (E[a * r + k] > 0)
            {
                for (j = 0; j < D; j++)
                {
                    ulong s = 0;
                    for (l = 0; l < D; l++)
                        s = nmod_add(s, nmod_mul(w[l],
                                nmod_mat_entry(P[k] + E[a * r + k], l, j), mod), mod);
                    tmp[j] = s;
                }
                _nmod_vec_set(w, tmp, D);
            }
    }

    ech = flint_calloc(D * D + 1, sizeof(ulong));
    coef = flint_calloc(D * D + 1, sizeof(ulong));
    piv = flint_malloc((D + 1) * sizeof(slong));
    bpos = flint_malloc((D + 1) * sizeof(slong));
    inb = flint_calloc(N + 1, 1);
    v = flint_malloc((D + 1) * sizeof(ulong));
    c = flint_malloc((D + 1) * sizeof(ulong));
    dep = flint_malloc((N * D + 1) * sizeof(ulong));
    nb = ne = 0;
    for (g = 0; g < N; g++)
    {
        a = perm[g];
        _nmod_vec_set(v, rows + a * D, D);
        _nmod_vec_zero(c, D);
        for (j = 0; j < ne; j++)
        {
            ulong s = v[piv[j]];
            if (s == 0)
                continue;
            for (t = 0; t < D; t++)
                v[t] = nmod_sub(v[t], nmod_mul(s, ech[j * D + t], mod), mod);
            for (t = 0; t < nb; t++)
                c[t] = nmod_add(c[t], nmod_mul(s, coef[j * D + t], mod), mod);
        }
        for (t = 0; t < D && v[t] == 0; t++)
            ;
        if (t < D)
        {
            ulong inv = nmod_inv(v[t], mod);
            piv[ne] = t;
            for (j = 0; j < D; j++)
                ech[ne * D + j] = nmod_mul(v[j], inv, mod);
            for (j = 0; j < nb; j++)
                coef[ne * D + j] = nmod_mul(nmod_neg(c[j], mod), inv, mod);
            coef[ne * D + nb] = inv;
            bpos[nb++] = a;
            inb[a] = 1;
            ne++;
        }
        else
        {
            inb[a] = 2;
            _nmod_vec_set(dep + a * D, c, D);
        }
    }

    /* minimal monomials: dependent, all divisors in the basis */
    lst = flint_malloc((N + 1) * sizeof(slong));
    nl = 0;
    for (g = 0; g < N; g++)
    {
        int ok = 1;
        slong pw = 1;
        a = perm[g];
        if (inb[a] != 2)
            continue;
        for (k = 0; k < r && ok; k++)
        {
            if (E[a * r + k] > 0 && inb[a - pw] != 1)
                ok = 0;
            pw *= side;
        }
        if (ok)
            lst[nl++] = a;
    }

    _nmod_mat_multi_krylov_fit(res, mod.n, r, m, D, nb, nl, 1);
    for (t = 0; t < nb; t++)
    {
        memcpy(res->bexp + t * r, E + bpos[t] * r, r * sizeof(slong));
        res->bpos[t] = I[bpos[t]];
        _nmod_vec_set(nmod_mat_entry_ptr(res->B, t, 0), rows + bpos[t] * D, D);
    }
    for (j = 0; j < nl; j++)
    {
        a = lst[j];
        memcpy(res->lexp + j * r, E + a * r, r * sizeof(slong));
        res->lpos[j] = I[a];
        for (t = 0; t < nb; t++)
            nmod_mat_entry(res->R, j, t) = dep[a * D + t];
    }

    for (k = 0; k < r; k++)
    {
        for (j = 0; j <= D; j++)
            nmod_mat_clear(P[k] + j);
        flint_free(P[k]);
    }
    flint_free(P);
    flint_free(E);
    flint_free(I);
    flint_free(keys);
    flint_free(perm);
    flint_free(rows);
    flint_free(tmp);
    flint_free(ech);
    flint_free(coef);
    flint_free(piv);
    flint_free(bpos);
    flint_free(inb);
    flint_free(v);
    flint_free(c);
    flint_free(dep);
    flint_free(lst);
}

/* ------------------------------------------------------------------ */
/* tests                                                              */
/* ------------------------------------------------------------------ */

TEST_FUNCTION_START(nmod_mat_multi_krylov, state)
{
    slong iter;
    nmod_mat_multi_krylov_t keep;

    /* the base orders against FLINT's packed monomials */
    for (iter = 0; iter < 2000 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 6), k, N;
        int o = n_randint(state, 3), c1, c2;
        ordering_t ord = (o == 0) ? ORD_LEX : (o == 1) ? ORD_DEGLEX : ORD_DEGREVLEX;
        slong ea[8], eb[8];
        ulong ua[8], ub[8], pa[8], pb[8], cmpmask[8];
        mpoly_ctx_t mctx;
        _nmod_mat_multi_krylov_order_t O;

        for (k = 0; k < r; k++)
        {
            ea[k] = n_randint(state, 5);
            eb[k] = n_randint(state, 3) ? n_randint(state, 5) : ea[k];
            ua[k] = ea[k];
            ub[k] = eb[k];
        }
        mpoly_ctx_init(mctx, r, ord);
        N = mpoly_words_per_exp(16, mctx);
        mpoly_get_cmpmask(cmpmask, N, 16, mctx);
        mpoly_set_monomial_ui(pa, ua, 16, mctx);
        mpoly_set_monomial_ui(pb, ub, 16, mctx);
        c1 = mpoly_monomial_cmp(pa, pb, N, cmpmask);
        _nmod_mat_multi_krylov_order_init(O, ord, r, 1, 0, NULL);
        c2 = _nmod_mat_multi_krylov_order_cmp(O, ea, 0, eb, 0);
        if (c1 != c2)
            TEST_FUNCTION_FAIL("order against FLINT (ord %d, r %wd)\n", o, r);
        _nmod_mat_multi_krylov_order_clear(O);
        mpoly_ctx_clear(mctx);
    }

    /* small instances: exact comparison with the oracle; keep is reused
       from one instance to the next, with other moduli */
    nmod_mat_multi_krylov_init(keep);
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r, D, m, k, c, ch;
        int fam;
        module_ordering_t mord;
        ulong p;
        ordering_t ord;
        slong * shift;
        nmod_mat_struct M[4];
        nmod_mat_t F;
        _nmod_mat_krylov_op_struct ops[4];
        _nmod_mat_multi_krylov_order_t O;
        nmod_mat_multi_krylov_t ref, res;
        slong chunks[6];

        r = 1 + n_randint(state, 4);
        D = 1 + n_randint(state, (r == 1) ? 30 : (r == 2) ? 16 : (r == 3) ? 10 : 6);
        if (n_randint(state, 20) == 0)
            D = 1;
        m = 1 + n_randint(state, 3);
        if (n_randint(state, 10) == 0)
            m = D + 1 + n_randint(state, 2);
        fam = n_randint(state, MKT_NFAM);
        p = _mkt_prime(state);

        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        nmod_mat_init(F, m, D, p);
        _mkt_gen(M, F, fam, D, r, p, state);
        if (n_randint(state, 3) == 0)
            _mkt_degenerate(M, F, r, state);
        if (!_mkt_commute(M, r))
            TEST_FUNCTION_FAIL("generated matrices do not commute\n");

        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);
        _mkt_ops_dense(ops, M, r);

        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res);
        _mkt_oracle(ref, M, F, r, ord, mord, shift);
        if (_mkt_verify(ref, O, M, F))
            TEST_FUNCTION_FAIL("oracle output not verified\n");

        _nmod_mat_multi_krylov_naive(res, F, ops, O);
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("naive against oracle (%d)\n", c);
        _nmod_mat_multi_krylov_doubling(res, F, ops, O, n_randint(state, 2));
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("doubling against oracle (%d)\n", c);

        chunks[0] = 1;
        chunks[1] = 2;
        chunks[2] = 3;
        chunks[3] = 5;
        chunks[4] = 0;
        chunks[5] = m + D + 5;
        for (ch = 0; ch < 6; ch++)
        {
            int spec, method = n_randint(state, 2) ? _NMOD_MAT_KRYLOV_KERNEL_LU
                                                   : _NMOD_MAT_KRYLOV_KERNEL_TRACK;
            for (spec = 0; spec < 2; spec++)
            {
                _nmod_mat_multi_krylov_iter(res, F, ops, O, 1, method, chunks[ch], spec, NULL);
                if ((c = _mkt_cmp(res, ref, 1)))
                    TEST_FUNCTION_FAIL("iter against oracle (%d): r %wd D %wd m %wd fam %d "
                        "ord %d mord %d shift %d p %wu chunk %wd spec %d method %d\n",
                        c, r, D, m, fam, (int) ord, (int) mord, shift != NULL, p,
                        chunks[ch], spec, method);
            }
        }
        /* basis only: the same chunks as the kernel (LU mode), without
           the rows of the full-rank step */
        {
            _nmod_mat_multi_krylov_stats_struct s1, s2;
            slong ch0 = n_randint(state, 4);

            _nmod_mat_multi_krylov_stats_init(&s1);
            _nmod_mat_multi_krylov_stats_init(&s2);
            _nmod_mat_multi_krylov_iter(res, F, ops, O, 0, 0, ch0, 1, &s1);
            if ((c = _mkt_cmp(res, ref, 0)) || res->R->r != 0)
                TEST_FUNCTION_FAIL("basis only (%d)\n", c);
            _nmod_mat_multi_krylov_iter(res, F, ops, O, 1,
                    _NMOD_MAT_KRYLOV_KERNEL_LU, ch0, 1, &s2);
            if ((c = _mkt_cmp(res, ref, 1)))
                TEST_FUNCTION_FAIL("kernel after basis (%d)\n", c);
            if (s1.chunks != s2.chunks || s1.nlast != s2.nlast
                    || s1.rows != s2.rows - s2.nlast)
                TEST_FUNCTION_FAIL("basis only: rows of the full-rank step\n");
            _nmod_mat_multi_krylov_stats_clear(&s1);
            _nmod_mat_multi_krylov_stats_clear(&s2);
        }

        /* public functions */
        nmod_mat_multi_krylov_kernel(res, F, M, r, ord, mord, shift);
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("public kernel (%d)\n", c);
        nmod_mat_multi_krylov_basis(res, F, M, r, ord, mord, shift);
        if ((c = _mkt_cmp(res, ref, 0)))
            TEST_FUNCTION_FAIL("public basis (%d)\n", c);
        if (res->B->mod.n != p || res->R->mod.n != p)
            TEST_FUNCTION_FAIL("public basis, modulus\n");
        nmod_mat_multi_krylov_kernel(keep, F, M, r, ord, mord, shift);
        if ((c = _mkt_cmp(keep, ref, 1)) || keep->B->mod.n != p || keep->R->mod.n != p)
            TEST_FUNCTION_FAIL("public kernel, reused result (%d)\n", c);

        _mkt_ops_clear(ops, r);
        _nmod_mat_multi_krylov_order_clear(O);
        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(F);
        flint_free(shift);
    }
    nmod_mat_multi_krylov_clear(keep);

    /* r = 1: TOP with a shift against nmod_mat_krylov_kernel, POT against
       the Hermite shift i (D + 1) */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong D = n_randint(state, 30), m = 1 + n_randint(state, 4), i, j, t, rk;
        ulong p = _mkt_prime(state);
        module_ordering_t mord = n_randint(state, 2) ? MOD_ORD_POT : MOD_ORD_TOP;
        int fam = n_randint(state, MKT_NFAM);
        slong * shift = flint_malloc(m * sizeof(slong)), * ush = flint_malloc(m * sizeof(slong));
        slong * rows = flint_malloc((D + 1) * sizeof(slong)), * exps = flint_malloc((D + 1) * sizeof(slong));
        slong * deltas = flint_malloc(m * sizeof(slong));
        nmod_mat_t M, F, R;
        nmod_mat_multi_krylov_t res;

        nmod_mat_init(M, D, D, p);
        nmod_mat_init(F, m, D, p);
        nmod_mat_init(R, m, D, p);
        _mkt_gen(M, F, fam, D, 1, p, state);
        if (n_randint(state, 3) == 0)
            _mkt_degenerate(M, F, 1, state);
        for (i = 0; i < m; i++)
        {
            shift[i] = n_randint(state, 4) ? n_randint(state, D + 2) : 0;
            ush[i] = mord == MOD_ORD_POT ? i * (D + 1) : shift[i];
        }

        nmod_mat_multi_krylov_init(res);
        nmod_mat_multi_krylov_kernel(res, F, M, 1,
                n_randint(state, 2) ? ORD_LEX : ORD_DEGREVLEX, mord,
                (mord == MOD_ORD_POT) ? NULL : shift);
        rk = nmod_mat_krylov_kernel(R, rows, exps, deltas, F, M, ush, NULL);

        if (rk != res->rank || res->nlm != m)
            TEST_FUNCTION_FAIL("r = 1: rank or number of minimal monomials\n");
        for (t = 0; t < rk; t++)
            if (res->bpos[t] != rows[t] || res->bexp[t] != exps[t])
                TEST_FUNCTION_FAIL("r = 1: profile\n");
        for (j = 0; j < m; j++)
        {
            i = res->lpos[j];
            if (res->lexp[j] != deltas[i])
                TEST_FUNCTION_FAIL("r = 1: minimal degrees\n");
            for (t = 0; t < rk; t++)
                if (nmod_mat_entry(res->R, j, t) != nmod_mat_entry(R, i, t))
                    TEST_FUNCTION_FAIL("r = 1: relations\n");
        }

        nmod_mat_multi_krylov_clear(res);
        nmod_mat_clear(M);
        nmod_mat_clear(F);
        nmod_mat_clear(R);
        flint_free(shift);
        flint_free(ush);
        flint_free(rows);
        flint_free(exps);
        flint_free(deltas);
    }

    /* medium instances: against the doubling algorithm, certificate */
    for (iter = 0; iter < 6 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 3), m = 1 + n_randint(state, 3), k, c;
        slong D = 40 + n_randint(state, 120);
        int fam = n_randint(state, MKT_NFAM), method;
        module_ordering_t mord;
        ulong p = n_randint(state, 2) ? n_randprime(state, 30, 1) : n_randprime(state, 60, 1);
        ordering_t ord;
        slong * shift;
        nmod_mat_struct M[3];
        nmod_mat_t F;
        _nmod_mat_krylov_op_struct ops[3];
        _nmod_mat_multi_krylov_order_t O;
        nmod_mat_multi_krylov_t ref, res;

        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        nmod_mat_init(F, m, D, p);
        _mkt_gen(M, F, fam, D, r, p, state);
        if (n_randint(state, 4) == 0)
            _mkt_degenerate(M, F, r, state);
        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);
        _mkt_ops_dense(ops, M, r);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res);

        _nmod_mat_multi_krylov_doubling(ref, F, ops, O, n_randint(state, 2));
        for (method = 1; method <= 2; method++)
        {
            _nmod_mat_multi_krylov_iter(res, F, ops, O, 1, method,
                    n_randint(state, 2) ? 0 : 32, 1, NULL);
            if ((c = _mkt_cmp(res, ref, 1)))
                TEST_FUNCTION_FAIL("medium: iter against doubling (%d)\n", c);
            if ((c = _mkt_verify(res, O, M, F)))
                TEST_FUNCTION_FAIL("medium: certificate (%d)\n", c);
        }

        _mkt_ops_clear(ops, r);
        _nmod_mat_multi_krylov_order_clear(O);
        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(F);
        flint_free(shift);
    }

    TEST_FUNCTION_END(state);
}

/* coefficients N (n x nb) of the rows of Y on the rows of B (full rank,
   Y in its row space), by a solve on the pivot columns of B */
static void
_mkt_coords(nmod_mat_t N, const nmod_mat_t Y, const nmod_mat_t B)
{
    slong nb = B->r, n = Y->r, a, t;
    slong * P = flint_malloc((nb + 1) * sizeof(slong));
    slong * Q = flint_malloc((B->c + 1) * sizeof(slong));
    nmod_mat_t Bc, Bp, X, Yp;

    nmod_mat_init_set(Bc, B);
    nmod_mat_ple(P, Q, Bc, 0);
    nmod_mat_init(Bp, nb, nb, B->mod.n);
    nmod_mat_init(X, nb, n, B->mod.n);
    nmod_mat_init(Yp, nb, n, B->mod.n);
    for (a = 0; a < nb; a++)
        for (t = 0; t < nb; t++)
            nmod_mat_entry(Bp, t, a) = nmod_mat_entry(B, a, Q[t]);
    for (a = 0; a < n; a++)
        for (t = 0; t < nb; t++)
            nmod_mat_entry(Yp, t, a) = nmod_mat_entry(Y, a, Q[t]);
    nmod_mat_solve(X, Bp, Yp);
    nmod_mat_transpose(N, X);
    nmod_mat_clear(Bc);
    nmod_mat_clear(Bp);
    nmod_mat_clear(X);
    nmod_mat_clear(Yp);
    flint_free(P);
    flint_free(Q);
}

/*
    Structured operators against the same matrices given dense: (a) box
    K[X]/(X_k^d_k) in its monomial basis as mosaic companion operators (R = 0,
    one permutation per variable over one ordering); (b) the matrices N_k
    of the multiplication by X_k in the monomial basis computed for m = 1,
    N_k B = B M_k, as mosaic companion operators (chains of X_k in the basis,
    tops: the b with X_k b outside), with F' = (1, 0, ..., 0), the
    coordinates of 1: same monomial basis and minimal monomials, B' = I,
    and R' = R (row(nu) = sum R b_t becomes the coordinate vector R);
    (c) diagonal operators (ideal of points) against diagonal matrices.
*/
TEST_FUNCTION_START(nmod_mat_multi_krylov_operators, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        slong r = 1 + n_randint(state, 3), D, m, k, i, j, c, t;
        ulong p = _mkt_prime(state);
        int test = n_randint(state, 3);
        module_ordering_t mord;
        ordering_t ord;
        slong * shift;
        nmod_mat_struct M[3];
        nmod_mat_t F;
        _nmod_mat_krylov_op_struct ops[3], opc[3];
        _nmod_mat_multi_krylov_order_t O;
        nmod_mat_multi_krylov_t ref, res;

        D = 1 + n_randint(state, (r == 1) ? 40 : (r == 2) ? 30 : 20);
        m = (test == 1) ? 1 : 1 + n_randint(state, 3);
        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        nmod_mat_init(F, m, D, p);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res);
        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);

        if (test == 0)
        {
            /* (a) box */
            slong d[64], stride[64];
            _mkt_box(M, D, r, p, 0, state);
            _mkt_rand_mat(F, state);
            _mkt_box_dims(d, D, r);
            stride[0] = 1;
            for (k = 1; k < r; k++)
                stride[k] = stride[k - 1] * d[k - 1];
            for (k = 0; k < r; k++)
            {
                slong nch = D / d[k], b = 0, idx;
                slong * sizes = flint_malloc((nch + 1) * sizeof(slong));
                slong * perm = flint_malloc((D + 1) * sizeof(slong));
                nmod_mat_t Rk, Md;

                nmod_mat_init(Rk, nch, D, p);   /* zero */
                for (idx = 0, j = 0; idx < D; idx++)
                    if ((idx / stride[k]) % d[k] == 0)
                    {
                        for (i = 0; i < d[k]; i++)
                            perm[j++] = idx + i * stride[k];
                        sizes[b++] = d[k];
                    }
                _nmod_mat_krylov_op_init_mosaic_companion(opc + k, Rk, sizes, nch, perm);
                if (k == 0 && opc[k].upos != NULL)
                    TEST_FUNCTION_FAIL("box: X_0 chains not contiguous\n");
                nmod_mat_init(Md, D, D, p);
                _nmod_mat_krylov_op_get_dense(Md, opc + k);
                if (!nmod_mat_equal(Md, M + k))
                    TEST_FUNCTION_FAIL("box: mosaic companion operator\n");
                nmod_mat_clear(Md);
                /* R is referenced: kept until the end (stored in opc) */
                opc[k].R = flint_malloc(sizeof(nmod_mat_struct));
                *(nmod_mat_struct *) opc[k].R = *Rk;
                flint_free(sizes);
                flint_free(perm);
            }
        }
        else if (test == 1)
        {
            /* (b) the multiplication matrices in the computed basis */
            int fam = n_randint(state, MKT_NFAM);
            _mkt_gen(M, F, fam, D, r, p, state);
        }
        else
        {
            /* (c) points */
            for (k = 0; k < r; k++)
            {
                ulong * pt = flint_malloc(D * sizeof(ulong));
                nmod_mat_zero(M + k);
                for (i = 0; i < D; i++)
                {
                    pt[i] = n_randint(state, 4) ? n_randint(state, p) : 0;
                    nmod_mat_entry(M + k, i, i) = pt[i];
                }
                _nmod_mat_krylov_op_init_jordan(opc + k, pt, NULL, D, F->mod);
                flint_free(pt);
            }
            for (i = 0; i < m; i++)
                for (j = 0; j < D; j++)
                    nmod_mat_entry(F, i, j) = (i == 0) ? 1 : n_randint(state, p);
        }

        _mkt_ops_dense(ops, M, r);
        _nmod_mat_multi_krylov_iter(ref, F, ops, O, 1, 0, 0, 1, NULL);

        if (test != 1)
        {
            _nmod_mat_multi_krylov_iter(res, F, opc, O, 1, n_randint(state, 3),
                    n_randint(state, 3) ? 0 : 1 + n_randint(state, 8), 1, NULL);
            if ((c = _mkt_cmp(res, ref, 1)))
                TEST_FUNCTION_FAIL("structured operators (%d), test %d\n", c, test);
            for (k = 0; k < r; k++)
            {
                if (test == 0)
                {
                    nmod_mat_struct * Rk = (nmod_mat_struct *) opc[k].R;
                    _nmod_mat_krylov_op_clear(opc + k);
                    nmod_mat_clear(Rk);
                    flint_free(Rk);
                }
                else
                    _nmod_mat_krylov_op_clear(opc + k);
            }
        }
        else if (ref->rank > 0)
        {
            slong nb = ref->rank;
            nmod_mat_t Y, Fp;
            nmod_mat_struct Nk[3], Rk[3];
            slong * sizes = flint_malloc((nb + 1) * sizeof(slong));
            slong * perm = flint_malloc((nb + 1) * sizeof(slong));
            _nmod_mat_multi_krylov_table_t Tb;

            _nmod_mat_multi_krylov_table_init(Tb, r);
            for (t = 0; t < nb; t++)
            {
                slong y = _nmod_mat_multi_krylov_table_insert(Tb, ref->bexp + t * r,
                                                              ref->bpos[t]);
                Tb->row[y] = t;
            }
            nmod_mat_init(Y, nb, D, p);
            for (k = 0; k < r; k++)
            {
                slong nch = 0, l = 0, * e = flint_malloc((r + 1) * sizeof(slong));
                nmod_mat_t Md;

                /* N_k B = B M_k */
                nmod_mat_init(Nk + k, nb, nb, p);
                nmod_mat_mul(Y, ref->B, M + k);
                _mkt_coords(Nk + k, Y, ref->B);

                /* chains of X_k: from each basis monomial with e_k = 0 */
                for (t = 0; t < nb; t++)
                {
                    slong y = t, s = 0;
                    if (ref->bexp[t * r + k] != 0)
                        continue;
                    memcpy(e, ref->bexp + t * r, r * sizeof(slong));
                    while (y >= 0)
                    {
                        perm[l++] = y;
                        s++;
                        e[k]++;
                        y = _nmod_mat_multi_krylov_table_find(Tb, e, ref->bpos[t]);
                        if (y >= 0)
                            y = Tb->row[y];
                    }
                    sizes[nch++] = s;
                }
                if (l != nb)
                    TEST_FUNCTION_FAIL("quotient: chains do not cover the basis\n");
                nmod_mat_init(Rk + k, nch, nb, p);
                for (i = 0, l = 0; i < nch; i++)
                {
                    l += sizes[i];
                    _nmod_vec_set(nmod_mat_entry_ptr(Rk + k, i, 0),
                                  nmod_mat_entry_ptr(Nk + k, perm[l - 1], 0), nb);
                }
                _nmod_mat_krylov_op_init_mosaic_companion(opc + k, Rk + k, sizes, nch, perm);
                nmod_mat_init(Md, nb, nb, p);
                _nmod_mat_krylov_op_get_dense(Md, opc + k);
                if (!nmod_mat_equal(Md, Nk + k))
                    TEST_FUNCTION_FAIL("quotient: N_k does not have the mosaic companion structure\n");
                nmod_mat_clear(Md);
                flint_free(e);
            }

            /* F' = coordinates of 1 (the first basis monomial is eps_0) */
            nmod_mat_init(Fp, 1, nb, p);
            nmod_mat_entry(Fp, 0, 0) = 1;
            _nmod_mat_multi_krylov_iter(res, Fp, opc, O, 1, n_randint(state, 3), 0, 1, NULL);
            if (res->rank != nb || res->nlm != ref->nlm
                    || memcmp(res->bexp, ref->bexp, nb * r * sizeof(slong))
                    || memcmp(res->lexp, ref->lexp, ref->nlm * r * sizeof(slong))
                    || !nmod_mat_is_one(res->B) || !nmod_mat_equal(res->R, ref->R))
                TEST_FUNCTION_FAIL("quotient: rerun with the mosaic companion operators\n");

            for (k = 0; k < r; k++)
            {
                _nmod_mat_krylov_op_clear(opc + k);
                nmod_mat_clear(Nk + k);
                nmod_mat_clear(Rk + k);
            }
            nmod_mat_clear(Fp);
            nmod_mat_clear(Y);
            flint_free(sizes);
            flint_free(perm);
            _nmod_mat_multi_krylov_table_clear(Tb);
        }

        _mkt_ops_clear(ops, r);
        _nmod_mat_multi_krylov_order_clear(O);
        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(F);
        flint_free(shift);
    }

    TEST_FUNCTION_END(state);
}

/* sizes of an output of a reference, any matrices: rank <= D, B (rank x D)
   of full rank, R nlm x rank; 0 if they hold */
static int
_mkt_check_sizes(const nmod_mat_multi_krylov_t res, slong D)
{
    int ret = 0;
    nmod_mat_t Bc;

    if (res->rank < 0 || res->rank > D || res->B->r != res->rank || res->B->c != D
            || res->R->r != res->nlm || res->R->c != res->rank)
        return 1;
    nmod_mat_init_set(Bc, res->B);
    if (res->rank > 0 && nmod_mat_rank(Bc) != res->rank)
        ret = 2;
    nmod_mat_clear(Bc);
    return ret;
}

/*
    Matrices which may not commute (_mkt_gen_noncommuting: random, a
    commuting family with one entry changed, the pattern which is always
    detected for ORD_LEX, or commuting): the iteration as in
    _mkt_check_iter (all chunk sizes, with and without speculation, both
    methods and the basis alone); the public functions (basis, kernel,
    kernel_border) raise the exception of matrices which do not commute
    exactly when the iteration with their parameters (default chunk size,
    speculation, LU) returns 0, always for the pattern with ORD_LEX, with
    res and Q unchanged, and otherwise give the output of the iteration;
    the references (naive and doubling) give an output of consistent sizes,
    with independent basis rows. Coverage required: both outcomes, for the
    iteration and the public functions, on matrices which do not commute.
*/
TEST_FUNCTION_START(nmod_mat_multi_krylov_noncommuting, state)
{
    slong iter, nzero = 0, none = 0, nthrown = 0, nret = 0;

    flint_set_throw(_mkt_throw);

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r, D, m, k, bch;
        int kind, comm, sd, thrown, c, pattern, bspec;
        ulong p;
        ordering_t ord;
        module_ordering_t mord;
        slong * shift;
        nmod_mat_struct M[4];
        nmod_mat_t F;
        _nmod_mat_krylov_op_struct ops[4];
        _nmod_mat_multi_krylov_order_t O;
        nmod_mat_multi_krylov_t res, old, ref;
        nmod_mat_mulmat_t Q;

        kind = n_randint(state, 4);
        r = (kind == 2) ? 2 + n_randint(state, 3) : 1 + n_randint(state, 4);
        D = n_randint(state, (r == 1) ? 30 : (r == 2) ? 20 : (r == 3) ? 12 : 8);
        if (kind == 2)
            D = 5 + n_randint(state, 4);
        m = 1 + n_randint(state, 3);
        if (kind != 2 && n_randint(state, 10) == 0)
            m = D + 1 + n_randint(state, 2);
        p = _mkt_prime(state);

        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        nmod_mat_init(F, m, D, p);
        _mkt_gen_noncommuting(M, F, kind, r, state);
        comm = _mkt_commute(M, r);
        if (kind == 3 && !comm)
            TEST_FUNCTION_FAIL("generated matrices do not commute\n");
        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        if (kind == 2 && n_randint(state, 4) != 0)
        {
            ord = ORD_LEX;
            flint_free(shift);
            shift = NULL;
        }
        pattern = (kind == 2 && ord == ORD_LEX && shift == NULL);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);
        _mkt_ops_dense(ops, M, r);
        nmod_mat_multi_krylov_init(res);
        nmod_mat_multi_krylov_init(old);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_mulmat_init(Q);

        if ((c = _mkt_check_iter(&nzero, &none, &bch, &bspec, F, ops, O, comm, pattern)))
            TEST_FUNCTION_FAIL("iteration (%d): kind %d r %wd D %wd m %wd p %wu ord %d "
                    "mord %d chunk %wd spec %d\n", c, kind, r, D, m, p, (int) ord,
                    (int) mord, bch, bspec);

        /* public functions, against the iteration with their parameters */
        sd = _nmod_mat_multi_krylov_iter(ref, F, ops, O, 1, _NMOD_MAT_KRYLOV_KERNEL_LU,
                                         0, 1, NULL);
        if (pattern && sd != 0)
            TEST_FUNCTION_FAIL("pattern not detected with the default parameters\n");
        for (c = 0; c < 3; c++)
        {
            _mkt_set(old, res);
            if (c == 0)
                _MKT_CATCH(thrown, nmod_mat_multi_krylov_kernel(res, F, M, r, ord, mord, shift));
            else if (c == 1)
                _MKT_CATCH(thrown, nmod_mat_multi_krylov_basis(res, F, M, r, ord, mord, shift));
            else
                _MKT_CATCH(thrown, nmod_mat_multi_krylov_kernel_border(res, Q, F, M, r,
                                                                       ord, mord, shift));
            if (thrown != !sd)
                TEST_FUNCTION_FAIL("public function %d: exception %d, iteration %d\n",
                        c, thrown, sd);
            if (thrown && (!_mkt_commute_exception() || !_mkt_same(res, old)
                           || Q->nvars != 0))
                TEST_FUNCTION_FAIL("public function %d: exception, or arguments changed\n", c);
            if (!thrown && (_mkt_cmp(res, ref, c != 1) || (c == 2 && Q->D != ref->rank)))
                TEST_FUNCTION_FAIL("public function %d: not the output of the iteration\n", c);
            nthrown += thrown;
            nret += (!thrown && !comm);
        }

        /* references */
        if (r <= 3 && D <= ((r == 1) ? 12 : (r == 2) ? 9 : 6) && m <= 3)
        {
            _nmod_mat_multi_krylov_naive(res, F, ops, O);
            if ((c = _mkt_check_sizes(res, D)))
                TEST_FUNCTION_FAIL("naive: sizes (%d)\n", c);
        }
        _nmod_mat_multi_krylov_doubling(res, F, ops, O, n_randint(state, 2));
        if ((c = _mkt_check_sizes(res, D)))
            TEST_FUNCTION_FAIL("doubling: sizes (%d)\n", c);

        _mkt_ops_clear(ops, r);
        _nmod_mat_multi_krylov_order_clear(O);
        nmod_mat_multi_krylov_clear(res);
        nmod_mat_multi_krylov_clear(old);
        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_mulmat_clear(Q);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(F);
        flint_free(shift);
    }

    if (nzero == 0 || none == 0 || nthrown == 0 || nret == 0)
        TEST_FUNCTION_FAIL("coverage: iteration 0/1 %wd/%wd, public functions "
                "exception/return %wd/%wd\n", nzero, none, nthrown, nret);

    TEST_FUNCTION_END(state);
}

/*
    Many variables (r = FLINT_BITS - 1, FLINT_BITS, FLINT_BITS + 1, or 100
    to 130): s <= 3 commuting matrices of a family at the variables
    idx[0] < ... < idx[s-1] (often r - 1), and c_j I at the others, the
    shift being zero at them. Against the oracle for the s matrices,
    embedded by _mkt_embed: the public kernel, with its certificate, and in
    turn the public basis, the iteration with a random chunk size,
    speculation and method, and kernel_border, whose multiplication
    matrices N_k satisfy N_k B = B M_k, and F_Q B = F.
*/
TEST_FUNCTION_START(nmod_mat_multi_krylov_many_variables, state)
{
    slong iter;

    for (iter = 0; iter < 30 * flint_test_multiplier(); iter++)
    {
        slong r = _mkt_many_nvars(state), s = 1 + n_randint(state, 3), D, m, i, k, t;
        slong idx[3], * sh, * shift = NULL;
        int fam = n_randint(state, MKT_NFAM), c;
        ulong p = _mkt_prime(state);
        ulong * cst;
        ordering_t ord;
        module_ordering_t mord;
        nmod_mat_struct Ms[3], * M;
        nmod_mat_t F;
        _nmod_mat_multi_krylov_order_t O;
        nmod_mat_multi_krylov_t sref, ref, res;

        D = 1 + n_randint(state, (s == 1) ? 16 : (s == 2) ? 10 : 6);
        m = 1 + n_randint(state, 3);
        for (t = 0; t < s; t++)
            nmod_mat_init(Ms + t, D, D, p);
        nmod_mat_init(F, m, D, p);
        _mkt_gen(Ms, F, fam, D, s, p, state);
        if (n_randint(state, 3) == 0)
            _mkt_degenerate(Ms, F, s, state);
        _mkt_rand_order(&ord, &mord, &sh, s, m, state);

        /* the r matrices and the shift */
        _mkt_rand_indices(idx, s, r, state);
        cst = flint_malloc(r * sizeof(ulong));
        M = flint_malloc(r * sizeof(nmod_mat_struct));
        for (k = 0; k < r; k++)
        {
            cst[k] = n_randint(state, 4) ? n_randint(state, p) : 0;
            nmod_mat_init(M + k, D, D, p);
            for (i = 0; i < D; i++)
                nmod_mat_entry(M + k, i, i) = cst[k];
        }
        for (t = 0; t < s; t++)
            nmod_mat_set(M + idx[t], Ms + t);
        if (sh != NULL)
        {
            shift = flint_calloc(m * r, sizeof(slong));
            for (i = 0; i < m; i++)
                for (t = 0; t < s; t++)
                    shift[i * r + idx[t]] = sh[i * s + t];
        }
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);

        nmod_mat_multi_krylov_init(sref);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res);
        _mkt_oracle(sref, Ms, F, s, ord, mord, sh);
        _mkt_embed(ref, sref, idx, cst, O);

        nmod_mat_multi_krylov_kernel(res, F, M, r, ord, mord, shift);
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("many variables: kernel against the oracle (%d): r %wd "
                    "s %wd D %wd m %wd fam %d p %wu ord %d mord %d shift %d\n", c, r, s,
                    D, m, fam, p, (int) ord, (int) mord, shift != NULL);
        if ((c = _mkt_verify(res, O, M, F)))
            TEST_FUNCTION_FAIL("many variables: certificate (%d)\n", c);

        if (iter % 3 == 0)
        {
            nmod_mat_multi_krylov_basis(res, F, M, r, ord, mord, shift);
            if ((c = _mkt_cmp(res, ref, 0)) || res->R->r != 0)
                TEST_FUNCTION_FAIL("many variables: basis (%d)\n", c);
        }
        else if (iter % 3 == 1)
        {
            slong ch = n_randint(state, 4);
            int spec = n_randint(state, 2);
            int method = n_randint(state, 2) ? _NMOD_MAT_KRYLOV_KERNEL_LU
                                             : _NMOD_MAT_KRYLOV_KERNEL_TRACK;
            _nmod_mat_krylov_op_struct * ops;

            ops = flint_malloc(r * sizeof(_nmod_mat_krylov_op_struct));
            _mkt_ops_dense(ops, M, r);
            _nmod_mat_multi_krylov_iter(res, F, ops, O, 1, method, ch, spec, NULL);
            if ((c = _mkt_cmp(res, ref, 1)))
                TEST_FUNCTION_FAIL("many variables: iteration (%d), chunk %wd spec %d "
                        "method %d\n", c, ch, spec, method);
            _mkt_ops_clear(ops, r);
            flint_free(ops);
        }
        else
        {
            slong nb = ref->rank;
            nmod_mat_struct * N;
            nmod_mat_t T1, T2;
            nmod_mat_mulmat_t Q;

            nmod_mat_mulmat_init(Q);
            nmod_mat_multi_krylov_kernel_border(res, Q, F, M, r, ord, mord, shift);
            if ((c = _mkt_cmp(res, ref, 1)) || Q->nvars != r || Q->D != nb)
                TEST_FUNCTION_FAIL("many variables: kernel_border (%d)\n", c);
            N = flint_malloc(r * sizeof(nmod_mat_struct));
            for (k = 0; k < r; k++)
                nmod_mat_init(N + k, nb, nb, p);
            nmod_mat_mulmat_get_dense(N, Q);
            nmod_mat_init(T1, nb, D, p);
            nmod_mat_init(T2, nb, D, p);
            for (k = 0; k < r; k++)
            {
                nmod_mat_mul(T1, N + k, res->B);
                nmod_mat_mul(T2, res->B, M + k);
                if (!nmod_mat_equal(T1, T2))
                    TEST_FUNCTION_FAIL("many variables: multiplication matrix %wd\n", k);
            }
            nmod_mat_clear(T1);
            nmod_mat_init(T1, m, D, p);
            nmod_mat_mul(T1, Q->F, res->B);
            if (!nmod_mat_equal(T1, F))
                TEST_FUNCTION_FAIL("many variables: F of the multiplication matrices\n");

            for (k = 0; k < r; k++)
                nmod_mat_clear(N + k);
            flint_free(N);
            nmod_mat_clear(T1);
            nmod_mat_clear(T2);
            nmod_mat_mulmat_clear(Q);
        }

        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        for (t = 0; t < s; t++)
            nmod_mat_clear(Ms + t);
        flint_free(M);
        nmod_mat_clear(F);
        nmod_mat_multi_krylov_clear(sref);
        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res);
        _nmod_mat_multi_krylov_order_clear(O);
        flint_free(cst);
        flint_free(sh);
        flint_free(shift);
    }

    TEST_FUNCTION_END(state);
}
