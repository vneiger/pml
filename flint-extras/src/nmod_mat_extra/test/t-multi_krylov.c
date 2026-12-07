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

/* key of X^e eps_i: the order is the lexicographic order of the keys */
static void
_mkt_key(slong * key, ordering_t ord, module_ordering_t mord,
        const slong * shift, slong r, const slong * e, slong i)
{
    slong k, j = 0, deg = 0, a[64];

    for (k = 0; k < r; k++)
        a[k] = e[k] + ((mord == MOD_ORD_TOP && shift) ? shift[i * r + k] : 0);
    if (mord == MOD_ORD_POT)
        key[j++] = i;
    for (k = 0; k < r; k++)
        deg += a[k];
    if (ord != ORD_LEX)
        key[j++] = deg;
    if (ord == ORD_DEGREVLEX)
        for (k = r - 1; k >= 0; k--)
            key[j++] = -a[k];
    else
        for (k = 0; k < r; k++)
            key[j++] = a[k];
    key[j++] = mord == MOD_ORD_POT ? 0 : i;
}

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
/* structural certificate                                             */
/* ------------------------------------------------------------------ */

/*
    0 if: the basis is strictly increasing, closed under division, of
    full rank, with rows f_i or (row of the divisor by its first variable)
    times M_k; the minimal monomials are increasing and exactly the
    minimal monomials not in the basis; their rows, computed from the
    basis rows, are R B; R is zero on the basis monomials larger than the
    minimal one. These imply that the output is the monomial basis and
    the reduced Groebner basis.
*/
static int
_mkt_verify(const nmod_mat_multi_krylov_t res, const _nmod_mat_multi_krylov_order_t O,
        const nmod_mat_struct * M, const nmod_mat_t F)
{
    slong r = res->nvars, m = res->m, D = res->D, nb = res->rank, nl = res->nlm;
    slong t, j, k, l, y, ncand = 0;
    slong * e = flint_malloc((r + 1) * sizeof(slong));
    int ret = 0;
    _nmod_mat_multi_krylov_table_t Tb, Tl;
    nmod_mat_t Rows, Pr, Bc;

    _nmod_mat_multi_krylov_table_init(Tb, r);
    _nmod_mat_multi_krylov_table_init(Tl, r);
    nmod_mat_init(Rows, nb + nl, D, F->mod.n);

    if (nb > D)
        ret = 1;
    for (t = 0; t < nb && !ret; t++)
    {
        if (t > 0 && _nmod_mat_multi_krylov_order_cmp(O, res->bexp + (t - 1) * r,
                    res->bpos[t - 1], res->bexp + t * r, res->bpos[t]) >= 0)
            ret = 2;
        y = _nmod_mat_multi_krylov_table_insert(Tb, res->bexp + t * r, res->bpos[t]);
        Tb->row[y] = t;
    }
    nmod_mat_init_set(Bc, res->B);
    if (!ret && nb > 0 && nmod_mat_rank(Bc) != nb)
        ret = 3;
    nmod_mat_clear(Bc);

    /* rows of the basis and of the minimal monomials from their divisor
       by the first variable */
    for (t = 0; t < nb + nl && !ret; t++)
    {
        const slong * ex = (t < nb) ? res->bexp + t * r : res->lexp + (t - nb) * r;
        slong pos = (t < nb) ? res->bpos[t] : res->lpos[t - nb], f = -1;

        for (k = 0; k < r; k++)
            if (ex[k] > 0)
            {
                f = k;
                break;
            }
        if (f < 0)
            _nmod_vec_set(nmod_mat_entry_ptr(Rows, t, 0), nmod_mat_entry_ptr(F, pos, 0), D);
        else
        {
            nmod_mat_t S, Ou;
            memcpy(e, ex, r * sizeof(slong));
            e[f]--;
            y = _nmod_mat_multi_krylov_table_find(Tb, e, pos);
            if (y < 0)
            {
                ret = 4;
                break;
            }
            nmod_mat_init(S, 1, D, F->mod.n);
            nmod_mat_init(Ou, 1, D, F->mod.n);
            _nmod_vec_set(nmod_mat_entry_ptr(S, 0, 0),
                          nmod_mat_entry_ptr(res->B, Tb->row[y], 0), D);
            nmod_mat_mul(Ou, S, M + f);
            _nmod_vec_set(nmod_mat_entry_ptr(Rows, t, 0), nmod_mat_entry_ptr(Ou, 0, 0), D);
            nmod_mat_clear(S);
            nmod_mat_clear(Ou);
        }
        if (t < nb && !_nmod_vec_equal(nmod_mat_entry_ptr(Rows, t, 0),
                                       nmod_mat_entry_ptr(res->B, t, 0), D))
            ret = 5;
    }

    /* closed under division; minimal monomials */
    for (t = 0; t < nb && !ret; t++)
        for (k = 0; k < r && !ret; k++)
        {
            memcpy(e, res->bexp + t * r, r * sizeof(slong));
            if (e[k] == 0)
                continue;
            e[k]--;
            if (_nmod_mat_multi_krylov_table_find(Tb, e, res->bpos[t]) < 0)
                ret = 6;
        }
    for (j = 0; j < nl && !ret; j++)
    {
        if (j > 0 && _nmod_mat_multi_krylov_order_cmp(O, res->lexp + (j - 1) * r,
                    res->lpos[j - 1], res->lexp + j * r, res->lpos[j]) >= 0)
            ret = 7;
        if (_nmod_mat_multi_krylov_table_find(Tb, res->lexp + j * r, res->lpos[j]) >= 0)
            ret = 8;
        _nmod_mat_multi_krylov_table_insert(Tl, res->lexp + j * r, res->lpos[j]);
    }
    for (k = 0; k < r; k++)
        e[k] = 0;
    for (j = 0; j < m && !ret; j++)
        if (_nmod_mat_multi_krylov_table_find(Tb, e, j) < 0)
        {
            ncand++;
            if (_nmod_mat_multi_krylov_table_find(Tl, e, j) < 0)
                ret = 9;
        }
    {
        _nmod_mat_multi_krylov_table_t Tc;
        _nmod_mat_multi_krylov_table_init(Tc, r);
        for (t = 0; t < nb && !ret; t++)
            for (k = 0; k < r && !ret; k++)
            {
                int ok = 1;
                memcpy(e, res->bexp + t * r, r * sizeof(slong));
                e[k]++;
                if (_nmod_mat_multi_krylov_table_find(Tb, e, res->bpos[t]) >= 0
                        || _nmod_mat_multi_krylov_table_find(Tc, e, res->bpos[t]) >= 0)
                    continue;
                for (l = 0; l < r && ok; l++)
                {
                    if (e[l] == 0)
                        continue;
                    e[l]--;
                    ok = (_nmod_mat_multi_krylov_table_find(Tb, e, res->bpos[t]) >= 0);
                    e[l]++;
                }
                if (!ok)
                    continue;
                _nmod_mat_multi_krylov_table_insert(Tc, e, res->bpos[t]);
                ncand++;
                if (_nmod_mat_multi_krylov_table_find(Tl, e, res->bpos[t]) < 0)
                    ret = 10;
            }
        _nmod_mat_multi_krylov_table_clear(Tc);
    }
    if (!ret && ncand != nl)
        ret = 11;

    /* R B = rows of the minimal monomials, R zero on larger monomials */
    if (!ret && nl > 0)
    {
        nmod_mat_t Tw;
        nmod_mat_init(Pr, nl, D, F->mod.n);
        if (nb > 0)
            nmod_mat_mul(Pr, res->R, res->B);
        nmod_mat_window_init(Tw, Rows, nb, 0, nb + nl, D);
        if (!nmod_mat_equal(Pr, Tw))
            ret = 12;
        nmod_mat_window_clear(Tw);
        nmod_mat_clear(Pr);
        for (j = 0; j < nl && !ret; j++)
            for (t = 0; t < nb; t++)
                if (nmod_mat_entry(res->R, j, t) != 0
                        && _nmod_mat_multi_krylov_order_cmp(O, res->bexp + t * r,
                            res->bpos[t], res->lexp + j * r, res->lpos[j]) > 0)
                    ret = 13;
    }

    _nmod_mat_multi_krylov_table_clear(Tb);
    _nmod_mat_multi_krylov_table_clear(Tl);
    nmod_mat_clear(Rows);
    flint_free(e);
    return ret;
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
