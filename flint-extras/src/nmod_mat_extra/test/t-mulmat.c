/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include <flint/test_helpers.h>
#include <flint/perm.h>
#include <flint/nmod_mat.h>
#include "nmod_mat_extra/multi_krylov_impl.h"
#include "krylov_test_utils.h"

/*
    0 if Q is in canonical form for the basis of res and is the quotient:
    same basis, chains of the right shape, N_k B = B M_k for the dense
    matrices N_k of Q, F' B = F, and the N_k commute.
*/
static int
_mkt_verify_mulmat(const nmod_mat_mulmat_t Q, const nmod_mat_multi_krylov_t res,
        const nmod_mat_struct * M, const nmod_mat_t F)
{
    slong r = res->nvars, nb = res->rank, D = res->D, k;
    int ret = 0;
    nmod_mat_struct * N;
    nmod_mat_t A, B2;

    if (Q->nvars != r || Q->m != res->m || Q->D != nb)
        return 1;
    if ((nb > 0 && (memcmp(Q->exp, res->bexp, nb * r * sizeof(slong))
                    || memcmp(Q->pos, res->bpos, nb * sizeof(slong)))))
        return 2;

    N = flint_malloc(r * sizeof(nmod_mat_struct));
    for (k = 0; k < r; k++)
        nmod_mat_init(N + k, nb, nb, F->mod.n);
    nmod_mat_mulmat_get_dense(N, Q);

    nmod_mat_init(A, nb, D, F->mod.n);
    nmod_mat_init(B2, nb, D, F->mod.n);
    for (k = 0; k < r && !ret; k++)
    {
        nmod_mat_mul(A, N + k, res->B);
        nmod_mat_mul(B2, res->B, M + k);
        if (!nmod_mat_equal(A, B2))
            ret = 3;
    }
    nmod_mat_clear(A);
    nmod_mat_clear(B2);
    if (!ret)
    {
        nmod_mat_init(A, F->r, D, F->mod.n);
        nmod_mat_mul(A, Q->F, res->B);
        if (!nmod_mat_equal(A, F))
            ret = 4;
        nmod_mat_clear(A);
    }
    if (!ret && !_mkt_commute(N, r))
        ret = 5;

    for (k = 0; k < r; k++)
        nmod_mat_clear(N + k);
    flint_free(N);
    return ret;
}

/*
    Multiplication matrices in the monomial basis: by the border recurrence
    on the reduced Groebner basis in compact form, against the dense
    matrices (N_k B = B M_k, F' B = F, commutation); the public
    functions; the multiplication matrices as input
    (same order: same result with B = I; another order: same as from the
    dense matrices); round trip.
*/
TEST_FUNCTION_START(nmod_mat_mulmat, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        slong r, D, m, k, c, nb;
        int fam, st;
        module_ordering_t mord, mord2;
        ulong p;
        ordering_t ord, ord2;
        slong * shift, * shift2;
        nmod_mat_struct M[4];
        nmod_mat_t F, Id;
        _nmod_mat_krylov_op_struct ops[4];
        _nmod_mat_multi_krylov_order_t O;
        nmod_mat_multi_krylov_t ref, res, res2;
        nmod_mat_mulmat_t Q, Q2, Q3;

        r = 1 + n_randint(state, 4);
        D = 1 + n_randint(state, (r == 1) ? 30 : (r == 2) ? 20 : (r == 3) ? 12 : 8);
        if (n_randint(state, 30) == 0)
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

        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);
        _mkt_ops_dense(ops, M, r);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res);
        nmod_mat_multi_krylov_init(res2);
        nmod_mat_mulmat_init(Q);
        nmod_mat_mulmat_init(Q2);
        nmod_mat_mulmat_init(Q3);

        _nmod_mat_multi_krylov_iter(ref, F, ops, O, 1, 0, 0, 1, NULL);
        nb = ref->rank;

        /* by the recurrence */
        st = _nmod_mat_mulmat_set_staircase(Q, ref->lexp, ref->lpos,
                ref->nlm, O, F->mod);
        if (st != 1 || Q->D != nb || (nb > 0 && (memcmp(Q->exp, ref->bexp, nb * r * sizeof(slong))
                    || memcmp(Q->pos, ref->bpos, nb * sizeof(slong)))))
            TEST_FUNCTION_FAIL("set_staircase: %d, basis\n", st);
        _nmod_mat_mulmat_set_border(Q, ref->lexp, ref->lpos, ref->nlm, ref->R, O);
        if ((c = _mkt_verify_mulmat(Q, ref, M, F)))
            TEST_FUNCTION_FAIL("set_border: not the quotient (%d): r %wd D %wd m %wd "
                    "fam %d ord %d mord %d p %wu\n", c, r, D, m, fam, (int) ord, (int) mord, p);

        /* public */
        nmod_mat_multi_krylov_kernel_border(res, Q3, F, M, r, ord, mord, shift);
        if ((c = _mkt_cmp(res, ref, 1)) || !nmod_mat_mulmat_equal(Q, Q3))
            TEST_FUNCTION_FAIL("public kernel_border (%d)\n", c);

        /* Q as input, same order: same monomials and relations, B = I,
           same Q (also with Qout = Qin) */
        nmod_mat_init(Id, nb, nb, p);
        nmod_mat_one(Id);
        nmod_mat_multi_krylov_kernel_mulmat(res2, Q3, Q, ord, mord, shift);
        if (res2->rank != nb || res2->nlm != ref->nlm
                || (nb > 0 && memcmp(res2->bexp, ref->bexp, nb * r * sizeof(slong)))
                || memcmp(res2->lexp, ref->lexp, ref->nlm * r * sizeof(slong))
                || memcmp(res2->lpos, ref->lpos, ref->nlm * sizeof(slong))
                || !nmod_mat_equal(res2->B, Id) || !nmod_mat_equal(res2->R, ref->R)
                || !nmod_mat_mulmat_equal(Q, Q3))
            TEST_FUNCTION_FAIL("kernel_mulmat, same order\n");
        nmod_mat_multi_krylov_kernel_mulmat(res2, Q3, Q3, ord, mord, shift);
        if (!nmod_mat_mulmat_equal(Q, Q3))
            TEST_FUNCTION_FAIL("kernel_mulmat, Qout = Qin\n");

        /* another order: from Q as from the dense matrices; round trip */
        _mkt_rand_order(&ord2, &mord2, &shift2, r, m, state);
        nmod_mat_multi_krylov_kernel_border(ref, Q2, F, M, r, ord2, mord2, shift2);
        nmod_mat_multi_krylov_kernel_mulmat(res2, Q3, Q, ord2, mord2, shift2);
        if (res2->rank != ref->rank || res2->nlm != ref->nlm
                || (nb > 0 && memcmp(res2->bexp, ref->bexp, nb * r * sizeof(slong)))
                || memcmp(res2->lexp, ref->lexp, ref->nlm * r * sizeof(slong))
                || memcmp(res2->lpos, ref->lpos, ref->nlm * sizeof(slong))
                || !nmod_mat_equal(res2->R, ref->R) || !nmod_mat_mulmat_equal(Q2, Q3))
            TEST_FUNCTION_FAIL("kernel_mulmat, other order: r %wd D %wd m %wd fam %d "
                    "ord %d mord %d ord2 %d mord2 %d p %wu\n", r, D, m, fam, (int) ord,
                    (int) mord, (int) ord2, (int) mord2, p);
        nmod_mat_multi_krylov_kernel_mulmat(res2, Q3, Q3, ord, mord, shift);
        if (!nmod_mat_mulmat_equal(Q, Q3) || !nmod_mat_equal(res2->R, res->R))
            TEST_FUNCTION_FAIL("kernel_mulmat, round trip\n");

        nmod_mat_clear(Id);
        nmod_mat_mulmat_clear(Q);
        nmod_mat_mulmat_clear(Q2);
        nmod_mat_mulmat_clear(Q3);
        _mkt_ops_clear(ops, r);
        _nmod_mat_multi_krylov_order_clear(O);
        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res);
        nmod_mat_multi_krylov_clear(res2);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(F);
        flint_free(shift);
        flint_free(shift2);
    }

    TEST_FUNCTION_END(state);
}

/*
    Randomized commutation check: 1 on the multiplication matrices given
    by the kernel (they commute); after a random change of one entry of a
    top row, 0 at least once in 40 calls if the dense matrices do not
    commute (a wrong 1 has probability at most 1/p per call), 1 always if
    they still commute.
*/
TEST_FUNCTION_START(nmod_mat_mulmat_probably_commute, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        slong r, D, m, k, b, j, t, nzero;
        int fam, comm;
        module_ordering_t mord;
        ulong p;
        ordering_t ord;
        slong * shift;
        nmod_mat_struct M[4];
        nmod_mat_t F;
        nmod_mat_multi_krylov_t res;
        nmod_mat_mulmat_t Q;

        r = 1 + n_randint(state, 4);
        D = 1 + n_randint(state, (r <= 2) ? 20 : 10);
        m = 1 + n_randint(state, 3);
        fam = n_randint(state, MKT_NFAM);
        p = _mkt_prime(state);

        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        nmod_mat_init(F, m, D, p);
        _mkt_gen(M, F, fam, D, r, p, state);
        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        nmod_mat_multi_krylov_init(res);
        nmod_mat_mulmat_init(Q);

        nmod_mat_multi_krylov_kernel_border(res, Q, F, M, r, ord, mord, shift);
        for (t = 0; t < 4; t++)
            if (!nmod_mat_mulmat_probably_commute(Q, state))
                TEST_FUNCTION_FAIL("multiplication matrices of a quotient: 0\n");

        if (Q->D > 0)
        {
            nmod_mat_struct * N;

            /* change one entry of a top row */
            k = n_randint(state, r);
            b = n_randint(state, Q->nchains[k]);
            j = n_randint(state, Q->D);
            nmod_mat_entry(Q->Mtop + k, b, j) = nmod_add(nmod_mat_entry(Q->Mtop + k, b, j),
                    1 + n_randint(state, p - 1), Q->F->mod);

            N = flint_malloc(r * sizeof(nmod_mat_struct));
            for (k = 0; k < r; k++)
                nmod_mat_init(N + k, Q->D, Q->D, p);
            nmod_mat_mulmat_get_dense(N, Q);
            comm = _mkt_commute(N, r);
            for (k = 0; k < r; k++)
                nmod_mat_clear(N + k);
            flint_free(N);

            for (t = 0, nzero = 0; t < 40 && (comm || nzero == 0); t++)
                nzero += !nmod_mat_mulmat_probably_commute(Q, state);
            if (comm && nzero != 0)
                TEST_FUNCTION_FAIL("commuting matrices: 0\n");
            if (!comm && nzero == 0)
                TEST_FUNCTION_FAIL("matrices which do not commute: 1 in 40 calls "
                        "(r %wd D %wd p %wu)\n", r, Q->D, p);
        }

        nmod_mat_mulmat_clear(Q);
        nmod_mat_multi_krylov_clear(res);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(F);
        flint_free(shift);
    }

    TEST_FUNCTION_END(state);
}

/*
    The matrices of Q given as for
    nmod_mat_multi_krylov_kernel_mosaic_companion, not in canonical form:
    conjugated by a random permutation s of the D positions (position t of
    Q becomes s[t]), the chains of each variable listed in a random order.
    Sets Mtop (r matrices, nchains[k] x D, initialized here), sizes and
    perm (r * D entries each), G (m x D, the rows F of Q, initialized here)
    and, if N is not NULL, the dense matrices N[k] (D x D, initialized
    here), N[k][s[i], s[j]] = M_k[i, j].
*/
static void
_mkt_mosaic_conj(nmod_mat_struct * Mtop, slong * sizes, slong * perm,
        nmod_mat_t G, nmod_mat_struct * N, const nmod_mat_mulmat_t Q,
        flint_rand_t state)
{
    slong r = Q->nvars, D = Q->D, k, b, c, i, j, o;
    slong * s, * ch, * off;
    ulong n = Q->F->mod.n;

    s = flint_malloc((3 * D + 2) * sizeof(slong));
    ch = s + D;
    off = ch + D;
    _perm_randtest(s, D, state);

    nmod_mat_init(G, Q->m, D, n);
    for (i = 0; i < Q->m; i++)
        for (j = 0; j < D; j++)
            nmod_mat_entry(G, i, s[j]) = nmod_mat_entry(Q->F, i, j);

    if (N != NULL)
    {
        nmod_mat_struct * M = flint_malloc(r * sizeof(nmod_mat_struct));

        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, n);
        nmod_mat_mulmat_get_dense(M, Q);
        for (k = 0; k < r; k++)
        {
            nmod_mat_init(N + k, D, D, n);
            for (i = 0; i < D; i++)
                for (j = 0; j < D; j++)
                    nmod_mat_entry(N + k, s[i], s[j]) = nmod_mat_entry(M + k, i, j);
            nmod_mat_clear(M + k);
        }
        flint_free(M);
    }

    for (k = 0; k < r; k++)
    {
        slong nch = Q->nchains[k];
        const slong * qs = Q->sizes + k * D, * qp = Q->perm + k * D;

        /* off[b]: offset of the chain b of Q in qp */
        off[0] = 0;
        for (b = 0; b < nch; b++)
            off[b + 1] = off[b] + qs[b];
        _perm_randtest(ch, nch, state);

        nmod_mat_init(Mtop + k, nch, D, n);
        for (c = 0, o = 0; c < nch; c++)
        {
            /* the chain c of the output is the chain b = ch[c] of Q */
            b = ch[c];
            sizes[k * D + c] = qs[b];
            for (i = 0; i < qs[b]; i++)
                perm[k * D + o + i] = s[qp[off[b] + i]];
            o += qs[b];
            for (j = 0; j < D; j++)
                nmod_mat_entry(Mtop + k, c, s[j]) = nmod_mat_entry(Q->Mtop + k, b, j);
        }
    }

    flint_free(s);
}

/*
    Kernel for mosaic companion matrices given by their chains and top
    rows:
    - not in canonical form (_mkt_mosaic_conj, another order): same output
      as nmod_mat_multi_krylov_kernel_border on the dense matrices,
      including Q;
    - sizes and perm NULL (Mtop[k] = M_k, D chains of size one): same
      output as nmod_mat_multi_krylov_kernel;
    - nmod_mat_multi_krylov_kernel_mulmat: equal to the call on the fields
      of Qin, also when the output holds the input (Qout = Qin, or Q
      holding F, Mtop, sizes, nchains and perm);
    - r = 1, chains of a quotient not in canonical form, and half of the
      time random top rows and F: same output as
      nmod_mat_krylov_kernel_mosaic_companion on the same data, TOP with a
      shift against the same shift and POT against the Hermite shift
      i (D + 1) (see the documentation of nmod_mat_extra.h); sizes or perm
      NULL, half of the time, if the sizes are one or perm the identity.
*/
TEST_FUNCTION_START(nmod_mat_multi_krylov_kernel_mosaic_companion, state)
{
    slong iter;

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        slong r, D, m, k, c, Dq;
        int fam, wq;
        module_ordering_t mord, mord2;
        ulong p;
        ordering_t ord, ord2;
        slong * shift, * shift2, * sizes, * perm, * nch;
        nmod_mat_struct M[4], Mt[4], N[4];
        nmod_mat_t F, G;
        nmod_mat_multi_krylov_t ref, res, res2;
        nmod_mat_mulmat_t Q, Qc, Q2, Q3;

        r = 1 + n_randint(state, 4);
        D = 1 + n_randint(state, (r == 1) ? 30 : (r == 2) ? 20 : (r == 3) ? 12 : 8);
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

        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        _mkt_rand_order(&ord2, &mord2, &shift2, r, m, state);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res);
        nmod_mat_multi_krylov_init(res2);
        nmod_mat_mulmat_init(Q);
        nmod_mat_mulmat_init(Qc);
        nmod_mat_mulmat_init(Q2);
        nmod_mat_mulmat_init(Q3);

        /* Q (and a copy Qc) for the first order */
        nmod_mat_multi_krylov_kernel_border(ref, Q, F, M, r, ord, mord, shift);
        nmod_mat_multi_krylov_kernel_border(ref, Qc, F, M, r, ord, mord, shift);
        Dq = Q->D;

        /* not in canonical form, second order */
        sizes = flint_malloc((r * Dq + 1) * sizeof(slong));
        perm = flint_malloc((r * Dq + 1) * sizeof(slong));
        _mkt_mosaic_conj(Mt, sizes, perm, G, N, Q, state);
        wq = n_randint(state, 2);
        nmod_mat_multi_krylov_kernel_mosaic_companion(res, wq ? Q3 : NULL, G, Mt,
                sizes, Q->nchains, perm, r, ord2, mord2, shift2);
        nmod_mat_multi_krylov_kernel_border(ref, Q2, G, N, r, ord2, mord2, shift2);
        if ((c = _mkt_cmp(res, ref, 1)) || (wq && !nmod_mat_mulmat_equal(Q2, Q3)))
            TEST_FUNCTION_FAIL("not in canonical form (%d): r %wd D %wd m %wd fam %d "
                    "ord %d mord %d ord2 %d mord2 %d p %wu\n", c, r, Dq, m, fam,
                    (int) ord, (int) mord, (int) ord2, (int) mord2, p);
        for (k = 0; k < r; k++)
        {
            nmod_mat_clear(Mt + k);
            nmod_mat_clear(N + k);
        }
        nmod_mat_clear(G);
        flint_free(sizes);
        flint_free(perm);

        /* sizes and perm NULL: the dense matrices, as D chains of size one */
        nch = flint_malloc(r * sizeof(slong));
        for (k = 0; k < r; k++)
            nch[k] = D;
        nmod_mat_multi_krylov_kernel_mosaic_companion(res, NULL, F, M, NULL, nch,
                NULL, r, ord2, mord2, shift2);
        nmod_mat_multi_krylov_kernel(ref, F, M, r, ord2, mord2, shift2);
        if ((c = _mkt_cmp(res, ref, 1)))
            TEST_FUNCTION_FAIL("sizes and perm NULL (%d)\n", c);
        flint_free(nch);

        /* kernel_mulmat and the call on the fields of Qin, second order */
        nmod_mat_multi_krylov_kernel_mulmat(res, Q2, Q, ord2, mord2, shift2);
        nmod_mat_multi_krylov_kernel_mosaic_companion(res2, Q3, Q->F, Q->Mtop,
                Q->sizes, Q->nchains, Q->perm, Q->nvars, ord2, mord2, shift2);
        if ((c = _mkt_cmp(res, res2, 1)) || !nmod_mat_mulmat_equal(Q2, Q3))
            TEST_FUNCTION_FAIL("kernel_mulmat against the fields of Qin (%d)\n", c);
        nmod_mat_multi_krylov_kernel_mosaic_companion(res2, Qc, Qc->F, Qc->Mtop,
                Qc->sizes, Qc->nchains, Qc->perm, Qc->nvars, ord2, mord2, shift2);
        if ((c = _mkt_cmp(res, res2, 1)) || !nmod_mat_mulmat_equal(Q2, Qc))
            TEST_FUNCTION_FAIL("output Q holding the input (%d)\n", c);
        nmod_mat_multi_krylov_kernel_mulmat(res2, Q, Q, ord2, mord2, shift2);
        if ((c = _mkt_cmp(res, res2, 1)) || !nmod_mat_mulmat_equal(Q2, Q))
            TEST_FUNCTION_FAIL("kernel_mulmat, Qout = Qin (%d)\n", c);

        nmod_mat_mulmat_clear(Q);
        nmod_mat_mulmat_clear(Qc);
        nmod_mat_mulmat_clear(Q2);
        nmod_mat_mulmat_clear(Q3);
        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res);
        nmod_mat_multi_krylov_clear(res2);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(F);
        flint_free(shift);
        flint_free(shift2);
    }

    /* r = 1: against nmod_mat_krylov_kernel_mosaic_companion */
    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong D = n_randint(state, 30), m = 1 + n_randint(state, 4), Dq, i, j, t, rk;
        ulong p = _mkt_prime(state);
        ordering_t ord = n_randint(state, 2) ? ORD_LEX : ORD_DEGREVLEX;
        module_ordering_t mord = n_randint(state, 2) ? MOD_ORD_POT : MOD_ORD_TOP;
        int fam = n_randint(state, MKT_NFAM);
        slong * shift, * ush, * rows, * exps, * deltas, * sizes, * perm;
        nmod_mat_t M, F, G, R;
        nmod_mat_struct Mt[1];
        nmod_mat_multi_krylov_t res;
        nmod_mat_mulmat_t Q;

        if (n_randint(state, 5) == 0)
            m = D + 1 + n_randint(state, 3);
        nmod_mat_init(M, D, D, p);
        nmod_mat_init(F, m, D, p);
        _mkt_gen(M, F, fam, D, 1, p, state);
        if (n_randint(state, 3) == 0)
            _mkt_degenerate(M, F, 1, state);

        /* chains of a quotient, not in canonical form; then, half of the
           time, random top rows and rows F (any matrix for r = 1) */
        nmod_mat_multi_krylov_init(res);
        nmod_mat_mulmat_init(Q);
        nmod_mat_multi_krylov_kernel_border(res, Q, F, M, 1, ord, MOD_ORD_TOP, NULL);
        Dq = Q->D;
        sizes = flint_malloc((Dq + 1) * sizeof(slong));
        perm = flint_malloc((Dq + 1) * sizeof(slong));
        _mkt_mosaic_conj(Mt, sizes, perm, G, NULL, Q, state);
        if (n_randint(state, 2))
        {
            m = 1 + n_randint(state, 4);
            nmod_mat_clear(G);
            nmod_mat_init(G, m, Dq, p);
            nmod_mat_randtest(G, state);
            nmod_mat_randtest(Mt, state);
        }

        shift = flint_malloc(m * sizeof(slong));
        ush = flint_malloc(m * sizeof(slong));
        rows = flint_malloc((Dq + 1) * sizeof(slong));
        exps = flint_malloc((Dq + 1) * sizeof(slong));
        deltas = flint_malloc(m * sizeof(slong));
        nmod_mat_init(R, m, Dq, p);
        for (i = 0; i < m; i++)
        {
            shift[i] = n_randint(state, 4) ? n_randint(state, Dq + 2) : 0;
            ush[i] = (mord == MOD_ORD_POT) ? i * (Dq + 1) : shift[i];
        }

        /* NULL for chains of size one, or the identity, half of the time */
        for (t = 0; t < Q->nchains[0] && sizes[t] == 1; t++)
            ;
        if (t == Q->nchains[0] && n_randint(state, 2))
        {
            flint_free(sizes);
            sizes = NULL;
        }
        for (t = 0; t < Dq && perm[t] == t; t++)
            ;
        if (t == Dq && n_randint(state, 2))
        {
            flint_free(perm);
            perm = NULL;
        }

        nmod_mat_multi_krylov_kernel_mosaic_companion(res, NULL, G, Mt, sizes,
                Q->nchains, perm, 1, ord, mord,
                (mord == MOD_ORD_POT) ? NULL : shift);
        rk = nmod_mat_krylov_kernel_mosaic_companion(R, rows, exps, deltas, G, Mt,
                sizes, Q->nchains[0], perm, ush, NULL);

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
        nmod_mat_mulmat_clear(Q);
        nmod_mat_clear(Mt);
        nmod_mat_clear(M);
        nmod_mat_clear(F);
        nmod_mat_clear(G);
        nmod_mat_clear(R);
        flint_free(shift);
        flint_free(ush);
        flint_free(rows);
        flint_free(exps);
        flint_free(deltas);
        flint_free(sizes);
        flint_free(perm);
    }

    TEST_FUNCTION_END(state);
}

/*
    The pattern of _mkt_noncommuting_pattern (r >= 2 variables, D >= 5
    positions, m rows of F) as mosaic companion matrices in Q (initialized):
    X_0 has the chains (0, 3), (1), (2, 4), X_1 the chains (0, 1, 2), (3),
    (4), both the chains (t) for t >= 5, and X_k, k >= 2, D chains of size
    one; all the top rows are zero, and F = (c e_0, 0, ..., 0). The basis
    (exp, pos), not read by the kernel, is left zero.
*/
static void
_mkt_mulmat_pattern(nmod_mat_mulmat_t Q, slong r, slong m, slong D, ulong p,
        ulong c)
{
    slong k, t;

    Q->nvars = r;
    Q->m = m;
    Q->D = D;
    Q->exp = flint_calloc(D * r + 1, sizeof(slong));
    Q->pos = flint_calloc(D + 1, sizeof(slong));
    Q->nchains = flint_malloc((r + 1) * sizeof(slong));
    Q->sizes = flint_malloc((r * D + 1) * sizeof(slong));
    Q->perm = flint_malloc((r * D + 1) * sizeof(slong));
    Q->Mtop = flint_malloc(r * sizeof(nmod_mat_struct));
    for (k = 0; k < r; k++)
    {
        slong * sz = Q->sizes + k * D, * pm = Q->perm + k * D, nc = 0, o = 0;

        if (k == 0)
        {
            sz[nc++] = 2;
            pm[o++] = 0;
            pm[o++] = 3;
            sz[nc++] = 1;
            pm[o++] = 1;
            sz[nc++] = 2;
            pm[o++] = 2;
            pm[o++] = 4;
        }
        else if (k == 1)
        {
            sz[nc++] = 3;
            pm[o++] = 0;
            pm[o++] = 1;
            pm[o++] = 2;
            sz[nc++] = 1;
            pm[o++] = 3;
            sz[nc++] = 1;
            pm[o++] = 4;
        }
        for (t = (k <= 1) ? 5 : 0; t < D; t++)
        {
            sz[nc++] = 1;
            pm[o++] = t;
        }
        Q->nchains[k] = nc;
        nmod_mat_init(Q->Mtop + k, nc, D, p);
    }
    nmod_mat_clear(Q->F);
    nmod_mat_init(Q->F, m, D, p);
    nmod_mat_entry(Q->F, 0, 0) = c;
}

/*
    Multiplication matrices which may not commute, for a random order:
    those of a quotient (kernel_border on commuting matrices) with zero to
    three entries of their top rows changed, or the pattern
    (_mkt_mulmat_pattern, mostly for ORD_LEX). The iteration on their
    operators as in _mkt_check_iter. kernel_mulmat (Qout NULL, another
    one, or Qin) raises the exception of matrices which do not commute
    exactly when the iteration with its parameters returns 0, always for
    the pattern with ORD_LEX, with res and Qout unchanged, and otherwise
    gives the output of the iteration; kernel_mosaic_companion on the data
    conjugated by a random permutation (_mkt_mosaic_conj) does the same
    against the iteration on the conjugated dense matrices, with the same
    outcome. After an exception, the dense matrices do not commute and
    nmod_mat_mulmat_probably_commute returns 0 in at most 40 calls.
    Coverage required: both outcomes, on matrices which do not commute.
*/
TEST_FUNCTION_START(nmod_mat_multi_krylov_mulmat_noncommuting, state)
{
    slong iter, nzero = 0, none = 0, nthrown = 0, nret = 0;

    flint_set_throw(_mkt_throw);

    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        slong r, D, m, k, c, Dq, t, bch;
        int pat, comm, pattern, sd, sc, thrown, thrown2, bspec, nz;
        ulong p;
        ordering_t ord, ord2;
        module_ordering_t mord, mord2;
        slong * shift, * shift2, * sizes, * perm;
        nmod_mat_struct M[4], Mt[4], N[4];
        nmod_mat_t F, G;
        _nmod_mat_krylov_op_struct ops[4];
        _nmod_mat_multi_krylov_order_t O2;
        nmod_mat_multi_krylov_t ref, refc, res, old;
        nmod_mat_mulmat_t Q, Qtw, Qo;

        pat = (n_randint(state, 4) == 0);
        r = pat ? 2 + n_randint(state, 3) : 1 + n_randint(state, 4);
        D = pat ? 5 + n_randint(state, 4)
                : 1 + n_randint(state, (r == 1) ? 30 : (r == 2) ? 20 : (r == 3) ? 12 : 8);
        m = 1 + n_randint(state, 3);
        p = _mkt_prime(state);

        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        _mkt_rand_order(&ord2, &mord2, &shift2, r, m, state);
        if (pat && n_randint(state, 4) != 0)
        {
            ord2 = ORD_LEX;
            flint_free(shift2);
            shift2 = NULL;
        }
        pattern = (pat && ord2 == ORD_LEX && shift2 == NULL);
        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        nmod_mat_init(F, m, D, p);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(refc);
        nmod_mat_multi_krylov_init(res);
        nmod_mat_multi_krylov_init(old);
        nmod_mat_mulmat_init(Q);
        nmod_mat_mulmat_init(Qtw);
        nmod_mat_mulmat_init(Qo);

        /* Q and its twin Qtw */
        if (pat)
        {
            ulong cf = 1 + n_randint(state, p - 1);
            _mkt_mulmat_pattern(Q, r, m, D, p, cf);
            _mkt_mulmat_pattern(Qtw, r, m, D, p, cf);
        }
        else
        {
            _mkt_gen_noncommuting(M, F, 3, r, state);
            nmod_mat_multi_krylov_kernel_border(ref, Q, F, M, r, ord, mord, shift);
            nmod_mat_multi_krylov_kernel_border(ref, Qtw, F, M, r, ord, mord, shift);
            nz = (Q->D > 0) ? n_randint(state, 4) : 0;
            for (t = 0; t < nz; t++)
            {
                slong b, j;
                ulong a = 1 + n_randint(state, p - 1);

                k = n_randint(state, r);
                b = n_randint(state, Q->nchains[k]);
                j = n_randint(state, Q->D);
                nmod_mat_entry(Q->Mtop + k, b, j) = nmod_add(
                        nmod_mat_entry(Q->Mtop + k, b, j), a, Q->F->mod);
                nmod_mat_entry(Qtw->Mtop + k, b, j) = nmod_add(
                        nmod_mat_entry(Qtw->Mtop + k, b, j), a, Q->F->mod);
            }
        }
        Dq = Q->D;

        /* the conjugated data and dense matrices (N, G) */
        sizes = flint_malloc((r * Dq + 1) * sizeof(slong));
        perm = flint_malloc((r * Dq + 1) * sizeof(slong));
        _mkt_mosaic_conj(Mt, sizes, perm, G, N, Q, state);
        comm = _mkt_commute(N, r);
        if (pat && comm)
            TEST_FUNCTION_FAIL("pattern: the matrices commute\n");

        /* the iteration on the operators of Q */
        _nmod_mat_multi_krylov_order_init(O2, ord2, r, m, mord2, shift2);
        _nmod_mat_mulmat_ops_init(ops, Q);
        if ((c = _mkt_check_iter(&nzero, &none, &bch, &bspec, Q->F, ops, O2, comm, pattern)))
            TEST_FUNCTION_FAIL("iteration (%d): pattern %d r %wd D %wd m %wd p %wu "
                    "chunk %wd spec %d\n", c, pat, r, Dq, m, p, bch, bspec);
        sd = _nmod_mat_multi_krylov_iter(ref, Q->F, ops, O2, 1,
                _NMOD_MAT_KRYLOV_KERNEL_LU, 0, 1, NULL);
        _mkt_ops_clear(ops, r);
        if (pattern && sd != 0)
            TEST_FUNCTION_FAIL("pattern not detected with the default parameters\n");

        /* kernel_mulmat, Qout NULL, then Qo */
        for (c = 0; c < 2; c++)
        {
            _mkt_set(old, res);
            _MKT_CATCH(thrown, nmod_mat_multi_krylov_kernel_mulmat(res, (c == 0) ? NULL : Qo,
                        Q, ord2, mord2, shift2));
            if (thrown != !sd || (thrown && (!_mkt_commute_exception()
                            || !_mkt_same(res, old) || Qo->nvars != 0)))
                TEST_FUNCTION_FAIL("kernel_mulmat %d: exception %d, iteration %d\n",
                        c, thrown, sd);
            if (!thrown && (_mkt_cmp(res, ref, 1) || (c == 1 && Qo->D != ref->rank)))
                TEST_FUNCTION_FAIL("kernel_mulmat %d: not the output of the iteration\n", c);
        }

        /* kernel_mosaic_companion, conjugated data, against the dense
           matrices */
        _mkt_ops_dense(ops, N, r);
        sc = _nmod_mat_multi_krylov_iter(refc, G, ops, O2, 1,
                _NMOD_MAT_KRYLOV_KERNEL_LU, 0, 1, NULL);
        _mkt_ops_clear(ops, r);
        _mkt_set(old, res);
        _MKT_CATCH(thrown2, nmod_mat_multi_krylov_kernel_mosaic_companion(res, NULL, G, Mt,
                    sizes, Q->nchains, perm, r, ord2, mord2, shift2));
        if (sc != sd || thrown2 != !sc || (thrown2 && (!_mkt_commute_exception()
                        || !_mkt_same(res, old))))
            TEST_FUNCTION_FAIL("kernel_mosaic_companion: exception %d, iterations %d %d\n",
                    thrown2, sc, sd);
        if (!thrown2 && _mkt_cmp(res, refc, 1))
            TEST_FUNCTION_FAIL("kernel_mosaic_companion: not the output of the iteration\n");

        /* Qout = Qin */
        _MKT_CATCH(thrown, nmod_mat_multi_krylov_kernel_mulmat(res, Q, Q, ord2, mord2, shift2));
        if (thrown != !sd || (thrown && !nmod_mat_mulmat_equal(Q, Qtw))
                || (!thrown && (_mkt_cmp(res, ref, 1) || Q->D != ref->rank)))
            TEST_FUNCTION_FAIL("kernel_mulmat, Qout = Qin: exception %d, iteration %d\n",
                    thrown, sd);

        if (thrown)
        {
            for (t = 0; t < 40 && nmod_mat_mulmat_probably_commute(Qtw, state); t++)
                ;
            if (comm || t == 40)
                TEST_FUNCTION_FAIL("exception for matrices which commute (%d) or "
                        "probably_commute 1 in 40 calls\n", comm);
        }
        nthrown += thrown;
        nret += (!thrown && !comm);

        for (k = 0; k < r; k++)
        {
            nmod_mat_clear(Mt + k);
            nmod_mat_clear(N + k);
            nmod_mat_clear(M + k);
        }
        nmod_mat_clear(G);
        nmod_mat_clear(F);
        flint_free(sizes);
        flint_free(perm);
        _nmod_mat_multi_krylov_order_clear(O2);
        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(refc);
        nmod_mat_multi_krylov_clear(res);
        nmod_mat_multi_krylov_clear(old);
        nmod_mat_mulmat_clear(Q);
        nmod_mat_mulmat_clear(Qtw);
        nmod_mat_mulmat_clear(Qo);
        flint_free(shift);
        flint_free(shift2);
    }

    if (nzero == 0 || none == 0 || nthrown == 0 || nret == 0)
        TEST_FUNCTION_FAIL("coverage: iteration 0/1 %wd/%wd, kernel_mulmat "
                "exception/return %wd/%wd\n", nzero, none, nthrown, nret);

    TEST_FUNCTION_END(state);
}

/*
    v: a random row of D entries: zero, a unit vector, sparse (a few
    random entries) or dense, with probabilities 1/8, 1/4, 1/4, 3/8
*/
static void
_mkt_rand_row(nn_ptr v, slong D, nmod_t mod, flint_rand_t state)
{
    slong j, c = n_randint(state, 8);

    _nmod_vec_zero(v, D);
    if (D == 0 || c == 0)
        return;
    if (c <= 2)
        v[n_randint(state, D)] = 1 + n_randint(state, mod.n - 1);
    else if (c <= 4)
        for (j = n_randint(state, 4); j >= 0; j--)
            v[n_randint(state, D)] = n_randint(state, mod.n);
    else
        _nmod_vec_rand(v, state, D, mod);
}

/*
    Top rows on demand (_nmod_mat_mulmat_lazy_init), against the eager
    matrices (_nmod_mat_mulmat_set_border) built from the same compact form
    (lexp, lpos, N): the reduced Groebner basis of the kernel of random
    commuting matrices, or the same with N perturbed in a random entry
    below the leading monomial of its row (not a Groebner basis: the
    matrices may not commute; the recurrence still gives the same rows).
    F equal; products of random rows (zero, unit, sparse, dense) and of
    batches of them, by random variables in a random order, equal to
    those of the eager operators (single row, batch, and the row of a
    batch through _nmod_mat_krylov_op_apply_vec); the kernel for another
    random order (_nmod_mat_multi_krylov_iter, the two methods) on the
    lazy operators: the same value as on the eager operators (0 if it
    finds that the matrices do not commute), and if 1 the same output;
    after _nmod_mat_mulmat_lazy_fill, the top rows equal to Mtop,
    each normal form of the border formed once (nread + nrec = number of
    monomials of the border).
*/
TEST_FUNCTION_START(nmod_mat_mulmat_lazy, state)
{
    slong iter, nrec_tot = 0, nfull_part = 0;

    for (iter = 0; iter < 300 * flint_test_multiplier(); iter++)
    {
        slong r, D, m, k, c, nb, t, j, u, a;
        int fam, perturb, round, s1, s2;
        module_ordering_t mord, mord2;
        ulong p;
        ordering_t ord, ord2;
        slong * shift, * shift2;
        nmod_mat_struct M[4];
        nmod_mat_t F, N, V, W1, W2;
        nn_ptr v, w1, w2;
        _nmod_mat_krylov_op_struct ops[4], eops[4];
        _nmod_mat_multi_krylov_order_t O, O2;
        nmod_mat_multi_krylov_t ref, res1, res2;
        nmod_mat_mulmat_t Q1, Q2;
        _nmod_mat_mulmat_lazy_t L;

        r = 1 + n_randint(state, 4);
        D = 1 + n_randint(state, (r == 1) ? 40 : (r == 2) ? 30 : (r == 3) ? 16 : 10);
        if (n_randint(state, 30) == 0)
            D = 1;
        m = 1 + n_randint(state, 3);
        fam = n_randint(state, MKT_NFAM);
        p = _mkt_prime(state);
        perturb = (n_randint(state, 3) == 0);

        for (k = 0; k < r; k++)
            nmod_mat_init(M + k, D, D, p);
        nmod_mat_init(F, m, D, p);
        _mkt_gen(M, F, fam, D, r, p, state);
        if (n_randint(state, 3) == 0)
            _mkt_degenerate(M, F, r, state);

        _mkt_rand_order(&ord, &mord, &shift, r, m, state);
        _mkt_rand_order(&ord2, &mord2, &shift2, r, m, state);
        _nmod_mat_multi_krylov_order_init(O, ord, r, m, mord, shift);
        _nmod_mat_multi_krylov_order_init(O2, ord2, r, m, mord2, shift2);
        _mkt_ops_dense(ops, M, r);
        nmod_mat_multi_krylov_init(ref);
        nmod_mat_multi_krylov_init(res1);
        nmod_mat_multi_krylov_init(res2);
        nmod_mat_mulmat_init(Q1);
        nmod_mat_mulmat_init(Q2);

        _nmod_mat_multi_krylov_iter(ref, F, ops, O, 1, 0, 0, 1, NULL);
        _mkt_ops_clear(ops, r);
        nb = ref->rank;
        nmod_mat_init_set(N, ref->R);

        /* not a Groebner basis: N[j, t] changed for a basis monomial t
           smaller than the leading monomial j */
        if (perturb && ref->nlm > 0 && nb > 0)
        {
            j = n_randint(state, ref->nlm);
            for (u = 0, t = -1; u < 4 * nb && t < 0; u++)
            {
                slong tt = n_randint(state, nb);
                if (_nmod_mat_multi_krylov_order_cmp(O, ref->bexp + tt * r, ref->bpos[tt],
                            ref->lexp + j * r, ref->lpos[j]) < 0)
                    t = tt;
            }
            if (t >= 0)
                nmod_mat_entry(N, j, t) = nmod_add(nmod_mat_entry(N, j, t),
                        1 + n_randint(state, p - 1), N->mod);
        }

        /* eager and lazy */
        if (_nmod_mat_mulmat_set_staircase(Q1, ref->lexp, ref->lpos, ref->nlm, O, F->mod) != 1
                || _nmod_mat_mulmat_set_staircase(Q2, ref->lexp, ref->lpos, ref->nlm, O, F->mod) != 1)
            TEST_FUNCTION_FAIL("set_staircase\n");
        _nmod_mat_mulmat_set_border(Q1, ref->lexp, ref->lpos, ref->nlm, N, O);
        _nmod_mat_mulmat_ops_init(eops, Q1);

        for (round = 0; round < 3; round++)
        {
            _nmod_mat_mulmat_lazy_init(L, Q2, ref->lexp, ref->lpos, ref->nlm, N);
            if (!nmod_mat_equal(Q1->F, Q2->F))
                TEST_FUNCTION_FAIL("F\n");
            for (k = 0; k < r; k++)
                if (L->ops[k].kind != _NMOD_MAT_KRYLOV_MOSAIC_COMPANION_LAZY
                        || L->ops[k].D != nb || L->ops[k].nblocks != Q1->nchains[k]
                        || !_nmod_mat_krylov_op_batch(L->ops + k))
                    TEST_FUNCTION_FAIL("lazy operators\n");

            if (round == 0)
            {
                /* products in a random order */
                v = _nmod_vec_init(3 * nb + 1);
                w1 = v + nb;
                w2 = w1 + nb;
                for (u = 0; u < 4 * r + 8; u++)
                {
                    k = n_randint(state, r);
                    if (n_randint(state, 2))
                    {
                        _mkt_rand_row(v, nb, F->mod, state);
                        _nmod_mat_krylov_op_apply_vec(w1, v, eops + k);
                        _nmod_mat_krylov_op_apply_vec(w2, v, L->ops + k);
                        if (!_nmod_vec_equal(w1, w2, nb))
                            TEST_FUNCTION_FAIL("apply_vec: r %wd D %wd m %wd fam %d k %wd "
                                    "perturb %d p %wu\n", r, nb, m, fam, k, perturb, p);
                    }
                    else
                    {
                        c = 1 + n_randint(state, 6);
                        nmod_mat_init(V, c, nb, p);
                        nmod_mat_init(W1, c, nb, p);
                        nmod_mat_init(W2, c, nb, p);
                        for (a = 0; a < c; a++)
                            _mkt_rand_row(nmod_mat_entry_ptr(V, a, 0), nb, F->mod, state);
                        _nmod_mat_krylov_op_apply(W1, V, eops + k);
                        _nmod_mat_krylov_op_apply(W2, V, L->ops + k);
                        if (!nmod_mat_equal(W1, W2))
                            TEST_FUNCTION_FAIL("apply: r %wd D %wd m %wd fam %d k %wd c %wd "
                                    "perturb %d p %wu\n", r, nb, m, fam, k, c, perturb, p);
                        if (nb > 0)
                        {
                            a = n_randint(state, c);
                            _nmod_mat_krylov_op_apply_vec(w2, nmod_mat_entry_ptr(V, a, 0), L->ops + k);
                            if (!_nmod_vec_equal(nmod_mat_entry_ptr(W1, a, 0), w2, nb))
                                TEST_FUNCTION_FAIL("apply_vec after apply\n");
                        }
                        nmod_mat_clear(V);
                        nmod_mat_clear(W1);
                        nmod_mat_clear(W2);
                    }
                }
                _nmod_vec_clear(v);
                for (k = 0; k < r; k++)
                    nfull_part += (L->ops[k].R == NULL && L->nrec > 0);
                nrec_tot += L->nrec;
            }
            else
            {
                /* the kernel for another order: the same value (0 if the
                   matrices are found not to commute) and output */
                s1 = _nmod_mat_multi_krylov_iter(res1, Q1->F, eops, O2, 1, round, 0, 1, NULL);
                s2 = _nmod_mat_multi_krylov_iter(res2, Q2->F, L->ops, O2, 1, round, 0, 1, NULL);
                c = 0;
                if (s1 != s2 || (s1 == 1 && (c = _mkt_cmp(res1, res2, 1))))
                    TEST_FUNCTION_FAIL("kernel (%d, values %d %d): r %wd D %wd m %wd fam %d "
                            "ord %d mord %d p %wu method %d perturb %d\n", c, s1, s2, r, nb, m,
                            fam, (int) ord2, (int) mord2, p, round, perturb);
                nrec_tot += L->nrec;
            }

            /* all the top rows */
            _nmod_mat_mulmat_lazy_fill(L);
            for (k = 0; k < r; k++)
                if (L->ops[k].R == NULL || !nmod_mat_equal(L->ops[k].R, Q1->Mtop + k))
                    TEST_FUNCTION_FAIL("lazy_fill: top rows of X_%wd (r %wd D %wd m %wd fam %d "
                            "perturb %d p %wu)\n", k, r, nb, m, fam, perturb, p);
            if (L->nread + L->nrec != L->nbd || L->nfull > r)
                TEST_FUNCTION_FAIL("lazy_fill: %wd + %wd normal forms for %wd monomials\n",
                        L->nread, L->nrec, L->nbd);
            _nmod_mat_mulmat_lazy_clear(L);
        }

        for (k = 0; k < r; k++)
            _nmod_mat_krylov_op_clear(eops + k);
        nmod_mat_clear(N);
        nmod_mat_mulmat_clear(Q1);
        nmod_mat_mulmat_clear(Q2);
        _nmod_mat_multi_krylov_order_clear(O);
        _nmod_mat_multi_krylov_order_clear(O2);
        nmod_mat_multi_krylov_clear(ref);
        nmod_mat_multi_krylov_clear(res1);
        nmod_mat_multi_krylov_clear(res2);
        for (k = 0; k < r; k++)
            nmod_mat_clear(M + k);
        nmod_mat_clear(F);
        flint_free(shift);
        flint_free(shift2);
    }

    /* the recurrence was used, with variables left partial */
    if (nrec_tot == 0 || nfull_part == 0)
        TEST_FUNCTION_FAIL("coverage: %wd normal forms by the recurrence, %wd "
                "partial variables with the recurrence\n", nrec_tot, nfull_part);

    TEST_FUNCTION_END(state);
}
