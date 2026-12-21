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
#include <flint/perm.h>
#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include "nmod_mat_extra/krylov_impl.h"
#include "nmod_poly_mat_relation_basis.h"
#include "krylov_test_utils.h"

/*
    The diagonal companion operator is checked against the mosaic companion
    operator of the same matrix (contiguous chains, Mtop with the top
    coefficients of block b on chain b): with the same mpdeg, the chunks
    are the same and all outputs coincide; with its own mpdeg (smaller if
    top is zero or all blocks are equal), the canonical outputs coincide.
*/

/* sizes of nb blocks summing to *D: all equal (D rounded down to a
   multiple of a random size), or random (all one a fifth of the time,
   one block a quarter of the time); returns nb */
static slong
_dcomp_rand_sizes(slong * sizes, slong * D, int equal, flint_rand_t state)
{
    slong nb, b, k;

    if (*D == 0)
        return 0;

    if (equal)
    {
        slong d = 1 + n_randint(state, *D);

        nb = *D / d;
        *D = nb * d;
        for (b = 0; b < nb; b++)
            sizes[b] = d;
        return nb;
    }

    if (n_randint(state, 5) == 0)
        nb = *D;
    else if (n_randint(state, 4) == 0)
        nb = 1;
    else
        nb = 1 + n_randint(state, *D);

    for (b = 0; b < nb; b++)
        sizes[b] = 1;
    for (k = nb; k < *D; k++)
        sizes[n_randint(state, nb)]++;

    return nb;
}

/* top (reduced): zero, sparse, random, or the same polynomial on all
   blocks if they have the same size (otherwise random) */
static void
_dcomp_rand_top(nn_ptr top, const slong * sizes, slong nb, slong D,
        nmod_t mod, flint_rand_t state)
{
    slong b, k;
    int same = 1, mode = n_randint(state, 5);

    for (b = 1; b < nb; b++)
        same = same && (sizes[b] == sizes[0]);

    _nmod_vec_zero(top, D);
    if (mode == 0)
        return;
    if (mode == 1)
    {
        for (k = 0; k < D; k++)
            if (n_randint(state, 6) == 0)
                top[k] = n_randint(state, mod.n);
        return;
    }
    if (mode == 2)
    {
        _nmod_vec_randtest(top, state, D, mod);
        return;
    }
    _nmod_vec_rand(top, state, D, mod);
    if (mode == 4 && same)
        for (b = 1; b < nb; b++)
            _nmod_vec_set(top + b * sizes[0], top, sizes[0]);
}

static void
_dcomp_rand_shift(slong * s, slong m, slong D, flint_rand_t state)
{
    slong i;
    int mode = n_randint(state, 6);

    for (i = 0; i < m; i++)
    {
        if (mode == 0)
            s[i] = 0;
        else if (mode == 1)
            s[i] = (slong) n_randint(state, 5) - 2;
        else if (mode == 2)
            s[i] = i * (D + 1);
        else if (mode == 3)
            s[i] = (m - i) * (D + 1);
        else if (mode == 4)
            s[i] = i;
        else
            s[i] = (slong) n_randint(state, 2000000) - 1000000;
    }
}

static void
_dcomp_rand_V(nmod_mat_t V, flint_rand_t state)
{
    slong i, m = V->r, D = V->c;

    switch (n_randint(state, 4))
    {
        case 0:
            nmod_mat_randtest(V, state);
            break;
        case 1:
            if (m > 0 && D > 0)
            {
                nmod_mat_randrank(V, state, n_randint(state, FLINT_MIN(m, D) + 1));
                nmod_mat_randops(V, state, n_randint(state, 2 * m * D + 1));
            }
            break;
        case 2:
            nmod_mat_zero(V);
            for (i = 0; i < m && D > 0; i++)
                nmod_mat_entry(V, i, n_randint(state, D)) = 1;
            break;
        default:
            nmod_mat_randfull(V, state);
            break;
    }
}

/* whether the leading r x c blocks of A and B are equal */
static int
_dcomp_equal_block(const nmod_mat_t A, const nmod_mat_t B, slong r, slong c)
{
    nmod_mat_t Aw, Bw;
    int res;

    nmod_mat_window_init(Aw, A, 0, 0, r, c);
    nmod_mat_window_init(Bw, B, 0, 0, r, c);
    res = nmod_mat_equal(Aw, Bw);
    nmod_mat_window_clear(Aw);
    nmod_mat_window_clear(Bw);

    return res;
}

/* the internal functions on op1 and op2 (same predict and mpdeg: all
   outputs coincide); returns 0 if they do, or the index of the failure */
static int
_dcomp_internal_all(const nmod_mat_t V, _nmod_mat_krylov_op_struct * op1,
        _nmod_mat_krylov_op_struct * op2, const slong * sh, const slong * dg,
        slong chunk, int lu)
{
    slong m = V->r, D = V->c, r1, r2, i, k;
    slong * rows1, * rows2, * exps1, * exps2, * dl1, * dl2;
    slong * piv1, * piv2, * bp1, * bp2;
    int ok1, ok2, res = 0;
    ulong p = V->mod.n;
    nmod_mat_t B1, B2, T1, T2, G1, G2, R1, R2;

    rows1 = flint_malloc(6 * (D + m + 1) * sizeof(slong));
    rows2 = rows1 + (D + m + 1);
    exps1 = rows2 + (D + m + 1);
    exps2 = exps1 + (D + m + 1);
    dl1 = exps2 + (D + m + 1);
    dl2 = dl1 + (D + m + 1);
    piv1 = flint_malloc(4 * (D + 1) * sizeof(slong));
    piv2 = piv1 + D + 1;
    bp1 = piv2 + D + 1;
    bp2 = bp1 + D + 1;
    nmod_mat_init(B1, D, D, p);
    nmod_mat_init(B2, D, D, p);
    nmod_mat_init(T1, m, D, p);
    nmod_mat_init(T2, m, D, p);
    nmod_mat_init(G1, D, D, p);
    nmod_mat_init(G2, D, D, p);
    nmod_mat_init(R1, m, D, p);
    nmod_mat_init(R2, m, D, p);

    /* basis, with all optional outputs */
    if (lu)
    {
        r1 = _nmod_mat_krylov_basis_iter_lu(B1, rows1, exps1, dl1, T1, G1, bp1,
                piv1, &ok1, V, op1, sh, dg, chunk);
        r2 = _nmod_mat_krylov_basis_iter_lu(B2, rows2, exps2, dl2, T2, G2, bp2,
                piv2, &ok2, V, op2, sh, dg, chunk);
    }
    else
    {
        r1 = _nmod_mat_krylov_basis_iter(B1, rows1, exps1, dl1, T1, G1, piv1,
                &ok1, V, op1, sh, dg, chunk);
        r2 = _nmod_mat_krylov_basis_iter(B2, rows2, exps2, dl2, T2, G2, piv2,
                &ok2, V, op2, sh, dg, chunk);
    }

    if (r1 != r2 || ok1 != ok2 || !_perm_equal(rows1, rows2, r1)
            || !_perm_equal(exps1, exps2, r1) || !_perm_equal(dl1, dl2, m)
            || !_perm_equal(piv1, piv2, r1)
            || !_dcomp_equal_block(B1, B2, r1, D)
            || !_dcomp_equal_block(G1, G2, r1, r1)
            || (lu && !_perm_equal(bp1, bp2, r1)))
        res = 1;

    /* T: rows defined when ok, or for the indices not exhausted */
    for (i = 0; i < m && !res; i++)
        if ((ok1 || dl1[i] <= FLINT_MIN(dg == NULL ? D : dg[i], D))
                && !_nmod_vec_equal(nmod_mat_entry_ptr(T1, i, 0),
                                    nmod_mat_entry_ptr(T2, i, 0), D))
            res = 2;

    /* kernel, three methods */
    for (k = 0; k < 3 && !res; k++)
    {
        r1 = _nmod_mat_krylov_kernel(R1, rows1, exps1, dl1, V, op1, sh, dg, chunk, k);
        r2 = _nmod_mat_krylov_kernel(R2, rows2, exps2, dl2, V, op2, sh, dg, chunk, k);
        if (r1 != r2 || (r1 >= 0 && (!_perm_equal(rows1, rows2, r1)
                        || !_perm_equal(exps1, exps2, r1)
                        || !_perm_equal(dl1, dl2, m)
                        || !_dcomp_equal_block(R1, R2, m, r1))))
            res = 3;
    }

    /* naive and doubling */
    if (!res)
    {
        r1 = _nmod_mat_krylov_basis_naive(B1, rows1, exps1, V, op1, sh, dg);
        r2 = _nmod_mat_krylov_basis_naive(B2, rows2, exps2, V, op2, sh, dg);
        if (r1 != r2 || !_perm_equal(rows1, rows2, r1)
                || !_perm_equal(exps1, exps2, r1)
                || !_dcomp_equal_block(B1, B2, r1, D))
            res = 4;
    }
    if (!res)
    {
        r1 = _nmod_mat_krylov_basis_doubling(B1, rows1, exps1, dl1, &ok1, V, op1, sh, dg);
        r2 = _nmod_mat_krylov_basis_doubling(B2, rows2, exps2, dl2, &ok2, V, op2, sh, dg);
        if (r1 != r2 || ok1 != ok2 || !_perm_equal(rows1, rows2, r1)
                || !_perm_equal(exps1, exps2, r1) || !_perm_equal(dl1, dl2, m)
                || !_dcomp_equal_block(B1, B2, r1, D))
            res = 5;
    }

    nmod_mat_clear(B1); nmod_mat_clear(B2);
    nmod_mat_clear(T1); nmod_mat_clear(T2);
    nmod_mat_clear(G1); nmod_mat_clear(G2);
    nmod_mat_clear(R1); nmod_mat_clear(R2);
    flint_free(rows1);
    flint_free(piv1);

    return res;
}

/* the internal functions on op1 and op2 (same predict, any mpdeg): the
   canonical outputs coincide; returns 0 if they do, or the index of the
   failure */
static int
_dcomp_internal_canonical(const nmod_mat_t V, _nmod_mat_krylov_op_struct * op1,
        _nmod_mat_krylov_op_struct * op2, const slong * sh, const slong * dg,
        slong chunk, int lu)
{
    slong m = V->r, D = V->c, r1, r2, k;
    slong * rows1, * rows2, * exps1, * exps2, * dl1, * dl2;
    int ok1, ok2, res = 0;
    ulong p = V->mod.n;
    nmod_mat_t B1, B2, R1, R2;

    rows1 = flint_malloc(6 * (D + m + 1) * sizeof(slong));
    rows2 = rows1 + (D + m + 1);
    exps1 = rows2 + (D + m + 1);
    exps2 = exps1 + (D + m + 1);
    dl1 = exps2 + (D + m + 1);
    dl2 = dl1 + (D + m + 1);
    nmod_mat_init(B1, D, D, p);
    nmod_mat_init(B2, D, D, p);
    nmod_mat_init(R1, m, D, p);
    nmod_mat_init(R2, m, D, p);

    if (lu)
    {
        r1 = _nmod_mat_krylov_basis_iter_lu(B1, rows1, exps1, dl1, NULL, NULL,
                NULL, NULL, &ok1, V, op1, sh, dg, chunk);
        r2 = _nmod_mat_krylov_basis_iter_lu(B2, rows2, exps2, dl2, NULL, NULL,
                NULL, NULL, &ok2, V, op2, sh, dg, chunk);
    }
    else
    {
        r1 = _nmod_mat_krylov_basis_iter(B1, rows1, exps1, dl1, NULL, NULL,
                NULL, &ok1, V, op1, sh, dg, chunk);
        r2 = _nmod_mat_krylov_basis_iter(B2, rows2, exps2, dl2, NULL, NULL,
                NULL, &ok2, V, op2, sh, dg, chunk);
    }

    /* without valid bounds, the profile depends on the chunks */
    if (ok1 != ok2 || (ok1 && (r1 != r2 || !_perm_equal(rows1, rows2, r1)
                    || !_perm_equal(exps1, exps2, r1)
                    || !_perm_equal(dl1, dl2, m)
                    || !_dcomp_equal_block(B1, B2, r1, D))))
        res = 1;

    for (k = 0; k < 3 && !res; k++)
    {
        r1 = _nmod_mat_krylov_kernel(R1, rows1, exps1, dl1, V, op1, sh, dg, chunk, k);
        r2 = _nmod_mat_krylov_kernel(R2, rows2, exps2, dl2, V, op2, sh, dg, chunk, k);
        if (r1 != r2 || (r1 >= 0 && (!_perm_equal(rows1, rows2, r1)
                        || !_perm_equal(exps1, exps2, r1)
                        || !_perm_equal(dl1, dl2, m)
                        || !_dcomp_equal_block(R1, R2, m, r1))))
            res = 2;
    }

    nmod_mat_clear(B1); nmod_mat_clear(B2);
    nmod_mat_clear(R1); nmod_mat_clear(R2);
    flint_free(rows1);

    return res;
}

TEST_FUNCTION_START(nmod_mat_krylov_diag_companion, state)
{
    slong iter;

    flint_set_throw(_mkt_throw);

    for (iter = 0; iter < 500 * flint_test_multiplier(); iter++)
    {
        slong D, m, nb, b, k, i, j, c, mpexp;
        ulong p;
        int all_one, ret;
        slong * sizes, * shift, * degrees;
        const slong * sz;
        nn_ptr top, topin;
        nn_srcptr tp;
        nmod_t mod;
        nmod_mat_t Mtop, M, Mc, V;
        _nmod_mat_krylov_op_t op, opc, opf;

        D = n_randint(state, 25);
        if (n_randint(state, 8) == 0)
            D = n_randint(state, 70);
        p = _mkt_prime(state);
        nmod_init(&mod, p);

        sizes = flint_malloc((D + 1) * sizeof(slong));
        nb = _dcomp_rand_sizes(sizes, &D, n_randint(state, 4) == 0, state);
        all_one = (nb == D);

        top = _nmod_vec_init(D + 1);
        topin = _nmod_vec_init(D + 1);
        _dcomp_rand_top(top, sizes, nb, D, mod, state);

        /* the input: unreduced entries now and then, NULL for zero */
        _nmod_vec_set(topin, top, D);
        if (p < (UWORD(1) << (FLINT_BITS - 1)) && n_randint(state, 4) == 0)
            for (k = 0; k < D; k++)
                if (n_randint(state, 2))
                    topin[k] += p;
        tp = (_nmod_vec_is_zero(top, D) && n_randint(state, 2)) ? NULL : topin;
        sz = (all_one && n_randint(state, 2)) ? NULL : sizes;

        /* the same matrix as a mosaic companion matrix */
        nmod_mat_init(Mtop, nb, D, p);
        for (b = 0, k = 0; b < nb; k += sizes[b], b++)
            _nmod_vec_set(nmod_mat_entry_ptr(Mtop, b, k), top + k, sizes[b]);

        _nmod_mat_krylov_op_init_diag_companion(op, tp, sz, nb, mod);
        _nmod_mat_krylov_op_init_mosaic_companion(opc, Mtop, sz, nb, NULL);

        /* expected mpdeg: max size if top is zero, the size if all blocks
           are equal, D otherwise */
        if (_nmod_vec_is_zero(top, D))
        {
            mpexp = 0;
            for (b = 0; b < nb; b++)
                mpexp = FLINT_MAX(mpexp, sizes[b]);
        }
        else
        {
            int equal = 1;

            for (b = 1; b < nb; b++)
                equal = equal && sizes[b] == sizes[0]
                        && _nmod_vec_equal(top + b * sizes[0], top, sizes[0]);
            mpexp = equal ? sizes[0] : D;
        }

        if (op->kind != _NMOD_MAT_KRYLOV_DIAG_COMPANION || op->D != D
                || op->nblocks != nb || op->mpdeg != mpexp
                || (op->eig == NULL) != _nmod_vec_is_zero(top, D)
                || (op->eig != NULL && !_nmod_vec_equal(op->eig, top, D)))
            TEST_FUNCTION_FAIL("init (D %wd, nb %wd, mpdeg %wd, expected %wd)\n",
                    D, nb, op->mpdeg, mpexp);

        /* the dense matrix, against the definition and against the
           mosaic companion operator */
        nmod_mat_init(M, D, D, p);
        nmod_mat_init(Mc, D, D, p);
        _nmod_mat_krylov_op_get_dense(M, op);
        _nmod_mat_krylov_op_get_dense(Mc, opc);
        if (!nmod_mat_equal(M, Mc))
            TEST_FUNCTION_FAIL("get_dense against mosaic companion\n");
        for (b = 0, k = 0; b < nb; k += sizes[b], b++)
        {
            for (i = k; i < k + sizes[b]; i++)
            {
                for (j = 0; j < D; j++)
                {
                    ulong want;

                    if (i + 1 < k + sizes[b])
                        want = (j == i + 1);
                    else
                        want = (j >= k && j < k + sizes[b]) ? top[j] : 0;

                    if (nmod_mat_entry(M, i, j) != want)
                        TEST_FUNCTION_FAIL("get_dense: row %wd, block %wd\n", i, b);
                }
            }
        }

        /* batch apply against the dense product and against apply_vec,
           in windows of larger matrices */
        {
            nmod_mat_t In, Out, Ref, BigI, BigO, Iw, Ow;
            slong c2 = n_randint(state, 12);

            nmod_mat_init(In, c2, D, p);
            nmod_mat_init(Ref, c2, D, p);
            nmod_mat_init(BigI, c2 + 2, D + 3, p);
            nmod_mat_init(BigO, c2 + 2, D + 3, p);
            nmod_mat_randtest(In, state);
            nmod_mat_randtest(BigO, state);
            nmod_mat_window_init(Iw, BigI, 1, 2, c2 + 1, D + 2);
            nmod_mat_window_init(Ow, BigO, 1, 1, c2 + 1, D + 1);
            nmod_mat_set(Iw, In);
            _nmod_mat_krylov_op_apply(Ow, Iw, op);
            nmod_mat_mul(Ref, In, M);
            if (!nmod_mat_equal(Ow, Ref))
                TEST_FUNCTION_FAIL("batch apply (D %wd, nb %wd, c %wd, p %wu)\n",
                        D, nb, c2, p);
            nmod_mat_init(Out, 1, D, p);
            for (i = 0; i < c2; i++)
            {
                _nmod_mat_krylov_op_apply_vec(nmod_mat_entry_ptr(Out, 0, 0),
                        nmod_mat_entry_ptr(In, i, 0), op);
                if (!_nmod_vec_equal(nmod_mat_entry_ptr(Out, 0, 0),
                            nmod_mat_entry_ptr(Ref, i, 0), D))
                    TEST_FUNCTION_FAIL("apply_vec\n");
            }
            nmod_mat_window_clear(Iw);
            nmod_mat_window_clear(Ow);
            nmod_mat_clear(In);
            nmod_mat_clear(Out);
            nmod_mat_clear(Ref);
            nmod_mat_clear(BigI);
            nmod_mat_clear(BigO);
        }

        /* internal functions: with the mpdeg of the mosaic companion
           operator (D), all outputs coincide; with its own, the canonical
           ones */
        m = n_randint(state, 8);
        if (n_randint(state, 4) == 0)
            m = n_randint(state, D + 5);
        nmod_mat_init(V, m, D, p);
        _dcomp_rand_V(V, state);
        shift = flint_malloc((m + 1) * sizeof(slong));
        degrees = flint_malloc((m + 1) * sizeof(slong));
        _dcomp_rand_shift(shift, m, D, state);
        for (i = 0; i < m; i++)
            degrees[i] = n_randint(state, D + 3);

        *opf = *op;
        opf->mpdeg = D;

        for (c = 0; c < 4; c++)
        {
            const slong * sh = n_randint(state, 4) ? shift : NULL;
            const slong * dg = n_randint(state, 3) ? NULL : degrees;
            slong chunk = (c == 0) ? 0 : 1 + n_randint(state, m + D + 3);
            int lu = n_randint(state, 2);

            op->predict = opf->predict = opc->predict = n_randint(state, 3);

            ret = _dcomp_internal_all(V, opf, opc, sh, dg, chunk, lu);
            if (ret)
                TEST_FUNCTION_FAIL("internal functions, mpdeg D (failure %d, D %wd, "
                        "nb %wd, m %wd, chunk %wd, lu %d, p %wu)\n",
                        ret, D, nb, m, chunk, lu, p);

            ret = _dcomp_internal_canonical(V, op, opc, sh, dg, chunk, lu);
            if (ret)
                TEST_FUNCTION_FAIL("internal functions, own mpdeg %wd (failure %d, "
                        "D %wd, nb %wd, m %wd, chunk %wd, lu %d, p %wu)\n",
                        op->mpdeg, ret, D, nb, m, chunk, lu, p);
        }

        /* public functions against the mosaic companion ones */
        {
            slong N, r1, r2, * dg = flint_malloc((m + 1) * sizeof(slong));
            slong * rw = flint_malloc(6 * (D + m + 1) * sizeof(slong));
            slong * dl = rw + 4 * (D + m + 1);
            nmod_mat_t K1, K2, B1, B2;
            nmod_poly_mat_t P1, P2;
            int res1, res2;

            for (i = 0; i < m; i++)
                dg[i] = n_randint(state, 4);
            N = _nmod_mat_krylov_nrows(m, dg);
            nmod_mat_init(K1, N, D, p);
            nmod_mat_init(K2, N, D, p);
            nmod_mat_krylov_matrix_diag_companion(K1, V, tp, sz, nb, shift, dg);
            nmod_mat_krylov_matrix_mosaic_companion(K2, V, Mtop, sz, nb, NULL, shift, dg);
            if (!nmod_mat_equal(K1, K2))
                TEST_FUNCTION_FAIL("public krylov_matrix\n");
            nmod_mat_clear(K1);
            nmod_mat_clear(K2);

            /* degree bounds: none, or random */
            for (i = 0; i < m; i++)
                dg[i] = n_randint(state, D + 3);

            for (c = 0; c < 2; c++)
            {
                const slong * dgc = (c == 0) ? NULL : dg;

                nmod_mat_init(K1, m, D, p);
                nmod_mat_init(K2, m, D, p);
                r1 = nmod_mat_krylov_kernel_diag_companion(K1, rw, rw + D, dl, V,
                        tp, sz, nb, shift, dgc);
                r2 = nmod_mat_krylov_kernel_mosaic_companion(K2, rw + 2 * D, rw + 3 * D,
                        dl + m, V, Mtop, sz, nb, NULL, shift, dgc);
                if (r1 != r2 || (c == 0 && r1 < 0)
                        || (r1 >= 0 && (!_perm_equal(rw, rw + 2 * D, r1)
                                || !_perm_equal(rw + D, rw + 3 * D, r1)
                                || !_perm_equal(dl, dl + m, m)
                                || !_dcomp_equal_block(K1, K2, m, r1))))
                    TEST_FUNCTION_FAIL("public kernel\n");
                nmod_mat_clear(K1);
                nmod_mat_clear(K2);

                /* the basis, if the bounds are valid (r2 >= 0) */
                nmod_mat_init(B1, D, D, p);
                nmod_mat_init(B2, D, D, p);
                if (r2 >= 0)
                {
                    r1 = nmod_mat_krylov_basis_diag_companion(B1, rw, rw + D, V,
                            tp, sz, nb, shift, dgc);
                    r2 = nmod_mat_krylov_basis_mosaic_companion(B2, rw + 2 * D,
                            rw + 3 * D, V, Mtop, sz, nb, NULL, shift, dgc);
                    if (r1 != r2 || !_perm_equal(rw, rw + 2 * D, r1)
                            || !_perm_equal(rw + D, rw + 3 * D, r1)
                            || !_dcomp_equal_block(B1, B2, r1, D))
                        TEST_FUNCTION_FAIL("public basis\n");
                }
                nmod_mat_clear(B1);
                nmod_mat_clear(B2);

                nmod_poly_mat_init(P1, m, m, p);
                nmod_poly_mat_init(P2, m, m, p);
                res1 = nmod_poly_mat_krylov_kernel_basis_diag_companion(P1, V, tp, sz,
                        nb, shift, dgc);
                res2 = nmod_poly_mat_krylov_kernel_basis_mosaic_companion(P2, V, Mtop,
                        sz, nb, NULL, shift, dgc);
                if (res1 != res2 || (c == 0 && !res1)
                        || (res1 && !nmod_poly_mat_equal(P1, P2)))
                    TEST_FUNCTION_FAIL("public polynomial kernel basis\n");
                nmod_poly_mat_clear(P1);
                nmod_poly_mat_clear(P2);
            }

            flint_free(dg);
            flint_free(rw);
        }

        /*
            Polynomial check: the kernel of the unit vectors at the bottoms
            of the blocks, with shift -d, has minimal degrees d and
            relations given by top: its basis is diag(f_b).
        */
        if (nb > 0)
        {
            nmod_mat_t U, Rr;
            nmod_poly_mat_t P, Q;
            slong * s2 = flint_malloc(nb * sizeof(slong));
            slong * rw = flint_malloc(2 * D * sizeof(slong));
            slong * dl = flint_malloc(nb * sizeof(slong));
            slong * off = flint_malloc((nb + 1) * sizeof(slong)), r;

            nmod_mat_init(U, nb, D, p);
            nmod_mat_init(Rr, nb, D, p);
            nmod_poly_mat_init(P, nb, nb, p);
            nmod_poly_mat_init(Q, nb, nb, p);
            off[0] = 0;
            for (b = 0; b < nb; b++)
            {
                nmod_poly_struct * f = nmod_poly_mat_entry(Q, b, b);

                off[b + 1] = off[b] + sizes[b];
                nmod_mat_entry(U, b, off[b]) = 1;
                s2[b] = -sizes[b];
                for (k = 0; k < sizes[b]; k++)
                    nmod_poly_set_coeff_ui(f, k, nmod_neg(top[off[b] + k], mod));
                nmod_poly_set_coeff_ui(f, sizes[b], 1);
            }

            r = _nmod_mat_krylov_kernel(Rr, rw, rw + D, dl, U, op, s2, NULL,
                    n_randint(state, D + 2), n_randint(state, 3));
            if (r != D || !_perm_equal(dl, sizes, nb))
                TEST_FUNCTION_FAIL("polynomial check: rank or minimal degrees\n");
            for (b = 0; b < nb; b++)
                for (k = 0; k < D; k++)
                    if (nmod_mat_entry(Rr, b, k) != ((rw[k] == b)
                                ? top[off[b] + rw[D + k]] : 0))
                        TEST_FUNCTION_FAIL("polynomial check: relations\n");

            if (!nmod_poly_mat_krylov_kernel_basis_diag_companion(P, U, tp, sz, nb,
                        s2, NULL) || !nmod_poly_mat_equal(P, Q))
                TEST_FUNCTION_FAIL("polynomial check: kernel basis\n");

            nmod_mat_clear(U);
            nmod_mat_clear(Rr);
            nmod_poly_mat_clear(P);
            nmod_poly_mat_clear(Q);
            flint_free(s2);
            flint_free(rw);
            flint_free(dl);
            flint_free(off);
        }

        /* exceptions: a size which is not positive (also for the Jordan
           init, which shares the block layout and must free what it
           allocated before throwing), a negative number of blocks,
           incompatible dimensions */
        if (n_randint(state, 8) == 0)
        {
            _nmod_mat_krylov_op_t opx;
            int thrown;

            if (nb > 0)
            {
                slong b0 = n_randint(state, nb), s0 = sizes[b0];

                sizes[b0] = -(slong) n_randint(state, 2);
                _MKT_CATCH(thrown, _nmod_mat_krylov_op_init_diag_companion(opx, top,
                            sizes, nb, mod));
                if (!thrown)
                    TEST_FUNCTION_FAIL("no exception for a size %wd\n", sizes[b0]);
                _MKT_CATCH(thrown, _nmod_mat_krylov_op_init_jordan(opx, top,
                            sizes, nb, mod));
                if (!thrown)
                    TEST_FUNCTION_FAIL("no exception for a Jordan block size %wd\n",
                            sizes[b0]);
                sizes[b0] = s0;
            }

            _MKT_CATCH(thrown, _nmod_mat_krylov_op_init_diag_companion(opx, top,
                        sizes, -1 - (slong) n_randint(state, 3), mod));
            if (!thrown)
                TEST_FUNCTION_FAIL("no exception for a negative number of blocks\n");

            if (nb > 0)
            {
                nmod_mat_t B1;

                nmod_mat_init(B1, D, D, p);
                _MKT_CATCH(thrown, nmod_mat_krylov_basis_diag_companion(B1, NULL, NULL,
                            V, tp, sz, nb - 1, shift, NULL));
                if (!thrown)
                    TEST_FUNCTION_FAIL("no exception for incompatible dimensions\n");
                nmod_mat_clear(B1);
            }
        }

        _nmod_mat_krylov_op_clear(op);
        _nmod_mat_krylov_op_clear(opc);
        nmod_mat_clear(Mtop);
        nmod_mat_clear(M);
        nmod_mat_clear(Mc);
        nmod_mat_clear(V);
        _nmod_vec_clear(top);
        _nmod_vec_clear(topin);
        flint_free(sizes);
        flint_free(shift);
        flint_free(degrees);
    }

    TEST_FUNCTION_END(state);
}
