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
#include <flint/long_extras.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include "nmod_mat_extra/multi_krylov_impl.h"

/*
    Multivariate Krylov kernels for structured operators (see
    nmod_mat_extra.h): the public functions build the operators of the
    variables (krylov_op.c) and F when it is implicit, then run the
    blocked iterative algorithm of multi_krylov.c with the relations. No
    D x D matrix is formed.
*/

/* ------------------------------------------------------------------ */
/* common part                                                        */
/* ------------------------------------------------------------------ */

/* the kernel for the operators ops[0..nvars) (arguments checked); returns
   0 if the operators do not commute (res unchanged), 1 otherwise */
static int
_kernel_ops(nmod_mat_multi_krylov_t res, const nmod_mat_t F,
        const _nmod_mat_krylov_op_struct * ops, slong nvars, ordering_t ord,
        module_ordering_t mord, const slong * shift)
{
    int commute;
    _nmod_mat_multi_krylov_order_t O;

    _nmod_mat_multi_krylov_order_init(O, ord, nvars, F->r, mord, shift);
    commute = _nmod_mat_multi_krylov_iter(res, F, ops, O, 1,
            _NMOD_MAT_KRYLOV_KERNEL_AUTO, 0, 1, NULL);
    _nmod_mat_multi_krylov_order_clear(O);

    return commute;
}

/* ------------------------------------------------------------------ */
/* local operators: points, staircases, points with multiplicities    */
/* ------------------------------------------------------------------ */

/*
    NOTE: points, staircases and points with multiplicities all use the
    local kind of operators (one kind instead of dedicated kinds; the
    measurements which support it are in krylov_impl.h: the generation of
    the rows is at most a few percent of the kernel); this choice may be
    revisited.

    The staircases are put in a table of monomials (multi_krylov_order.c),
    with the block as position and the index j of the exponent in exps as
    row; the pairs of operator k are the (j, j') with exponent(j') =
    exponent(j) + e_k in the same block. Closure under division is checked
    before the pairs are searched, so that the exponents are then less
    than D and e + e_k does not overflow.
*/
slong
_nmod_mat_multi_krylov_ops_init_local(_nmod_mat_krylov_op_struct * ops,
        slong nvars, const nmod_mat_struct * pts, const slong * exps,
        const slong * sizes, slong nblocks, nmod_t mod)
{
    slong D = 0, b, j, k, l, x, np;
    slong * blk, * src, * dst, * e;
    const char * err = NULL;
    _nmod_mat_multi_krylov_table_t T;

    FLINT_ASSERT(nvars >= 1 && nblocks >= 0);
    FLINT_ASSERT(pts == NULL || (pts->r == nvars && pts->c == nblocks
                                 && pts->mod.n == mod.n));

    for (b = 0; b < nblocks; b++)
    {
        slong t = (sizes == NULL) ? 1 : sizes[b];

        if (t <= 0)
            flint_throw(FLINT_ERROR,
                "nmod_mat_multi_krylov: block sizes must be positive\n");
        if (exps == NULL && t != 1)
            flint_throw(FLINT_ERROR,
                "nmod_mat_multi_krylov: the exponents of a block of size "
                "larger than one must be given\n");
        D += t;
    }

    if (exps != NULL)
        for (j = 0; j < D * nvars; j++)
            if (exps[j] < 0)
                flint_throw(FLINT_ERROR,
                    "nmod_mat_multi_krylov: negative exponent in a staircase\n");

    blk = flint_malloc((3 * D + 1) * sizeof(slong));
    src = blk + D;
    dst = src + D;
    e = flint_malloc((nvars + 1) * sizeof(slong));
    _nmod_mat_multi_krylov_table_init(T, nvars);

    for (b = 0, j = 0; b < nblocks; b++)
        for (l = 0; l < ((sizes == NULL) ? 1 : sizes[b]); l++)
            blk[j++] = b;

    if (exps != NULL)
    {
        for (j = 0; j < D && err == NULL; j++)
        {
            slong len = T->len;

            x = _nmod_mat_multi_krylov_table_insert(T, exps + j * nvars, blk[j]);
            if (x < len)
                err = "nmod_mat_multi_krylov: repeated exponent in a staircase\n";
            T->row[x] = j;
        }

        for (j = 0; j < D && err == NULL; j++)
            for (k = 0; k < nvars && err == NULL; k++)
            {
                if (exps[j * nvars + k] == 0)
                    continue;
                memcpy(e, exps + j * nvars, nvars * sizeof(slong));
                e[k]--;
                if (_nmod_mat_multi_krylov_table_find(T, e, blk[j]) < 0)
                    err = "nmod_mat_multi_krylov: a staircase is not closed "
                          "under division\n";
            }
    }

    for (k = 0; k < nvars && err == NULL; k++)
    {
        np = 0;
        if (exps != NULL)
            for (j = 0; j < D; j++)
            {
                memcpy(e, exps + j * nvars, nvars * sizeof(slong));
                e[k]++;
                x = _nmod_mat_multi_krylov_table_find(T, e, blk[j]);
                if (x >= 0)
                {
                    src[np] = j;
                    dst[np] = T->row[x];
                    np++;
                }
            }

        _nmod_mat_krylov_op_init_local(ops + k,
                (pts != NULL && nblocks > 0) ? nmod_mat_entry_ptr(pts, k, 0) : NULL,
                sizes, nblocks, src, dst, np, mod);
    }

    _nmod_mat_multi_krylov_table_clear(T);
    flint_free(blk);
    flint_free(e);

    if (err != NULL)
        flint_throw(FLINT_ERROR, err);

    return D;
}

/* checks, operators, kernel */
static void
_kernel_local(nmod_mat_multi_krylov_t res, const nmod_mat_t F,
        slong nvars, const nmod_mat_struct * pts, const slong * exps,
        const slong * sizes, slong nblocks, ordering_t ord,
        module_ordering_t mord, const slong * shift)
{
    slong k, D = 0, b;
    int commute;
    _nmod_mat_krylov_op_struct * ops;

    _nmod_mat_multi_krylov_check_order(nvars, ord, mord, shift, F->r);
    if (pts != NULL && pts->mod.n != F->mod.n)
        flint_throw(FLINT_ERROR,
            "nmod_mat_multi_krylov: the points and F must have the same modulus\n");
    for (b = 0; b < nblocks; b++)
    {
        if (sizes != NULL && sizes[b] <= 0)
            flint_throw(FLINT_ERROR,
                "nmod_mat_multi_krylov: block sizes must be positive\n");
        D += (sizes == NULL) ? 1 : sizes[b];
    }
    if (D != F->c)
        flint_throw(FLINT_ERROR,
            "nmod_mat_multi_krylov: F must have one column per functional\n");

    ops = flint_malloc(nvars * sizeof(_nmod_mat_krylov_op_struct));
    _nmod_mat_multi_krylov_ops_init_local(ops, nvars, pts, exps, sizes,
                                          nblocks, F->mod);
    commute = _kernel_ops(res, F, ops, nvars, ord, mord, shift);

    for (k = 0; k < nvars; k++)
        _nmod_mat_krylov_op_clear(ops + k);
    flint_free(ops);

    /* the local operators commute */
    FLINT_ASSERT(commute);
    (void) commute;
}

void
nmod_mat_multi_krylov_kernel_points(nmod_mat_multi_krylov_t res,
        const nmod_mat_t F, const nmod_mat_t pts, ordering_t ord,
        module_ordering_t mord, const slong * shift)
{
    if (pts->c != F->c)
        flint_throw(FLINT_ERROR,
            "nmod_mat_multi_krylov_kernel_points: pts and F must have the "
            "same number of columns\n");

    _kernel_local(res, F, pts->r, pts, NULL, NULL, pts->c, ord, mord, shift);
}

void
nmod_mat_multi_krylov_ideal_points(nmod_mat_multi_krylov_t res,
        const nmod_mat_t pts, ordering_t ord)
{
    slong j;
    nmod_mat_t F;

    nmod_mat_init(F, 1, pts->c, pts->mod.n);
    for (j = 0; j < pts->c; j++)
        nmod_mat_entry(F, 0, j) = 1;

    nmod_mat_multi_krylov_kernel_points(res, F, pts, ord, MOD_ORD_TOP, NULL);

    nmod_mat_clear(F);
}

void
nmod_mat_multi_krylov_kernel_staircase(nmod_mat_multi_krylov_t res,
        const nmod_mat_t F, const slong * exps, slong nvars, ordering_t ord,
        module_ordering_t mord, const slong * shift)
{
    slong D = F->c;

    /* one block at 0, none if D = 0 */
    _kernel_local(res, F, nvars, NULL, exps, &D, (D > 0) ? 1 : 0, ord,
                  mord, shift);
}

void
nmod_mat_multi_krylov_kernel_jordan(nmod_mat_multi_krylov_t res,
        const nmod_mat_t F, const nmod_mat_t pts, const slong * exps,
        const slong * sizes, ordering_t ord, module_ordering_t mord,
        const slong * shift)
{
    _kernel_local(res, F, pts->r, pts, exps, sizes, pts->c, ord, mord, shift);
}

/* F: one at the position of the exponent 0 of each block */
void
nmod_mat_multi_krylov_ideal_jordan(nmod_mat_multi_krylov_t res,
        const nmod_mat_t pts, const slong * exps, const slong * sizes,
        ordering_t ord)
{
    slong r = pts->r, nb = pts->c, D = 0, b, j, k, o;
    nmod_mat_t F;

    if (r < 1)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: nvars must be in [1, FLINT_BITS - 1]\n");
    for (b = 0; b < nb; b++)
    {
        if (sizes != NULL && sizes[b] <= 0)
            flint_throw(FLINT_ERROR,
                "nmod_mat_multi_krylov: block sizes must be positive\n");
        D += (sizes == NULL) ? 1 : sizes[b];
    }

    nmod_mat_init(F, 1, D, pts->mod.n);
    for (b = 0, o = 0; b < nb; b++)
    {
        slong t = (sizes == NULL) ? 1 : sizes[b];

        for (j = o; j < o + t; j++)
        {
            for (k = 0; k < r && (exps == NULL || exps[j * r + k] == 0); k++)
                ;
            if (k == r)
                break;
        }

        /* a nonempty staircase contains 0 */
        if (j == o + t)
        {
            nmod_mat_clear(F);
            flint_throw(FLINT_ERROR,
                "nmod_mat_multi_krylov: a staircase is not closed under division\n");
        }

        nmod_mat_entry(F, 0, j) = 1;
        o += t;
    }

    nmod_mat_multi_krylov_kernel_jordan(res, F, pts, exps, sizes, ord,
                                        MOD_ORD_TOP, NULL);

    nmod_mat_clear(F);
}

/* ------------------------------------------------------------------ */
/* Kronecker products I_d (x) N_k                                     */
/* ------------------------------------------------------------------ */

/* d, after checking that the N[k] are d x d with modulus n, and d^2 */
static slong
_kronecker_dim(slong * D, const nmod_mat_struct * N, slong nvars, ulong n)
{
    slong k, d = N[0].r;

    for (k = 0; k < nvars; k++)
    {
        if (N[k].r != d || N[k].c != d)
            flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: the matrices "
                        "N[k] must be square, of the same size\n");
        if (N[k].mod.n != n)
            flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: the matrices "
                        "N[k] and F must have the same modulus\n");
    }
    if (z_mul_checked(D, d, d))
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: overflow of d^2\n");

    return d;
}

/* checks and kernel, the value of _kernel_ops */
static int
_kernel_kronecker(nmod_mat_multi_krylov_t res, const nmod_mat_t F,
        const nmod_mat_struct * N, slong nvars, ordering_t ord,
        module_ordering_t mord, const slong * shift)
{
    slong k, D;
    int commute;
    _nmod_mat_krylov_op_struct * ops;

    _nmod_mat_multi_krylov_check_order(nvars, ord, mord, shift, F->r);
    _kronecker_dim(&D, N, nvars, F->mod.n);
    if (D != F->c)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: F must have d^2 "
                    "columns for d x d matrices N[k]\n");

    ops = flint_malloc(nvars * sizeof(_nmod_mat_krylov_op_struct));
    for (k = 0; k < nvars; k++)
        _nmod_mat_krylov_op_init_kronecker(ops + k, N + k);

    commute = _kernel_ops(res, F, ops, nvars, ord, mord, shift);

    for (k = 0; k < nvars; k++)
        _nmod_mat_krylov_op_clear(ops + k);
    flint_free(ops);

    return commute;
}

void
nmod_mat_multi_krylov_kernel_kronecker(nmod_mat_multi_krylov_t res,
        const nmod_mat_t F, const nmod_mat_struct * N, slong nvars,
        ordering_t ord, module_ordering_t mord, const slong * shift)
{
    if (!_kernel_kronecker(res, F, N, nvars, ord, mord, shift))
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: the matrices do not commute\n");
}

/* F = vec(I_d): the row of X^e is vec(N^e) */
void
nmod_mat_multi_krylov_ideal_kronecker(nmod_mat_multi_krylov_t res,
        const nmod_mat_struct * N, slong nvars, ordering_t ord)
{
    slong d, D, a;
    int commute;
    nmod_mat_t F;

    if (nvars < 1)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: nvars must be in [1, FLINT_BITS - 1]\n");
    d = _kronecker_dim(&D, N, nvars, N[0].mod.n);

    nmod_mat_init(F, 1, D, N[0].mod.n);
    for (a = 0; a < d; a++)
        nmod_mat_entry(F, 0, a * d + a) = 1;

    commute = _kernel_kronecker(res, F, N, nvars, ord, MOD_ORD_TOP, NULL);

    nmod_mat_clear(F);

    if (!commute)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: the matrices do not commute\n");
}
