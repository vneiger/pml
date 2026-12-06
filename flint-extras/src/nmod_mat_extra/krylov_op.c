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
#include <flint/ulong_extras.h>
#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include "nmod_mat_extra/krylov_impl.h"

void
_nmod_mat_krylov_op_init_dense(_nmod_mat_krylov_op_t op, const nmod_mat_t M)
{
    if (M->r != M->c)
        flint_throw(FLINT_ERROR, "nmod_mat_krylov: M must be square\n");

    op->kind = _NMOD_MAT_KRYLOV_DENSE;
    op->D = M->r;
    op->mod = M->mod;
    op->M = M;
    op->logpow = -1;
    op->powruns = 0;
    op->mpdeg = M->r;
    op->predict = 1;
    op->nblocks = 0;
    op->eig = NULL;
    op->off = NULL;
    op->R = NULL;
    op->top = op->upos = op->usrc = NULL;
}

/* (eigenvalue, block size) */
typedef struct
{
    ulong e;
    slong t;
}
_krylov_block_struct;

static int
_krylov_block_cmp(const void * a, const void * b, void * data)
{
    ulong x = ((const _krylov_block_struct *) a)->e;
    ulong y = ((const _krylov_block_struct *) b)->e;

    (void) data;
    return (x > y) - (x < y);
}

/* degree of the minimal polynomial of the Jordan matrix: the sum, over
   the distinct eigenvalues, of their largest block size (eig == NULL: all
   eigenvalues zero) */
static slong
_krylov_jordan_minpoly_degree(nn_srcptr eig, const slong * off, slong nblocks)
{
    slong b, deg = 0, tmax;
    _krylov_block_struct * blk;

    if (nblocks == 0)
        return 0;

    if (eig == NULL)
    {
        for (b = 0; b < nblocks; b++)
            deg = FLINT_MAX(deg, off[b + 1] - off[b]);
        return deg;
    }

    blk = flint_malloc(nblocks * sizeof(_krylov_block_struct));
    for (b = 0; b < nblocks; b++)
    {
        blk[b].e = eig[b];
        blk[b].t = off[b + 1] - off[b];
    }
    flint_sort(blk, nblocks, sizeof(_krylov_block_struct),
               _krylov_block_cmp, NULL);

    tmax = blk[0].t;
    for (b = 1; b < nblocks; b++)
    {
        if (blk[b].e != blk[b - 1].e)
        {
            deg += tmax;
            tmax = 0;
        }
        tmax = FLINT_MAX(tmax, blk[b].t);
    }
    deg += tmax;

    flint_free(blk);
    return deg;
}

void
_nmod_mat_krylov_op_init_jordan(_nmod_mat_krylov_op_t op, nn_srcptr eig,
        const slong * sizes, slong nblocks, nmod_t mod)
{
    slong b;
    int all_zero = 1, all_one = 1;

    if (nblocks < 0)
        flint_throw(FLINT_ERROR,
            "nmod_mat_krylov: the number of Jordan blocks must be nonnegative\n");

    op->mod = mod;
    op->M = NULL;
    op->R = NULL;
    op->top = op->upos = op->usrc = NULL;
    op->logpow = 0;
    op->powruns = 0;
    op->predict = 1;
    op->nblocks = nblocks;
    op->off = flint_malloc((nblocks + 1) * sizeof(slong));
    op->off[0] = 0;

    for (b = 0; b < nblocks; b++)
    {
        slong t = (sizes == NULL) ? 1 : sizes[b];

        if (t <= 0)
            flint_throw(FLINT_ERROR,
                "nmod_mat_krylov: Jordan block sizes must be positive\n");

        op->off[b + 1] = op->off[b] + t;
        if (t != 1)
            all_one = 0;
    }

    op->D = op->off[nblocks];

    op->eig = NULL;

    if (eig != NULL && nblocks > 0)
    {
        op->eig = _nmod_vec_init(nblocks);
        for (b = 0; b < nblocks; b++)
        {
            op->eig[b] = (eig[b] < mod.n) ? eig[b] : n_mod2_preinv(eig[b], mod.n, mod.ninv);
            if (op->eig[b] != 0)
                all_zero = 0;
        }
    }

    op->mpdeg = _krylov_jordan_minpoly_degree(op->eig, op->off, nblocks);

    if (all_zero)
    {
        op->kind = _NMOD_MAT_KRYLOV_SHIFT;
        if (op->eig != NULL)
        {
            _nmod_vec_clear(op->eig);
            op->eig = NULL;
        }
        return;
    }

    op->kind = all_one ? _NMOD_MAT_KRYLOV_DIAGONAL : _NMOD_MAT_KRYLOV_JORDAN;
}

/*
    Mosaic companion kind. With the chain order (chain b at o_b, ...,
    o_b + d_b - 1 from bottom to top) and p(k) = perm[k], the top of chain
    b is p(o_b + d_b - 1), and for k not a top, (v M)[p(k + 1)] gets
    v[p(k)].
    The positions and R are validated by throws, since the public
    functions pass them from the user.
*/
void
_nmod_mat_krylov_op_init_mosaic_companion(_nmod_mat_krylov_op_t op,
        const nmod_mat_t R, const slong * sizes, slong nchains,
        const slong * perm)
{
    slong b, k, u, D, t = nchains;
    int contig = 1;

    if (nchains < 0)
        flint_throw(FLINT_ERROR,
            "nmod_mat_krylov: the number of chains must be nonnegative\n");

    op->kind = _NMOD_MAT_KRYLOV_MOSAIC_COMPANION;
    op->mod = R->mod;
    op->M = NULL;
    op->R = R;
    op->eig = NULL;
    op->logpow = 0;
    op->powruns = 0;
    op->predict = 1;
    op->nblocks = t;
    op->off = flint_malloc((t + 1) * sizeof(slong));
    op->off[0] = 0;

    for (b = 0; b < t; b++)
    {
        slong d = (sizes == NULL) ? 1 : sizes[b];

        if (d <= 0)
        {
            flint_free(op->off);
            flint_throw(FLINT_ERROR,
                "nmod_mat_krylov: chain sizes must be positive\n");
        }

        op->off[b + 1] = op->off[b] + d;
    }

    D = op->off[t];
    op->D = D;
    /* the minimal polynomial is not known */
    op->mpdeg = D;

    if (R->r != t || R->c != D)
    {
        flint_free(op->off);
        flint_throw(FLINT_ERROR,
            "nmod_mat_krylov: R must have one row per chain and as many "
            "columns as the sum of the chain sizes\n");
    }

    if (perm != NULL)
    {
        char * seen = flint_calloc(D + 1, 1);

        for (k = 0; k < D; k++)
        {
            if (perm[k] < 0 || perm[k] >= D || seen[perm[k]])
            {
                flint_free(seen);
                flint_free(op->off);
                flint_throw(FLINT_ERROR,
                    "nmod_mat_krylov: perm must be a permutation of "
                    "0, ..., D-1\n");
            }
            seen[perm[k]] = 1;
            if (perm[k] != k)
                contig = 0;
        }

        flint_free(seen);
    }

    /* top (t entries), then, if not contiguous, upos and usrc (D - t
       entries each) */
    op->top = flint_malloc(((contig ? 0 : 2 * (D - t)) + t + 1) * sizeof(slong));
    op->upos = op->usrc = NULL;

    for (b = 0; b < t; b++)
        op->top[b] = contig ? op->off[b + 1] - 1 : perm[op->off[b + 1] - 1];

    if (!contig)
    {
        op->upos = op->top + t;
        op->usrc = op->upos + (D - t);
        u = 0;
        for (b = 0; b < t; b++)
            for (k = op->off[b]; k < op->off[b + 1] - 1; k++)
            {
                op->upos[u] = perm[k + 1];
                op->usrc[u] = perm[k];
                u++;
            }
        FLINT_ASSERT(u == D - t);
    }
}

void
_nmod_mat_krylov_op_clear(_nmod_mat_krylov_op_t op)
{
    if (op->eig != NULL)
        _nmod_vec_clear(op->eig);
    if (op->off != NULL)
        flint_free(op->off);
    if (op->top != NULL)
        flint_free(op->top);
}

/*
    Mosaic companion kind, Out = In * M: the tops of the rows of In times
    R, then shiftdrop added. The product groups the c rows below
    2^GROUP_MAX_BITS and is done row by row above: synthetic measurements
    (dense random R, t <= 252, D about 1000, 2 shared vCPUs) gave a gain of
    1.1 to 6.8 per row from grouping at 30 bits, while at 60 bits products
    of 16 rows were 1.75 to 4.4 times slower per row than products of one
    row. Untuned (to be measured with the multivariate scheduler, step 5).
*/
#define KRYLOV_MOSAIC_GROUP_MAX_BITS 52

/* w += shiftdrop(v): contiguous chains, one shifted addition of the whole
   row, then the entries carried from a top to the next bottom removed */
static void
_krylov_mosaic_shiftdrop(nn_ptr w, nn_srcptr v,
        const _nmod_mat_krylov_op_struct * op)
{
    slong b, u, D = op->D, t = op->nblocks;

    if (op->upos == NULL)
    {
        if (D > 1)
            _nmod_vec_add(w + 1, w + 1, v, D - 1, op->mod);
        for (b = 1; b < t; b++)
            w[op->off[b]] = nmod_sub(w[op->off[b]], v[op->off[b] - 1], op->mod);
    }
    else
    {
        for (u = 0; u < D - t; u++)
            w[op->upos[u]] = nmod_add(w[op->upos[u]], v[op->usrc[u]], op->mod);
    }
}

/* w = v M for one row, w not aliased with v; tv is a workspace of t entries
   for the tops of v, whose product with R is written directly in w */
static void
_krylov_mosaic_apply_row(nn_ptr w, nn_srcptr v, nn_ptr tv,
        const _nmod_mat_krylov_op_struct * op)
{
    slong b;

    for (b = 0; b < op->nblocks; b++)
        tv[b] = v[op->top[b]];

    nmod_mat_nmod_vec_mul(w, tv, op->nblocks, op->R);
    _krylov_mosaic_shiftdrop(w, v, op);
}

static void
_krylov_op_apply_mosaic(nmod_mat_t Out, const nmod_mat_t In,
        const _nmod_mat_krylov_op_struct * op)
{
    slong c = In->r, t = op->nblocks, a;

    if (c > 1 && NMOD_BITS(op->mod) <= KRYLOV_MOSAIC_GROUP_MAX_BITS)
    {
        nmod_mat_t Top;

        nmod_mat_init(Top, c, t, op->mod.n);
        _nmod_mat_krylov_gather_cols(Top, In, op->top, c, t);
        nmod_mat_mul(Out, Top, op->R);
        nmod_mat_clear(Top);

        for (a = 0; a < c; a++)
            _krylov_mosaic_shiftdrop(nmod_mat_entry_ptr(Out, a, 0),
                    nmod_mat_entry_ptr(In, a, 0), op);
    }
    else
    {
        nn_ptr tv = _nmod_vec_init(t);

        for (a = 0; a < c; a++)
            _krylov_mosaic_apply_row(nmod_mat_entry_ptr(Out, a, 0),
                    nmod_mat_entry_ptr(In, a, 0), tv, op);

        _nmod_vec_clear(tv);
    }
}

void
_nmod_mat_krylov_op_apply(nmod_mat_t Out, const nmod_mat_t In,
        const _nmod_mat_krylov_op_t op)
{
    slong a;

    FLINT_ASSERT(Out->r == In->r && Out->c == op->D && In->c == op->D);
    FLINT_ASSERT(Out->mod.n == op->mod.n && In->mod.n == op->mod.n);

    if (In->r == 0 || op->D == 0)
        return;

    if (op->kind == _NMOD_MAT_KRYLOV_DENSE)
        nmod_mat_mul(Out, In, op->M);
    else if (op->kind == _NMOD_MAT_KRYLOV_MOSAIC_COMPANION)
        _krylov_op_apply_mosaic(Out, In, op);
    else
        for (a = 0; a < In->r; a++)
            _nmod_mat_krylov_op_apply_vec(nmod_mat_entry_ptr(Out, a, 0),
                    nmod_mat_entry_ptr(In, a, 0), op);
}

void
_nmod_mat_krylov_op_get_dense(nmod_mat_t M, const _nmod_mat_krylov_op_t op)
{
    nmod_mat_t I;

    FLINT_ASSERT(M->r == op->D && M->c == op->D);

    if (op->kind == _NMOD_MAT_KRYLOV_DENSE)
    {
        nmod_mat_set(M, op->M);
        return;
    }

    /* the rows of M are the images of the unit vectors */
    nmod_mat_init(I, op->D, op->D, op->mod.n);
    nmod_mat_one(I);
    _nmod_mat_krylov_op_apply(M, I, op);
    nmod_mat_clear(I);
}

void
_nmod_mat_krylov_op_apply_vec(nn_ptr out, nn_srcptr in,
        const _nmod_mat_krylov_op_t op)
{
    slong b, nb = op->nblocks;
    const slong * off = op->off;

    switch (op->kind)
    {
        case _NMOD_MAT_KRYLOV_SHIFT:
        case _NMOD_MAT_KRYLOV_JORDAN:
            /* within each block, shift the entries by one position:
               -> one shifted copy of the whole row, then the first entry of each
               block is set to zero (measured faster than one copy per block
               when the blocks are small) */
            if (op->D > 1)
                memcpy(out + 1, in, (op->D - 1) * sizeof(ulong));
            for (b = 0; b < nb; b++)
                out[off[b]] = 0;
            /* Jordan: the block times its eigenvalue added */
            if (op->kind == _NMOD_MAT_KRYLOV_JORDAN)
                for (b = 0; b < nb; b++)
                    _nmod_vec_scalar_addmul_nmod(out + off[b], in + off[b],
                            off[b + 1] - off[b], op->eig[b], op->mod);
            break;

        case _NMOD_MAT_KRYLOV_DIAGONAL:
            _nmod_vec_mul(out, op->eig, in, nb, op->mod);
            break;

        case _NMOD_MAT_KRYLOV_MOSAIC_COMPANION:
        {
            nn_ptr tv;

            if (op->D == 0)
                break;
            tv = _nmod_vec_init(nb);
            _krylov_mosaic_apply_row(out, in, tv, op);
            _nmod_vec_clear(tv);
            break;
        }

        default:
            flint_throw(FLINT_ERROR, "_nmod_mat_krylov_op_apply_vec: dense operator\n");
    }
}
