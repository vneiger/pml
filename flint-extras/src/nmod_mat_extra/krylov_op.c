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
    op->nruns = 0;
    op->run = NULL;
    op->trow = NULL;
    op->lazy = NULL;
    op->prepare = NULL;
    op->lazyvar = 0;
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
    op->nruns = 0;
    op->run = NULL;
    op->trow = NULL;
    op->lazy = NULL;
    op->prepare = NULL;
    op->lazyvar = 0;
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
    Mosaic companion kinds. With the chain order (chain b at o_b, ...,
    o_b + d_b - 1 from bottom to top) and p(k) = perm[k], the top of chain
    b is p(o_b + d_b - 1), and for k not a top, (v M)[p(k + 1)] gets
    v[p(k)].
    The positions and R are validated by throws, since the public
    functions pass them from the user.

    _krylov_mosaic_chains sets the fields of the chains (nblocks, off, D,
    mpdeg, top, upos, usrc) of both kinds, checking the dimensions of R if
    R is not NULL; the other fields are set by the caller.
*/
static void
_krylov_mosaic_chains(_nmod_mat_krylov_op_struct * op,
        const nmod_mat_struct * R, const slong * sizes, slong nchains,
        const slong * perm)
{
    slong b, k, u, D, t = nchains;
    int contig = 1;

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

    if (R != NULL && (R->r != t || R->c != D))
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
_nmod_mat_krylov_op_init_mosaic_companion(_nmod_mat_krylov_op_t op,
        const nmod_mat_t R, const slong * sizes, slong nchains,
        const slong * perm)
{
    if (nchains < 0)
        flint_throw(FLINT_ERROR,
            "nmod_mat_krylov: the number of chains must be nonnegative\n");

    op->kind = _NMOD_MAT_KRYLOV_MOSAIC_COMPANION;
    op->mod = R->mod;
    op->M = NULL;
    op->R = R;
    op->eig = NULL;
    op->nruns = 0;
    op->run = NULL;
    op->trow = NULL;
    op->lazy = NULL;
    op->prepare = NULL;
    op->lazyvar = 0;
    op->logpow = 0;
    op->powruns = 0;
    op->predict = 1;
    _krylov_mosaic_chains(op, R, sizes, nchains, perm);
}

void
_nmod_mat_krylov_op_init_mosaic_companion_lazy(_nmod_mat_krylov_op_t op,
        const slong * sizes, slong nchains, const slong * perm, nmod_t mod,
        nn_srcptr * trow, void * lazy,
        void (* prepare)(void * lazy, slong var, const nmod_mat_struct * In),
        slong var)
{
    if (nchains < 0)
        flint_throw(FLINT_ERROR,
            "nmod_mat_krylov: the number of chains must be nonnegative\n");

    op->kind = _NMOD_MAT_KRYLOV_MOSAIC_COMPANION_LAZY;
    op->mod = mod;
    op->M = NULL;
    op->R = NULL;
    op->eig = NULL;
    op->nruns = 0;
    op->run = NULL;
    op->trow = trow;
    op->lazy = lazy;
    op->prepare = prepare;
    op->lazyvar = var;
    op->logpow = 0;
    op->powruns = 0;
    op->predict = 1;
    _krylov_mosaic_chains(op, NULL, sizes, nchains, perm);
}

/*
    Diagonal companion kind: the blocks in off, as for the Jordan kinds,
    and top in eig (NULL if zero). The sizes are validated by a throw,
    since the public functions pass them from the user. The minimal
    polynomial lcm(f_b) is x^max(d_b) if top is zero (as for the shift
    kind), f_0 if all blocks are equal; otherwise D is used, since its
    degree is not known without gcds.
*/
void
_nmod_mat_krylov_op_init_diag_companion(_nmod_mat_krylov_op_t op,
        nn_srcptr top, const slong * sizes, slong nblocks, nmod_t mod)
{
    slong b, d, D;
    int equal;

    if (nblocks < 0)
        flint_throw(FLINT_ERROR,
            "nmod_mat_krylov: the number of blocks must be nonnegative\n");

    op->kind = _NMOD_MAT_KRYLOV_DIAG_COMPANION;
    op->mod = mod;
    op->M = NULL;
    op->R = NULL;
    op->top = op->upos = op->usrc = NULL;
    op->nruns = 0;
    op->run = NULL;
    op->trow = NULL;
    op->lazy = NULL;
    op->prepare = NULL;
    op->lazyvar = 0;
    op->logpow = 0;
    op->powruns = 0;
    op->predict = 1;
    op->nblocks = nblocks;
    op->eig = NULL;
    op->off = flint_malloc((nblocks + 1) * sizeof(slong));
    op->off[0] = 0;

    for (b = 0; b < nblocks; b++)
    {
        d = (sizes == NULL) ? 1 : sizes[b];

        if (d <= 0)
        {
            flint_free(op->off);
            flint_throw(FLINT_ERROR,
                "nmod_mat_krylov: block sizes must be positive\n");
        }

        op->off[b + 1] = op->off[b] + d;
    }

    D = op->off[nblocks];
    op->D = D;

    if (top != NULL && D > 0)
    {
        op->eig = _nmod_vec_init(D);
        _nmod_vec_reduce(op->eig, top, D, mod);
        if (_nmod_vec_is_zero(op->eig, D))
        {
            _nmod_vec_clear(op->eig);
            op->eig = NULL;
        }
    }

    if (op->eig == NULL)
    {
        op->mpdeg = _krylov_jordan_minpoly_degree(NULL, op->off, nblocks);
        return;
    }

    d = op->off[1];
    equal = 1;
    for (b = 1; b < nblocks && equal; b++)
        equal = (op->off[b + 1] - op->off[b] == d)
                && _nmod_vec_equal(op->eig + op->off[b], op->eig, d);
    op->mpdeg = equal ? d : D;
}

/*
    Local kind. P is read through nxt (nxt[s] = image of s, or -1): the
    runs are the maximal sequences of consecutive sources whose images are
    consecutive, by increasing source (a run may cross blocks: the copies
    and additions are by position). The chains of P, walked from the
    positions which are not images, give the height of each block (the
    nilpotency index of P on it), and mpdeg is that of a Jordan matrix
    whose blocks would have these sizes. The sizes are validated by a
    throw, since the public functions pass them from the user; the pairs
    come from the staircases built by the library and are only asserted.
*/
void
_nmod_mat_krylov_op_init_local(_nmod_mat_krylov_op_t op, nn_srcptr eig,
        const slong * sizes, slong nblocks, const slong * src,
        const slong * dst, slong npairs, nmod_t mod)
{
    slong b, j, u, D, nr;
    slong * off, * hoff, * nxt;
    char * hasprev;
    nn_ptr val = NULL;

    if (nblocks < 0)
        flint_throw(FLINT_ERROR,
            "nmod_mat_krylov: the number of blocks must be nonnegative\n");

    op->kind = _NMOD_MAT_KRYLOV_LOCAL;
    op->mod = mod;
    op->M = NULL;
    op->R = NULL;
    op->top = op->upos = op->usrc = NULL;
    op->trow = NULL;
    op->lazy = NULL;
    op->prepare = NULL;
    op->lazyvar = 0;
    op->logpow = 0;
    op->powruns = 0;
    op->predict = 1;
    op->nblocks = nblocks;
    op->off = NULL;
    op->eig = NULL;

    off = flint_malloc((2 * nblocks + 2) * sizeof(slong));
    hoff = off + nblocks + 1;
    off[0] = 0;
    for (b = 0; b < nblocks; b++)
    {
        slong t = (sizes == NULL) ? 1 : sizes[b];

        if (t <= 0)
        {
            flint_free(off);
            flint_throw(FLINT_ERROR,
                "nmod_mat_krylov: block sizes must be positive\n");
        }

        off[b + 1] = off[b] + t;
    }

    D = off[nblocks];
    op->D = D;

    /* values of the blocks, reduced, then of the positions */
    if (eig != NULL && nblocks > 0)
    {
        val = _nmod_vec_init(nblocks);
        _nmod_vec_reduce(val, eig, nblocks, mod);
        if (_nmod_vec_is_zero(val, nblocks))
        {
            _nmod_vec_clear(val);
            val = NULL;
        }
        else
        {
            op->eig = _nmod_vec_init(D);
            for (b = 0; b < nblocks; b++)
                for (j = off[b]; j < off[b + 1]; j++)
                    op->eig[j] = val[b];
        }
    }

    nxt = flint_malloc((D + 1) * sizeof(slong));
    hasprev = flint_calloc(D + 1, 1);
    for (j = 0; j < D; j++)
        nxt[j] = -1;
    for (u = 0; u < npairs; u++)
    {
        FLINT_ASSERT(src[u] >= 0 && src[u] < D && dst[u] >= 0 && dst[u] < D);
        FLINT_ASSERT(nxt[src[u]] == -1 && !hasprev[dst[u]]);
        nxt[src[u]] = dst[u];
        hasprev[dst[u]] = 1;
    }

    /* runs: a pair starts a new run unless it follows the previous one */
    nr = 0;
    for (j = 0; j < D; j++)
        if (nxt[j] >= 0 && !(j > 0 && nxt[j - 1] >= 0 && nxt[j - 1] + 1 == nxt[j]))
            nr++;

    op->nruns = nr;
    op->run = (nr > 0) ? flint_malloc(3 * nr * sizeof(slong)) : NULL;

    nr = 0;
    for (j = 0; j < D; j++)
    {
        if (nxt[j] < 0)
            continue;

        if (j > 0 && nxt[j - 1] >= 0 && nxt[j - 1] + 1 == nxt[j])
        {
            op->run[3 * (nr - 1) + 2]++;
        }
        else
        {
            op->run[3 * nr] = j;
            op->run[3 * nr + 1] = nxt[j];
            op->run[3 * nr + 2] = 1;
            nr++;
        }
    }

    /* heights of the blocks */
    {
#if FLINT_WANT_ASSERT
        slong walked = 0;
#endif
        hoff[0] = 0;
        for (b = 0; b < nblocks; b++)
        {
            slong h = 0, len, y;

            for (j = off[b]; j < off[b + 1]; j++)
            {
                if (hasprev[j])
                    continue;

                len = 0;
                for (y = j; y >= 0; y = nxt[y])
                {
                    FLINT_ASSERT(y >= off[b] && y < off[b + 1]);
                    len++;
                }
#if FLINT_WANT_ASSERT
                walked += len;
#endif
                h = FLINT_MAX(h, len);
            }

            hoff[b + 1] = hoff[b] + h;
        }
        /* every position is on a chain: no cycle */
        FLINT_ASSERT(walked == D);
    }

    op->mpdeg = _krylov_jordan_minpoly_degree(val, hoff, nblocks);

    if (val != NULL)
        _nmod_vec_clear(val);
    flint_free(off);
    flint_free(nxt);
    flint_free(hasprev);
}

void
_nmod_mat_krylov_op_init_kronecker(_nmod_mat_krylov_op_t op,
        const nmod_mat_t N)
{
    slong d = N->r, D;

    if (N->r != N->c)
        flint_throw(FLINT_ERROR, "nmod_mat_krylov: N must be square\n");
    if (z_mul_checked(&D, d, d))
        flint_throw(FLINT_ERROR, "nmod_mat_krylov: overflow of the "
                    "dimension of I_d (x) N for d = %wd\n", d);

    op->kind = _NMOD_MAT_KRYLOV_KRONECKER;
    op->D = D;
    op->mod = N->mod;
    op->M = N;
    op->logpow = 0;
    op->powruns = 0;
    op->mpdeg = d;
    op->predict = 1;
    op->nblocks = 0;
    op->eig = NULL;
    op->off = NULL;
    op->R = NULL;
    op->top = op->upos = op->usrc = NULL;
    op->nruns = 0;
    op->run = NULL;
    op->trow = NULL;
    op->lazy = NULL;
    op->prepare = NULL;
    op->lazyvar = 0;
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
    if (op->run != NULL)
        flint_free(op->run);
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

/* A is set to the r x c matrix whose rows are the consecutive runs of c
   entries from e: a view, not to be cleared */
static void
_krylov_view(nmod_mat_t A, nn_srcptr e, slong r, slong c, nmod_t mod)
{
    A->entries = (nn_ptr) e;
    A->r = r;
    A->c = c;
    A->stride = c;
    A->mod = mod;
}

/*
    Kronecker kind, Out = In * (I_d (x) N): the c rows of In, as d x d
    matrices stacked in a (c d) x d matrix, times N. In place if the rows
    of In and of Out are contiguous (one row, or stride D); otherwise the
    rows are copied to and from a block of 2 c D entries (2 c D copies,
    against c d^3 = c D^{3/2} operations for the product).
*/
static void
_krylov_op_apply_kronecker(nmod_mat_t Out, const nmod_mat_t In,
        const _nmod_mat_krylov_op_struct * op)
{
    slong c = In->r, D = op->D, d = op->M->r, a;
    nmod_mat_t X, Y;
    nn_ptr t;

    if (c == 1 || (In->stride == D && Out->stride == D))
    {
        _krylov_view(X, In->entries, c * d, d, op->mod);
        _krylov_view(Y, Out->entries, c * d, d, op->mod);
        nmod_mat_mul(Y, X, op->M);
        return;
    }

    t = _nmod_vec_init(2 * c * D);
    for (a = 0; a < c; a++)
        _nmod_vec_set(t + a * D, nmod_mat_entry_ptr(In, a, 0), D);
    _krylov_view(X, t, c * d, d, op->mod);
    _krylov_view(Y, t + c * D, c * d, d, op->mod);
    nmod_mat_mul(Y, X, op->M);
    for (a = 0; a < c; a++)
        _nmod_vec_set(nmod_mat_entry_ptr(Out, a, 0), t + (c + a) * D, D);
    _nmod_vec_clear(t);
}

/*
    Lazy kind, w = v M for one row, the top rows needed being available:
    the mosaic companion product if R is set and v is nonzero at half of
    the tops or more, and otherwise shiftdrop(v) plus the rows trow[b]
    times v at the top of b, over the tops where v is nonzero (see
    krylov_impl.h); tv: workspace of t entries for the former.
*/
static void
_krylov_lazy_apply_row(nn_ptr w, nn_srcptr v, nn_ptr tv,
        const _nmod_mat_krylov_op_struct * op)
{
    slong b, s = 0, t = op->nblocks, D = op->D;

    if (op->R != NULL)
    {
        for (b = 0; b < t; b++)
            s += (v[op->top[b]] != 0);
        if (2 * s >= t)
        {
            _krylov_mosaic_apply_row(w, v, tv, op);
            return;
        }
    }

    _nmod_vec_zero(w, D);
    for (b = 0; b < t; b++)
    {
        ulong c = v[op->top[b]];

        if (c != 0)
        {
            FLINT_ASSERT(op->trow[b] != NULL);
            _nmod_vec_scalar_addmul_nmod(w, op->trow[b], D, c, op->mod);
        }
    }
    _krylov_mosaic_shiftdrop(w, v, op);
}

/* lazy kind, Out = In * M, the top rows needed being available: as the
   mosaic companion kind if R is set and there are several rows,
   otherwise row by row */
static void
_krylov_op_apply_lazy(nmod_mat_t Out, const nmod_mat_t In,
        const _nmod_mat_krylov_op_struct * op)
{
    slong a;
    nn_ptr tv;

    if (op->R != NULL && In->r > 1)
    {
        _krylov_op_apply_mosaic(Out, In, op);
        return;
    }

    tv = _nmod_vec_init(op->nblocks);
    for (a = 0; a < In->r; a++)
        _krylov_lazy_apply_row(nmod_mat_entry_ptr(Out, a, 0),
                nmod_mat_entry_ptr(In, a, 0), tv, op);
    _nmod_vec_clear(tv);
}

void
_nmod_mat_krylov_lazy_apply_vec(nn_ptr out, nn_srcptr in,
        const _nmod_mat_krylov_op_t op)
{
    nn_ptr tv;

    FLINT_ASSERT(op->kind == _NMOD_MAT_KRYLOV_MOSAIC_COMPANION_LAZY);

    if (op->D == 0)
        return;

    tv = _nmod_vec_init(op->nblocks);
    _krylov_lazy_apply_row(out, in, tv, op);
    _nmod_vec_clear(tv);
}

/*
    Diagonal companion kind, w = v M for one row (w and v not aliased):
    one shifted copy of the whole row, the bottom of each block set to
    zero, then one _nmod_vec_scalar_addmul_nmod per block, of top times
    the entry of v at its top, as for the Jordan kind. With all blocks of
    size one, M is the diagonal matrix of top: one _nmod_vec_mul, 4 to 19
    times faster than the general case.

    Measured (one row, D = 256 to 2048, blocks of 1 to 2048 entries, 30,
    60 and 64 bits, medians of 3 runs, Xeon with AVX-512 IFMA, Dec 2026),
    relative to this product: per block, _nmod_vec_scalar_mul_nmod then
    _nmod_vec_add of the shifted block, 1.07 to 2.2 below 64 bits and
    0.83 to 1.43 at 64 bits; for blocks of fewer than 16 entries, the
    entries of v at the tops gathered in a vector of D entries (through a
    table of the top of each position), then one _nmod_vec_mul and one
    _nmod_vec_add of the whole row, 0.35 to 1.14 for blocks of 2 to 8
    entries (0.35 to 0.68 for 2), but 0.96 to 3.0 from 16 entries on; not
    kept, for its workspace and table.

    Products of several rows (_nmod_mat_krylov_op_apply) are done row by
    row. Measured for c = 4 to 128 rows, D = 1024 and 2048, blocks of 4 to
    2048 entries, 30 and 60 bits, relative to row by row: the same
    operations block by block over the rows, 0.95 to 2.2; the grouped
    product of the mosaic companion kind (the c x t matrix of the tops
    times the t x D matrix of the top rows by nmod_mat_mul, then the
    shift), 1.4 to 42 (1.4 to 6.7 for one block). Hence the kind is not
    in _nmod_mat_krylov_op_batch: the iteration generates its rows from
    the source rows, without copies.
*/
static void
_krylov_diag_companion_apply_row(nn_ptr w, nn_srcptr v,
        const _nmod_mat_krylov_op_struct * op)
{
    slong b, D = op->D, nb = op->nblocks;
    const slong * off = op->off;
    nn_srcptr top = op->eig;

    if (top != NULL && nb == D)
    {
        _nmod_vec_mul(w, v, top, D, op->mod);
        return;
    }

    if (D > 1)
        memcpy(w + 1, v, (D - 1) * sizeof(ulong));
    for (b = 0; b < nb; b++)
        w[off[b]] = 0;

    if (top != NULL)
        for (b = 0; b < nb; b++)
            _nmod_vec_scalar_addmul_nmod(w + off[b], top + off[b],
                    off[b + 1] - off[b], v[off[b + 1] - 1], op->mod);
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
    else if (op->kind == _NMOD_MAT_KRYLOV_MOSAIC_COMPANION_LAZY)
    {
        op->prepare(op->lazy, op->lazyvar, In);
        _krylov_op_apply_lazy(Out, In, op);
    }
    else if (op->kind == _NMOD_MAT_KRYLOV_KRONECKER)
        _krylov_op_apply_kronecker(Out, In, op);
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

        case _NMOD_MAT_KRYLOV_MOSAIC_COMPANION_LAZY:
        {
            nmod_mat_t In;

            if (op->D == 0)
                break;
            _krylov_view(In, in, 1, op->D, op->mod);
            op->prepare(op->lazy, op->lazyvar, In);
            _nmod_mat_krylov_lazy_apply_vec(out, in, op);
            break;
        }

        case _NMOD_MAT_KRYLOV_LOCAL:
        {
            const slong * run = op->run;
            slong u;

            if (op->eig == NULL)
            {
                _nmod_vec_zero(out, op->D);
                for (u = 0; u < op->nruns; u++)
                    _nmod_vec_set(out + run[3 * u + 1], in + run[3 * u],
                                  run[3 * u + 2]);
            }
            else
            {
                _nmod_vec_mul(out, op->eig, in, op->D, op->mod);
                for (u = 0; u < op->nruns; u++)
                    _nmod_vec_add(out + run[3 * u + 1], out + run[3 * u + 1],
                                  in + run[3 * u], run[3 * u + 2], op->mod);
            }
            break;
        }

        case _NMOD_MAT_KRYLOV_KRONECKER:
        {
            nmod_mat_t X, Y;

            if (op->D == 0)
                break;
            _krylov_view(X, in, op->M->r, op->M->r, op->mod);
            _krylov_view(Y, out, op->M->r, op->M->r, op->mod);
            nmod_mat_mul(Y, X, op->M);
            break;
        }

        case _NMOD_MAT_KRYLOV_DIAG_COMPANION:
            _krylov_diag_companion_apply_row(out, in, op);
            break;

        default:
            flint_throw(FLINT_ERROR, "_nmod_mat_krylov_op_apply_vec: dense operator\n");
    }
}
