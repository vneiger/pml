/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <string.h>  /* memcpy */

#include <flint/nmod.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_forms.h" // for column degrees
#include "nmod_poly_mat_multiply.h"
#include "impl.h"

#if PML_HAVE_MACHINE_VECTORS

#include <flint/fft_small.h>
#include <flint/machine_vectors.h>
#include <flint/thread_pool.h>
#include <flint/thread_support.h>

/* timing breakdown of the phases, printed on stderr (development aid) */
#ifdef PML_MUL_SD_FFT_DIRECT_TIMING
# include <stdio.h>
# include <stdlib.h>
# include <time.h>
static double _now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
# define TIMING_DECL double _t0 = _now(), _t1; double _tB = 0, _tA = 0, _tP = 0, _tC = 0;
# define TIMING_MARK(acc) do { _t1 = _now(); acc += _t1 - _t0; _t0 = _t1; } while (0)
# define TIMING_PRINT flint_fprintf(stderr, "  [sd_fft_direct] tr=%d np=%wu depth=%wu ztrunc=%wu T=%wu NRG=%wd NCG=%wd | B fft %.3f, A fft %.3f, pointwise %.3f, ifft+crt %.3f\n", tr->on, np, P->depth, ztrunc, T, NRG, NCG, _tB, _tA, _tP, _tC)
#else
# define TIMING_DECL
# define TIMING_MARK(acc)
# define TIMING_PRINT
#endif

/*
    Polynomial matrix multiplication C = A * B by evaluation-interpolation
    with FLINT's fft_small transforms, using the naive (cubic) matrix
    multiplication algorithm directly on the transforms:

        1. plan: fix the FFT depth from lenA + lenB - 1 and the set of
           primes from the bound on the output coefficients (before
           reduction modulo p they are sums of at most
           k * min(lenA, lenB) products of two residues, k the inner
           dimension), so that np primes are used with
           prod(primes) >= k * min(lenA, lenB) * p^2. For a 64-bit p and
           the 50-bit FFT primes this means 3 primes unless
           k * min(lenA, lenB) exceeds 2^22, in which case 4; smaller p
           may need only 1 or 2. When p is itself an FFT prime of at most
           50 bits with enough 2-adicity, a single transform modulo p is
           used instead (no CRT at all).
        2. transform every entry of B, and every entry of A (all at once
           when memory allows, otherwise by groups of rows of A and, if
           needed, of columns of B);
        3. for each prime and each tile of the transform, compute
           sum_l A[i][l] * B[l][j] pointwise for every (i, j), with the
           normalization factor folded once into the transforms of B,
           and with the reductions of the sums batched (see _dot_tile);
        4. inverse transform and chinese remainder each entry of C.

    Step 3 is organized tile by tile -- a tile is a range of at most
    BLK_SZ points of the transforms -- with the transforms stored tile
    major (see _tiles_struct), so that one pass over the tiles of one
    prime reads each transform of A and of B exactly once, in order,
    while the innermost work reuses the tiles of a block of 8 columns of
    B out of L1 across all the rows of A. The pointwise stage is then
    close to the arithmetic peak rather than bandwidth bound.

    Each of the four steps is a loop over independent tasks and is run
    over the FLINT thread pool (see _sd_fft_direct_run).

    Memory: (m*k + k*n + m*n) transforms of np * ztrunc doubles when it
    fits the budget (see NMOD_POLY_MAT_MUL_SD_FFT_DIRECT_MEM_FLOOR), otherwise
    the rows of A -- and, if that is still not enough, the columns of B
    -- are processed by groups until it does (see the choice of NRG and
    NCG below).

    The same routine computes middle products: only the coefficients
    nlo, ..., nhi-1 of each entry of A*B are wanted, which is the window
    [nlo, nhi) of a convolution of length lenA + lenB - 1. The plan is
    built for that window, so that when a power of two N with
    max(lenA, lenB, nhi) <= N and lenA + lenB - 1 - N <= nlo exists, the
    transforms have length N and the coefficients the cyclic convolution
    folds back land below nlo, where nothing is read (for the balanced
    middle product of the approximant basis algorithms, lenA = nlo + 1 and
    lenB = nhi, such an N always exists: the next power of two above nhi).
    Otherwise the full product is transformed, as for a multiplication.
    Either way only the window is reconstructed.

    When it has a strictly shorter transform, the transposed product is
    used instead (see the middle products section of impl.h): the entries
    on the side of the shorter ones are reversed and transformed forward,
    those of the other side are shifted and sent through the transpose of the inverse
    transform, and the entries of C through the transpose of the forward
    transform. Its transforms have length about nhi - nlo + min(lenA, lenB),
    rounded up to a multiple of the block size rather than to the cyclic
    length N above, and whatever the window. For the balanced middle
    product lenA = nlo + 1, lenB = nhi, this is about nhi against N, which
    is up to twice as much when nhi is a little above a power of two; for
    windows that no N fits, it is about nhi - nlo + min(lenA, lenB) against
    lenA + lenB - 1.

    Everything else -- tiles, pointwise stage, grouping, threads -- is
    shared with the multiplication.
*/

/*
   Soft bound, in bytes, on the memory used for the transforms.
   Grouping the rows of A within it is free in transform count -- each
   entry of A and of B is still transformed exactly once -- and only
   trades memory for bandwidth, since every group of rows streams the
   transforms of B once. Grouping the columns of B, which only happens
   when the k*n transforms of B alone exceed the budget, does cost
   transforms: A is then transformed once per group of columns.

   The bound is not a constant but scales with the problem: the
   transforms of a product whose operands are themselves a gigabyte have
   no reason to be capped at a few hundred megabytes, and the bandwidth
   the grouping trades away is not free. Measured at dimension 256,
   length 2*256, modulo a generic 60-bit prime (three primes): 26.2 s
   within the constant below, against 20.9 s undivided. The constant is
   therefore only a floor, for the small products where a fixed working
   set is what one wants to bound, and the factor is about what an
   undivided square product needs relative to its operands when a single
   prime suffices.

   The transforms are taken from the retained fft_small scratch buffer
   for any request within that bound (see _sd_fft_direct_alloc), so a
   thread that has performed one large product keeps a working set of
   the order of a small multiple of the operands it was given.
*/
#define NMOD_POLY_MAT_MUL_SD_FFT_DIRECT_MEM_FLOOR (UWORD(1) << 28)

/* Soft bound, in bytes, on the tiles of B read by one call of the
   register-blocked kernel (8 columns of B, i.e. 8 * k tiles): kept within the
   L1 cache, these tiles are reused from L1 for all the rows of A. */
#define NMOD_POLY_MAT_MUL_SD_FFT_DIRECT_TILE_BUDGET (UWORD(1) << 15)

/*
    Allocation of the transform storage, up to the budget above. Freshly
    mapped memory of that size page-faults on first touch, which costs a
    sizeable fraction of a single product, so the storage is taken from
    the scratch buffer of the fft_small context, as FLINT's fused
    multiplication drivers do. That buffer is thread local and retained
    across calls, so a sequence of products of similar sizes -- what the
    polynomial matrix algorithms of PML do -- pays the page faults once
    rather than once per product. It is exclusive to us here: none of the
    fft_small entry points called below uses it.

    The grouping keeps the request within the budget except when even one
    row of A against one column of B exceeds it; that degenerate case is
    served by an ordinary allocation rather than by growing the retained
    buffer beyond the budget for the rest of the thread's life.

    (Asking for transparent huge pages on the buffer was measured slower:
    the madvise call, once per product, costs more than the page walks it
    saves.)
*/
static double * _sd_fft_direct_alloc(mpn_ctx_struct * R, ulong nbytes, ulong budget)
{
    if (nbytes <= budget)
        return (double *) mpn_ctx_fit_buffer(R, nbytes);
    return flint_aligned_alloc(FLINT_FFT_SMALL_ALIGNMENT,
                               n_round_up(nbytes, FLINT_FFT_SMALL_ALIGNMENT));
}

static void _sd_fft_direct_free(double * buf, ulong nbytes, ulong budget)
{
    if (nbytes > budget)
        flint_aligned_free(buf);
}

/*
    Multiply each of the np transforms of X by the plan's normalization
    factor, in place, restricted to the ztrunc points read by the inverse
    transform. Forward transforms have entries in (-4n, 4n) and m is
    reduced to (-n/2, n/2], so the products are in (-2n^2, 2n^2) and the
    results in (-n, n) (see the range documentation of mulmod in
    machine_vectors.h).
*/
static void _op_scale_by_m(fft_small_op_t X, const fft_small_plan_t P)
{
    ulong pi, t;
    for (pi = 0; pi < P->np; pi++)
    {
        const sd_fft_ctx_struct * Q = P->ffts + P->offset + pi;
        vec8d n = vec8d_set_d(Q->p);
        vec8d ninv = vec8d_set_d(Q->pinv);
        vec8d m = vec8d_set_d(vec1d_reduce_0n_to_pmhn((slong) P->m[pi], Q->p));
        double * x = X->data + pi * P->stride;
        for (t = 0; t < P->ztrunc; t += 8)
            vec8d_store(x + t, vec8d_mulmod(vec8d_load(x + t), m, n, ninv));
    }
}

/*
    Pointwise dot products on one tile of one prime: for 0 <= c < NC,

        z[c][t] = sum_{l < nj} a[l][t] * b[c][l][t],     0 <= t < T,

    reduced into [-n, n]. Requires entries of a in (-4n, 4n) (raw forward
    transforms) and entries of b in (-n, n) (forward transforms scaled by
    the normalization factor), T a multiple of 8, n < 2^50.

    Each product a*b is in (-4n^2, 4n^2) hence mulmod returns it in
    (-3n/2, 3n/2). Sums are reduced only every four products: the running
    total is then bounded by n + 4 * 3n/2 = 7n < 2^53, so it is exact in
    double precision, and reduce_to_pm1n brings it back to [-n, n].

    The NC outputs share the loads of a (register blocking); NC = 8 was
    measured fastest, about twice as fast as NC = 1 with L2-resident
    tiles, on AVX2 as well as AVX-512 (there the NC = 8 accumulators do
    not fit the registers, and the compiler spills, without much harm).
*/

#define DOT_TILE_GROUP(NC, Q) \
        for (t = 0; t < T; t += 8) \
        { \
            vec8d acc[NC], x; \
            int c, u; \
            for (c = 0; c < NC; c++) \
                acc[c] = (l == 0) ? vec8d_set_d(0.0) : vec8d_load(z[c] + t); \
            for (u = 0; u < (Q); u++) \
            { \
                x = vec8d_load(a[l + u] + t); \
                for (c = 0; c < NC; c++) \
                    acc[c] = vec8d_add(acc[c], \
                        vec8d_mulmod(x, vec8d_load(b[c][l + u] + t), n, ninv)); \
            } \
            for (c = 0; c < NC; c++) \
                vec8d_store(z[c] + t, vec8d_reduce_to_pm1n(acc[c], n, ninv)); \
        }

#define DEFINE_DOT_TILE(NC) \
static void _dot_tile_##NC(double ** z, const double ** a, \
                           const double * const * const * b, slong nj, \
                           ulong T, vec8d n, vec8d ninv) \
{ \
    slong l; \
    ulong t; \
    for (l = 0; l + 4 <= nj; l += 4) \
    { \
        DOT_TILE_GROUP(NC, 4) \
    } \
    if (l < nj) \
    { \
        const int q = (int) (nj - l); \
        DOT_TILE_GROUP(NC, q) \
    } \
}

DEFINE_DOT_TILE(1)
DEFINE_DOT_TILE(2)
DEFINE_DOT_TILE(4)
DEFINE_DOT_TILE(8)

#undef DEFINE_DOT_TILE
#undef DOT_TILE_GROUP

/* z[c] = sum_l a[l] * b[c][l] for 0 <= c < nc, any nc > 0, on one tile */
static void _dot_tile(double ** z, const double ** a,
                      const double * const * const * b, slong nc, slong nj,
                      ulong T, vec8d n, vec8d ninv)
{
    while (nc >= 8)
    {
        _dot_tile_8(z, a, b, nj, T, n, ninv);
        z += 8; b += 8; nc -= 8;
    }
    if (nc >= 4)
    {
        _dot_tile_4(z, a, b, nj, T, n, ninv);
        z += 4; b += 4; nc -= 4;
    }
    if (nc >= 2)
    {
        _dot_tile_2(z, a, b, nj, T, n, ninv);
        z += 2; b += 2; nc -= 2;
    }
    if (nc >= 1)
        _dot_tile_1(z, a, b, nj, T, n, ninv);
}

/*
    Tile-major storage of the transforms. The pointwise stage works on
    one tile (T consecutive points) of one prime of many transforms at a
    time; storing the transforms as fft_small does (each transform
    contiguous, np * 2^depth doubles) would make it read k*n + ... short
    chunks scattered over as many pages, which TLB misses and poor
    prefetching make about twice as slow. Instead, for each prime pi and
    tile ti, the tiles of all the transforms of a region (B, or the current
    rows of A, or of C) are stored consecutively:

        region + ((pi * ntiles + ti) * nops + o) * T,   0 <= o < nops.

    Transforms are computed in a contiguous scratch op and scattered into
    this layout (and gathered back for the inverse transforms); the copies
    cost one extra pass over the data. Only the ztrunc points read by the
    inverse transform are stored, not the 2^depth of a full op.
*/
typedef struct
{
    double * data;
    ulong nops;
    ulong ntiles;
    ulong T;
} _tiles_struct;

static inline double * _tile(const _tiles_struct * R, ulong pi, ulong ti, ulong o)
{
    return R->data + ((pi * R->ntiles + ti) * R->nops + o) * R->T;
}

/* scatter the ztrunc points of each prime of X into the tiles of op o */
static void _tiles_scatter(const _tiles_struct * R, ulong o, const fft_small_op_t X,
                           const fft_small_plan_t P)
{
    ulong pi, ti;
    const ulong T = R->T;
    for (pi = 0; pi < P->np; pi++)
    {
        const double * src = X->data + pi * P->stride;
        for (ti = 0; ti < R->ntiles; ti++)
            memcpy(_tile(R, pi, ti, o), src + ti * T, T * sizeof(double));
    }
}

/* gather the tiles of op o into the first ztrunc points of each prime of X */
static void _tiles_gather(fft_small_op_t X, const _tiles_struct * R, ulong o,
                          const fft_small_plan_t P)
{
    ulong pi, ti;
    const ulong T = R->T;
    for (pi = 0; pi < P->np; pi++)
    {
        double * dst = X->data + pi * P->stride;
        for (ti = 0; ti < R->ntiles; ti++)
            memcpy(dst + ti * T, _tile(R, pi, ti, o), T * sizeof(double));
    }
}

/* zero the tiles of op o, for an entry which is the zero polynomial */
static void _tiles_zero(const _tiles_struct * R, ulong o, const fft_small_plan_t P)
{
    ulong pi, ti;
    const ulong T = R->T;
    for (pi = 0; pi < P->np; pi++)
        for (ti = 0; ti < R->ntiles; ti++)
            memset(_tile(R, pi, ti, o), 0, T * sizeof(double));
}

/*
    Transform of the entry pol (assumed nonzero) into the scratch op X,
    optionally scaled by the normalization factors, then scattered into the
    tiles of op o. The transform is the forward one, except for a transposed
    product (tr->on), where it depends on the side, given by rev: the
    forward transform of the entry reversed for the reversed side (rev = 1),
    the transpose of the inverse transform of its shift for the other side
    (rev = 0). Returns 0, and transforms nothing, if the latter is zero; t
    is scratch of _sd_fft_tr_scratch_len(tr) words.
*/
static int _transform_entry(const _tiles_struct * R, ulong o, fft_small_op_t X,
                            ulong * t, const nmod_poly_struct * pol, int scale,
                            const _sd_fft_tr_struct * tr, int rev,
                            nmod_t mod, const fft_small_plan_t P)
{
    /* an entry longer than the transform (cyclic plans of
       _nmod_poly_mat_mul_wrap_sd_fft_direct) is reduced modulo
       x^(2^depth) - 1 by the conversion of fft_small_fft_nmod */
    if (!tr->on)
        fft_small_fft_nmod(X, pol->coeffs, pol->length,
                           n_min(_fft_small_op_trunc((ulong) pol->length, P), P->ztrunc),
                           mod, P);
    else if (rev)
        _sd_fft_tr_fft_rev(X, t, pol, tr, mod, P);
    else if (_sd_fft_tr_shift_is_zero(pol->length, tr))
        return 0;
    else
        _sd_fft_tr_ifft_tr_shift(X, t, pol, tr, mod, P);

    if (scale)
        _op_scale_by_m(X, P);
    _tiles_scatter(R, o, X, P);
    return 1;
}

/* whether the transform of the entry pol of A, as computed by
   _transform_entry, is nonzero */
static inline int _entry_A_nonzero(const nmod_poly_struct * pol,
                                   const _sd_fft_tr_struct * tr)
{
    if (tr->on && !tr->revA)
        return !_sd_fft_tr_shift_is_zero(pol->length, tr);
    return pol->length > 0;
}

/* ------------------------------------------------------------------------ */
/* parallel phases                                                          */
/* ------------------------------------------------------------------------ */

/*
    Each of the four phases -- transform B, transform a group of rows of
    A, pointwise products, inverse transforms with chinese remaindering
    -- is a loop over independent tasks: one entry of B, one entry of A,
    one (prime, tile) pair, one entry of C. They run over the FLINT
    thread pool with a shared descriptor holding the read-only context
    plus, per worker, a scratch transform and the pointer tables the
    kernels need.

    Threads are requested once for the whole product, so the fft_small
    entry points called inside a worker find none left and run serially.
    That is the intent: one transform per thread is coarser, and scales
    further, than their own threading over the (at most four) primes.
    When the matrix is too small for this to pay, no threads are
    requested and their per-prime threading applies as usual.
*/
typedef struct
{
    /* shared, read only */
    const fft_small_plan_struct * P;
    const _tiles_struct * At;
    const _tiles_struct * Bt;
    const _tiles_struct * Ct;
    const nmod_poly_mat_struct * A;
    const nmod_poly_mat_struct * B;
    nmod_poly_mat_struct * C;
    nmod_t mod;
    slong k;
    slong n;
    slong g;        /* first row of the current group of rows of A */
    slong nrows;    /* its size */
    slong h;        /* first column of the current group of columns of B */
    slong ncols;    /* its size */
    slong cstride;  /* NCG: column stride of the C and B blocks */
    ulong T;
    ulong ntiles;
    const slong * zlen;
    const slong * nzA;
    const slong * cntA;
    slong nlo;      /* the window of coefficients of C that is wanted */
    slong nhi;
    const _sd_fft_tr_struct * tr;   /* the transposed product, if tr->on */

    /* per worker */
    fft_small_op_t X;
    ulong * t;      /* scratch of _sd_fft_tr_scratch_len(tr) words */
    const double ** aptr;
    const double ** bptr;
    const double * const ** bcol;
    const double ** bfull;
    const double * const ** bfullcol;
    double ** zptr;
    slong start;
    slong stop;
}
_sd_fft_direct_worker_struct;

/* tasks o = jj*k + l: the transform of B[l][h+jj], scaled by the
   normalization factors (folded in here, once per product, rather than
   in each of the m pointwise passes that read it) */
static void _worker_fft_B(void * varg)
{
    _sd_fft_direct_worker_struct * W = (_sd_fft_direct_worker_struct *) varg;
    slong o;

    for (o = W->start; o < W->stop; o++)
    {
        const nmod_poly_struct * b =
            nmod_poly_mat_entry(W->B, o % W->k, W->h + o / W->k);
        if (b->length == 0
            || !_transform_entry(W->Bt, o, W->X, W->t, b, 1,
                                 W->tr, !W->tr->revA, W->mod, W->P))
            _tiles_zero(W->Bt, o, W->P);
    }
}

/* tasks o = r*k + l: the transform of A[g+r][l] */
static void _worker_fft_A(void * varg)
{
    _sd_fft_direct_worker_struct * W = (_sd_fft_direct_worker_struct *) varg;
    slong o;

    for (o = W->start; o < W->stop; o++)
    {
        const nmod_poly_struct * a = nmod_poly_mat_entry(W->A, W->g + o / W->k, o % W->k);
        if (_entry_A_nonzero(a, W->tr))
            _transform_entry(W->At, o, W->X, W->t, a, 0,
                             W->tr, W->tr->revA, W->mod, W->P);
        /* else: a zero transform is left untouched, as the pointwise stage
           reaches the tiles of A only through nzA which lists the nonzero
           ones (see _entry_A_nonzero) */
    }
}

/* tasks o = pi*ntiles + ti: all the products of one tile of one prime.
   Distinct tasks write distinct tiles of C, so no synchronization is
   needed. */
static void _worker_pointwise(void * varg)
{
    _sd_fft_direct_worker_struct * W = (_sd_fft_direct_worker_struct *) varg;
    const fft_small_plan_struct * P = W->P;
    const slong k = W->k, nrows = W->nrows;
    const slong n = W->ncols;       /* columns in the current block */
    const slong cs = W->cstride;    /* their stride in the C and B blocks */
    const ulong T = W->T, ntiles = W->ntiles;
    slong o;

    for (o = W->start; o < W->stop; o++)
    {
        const ulong pi = (ulong) o / ntiles;
        const ulong ti = (ulong) o % ntiles;
        const sd_fft_ctx_struct * Q = P->ffts + P->offset + pi;
        const vec8d nn = vec8d_set_d(Q->p);
        const vec8d ninv = vec8d_set_d(Q->pinv);
        const double * Ablk = _tile(W->At, pi, ti, 0);
        const double * Bblk = _tile(W->Bt, pi, ti, 0);
        double * Cblk = _tile(W->Ct, pi, ti, 0);
        slong r, i, j, l;

        /* every tile of B is materialised, zero or not, so a whole
           block of columns is handled at once: blocks of 8 columns of B
           outermost, so that their 8*k tiles are reused from L1 across
           the rows of A. A's sparsity is exploited through nzA/cntA,
           which costs O(nrows*k) to build. */
        for (j = 0; j < n; j += 8)
        {
            const slong nc = FLINT_MIN(8, n - j);
            slong c;

            for (c = 0; c < nc; c++)
                for (l = 0; l < k; l++)
                    W->bfull[c * k + l] = Bblk + ((j + c) * k + l) * T;

            for (r = 0; r < nrows; r++)
            {
                const slong ca = W->cntA[r];
                const slong * lstA = W->nzA + r * k;
                const double * const ** btab = W->bfullcol;

                if (ca == 0)
                    continue;

                for (i = 0; i < ca; i++)
                    W->aptr[i] = Ablk + (r * k + lstA[i]) * T;
                if (ca < k)   /* A[g+r][l] == 0 for some l */
                {
                    for (c = 0; c < nc; c++)
                        for (i = 0; i < ca; i++)
                            W->bptr[c * k + i] = Bblk + ((j + c) * k + lstA[i]) * T;
                    btab = W->bcol;
                }
                for (c = 0; c < nc; c++)
                    W->zptr[c] = Cblk + (r * cs + j + c) * T;

                _dot_tile(W->zptr, W->aptr, btab, nc, ca, T, nn, ninv);
            }
        }
    }
}

/* tasks o = r*ncols + jj: the entry C[g+r][h+jj] */
static void _worker_ifft(void * varg)
{
    _sd_fft_direct_worker_struct * W = (_sd_fft_direct_worker_struct *) varg;
    const slong cs = W->cstride, nc = W->ncols;
    slong o;

    for (o = W->start; o < W->stop; o++)
    {
        /* the block is ncols wide but strided by cstride */
        const slong oo = (o / nc) * cs + o % nc;
        nmod_poly_struct * c =
            nmod_poly_mat_entry(W->C, W->g + o / nc, W->h + o % nc);
        /* the coefficients nlo .. zh-1 of the product entry, the ones
           above its length being zero */
        const slong zh = FLINT_MIN(W->zlen[oo], W->nhi);

        if (zh <= W->nlo)
        {
            nmod_poly_zero(c);
            continue;
        }

        _tiles_gather(W->X, W->Ct, oo, W->P);
        W->X->domain = FFT_SMALL_OP_PRODUCT;
        nmod_poly_fit_length(c, zh - W->nlo);
        if (W->tr->on)
            _sd_fft_tr_export(c->coeffs, zh - W->nlo, W->X, W->mod, W->P);
        else
        {
            fft_small_ifft(W->X, W->P);
            fft_small_export_nmod_range(c->coeffs, W->X, W->nlo, zh, W->mod, W->P);
        }
        _nmod_poly_set_length(c, zh - W->nlo);
        _nmod_poly_normalise(c);
    }
}

/* split [0, ntasks) over the first `nthreads` worker descriptors and run */
static void _sd_fft_direct_run(void (* func)(void *),
                            _sd_fft_direct_worker_struct * W, slong nthreads,
                            thread_pool_handle * handles, slong ntasks)
{
    slong i;

    if (ntasks < 1)
        return;

    nthreads = FLINT_MIN(nthreads, ntasks);

    for (i = 0; i < nthreads; i++)
    {
        W[i].start = (i + 0) * ntasks / nthreads;
        W[i].stop  = (i + 1) * ntasks / nthreads;
    }

    for (i = nthreads - 1; i > 0; i--)
        thread_pool_wake(global_thread_pool, handles[i - 1], 0, func, W + i);
    func(W + 0);
    for (i = nthreads - 1; i > 0; i--)
        thread_pool_wait(global_thread_pool, handles[i - 1]);
}

/*
    The worker descriptors of a product: the shared context, and per worker
    a scratch transform, taken from buf (nthreads * scratchdbls doubles,
    aligned as fft_small_op_init_borrowed requires), and the pointer tables
    of the pointwise stage. The fields of the current groups of rows and of
    columns (g, nrows, h, ncols) are set by the callers.
*/
static _sd_fft_direct_worker_struct *
_workers_init(slong nthreads, double * buf, ulong scratchdbls,
              const fft_small_plan_struct * P, const _sd_fft_tr_struct * tr,
              const _tiles_struct * At, const _tiles_struct * Bt,
              const _tiles_struct * Ct,
              const nmod_poly_mat_struct * A, const nmod_poly_mat_struct * B,
              nmod_poly_mat_struct * C, nmod_t mod, slong k, slong n,
              slong cstride, ulong T, ulong ntiles, const slong * zlen,
              const slong * nzA, const slong * cntA, slong nlo, slong nhi)
{
    _sd_fft_direct_worker_struct * W =
        FLINT_ARRAY_ALLOC(nthreads, _sd_fft_direct_worker_struct);
    slong w, j;

    for (w = 0; w < nthreads; w++)
    {
        W[w].P = P;
        W[w].At = At; W[w].Bt = Bt; W[w].Ct = Ct;
        W[w].A = A; W[w].B = B; W[w].C = C;
        W[w].mod = mod;
        W[w].k = k; W[w].n = n;
        W[w].g = 0; W[w].nrows = 0;
        W[w].h = 0; W[w].ncols = 0; W[w].cstride = cstride;
        W[w].T = T; W[w].ntiles = ntiles;
        W[w].zlen = zlen;
        W[w].nzA = nzA; W[w].cntA = cntA;
        W[w].nlo = nlo; W[w].nhi = nhi;
        W[w].tr = tr;
        W[w].t = tr->on ? FLINT_ARRAY_ALLOC(_sd_fft_tr_scratch_len(tr), ulong)
                        : NULL;

        fft_small_op_init_borrowed(W[w].X, P, buf + (ulong) w * scratchdbls);
        /* the transforms only write the ztrunc points they use, but
           sd_ifft_trunc works on the whole 2^depth array; zeroing
           once keeps every value it ever sees a finite residue
           (after this, each pass leaves bounded values behind) */
        {
            ulong pi;
            for (pi = 0; pi < P->np; pi++)
                memset(W[w].X->data + pi * P->stride + P->ztrunc, 0,
                       (sd_fft_ctx_data_size(P->depth) - P->ztrunc) * sizeof(double));
        }

        W[w].aptr = FLINT_ARRAY_ALLOC(k, const double *);
        W[w].bptr = FLINT_ARRAY_ALLOC(8 * (ulong) k, const double *);
        W[w].bcol = FLINT_ARRAY_ALLOC(8, const double * const *);
        W[w].bfull = FLINT_ARRAY_ALLOC(8 * (ulong) k, const double *);
        W[w].bfullcol = FLINT_ARRAY_ALLOC(8, const double * const *);
        W[w].zptr = FLINT_ARRAY_ALLOC(8, double *);
        for (j = 0; j < 8; j++)
            W[w].bcol[j] = W[w].bptr + j * k;
        for (j = 0; j < 8; j++)
            W[w].bfullcol[j] = W[w].bfull + j * k;
    }

    return W;
}

static void _workers_clear(_sd_fft_direct_worker_struct * W, slong nthreads)
{
    slong w;
    for (w = 0; w < nthreads; w++)
    {
        flint_free(W[w].aptr);
        flint_free(W[w].bptr);
        flint_free(W[w].bcol);
        flint_free(W[w].bfull);
        flint_free(W[w].bfullcol);
        flint_free(W[w].zptr);
        flint_free(W[w].t);
        fft_small_op_clear(W[w].X);   /* borrowed: frees nothing */
    }
    flint_free(W);
}

/*
    Plan of the cyclic product modulo x^L - 1, L = _nmod_poly_mat_wrap_length(N),
    with output coefficients [0, N) (see _nmod_poly_mat_mul_wrap_sd_fft_direct):
    the operands are reduced modulo x^L - 1, so that at most
    k * min(lenA, lenB, L) products of two residues accumulate onto one output
    coefficient. The window [0, N) of a convolution of length L, a power of
    two at least 16, is such a plan: fft_small_plan_init_nmod is used rather
    than fft_small_plan_init_nmod_cyclic since it offers the direct
    single-prime transform (as in FLINT's _mul_precomp_init), forced as in
    _sd_fft_mulmid_plan_init. Returns 0 if no plan exists.
*/
static int _sd_fft_wrap_plan_init(fft_small_plan_t P, _sd_fft_tr_struct * tr,
                                  mpn_ctx_struct * R, slong k, slong lenA,
                                  slong lenB, slong N, nmod_t mod)
{
    const ulong L = _nmod_poly_mat_wrap_length(N);
    const ulong len_bound = (ulong) k * n_min(L, n_min(lenA, lenB));

    tr->on = 0;
    tr->revA = 0;
    tr->sn = 0;
    tr->lead = 0;
    tr->gn = 0;

    return fft_small_plan_init_nmod(P, R, 0, N, L, L, len_bound,
                                    2 * NMOD_BITS(mod), mod, UWORD_MAX);
}

/*
    The driver: C = the coefficients nlo, ..., nhi-1 of A * B, where the
    entries of A and B have length at most lenA and lenB (both > 0) and
    0 <= nlo < nhi <= lenA + lenB - 1; a plain product is nlo = 0,
    nhi = lenA + lenB - 1. C must not alias A or B, m, k, n are nonzero.
    membytes is the soft bound on the memory for the transforms, 0 for
    the default. With wrap = 1, nlo = 0 and C is the cyclic product modulo
    x^L - 1, L = _nmod_poly_mat_wrap_length(nhi), truncated at nhi (see
    _nmod_poly_mat_mul_wrap_sd_fft_direct); the entries of A and B may be
    longer than L, and nhi at most L (not lenA + lenB - 1).
*/
static void _sd_fft_direct(nmod_poly_mat_t C,
                           const nmod_poly_mat_t A, slong lenA,
                           const nmod_poly_mat_t B, slong lenB,
                           slong nlo, slong nhi, ulong membytes, int wrap)
{
    const slong m = A->r;
    const slong k = A->c;
    const slong n = B->c;

    nmod_t mod;
    nmod_init(&mod, A->modulus);

    /* plan: output window [nlo, nhi) of the product of length zn, or the
       transposed product when it is shorter (see _sd_fft_mulmid_plan_init);
       either way at most k * min(lenA, lenB) products of two residues
       accumulate onto one output coefficient */
    const ulong zn = (ulong) lenA + lenB - 1;
    const ulong len_bound = (ulong) k * n_min(lenA, lenB);
    mpn_ctx_struct * R = get_default_mpn_ctx();
    fft_small_plan_t P;
    _sd_fft_tr_struct tr[1];

    if (wrap ? !_sd_fft_wrap_plan_init(P, tr, R, k, lenA, lenB, nhi, mod)
             : !_sd_fft_mulmid_plan_init(P, tr, R, lenA, lenB, nlo, nhi, len_bound, mod))
    {
        /* bound beyond the capacity of the eight primes: needs
           k * min(lenA, lenB) > 2^(400 - 2*64), which no representable
           matrix reaches; the wrapped product has no fallback */
        FLINT_ASSERT(!wrap);
        if (nlo == 0 && (ulong) nhi == zn)
            nmod_poly_mat_mul(C, A, B);
        else
            _nmod_poly_mat_mulmid_naive(C, A, lenA, B, lenB, nlo, nhi);
        return;
    }

    TIMING_DECL

    const ulong np = P->np;
    const ulong ztrunc = P->ztrunc;
    const ulong scratchdbls = fft_small_op_sizeof_data(P) / sizeof(double);
    const ulong opdbls = np * ztrunc;   /* tile-major footprint of one transform */

    /* tile: T points, T | ztrunc, 16 <= T <= BLK_SZ, 8*k*T*8 within budget */
    ulong T = n_min(ztrunc, BLK_SZ);
#ifdef PML_MUL_SD_FFT_DIRECT_TIMING
    ulong tile_budget = getenv("PML_TILE_BUDGET")
        ? strtoul(getenv("PML_TILE_BUDGET"), NULL, 10)
        : NMOD_POLY_MAT_MUL_SD_FFT_DIRECT_TILE_BUDGET;
    if (getenv("PML_T")) { T = strtoul(getenv("PML_T"), NULL, 10); tile_budget = UWORD_MAX; }
#else
    const ulong tile_budget = NMOD_POLY_MAT_MUL_SD_FFT_DIRECT_TILE_BUDGET;
#endif
    while (T > 16 && 8 * (ulong) k * T * sizeof(double) > tile_budget)
        T /= 2;
    const ulong ntiles = ztrunc / T;

    /* threads: one task is one transform or one (prime, tile) pair, so
       there is little to gain below a few entries; there, letting the
       fft_small calls thread over the primes themselves is better */
    thread_pool_handle * handles = NULL;
    slong nworkers = 0;
    slong nthreads = 1;

    if ((ulong) m * k * n >= 4
        && (ulong) m * k * n * np * ztrunc >= (UWORD(1) << 20))
    {
        nworkers = flint_request_threads(&handles, flint_get_num_threads());
        nthreads = nworkers + 1;
    }

    /* Grouping. NRG rows of A and C, NCG columns of B and C are held at
       a time, so that the storage
           k*NCG (B) + NRG*k (A) + NRG*NCG (C) + nthreads scratch
       transforms stays within the budget. Grouping rows is free, so it
       is used first and as much as needed; grouping columns costs one
       transform of A per group of columns, so it is used only when the
       transforms of B alone (plus one row) do not fit. */
    /* words of the operands and of the result, as the scale of the bound
       on the transforms (see NMOD_POLY_MAT_MUL_SD_FFT_DIRECT_MEM_FLOOR) */
    const ulong opwords = (ulong) m * k * lenA + (ulong) k * n * lenB
                          + (ulong) m * n * (nhi - nlo);
    ulong bbytes = (membytes != 0)
                   ? membytes
                   : n_max(NMOD_POLY_MAT_MUL_SD_FFT_DIRECT_MEM_FLOOR,
                           2 * opwords * sizeof(ulong));
#ifdef PML_MUL_SD_FFT_DIRECT_TIMING
    if (membytes == 0 && getenv("PML_MEM_BUDGET"))
        bbytes = strtoul(getenv("PML_MEM_BUDGET"), NULL, 10);
#endif

    slong NRG, NCG;
    {
        const ulong budget = bbytes / (opdbls * sizeof(double));
        const ulong scratch = ((ulong) nthreads * scratchdbls + opdbls - 1) / opdbls;
        const ulong avail = (budget > scratch + 2) ? budget - scratch : 2;

        NCG = n;
        if ((ulong) k * n + (ulong) (k + n) > avail)
        {
            /* give about half of what is left to the transforms of B */
            NCG = (slong) (avail / (2 * (ulong) k + 1));
            NCG = FLINT_MAX(NCG, 1);
            NCG = FLINT_MIN(NCG, n);
        }

        {
            const ulong fixed = (ulong) k * NCG;
            const ulong per_row = (ulong) k + NCG;
            NRG = (avail > fixed) ? (slong) ((avail - fixed) / per_row) : 1;
            NRG = FLINT_MAX(NRG, 1);
            NRG = FLINT_MIN(NRG, m);
        }
    }

    /* storage: the per-thread scratch ops first, since they are the only
       part with an alignment requirement (fft_small_op_init_borrowed
       wants 4096 bytes, and fft_small_op_sizeof_data is a multiple of
       that, so the tile regions that follow are aligned as well), then
       the tiles of B (k*NCG transforms), of the current rows of A
       (NRG*k) and of C (NRG*NCG) */
    const ulong nbytes = ((ulong) nthreads * scratchdbls
                          + ((ulong) k * NCG + (ulong) NRG * (k + NCG)) * opdbls)
                         * sizeof(double);
    double * buf = _sd_fft_direct_alloc(R, nbytes, bbytes);
    double * tilebuf = buf + (ulong) nthreads * scratchdbls;
    _tiles_struct Bt = { tilebuf, (ulong) k * NCG, ntiles, T };
    _tiles_struct At = { Bt.data + Bt.nops * opdbls, (ulong) NRG * k, ntiles, T };
    _tiles_struct Ct = { At.data + At.nops * opdbls, (ulong) NRG * NCG, ntiles, T };

    /* structure of the products, for the current block of rows and
       columns: nzA[r*k ..] lists the l with A[g+r][l] != 0 (cntA[r] of
       them) and rowmaxA[r] is the largest of their lengths; cdegB[j] is
       the degree of the column j of B, -1 for a zero column, and does not
       depend on the grouping, so it is taken once for the whole of B;
       zlen[r*NCG+jj] bounds the length of C[g+r][h+jj], and is zero when
       that entry is known to vanish */
    slong * zlen = FLINT_ARRAY_ALLOC((ulong) NRG * NCG, slong);
    slong * nzA = FLINT_ARRAY_ALLOC((ulong) NRG * k, slong);
    slong * cntA = FLINT_ARRAY_ALLOC(NRG, slong);
    slong * rowmaxA = FLINT_ARRAY_ALLOC(NRG, slong);
    slong * cdegB = FLINT_ARRAY_ALLOC(n, slong);
    nmod_poly_mat_column_degree(cdegB, B, NULL);

    _sd_fft_direct_worker_struct * W =
        _workers_init(nthreads, buf, scratchdbls, P, tr, &At, &Bt, &Ct,
                      A, B, C, mod, k, n, NCG, T, ntiles, zlen, nzA, cntA,
                      nlo, nhi);

    slong g, h;
    for (h = 0; h < n; h += NCG)
    {
        const slong ncols = FLINT_MIN(NCG, n - h);
        slong r, j, l, w;

        for (w = 0; w < nthreads; w++)
        {
            W[w].h = h;
            W[w].ncols = ncols;
        }

        /* B: op jj*k + l <- transform of B[l][h+jj] (column major, so
           that the transforms of a column of B are consecutive) */
        _sd_fft_direct_run(_worker_fft_B, W, nthreads, handles, ncols * k);

        TIMING_MARK(_tB);

        for (g = 0; g < m; g += NRG)
        {
            const slong nrows = FLINT_MIN(NRG, m - g);

            for (w = 0; w < nthreads; w++)
            {
                W[w].g = g;
                W[w].nrows = nrows;
            }

            _sd_fft_direct_run(_worker_fft_A, W, nthreads, handles, nrows * k);

            for (r = 0; r < nrows; r++)
            {
                slong cnt = 0, rmax = 0;
                for (l = 0; l < k; l++)
                {
                    const nmod_poly_struct * a = nmod_poly_mat_entry(A, g + r, l);
                    if (_entry_A_nonzero(a, tr))
                    {
                        nzA[r * k + cnt++] = l;
                        rmax = FLINT_MAX(rmax, a->length);
                    }
                }
                cntA[r] = cnt;
                rowmaxA[r] = rmax;
            }

            /* bounds on the lengths of entries of C */
            for (r = 0; r < nrows; r++)
                for (j = 0; j < ncols; j++)
                {
                    const int nz = (cntA[r] > 0 && cdegB[h + j] >= 0);
                    zlen[r * NCG + j] = nz ? rowmaxA[r] + cdegB[h + j] : 0;
                }
            TIMING_MARK(_tA);

            _sd_fft_direct_run(_worker_pointwise, W, nthreads, handles,
                            (slong) (np * ntiles));

            TIMING_MARK(_tP);

            _sd_fft_direct_run(_worker_ifft, W, nthreads, handles, nrows * ncols);

            TIMING_MARK(_tC);
        }
    }

    TIMING_PRINT;

    _workers_clear(W, nthreads);
    flint_free(rowmaxA);
    flint_free(cdegB);
    flint_free(zlen);
    flint_free(nzA);
    flint_free(cntA);
    _sd_fft_direct_free(buf, nbytes, bbytes);
    flint_give_back_threads(handles, nworkers);
    fft_small_plan_clear(P);
}

void nmod_poly_mat_mul_sd_fft_direct(nmod_poly_mat_t C,
                                  const nmod_poly_mat_t A,
                                  const nmod_poly_mat_t B)
{
    const slong m = A->r;
    const slong k = A->c;
    const slong n = B->c;
    const slong lenA = nmod_poly_mat_max_length(A);
    const slong lenB = nmod_poly_mat_max_length(B);

    if (m == 0 || n == 0)
        return;

    if (k == 0 || lenA == 0 || lenB == 0)
    {
        nmod_poly_mat_zero(C);
        return;
    }

    if (C == A || C == B)
    {
        nmod_poly_mat_t T;
        nmod_poly_mat_init(T, m, n, A->modulus);
        nmod_poly_mat_mul_sd_fft_direct(T, A, B);
        nmod_poly_mat_swap_entrywise(C, T);
        nmod_poly_mat_clear(T);
        return;
    }

    _sd_fft_direct(C, A, lenA, B, lenB, 0, lenA + lenB - 1, 0, 0);
}

void _nmod_poly_mat_mulmid_sd_fft_direct_bounded(nmod_poly_mat_t res,
                                        const nmod_poly_mat_t pmat1, slong len1,
                                        const nmod_poly_mat_t pmat2, slong len2,
                                        slong nlo, slong nhi, ulong membytes)
{
    const slong m = pmat1->r;
    const slong k = pmat1->c;
    const slong n = pmat2->c;

    if (m == 0 || n == 0)
        return;

    nhi = FLINT_MIN(nhi, len1 + len2 - 1);
    if (k == 0 || len1 <= 0 || len2 <= 0 || nlo >= nhi)
    {
        nmod_poly_mat_zero(res);
        return;
    }

    if (res == pmat1 || res == pmat2)
    {
        nmod_poly_mat_t T;
        nmod_poly_mat_init(T, m, n, pmat1->modulus);
        _nmod_poly_mat_mulmid_sd_fft_direct_bounded(T, pmat1, len1, pmat2, len2,
                                                    nlo, nhi, membytes);
        nmod_poly_mat_swap_entrywise(res, T);
        nmod_poly_mat_clear(T);
        return;
    }

    _sd_fft_direct(res, pmat1, len1, pmat2, len2, nlo, nhi, membytes, 0);
}

void _nmod_poly_mat_mulmid_sd_fft_direct(nmod_poly_mat_t res,
                                        const nmod_poly_mat_t pmat1, slong len1,
                                        const nmod_poly_mat_t pmat2, slong len2,
                                        slong nlo, slong nhi)
{
    _nmod_poly_mat_mulmid_sd_fft_direct_bounded(res, pmat1, len1, pmat2, len2,
                                                nlo, nhi, 0);
}

void _nmod_poly_mat_mul_wrap_sd_fft_direct(nmod_poly_mat_t res,
                                           const nmod_poly_mat_t pmat1, slong len1,
                                           const nmod_poly_mat_t pmat2, slong len2,
                                           slong N)
{
    const slong m = pmat1->r;
    const slong k = pmat1->c;
    const slong n = pmat2->c;

    if (m == 0 || n == 0)
        return;

    if (k == 0 || len1 <= 0 || len2 <= 0 || N <= 0)
    {
        nmod_poly_mat_zero(res);
        return;
    }

    if (res == pmat1 || res == pmat2)
    {
        nmod_poly_mat_t T;
        nmod_poly_mat_init(T, m, n, pmat1->modulus);
        _nmod_poly_mat_mul_wrap_sd_fft_direct(T, pmat1, len1, pmat2, len2, N);
        nmod_poly_mat_swap_entrywise(res, T);
        nmod_poly_mat_clear(T);
        return;
    }

    _sd_fft_direct(res, pmat1, len1, pmat2, len2, 0, N, 0, 1);
}

/* ------------------------------------------------------------------------ */
/* precomputed transforms of the right operand                              */
/* ------------------------------------------------------------------------ */

/*
    Repeated products by a fixed right operand B (k x n): the plan, for
    left operands A with entries of length at most lenA and the window
    [nlo, nhi), and the transforms of the entries of B (scaled by the
    normalization factors, as in _worker_fft_B) are computed once, and kept
    in the tile layout of the pointwise stage, in storage owned by the
    precomputation. A product then costs the transforms of the entries of
    A, the pointwise products and the inverse transforms of the entries of
    C, as in _sd_fft_direct; the k*n transforms of B are not redone. For a
    single row of A, as in Dixon's lifting, those were most of the cost.

    The window may be shortened at each product, to [nlo, nhi') with
    nhi' <= nhi, and the entries of A may be shorter than lenA: the plan
    stays valid (for a cyclic window plan, the coefficients the cyclic
    convolution folds back still land below nlo; for the transposed
    product, the entries of the reversed side are reversed to the bound
    sn = min(lenA, lenB), and those of the other side are read on the
    coefficients of the shift, whatever their length).
*/
typedef struct
{
    fft_small_plan_t P;
    _sd_fft_tr_struct tr[1];
    _tiles_struct Bt;       /* the transforms of B, data owned */
    slong * cdegB;          /* column degrees of B, -1 for a zero column */
    nmod_t mod;
    slong k;
    slong n;
    slong lenA;
    slong nlo;
    slong nhi;
}
_sd_fft_direct_precomp_right_struct;

/* wrap = 1: the cyclic plan of _nmod_poly_mat_mul_wrap_sd_fft_direct, with
   nlo = 0 and nhi = N (at most L, whatever lenA + lenB - 1) */
static void * _precomp_right_init(const nmod_poly_mat_t B, slong lenA, slong lenB,
                                  slong nlo, slong nhi, ulong maxbytes, int wrap)
{
    const slong k = B->r;
    const slong n = B->c;
    _sd_fft_direct_precomp_right_struct * S;

    if (k == 0 || n == 0 || lenA <= 0 || lenB <= 0
        || nlo < 0 || (!wrap && nhi > lenA + lenB - 1) || nlo >= nhi)
        return NULL;

    S = flint_malloc(sizeof(_sd_fft_direct_precomp_right_struct));
    nmod_init(&S->mod, B->modulus);

    mpn_ctx_struct * R = get_default_mpn_ctx();
    const ulong len_bound = (ulong) k * n_min(lenA, lenB);
    if (wrap ? !_sd_fft_wrap_plan_init(S->P, S->tr, R, k, lenA, lenB, nhi, S->mod)
             : !_sd_fft_mulmid_plan_init(S->P, S->tr, R, lenA, lenB, nlo, nhi, len_bound, S->mod))
    {
        flint_free(S);
        return NULL;
    }

    const ulong np = S->P->np;
    const ulong ztrunc = S->P->ztrunc;
    const ulong opdbls = np * ztrunc;
    const ulong bbytes = n_round_up((ulong) k * n * opdbls * sizeof(double),
                                    FLINT_FFT_SMALL_ALIGNMENT);
    if (maxbytes != 0 && bbytes > maxbytes)
    {
        fft_small_plan_clear(S->P);
        flint_free(S);
        return NULL;
    }

    /* same tile size as _sd_fft_direct for the inner dimension k */
    ulong T = n_min(ztrunc, BLK_SZ);
    while (T > 16 && 8 * (ulong) k * T * sizeof(double)
                     > NMOD_POLY_MAT_MUL_SD_FFT_DIRECT_TILE_BUDGET)
        T /= 2;

    S->Bt.data = flint_aligned_alloc(FLINT_FFT_SMALL_ALIGNMENT, bbytes);
    S->Bt.nops = (ulong) k * n;
    S->Bt.ntiles = ztrunc / T;
    S->Bt.T = T;
    S->k = k;
    S->n = n;
    S->lenA = lenA;
    S->nlo = nlo;
    S->nhi = nhi;
    S->cdegB = FLINT_ARRAY_ALLOC(n, slong);
    nmod_poly_mat_column_degree(S->cdegB, B, NULL);

    /* transforms of B, as in _sd_fft_direct */
    thread_pool_handle * handles = NULL;
    slong nworkers = 0;
    slong nthreads = 1;
    if ((ulong) k * n >= 4 && (ulong) k * n * opdbls >= (UWORD(1) << 20))
    {
        nworkers = flint_request_threads(&handles, flint_get_num_threads());
        nthreads = nworkers + 1;
    }

    const ulong scratchdbls = fft_small_op_sizeof_data(S->P) / sizeof(double);
    const ulong nbytes = (ulong) nthreads * scratchdbls * sizeof(double);
    double * buf = _sd_fft_direct_alloc(R, nbytes, NMOD_POLY_MAT_MUL_SD_FFT_DIRECT_MEM_FLOOR);
    _sd_fft_direct_worker_struct * W =
        _workers_init(nthreads, buf, scratchdbls, S->P, S->tr, NULL, &S->Bt, NULL,
                      NULL, B, NULL, S->mod, k, n, n, T, S->Bt.ntiles,
                      NULL, NULL, NULL, nlo, nhi);
    {
        slong w;
        for (w = 0; w < nthreads; w++)
        {
            W[w].h = 0;
            W[w].ncols = n;
        }
    }

    _sd_fft_direct_run(_worker_fft_B, W, nthreads, handles, n * k);

    _workers_clear(W, nthreads);
    _sd_fft_direct_free(buf, nbytes, NMOD_POLY_MAT_MUL_SD_FFT_DIRECT_MEM_FLOOR);
    flint_give_back_threads(handles, nworkers);

    return S;
}

void * _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right_init(const nmod_poly_mat_t B,
                                                              slong lenA, slong lenB,
                                                              slong nlo, slong nhi,
                                                              ulong maxbytes)
{
    return _precomp_right_init(B, lenA, lenB, nlo, nhi, maxbytes, 0);
}

void * _nmod_poly_mat_mul_wrap_sd_fft_direct_precomp_right_init(const nmod_poly_mat_t B,
                                                                slong lenA, slong lenB,
                                                                slong N, ulong maxbytes)
{
    return _precomp_right_init(B, lenA, lenB, 0, N, maxbytes, 1);
}

void _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right(nmod_poly_mat_t C,
                                                       const nmod_poly_mat_t A,
                                                       const void * pre, slong nhi)
{
    const _sd_fft_direct_precomp_right_struct * S =
        (const _sd_fft_direct_precomp_right_struct *) pre;
    const _sd_fft_tr_struct * tr = S->tr;
    const slong m = A->r;
    const slong k = S->k;
    const slong n = S->n;
    const slong nlo = S->nlo;

    if (m == 0)
        return;

    /* the plan of S, with the primes of the context of this thread: those of
       the thread which made S may have been freed since. The contexts of all
       threads have the same primes; a direct transform is owned by S */
    mpn_ctx_struct * R = get_default_mpn_ctx();
    fft_small_plan_t P;
    *P = *S->P;
    P->R = R;
    P->crts = R->crts;
    P->ffts = S->P->use_direct_fft ? S->P->ffts : R->ffts;

    const ulong np = P->np;
    const ulong ztrunc = P->ztrunc;
    const ulong opdbls = np * ztrunc;
    const ulong scratchdbls = fft_small_op_sizeof_data(P) / sizeof(double);
    const ulong T = S->Bt.T;
    const ulong ntiles = S->Bt.ntiles;

    /* threads, as in _sd_fft_direct */
    thread_pool_handle * handles = NULL;
    slong nworkers = 0;
    slong nthreads = 1;
    if ((ulong) m * k * n >= 4
        && (ulong) m * k * n * np * ztrunc >= (UWORD(1) << 20))
    {
        nworkers = flint_request_threads(&handles, flint_get_num_threads());
        nthreads = nworkers + 1;
    }

    /* grouping of the rows of A and C, as in _sd_fft_direct, the
       transforms of B being stored elsewhere */
    const ulong opwords = (ulong) m * k * S->lenA + (ulong) m * n * (nhi - nlo);
    const ulong bbytes = n_max(NMOD_POLY_MAT_MUL_SD_FFT_DIRECT_MEM_FLOOR,
                               2 * opwords * sizeof(ulong));
    slong NRG;
    {
        const ulong budget = bbytes / (opdbls * sizeof(double));
        const ulong scratch = ((ulong) nthreads * scratchdbls + opdbls - 1) / opdbls;
        const ulong avail = (budget > scratch + 2) ? budget - scratch : 2;
        NRG = (slong) (avail / ((ulong) k + n));
        NRG = FLINT_MAX(NRG, 1);
        NRG = FLINT_MIN(NRG, m);
    }

    const ulong nbytes = ((ulong) nthreads * scratchdbls
                          + (ulong) NRG * (k + n) * opdbls) * sizeof(double);
    double * buf = _sd_fft_direct_alloc(R, nbytes, bbytes);
    double * tilebuf = buf + (ulong) nthreads * scratchdbls;
    _tiles_struct At = { tilebuf, (ulong) NRG * k, ntiles, T };
    _tiles_struct Ct = { At.data + At.nops * opdbls, (ulong) NRG * n, ntiles, T };

    slong * zlen = FLINT_ARRAY_ALLOC((ulong) NRG * n, slong);
    slong * nzA = FLINT_ARRAY_ALLOC((ulong) NRG * k, slong);
    slong * cntA = FLINT_ARRAY_ALLOC(NRG, slong);
    slong * rowmaxA = FLINT_ARRAY_ALLOC(NRG, slong);

    _sd_fft_direct_worker_struct * W =
        _workers_init(nthreads, buf, scratchdbls, P, tr, &At, &S->Bt, &Ct,
                      A, NULL, C, S->mod, k, n, n, T, ntiles, zlen, nzA, cntA,
                      nlo, nhi);

    slong g, r, j, l, w;
    for (w = 0; w < nthreads; w++)
    {
        W[w].h = 0;
        W[w].ncols = n;
    }

    for (g = 0; g < m; g += NRG)
    {
        const slong nrows = FLINT_MIN(NRG, m - g);

        for (w = 0; w < nthreads; w++)
        {
            W[w].g = g;
            W[w].nrows = nrows;
        }

        _sd_fft_direct_run(_worker_fft_A, W, nthreads, handles, nrows * k);

        for (r = 0; r < nrows; r++)
        {
            slong cnt = 0, rmax = 0;
            for (l = 0; l < k; l++)
            {
                const nmod_poly_struct * a = nmod_poly_mat_entry(A, g + r, l);
                if (_entry_A_nonzero(a, tr))
                {
                    nzA[r * k + cnt++] = l;
                    rmax = FLINT_MAX(rmax, a->length);
                }
            }
            cntA[r] = cnt;
            rowmaxA[r] = rmax;
        }

        for (r = 0; r < nrows; r++)
            for (j = 0; j < n; j++)
            {
                const int nz = (cntA[r] > 0 && S->cdegB[j] >= 0);
                zlen[r * n + j] = nz ? rowmaxA[r] + S->cdegB[j] : 0;
            }

        _sd_fft_direct_run(_worker_pointwise, W, nthreads, handles,
                           (slong) (np * ntiles));

        _sd_fft_direct_run(_worker_ifft, W, nthreads, handles, nrows * n);
    }

    _workers_clear(W, nthreads);
    flint_free(rowmaxA);
    flint_free(zlen);
    flint_free(nzA);
    flint_free(cntA);
    _sd_fft_direct_free(buf, nbytes, bbytes);
    flint_give_back_threads(handles, nworkers);
}

void _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right_clear(void * pre)
{
    _sd_fft_direct_precomp_right_struct * S = (_sd_fft_direct_precomp_right_struct *) pre;
    if (S == NULL)
        return;
    flint_aligned_free(S->Bt.data);
    flint_free(S->cdegB);
    fft_small_plan_clear(S->P);
    flint_free(S);
}

#else  /* PML_HAVE_MACHINE_VECTORS */

void nmod_poly_mat_mul_sd_fft_direct(nmod_poly_mat_t C,
                                  const nmod_poly_mat_t A,
                                  const nmod_poly_mat_t B)
{
    nmod_poly_mat_mul(C, A, B);
}

void _nmod_poly_mat_mulmid_sd_fft_direct_bounded(nmod_poly_mat_t res,
                                        const nmod_poly_mat_t pmat1, slong len1,
                                        const nmod_poly_mat_t pmat2, slong len2,
                                        slong nlo, slong nhi, ulong membytes)
{
    (void) membytes;
    _nmod_poly_mat_mulmid_naive(res, pmat1, len1, pmat2, len2, nlo, nhi);
}

void _nmod_poly_mat_mulmid_sd_fft_direct(nmod_poly_mat_t res,
                                        const nmod_poly_mat_t pmat1, slong len1,
                                        const nmod_poly_mat_t pmat2, slong len2,
                                        slong nlo, slong nhi)
{
    _nmod_poly_mat_mulmid_naive(res, pmat1, len1, pmat2, len2, nlo, nhi);
}

void * _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right_init(const nmod_poly_mat_t B,
                                                              slong lenA, slong lenB,
                                                              slong nlo, slong nhi,
                                                              ulong maxbytes)
{
    (void) B; (void) lenA; (void) lenB; (void) nlo; (void) nhi; (void) maxbytes;
    return NULL;
}

void * _nmod_poly_mat_mul_wrap_sd_fft_direct_precomp_right_init(const nmod_poly_mat_t B,
                                                                slong lenA, slong lenB,
                                                                slong N, ulong maxbytes)
{
    (void) B; (void) lenA; (void) lenB; (void) N; (void) maxbytes;
    return NULL;
}

void _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right(nmod_poly_mat_t C,
                                                       const nmod_poly_mat_t A,
                                                       const void * pre, slong nhi)
{
    /* unreachable: without machine vectors, the initializations return
       NULL, and their callers then use nmod_poly_mat_mulmid */
    (void) C; (void) A; (void) pre; (void) nhi;
    flint_throw(FLINT_ERROR, "_nmod_poly_mat_mulmid_sd_fft_direct_precomp_right: not available\n");
}

void _nmod_poly_mat_mulmid_sd_fft_direct_precomp_right_clear(void * pre)
{
    (void) pre;
}

#endif  /* PML_HAVE_MACHINE_VECTORS */
