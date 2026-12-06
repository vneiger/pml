/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_MAT_KRYLOV_IMPL_H
#define NMOD_MAT_KRYLOV_IMPL_H

#include <flint/nmod_mat.h>

#include "nmod_mat_extra.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
    Internal interface of the Krylov functions (krylov_*.c).

    Notation: V is m x D with rows V_0, ..., V_{m-1}, M is D x D, s is a
    shift (m integers), beta is a list of degree bounds (m nonnegative
    integers). The Krylov matrix K_{s,beta}(V, M) is formed by the rows
    V_i M^e for 0 <= e <= beta_i, sorted by increasing (s_i + e, i). The pair
    (i, e) designates the row V_i M^e.

    The multiplication matrix M is described by an "operator": either a
    dense matrix, or a Jordan matrix given by the eigenvalues and sizes of
    its blocks. The Jordan block b, of size D_b and eigenvalue x_b, is
    x_b I + Z with Z the upper shift matrix (ones on the superdiagonal), so
    that on the row vector v of length D_b, (v (x_b I + Z))_c = x_b v_c +
    v_{c-1} (with v_{-1} = 0).

    Mosaic companion kind: the D positions are split into t chains;
    chain b has d_b >= 1 positions, from its bottom to its top, listed as
    the entries perm[o_b], ..., perm[o_b + d_b - 1] of a permutation perm
    of 0, ..., D-1, with o_b = d_0 + ... + d_{b-1} (perm == NULL: the
    identity, the chains are then contiguous). The row of M at a position
    which is not a top is the unit vector of the next position of its
    chain; the row of M at the top of chain b is row b of a t x D matrix
    R (the flat layout of the general rows). So, for a row vector v,
    v M = shiftdrop(v) + top(v) R, where shiftdrop moves each entry to the
    next position of its chain and drops the tops, and top(v) is the
    vector (v at the top of chain b)_b. This is the matrix of the
    multiplication by a variable in a monomial basis closed under
    division, one chain per monomial not divisible by this variable;
    several such operators can share one ordering of the basis, each with
    its own chains (perm).
*/

#define _NMOD_MAT_KRYLOV_DENSE 0     /* dense matrix */
#define _NMOD_MAT_KRYLOV_SHIFT 1     /* Jordan, all eigenvalues zero */
#define _NMOD_MAT_KRYLOV_DIAGONAL 2  /* Jordan, all blocks of size one */
#define _NMOD_MAT_KRYLOV_JORDAN 3    /* Jordan, general */
#define _NMOD_MAT_KRYLOV_MOSAIC_COMPANION 4 /* mosaic companion */

typedef struct
{
    int kind;
    slong D;                    /* dimension */
    nmod_t mod;
    const nmod_mat_struct * M;  /* dense kind: the matrix */
    slong logpow;               /* dense kind: powers M^(2^t), t <= logpow,
                                   may be used to generate rows (see
                                   _nmod_mat_krylov_basis_iter); 0: M only,
                                   negative: automatic choice (default) */
    slong powruns;              /* chunks with more than powruns indices
                                   only use M (0: no limit); ignored by
                                   the automatic choice */
    slong mpdeg;                /* degree of the minimal polynomial of M
                                   (Jordan kinds; D for the dense kind):
                                   degree bounds are capped at mpdeg */
    int predict;                /* budget of the indices in a chunk (see
                                   _nmod_mat_krylov_basis_iter): 1 (default)
                                   from the generic profile until an index
                                   stops before its predicted rows, 0 never
                                   (max(1, f_i) only), 2 always (tests) */
    slong nblocks;              /* Jordan kinds: number of blocks; mosaic
                                   companion kind: number of chains t */
    nn_ptr eig;                 /* eigenvalues (reduced), NULL for SHIFT */
    slong * off;                /* block or chain offsets, nblocks + 1
                                   entries (chain order) */
    const nmod_mat_struct * R;  /* mosaic companion kind: the t x D matrix
                                   of the rows of M at the tops
                                   (referenced) */
    slong * top;                /* mosaic companion kind: position of the
                                   top of each chain (t entries) */
    slong * upos, * usrc;       /* mosaic companion kind, chains not
                                   contiguous: (v M)[upos[u]] gets
                                   v[usrc[u]] for u < D - t; NULL if
                                   contiguous */
}
_nmod_mat_krylov_op_struct;

typedef _nmod_mat_krylov_op_struct _nmod_mat_krylov_op_t[1];

/* the operator only references M (dense case); eig and sizes are copied;
   eig == NULL means all eigenvalues zero, sizes == NULL all sizes one */
void _nmod_mat_krylov_op_init_dense(_nmod_mat_krylov_op_t op,
        const nmod_mat_t M);
void _nmod_mat_krylov_op_init_jordan(_nmod_mat_krylov_op_t op,
        nn_srcptr eig, const slong * sizes, slong nblocks, nmod_t mod);

/*
    Mosaic companion kind (see above): nchains chains of sizes
    sizes[0..nchains) (NULL: all of size one), positions given by perm (D
    entries, NULL: the identity), R the nchains x D matrix of the rows of M
    at the tops (reduced entries), which the operator references; sizes
    and perm are copied. D is the sum of the sizes. Throws if a size is not
    positive, if R is not nchains x D or if perm is not a permutation of
    0, ..., D-1. No powers of M are used (logpow is ignored) and mpdeg = D.
*/
void _nmod_mat_krylov_op_init_mosaic_companion(_nmod_mat_krylov_op_t op,
        const nmod_mat_t R, const slong * sizes, slong nchains,
        const slong * perm);

void _nmod_mat_krylov_op_clear(_nmod_mat_krylov_op_t op);

/* out = in * M, single row, out and in must not overlap (not the dense
   kind) */
void _nmod_mat_krylov_op_apply_vec(nn_ptr out, nn_srcptr in,
        const _nmod_mat_krylov_op_t op);

/*
    Out = In * M for c x D matrices (windows allowed), Out and In not
    overlapping, any kind: one product by M for the dense kind; for the
    mosaic companion kind, the tops of the c rows times R, in one product
    or row by row (see krylov_op.c), plus shiftdrop; row by row otherwise.
*/
void _nmod_mat_krylov_op_apply(nmod_mat_t Out, const nmod_mat_t In,
        const _nmod_mat_krylov_op_t op);

/* M (D x D) is set to the matrix of the operator */
void _nmod_mat_krylov_op_get_dense(nmod_mat_t M,
        const _nmod_mat_krylov_op_t op);

/* gathers the columns cols[0..c) of A (rows 0..r) into the r x c matrix G */
void _nmod_mat_krylov_gather_cols(nmod_mat_t G, const nmod_mat_t A,
        const slong * cols, slong r, slong c);

/*
    Binary min-heap of row indices i, ordered by (key[i], i); h has room
    for all indices, *len is the current number of elements.
*/
FLINT_FORCE_INLINE int
_nmod_mat_krylov_less(const slong * key, slong a, slong b)
{
    return key[a] < key[b] || (key[a] == key[b] && a < b);
}

FLINT_FORCE_INLINE void
_nmod_mat_krylov_heap_push(slong * h, slong * len, slong i, const slong * key)
{
    slong c = (*len)++, p;

    while (c > 0)
    {
        p = (c - 1) / 2;
        if (!_nmod_mat_krylov_less(key, i, h[p]))
            break;
        h[c] = h[p];
        c = p;
    }

    h[c] = i;
}

FLINT_FORCE_INLINE slong
_nmod_mat_krylov_heap_pop(slong * h, slong * len, const slong * key)
{
    slong top = h[0], last, c = 0, ch, hl;

    hl = --(*len);
    last = h[hl];

    while ((ch = 2 * c + 1) < hl)
    {
        if (ch + 1 < hl && _nmod_mat_krylov_less(key, h[ch + 1], h[ch]))
            ch++;
        if (!_nmod_mat_krylov_less(key, h[ch], last))
            break;
        h[c] = h[ch];
        c = ch;
    }

    if (hl > 0)
        h[c] = last;

    return top;
}

/*
    A shift equivalent to s = shift (NULL: zero shift) for degree bounds at
    most bmax: writes in t (m entries) a shift with entries in
    [0, (m - 1)(bmax + 1)] such that the order (t_i + e, i) for
    0 <= e <= bmax coincides with the order (s_i + e, i), by replacing the
    gaps larger than bmax + 1 between the sorted shift entries by bmax + 1.
    This avoids overflows with arbitrary slong shift entries.
*/
void _nmod_mat_krylov_normalize_shift(slong * t, const slong * shift,
        slong m, slong bmax);

/*
    Fills beta (m entries) with the degree bounds: degrees[i], or D if
    degrees is NULL; if clamp is nonzero, bounds larger than D are
    replaced by D. Throws if a bound is negative.
*/
void _nmod_mat_krylov_degrees(slong * beta, slong m, const slong * degrees,
        slong D, int clamp);

/*
    Priority order: writes in (rows[k], exps[k]), k < N = sum (beta_i + 1),
    the pairs (i, e) with 0 <= e <= beta_i sorted by increasing (s_i + e, i);
    returns N. shift == NULL means zero shift. The arrays must have
    room for N entries.
*/
slong _nmod_mat_krylov_order(slong * rows, slong * exps, slong m,
        const slong * shift, const slong * degrees);

/* number of rows sum (beta_i + 1) */
slong _nmod_mat_krylov_nrows(slong m, const slong * degrees);

/*
    Builds K_{s,beta}(V, M) in K (N x D, N = sum (beta_i + 1)); if rows and exps
    are not NULL, they receive the pair (i, e) of each row of K.
*/
void _nmod_mat_krylov_matrix(nmod_mat_t K, slong * rows, slong * exps,
        const nmod_mat_t V, const _nmod_mat_krylov_op_t op,
        const slong * shift, const slong * degrees);

/*
    Reduced row echelon form of a k x n matrix X, processing its rows in
    order (prime modulus), with pivots searched in the first lim columns
    only (the other columns are only carried along, for instance to record
    the row operations). Row a of the input is independent if its first lim
    entries are not in the span of those of rows 0, ..., a-1, which is
    recorded in indep[a]. On output, the first k' rows of X form a reduced
    row echelon basis: row t has a one in column Q[t] < lim, and the other
    k' - 1 rows are zero in that column, with Q[0] < Q[1] < ... (the pivot
    Q[t] is that of one of the independent rows, the first nonzero entry
    of this row once reduced by the rows above it); each of these rows is a
    linear combination of the independent input rows only. The remaining
    rows of X are destroyed. Returns k', the rank of the first lim columns.
    X can be a window. Based on nmod_mat_ple (rank profile matrix of the
    first lim columns) and two triangular solves.
*/
slong _nmod_mat_rref_rows(nmod_mat_t X, slong lim, slong * Q, char * indep);

/*
    Row rank profile of X: indep[a] = 1 if row a is not in the span of
    rows 0, ..., a-1, and 0 otherwise. Returns the rank; X is destroyed.
*/
slong _nmod_mat_row_rank_profile(char * indep, nmod_mat_t X);

/*
    Workspaces (krylov_work.c). _nmod_mat_krylov_work_init sets W to an
    r x c matrix in a new block raw, to be freed by
    _nmod_mat_krylov_work_clear(W, raw); the windows of W keep W's stride.
      - Alignment: the rows of W, and of any window of its rows, start on
        64 bytes (raw has rows of s entries, s a multiple of 8 larger than
        c + 7, and W starts at the column which puts its first entry on 64
        bytes). Products whose rows (chunk, sources, products) would share
        one offset modulo 64, set by the address of a block, were measured
        up to 1.24 times slower (dense operator with powers of M, 30 bits,
        Cascade Lake).
      - No zeroing: the callers write each entry before reading it, so the
        memset of calloc on a block reused from the heap is saved (1 to 2
        percent). FLINT has no initialization of an nmod_mat without
        zeroing, so raw is set up by hand as nmod_mat_init would (entries
        from flint_malloc, r, c = stride = s, mod), which nmod_mat_clear
        frees; FLINT builds matrices on memory it manages in the same way
        (nmod_mat/solve_vec.c, nmod_mat/nmod_vec_mul.c).
    The workspaces of the engine, of the iteration (including the powers of
    M) and of the kernel below (and of the multivariate functions) come
    from this function; the temporaries of single operations do not.
*/
void _nmod_mat_krylov_work_init(nmod_mat_t W, nmod_mat_t raw, slong r,
        slong c, nmod_t mod);
void _nmod_mat_krylov_work_clear(nmod_mat_t W, nmod_mat_t raw);

/*
    Elimination engine (krylov_elim.c): incremental basis of the span of
    rows of length D (prime modulus), fed by chunks of at most `chunk`
    rows. A chunk is reduced by the basis and echelonized, which tells
    which of its rows are independent (not in the span of the basis and of
    the rows before them in the chunk); then these rows can be appended to
    the basis, in their order in the chunk. The basis rows B (the appended
    rows, in this order) are not stored: the engine keeps an echelon form W
    of their span, with permuted columns, and optionally what gives the
    coefficients on B of a vector of this span (relations). Two modes:
      - reduced: W = [I_r | Wf], and G (D x D, or NULL) with
        G[0:r, 0:r] = C^-1, where C = B[:, colperm[0..r)];
      - LU: W = [U | Wf] with U upper triangular, and, with the relations
        (bpos not NULL, D entries), the unit lower triangular L stored
        strictly below the diagonal of the leading r x r block of W (where
        U is zero) and bpos, such that row t of L U is row bpos[t] of C.
    Rows, exponents, operators and orders are the caller's business.

    Storage: W (D x D) and the chunk Xp (chunk x (D + aug), the aug =
    chunk columns recording the row operations in the reduced mode with G,
    0 otherwise) are windows of a matrix with D columns given at
    initialization, of _nmod_mat_krylov_elim_nrows(D, chunk, aug != 0)
    rows: W in the first D rows, then Xp in the next chunk rows if aug = 0;
    with aug > 0, Xp has its own block (see krylov_elim.c). With NULL, the
    engine allocates this matrix. The blocks allocated by the engine come
    from _nmod_mat_krylov_work_init (not zeroed).
*/
typedef struct
{
    slong D;                /* length of the rows */
    nmod_t mod;
    slong chunk;            /* maximal number of rows of a chunk */
    int lumode;             /* 0: reduced, 1: LU */
    slong r;                /* rank: number of basis rows */
    slong * colperm;        /* column order of W, D entries; colperm[0..r)
                               are the pivot columns */
    nmod_mat_t W;           /* D x D window, first r rows: the echelon
                               form (and L in the LU mode, see above) */
    nmod_mat_struct * G;    /* reduced mode: see above, or NULL */
    slong * bpos;           /* LU mode: see above, or NULL */
    /* last chunk reduced: rows k, rank kk, pivots Q (or Qc and Pc, LU
       mode) among the free columns, and the chunk positions of its
       independent rows (L) and their indices in B (bidx, LU mode) */
    slong k, kk, aug, r0;   /* r0: rank before this chunk */
    int pending;            /* reduced, not yet appended */
    nmod_mat_t Xp;          /* chunk x (D + aug): the chunk, reduced; a
                               window of the storage if aug = 0 */
    nmod_mat_t own;         /* storage allocated by the engine (0 x 0 if
                               given at initialization) */
    nmod_mat_t ownxp;       /* block of Xp if aug > 0 (0 x 0 otherwise) */
    slong * Q, * L, * orig_at, * cur_of;
    slong * Pc, * Qc, * bidx;
}
_nmod_mat_krylov_elim_struct;

typedef _nmod_mat_krylov_elim_struct _nmod_mat_krylov_elim_t[1];

/* number of rows of the storage of an engine (D columns): D for W, plus
   chunk for Xp unless aug (reduced mode with G) */
FLINT_FORCE_INLINE slong
_nmod_mat_krylov_elim_nrows(slong D, slong chunk, int aug)
{
    return aug ? D : D + chunk;
}

/*
    Reduced mode, with G if not NULL (D x D); LU mode, with the relations
    if bpos (D entries) is not NULL. The storage `work` (see above) can be
    NULL, or a matrix or window with at least
    _nmod_mat_krylov_elim_nrows(D, chunk, aug) rows and D columns, for the
    modulus mod, which must not be used for anything else until the engine
    is cleared. Requires chunk >= 1 and D >= 0.
*/
void _nmod_mat_krylov_elim_init_rref(_nmod_mat_krylov_elim_t E, slong D,
        nmod_t mod, slong chunk, nmod_mat_t G, nmod_mat_t work);
void _nmod_mat_krylov_elim_init_lu(_nmod_mat_krylov_elim_t E, slong D,
        nmod_t mod, slong chunk, slong * bpos, nmod_mat_t work);
void _nmod_mat_krylov_elim_clear(_nmod_mat_krylov_elim_t E);

/*
    Reduces the rows of X (requires k x D with k <= E->chunk; X can be a
    window) by the basis and echelonizes them, in order: indep[a] (k
    entries) is set to 1 if row a of X is not in the span of the basis and
    of the rows 0, ..., a-1 of X, and to 0 otherwise. Returns the number of
    independent rows. X and the basis are not modified.
*/
slong _nmod_mat_krylov_elim_reduce(char * indep, _nmod_mat_krylov_elim_t E,
        const nmod_mat_t X);

/*
    Appends to the basis the independent rows of the chunk given to the
    last call to _nmod_mat_krylov_elim_reduce, in their order in the
    chunk (E->r grows by their number). Requires a reduction not yet
    appended (at most once after each reduction); without it, the reduction
    only tests the rows.
*/
void _nmod_mat_krylov_elim_append(_nmod_mat_krylov_elim_t E);

/*
    Relations: with T (n x D) whose rows are in the row space of B, writes
    in the first r = E->r columns of R (n rows, at least r columns) the
    coefficients of the rows of T on the rows of B, that is,
    T = R[:, 0:r] B; the other columns of R are not written. T is
    destroyed: its first r columns are used as workspace (T[:, piv], then
    the solves). Requires T with E->D columns, R with as many rows as T and
    at least r columns, not overlapping T, and G (reduced mode) or bpos (LU
    mode); valid at any time, on the current basis.
*/
void _nmod_mat_krylov_elim_relations(nmod_mat_t R,
        const _nmod_mat_krylov_elim_t E, nmod_mat_t T);

/*
    The two steps of the relations, for rows known by their coefficients
    on the rows of W (the echelon form; W rows are never modified in the LU
    mode): _wcoeffs writes in the first r = E->r columns of T (n x D, rows
    in the span) the coefficients of its rows on the first r rows of W, in
    place (the other columns of T are not written); _relations_wcoeffs
    writes in the first r columns of R (n rows) the coefficients on B of
    the rows c W for the rows c of the first r columns of C (n rows, at
    least r columns, modified in the LU mode). The relations of T are the
    composition. Same requirements as _nmod_mat_krylov_elim_relations.
*/
void _nmod_mat_krylov_elim_wcoeffs(nmod_mat_t T,
        const _nmod_mat_krylov_elim_t E);
void _nmod_mat_krylov_elim_relations_wcoeffs(nmod_mat_t R,
        const _nmod_mat_krylov_elim_t E, nmod_mat_t C);

/*
    LU mode, after a reduction and before the next one (before or after
    its append): for a row a of the chunk which is dependent (indep[a] =
    0), writes in c (E->r0 + E->kk entries) its coefficients on the first
    E->r0 + E->kk rows of W, read in the multipliers of the reduction
    (E->r0: rank before the chunk; E->kk: rank of the chunk, these rows of
    W being the ones appended for this chunk). With zeros beyond, it gives
    the relations of the row through _nmod_mat_krylov_elim_relations_wcoeffs,
    at the cost of one triangular solve instead of two.
*/
void _nmod_mat_krylov_elim_chunk_coeffs(nn_ptr c,
        const _nmod_mat_krylov_elim_t E, slong a);

/*
    Writes the pivot columns colperm[0..r) in piv (r entries, ignored if
    NULL); if LU is not NULL (LU mode with the relations), writes the
    leading r x r block of W, which holds U on and above the diagonal and L
    strictly below, in the leading r x r block of LU.
*/
void _nmod_mat_krylov_elim_export(slong * piv, nmod_mat_t LU,
        const _nmod_mat_krylov_elim_t E);

/*
    Computes the row rank profile of K_{s,beta}(V, M) assuming the degree
    bounds are valid (that is, for each i, V_i M^{beta_i} is in the span of
    the rows which precede it in K_{s,beta}): returns its rank r, writes the
    corresponding rows (the Krylov basis, in increasing priority) in the
    first r rows of B (which must have at least min(D, N) rows and D
    columns, where N = sum (beta_i + 1)) and their pairs (i, e) in rows and
    exps (room for r entries).

    The following outputs are optional (NULL to ignore):
      - deltas[i] (length m): the minimal degree delta_i, that is,
        1 + the largest e such that (i, e) is in the profile, or 0;
      - T (m x D): row i is V_i M^{delta_i} (the target rows);
      - G (D x D): its leading r x r submatrix is set to the inverse of
        B restricted to the columns piv (requires piv), so that any row
        vector v in the row space of B is v[piv] G B;
      - piv (length D): r columns such that B restricted to these columns
        is invertible;
      - ok: set to 1 if the degree bounds were verified to be valid, to 0
        otherwise (some row (i, beta_i) is in the profile; then the profile
        computed may differ from that of K_{s,beta}, and deltas[i] = beta_i + 1
        and row i of T is undefined for such i).

    Degree bounds larger than D are replaced by D, and by op->mpdeg if
    larger (this does not change the profile); degrees == NULL means D for
    all rows, shift == NULL means zero shift. The parameter chunk is the
    maximal number of rows processed at once (0: default). Index i takes at
    most max(1, f_i) rows in a chunk, f_i being its number of rows already
    in the profile, or max(1, f_i, p_i - f_i) as long as the prediction
    holds (op->predict) and f_i >= 2^logpow, p_i being its number of rows
    (i, e), e < beta_i, among the first D rows in priority order: these rows
    form the profile for generic inputs.

    For a dense operator, a run of c rows (i, e0), ..., (i, e0 + c - 1) of
    one index in a chunk is generated from the rows at distance
    q = min(2^logpow, largest power of two <= min(c, e0)) (or 1 if e0 = 0),
    as (i, e) = (i, e - q) M^q,
    with the powers M^q computed by squaring when first needed (as in
    Keller-Gehrig's algorithm); only M and the highest power computed so
    far are kept, and the runs which would need a lower power use M.
    logpow = 0 means that each row is the previous one times M. This pays
    off when the products of a few rows by M are limited by the memory
    bandwidth (large D) and few indices are active (Hermite-type shift),
    which the automatic choice targets.
*/
slong _nmod_mat_krylov_basis_iter(nmod_mat_t B, slong * rows, slong * exps,
        slong * deltas, nmod_mat_t T, nmod_mat_t G, slong * piv, int * ok,
        const nmod_mat_t V, const _nmod_mat_krylov_op_t op,
        const slong * shift, const slong * degrees, slong chunk);

/*
    Same, with the basis kept in row echelon form instead of reduced row
    echelon form (each chunk is reduced by a triangular solve and one
    product, then decomposed by nmod_mat_ple): no update of the previous
    rows, and a factorization of the pivot block instead of G. On output
    (r = the returned rank), with C = B[:, piv] (r x r): the leading r x r
    block of LU holds U (on and above the diagonal, invertible) and L
    (strictly below, unit lower triangular), such that row t of L U is the
    row bpos[t] of C (bpos: room for D entries). Then the relations of a
    row vector v in the row space of B are v = x B with
    x[bpos[t]] = (v[piv] U^-1 L^-1)[t]. LU can be NULL (then bpos is
    ignored), for the basis only; if LU is not NULL, bpos is required.
*/
slong _nmod_mat_krylov_basis_iter_lu(nmod_mat_t B, slong * rows, slong * exps,
        slong * deltas, nmod_mat_t T, nmod_mat_t LU, slong * bpos, slong * piv,
        int * ok, const nmod_mat_t V, const _nmod_mat_krylov_op_t op,
        const slong * shift, const slong * degrees, slong chunk);

/*
    The two functions above, on an elimination engine E set up by the
    caller (requires E->D = V->c, either mode, no row appended yet), with
    chunks of E->chunk rows: the outputs B, rows, exps, deltas, T and ok as above;
    the basis rows of E are the rows of B, and the relations of T (or of
    any vector in the row space of B) are then given by E. The number of
    rows processed at once for the parameter chunk of these functions is
    _nmod_mat_krylov_chunk(chunk, V->r, V->c).

    The rows of a chunk and the products by M are computed in the storage
    `work`: NULL (allocated here), or a matrix or window with D columns and
    at least _nmod_mat_krylov_basis_iter_nrows(op, E->chunk) rows, for the
    modulus of V: the chunk X in the first E->chunk rows and, for the
    operators whose rows are generated by batches
    (_nmod_mat_krylov_op_batch: dense and mosaic companion kinds), the
    sources S and the products O of at most E->chunk rows in the next
    2 E->chunk rows. For these operators, the product of the
    c <= min(m, D) rows of T after the full rank is done in S and O if
    c <= E->chunk, and otherwise in a block of 2 c rows allocated for it
    (see krylov_basis.c).
*/
slong _nmod_mat_krylov_basis_iter_elim(nmod_mat_t B, slong * rows,
        slong * exps, slong * deltas, nmod_mat_t T, int * ok,
        _nmod_mat_krylov_elim_t E, const nmod_mat_t V,
        const _nmod_mat_krylov_op_t op, const slong * shift,
        const slong * degrees, nmod_mat_t work);

/* operators whose rows are generated by batches, products of several
   rows by M */
FLINT_FORCE_INLINE int
_nmod_mat_krylov_op_batch(const _nmod_mat_krylov_op_t op)
{
    return op->kind == _NMOD_MAT_KRYLOV_DENSE
           || op->kind == _NMOD_MAT_KRYLOV_MOSAIC_COMPANION;
}

FLINT_FORCE_INLINE slong
_nmod_mat_krylov_basis_iter_nrows(const _nmod_mat_krylov_op_t op, slong chunk)
{
    return _nmod_mat_krylov_op_batch(op) ? 3 * chunk : chunk;
}

slong _nmod_mat_krylov_chunk(slong chunk, slong m, slong D);

/*
    Same output (B, rows, exps, deltas, ok) by the Keller-Gehrig-type
    doubling algorithm of Jeannerod, Neiger, Schost, Villard (JSC 2017,
    Algorithm KrylovRankProfile), relying on the same assumption on the
    degree bounds.
*/
slong _nmod_mat_krylov_basis_doubling(nmod_mat_t B, slong * rows,
        slong * exps, slong * deltas, int * ok,
        const nmod_mat_t V, const _nmod_mat_krylov_op_t op,
        const slong * shift, const slong * degrees);

/*
    Row rank profile of the full matrix K_{s,beta}(V, M), built explicitly
    (no assumption on the degree bounds; degrees == NULL means D).
*/
slong _nmod_mat_krylov_basis_naive(nmod_mat_t B, slong * rows, slong * exps,
        const nmod_mat_t V, const _nmod_mat_krylov_op_t op,
        const slong * shift, const slong * degrees);

/*
    Kernel of the Krylov matrix in compact form: on success (return value
    r >= 0), writes the profile (rows, exps, r entries), the minimal
    degrees deltas (m entries) and the m x r relation matrix in the first
    r columns of R (m x D): row i of R contains the coefficients of
    V_i M^{delta_i} on the rows of the Krylov basis. Returns -1 if the
    degree bounds are found insufficient (some row (i, beta_i) in the
    profile), in which case the outputs are undefined.

    The relations R = T[:, piv] C^{-1}, with C = B[:, piv] the r x r
    invertible submatrix of the basis B and T the target rows, are
    obtained by one of two methods (the output is the same; method must
    be one of the three values below):
      - _NMOD_MAT_KRYLOV_KERNEL_TRACK: C^{-1} is maintained along the
        elimination (_nmod_mat_krylov_basis_iter with G), then one product
        T[:, piv] C^{-1}; extra cost about r^3 whatever m is;
      - _NMOD_MAT_KRYLOV_KERNEL_LU: the basis is kept in row echelon form
        (_nmod_mat_krylov_basis_iter_lu), which gives C = Pi^T L U along
        the elimination, then two triangular solves with m right-hand
        sides (nmod_mat_solve_triu_right, nmod_mat_solve_tril_right);
      - _NMOD_MAT_KRYLOV_KERNEL_AUTO: LU unless m is large compared with D
        (see krylov_kernel.c).
    The target rows, the basis and the storage of the elimination are
    windows of one block allocated per call. With glibc, this keeps the
    memory of a call for the next ones: a call takes from the heap this
    block and the temporaries of FLINT, measured below its size, so less
    than twice the block, above which the heap is trimmed at the end of
    the call; with two blocks of similar sizes, the temporaries are enough
    to exceed twice the larger one (see krylov_kernel.c).
*/
#define _NMOD_MAT_KRYLOV_KERNEL_AUTO 0
#define _NMOD_MAT_KRYLOV_KERNEL_TRACK 1
#define _NMOD_MAT_KRYLOV_KERNEL_LU 2

slong _nmod_mat_krylov_kernel(nmod_mat_t R, slong * rows, slong * exps,
        slong * deltas, const nmod_mat_t V, const _nmod_mat_krylov_op_t op,
        const slong * shift, const slong * degrees, slong chunk, int method);

#ifdef __cplusplus
}
#endif

#endif
