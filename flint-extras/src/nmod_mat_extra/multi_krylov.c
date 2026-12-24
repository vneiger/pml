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
#include <flint/mpn_extras.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include "nmod_mat_extra/multi_krylov_impl.h"

#if defined(NMOD_MAT_MULTI_KRYLOV_TIMINGS)
#include <time.h>
#define _TMARK(t) ((t) = (double) clock() / CLOCKS_PER_SEC)
#define _TADD(st, f, t) do { double _u = (double) clock() / CLOCKS_PER_SEC; \
                             (st)->f += _u - (t); (t) = _u; } while (0)
#else
#define _TMARK(t) ((void) (t))
#define _TADD(st, f, t) ((void) (t))
#endif

/* states of the monomials */
#define ST_UNSEEN 0     /* not yet a candidate */
#define ST_READY 1      /* all its divisors X^e / X_k are in the basis */
#define ST_INCHUNK 2    /* in the current chunk */
#define ST_BASIS 3      /* in the basis */
#define ST_LM 4         /* minimal monomial not in the basis */
#define ST_DEAD 5       /* processed while a divisor was not in the basis */
#define ST_SPEC 6       /* candidate speculative child in the chunk */

/*
    Blocked iterative algorithm ("algorithm I" of the multivariate
    prototype), generalizing _nmod_mat_krylov_basis_iter_elim.

    The monomials are processed in increasing order. A monomial is ready
    once all its divisors nu / X_k are in the basis; the ready monomials
    are in a heap. A chunk is a run of at most `chunk` monomials which is a
    prefix of the remaining ones in increasing order: the smallest ready
    monomial, or the smallest candidate child (a multiple nu X_k of a
    monomial nu of the chunk whose divisors are all in the basis or in the
    chunk), whichever comes first. A candidate child is taken
    speculatively only if its depth d (number of generations from the
    basis inside the chunk) satisfies 2 d + 1 <= |nu X_k|; otherwise, or
    with speculation off, the chunk stops there, so that it stays a
    prefix (budget measured in the prototype on seven families: no row
    wasted in about half the configurations, at most 20% of the rows; no
    proven bound; untuned).

    The rows of a chunk are computed from a divisor: in the basis if
    possible (level 0), else in the chunk, of minimal level; at each level
    the variable of each row is chosen greedily, the one available to the
    most rows of this level, and the rows of a level and a variable are
    computed by one batch product (_nmod_mat_krylov_op_apply). The chunk is
    reduced and echelonized by the engine (krylov_elim.c): an independent
    row whose divisors are all in the basis enters the basis, a dependent
    one is a minimal monomial; a row of the chunk with a divisor found
    dependent in the same chunk is discarded (it is dependent). When the
    rank reaches D, the ready monomials are all minimal monomials, and
    their rows are computed without elimination (one product per
    variable).

    Relations: in the LU mode of the engine, the coefficients on the
    echelon basis W of a minimal monomial found in a chunk are read in the
    multipliers of the reduction of its chunk
    (_nmod_mat_krylov_elim_chunk_coeffs), those of the full-rank step by
    _nmod_mat_krylov_elim_wcoeffs (one solve with U, in place in their
    rows), and all of them are mapped to the basis rows by one solve with L
    (_nmod_mat_krylov_elim_relations_wcoeffs). In the reduced mode with G,
    the rows of the minimal monomials are kept and their relations are
    T[:, piv] G (_nmod_mat_krylov_elim_relations). Without the relations,
    the rows of the full-rank step are not computed.

    Memory: B, the chunk, the sources and products of the batches (at most
    `chunk` rows, more rows being done in several batches), the storage of
    the engine and G are windows of one matrix of D columns, allocated at
    the start (_nmod_mat_krylov_work_init: rows on 64 bytes, not zeroed);
    the rows kept for the relations (or their coefficients, D
    entries each) grow with the number of minimal monomials, which is not
    known in advance.

    Operators which do not commute: the row of a monomial is then the
    product along the divisors from which it is computed, which depends on
    the path. The scheduling only reads which rows are independent, and
    the sizes do not depend on the values: the basis has nb <= D monomials
    (their rows are independent rows of the engine, of rank at most D); at
    most m + r nb monomials are ever ready (eps_i, or X_k b for b in the
    basis, each made ready once), which bounds the rows of the full-rank
    step (cap) and the number of chunks (each one takes at least one ready
    monomial, the candidate children not taken being dropped at the end of
    each chunk); a chunk has at most `chunk` rows; the other arrays grow
    on demand. So the iteration terminates and stays in its buffers, but
    for one invariant which relies on the commutation: the independent
    rows of the engine are those of the basis (nb == E->r), the relations
    being written in R (nlm x nb) at the indices of the engine (bpos, or
    the columns of G).

    That invariant fails exactly when, after the reduction of a chunk:
    (1) a monomial nu X_k of the chunk was taken speculatively, its
        divisor nu being in the same chunk (not yet known to be in the
        basis);
    (2) the row of nu was found dependent (nu is a minimal monomial, or
        was itself speculative and discarded);
    (3) the row of nu X_k, computed as the row of nu times M_k (or from
        another divisor in the chunk), was found independent of the rows
        of the basis and of the rows before it in the chunk.
    For commuting operators (3) cannot follow from (2): the row of nu is a
    combination of rows of smaller monomials, whose multiples by X_k are
    smaller than nu X_k, so that the row of nu X_k is in the span of the
    rows before it. So when (1) to (3) are met, the iteration stops before
    writing anything in res and returns 0, all its memory being freed; the
    public functions on matrices (basis and kernel: dense, border,
    mosaic_companion, mulmat, kronecker, ideal_kronecker) then raise the
    exception FLINT_ERROR "nmod_mat_multi_krylov: the matrices do not
    commute", and the change of order returns -2. This is a proof that the
    operators do not commute.

    It is not a test of commutation. The row of a ready monomial is
    computed from a divisor in the basis, along one path, and a row which
    differs from the one commuting operators would give only changes the
    basis and the relations: nothing can detect it. Whether (1) to (3) are
    met thus depends on the scheduling: the chunk size (which depends on
    D), the budget of speculation (2 d + 1 <= |nu X_k|, speculation being
    on in all public functions), the order on the monomials and the shift.
    On random operators which do not commute, about 1% to 4% of the inputs
    meet them; the others return an output which is not specified. The
    local operators (points, staircases, Jordan) always commute.
*/

/* growable array of rows of length D */
typedef struct
{
    ulong * a;
    slong len, alloc, D;
}
_rows_struct;

/* room for len rows */
static void
_rows_fit(_rows_struct * R, slong len)
{
    if (len > R->alloc)
    {
        R->alloc = FLINT_MAX(len, FLINT_MAX(16, 2 * R->alloc));
        R->a = flint_realloc(R->a, (R->alloc * R->D + 1) * sizeof(ulong));
    }
}

static nn_ptr
_rows_add(_rows_struct * R)
{
    _rows_fit(R, R->len + 1);
    return R->a + (R->len++) * R->D;
}

/* the rows i0..i1 as a matrix (no copy; FLINT has no matrix view of an
   array which grows) */
static void
_rows_window(nmod_mat_t A, const _rows_struct * R, slong i0, slong i1, nmod_t mod)
{
    A->entries = R->a + i0 * R->D;
    A->r = i1 - i0;
    A->c = R->D;
    A->stride = R->D;
    A->mod = mod;
}

static void
_slong_push(slong ** v, slong * len, slong * alloc, slong x)
{
    if (*len == *alloc)
    {
        *alloc = FLINT_MAX(16, 2 * *alloc);
        *v = flint_realloc(*v, *alloc * sizeof(slong));
    }
    (*v)[(*len)++] = x;
}

static slong
_tdeg(const slong * e, slong r)
{
    slong k, d = 0;
    for (k = 0; k < r; k++)
        d += e[k];
    return d;
}

static slong
_npar(const slong * e, slong r)
{
    slong k, c = 0;
    for (k = 0; k < r; k++)
        c += (e[k] > 0);
    return c;
}

/* whether all the divisors X^e / X_k of the entry x are in the basis */
static int
_parents_in_basis(_nmod_mat_multi_krylov_table_t T, slong x)
{
    slong k, y, r = T->nvars;

    for (k = 0; k < r; k++)
    {
        if (T->exp[x * r + k] == 0)
            continue;
        y = _nmod_mat_multi_krylov_table_parent(T, x, k);
        if (y < 0 || T->state[y] != ST_BASIS)
            return 0;
    }

    return 1;
}

/*
    Rows of the monomials list[0..n) in the rows 0..n-1 of X, from the
    basis rows Bm (level 0) or from earlier rows of X; the products are
    done in S and O, by batches of at most S->r rows; workspace: lev, var,
    src, tmpl (n entries), avail (n bitmasks of the r variables, of nw =
    ceil(r / FLINT_BITS) words each), cnt (r entries).
*/
static void
_gen_rows(nmod_mat_t X, const slong * list, slong n,
        _nmod_mat_multi_krylov_table_t T, const _nmod_mat_krylov_op_struct * ops,
        const nmod_mat_t F, const nmod_mat_t Bm, nmod_mat_t S, nmod_mat_t O,
        slong * lev, slong * var, slong * src,
        slong * tmpl, ulong * avail, slong * cnt,
        _nmod_mat_multi_krylov_stats_struct * st)
{
    slong r = T->nvars, nw = (r + FLINT_BITS - 1) / FLINT_BITS;
    slong D = F->c, a, k, u, y, lv, maxlev = 0;

    for (a = 0; a < n; a++)
    {
        slong x = list[a], bl = WORD_MAX;
        const slong * e = T->exp + x * r;
        ulong * w = avail + a * nw;

        flint_mpn_zero(w, nw);
        lev[a] = -1;

        if (_tdeg(e, r) == 0)
        {
            if (D > 0)
                memcpy(nmod_mat_entry_ptr(X, a, 0),
                       nmod_mat_entry_ptr(F, T->pos[x], 0), D * sizeof(ulong));
            continue;
        }

        /* divisors in the basis */
        for (k = 0; k < r; k++)
        {
            if (T->exp[x * r + k] == 0)
                continue;
            y = _nmod_mat_multi_krylov_table_parent(T, x, k);
            if (y >= 0 && T->state[y] == ST_BASIS)
                w[k / FLINT_BITS] |= UWORD(1) << (k % FLINT_BITS);
        }

        if (!flint_mpn_zero_p(w, nw))
        {
            lev[a] = 0;
            continue;
        }

        /* otherwise divisors in the chunk, of minimal level (a divisor
           copied from F counts as level 0) */
        for (k = 0; k < r; k++)
        {
            slong pl;

            if (T->exp[x * r + k] == 0)
                continue;
            y = _nmod_mat_multi_krylov_table_parent(T, x, k);
            if (y < 0 || T->state[y] != ST_INCHUNK)
                continue;
            FLINT_ASSERT(T->aux[y] >= 0 && T->aux[y] < a);
            pl = FLINT_MAX(lev[T->aux[y]], 0) + 1;
            if (pl < bl)
            {
                bl = pl;
                flint_mpn_zero(w, nw);
            }
            if (pl == bl)
                w[k / FLINT_BITS] |= UWORD(1) << (k % FLINT_BITS);
        }

        FLINT_ASSERT(bl < WORD_MAX);
        lev[a] = bl;
        maxlev = FLINT_MAX(maxlev, bl);
    }

    /* level by level, the variable available to the most rows */
    for (lv = 0; lv <= maxlev; lv++)
    {
        for (k = 0; k < r; k++)
            cnt[k] = 0;
        for (a = 0; a < n; a++)
            if (lev[a] == lv)
                for (k = 0; k < r; k++)
                    cnt[k] += (avail[a * nw + k / FLINT_BITS] >> (k % FLINT_BITS)) & 1;

        for (a = 0; a < n; a++)
        {
            const ulong * w = avail + a * nw;
            slong bk = -1, bc = -1;

            if (lev[a] != lv)
                continue;
            for (k = 0; k < r; k++)
                if (((w[k / FLINT_BITS] >> (k % FLINT_BITS)) & 1) && cnt[k] > bc)
                {
                    bc = cnt[k];
                    bk = k;
                }
            var[a] = bk;
            y = _nmod_mat_multi_krylov_table_parent(T, list[a], bk);
            src[a] = (lv == 0) ? T->row[y] : T->aux[y];
        }
    }

    /* one batch per level and variable (several of at most S->r rows
       for more rows, at the full rank) */
    for (lv = 0; lv <= maxlev; lv++)
    {
        for (k = 0; k < r; k++)
        {
            slong c = 0, u0;

            for (a = 0; a < n; a++)
                if (lev[a] == lv && var[a] == k)
                    tmpl[c++] = a;

            for (u0 = 0; u0 < c; u0 += S->r)
            {
                slong cc = FLINT_MIN(S->r, c - u0);
                nmod_mat_t Sc, Oc;

                nmod_mat_window_init(Sc, S, 0, 0, cc, D);
                nmod_mat_window_init(Oc, O, 0, 0, cc, D);
                for (u = 0; u < cc; u++)
                    if (D > 0)
                        memcpy(nmod_mat_entry_ptr(Sc, u, 0), (lv == 0)
                                ? nmod_mat_entry_ptr(Bm, src[tmpl[u0 + u]], 0)
                                : nmod_mat_entry_ptr(X, src[tmpl[u0 + u]], 0),
                               D * sizeof(ulong));
                _nmod_mat_krylov_op_apply(Oc, Sc, ops + k);
                for (u = 0; u < cc; u++)
                    if (D > 0)
                        memcpy(nmod_mat_entry_ptr(X, tmpl[u0 + u], 0),
                               nmod_mat_entry_ptr(Oc, u, 0), D * sizeof(ulong));
                nmod_mat_window_clear(Sc);
                nmod_mat_window_clear(Oc);

                if (st->nprod == st->gsalloc)
                {
                    st->gsalloc = FLINT_MAX(64, 2 * st->gsalloc);
                    st->gsize = flint_realloc(st->gsize, st->gsalloc * sizeof(slong));
                }
                st->gsize[st->nprod++] = cc;
                st->prodrows += cc;
            }
        }
    }
}

int
_nmod_mat_multi_krylov_iter(nmod_mat_multi_krylov_t res,
        const nmod_mat_t F, const _nmod_mat_krylov_op_struct * ops,
        const _nmod_mat_multi_krylov_order_t O, int relations, int method,
        slong chunk, int spec, _nmod_mat_multi_krylov_stats_struct * st)
{
    slong r = O->nvars, m = F->r, D = F->c, i, k, a, j, n, cap, nb, nlmc;
    slong ne, ng, nw = (r + FLINT_BITS - 1) / FLINT_BITS;
    slong * lm = NULL, nlm = 0, lmalloc = 0;
    slong * C, * lev, * var, * src, * tmpl, * bx, * bpos, * e, * e2, * cnt;
    ulong * avail;
    char * indep;
    int lumode, commute = 1;
    double tm = 0.0;
    nmod_t mod = F->mod;
    nmod_mat_t raw, work, Bm, X, S, Ow, We, G;
    _rows_struct Rrows;
    _nmod_mat_krylov_elim_t E;
    _nmod_mat_multi_krylov_table_t T;
    _nmod_mat_multi_krylov_heap_t H, SH;
    _nmod_mat_multi_krylov_stats_struct st0;

    FLINT_ASSERT(r >= 1 && O->m == m);
#if FLINT_WANT_ASSERT
    for (k = 0; k < r; k++)
        FLINT_ASSERT(ops[k].D == D && ops[k].mod.n == F->mod.n);
#endif

    if (st == NULL)
    {
        _nmod_mat_multi_krylov_stats_init(&st0);
        st = &st0;
    }
    _TMARK(tm);

    chunk = _nmod_mat_krylov_chunk(chunk, m, D);
    st->chunk = chunk;
    if (method == _NMOD_MAT_KRYLOV_KERNEL_AUTO)
        method = _NMOD_MAT_KRYLOV_KERNEL_LU;
    lumode = !relations || (method == _NMOD_MAT_KRYLOV_KERNEL_LU);

    /* one block: Bm, the chunk X, the sources S and products Ow of the
       batches, the storage of the engine, and G (reduced mode) */
    ng = lumode ? 0 : D;
    ne = _nmod_mat_krylov_elim_nrows(D, chunk, !lumode);
    _nmod_mat_krylov_work_init(work, raw, D + 3 * chunk + ne + ng, D, mod);
    nmod_mat_window_init(Bm, work, 0, 0, D, D);
    nmod_mat_window_init(X, work, D, 0, D + chunk, D);
    nmod_mat_window_init(S, work, D + chunk, 0, D + 2 * chunk, D);
    nmod_mat_window_init(Ow, work, D + 2 * chunk, 0, D + 3 * chunk, D);
    nmod_mat_window_init(We, work, D + 3 * chunk, 0, D + 3 * chunk + ne, D);
    nmod_mat_window_init(G, work, D + 3 * chunk + ne, 0, work->r, D);

    bpos = flint_malloc((D + 1) * sizeof(slong));
    if (lumode)
        _nmod_mat_krylov_elim_init_lu(E, D, mod, chunk,
                                      relations ? bpos : NULL, We);
    else
        _nmod_mat_krylov_elim_init_rref(E, D, mod, chunk, G, We);

    /* the ready monomials are some X_k b and eps_i: at most r D + m */
    cap = FLINT_MAX(chunk, r * D + m) + 1;
    C = flint_malloc(5 * cap * sizeof(slong));
    lev = C + cap;
    var = lev + cap;
    src = var + cap;
    tmpl = src + cap;
    /* bitmasks of _gen_rows, nw words per row: for the rows of a chunk,
       then for those of the full-rank step */
    avail = flint_malloc(chunk * nw * sizeof(ulong));
    bx = flint_malloc((D + 1) * sizeof(slong));
    e = flint_malloc(3 * (r + 1) * sizeof(slong));
    e2 = e + r + 1;
    cnt = e2 + r + 1;
    indep = flint_malloc(chunk + 1);

    /* rows of the minimal monomials for the relations (reduced mode), or
       their coefficients on W (LU mode, minimal monomials of the chunks),
       then the rows of the full-rank step */
    Rrows.a = NULL;
    Rrows.len = Rrows.alloc = 0;
    Rrows.D = D;

    _nmod_mat_multi_krylov_table_init(T, r);
    _nmod_mat_multi_krylov_heap_init(H);
    _nmod_mat_multi_krylov_heap_init(SH);

    for (k = 0; k < r; k++)
        e[k] = 0;
    for (i = 0; i < m; i++)
    {
        slong x = _nmod_mat_multi_krylov_table_insert(T, e, i);
        T->state[x] = ST_READY;
        _nmod_mat_multi_krylov_heap_push(H, x, T, O);
    }

    nb = 0;
    _TADD(st, t_book, tm);

    while (H->len > 0 && E->r < D)
    {
        nmod_mat_t Xn;

        /* ------------------------------------------------------------ */
        /* form the chunk                                               */
        /* ------------------------------------------------------------ */
        n = 0;
        while (n < chunk)
        {
            slong x, posx;

            if (H->len == 0 && SH->len == 0)
                break;

            if (SH->len > 0 && (H->len == 0
                        || _nmod_mat_multi_krylov_table_less(T, O, SH->h[0], H->h[0])))
            {
                /* the smallest remaining monomial is a candidate child:
                   taken if the budget allows it, otherwise the chunk ends
                   (it must stay a prefix) */
                x = SH->h[0];
                if (!spec || 2 * T->depth[x] + 1 > _tdeg(T->exp + x * r, r))
                    break;
                _nmod_mat_multi_krylov_heap_pop(SH, T, O);
                st->spec++;
            }
            else
            {
                x = _nmod_mat_multi_krylov_heap_pop(H, T, O);
                T->depth[x] = 0;
            }

            T->state[x] = ST_INCHUNK;
            T->aux[x] = n;
            C[n++] = x;
            posx = T->pos[x];

            /* candidate children: all divisors in the basis or the chunk */
            for (k = 0; k < r; k++)
            {
                slong l, y, c, d = 0;
                int ok = 1;

                memcpy(e, T->exp + x * r, r * sizeof(slong));
                e[k]++;
                for (l = 0; l < r && ok; l++)
                {
                    if (e[l] == 0)
                        continue;
                    memcpy(e2, e, r * sizeof(slong));
                    e2[l]--;
                    y = _nmod_mat_multi_krylov_table_find(T, e2, posx);
                    if (y < 0 || (T->state[y] != ST_BASIS && T->state[y] != ST_INCHUNK))
                        ok = 0;
                    else if (T->state[y] == ST_INCHUNK)
                        d = FLINT_MAX(d, T->depth[y] + 1);
                }
                if (!ok)
                    continue;

                c = _nmod_mat_multi_krylov_table_insert(T, e, posx);
                /* its last divisor to enter the chunk is x */
                FLINT_ASSERT(T->state[c] == ST_UNSEEN);
                T->state[c] = ST_SPEC;
                T->depth[c] = d;
                _nmod_mat_multi_krylov_heap_push(SH, c, T, O);
            }
        }

        /* candidates not taken */
        while (SH->len > 0)
            T->state[_nmod_mat_multi_krylov_heap_pop(SH, T, O)] = ST_UNSEEN;

        FLINT_ASSERT(n > 0);
        st->chunks++;
        st->rows += n;
        _TADD(st, t_book, tm);

        /* ------------------------------------------------------------ */
        /* rows of the chunk, reduction                                 */
        /* ------------------------------------------------------------ */
        nmod_mat_window_init(Xn, X, 0, 0, n, D);
        _gen_rows(Xn, C, n, T, ops, F, Bm, S, Ow, lev, var, src, tmpl, avail,
                  cnt, st);
        _TADD(st, t_gen, tm);

        _nmod_mat_krylov_elim_reduce(indep, E, Xn);
        _TADD(st, t_elim, tm);

        /* ------------------------------------------------------------ */
        /* record the rows (chunk order: divisors before multiples)     */
        /* ------------------------------------------------------------ */
        for (a = 0; a < n; a++)
        {
            slong x = C[a];

            if (!_parents_in_basis(T, x))
            {
                /* a divisor was found dependent in this chunk: so is this
                   row if the operators commute; if not, conditions (1) to
                   (3) above are met: stop */
                if (indep[a])
                    break;
                T->state[x] = ST_DEAD;
                st->wasted++;
            }
            else if (indep[a])
            {
                T->state[x] = ST_BASIS;
                T->row[x] = nb;
                if (D > 0)
                    memcpy(nmod_mat_entry_ptr(Bm, nb, 0),
                           nmod_mat_entry_ptr(Xn, a, 0), D * sizeof(ulong));
                bx[nb++] = x;
            }
            else
            {
                /* the minimal monomials come in increasing order */
                FLINT_ASSERT(nlm == 0 || _nmod_mat_multi_krylov_table_less(T, O, lm[nlm - 1], x));
                T->state[x] = ST_LM;
                _slong_push(&lm, &nlm, &lmalloc, x);

                if (relations && lumode)
                {
                    nn_ptr c = _rows_add(&Rrows);
                    _nmod_vec_zero(c, D);
                    _nmod_mat_krylov_elim_chunk_coeffs(c, E, a);
                }
                else if (relations)
                {
                    nn_ptr t = _rows_add(&Rrows);
                    if (D > 0)
                        memcpy(t, nmod_mat_entry_ptr(Xn, a, 0), D * sizeof(ulong));
                }
            }
        }

        if (a < n)
        {
            /* the operators do not commute: stop, res unchanged */
            nmod_mat_window_clear(Xn);
            commute = 0;
            goto cleanup;
        }

        _nmod_mat_krylov_elim_append(E);
        nmod_mat_window_clear(Xn);
        FLINT_ASSERT(nb == E->r);
        _TADD(st, t_elim, tm);

        /* ------------------------------------------------------------ */
        /* new ready monomials: multiples of the new basis monomials    */
        /* ------------------------------------------------------------ */
        for (a = 0; a < n; a++)
        {
            slong x = C[a], posx = T->pos[x];

            if (T->state[x] != ST_BASIS)
                continue;

            for (k = 0; k < r; k++)
            {
                slong c;

                memcpy(e, T->exp + x * r, r * sizeof(slong));
                e[k]++;
                c = _nmod_mat_multi_krylov_table_insert(T, e, posx);
                T->cnt[c]++;
                if (T->cnt[c] == _npar(e, r) && T->state[c] == ST_UNSEEN)
                {
                    T->state[c] = ST_READY;
                    _nmod_mat_multi_krylov_heap_push(H, c, T, O);
                }
            }
        }
        _TADD(st, t_book, tm);
    }

    /* ---------------------------------------------------------------- */
    /* full rank: the ready monomials are all minimal monomials; their  */
    /* rows, only for the relations, directly after those of Rrows      */
    /* ---------------------------------------------------------------- */
    nlmc = nlm;
    if (H->len > 0)
    {
        FLINT_ASSERT(E->r == D);

        n = 0;
        while (H->len > 0)
        {
            slong x = _nmod_mat_multi_krylov_heap_pop(H, T, O);
            FLINT_ASSERT(n < cap);
            T->state[x] = ST_INCHUNK;
            T->aux[x] = n;
            C[n++] = x;
        }
        st->nlast = n;
        _TADD(st, t_book, tm);

        if (relations)
        {
            nmod_mat_t Xl;

            st->rows += n;
            avail = flint_realloc(avail, n * nw * sizeof(ulong));
            _rows_fit(&Rrows, Rrows.len + n);
            _rows_window(Xl, &Rrows, Rrows.len, Rrows.len + n, mod);
            _gen_rows(Xl, C, n, T, ops, F, Bm, S, Ow, lev, var, src, tmpl,
                      avail, cnt, st);
            Rrows.len += n;
            _TADD(st, t_gen, tm);
        }

        for (a = 0; a < n; a++)
        {
            FLINT_ASSERT(nlm == 0 || _nmod_mat_multi_krylov_table_less(T, O, lm[nlm - 1], C[a]));
            T->state[C[a]] = ST_LM;
            _slong_push(&lm, &nlm, &lmalloc, C[a]);
        }
        _TADD(st, t_book, tm);
    }

    /* ---------------------------------------------------------------- */
    /* output                                                           */
    /* ---------------------------------------------------------------- */
    _nmod_mat_multi_krylov_fit(res, mod.n, r, m, D, nb, nlm, relations);

    for (j = 0; j < nb; j++)
    {
        memcpy(res->bexp + j * r, T->exp + bx[j] * r, r * sizeof(slong));
        res->bpos[j] = T->pos[bx[j]];
        if (D > 0)
            memcpy(nmod_mat_entry_ptr(res->B, j, 0), nmod_mat_entry_ptr(Bm, j, 0),
                   D * sizeof(ulong));
    }
    for (j = 0; j < nlm; j++)
    {
        memcpy(res->lexp + j * r, T->exp + lm[j] * r, r * sizeof(slong));
        res->lpos[j] = T->pos[lm[j]];
    }
    _TADD(st, t_book, tm);

    if (relations && nlm > 0 && nb > 0)
    {
        nmod_mat_t Tw;

        FLINT_ASSERT(Rrows.len == nlm);

        if (lumode)
        {
            /* coefficients on W: from the chunks, then those of the rows
               of the full-rank step, in place */
            if (nlm > nlmc)
            {
                _rows_window(Tw, &Rrows, nlmc, nlm, mod);
                _nmod_mat_krylov_elim_wcoeffs(Tw, E);
            }
            _rows_window(Tw, &Rrows, 0, nlm, mod);
            _nmod_mat_krylov_elim_relations_wcoeffs(res->R, E, Tw);
        }
        else
        {
            _rows_window(Tw, &Rrows, 0, nlm, mod);
            _nmod_mat_krylov_elim_relations(res->R, E, Tw);
        }
    }
    _TADD(st, t_rel, tm);

cleanup:
    _nmod_mat_krylov_elim_clear(E);
    _nmod_mat_multi_krylov_table_clear(T);
    _nmod_mat_multi_krylov_heap_clear(H);
    _nmod_mat_multi_krylov_heap_clear(SH);
    nmod_mat_window_clear(Bm);
    nmod_mat_window_clear(X);
    nmod_mat_window_clear(S);
    nmod_mat_window_clear(Ow);
    nmod_mat_window_clear(We);
    nmod_mat_window_clear(G);
    _nmod_mat_krylov_work_clear(work, raw);
    flint_free(bpos);
    flint_free(C);
    flint_free(avail);
    flint_free(bx);
    flint_free(e);
    flint_free(indep);
    flint_free(lm);
    flint_free(Rrows.a);
    if (st == &st0)
        _nmod_mat_multi_krylov_stats_clear(&st0);

    return commute;
}

/* ------------------------------------------------------------------ */
/* public functions                                                   */
/* ------------------------------------------------------------------ */

void
_nmod_mat_multi_krylov_check_order(slong nvars, ordering_t ord,
        module_ordering_t mord, const slong * shift, slong m)
{
    slong i, k;

    if (nvars < 1)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: nvars must be positive\n");
    if (ord != ORD_LEX && ord != ORD_DEGLEX && ord != ORD_DEGREVLEX)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: unknown monomial order\n");
    if (mord != MOD_ORD_TOP && mord != MOD_ORD_POT)
        flint_throw(FLINT_ERROR,
                "nmod_mat_multi_krylov: mord must be MOD_ORD_TOP or MOD_ORD_POT\n");
    if (mord == MOD_ORD_POT && shift != NULL)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: no shift with POT\n");
    if (shift != NULL)
        for (i = 0; i < m; i++)
        {
            /* the order adds the row s_i to exponents, and sums the entries */
            slong s = 0;

            for (k = 0; k < nvars; k++)
            {
                if (shift[i * nvars + k] < 0)
                    flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: negative shift entry\n");
                if (z_add_checked(&s, s, shift[i * nvars + k]) || s > WORD_MAX / 2)
                    flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: the sum of the "
                                "entries of a row of the shift is too large\n");
            }
        }
}

static void
_multi_krylov_public(nmod_mat_multi_krylov_t res, const nmod_mat_t F,
        const nmod_mat_struct * M, slong nvars, ordering_t ord,
        module_ordering_t mord, const slong * shift, int relations)
{
    slong k, D = F->c, m = F->r;
    int commute;
    _nmod_mat_krylov_op_struct * ops;
    _nmod_mat_multi_krylov_order_t O;

    _nmod_mat_multi_krylov_check_order(nvars, ord, mord, shift, m);
    for (k = 0; k < nvars; k++)
        if (M[k].r != D || M[k].c != D)
            flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: incompatible dimensions\n");

    ops = flint_malloc(nvars * sizeof(_nmod_mat_krylov_op_struct));
    for (k = 0; k < nvars; k++)
        _nmod_mat_krylov_op_init_dense(ops + k, M + k);
    _nmod_mat_multi_krylov_order_init(O, ord, nvars, m, mord, shift);

    commute = _nmod_mat_multi_krylov_iter(res, F, ops, O, relations,
            _NMOD_MAT_KRYLOV_KERNEL_AUTO, 0, 1, NULL);

    _nmod_mat_multi_krylov_order_clear(O);
    for (k = 0; k < nvars; k++)
        _nmod_mat_krylov_op_clear(ops + k);
    flint_free(ops);

    if (!commute)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: the matrices do not commute\n");
}

void
nmod_mat_multi_krylov_basis(nmod_mat_multi_krylov_t res, const nmod_mat_t F,
        const nmod_mat_struct * M, slong nvars, ordering_t ord,
        module_ordering_t mord, const slong * shift)
{
    _multi_krylov_public(res, F, M, nvars, ord, mord, shift, 0);
}

void
nmod_mat_multi_krylov_kernel(nmod_mat_multi_krylov_t res, const nmod_mat_t F,
        const nmod_mat_struct * M, slong nvars, ordering_t ord,
        module_ordering_t mord, const slong * shift)
{
    _multi_krylov_public(res, F, M, nvars, ord, mord, shift, 1);
}

/*
    Kernel, and the multiplication matrices Q of the quotient if Q is not
    NULL, for the operators ops, which are cleared before Q is written (Q
    can be the input to which ops and F refer). Q is obtained by the border
    recurrence from the reduced Groebner basis in compact form (the minimal
    monomials are the minimal generators of a module of finite
    codimension, and R their normal forms on the basis): its cost, O(c D)
    per monomial of the border for c chains, is negligible compared with
    the kernel. Returns the value of _nmod_mat_multi_krylov_iter: if 0
    (the operators do not commute), res and Q are unchanged.
*/
static int
_multi_krylov_kernel_ops(nmod_mat_multi_krylov_t res,
        nmod_mat_mulmat_t Q, const nmod_mat_t F,
        _nmod_mat_krylov_op_struct * ops, slong nvars, ordering_t ord,
        module_ordering_t mord, const slong * shift)
{
    slong k;
    int st, commute;
    _nmod_mat_multi_krylov_order_t O;

    _nmod_mat_multi_krylov_order_init(O, ord, nvars, F->r, mord, shift);
    commute = _nmod_mat_multi_krylov_iter(res, F, ops, O, 1,
            _NMOD_MAT_KRYLOV_KERNEL_AUTO, 0, 1, NULL);

    for (k = 0; k < nvars; k++)
        _nmod_mat_krylov_op_clear(ops + k);

    if (commute && Q != NULL)
    {
        st = _nmod_mat_mulmat_set_staircase(Q, res->lexp, res->lpos,
                res->nlm, O, res->R->mod);
        FLINT_ASSERT(st == 1);
        (void) st;
        _nmod_mat_mulmat_set_border(Q, res->lexp, res->lpos, res->nlm,
                res->R, O);
    }

    _nmod_mat_multi_krylov_order_clear(O);

    return commute;
}

void
nmod_mat_multi_krylov_kernel_border(nmod_mat_multi_krylov_t res,
        nmod_mat_mulmat_t Q, const nmod_mat_t F,
        const nmod_mat_struct * M, slong nvars, ordering_t ord,
        module_ordering_t mord, const slong * shift)
{
    slong k, D = F->c;
    int commute;
    _nmod_mat_krylov_op_struct * ops;

    _nmod_mat_multi_krylov_check_order(nvars, ord, mord, shift, F->r);
    for (k = 0; k < nvars; k++)
        if (M[k].r != D || M[k].c != D)
            flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: incompatible dimensions\n");

    ops = flint_malloc(nvars * sizeof(_nmod_mat_krylov_op_struct));
    for (k = 0; k < nvars; k++)
        _nmod_mat_krylov_op_init_dense(ops + k, M + k);
    commute = _multi_krylov_kernel_ops(res, Q, F, ops, nvars, ord, mord, shift);
    flint_free(ops);

    if (!commute)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: the matrices do not commute\n");
}

/*
    The arrays of variable k have D entries (sizes, perm) and nchains[k]
    rows (Mtop[k]): their dimensions are checked before the operators read
    them, which then validate the sizes and the permutations. The operators
    copy the chains and reference Mtop; F, Mtop, sizes, nchains and perm can
    be the fields of Q, which is written once the operators are cleared.
*/
void
nmod_mat_multi_krylov_kernel_mosaic_companion(nmod_mat_multi_krylov_t res,
        nmod_mat_mulmat_t Q, const nmod_mat_t F, const nmod_mat_struct * Mtop,
        const slong * sizes, const slong * nchains, const slong * perm,
        slong nvars, ordering_t ord, module_ordering_t mord,
        const slong * shift)
{
    slong k, D = F->c;
    int commute;
    _nmod_mat_krylov_op_struct * ops;

    _nmod_mat_multi_krylov_check_order(nvars, ord, mord, shift, F->r);
    for (k = 0; k < nvars; k++)
        if (nchains[k] > D || Mtop[k].r != nchains[k] || Mtop[k].c != D)
            flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov_kernel_mosaic_companion: "
                        "incompatible dimensions\n");

    ops = flint_malloc(nvars * sizeof(_nmod_mat_krylov_op_struct));
    for (k = 0; k < nvars; k++)
        _nmod_mat_krylov_op_init_mosaic_companion(ops + k, Mtop + k,
                (sizes == NULL) ? NULL : sizes + k * D, nchains[k],
                (perm == NULL) ? NULL : perm + k * D);
    commute = _multi_krylov_kernel_ops(res, Q, F, ops, nvars, ord, mord, shift);
    flint_free(ops);

    if (!commute)
        flint_throw(FLINT_ERROR, "nmod_mat_multi_krylov: the matrices do not commute\n");
}

void
nmod_mat_multi_krylov_kernel_mulmat(nmod_mat_multi_krylov_t res,
        nmod_mat_mulmat_t Qout, const nmod_mat_mulmat_t Qin,
        ordering_t ord, module_ordering_t mord, const slong * shift)
{
    nmod_mat_multi_krylov_kernel_mosaic_companion(res, Qout, Qin->F,
            Qin->Mtop, Qin->sizes, Qin->nchains, Qin->perm, Qin->nvars,
            ord, mord, shift);
}
