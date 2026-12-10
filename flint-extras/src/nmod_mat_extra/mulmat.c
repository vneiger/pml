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
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include "nmod_mat_extra/multi_krylov_impl.h"

#if defined(NMOD_MAT_MULTI_KRYLOV_TIMINGS)
#include <time.h>
#endif

/*
    Multiplication matrices in a monomial basis (see nmod_mat_extra.h,
    group MulMat): the type, the operators, the randomized commutation
    check, and the top rows from a reduced Groebner basis by the border
    recurrence (_nmod_mat_mulmat_set_staircase, then
    _nmod_mat_mulmat_set_border), or on demand by the same recurrence
    (_nmod_mat_mulmat_lazy_init and the operators it gives).
*/

/* states of the entries of the tables of this file */
#define MS_UNSEEN 0     /* not yet a candidate (fields zero) */
#define MS_READY 1      /* all its divisors X^e / X_k are standard */
#define MS_BASIS 2      /* standard monomial (row: its index) */
#define MS_GEN 3        /* one of the given generators, not yet reached */
#define MS_CORNER 4     /* one of the given generators, reached */
#define MS_BORDER 5     /* in the border, not standard (row: its index) */

/* ------------------------------------------------------------------ */
/* type                                                               */
/* ------------------------------------------------------------------ */

void
nmod_mat_mulmat_init(nmod_mat_mulmat_t Q)
{
    Q->nvars = Q->m = Q->D = 0;
    Q->exp = Q->pos = Q->nchains = Q->sizes = Q->perm = NULL;
    Q->Mtop = NULL;
    nmod_mat_init(Q->F, 0, 0, 2);
}

void
nmod_mat_mulmat_clear(nmod_mat_mulmat_t Q)
{
    slong k;

    for (k = 0; k < Q->nvars; k++)
        nmod_mat_clear(Q->Mtop + k);
    flint_free(Q->Mtop);
    flint_free(Q->exp);
    flint_free(Q->pos);
    flint_free(Q->nchains);
    flint_free(Q->sizes);
    flint_free(Q->perm);
    nmod_mat_clear(Q->F);
}

int
nmod_mat_mulmat_equal(const nmod_mat_mulmat_t Q1, const nmod_mat_mulmat_t Q2)
{
    slong k, r = Q1->nvars, D = Q1->D;

    if (Q1->nvars != Q2->nvars || Q1->m != Q2->m || D != Q2->D
            || Q1->F->mod.n != Q2->F->mod.n || !nmod_mat_equal(Q1->F, Q2->F))
        return 0;
    if (r == 0)
        return 1;
    if (memcmp(Q1->exp, Q2->exp, D * r * sizeof(slong))
            || memcmp(Q1->pos, Q2->pos, D * sizeof(slong))
            || memcmp(Q1->nchains, Q2->nchains, r * sizeof(slong)))
        return 0;
    for (k = 0; k < r; k++)
        if (memcmp(Q1->sizes + k * D, Q2->sizes + k * D, Q1->nchains[k] * sizeof(slong))
                || memcmp(Q1->perm + k * D, Q2->perm + k * D, D * sizeof(slong))
                || !nmod_mat_equal(Q1->Mtop + k, Q2->Mtop + k))
            return 0;

    return 1;
}

/*
    Q for nvars variables, m positions, D basis monomials: the arrays
    allocated (not filled), the top rows 0 x 0 (set with the chains), F
    zero m x D for the modulus n.
*/
static void
_mulmat_fit(nmod_mat_mulmat_t Q, slong nvars, slong m, slong D, ulong n)
{
    slong k;

    for (k = 0; k < Q->nvars; k++)
        nmod_mat_clear(Q->Mtop + k);

    Q->nvars = nvars;
    Q->m = m;
    Q->D = D;
    Q->exp = flint_realloc(Q->exp, (D * nvars + 1) * sizeof(slong));
    Q->pos = flint_realloc(Q->pos, (D + 1) * sizeof(slong));
    Q->nchains = flint_realloc(Q->nchains, (nvars + 1) * sizeof(slong));
    Q->sizes = flint_realloc(Q->sizes, (nvars * D + 1) * sizeof(slong));
    Q->perm = flint_realloc(Q->perm, (nvars * D + 1) * sizeof(slong));
    Q->Mtop = flint_realloc(Q->Mtop, (nvars + 1) * sizeof(nmod_mat_struct));
    for (k = 0; k < nvars; k++)
        nmod_mat_init(Q->Mtop + k, 0, 0, n);
    nmod_mat_clear(Q->F);
    nmod_mat_init(Q->F, m, D, n);
}

/*
    The chains of each variable in the basis Q->exp, Q->pos (closed under
    division, the basis monomials being the entries of T with state
    MS_BASIS and row their index); the top rows are left 0 x 0 (set by
    _nmod_mat_mulmat_set_border); e: workspace (r entries).
*/
static void
_mulmat_chains(nmod_mat_mulmat_t Q, const _nmod_mat_multi_krylov_table_t T,
        slong * e)
{
    slong r = Q->nvars, D = Q->D, k, t;

    for (k = 0; k < r; k++)
    {
        slong nch = 0, l = 0, * perm = Q->perm + k * D, * sizes = Q->sizes + k * D;

        for (t = 0; t < D; t++)
        {
            slong y = t, s = 0;

            if (Q->exp[t * r + k] != 0)
                continue;

            memcpy(e, Q->exp + t * r, r * sizeof(slong));
            while (y >= 0)
            {
                slong x;

                perm[l++] = y;
                s++;
                e[k]++;
                x = _nmod_mat_multi_krylov_table_find(T, e, Q->pos[t]);
                y = (x >= 0 && T->state[x] == MS_BASIS) ? T->row[x] : -1;
            }
            sizes[nch++] = s;
        }

        FLINT_ASSERT(l == D);
        Q->nchains[k] = nch;
    }
}

/* table T with the basis monomials of Q (state MS_BASIS, row: index) */
static void
_mulmat_basis_table(_nmod_mat_multi_krylov_table_t T, const nmod_mat_mulmat_t Q)
{
    slong t, x;

    _nmod_mat_multi_krylov_table_init(T, Q->nvars);
    for (t = 0; t < Q->D; t++)
    {
        x = _nmod_mat_multi_krylov_table_insert(T, Q->exp + t * Q->nvars, Q->pos[t]);
        T->state[x] = MS_BASIS;
        T->row[x] = t;
    }
}

void
_nmod_mat_mulmat_ops_init(_nmod_mat_krylov_op_struct * ops,
        const nmod_mat_mulmat_t Q)
{
    slong k, D = Q->D;

    for (k = 0; k < Q->nvars; k++)
        _nmod_mat_krylov_op_init_mosaic_companion(ops + k, Q->Mtop + k,
                Q->sizes + k * D, Q->nchains[k], Q->perm + k * D);
}

void
nmod_mat_mulmat_get_dense(nmod_mat_struct * M, const nmod_mat_mulmat_t Q)
{
    slong k, r = Q->nvars;
    _nmod_mat_krylov_op_struct * ops;

    for (k = 0; k < r; k++)
        if (M[k].r != Q->D || M[k].c != Q->D)
            flint_throw(FLINT_ERROR, "nmod_mat_mulmat_get_dense: "
                        "incompatible dimensions\n");

    ops = flint_malloc((r + 1) * sizeof(_nmod_mat_krylov_op_struct));
    _nmod_mat_mulmat_ops_init(ops, Q);
    for (k = 0; k < r; k++)
    {
        _nmod_mat_krylov_op_get_dense(M + k, ops + k);
        _nmod_mat_krylov_op_clear(ops + k);
    }
    flint_free(ops);
}

/*
    One random row v (uniform entries), w_k = v M_k for all k, then
    w_k M_l against w_l M_k for k < l: r^2 products of a row by an
    operator of the mosaic companion kind.
*/
int
nmod_mat_mulmat_probably_commute(const nmod_mat_mulmat_t Q, flint_rand_t state)
{
    slong r = Q->nvars, D = Q->D, k, l;
    int ret = 1;
    nn_ptr v, w, a, b;
    _nmod_mat_krylov_op_struct * ops;

    if (r <= 1 || D == 0)
        return 1;

    ops = flint_malloc(r * sizeof(_nmod_mat_krylov_op_struct));
    _nmod_mat_mulmat_ops_init(ops, Q);
    v = _nmod_vec_init((r + 3) * D);
    w = v + D;
    a = w + r * D;
    b = a + D;

    _nmod_vec_rand(v, state, D, Q->F->mod);
    for (k = 0; k < r; k++)
        _nmod_mat_krylov_op_apply_vec(w + k * D, v, ops + k);

    for (k = 0; k < r && ret; k++)
        for (l = k + 1; l < r && ret; l++)
        {
            _nmod_mat_krylov_op_apply_vec(a, w + k * D, ops + l);
            _nmod_mat_krylov_op_apply_vec(b, w + l * D, ops + k);
            ret = _nmod_vec_equal(a, b, D);
        }

    for (k = 0; k < r; k++)
        _nmod_mat_krylov_op_clear(ops + k);
    flint_free(ops);
    _nmod_vec_clear(v);

    return ret;
}

/*
    F: row i is the unit vector of eps_i if it is in the basis (entry of
    T with state MS_BASIS), and otherwise the row of N of the generator
    eps_i among the n given (lexp, lpos), which then exists.
*/
static void
_mulmat_set_F(nmod_mat_mulmat_t Q, const _nmod_mat_multi_krylov_table_t T,
        const slong * lexp, const slong * lpos, slong n, const nmod_mat_t N,
        slong * e)
{
    slong r = Q->nvars, D = Q->D, i, j, k, x;

    for (k = 0; k < r; k++)
        e[k] = 0;

    nmod_mat_zero(Q->F);
    for (i = 0; i < Q->m; i++)
    {
        x = _nmod_mat_multi_krylov_table_find(T, e, i);
        if (x >= 0 && T->state[x] == MS_BASIS)
        {
            nmod_mat_entry(Q->F, i, T->row[x]) = 1;
            continue;
        }

        for (j = 0; j < n; j++)
        {
            if (lpos[j] != i)
                continue;
            for (k = 0; k < r && lexp[j * r + k] == 0; k++)
                ;
            if (k == r)
                break;
        }

        FLINT_ASSERT(j < n);
        if (D > 0)
            _nmod_vec_set(nmod_mat_entry_ptr(Q->F, i, 0), nmod_mat_entry_ptr(N, j, 0), D);
    }
}

/* ------------------------------------------------------------------ */
/* from the leading monomials of a Groebner basis                     */
/* ------------------------------------------------------------------ */

static slong
_npar(const slong * e, slong r)
{
    slong k, c = 0;
    for (k = 0; k < r; k++)
        c += (e[k] > 0);
    return c;
}

int
_nmod_mat_mulmat_set_staircase(nmod_mat_mulmat_t Q,
        const slong * lexp, const slong * lpos, slong n,
        const _nmod_mat_multi_krylov_order_t O, nmod_t mod)
{
    slong r = O->nvars, m = O->m, i, j, k, x, D, ncorners, len, alloc;
    slong * e, * sb;
    char * pure;
    int ret = 1;
    _nmod_mat_multi_krylov_table_t T;
    _nmod_mat_multi_krylov_heap_t H;

    /* finite dimension: for each position and variable, some X_k^a eps_i */
    pure = flint_calloc(m * r + 1, 1);
    for (j = 0; j < n; j++)
    {
        slong nz = 0, kz = 0;

        if (lpos[j] < 0 || lpos[j] >= m)
            flint_throw(FLINT_ERROR, "_nmod_mat_mulmat_set_staircase: "
                        "position out of range\n");

        for (k = 0; k < r; k++)
        {
            if (lexp[j * r + k] < 0)
                flint_throw(FLINT_ERROR, "_nmod_mat_mulmat_set_staircase: "
                            "negative exponent\n");
            if (lexp[j * r + k] > 0)
            {
                nz++;
                kz = k;
            }
        }

        if (nz == 0)
            for (k = 0; k < r; k++)
                pure[lpos[j] * r + k] = 1;
        else if (nz == 1)
            pure[lpos[j] * r + kz] = 1;
    }
    for (i = 0; i < m * r; i++)
        if (!pure[i])
            ret = 0;
    flint_free(pure);
    if (ret == 0)
        return 0;

    e = flint_malloc((r + 1) * sizeof(slong));
    _nmod_mat_multi_krylov_table_init(T, r);
    _nmod_mat_multi_krylov_heap_init(H);

    /* the generators, distinct */
    for (j = 0; j < n && ret == 1; j++)
    {
        x = _nmod_mat_multi_krylov_table_insert(T, lexp + j * r, lpos[j]);
        if (T->state[x] == MS_GEN)
            ret = -1;
        T->state[x] = MS_GEN;
    }

    /* standard monomials in increasing order: a candidate is taken once
       all its divisors are standard; it is then standard, or a corner of
       the staircase if it is a generator */
    len = alloc = 0;
    sb = NULL;
    ncorners = 0;
    for (k = 0; k < r; k++)
        e[k] = 0;
    for (i = 0; i < m && ret == 1; i++)
    {
        x = _nmod_mat_multi_krylov_table_insert(T, e, i);
        if (T->state[x] == MS_GEN)
        {
            T->state[x] = MS_CORNER;
            ncorners++;
        }
        else
        {
            T->state[x] = MS_READY;
            _nmod_mat_multi_krylov_heap_push(H, x, T, O);
        }
    }

    while (H->len > 0 && ret == 1)
    {
        slong posx;

        x = _nmod_mat_multi_krylov_heap_pop(H, T, O);
        T->state[x] = MS_BASIS;
        T->row[x] = len;
        if (len == alloc)
        {
            alloc = FLINT_MAX(64, 2 * alloc);
            sb = flint_realloc(sb, alloc * sizeof(slong));
        }
        sb[len++] = x;
        posx = T->pos[x];

        for (k = 0; k < r; k++)
        {
            slong c;

            memcpy(e, T->exp + x * r, r * sizeof(slong));
            e[k]++;
            c = _nmod_mat_multi_krylov_table_insert(T, e, posx);
            T->cnt[c]++;
            if (T->cnt[c] < _npar(e, r))
                continue;
            if (T->state[c] == MS_GEN)
            {
                T->state[c] = MS_CORNER;
                ncorners++;
            }
            else
            {
                FLINT_ASSERT(T->state[c] == MS_UNSEEN);
                T->state[c] = MS_READY;
                _nmod_mat_multi_krylov_heap_push(H, c, T, O);
            }
        }
    }

    /* a generator not reached is a strict multiple of another one */
    if (ret == 1 && ncorners != n)
        ret = -1;

    if (ret == 1)
    {
        D = len;
        _mulmat_fit(Q, r, m, D, mod.n);
        for (i = 0; i < D; i++)
        {
            memcpy(Q->exp + i * r, T->exp + sb[i] * r, r * sizeof(slong));
            Q->pos[i] = T->pos[sb[i]];
        }
        _mulmat_chains(Q, T, e);
    }

    _nmod_mat_multi_krylov_heap_clear(H);
    _nmod_mat_multi_krylov_table_clear(T);
    flint_free(sb);
    flint_free(e);

    return ret;
}

/* ------------------------------------------------------------------ */
/* the border of the basis                                            */
/* ------------------------------------------------------------------ */

/*
    The monomials of the border at the tops of the chains, for Q set by
    _nmod_mat_mulmat_set_staircase. The targets are the pairs (k, b), b a
    chain of X_k, numbered g = toff[k] + b (tvar[g] = k, tch[g] = b); the
    monomial of the target is X_k t, t the top of b. Each monomial of the
    border has an index a: it is the entry blist[a] of T (state MS_BORDER,
    row a), its targets are the list thead[a], tnext[thead[a]], ... (-1
    ends it), whose last one, home[a], has the smallest index, and lmof[a]
    is the index j of the leading monomial (lexp + j r, lpos[j]) equal to
    it, or -1; bidx[g] is the index of the monomial of the target g. T also
    has the basis monomials (state MS_BASIS, row: their index). Table
    operations only: O(r D) of them.
*/
typedef struct
{
    slong ntg, nbd;
    slong * toff;                       /* r + 1 entries */
    slong * tvar, * tch, * tnext, * bidx;   /* ntg entries each */
    slong * thead, * home, * blist, * lmof; /* nbd <= ntg entries each */
    _nmod_mat_multi_krylov_table_t T;
}
_mulmat_border_struct;

static void
_mulmat_border_init(_mulmat_border_struct * B, const nmod_mat_mulmat_t Q,
        const slong * lexp, const slong * lpos, slong n)
{
    slong r = Q->nvars, D = Q->D, j, k, b, o, x, ntg, nbd;
    slong * e = flint_malloc((r + 1) * sizeof(slong));
    _nmod_mat_multi_krylov_table_struct * T = B->T;

    B->toff = flint_malloc((r + 1) * sizeof(slong));
    B->toff[0] = 0;
    for (k = 0; k < r; k++)
        B->toff[k + 1] = B->toff[k] + Q->nchains[k];
    ntg = B->ntg = B->toff[r];

    /* the border monomials have at most r D targets */
    B->tvar = flint_malloc((4 * ntg + 1) * sizeof(slong));
    B->tch = B->tvar + ntg;
    B->tnext = B->tch + ntg;
    B->bidx = B->tnext + ntg;
    B->thead = flint_malloc((4 * ntg + 1) * sizeof(slong));
    B->home = B->thead + ntg;
    B->blist = B->home + ntg;
    B->lmof = B->blist + ntg;

    _mulmat_basis_table(T, Q);

    nbd = 0;
    for (k = 0; k < r; k++)
        for (b = 0, o = 0; b < Q->nchains[k]; b++)
        {
            slong t, g = B->toff[k] + b;

            o += Q->sizes[k * D + b];
            t = Q->perm[k * D + o - 1];
            memcpy(e, Q->exp + t * r, r * sizeof(slong));
            e[k]++;
            x = _nmod_mat_multi_krylov_table_insert(T, e, Q->pos[t]);
            FLINT_ASSERT(T->state[x] != MS_BASIS);
            if (T->state[x] != MS_BORDER)
            {
                T->state[x] = MS_BORDER;
                T->row[x] = nbd;
                B->blist[nbd] = x;
                B->thead[nbd] = -1;
                B->home[nbd] = g;
                B->lmof[nbd] = -1;
                nbd++;
            }
            B->tvar[g] = k;
            B->tch[g] = b;
            B->bidx[g] = T->row[x];
            B->tnext[g] = B->thead[T->row[x]];
            B->thead[T->row[x]] = g;
        }
    B->nbd = nbd;

    /* the leading monomials (those of degree 0 are not in the border) */
    for (j = 0; j < n; j++)
    {
        x = _nmod_mat_multi_krylov_table_find(T, lexp + j * r, lpos[j]);
        if (x >= 0 && T->state[x] == MS_BORDER)
            B->lmof[T->row[x]] = j;
    }

    flint_free(e);
}

static void
_mulmat_border_clear(_mulmat_border_struct * B)
{
    _nmod_mat_multi_krylov_table_clear(B->T);
    flint_free(B->toff);
    flint_free(B->tvar);
    flint_free(B->thead);
}

/*
    For the entry c of T, a monomial of the border which is not a leading
    monomial: returns the variable X_l with the fewest chains (the first
    one among those with as many) such that c / X_l is in the border (it
    exists if the leading monomials generate the module of which Q is the
    staircase, see multi_krylov_impl.h), and sets *y to the entry of c /
    X_l; throws if there is none.
*/
static slong
_mulmat_border_divisor(slong * y, _nmod_mat_multi_krylov_table_t T,
        const slong * nchains, slong c)
{
    slong r = T->nvars, l, bl = -1, z;

    *y = -1;
    for (l = 0; l < r; l++)
    {
        if (T->exp[c * r + l] == 0)
            continue;
        z = _nmod_mat_multi_krylov_table_parent(T, c, l);
        if (z < 0 || T->state[z] != MS_BORDER)
            continue;
        if (bl < 0 || nchains[l] < nchains[bl])
        {
            bl = l;
            *y = z;
        }
    }

    if (bl < 0)
        flint_throw(FLINT_ERROR, "_nmod_mat_mulmat_set_border: "
                    "a monomial of the border is neither a leading "
                    "monomial nor a multiple of the border\n");

    return bl;
}

/*
    Border recurrence (first step of the FGLM algorithm): the monomials of
    the border in increasing order, the normal form of each being written
    in the rows of all its targets, and read from the row of its home
    target.
*/
void
_nmod_mat_mulmat_set_border(nmod_mat_mulmat_t Q,
        const slong * lexp, const slong * lpos, slong n, const nmod_mat_t N,
        const _nmod_mat_multi_krylov_order_t O)
{
    slong r = Q->nvars, D = Q->D, k, a;
    slong * e;
    _mulmat_border_struct B;
    _nmod_mat_multi_krylov_table_struct * T = B.T;
    _nmod_mat_krylov_op_struct * ops;

    FLINT_ASSERT(O->nvars == r && O->m == Q->m);
    FLINT_ASSERT(N->r == n && N->c == D);

    e = flint_malloc((r + 1) * sizeof(slong));
    _mulmat_border_init(&B, Q, lexp, lpos, n);

    for (k = 0; k < r; k++)
    {
        nmod_mat_clear(Q->Mtop + k);
        nmod_mat_init(Q->Mtop + k, Q->nchains[k], D, Q->F->mod.n);
    }

    /* increasing order; blist[a] then holds the table entry of the a-th
       smallest monomial of the border, whose index is T->row */
    _nmod_mat_multi_krylov_sort(B.blist, B.nbd, T->exp, T->pos, O);

    ops = flint_malloc((r + 1) * sizeof(_nmod_mat_krylov_op_struct));
    _nmod_mat_mulmat_ops_init(ops, Q);

    for (a = 0; a < B.nbd; a++)
    {
        slong c = B.blist[a], ic = T->row[c], g, h = B.home[ic];
        nn_ptr dst = nmod_mat_entry_ptr(Q->Mtop + B.tvar[h], B.tch[h], 0);

        if (B.lmof[ic] >= 0)
        {
            if (D > 0)
                _nmod_vec_set(dst, nmod_mat_entry_ptr(N, B.lmof[ic], 0), D);
        }
        else
        {
            /* c = X_l y with y in the border (cheapest product) */
            slong l, y;

            l = _mulmat_border_divisor(&y, T, Q->nchains, c);
            g = B.home[T->row[y]];
            _nmod_mat_krylov_op_apply_vec(dst,
                    nmod_mat_entry_ptr(Q->Mtop + B.tvar[g], B.tch[g], 0), ops + l);
        }

        for (g = B.thead[ic]; g >= 0; g = B.tnext[g])
            if (g != h && D > 0)
                _nmod_vec_set(nmod_mat_entry_ptr(Q->Mtop + B.tvar[g], B.tch[g], 0), dst, D);
    }

    for (k = 0; k < r; k++)
        _nmod_mat_krylov_op_clear(ops + k);
    flint_free(ops);

    /* F: eps_i standard, or a generator of degree 0 */
    _mulmat_set_F(Q, T, lexp, lpos, n, N, e);

    _mulmat_border_clear(&B);
    flint_free(e);
}

/* ------------------------------------------------------------------ */
/* top rows on demand                                                 */
/* ------------------------------------------------------------------ */

/*
    Provider of the lazy operators (see multi_krylov_impl.h). The normal
    form NF(c) of a monomial c of the border (index a) is nf[a], once
    formed: the row of N of a leading monomial (not copied), or computed by
    the border recurrence NF(c) = NF(c / X_l) M_l, X_l = X_{bvar[a]},
    c / X_l = the monomial of index bpar[a] (the choice of the eager
    recurrence, so that the values are the same, also for a family which
    is not a Groebner basis, see below). The top row of the target g = (k,
    b) is trow[g] = nf[bidx[g]] once formed.

    Order and termination. The product NF(y) M_l reads the rows of M_l at
    the tops s of its chains where NF(y) is nonzero, that is NF(X_l s) if
    X_l s is not standard. The support of the normal form of a monomial u
    of the border is made of standard monomials smaller than u: for a
    leading monomial, those of the tail of its element; for u = X_l y, the
    monomials s of the support of NF(y), smaller than y, give X_l s < u,
    which is standard or (in the border) has its support below X_l s, by
    induction on the order. So the dependencies of NF(c) (NF(c / X_l) and
    the NF(X_l s)) are monomials of the border smaller than c, the
    recurrence only reads rows formed before, as in the eager recurrence
    (which takes the monomials in increasing order, so that its other rows
    are not read: zero and not yet formed rows give the same products), and
    it does not use the Groebner property. The rows are formed by an
    explicit stack instead of recursion (the chains of dependencies can
    be as long as the number of monomials of the border): the monomial on
    top is formed if its dependencies are, otherwise one missing
    dependency is pushed (cur[a] keeps the position of the scan of the
    tops, which only advances). An entry is pushed by prepare, or by the
    filling of a variable (its missing targets, at most once per
    variable), or as a missing dependency of the entry below it, a
    smaller monomial; so above the entries pushed by prepare and by each
    filling, the stack holds one decreasing run (at most nbd entries), and
    it has at most (r + 1) nbd + 2 ntg + r entries. Each step pops the
    entry on top (formed, or a marker), starts a filling (at most r
    times), or pushes a missing dependency, which is formed before the
    entry below it is examined again; so the process ends.

    Variables: partial (top rows formed one by one, products as sums of
    the rows used), being filled, or full (all top rows in R[k], a t x D
    matrix of aligned rows, op->R set: mosaic companion products). A
    variable is filled when a product needs half of its top rows or more
    (the union of the tops where the rows of a batch are nonzero, or the
    tops where NF(y) is nonzero in the recurrence): its missing targets are
    pushed above a marker -(k + 1), whose pop copies into R[k] the rows
    formed elsewhere. The rows computed for a variable being filled are
    computed in its matrix R, the other ones in blocks of POOL_ROWS rows.
    The threshold one half is not critical: the thresholds 1/4, 1/2, 3/4
    and 1 form the same rows on 33 Groebner bases of polynomial systems
    (DRL -> LEX, by simulation), except a few percent of them on the
    cyclic and grid instances.
*/

#define LAZY_PARTIAL 0
#define LAZY_FILLING 1
#define LAZY_FULL 2

#define POOL_ROWS 64

static void
_lazy_push(_nmod_mat_mulmat_lazy_struct * L, slong x)
{
    if (L->sp == L->salloc)
    {
        L->salloc = FLINT_MAX(64, 2 * L->salloc);
        L->stack = flint_realloc(L->stack, L->salloc * sizeof(slong));
    }
    L->stack[L->sp++] = x;
}

/* a new row of D entries (not zeroed) */
static nn_ptr
_lazy_pool_row(_nmod_mat_mulmat_lazy_struct * L)
{
    if (L->npool == 0 || L->pooluse == POOL_ROWS)
    {
        if (L->npool == L->poolalloc)
        {
            L->poolalloc = FLINT_MAX(8, 2 * L->poolalloc);
            L->pool = flint_realloc(L->pool, 2 * L->poolalloc * sizeof(nmod_mat_struct));
        }
        _nmod_mat_krylov_work_init(L->pool + 2 * L->npool,
                L->pool + 2 * L->npool + 1, POOL_ROWS, L->D, L->mod);
        L->npool++;
        L->pooluse = 0;
    }

    return nmod_mat_entry_ptr(L->pool + 2 * (L->npool - 1), L->pooluse++, 0);
}

/* where NF of the monomial of index x is computed: the row of a target of
   x in a variable being filled, or a new row */
static nn_ptr
_lazy_home(_nmod_mat_mulmat_lazy_struct * L, slong x)
{
    slong g, k;

    for (g = L->thead[x]; g >= 0; g = L->tnext[g])
    {
        k = L->tvar[g];
        if (L->vstate[k] == LAZY_FILLING)
            return nmod_mat_entry_ptr(L->R + k, g - L->toff[k], 0);
    }

    return _lazy_pool_row(L);
}

/* NF of the monomial of index x is the row v: the top rows of its
   targets */
static void
_lazy_set(_nmod_mat_mulmat_lazy_struct * L, slong x, nn_srcptr v)
{
    slong g;

    L->nf[x] = v;
    for (g = L->thead[x]; g >= 0; g = L->tnext[g])
        if (L->trow[g] == NULL)
            L->trow[g] = v;
}

/* variable k: R allocated, the marker and its missing targets pushed (the
   first chain on top) */
static void
_lazy_start_fill(_nmod_mat_mulmat_lazy_struct * L, slong k)
{
    slong b, t = L->ops[k].nblocks, g0 = L->toff[k];

    FLINT_ASSERT(L->vstate[k] == LAZY_PARTIAL);
    L->vstate[k] = LAZY_FILLING;
    _nmod_mat_krylov_work_init(L->R + k, L->Rraw + k, t, L->D, L->mod);
    _lazy_push(L, -(k + 1));
    for (b = t - 1; b >= 0; b--)
        if (L->trow[g0 + b] == NULL)
            _lazy_push(L, L->bidx[g0 + b]);
}

/* variable k, all its top rows formed: copied into R where they are not */
static void
_lazy_finish_fill(_nmod_mat_mulmat_lazy_struct * L, slong k)
{
    slong b, t = L->ops[k].nblocks, g0 = L->toff[k];

    FLINT_ASSERT(L->vstate[k] == LAZY_FILLING);
    for (b = 0; b < t; b++)
    {
        nn_ptr row = nmod_mat_entry_ptr(L->R + k, b, 0);

        FLINT_ASSERT(L->trow[g0 + b] != NULL);
        if (L->trow[g0 + b] != row)
        {
            if (L->D > 0)
                _nmod_vec_set(row, L->trow[g0 + b], L->D);
            L->trow[g0 + b] = row;
        }
    }
    L->vstate[k] = LAZY_FULL;
    L->ops[k].R = L->R + k;
    L->nfull++;
}

/* processes the stack until it is empty (see above) */
static void
_lazy_run(_nmod_mat_mulmat_lazy_struct * L)
{
    while (L->sp > 0)
    {
        slong x = L->stack[L->sp - 1], y, l, t, b, s;
        const _nmod_mat_krylov_op_struct * op;
        nn_srcptr v;
        nn_ptr dst;

        if (x < 0)
        {
            L->sp--;
            _lazy_finish_fill(L, -x - 1);
            continue;
        }

        if (L->nf[x] != NULL)
        {
            L->sp--;
            continue;
        }

        if (L->blm[x] >= 0)
        {
            L->sp--;
            _lazy_set(L, x, nmod_mat_entry_ptr(L->N, L->blm[x], 0));
            L->nread++;
            continue;
        }

        y = L->bpar[x];
        if (L->nf[y] == NULL)
        {
            _lazy_push(L, y);
            continue;
        }

        l = L->bvar[x];
        op = L->ops + l;
        t = op->nblocks;
        v = L->nf[y];

        if (L->cur[x] < 0)
        {
            L->cur[x] = 0;
            if (L->vstate[l] == LAZY_PARTIAL)
            {
                for (b = 0, s = 0; b < t; b++)
                    s += (v[op->top[b]] != 0);
                if (2 * s >= t && s > 0)
                {
                    _lazy_start_fill(L, l);
                    continue;
                }
            }
        }

        if (L->vstate[l] != LAZY_FULL)
        {
            for (b = L->cur[x]; b < t; b++)
                if (v[op->top[b]] != 0 && op->trow[b] == NULL)
                    break;
            L->cur[x] = b;
            if (b < t)
            {
                _lazy_push(L, L->bidx[L->toff[l] + b]);
                continue;
            }
        }

        dst = _lazy_home(L, x);
        _nmod_mat_krylov_lazy_apply_vec(dst, v, op);
        L->sp--;
        _lazy_set(L, x, dst);
        L->nrec++;
    }
}

/*
    The function prepare of the operators (krylov_impl.h): the top rows of
    X_k at the union of the tops where the rows of In are nonzero; X_k is
    filled if they are half of its tops or more (the threshold, see above).
*/
static void
_lazy_prepare(void * lazy, slong k, const nmod_mat_struct * In)
{
    _nmod_mat_mulmat_lazy_struct * L = lazy;
    const _nmod_mat_krylov_op_struct * op = L->ops + k;
    slong a, b, u = 0, t = op->nblocks, g0 = L->toff[k];
#if defined(NMOD_MAT_MULTI_KRYLOV_TIMINGS)
    double t0 = (double) clock() / CLOCKS_PER_SEC;
#endif

    if (L->vstate[k] == LAZY_FULL)
        return;

    FLINT_ASSERT(L->vstate[k] == LAZY_PARTIAL && L->sp == 0);

    for (a = 0; a < In->r; a++)
    {
        nn_srcptr v = nmod_mat_entry_ptr(In, a, 0);

        for (b = 0; b < t; b++)
            if (v[op->top[b]] != 0 && !L->mark[b])
            {
                L->mark[b] = 1;
                L->list[u++] = b;
            }
    }
    for (a = 0; a < u; a++)
        L->mark[L->list[a]] = 0;

    if (2 * u >= t && u > 0)
        _lazy_start_fill(L, k);
    else
        for (a = u - 1; a >= 0; a--)
            if (L->trow[g0 + L->list[a]] == NULL)
                _lazy_push(L, L->bidx[g0 + L->list[a]]);

    _lazy_run(L);

#if defined(NMOD_MAT_MULTI_KRYLOV_TIMINGS)
    L->t_build += (double) clock() / CLOCKS_PER_SEC - t0;
#endif
}

void
_nmod_mat_mulmat_lazy_init(_nmod_mat_mulmat_lazy_t L, nmod_mat_mulmat_t Q,
        const slong * lexp, const slong * lpos, slong n, const nmod_mat_t N)
{
    slong r = Q->nvars, D = Q->D, k, a, tmax = 0;
    slong * e;
    _mulmat_border_struct B;

    FLINT_ASSERT(N->r == n && N->c == D);

    e = flint_malloc((r + 1) * sizeof(slong));
    _mulmat_border_init(&B, Q, lexp, lpos, n);

    L->nvars = r;
    L->D = D;
    L->mod = Q->F->mod;
    L->N = N;
    L->ntg = B.ntg;
    L->nbd = B.nbd;

    /* the arrays of B which are kept: toff; tvar, tnext, bidx (block of
       tvar); thead, lmof (block of thead) */
    L->toff = B.toff;
    L->tvar = B.tvar;
    L->tnext = B.tnext;
    L->bidx = B.bidx;
    L->thead = B.thead;
    L->blm = B.lmof;

    /* recurrence: bvar, bpar; nf; cur */
    L->bvar = flint_malloc((3 * B.nbd + 1) * sizeof(slong));
    L->bpar = L->bvar + B.nbd;
    L->cur = L->bpar + B.nbd;
    for (a = 0; a < B.nbd; a++)
    {
        L->cur[a] = -1;
        L->bvar[a] = L->bpar[a] = -1;
        if (B.lmof[a] < 0)
        {
            slong y;

            L->bvar[a] = _mulmat_border_divisor(&y, B.T, Q->nchains, B.blist[a]);
            L->bpar[a] = B.T->row[y];
        }
    }
    L->nf = flint_calloc(B.nbd + 1, sizeof(nn_srcptr));
    L->trow = flint_calloc(B.ntg + 1, sizeof(nn_srcptr));

    /* F: eps_i standard, or a generator of degree 0 */
    _mulmat_set_F(Q, B.T, lexp, lpos, n, N, e);

    /* the table is not needed any more */
    _nmod_mat_multi_krylov_table_clear(B.T);

    L->ops = flint_malloc((r + 1) * sizeof(_nmod_mat_krylov_op_struct));
    L->R = flint_malloc((2 * r + 1) * sizeof(nmod_mat_struct));
    L->Rraw = L->R + r;
    L->vstate = flint_calloc(r + 1, sizeof(int));
    for (k = 0; k < r; k++)
    {
        _nmod_mat_krylov_op_init_mosaic_companion_lazy(L->ops + k,
                Q->sizes + k * D, Q->nchains[k], Q->perm + k * D, L->mod,
                L->trow + L->toff[k], L, _lazy_prepare, k);
        tmax = FLINT_MAX(tmax, Q->nchains[k]);
    }

    L->mark = flint_calloc(tmax + 1, 1);
    L->list = flint_malloc((tmax + 1) * sizeof(slong));
    L->stack = NULL;
    L->sp = L->salloc = 0;
    L->pool = NULL;
    L->npool = L->poolalloc = L->pooluse = 0;
    L->nread = L->nrec = L->nfull = 0;
    L->t_build = 0.0;

    flint_free(e);
}

void
_nmod_mat_mulmat_lazy_clear(_nmod_mat_mulmat_lazy_t L)
{
    slong k;

    for (k = 0; k < L->nvars; k++)
    {
        _nmod_mat_krylov_op_clear(L->ops + k);
        if (L->vstate[k] != LAZY_PARTIAL)
            _nmod_mat_krylov_work_clear(L->R + k, L->Rraw + k);
    }
    for (k = 0; k < L->npool; k++)
        _nmod_mat_krylov_work_clear(L->pool + 2 * k, L->pool + 2 * k + 1);

    flint_free(L->pool);
    flint_free(L->ops);
    flint_free(L->R);
    flint_free(L->vstate);
    flint_free(L->toff);
    flint_free(L->tvar);
    flint_free(L->thead);
    flint_free(L->bvar);
    flint_free(L->nf);
    flint_free(L->trow);
    flint_free(L->mark);
    flint_free(L->list);
    flint_free(L->stack);
}

void
_nmod_mat_mulmat_lazy_fill(_nmod_mat_mulmat_lazy_t L)
{
    slong k;

    for (k = 0; k < L->nvars; k++)
        if (L->vstate[k] == LAZY_PARTIAL)
        {
            _lazy_start_fill(L, k);
            _lazy_run(L);
        }
}
