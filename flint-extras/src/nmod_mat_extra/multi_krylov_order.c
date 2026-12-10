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
#include <flint/nmod_mat.h>
#include "nmod_mat_extra/multi_krylov_impl.h"

/* ------------------------------------------------------------------ */
/* orders                                                             */
/* ------------------------------------------------------------------ */

void
_nmod_mat_multi_krylov_order_init(_nmod_mat_multi_krylov_order_t O,
        ordering_t ord, slong nvars, slong m, module_ordering_t mord,
        const slong * shift)
{
    FLINT_ASSERT(ord == ORD_LEX || ord == ORD_DEGLEX || ord == ORD_DEGREVLEX);
    FLINT_ASSERT(nvars >= 1 && m >= 0);
    FLINT_ASSERT(mord == MOD_ORD_TOP || shift == NULL);

    O->ord = ord;
    O->nvars = nvars;
    O->m = m;
    O->mord = mord;
    O->shift = NULL;

    if (shift != NULL && m > 0)
    {
        O->shift = flint_malloc(m * nvars * sizeof(slong));
        memcpy(O->shift, shift, m * nvars * sizeof(slong));
    }
}

void
_nmod_mat_multi_krylov_order_clear(_nmod_mat_multi_krylov_order_t O)
{
    if (O->shift != NULL)
        flint_free(O->shift);
}

/*
    Base order on a + sa against b + sb (sa, sb: NULL for zero), FLINT's
    conventions: LEX compares a_0, then a_1, ...; DEGLEX the total degree
    then LEX; DEGREVLEX the total degree, then a > b iff the last nonzero
    entry of a - b is negative.
*/
static int
_base_cmp(ordering_t ord, const slong * a, const slong * sa,
        const slong * b, const slong * sb, slong r)
{
    slong k, x, y;

    if (ord != ORD_LEX)
    {
        slong da = 0, db = 0;

        for (k = 0; k < r; k++)
        {
            da += a[k] + (sa ? sa[k] : 0);
            db += b[k] + (sb ? sb[k] : 0);
        }

        if (da != db)
            return (da < db) ? -1 : 1;
    }

    if (ord == ORD_DEGREVLEX)
    {
        for (k = r - 1; k >= 0; k--)
        {
            x = a[k] + (sa ? sa[k] : 0);
            y = b[k] + (sb ? sb[k] : 0);
            if (x != y)
                return (x > y) ? -1 : 1;
        }
        return 0;
    }

    for (k = 0; k < r; k++)
    {
        x = a[k] + (sa ? sa[k] : 0);
        y = b[k] + (sb ? sb[k] : 0);
        if (x != y)
            return (x < y) ? -1 : 1;
    }

    return 0;
}

int
_nmod_mat_multi_krylov_order_cmp(const _nmod_mat_multi_krylov_order_t O,
        const slong * ea, slong ia, const slong * eb, slong ib)
{
    slong r = O->nvars;
    int c;

    if (O->mord == MOD_ORD_POT)
    {
        if (ia != ib)
            return (ia < ib) ? -1 : 1;
        return _base_cmp(O->ord, ea, NULL, eb, NULL, r);
    }

    if (O->shift != NULL)
        c = _base_cmp(O->ord, ea, O->shift + ia * r, eb, O->shift + ib * r, r);
    else
        c = _base_cmp(O->ord, ea, NULL, eb, NULL, r);

    if (c != 0)
        return c;

    return (ia < ib) ? -1 : (ia > ib);
}

/* ------------------------------------------------------------------ */
/* table of monomials                                                 */
/* ------------------------------------------------------------------ */

static ulong
_hash(const slong * e, slong i, slong r)
{
    ulong h = (ulong) i * UWORD(0x9e3779b97f4a7c15);
    slong k;

    for (k = 0; k < r; k++)
    {
        h ^= (ulong) e[k] + UWORD(0x9e3779b97f4a7c15) + (h << 6) + (h >> 2);
        h *= UWORD(0xff51afd7ed558ccd);
    }

    return h ^ (h >> 32);
}

void
_nmod_mat_multi_krylov_table_init(_nmod_mat_multi_krylov_table_t T, slong nvars)
{
    slong j;

    T->nvars = nvars;
    T->len = 0;
    T->alloc = 0;
    T->exp = T->pos = T->cnt = T->row = T->depth = T->aux = NULL;
    T->state = NULL;
    T->wexp = flint_malloc((nvars + 1) * sizeof(slong));
    T->hmask = 63;
    T->hash = flint_malloc((T->hmask + 1) * sizeof(slong));
    for (j = 0; j <= T->hmask; j++)
        T->hash[j] = -1;
}

void
_nmod_mat_multi_krylov_table_clear(_nmod_mat_multi_krylov_table_t T)
{
    flint_free(T->exp);
    flint_free(T->pos);
    flint_free(T->state);
    flint_free(T->cnt);
    flint_free(T->row);
    flint_free(T->depth);
    flint_free(T->aux);
    flint_free(T->hash);
    flint_free(T->wexp);
}

slong
_nmod_mat_multi_krylov_table_find(const _nmod_mat_multi_krylov_table_t T,
        const slong * e, slong i)
{
    slong r = T->nvars, x;
    ulong h;

    for (h = _hash(e, i, r) & T->hmask; (x = T->hash[h]) != -1;
            h = (h + 1) & T->hmask)
        if (T->pos[x] == i && !memcmp(T->exp + x * r, e, r * sizeof(slong)))
            return x;

    return -1;
}

slong
_nmod_mat_multi_krylov_table_insert(_nmod_mat_multi_krylov_table_t T,
        const slong * e, slong i)
{
    slong r = T->nvars, x, j;
    ulong h;

    x = _nmod_mat_multi_krylov_table_find(T, e, i);
    if (x >= 0)
        return x;

    if (T->len == T->alloc)
    {
        slong a = FLINT_MAX(64, 2 * T->alloc);

        T->exp = flint_realloc(T->exp, a * r * sizeof(slong));
        T->pos = flint_realloc(T->pos, a * sizeof(slong));
        T->state = flint_realloc(T->state, a);
        T->cnt = flint_realloc(T->cnt, a * sizeof(slong));
        T->row = flint_realloc(T->row, a * sizeof(slong));
        T->depth = flint_realloc(T->depth, a * sizeof(slong));
        T->aux = flint_realloc(T->aux, a * sizeof(slong));
        T->alloc = a;
    }

    /* load at most 1/2 */
    if (2 * (T->len + 1) > T->hmask + 1)
    {
        slong nm = 2 * (T->hmask + 1) - 1;

        flint_free(T->hash);
        T->hash = flint_malloc((nm + 1) * sizeof(slong));
        for (j = 0; j <= nm; j++)
            T->hash[j] = -1;
        T->hmask = nm;
        for (j = 0; j < T->len; j++)
        {
            for (h = _hash(T->exp + j * r, T->pos[j], r) & nm; T->hash[h] != -1;
                    h = (h + 1) & nm)
                ;
            T->hash[h] = j;
        }
    }

    x = T->len++;
    for (h = _hash(e, i, r) & T->hmask; T->hash[h] != -1; h = (h + 1) & T->hmask)
        ;
    T->hash[h] = x;

    memcpy(T->exp + x * r, e, r * sizeof(slong));
    T->pos[x] = i;
    T->state[x] = 0;
    T->cnt[x] = 0;
    T->row[x] = -1;
    T->depth[x] = 0;
    T->aux[x] = -1;

    return x;
}

slong
_nmod_mat_multi_krylov_table_parent(_nmod_mat_multi_krylov_table_t T,
        slong x, slong k)
{
    slong r = T->nvars;

    FLINT_ASSERT(T->exp[x * r + k] > 0);

    memcpy(T->wexp, T->exp + x * r, r * sizeof(slong));
    T->wexp[k]--;

    return _nmod_mat_multi_krylov_table_find(T, T->wexp, T->pos[x]);
}

int
_nmod_mat_multi_krylov_table_less(const _nmod_mat_multi_krylov_table_t T,
        const _nmod_mat_multi_krylov_order_t O, slong x, slong y)
{
    slong r = T->nvars;

    return _nmod_mat_multi_krylov_order_cmp(O, T->exp + x * r, T->pos[x],
                                            T->exp + y * r, T->pos[y]) < 0;
}

/* ------------------------------------------------------------------ */
/* heap                                                               */
/* ------------------------------------------------------------------ */

void
_nmod_mat_multi_krylov_heap_init(_nmod_mat_multi_krylov_heap_t H)
{
    H->h = NULL;
    H->len = H->alloc = 0;
}

void
_nmod_mat_multi_krylov_heap_clear(_nmod_mat_multi_krylov_heap_t H)
{
    flint_free(H->h);
}

void
_nmod_mat_multi_krylov_heap_push(_nmod_mat_multi_krylov_heap_t H, slong x,
        const _nmod_mat_multi_krylov_table_t T,
        const _nmod_mat_multi_krylov_order_t O)
{
    slong c, p;

    if (H->len == H->alloc)
    {
        H->alloc = FLINT_MAX(16, 2 * H->alloc);
        H->h = flint_realloc(H->h, H->alloc * sizeof(slong));
    }

    c = H->len++;
    while (c > 0)
    {
        p = (c - 1) / 2;
        if (!_nmod_mat_multi_krylov_table_less(T, O, x, H->h[p]))
            break;
        H->h[c] = H->h[p];
        c = p;
    }

    H->h[c] = x;
}

slong
_nmod_mat_multi_krylov_heap_pop(_nmod_mat_multi_krylov_heap_t H,
        const _nmod_mat_multi_krylov_table_t T,
        const _nmod_mat_multi_krylov_order_t O)
{
    slong top, last, c = 0, ch, hl;

    FLINT_ASSERT(H->len > 0);

    top = H->h[0];
    hl = --H->len;
    last = H->h[hl];

    while ((ch = 2 * c + 1) < hl)
    {
        if (ch + 1 < hl && _nmod_mat_multi_krylov_table_less(T, O, H->h[ch + 1], H->h[ch]))
            ch++;
        if (!_nmod_mat_multi_krylov_table_less(T, O, H->h[ch], last))
            break;
        H->h[c] = H->h[ch];
        c = ch;
    }

    if (hl > 0)
        H->h[c] = last;

    return top;
}

/* ------------------------------------------------------------------ */
/* results                                                            */
/* ------------------------------------------------------------------ */

/* the modulus of B and R is a placeholder, set from F by the functions */
void
nmod_mat_multi_krylov_init(nmod_mat_multi_krylov_t res)
{
    res->nvars = res->m = res->D = 0;
    res->rank = res->nlm = 0;
    res->bexp = res->bpos = res->lexp = res->lpos = NULL;
    nmod_mat_init(res->B, 0, 0, 2);
    nmod_mat_init(res->R, 0, 0, 2);
}

void
nmod_mat_multi_krylov_clear(nmod_mat_multi_krylov_t res)
{
    flint_free(res->bexp);
    flint_free(res->bpos);
    flint_free(res->lexp);
    flint_free(res->lpos);
    nmod_mat_clear(res->B);
    nmod_mat_clear(res->R);
}

void
_nmod_mat_multi_krylov_fit(nmod_mat_multi_krylov_t res, ulong n,
        slong nvars, slong m, slong D, slong rank, slong nlm, int relations)
{
    res->nvars = nvars;
    res->m = m;
    res->D = D;
    res->rank = rank;
    res->nlm = nlm;
    res->bexp = flint_realloc(res->bexp, (rank * nvars + 1) * sizeof(slong));
    res->bpos = flint_realloc(res->bpos, (rank + 1) * sizeof(slong));
    res->lexp = flint_realloc(res->lexp, (nlm * nvars + 1) * sizeof(slong));
    res->lpos = flint_realloc(res->lpos, (nlm + 1) * sizeof(slong));
    nmod_mat_clear(res->B);
    nmod_mat_init(res->B, rank, D, n);
    nmod_mat_clear(res->R);
    if (relations)
        nmod_mat_init(res->R, nlm, rank, n);
    else
        nmod_mat_init(res->R, 0, 0, n);
}

typedef struct
{
    const _nmod_mat_multi_krylov_order_struct * O;
    const slong * exp, * pos;
}
_sort_ctx_struct;

static int
_sort_cmp(const void * x, const void * y, void * data)
{
    const _sort_ctx_struct * c = data;
    slong a = *(const slong *) x, b = *(const slong *) y, r = c->O->nvars;

    return _nmod_mat_multi_krylov_order_cmp(c->O, c->exp + a * r, c->pos[a],
                                            c->exp + b * r, c->pos[b]);
}

void
_nmod_mat_multi_krylov_sort(slong * idx, slong n, const slong * exp,
        const slong * pos, const _nmod_mat_multi_krylov_order_t O)
{
    _sort_ctx_struct c;

    if (n <= 1)
        return;

    c.O = O;
    c.exp = exp;
    c.pos = pos;
    flint_sort(idx, n, sizeof(slong), _sort_cmp, &c);
}

void
_nmod_mat_multi_krylov_sort_lm(nmod_mat_multi_krylov_t res,
        const _nmod_mat_multi_krylov_order_t O)
{
    slong n = res->nlm, r = res->nvars, a;
    slong * perm, * E, * I;
    _sort_ctx_struct c;
    nmod_mat_t R2;

    if (n <= 1)
        return;

    perm = flint_malloc(n * sizeof(slong));
    for (a = 0; a < n; a++)
        perm[a] = a;
    c.O = O;
    c.exp = res->lexp;
    c.pos = res->lpos;
    flint_sort(perm, n, sizeof(slong), _sort_cmp, &c);

    E = flint_malloc(n * r * sizeof(slong));
    I = flint_malloc(n * sizeof(slong));
    nmod_mat_init(R2, res->R->r, res->R->c, res->R->mod.n);
    for (a = 0; a < n; a++)
    {
        memcpy(E + a * r, res->lexp + perm[a] * r, r * sizeof(slong));
        I[a] = res->lpos[perm[a]];
        if (res->R->r == n && res->R->c > 0)
            memcpy(nmod_mat_entry_ptr(R2, a, 0), nmod_mat_entry_ptr(res->R, perm[a], 0),
                   res->R->c * sizeof(ulong));
    }

    flint_free(res->lexp);
    flint_free(res->lpos);
    res->lexp = E;
    res->lpos = I;
    nmod_mat_swap(res->R, R2);
    nmod_mat_clear(R2);
    flint_free(perm);
}

void
_nmod_mat_multi_krylov_stats_init(_nmod_mat_multi_krylov_stats_struct * st)
{
    memset(st, 0, sizeof(_nmod_mat_multi_krylov_stats_struct));
}

void
_nmod_mat_multi_krylov_stats_clear(_nmod_mat_multi_krylov_stats_struct * st)
{
    flint_free(st->gsize);
    st->gsize = NULL;
}
