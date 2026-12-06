/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_MAT_MULTI_KRYLOV_IMPL_H
#define NMOD_MAT_MULTI_KRYLOV_IMPL_H

#include <flint/mpoly_types.h>
#include <flint/nmod_mat.h>

#include "nmod_mat_extra.h"
#include "nmod_mat_extra/krylov_impl.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
    Internal interface of the multivariate Krylov functions
    (multi_krylov*.c), see nmod_mat_extra.h for the definitions.

    A monomial X^e eps_i of K[X_0, ..., X_{r-1}]^m is given by its exponent
    vector e (r = nvars nonnegative entries, e[k] the exponent of X_k) and
    its position i. Its row is F_i M_0^e_0 ... M_{r-1}^e_{r-1}, the M_k
    being r commuting operators (_nmod_mat_krylov_op_struct, any kind) on
    rows of length D.
*/

/*
    Module order on the monomials: base order ord (ORD_LEX, ORD_DEGLEX,
    ORD_DEGREVLEX, with FLINT's meaning: X_0 is the most significant
    variable), and either TOP with shifts s_i in N^r (s = NULL: zero),
    X^a eps_i < X^b eps_j iff X^(a + s_i) < X^(b + s_j), or these are
    equal and i < j; or POT (mord = MOD_ORD_POT, no shift),
    X^a eps_i < X^b eps_j iff i < j, or i = j and X^a < X^b. The shift is
    copied, row i of the m x nvars array (row-major) being s_i.

    An additive weighted degree would be one more field (the weights)
    used in place of the total degree in the comparison.
*/
typedef struct
{
    ordering_t ord;
    slong nvars;
    slong m;
    module_ordering_t mord;
    slong * shift;          /* m * nvars entries, or NULL */
}
_nmod_mat_multi_krylov_order_struct;

typedef _nmod_mat_multi_krylov_order_struct _nmod_mat_multi_krylov_order_t[1];

void _nmod_mat_multi_krylov_order_init(_nmod_mat_multi_krylov_order_t O,
        ordering_t ord, slong nvars, slong m, module_ordering_t mord,
        const slong * shift);
void _nmod_mat_multi_krylov_order_clear(_nmod_mat_multi_krylov_order_t O);

/* sign of X^ea eps_ia - X^eb eps_ib for the order (0 iff equal) */
int _nmod_mat_multi_krylov_order_cmp(const _nmod_mat_multi_krylov_order_t O,
        const slong * ea, slong ia, const slong * eb, slong ib);

/*
    Table of monomials, with a hash map from (e, i) to the index of the
    entry, and per-entry fields for the algorithms: state, number of
    parents X^e/X_k in the basis (cnt), basis row (row), speculation depth
    (depth) and chunk position or other auxiliary data (aux). Entries are
    never removed, so that indices are stable.
*/
typedef struct
{
    slong nvars;
    slong len, alloc;
    slong * exp;            /* len * nvars */
    slong * pos;
    char * state;
    slong * cnt, * row, * depth, * aux;
    slong hmask;            /* hash table of size hmask + 1 (power of 2) */
    slong * hash;           /* entry index or -1 */
    slong * wexp;           /* workspace, nvars entries */
}
_nmod_mat_multi_krylov_table_struct;

typedef _nmod_mat_multi_krylov_table_struct _nmod_mat_multi_krylov_table_t[1];

void _nmod_mat_multi_krylov_table_init(_nmod_mat_multi_krylov_table_t T,
        slong nvars);
void _nmod_mat_multi_krylov_table_clear(_nmod_mat_multi_krylov_table_t T);
/* index of X^e eps_i, or -1 */
slong _nmod_mat_multi_krylov_table_find(const _nmod_mat_multi_krylov_table_t T,
        const slong * e, slong i);
/* index of X^e eps_i, inserted (fields zero, row = aux = -1) if new */
slong _nmod_mat_multi_krylov_table_insert(_nmod_mat_multi_krylov_table_t T,
        const slong * e, slong i);
/* index of the parent X^e / X_k of the entry x (e_k > 0), or -1 */
slong _nmod_mat_multi_krylov_table_parent(_nmod_mat_multi_krylov_table_t T,
        slong x, slong k);

/* binary min-heap of table entries, for the order */
typedef struct
{
    slong * h;
    slong len, alloc;
}
_nmod_mat_multi_krylov_heap_struct;

typedef _nmod_mat_multi_krylov_heap_struct _nmod_mat_multi_krylov_heap_t[1];

void _nmod_mat_multi_krylov_heap_init(_nmod_mat_multi_krylov_heap_t H);
void _nmod_mat_multi_krylov_heap_clear(_nmod_mat_multi_krylov_heap_t H);
void _nmod_mat_multi_krylov_heap_push(_nmod_mat_multi_krylov_heap_t H, slong x,
        const _nmod_mat_multi_krylov_table_t T,
        const _nmod_mat_multi_krylov_order_t O);
slong _nmod_mat_multi_krylov_heap_pop(_nmod_mat_multi_krylov_heap_t H,
        const _nmod_mat_multi_krylov_table_t T,
        const _nmod_mat_multi_krylov_order_t O);
/* whether the entry x is smaller than the entry y */
int _nmod_mat_multi_krylov_table_less(const _nmod_mat_multi_krylov_table_t T,
        const _nmod_mat_multi_krylov_order_t O, slong x, slong y);

/* sorts the minimal monomials of res, with the rows of R, by the order */
void _nmod_mat_multi_krylov_sort_lm(nmod_mat_multi_krylov_t res,
        const _nmod_mat_multi_krylov_order_t O);

/* sets the sizes of res and allocates its arrays: rank basis monomials,
   nlm minimal ones, B and R for the modulus n, R of size nlm x rank if
   relations, 0 x 0 otherwise */
void _nmod_mat_multi_krylov_fit(nmod_mat_multi_krylov_t res, ulong n,
        slong nvars, slong m, slong D, slong rank, slong nlm, int relations);

/*
    Statistics of the blocked iterative algorithm (optional output): rows
    generated, wasted (generated in a chunk while a parent was found
    dependent in the same chunk), speculative (taken in a chunk before all
    their parents were in the basis), products (calls to
    _nmod_mat_krylov_op_apply) with the sum of their sizes, chunks, rows
    of the full-rank step. Times (seconds) of row generation, elimination,
    relations and the rest, only if PML is compiled with
    NMOD_MAT_MULTI_KRYLOV_TIMINGS defined (zero otherwise).
*/
typedef struct
{
    slong rows, wasted, spec, nprod, prodrows, chunks, nlast, chunk;
    slong * gsize;          /* sizes of the products, nprod entries */
    slong gsalloc;
    double t_gen, t_elim, t_rel, t_book;
}
_nmod_mat_multi_krylov_stats_struct;

void _nmod_mat_multi_krylov_stats_init(_nmod_mat_multi_krylov_stats_struct * st);
void _nmod_mat_multi_krylov_stats_clear(_nmod_mat_multi_krylov_stats_struct * st);

/*
    Blocked iterative algorithm (see multi_krylov.c): the monomial basis,
    the minimal monomials and, if relations is nonzero, the relations R,
    from the r = O->nvars operators ops[0..r) (same D, commuting: not
    checked) and F (m x D, m = O->m), computed with chunks of at most
    _nmod_mat_krylov_chunk(chunk, m, D) rows. method: elimination in LU
    mode, the relations of the minimal monomials of a chunk being read in
    its multipliers (_NMOD_MAT_KRYLOV_KERNEL_LU), or in reduced mode with
    the transformation G (_NMOD_MAT_KRYLOV_KERNEL_TRACK); AUTO is LU
    (untuned). spec = 0 disables the speculative rows (tests). st can be
    NULL.
*/
void _nmod_mat_multi_krylov_iter(nmod_mat_multi_krylov_t res,
        const nmod_mat_t F, const _nmod_mat_krylov_op_struct * ops,
        const _nmod_mat_multi_krylov_order_t O, int relations, int method,
        slong chunk, int spec, _nmod_mat_multi_krylov_stats_struct * st);

/*
    References for the tests (same output, with relations): the row rank
    profile of the explicit multi-Krylov matrix of all the monomials of
    total degree at most D, sorted by the order (small sizes only: it has
    m binomial(D + r, r) rows); and the doubling algorithm of Neiger and
    Schost (MonomialBasis, variable by variable, by repeated squaring of
    the dense matrices of the operators, then SyzygyModuleBasis), the
    variables taken in the order X_{r-1}, ..., X_0 if rev is nonzero.
*/
void _nmod_mat_multi_krylov_naive(nmod_mat_multi_krylov_t res,
        const nmod_mat_t F, const _nmod_mat_krylov_op_struct * ops,
        const _nmod_mat_multi_krylov_order_t O);
void _nmod_mat_multi_krylov_doubling(nmod_mat_multi_krylov_t res,
        const nmod_mat_t F, const _nmod_mat_krylov_op_struct * ops,
        const _nmod_mat_multi_krylov_order_t O, int rev);

#ifdef __cplusplus
}
#endif

#endif
