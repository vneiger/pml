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
    (multi_krylov*.c), see the documentation of nmod_mat_extra.h for the
    definitions.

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
/* number of parents X^e / X_k of X^e: the number of nonzero e_k */
FLINT_FORCE_INLINE slong
_nmod_mat_multi_krylov_nparents(const slong * e, slong r)
{
    slong k, c = 0;
    for (k = 0; k < r; k++)
        c += (e[k] > 0);
    return c;
}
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

/* sorts the minimal monomials of res (with the relations), with the rows
   of R, by the order */
void _nmod_mat_multi_krylov_sort_lm(nmod_mat_multi_krylov_t res,
        const _nmod_mat_multi_krylov_order_t O);

/* sorts idx[0..n) by increasing monomial X^e eps_i, with e = exp + x * r
   and i = pos[x] for the entry x of idx (for instance the indices of
   entries of a table, with exp = T->exp and pos = T->pos) */
void _nmod_mat_multi_krylov_sort(slong * idx, slong n, const slong * exp,
        const slong * pos, const _nmod_mat_multi_krylov_order_t O);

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
    from the r = O->nvars operators ops[0..r) (same D, commuting) and F
    (m x D, m = O->m), computed with chunks of at most
    _nmod_mat_krylov_chunk(chunk, m, D) rows. method: elimination in LU
    mode, the relations of the minimal monomials of a chunk being read in
    its multipliers (_NMOD_MAT_KRYLOV_KERNEL_LU), or in reduced mode with
    the transformation G (_NMOD_MAT_KRYLOV_KERNEL_TRACK); AUTO is LU
    (untuned). spec = 0 disables the speculative rows (tests). st can be
    NULL.

    Returns 1, or 0 if the operators do not commute: a row of a chunk is
    independent while the row of one of its divisors X^e / X_k was found
    dependent in the same chunk, which is impossible for commuting
    operators; res is then unchanged. Commutation is not checked
    otherwise: for operators which do not commute, 0 is returned or res is
    set to an output which is not specified (it depends on chunk and
    spec), and in all cases the computation terminates and stays within
    its memory (see multi_krylov.c). The return value and the output
    (with R or not) do not depend on relations and method, which do not
    change the chunks, their rows and which of them are independent.
*/
int _nmod_mat_multi_krylov_iter(nmod_mat_multi_krylov_t res,
        const nmod_mat_t F, const _nmod_mat_krylov_op_struct * ops,
        const _nmod_mat_multi_krylov_order_t O, int relations, int method,
        slong chunk, int spec, _nmod_mat_multi_krylov_stats_struct * st);

/*
    The iteration as the public functions run it (default chunk size, LU
    mode, speculation), for the nvars operators ops, which it clears; then,
    if Q is not NULL (which requires the relations), the multiplication
    matrices Q of the quotient. Q is written once the operators are
    cleared: it can be the input to which ops and F refer. Returns the
    value of _nmod_mat_multi_krylov_iter: if 0 (the operators do not
    commute), res and Q are unchanged.
*/
int _nmod_mat_multi_krylov_ops(nmod_mat_multi_krylov_t res,
        nmod_mat_mulmat_struct * Q, const nmod_mat_t F,
        _nmod_mat_krylov_op_struct * ops, slong nvars, ordering_t ord,
        module_ordering_t mord, const slong * shift, int relations);

/*
    Checks of the arguments common to the public multivariate functions
    (multi_krylov.c), raising their exceptions: nvars >= 1, ord one of
    ORD_LEX, ORD_DEGLEX, ORD_DEGREVLEX, mord one of MOD_ORD_TOP,
    MOD_ORD_POT, no shift with POT, and the m * nvars entries of shift (if
    not NULL) nonnegative.
*/
void _nmod_mat_multi_krylov_check_order(slong nvars, ordering_t ord,
        module_ordering_t mord, const slong * shift, slong m);

/*
    Multiplication matrices in a monomial basis (mulmat.c, see
    nmod_mat_mulmat_t in the documentation of nmod_mat_extra.h).

    _nmod_mat_mulmat_ops_init: the r = Q->nvars operators of Q, of the
    mosaic companion kind (they reference Q->Mtop), to be cleared by
    _nmod_mat_krylov_op_clear.

    _nmod_mat_mulmat_basis_table: initializes T with the basis monomials
    of Q (row: their index).

    _nmod_mat_mulmat_set_staircase: the standard monomials of the
    monomial module generated by the n monomials (lexp + j * r, lpos[j]),
    for r = O->nvars and m = O->m positions, in increasing order for O, and
    their chains; F (m x D) is set to zero and the top rows Mtop[k] to
    0 x 0 (_nmod_mat_mulmat_set_border sets them), for the modulus mod.
    Returns 1, or 0 if the quotient does not have
    finite dimension (some position i and variable X_k without a monomial
    X_k^a eps_i, a >= 0, among the n given), or -1 if the n monomials are
    not the minimal generators of the module they generate (two are equal
    or one divides another); Q is unchanged if 0 or -1 is returned. The
    monomials are processed in increasing order, a monomial being taken
    once all its divisors X^e / X_k are standard, as in multi_krylov.c:
    it is then standard unless it is one of the n monomials. The work is
    O(r D) table operations, D being the number of standard monomials.

    _nmod_mat_mulmat_set_border: with Q set by
    _nmod_mat_mulmat_set_staircase from the same monomials, which are the
    leading monomials of the reduced Groebner basis of a module for the
    order O, and N (n x D, rows on the standard monomials of Q)
    the normal forms of these leading monomials (row j: coefficients of
    the tail of the element of leading monomial j, negated, for a monic
    element), sets the top rows Mtop (nchains[k] x D) and F, by the border
    recurrence. The monomials X_k t of the border (t a top of a chain of
    X_k) are processed in increasing order: the normal form of a leading
    monomial is its row of N, and the normal form of another monomial c of
    the border is NF(c / X_l) M_l for the variable X_l with the fewest
    chains such that c / X_l is in the border (it exists, and c / X_l <
    c), the rows of M_l which it uses being those of monomials smaller
    than c (one product by an operator, cost O(nchains[l] D)). The result
    is the matrix of the multiplication if the n vectors (leading monomial
    j minus the tail given by row j of N) are a Groebner basis; if they are
    not, the matrices do not commute (see the section on multiplication
    matrices in the documentation of nmod_mat_extra.h).
*/
void _nmod_mat_mulmat_ops_init(_nmod_mat_krylov_op_struct * ops,
        const nmod_mat_mulmat_t Q);

void _nmod_mat_mulmat_basis_table(_nmod_mat_multi_krylov_table_t T,
        const nmod_mat_mulmat_t Q);

int _nmod_mat_mulmat_set_staircase(nmod_mat_mulmat_t Q,
        const slong * lexp, const slong * lpos, slong n,
        const _nmod_mat_multi_krylov_order_t O, nmod_t mod);

void _nmod_mat_mulmat_set_border(nmod_mat_mulmat_t Q,
        const slong * lexp, const slong * lpos, slong n, const nmod_mat_t N,
        const _nmod_mat_multi_krylov_order_t O);

/*
    Multiplication matrices with top rows on demand (mulmat.c): the
    border recurrence of _nmod_mat_mulmat_set_border, run only for the
    top rows which the products need.

    _nmod_mat_mulmat_lazy_init: from Q set by
    _nmod_mat_mulmat_set_staircase and lexp, lpos, n, N as for
    _nmod_mat_mulmat_set_border (the tails of the n elements, read in N,
    must be smaller than their leading monomials, as for elements given as
    polynomials), sets F in Q (as _nmod_mat_mulmat_set_border; Mtop is not
    used) and L, whose r = Q->nvars operators L->ops[0..r) are of the lazy
    mosaic companion kind (krylov_impl.h) with the chains of Q: their top
    rows are formed when a product needs them. N is referenced (the
    normal forms of the leading monomials are its rows) and must not be
    modified or cleared before L; Q is not referenced. Cost: the table
    operations of the border, O(r D) of them; no top row is formed.

    The operators can be given to _nmod_mat_multi_krylov_iter instead of
    those of the eager matrices (_nmod_mat_mulmat_ops_init after
    _nmod_mat_mulmat_set_border): the top rows formed are those of the
    eager matrices (same recurrence, see mulmat.c, for any N, not only
    for a Groebner basis) and the products have the same values, so that
    the value returned and the result are the same (also if the matrices
    do not commute).

    A product of rows by M_k forms the top rows of M_k at the tops where
    some row is nonzero, recursively the normal forms they depend on; when
    they are half of the tops of X_k or more, all the top rows of X_k are
    formed, in a t x D matrix (L->R[k], then ops[k].R). Memory: N, the
    matrices of the variables filled, and the other rows formed (D words
    each); the eager matrices have sum_k nchains[k] D words.

    _nmod_mat_mulmat_lazy_fill: forms all the top rows (then ops[k].R is
    the matrix Mtop[k] of _nmod_mat_mulmat_set_border, as a window).
    Counters: nread normal forms read in N, nrec formed by the recurrence,
    nfull variables filled; t_build: CPU time of the forming (seconds, only
    with NMOD_MAT_MULTI_KRYLOV_TIMINGS, see the statistics of
    _nmod_mat_multi_krylov_iter).
*/
typedef struct
{
    slong nvars, D;
    nmod_t mod;
    _nmod_mat_krylov_op_struct * ops;   /* the nvars operators */
    const nmod_mat_struct * N;          /* normal forms of the leading
                                           monomials (referenced) */
    slong ntg;                          /* number of targets (k, b), b a
                                           chain of X_k: g = toff[k] + b */
    slong nbd;                          /* number of monomials of the
                                           border at the tops */
    slong * toff;                       /* nvars + 1 entries */
    slong * tvar, * tnext, * bidx;      /* per target: variable, next
                                           target of the same monomial,
                                           index of the monomial */
    slong * thead;                      /* per monomial: first target */
    slong * blm;                        /* per monomial: row of N, or -1 */
    slong * bvar, * bpar;               /* per monomial c (not a leading
                                           monomial): c = X_l c', l = bvar,
                                           c' of index bpar */
    slong * cur;                        /* per monomial: scan position of
                                           the recurrence, -1 before */
    nn_srcptr * nf;                     /* per monomial: normal form once
                                           formed, NULL before */
    nn_srcptr * trow;                   /* per target: top row once formed,
                                           NULL before (ops[k].trow =
                                           trow + toff[k]) */
    int * vstate;                       /* per variable: partial, being
                                           filled, full (mulmat.c) */
    nmod_mat_struct * R, * Rraw;        /* per variable: the top rows once
                                           filled, from
                                           _nmod_mat_krylov_work_init */
    nmod_mat_struct * pool;             /* blocks of rows formed (pairs
                                           W, raw) */
    slong npool, poolalloc, pooluse;
    slong * stack;                      /* stack of the recurrence */
    slong sp, salloc;
    char * mark;                        /* workspace of prepare */
    slong * list;
    slong nread, nrec, nfull;           /* counters */
    double t_build;
}
_nmod_mat_mulmat_lazy_struct;

typedef _nmod_mat_mulmat_lazy_struct _nmod_mat_mulmat_lazy_t[1];

void _nmod_mat_mulmat_lazy_init(_nmod_mat_mulmat_lazy_t L, nmod_mat_mulmat_t Q,
        const slong * lexp, const slong * lpos, slong n, const nmod_mat_t N);
void _nmod_mat_mulmat_lazy_clear(_nmod_mat_mulmat_lazy_t L);
void _nmod_mat_mulmat_lazy_fill(_nmod_mat_mulmat_lazy_t L);

/*
    Local operators (krylov_impl.h) of the r = nvars variables, in
    ops[0..r) (to be cleared by the caller), for nblocks blocks: block b
    has the point alpha_b, column b of pts (nvars x nblocks; NULL: all
    zero), and the staircase S_b of its sizes[b] exponent vectors (sizes
    == NULL: all one), given in exps (D x nvars, row-major, the blocks one
    after the other; exps == NULL: all zero, only with blocks of size
    one), the position j of the block being the functional "coefficient
    of (X - alpha_b)^s" for the exponent s of row j; operator k sends s to
    s + e_k when it is in S_b. Throws if a size is not positive, if an
    exponent is negative, or if a staircase has a repeated exponent or is
    not closed under division. Returns D, the sum of the sizes.
*/
slong _nmod_mat_multi_krylov_ops_init_local(_nmod_mat_krylov_op_struct * ops,
        slong nvars, const nmod_mat_struct * pts, const slong * exps,
        const slong * sizes, slong nblocks, nmod_t mod);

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
