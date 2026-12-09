/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_MPOLY_EXTRA_IMPL_H
#define NMOD_MPOLY_EXTRA_IMPL_H

#include <flint/nmod_mat.h>
#include <flint/nmod_mpoly.h>

#include "nmod_mat_extra/multi_krylov_impl.h"
#include "nmod_mpoly_extra.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
    Internal functions of nmod_mpoly_extra.

    _nmod_mat_mulmat_staircase_mpoly (mulmat_set_mpoly_groebner.c): the
    first steps of nmod_mat_mulmat_set_mpoly_module_groebner, which is
    this function followed by _nmod_mat_mulmat_set_border(Q, lexp, lpos,
    len, N, O) if it returns 1. For the len elements G (len * m
    polynomials of ctx) and the order O (base order of ctx, r = O->nvars =
    ctx->minfo->nvars variables, m = O->m positions): the leading
    monomials (lexp + j r, lpos[j]) of the elements (room for len r and
    len entries), the staircase and the chains in Q
    (_nmod_mat_mulmat_set_staircase: Mtop 0 x 0, F zero), and N (initialized
    by the caller, set to len x D) the normal forms of the leading
    monomials (row j: the tail of element j divided by its leading
    coefficient, negated). Returns 1, 0 or -1 as
    nmod_mat_mulmat_set_mpoly_module_groebner, with the same checks
    (exactly; the order and m >= 1 are checked by the caller); the
    outputs are undefined if 0 or -1 is returned. Throws if a leading
    exponent does not fit in an slong.
*/
int _nmod_mat_mulmat_staircase_mpoly(nmod_mat_mulmat_t Q, slong * lexp,
        slong * lpos, nmod_mat_t N, const nmod_mpoly_struct * G, slong len,
        const _nmod_mat_multi_krylov_order_t O, const nmod_mpoly_ctx_t ctx);

/*
    _nmod_mat_multi_krylov_get_mpoly_vec (multi_krylov_get_mpoly.c): the
    output of the functions of nmod_mpoly_extra.h which return a Groebner
    basis in a new array: sets *len = res->nlm and *G to a new array of
    res->nlm * res->m polynomials initialized for ctx, set by
    nmod_mat_multi_krylov_get_mpoly (whose conditions on res and ctx are
    checked by the caller, so that it raises no exception).
*/
void _nmod_mat_multi_krylov_get_mpoly_vec(nmod_mpoly_struct ** G, slong * len,
        const nmod_mat_multi_krylov_t res, const nmod_mpoly_ctx_t ctx);

#ifdef __cplusplus
}
#endif

#endif
