/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef MODULE_ORDERING_H
#define MODULE_ORDERING_H

/** \brief Module orderings on `K[X_0, ..., X_{r-1}]^m`
 *
 * \file module_ordering.h
 *
 * The monomials of the free module `K[X]^m`, `X = (X_0, ..., X_{r-1})`, are
 * the `X^e eps_i`, with `e` in `N^r` and `eps_i` the `i`-th unit vector,
 * `0 <= i < m`. A module ordering on them is built from a monomial order `<`
 * on `K[X]`, given by FLINT's `ordering_t` (`ORD_LEX`, `ORD_DEGLEX`,
 * `ORD_DEGREVLEX`; `X_0` is the most significant variable), and one of the
 * two kinds below.
 *
 * - Term over position (`MOD_ORD_TOP`), with shifts `s_0, ..., s_{m-1}` in
 *   `N^r` (all zero if none are given): `X^a eps_i < X^b eps_j` iff
 *   `X^{a + s_i} < X^{b + s_j}`, or these are equal and `i < j`.
 *   If `s_i` is the exponent of the leading monomial `LM(g_i)` of `g_i`, for
 *   nonzero `g_0, ..., g_{m-1}` in `K[X]`, this is the Schreyer order induced
 *   by the `g_i`: `X^a eps_i < X^b eps_j` iff `X^a LM(g_i) < X^b LM(g_j)`,
 *   or these are equal and `i < j`.
 *
 * - Position over term (`MOD_ORD_POT`), without shifts: `X^a eps_i < X^b
 *   eps_j` iff `i < j`, or `i = j` and `X^a < X^b`.
 *
 * On ties the larger position is the larger monomial, as for the ROW_LOWER
 * pivots of univariate polynomial matrices (see nmod_poly_mat_forms.h). For
 * `r = 1`, TOP with shift `s` is the order behind `s`-Popov forms, and POT
 * the one behind the lower triangular Hermite form.
 */

#ifdef __cplusplus
extern "C" {
#endif

/** Kind of module ordering (see module_ordering.h for the definitions). */
typedef enum
{
    MOD_ORD_TOP,    /**< term over position, possibly with shifts (Schreyer order) */
    MOD_ORD_POT     /**< position over term */
}
module_ordering_t;

#ifdef __cplusplus
}
#endif

#endif /* MODULE_ORDERING_H */
