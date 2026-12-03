/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_ARITH_H
#define NMOD_POLY_MAT_ARITH_H

/** \brief Basic arithmetic for univariate polynomial matrices over `nmod`
 *
 * \file nmod_poly_mat_arith.h
 * \version 0.1
 * \date 2023-10-12
 *
 * This file contains the declarations of functions for performing basic
 * arithmetic with univariate polynomial matrices. This involves addition,
 * subtraction, negation, multiplication by a constant or by a single
 * polynomial, etc.
 *
 */

#include <flint/nmod_types.h>

#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

// TODO missing in FLINT:
// - add/sub nmod_mat with nmod_poly_mat 
// - add/sub x**k * nmod_mat to nmod_poly_mat (for polynomial matrices, see
//   nmod_poly_mat_add_shift_left and nmod_poly_mat_sub_shift_left in
//   nmod_poly_mat_utils.h)

/*------------------------------------------------------------*/
/* multiplication by a constant matrix                        */
/*------------------------------------------------------------*/
/** @name Multiplication by a constant matrix
 *
 *  The following functions implement the multiplication of a polynomial matrix
 *  by a constant matrix. The dimensions are not checked to be compatible.
 *
 *  Both use one of two methods, chosen from the dimensions, the mean length
 *  of the entries and the modulus:
 *  - linearize the polynomial matrix (see @ref Linearization) with orders its
 *    column degree plus one (constant matrix on the left) or its row degree
 *    plus one (constant matrix on the right), so that the product is one
 *    constant matrix product: `k x m` by `m x D` on the left, `D x n` by
 *    `n x k` on the right, where `D` is the sum of these orders;
 *  - compute the product entry by entry with scalar times polynomial
 *    operations, which is faster for very small products, and for long
 *    entries when `k` and the inner dimension are small (more often for
 *    moduli above 2^52).
 */
//@{

/** Computes `c = a*b` for a polynomial matrix `a` and a constant matrix `b`;
 * `c` may be `a`. */
void nmod_poly_mat_mul_right_nmod_mat(nmod_poly_mat_t c,
                                      const nmod_poly_mat_t a,
                                      const nmod_mat_t b);

/** Computes `c = a*b` for a constant matrix `a` and a polynomial matrix `b`;
 * `c` may be `b`. */
void nmod_poly_mat_mul_left_nmod_mat(nmod_poly_mat_t c,
                                     const nmod_mat_t a,
                                     const nmod_poly_mat_t b);

//@} // doxygen group: Multiplication by a constant matrix

#ifdef __cplusplus
}
#endif

#endif // NMOD_POLY_MAT_ARITH_H

/* -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*- */
// vim:sts=4:sw=4:ts=4:et:sr:cino=>s,f0,{0,g0,(0,\:0,t0,+0,=s
