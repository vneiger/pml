/*
    Copyright (C) 2025 Vincent Neiger, Éric Schost

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef __NMOD_VEC_EXTRA__H
#define __NMOD_VEC_EXTRA__H

#include <flint/flint.h>
#include <flint/nmod_types.h>
#include <flint/nmod.h> // for NMOD_RED

#if FLINT_HAVE_FFT_SMALL
#  include <flint/machine_vectors.h>
#endif

#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

void nmod_vec_primes(nn_ptr v, slong n, flint_bitcnt_t s);

/*------------------------------------------------------------*/
/* Dot product                                                */
/*------------------------------------------------------------*/

void nmod_vec_integer_dot_product(nn_ptr res,
                                  nn_srcptr v1, nn_srcptr v2,
                                  ulong len, ulong max_bits1, ulong max_bits2);

ulong nmod_vec_dot_product_unbalanced(nn_srcptr v1, nn_srcptr v2,
                                      ulong len, ulong max_bits1, ulong max_bits2,
                                      nmod_t mod);

/* FIXME constraints on input? */
#if FLINT_BITS == 64
void _nmod_vec_2dot2_split(nn_ptr res, nn_srcptr vec10, nn_srcptr vec11, nn_srcptr vec2,
                           slong len, nmod_t mod, ulong pow2_precomp);
#endif  /* FLINT_BITS == 64 */

// NOTES on other attempts for dot products
// attempt: vectorized dot product in <= 32 bits with madd_epi16 (AVX2)
//    issue: due to madd we split at 15bits instead of 16, and are limited at 30 bits max
//    and for 30 bits or less this does not bring much compared to the avx2 _nmod_vec_dot2_split already in FLINT
// attempt: (not tried) vectorization with dp VNNI (less widely available), should bring the same issue of limiting to 30 bits

#ifdef __cplusplus
}
#endif

#endif // ifndef  __NMOD_VEC_EXTRA__H

/* -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*- */
// vim:sts=4:sw=4:ts=4:et:sr:cino=>s,f0,{0,g0,(0,\:0,t0,+0,=s
