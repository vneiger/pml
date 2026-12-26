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

/** \brief Extra functions for vectors over Z/nZ
 *
 * Some functions to deal with vectors over `nmod`.
 *
 * They are not used in the main algorithms of PML (polynomial matrices), which
 * use FLINT's functions for dot products and vector-matrix products
 * (`_nmod_vec_dot`, `nmod_mat_nmod_vec_mul`, etc). The comparisons given below
 * are from December 2026, with FLINT 3.7.0-dev, on one x86-64 machine with
 * AVX-512.
 */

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

/*--------------------------------------------------------------*/
/* vector of n consecutive primes of exactly s bits             */
/*                                                              */
/* Only used by fmpz_mat_mul_multimod. FLINT: no equivalent, a  */
/* loop on n_nextprime.                                         */
/*--------------------------------------------------------------*/
void nmod_vec_primes(nn_ptr v, slong n, flint_bitcnt_t s);

/**********************************************************************
*                            DOT PRODUCT                             *
**********************************************************************/

/* ------------------------------------------------------------ */
/* v1 and v2 have length at least len, len < 2^FLINT_BITS      */
/* all entries of v1 have <= max_bits1 bits <= FLINT_BITS       */
/* all entries of v2 have <= max_bits2 bits <= FLINT_BITS       */
/* computes sum(v1[i]*v2[i], 0 <= i < len)                      */
/* stores the result in 3 limbs of res                          */
/*                                                              */
/* Only used by fmpz_CRT_naive_combine. FLINT: no public        */
/* equivalent.                                                  */
/* ------------------------------------------------------------ */
void nmod_vec_integer_dot_product(nn_ptr res,
                                  nn_srcptr v1, nn_srcptr v2,
                                  ulong len, ulong max_bits1, ulong max_bits2);

/*  ------------------------------------------------------------ */
/** v1 and v2 have length at least len, len < 2^FLINT_BITS       */
/** all entries of v1 have <= max_bits1 bits <= FLINT_BITS       */
/** all entries of v2 have <= max_bits2 bits <= FLINT_BITS       */
/** computes sum(v1[i]*v2[i], 0 <= i < len) modulo mod.n         */
/** does not assume input is reduced modulo mod.n                */
/**                                                              */
/** Only used by fmpz_multimod_naive_reduce. FLINT: when the     */
/** entries are reduced modulo mod.n, use _nmod_vec_dot, which   */
/** is 1 to 4.8 times faster; otherwise, no equivalent.          */
/*  ------------------------------------------------------------ */
ulong nmod_vec_dot_product_unbalanced(nn_srcptr v1, nn_srcptr v2,
                                      ulong len, ulong max_bits1, ulong max_bits2,
                                      nmod_t mod);


/*------------------------------------------------------------*/
/* identical to flint's _nmod_vec_dot2_split,                 */
/* but handles 2 vectors at a time:                           */
/*  res[0] = dot(vec10, vec2), res[1] = dot(vec11, vec2)      */
/* FIXME constraints on input?                                */
/*                                                            */
/* Not used in PML. FLINT: two calls to _nmod_vec_dot, which  */
/* for 30 bits take the same time at length 16, and 1.2 to    */
/* 1.4 times longer above.                                    */
/*------------------------------------------------------------*/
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
