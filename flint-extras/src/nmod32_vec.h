/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef __NMOD32_VEC__H
#define __NMOD32_VEC__H

/* Programs which include this header must be compiled with the instruction set
 * flags that PML was built with, see machine_vectors.h. Assumes FLINT_BITS == 64
 * and that unsigned int is 32 bits. */

#include <flint/flint.h>

#include "pml.h"
#include "machine_vectors.h"

/* the functions below accumulate 8 terms, and assume:
 *  -> modulus <= DOT2_ACC8_MAX_MODULUS  (about 2**30.5)
 *  -> len <= DOT2_ACC8_MAX_LEN          (about 2**28.5) */
#define DOT2_ACC8_MAX_MODULUS UWORD(1515531528)
#define DOT2_ACC8_MAX_LEN UWORD(380368697)

#ifdef __cplusplus
extern "C" {
#endif

typedef unsigned int uint; // assumes this is 32 bits on this machine
typedef uint * n32_ptr;
typedef const uint * n32_srcptr;

FLINT_INLINE
n32_ptr _nmod32_vec_init(slong len)
{
    return (n32_ptr) flint_malloc(len * sizeof(uint));
}

FLINT_INLINE
void _nmod32_vec_clear(n32_ptr vec)
{
   flint_free(vec);
}

void _nmod32_vec_rand(n32_ptr vec, flint_rand_t state, slong len, nmod_t mod);

/*------------------------------------------------------------*/
/* Dot product                                                */
/*------------------------------------------------------------*/

uint _nmod32_vec_dot_split(n32_srcptr vec1, n32_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp);

#if PML_HAVE_AVX2
uint _nmod32_vec_dot_split_avx2(n32_srcptr vec1, n32_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp);

/* FIXME slower -> can be removed */
uint _nmod32_vec_dot_msolve_avx2(n32_srcptr vec1, n32_srcptr vec2, slong len, uint PRIME);
#endif  /* PML_HAVE_AVX2 */

#if PML_HAVE_AVX512
uint _nmod32_vec_dot_split_avx512(n32_srcptr vec1, n32_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp);

/* TODO unfinished, requires len multiple of 16 or 32 */

/* the following was written with avx_ifma flag in mind, but
 * can probably be discarded */
uint _nmod32_vec_dot_ifma_avx2(n32_srcptr vec1, n32_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp);
uint _nmod32_vec_dot_ifma_avx512(n32_srcptr vec1, n32_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp);
#endif  /* PML_HAVE_AVX512 */

/*------------------------------------------------------------*/
/* 2-dot and 3-dot product                                    */
/*------------------------------------------------------------*/

void _nmod32_vec_dot2_split(uint * res0, uint * res1,
                            n32_srcptr vec1, n32_srcptr vec2_0, n32_srcptr vec2_1,
                            slong len, nmod_t mod, ulong pow2_precomp);

#if PML_HAVE_AVX2
void _nmod32_vec_dot2_split_avx2(uint * res0, uint * res1,
                                 n32_srcptr vec1, n32_srcptr vec2_0, n32_srcptr vec2_1,
                                 slong len, nmod_t mod, ulong pow2_precomp);

void _nmod32_vec_dot3_split_avx2(uint * res, n32_srcptr vec1,
                                 n32_srcptr vec2_0, n32_srcptr vec2_1, n32_srcptr vec2_2,
                                 slong len, nmod_t mod, ulong pow2_precomp);
#endif  /* PML_HAVE_AVX2 */

#if PML_HAVE_AVX512
void _nmod32_vec_dot2_split_avx512(uint * res0, uint * res1,
                                   n32_srcptr vec1, n32_srcptr vec2_0, n32_srcptr vec2_1,
                                   slong len, nmod_t mod, ulong pow2_precomp);

void _nmod32_vec_dot3_split_avx512(uint * res,
                                   n32_srcptr vec1, n32_srcptr vec2_0, n32_srcptr vec2_1, n32_srcptr vec2_2,
                                   slong len, nmod_t mod, ulong pow2_precomp);
#endif  /* PML_HAVE_AVX512 */

/*------------------------------------------------------------*/
/* Multi dot product                                          */
/*------------------------------------------------------------*/

void _nmod32_vec_mdot_split(n32_ptr mv, n32_srcptr mat, n32_srcptr vec,
                            slong nrows, slong len, slong stride, nmod_t mod);

void _nmod32_vec_mdot2_split(n32_ptr mv, n32_srcptr mat, n32_srcptr vec,
                             slong nrows, slong len, slong stride, nmod_t mod);

#if PML_HAVE_AVX2
void _nmod32_vec_mdot_split_avx2(n32_ptr mv, n32_srcptr mat, n32_srcptr vec,
                                 slong nrows, slong len, slong stride, nmod_t mod);

void _nmod32_vec_mdot2_split_avx2(n32_ptr mv, n32_srcptr mat, n32_srcptr vec,
                                  slong nrows, slong len, slong stride, nmod_t mod);
void _nmod32_vec_mdot3_split_avx2(n32_ptr mv, n32_srcptr mat, n32_srcptr vec,
                                  slong nrows, slong len, slong stride, nmod_t mod);

void _nmod32_vec_mdot_msolve_via_dot_avx2(n32_ptr mv, n32_srcptr mat, n32_srcptr vec,
                                          slong nrows, slong len, slong stride, nmod_t mod);
void _nmod32_vec_mdot_msolve_native_avx2(n32_ptr mv, n32_srcptr mat, n32_srcptr vec,
                                         slong nrows, slong len, slong stride, nmod_t mod);
#endif  /* PML_HAVE_AVX2 */

#if PML_HAVE_AVX512
void _nmod32_vec_mdot_split_avx512(n32_ptr mv, n32_srcptr mat, n32_srcptr vec,
                                   slong nrows, slong len, slong stride, nmod_t mod);
void _nmod32_vec_mdot2_split_avx512(n32_ptr mv, n32_srcptr mat, n32_srcptr vec,
                                    slong nrows, slong len, slong stride, nmod_t mod);
void _nmod32_vec_mdot3_split_avx512(n32_ptr mv, n32_srcptr mat, n32_srcptr vec,
                                    slong nrows, slong len, slong stride, nmod_t mod);
#endif  /* PML_HAVE_AVX512 */

#ifdef __cplusplus
}
#endif

#endif // ifndef  __NMOD32_VEC__H
