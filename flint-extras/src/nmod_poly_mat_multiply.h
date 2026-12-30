/*
    Copyright (C) 2025 Vincent Neiger, Éric Schost

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_MULTIPLY_H
#define NMOD_POLY_MAT_MULTIPLY_H

#include <flint/nmod_types.h>
#include <flint/nmod_poly.h>

#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

/* for Vandermonde1, we need 0, ..., len-1 to be distinct points in Z/modn Z */
#define NMOD_POLY_CAN_USE_VANDERMONDE1(modn, len) ((modn) >= (ulong)(len))
/* for Vandermonde2, which uses the points +-1, ..., +-P with P = ceil(len/2),
   we need 1**2, 2**2, ..., P**2 to be distinct points in Z/modn Z, and 2 to
   be invertible; for modn prime, this is modn odd and modn > len */
#define NMOD_POLY_CAN_USE_VANDERMONDE2(modn, len) \
    (((modn) & UWORD(1)) && (modn) > (ulong)(len))
/* for Waksman, we need 2 to be invertible in Z/modn Z, i.e. modn odd */
#define NMOD_POLY_MAT_CAN_USE_WAKSMAN(modn) (((modn) & UWORD(1)) != 0)

/*------------------------------------------------------------*/
/* Products                                                   */
/*------------------------------------------------------------*/
void nmod_poly_mat_mul_vandermonde1(nmod_poly_mat_t C, const nmod_poly_mat_t A, const nmod_poly_mat_t B);
void nmod_poly_mat_mul_vandermonde2(nmod_poly_mat_t C, const nmod_poly_mat_t A, const nmod_poly_mat_t B);

void nmod_poly_mat_mul_waksman(nmod_poly_mat_t C, const nmod_poly_mat_t A,  const nmod_poly_mat_t B);

void nmod_poly_mat_mul_geometric(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, const nmod_poly_mat_t pmat2);
void _nmod_poly_mat_mul_geometric_precomp(nmod_poly_mat_t res,
                                          const nmod_poly_mat_t pmat1, slong len1,
                                          const nmod_poly_mat_t pmat2, slong len2,
                                          nmod_geometric_progression_t G);

void nmod_poly_mat_mul_sd_fft_direct(nmod_poly_mat_t C, const nmod_poly_mat_t A, const nmod_poly_mat_t B);

void nmod_poly_mat_mul_sd_fft_matmul(nmod_poly_mat_t C, const nmod_poly_mat_t A, const nmod_poly_mat_t B);

/* TODO thresholds to be tuned
 * TODO add function to multiply with constant
 * TODO naming "multiply" because FLINT already has "mul" */
void nmod_poly_mat_multiply(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, const nmod_poly_mat_t pmat2);

/*------------------------------------------------------------*/
/* Middle products                                            */
/*------------------------------------------------------------*/

/* TODO computation flow currently not ideal: reductions (e.g., if pmat1 has
 *   length << nlo) are done in the general interface, and so will not be done
 *   in case one wants to directly call the geometric variant
 * TODO for evaluation-interpolation (currently, geometric), would be good to
 *   have separate functions for matrix evaluation and matrix interpolation,
 *   and just call them? (but then we also need it for "matrix evaluation of
 *   reverse"...)
 * TODO faster matrix eval/interp by better handling the memory aspects
 * TODO improve the case of constant pmat1 or pmat2, currently no specific
 *   function */

void nmod_poly_mat_mulmid(nmod_poly_mat_t res,
                          const nmod_poly_mat_t pmat1, const nmod_poly_mat_t pmat2,
                          slong nlo, slong nhi);

void _nmod_poly_mat_mulmid(nmod_poly_mat_t res,
                           const nmod_poly_mat_t pmat1, slong len1,
                           const nmod_poly_mat_t pmat2, slong len2,
                           slong nlo, slong nhi);

/*------------------------------------------------------------*/
/* Middle products by a fixed right operand                   */
/*------------------------------------------------------------*/
typedef struct
{
    const nmod_poly_mat_struct * pmat2;
    slong len1;     /* bound on the lengths of the entries of pmat1 (truncated at nhi) */
    slong nlo;
    slong nhi;
    slong shift;    /* coefficients of pmat2 dropped below shift */
    slong len2;     /* length of pmat2, without the coefficients dropped */
    int kind;       /* kind of modulus, for the automatic choice */
    int automatic;  /* automatic choice (method -1 at initialization) */
    void * fft;     /* stored transforms, or NULL */
} nmod_poly_mat_mulmid_precomp_right_struct;

typedef nmod_poly_mat_mulmid_precomp_right_struct nmod_poly_mat_mulmid_precomp_right_t[1];

void nmod_poly_mat_mulmid_precomp_right_init(nmod_poly_mat_mulmid_precomp_right_t pre,
                                             const nmod_poly_mat_t pmat2,
                                             slong len1, slong nlo, slong nhi);

void _nmod_poly_mat_mulmid_precomp_right_init(nmod_poly_mat_mulmid_precomp_right_t pre,
                                              const nmod_poly_mat_t pmat2,
                                              slong len1, slong nlo, slong nhi,
                                              int method);

void nmod_poly_mat_mulmid_precomp_right(nmod_poly_mat_t res,
                                        const nmod_poly_mat_t pmat1,
                                        const nmod_poly_mat_mulmid_precomp_right_t pre,
                                        slong nhi);

static inline int
nmod_poly_mat_mulmid_precomp_right_is_fft(const nmod_poly_mat_mulmid_precomp_right_t pre)
{
    return pre->fft != NULL;
}

void nmod_poly_mat_mulmid_precomp_right_clear(nmod_poly_mat_mulmid_precomp_right_t pre);

/*------------------------------------------------------------*/
/* Middle products: specific algorithms                       */
/*------------------------------------------------------------*/
void _nmod_poly_mat_mulmid_naive(nmod_poly_mat_t res,
                                 const nmod_poly_mat_t pmat1, slong len1,
                                 const nmod_poly_mat_t pmat2, slong len2,
                                 slong nlo, slong nhi);

/* TODO see implem file for a few TODOs for this */
void _nmod_poly_mat_mulmid_coeffs(nmod_poly_mat_t res,
                                  const nmod_poly_mat_t pmat1, slong len1,
                                  const nmod_poly_mat_t pmat2, slong len2,
                                  slong nlo, slong nhi);

void _nmod_poly_mat_mulmid_sd_fft_direct(nmod_poly_mat_t res,
                                         const nmod_poly_mat_t pmat1, slong len1,
                                         const nmod_poly_mat_t pmat2, slong len2,
                                         slong nlo, slong nhi);

void _nmod_poly_mat_mulmid_sd_fft_matmul(nmod_poly_mat_t res,
                                         const nmod_poly_mat_t pmat1, slong len1,
                                         const nmod_poly_mat_t pmat2, slong len2,
                                         slong nlo, slong nhi);

/*------------------------------------------------------------*/
/* Wrapped products                                           */
/*------------------------------------------------------------*/

#if PML_HAVE_MACHINE_VECTORS
void _nmod_poly_mat_mul_wrap_sd_fft_direct(nmod_poly_mat_t res,
                                           const nmod_poly_mat_t pmat1, slong len1,
                                           const nmod_poly_mat_t pmat2, slong len2,
                                           slong N);
#endif

void _nmod_poly_mat_sub_mul_wrap(nmod_poly_mat_t R,
                                 const nmod_poly_mat_t A,
                                 const nmod_poly_mat_t Q,
                                 const nmod_poly_mat_t B,
                                 slong N, int method);

typedef struct
{
    const nmod_poly_mat_struct * B;
    slong lenQ;
    slong N;
    int method;     /* the method of _nmod_poly_mat_sub_mul_wrap */
    slong L;        /* the wrapped length, 0 for the low product */
    void * wrap;    /* stored transforms at length L, or NULL */
    nmod_poly_mat_mulmid_precomp_right_t low;   /* if L == 0 */
} _nmod_poly_mat_sub_mul_wrap_precomp_struct;

typedef _nmod_poly_mat_sub_mul_wrap_precomp_struct _nmod_poly_mat_sub_mul_wrap_precomp_t[1];

void _nmod_poly_mat_sub_mul_wrap_precomp_init(_nmod_poly_mat_sub_mul_wrap_precomp_t pre,
                                              const nmod_poly_mat_t B,
                                              slong lenQ, slong N, int method);

void _nmod_poly_mat_sub_mul_wrap_precomp(nmod_poly_mat_t R,
                                         const nmod_poly_mat_t A,
                                         const nmod_poly_mat_t Q,
                                         const _nmod_poly_mat_sub_mul_wrap_precomp_t pre);

void _nmod_poly_mat_sub_mul_wrap_precomp_clear(_nmod_poly_mat_sub_mul_wrap_precomp_t pre);

/*------------------------------------------------------------*/
/* Middle products: evaluation and interpolation              */
/*------------------------------------------------------------*/
void _nmod_poly_mat_mulmid_geometric(nmod_poly_mat_t res,
                                     const nmod_poly_mat_t pmat1, slong len1,
                                     const nmod_poly_mat_t pmat2, slong len2,
                                     slong nlo, slong nhi);

void _nmod_poly_mat_mulmid_geometric_precomp(nmod_poly_mat_t res,
                                             const nmod_poly_mat_t pmat1, slong len1,
                                             const nmod_poly_mat_t pmat2, slong len2,
                                             slong nlo, slong nhi, nmod_geometric_progression_t G);

void _nmod_poly_mat_mulmid_vandermonde1(nmod_poly_mat_t res,
                                        const nmod_poly_mat_t pmat1, slong len1,
                                        const nmod_poly_mat_t pmat2, slong len2,
                                        slong nlo, slong nhi);

void _nmod_poly_mat_mulmid_vandermonde2(nmod_poly_mat_t res,
                                        const nmod_poly_mat_t pmat1, slong len1,
                                        const nmod_poly_mat_t pmat2, slong len2,
                                        slong nlo, slong nhi);

#ifdef __cplusplus
}
#endif

#endif
