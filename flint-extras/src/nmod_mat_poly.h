/*
    Copyright (C) 2025 Vincent Neiger, Kevin Tran

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* TODO benchmark performance
 * TODO more tests for memory leaks
 * TODO transpose, swap/permute rows/cols
 * TODO set, init_set, swap
 * TODO init2_mod for init from mod with given alloc
 * TODO set_trunc, set_shift, attach_trunc, attach_shift
 * TODO windows? */

#ifdef NMOD_MAT_POLY_INLINES_C
#define NMOD_MAT_POLY_INLINE
#else
#define NMOD_MAT_POLY_INLINE static inline
#endif

#ifndef NMOD_MAT_POLY_H
#define NMOD_MAT_POLY_H

#include <string.h>  // for memset

#include <flint/perm.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>

#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/* Struct, typedefs                                           */
/*------------------------------------------------------------*/

typedef struct
{
    nn_ptr * coeffs;          /* array of coefficient entry arrays */
    slong alloc;              /* allocated length */
    slong length;             /* actual length */
    slong r;                  /* number of rows */
    slong c;                  /* number of columns */
    slong stride;             /* row stride */
    nmod_t mod;               /* modulus */
} nmod_mat_poly_struct;

typedef nmod_mat_poly_struct nmod_mat_poly_t[1];

/* alignment, in bytes, of the entry array of each coefficient */
#define NMOD_MAT_POLY_ALIGN 64

NMOD_MAT_POLY_INLINE nn_ptr
_nmod_mat_poly_coeff_alloc(slong r, slong stride)
{
    if (r <= 0 || stride <= 0)
        return NULL;

    const size_t size = ((size_t) r * (size_t) stride * sizeof(ulong)
                             + (NMOD_MAT_POLY_ALIGN - 1))
                        & ~(size_t) (NMOD_MAT_POLY_ALIGN - 1);

    nn_ptr entries = (nn_ptr) flint_aligned_alloc(NMOD_MAT_POLY_ALIGN, size);
    memset(entries, 0, size);
    return entries;
}

NMOD_MAT_POLY_INLINE void
_nmod_mat_poly_coeff_free(nn_ptr entries)
{
    if (entries)
        flint_aligned_free(entries);
}

NMOD_MAT_POLY_INLINE void
nmod_mat_poly_coeff_attach(nmod_mat_t cmat, const nmod_mat_poly_t matp, slong k)
{
    cmat->entries = matp->coeffs[k];
    cmat->r = matp->r;
    cmat->c = matp->c;
    cmat->stride = matp->stride;
    cmat->mod = matp->mod;
}

#define nmod_mat_poly_coeff_ptr(matp, k) \
    ((k) < (matp)->length ? (matp)->coeffs[(k)] : NULL)

/*------------------------------------------------------------*/
/* Memory management for matrix polynomials                   */
/*------------------------------------------------------------*/

void nmod_mat_poly_init(nmod_mat_poly_t matp,
                        slong r, slong c,
                        ulong n);

void nmod_mat_poly_init_preinv(nmod_mat_poly_t matp,
                               slong r, slong c,
                               ulong n, ulong ninv);

void nmod_mat_poly_init2(nmod_mat_poly_t matp,
                         slong r, slong c,
                         ulong n,
                         slong alloc);

void nmod_mat_poly_init2_preinv(nmod_mat_poly_t matp,
                                slong r, slong c,
                                ulong n, ulong ninv,
                                slong alloc);

void nmod_mat_poly_set(nmod_mat_poly_t matp1, const nmod_mat_poly_t matp2);

NMOD_MAT_POLY_INLINE void
nmod_mat_poly_init_mod(nmod_mat_poly_t matp,
                       slong r, slong c,
                       const nmod_t mod)
{
    matp->coeffs = NULL;
    matp->alloc = 0;
    matp->length = 0;
    matp->r = r;
    matp->c = c;
    matp->stride = c;
    matp->mod = mod;
}

NMOD_MAT_POLY_INLINE
void nmod_mat_poly_set_mod(nmod_mat_poly_t matp, const nmod_t mod)
{
    matp->mod = mod;
}

void nmod_mat_poly_realloc(nmod_mat_poly_t matp, slong alloc);

void nmod_mat_poly_clear(nmod_mat_poly_t matp);

void nmod_mat_poly_fit_length(nmod_mat_poly_t matp, slong alloc);

NMOD_MAT_POLY_INLINE void
_nmod_mat_poly_set_length(nmod_mat_poly_t matp, slong length)
{
    if (matp->length > length)
        for (slong i = length; i < matp->length; i++)
            _nmod_mat_poly_coeff_free(matp->coeffs[i]);
    else
        for (slong i = matp->length; i < length; i++)
            matp->coeffs[i] = _nmod_mat_poly_coeff_alloc(matp->r, matp->stride);
    matp->length = length;
}

NMOD_MAT_POLY_INLINE void
_nmod_mat_poly_normalise(nmod_mat_poly_t matp)
{
    nmod_mat_t cmat;
    while (matp->length > 0)
    {
        nmod_mat_poly_coeff_attach(cmat, matp, matp->length - 1);
        if (! nmod_mat_is_zero(cmat))
            break;
        _nmod_mat_poly_coeff_free(matp->coeffs[matp->length - 1]);
        matp->length--;
    }
}

/*------------------------------------------------------------*/
/* Zero and Identity                                          */
/*------------------------------------------------------------*/

NMOD_MAT_POLY_INLINE void
nmod_mat_poly_zero(nmod_mat_poly_t matp)
{
   _nmod_mat_poly_set_length(matp, 0);
}

#define nmod_mat_poly_is_zero(matp) \
    ((matp)->length == 0)

NMOD_MAT_POLY_INLINE void
nmod_mat_poly_one(nmod_mat_poly_t matp)
{
    nmod_mat_t cmat;
    nmod_mat_poly_fit_length(matp, 1);
    _nmod_mat_poly_set_length(matp, 1);
    nmod_mat_poly_coeff_attach(cmat, matp, 0);
    nmod_mat_one(cmat);
    _nmod_mat_poly_normalise(matp); /* no row or no column, or modulus 1 */
}

NMOD_MAT_POLY_INLINE int
nmod_mat_poly_is_one(const nmod_mat_poly_t matp)
{
    nmod_mat_t cmat;
    if (matp->length > 1)
        return 0;
    if (matp->length == 0) /* the zero matrix polynomial */
        return matp->r == 0 || matp->c == 0 || matp->mod.n == 1;
    nmod_mat_poly_coeff_attach(cmat, matp, 0);
    return nmod_mat_is_one(cmat);
}

/*------------------------------------------------------------*/
/* Accessing struct info and matrix coefficients              */
/*------------------------------------------------------------*/

NMOD_MAT_POLY_INLINE slong
nmod_mat_poly_nrows(const nmod_mat_poly_t matp)
{
    return matp->r;
}

NMOD_MAT_POLY_INLINE slong
nmod_mat_poly_ncols(const nmod_mat_poly_t matp)
{
    return matp->c;
}

NMOD_MAT_POLY_INLINE slong
nmod_mat_poly_length(const nmod_mat_poly_t matp)
{
    return matp->length;
}

NMOD_MAT_POLY_INLINE slong
nmod_mat_poly_degree(const nmod_mat_poly_t matp)
{
    return matp->length - 1;
}

NMOD_MAT_POLY_INLINE void
nmod_mat_poly_get_coeff(nmod_mat_t coeff, const nmod_mat_poly_t matp, slong k)
{
    if (k < matp->length)
    {
        nmod_mat_t cmat;
        nmod_mat_poly_coeff_attach(cmat, matp, k);
        nmod_mat_set(coeff, cmat);
    }
    else
        nmod_mat_zero(coeff);
}

NMOD_MAT_POLY_INLINE void
nmod_mat_poly_lead_attach(nmod_mat_t cmat, const nmod_mat_poly_t matp)
{
    nmod_mat_poly_coeff_attach(cmat, matp, matp->length - 1);
}

#define nmod_mat_poly_lead_ptr(matp) \
    ((matp)->length ? (matp)->coeffs[(matp)->length - 1] : NULL)

#define nmod_mat_poly_entry(matp, k, i, j) \
    ((matp)->coeffs[(k)][(i) * (matp)->stride + (j)])

NMOD_MAT_POLY_INLINE ulong
nmod_mat_poly_get_entry(const nmod_mat_poly_t matp,
                        slong k, slong i, slong j)
{
   return nmod_mat_poly_entry(matp, k, i, j);
}

NMOD_MAT_POLY_INLINE ulong *
nmod_mat_poly_entry_ptr(const nmod_mat_poly_t matp,
                        slong k, slong i, slong j)
{
   return &nmod_mat_poly_entry(matp, k, i, j);
}

NMOD_MAT_POLY_INLINE void
nmod_mat_poly_set_entry(nmod_mat_poly_t matp,
                        slong k, slong i, slong j,
                        ulong x)
{
    nmod_mat_poly_entry(matp, k, i, j) = x;
}

/*------------------------------------------------------------*/
/* Equality test                                              */
/*------------------------------------------------------------*/

NMOD_MAT_POLY_INLINE int nmod_mat_poly_equal(const nmod_mat_poly_t A, const nmod_mat_poly_t B)
{
    if (A->r != B->r || A->c != B->c)
        return 0;
    slong len = FLINT_MAX(A->length, B->length);
    for (slong d = 0; d < len; d++)
        for (slong i = 0; i < A->r; i++)
            for (slong j = 0; j < A->c; j++)
            {
                ulong a = (d < A->length) ? nmod_mat_poly_get_entry(A, d, i, j) : 0;
                ulong b = (d < B->length) ? nmod_mat_poly_get_entry(B, d, i, j) : 0;
                if (a != b)
                    return 0;
            }
    return 1;
}

/*------------------------------------------------------------*/
/* Truncate, shift, reverse, permute                          */
/*------------------------------------------------------------*/

NMOD_MAT_POLY_INLINE int
nmod_mat_poly_is_constant(const nmod_mat_poly_t matp)
{
    return matp->length <= 1;
}

NMOD_MAT_POLY_INLINE void
nmod_mat_poly_truncate(nmod_mat_poly_t matp, slong order)
{
    if (matp->length > order)
    {
        for (slong i = order; i < matp->length; i++)
            _nmod_mat_poly_coeff_free(matp->coeffs[i]);
        matp->length = order;
        _nmod_mat_poly_normalise(matp);
    }
}

void _nmod_mat_poly_shift_left(nmod_mat_poly_t smatp,
                               const nmod_mat_poly_t matp,
                               slong len,
                               slong n);

// TODO
//void _nmod_mat_poly_shift_right(nmod_mat_poly_t smatp,
//                          const nmod_mat_poly_t matp,
//                          slong len,
//                          slong n);

void nmod_mat_poly_shift_left(nmod_mat_poly_t smatp,
                              const nmod_mat_poly_t matp,
                              slong n);

// TODO
//void nmod_mat_poly_shift_right(nmod_mat_poly_t smatp,
//                          const nmod_mat_poly_t matp,
//                          slong n);

NMOD_MAT_POLY_INLINE void
nmod_mat_poly_permute_rows(nmod_mat_poly_t matp,
                           const slong * perm_act,
                           slong * perm_store)
{
    slong i;
    ulong * mat_tmp = (ulong *) flint_malloc(matp->r * matp->c * sizeof(ulong));

    /* perm_store[i] <- perm_store[perm_act[i]] */
    if (perm_store)
        _perm_compose(perm_store, perm_store, perm_act, matp->r);

    /* rows[i] <- rows[perm_act[i]]  */
    for (slong k = 0; k < matp->length; k++)
    {
        for (i = 0; i < matp->r; i++)
            _nmod_vec_set(mat_tmp + i * matp->c,
                          nmod_mat_poly_entry_ptr(matp, k, perm_act[i], 0), matp->c);
        for (i = 0; i < matp->r; i++)
            _nmod_vec_set(nmod_mat_poly_entry_ptr(matp, k, i, 0),
                          mat_tmp + i * matp->c, matp->c);
    }

    flint_free(mat_tmp);
}

/*------------------------------------------------------------*/
/* Input / Output                                             */
/*------------------------------------------------------------*/

void nmod_mat_poly_print(const nmod_mat_poly_t matp);

void nmod_mat_poly_print_pretty(const nmod_mat_poly_t matp);

/*------------------------------------------------------------*/
/* Random                                                     */
/*------------------------------------------------------------*/

void nmod_mat_poly_randtest(nmod_mat_poly_t matp,
                            flint_rand_t state,
                            slong len);

void nmod_mat_poly_rand(nmod_mat_poly_t matp,
                        flint_rand_t state,
                        slong len);

/*------------------------------------------------------------*/
/* Basic arithmetic                                           */
/*------------------------------------------------------------*/

void nmod_mat_poly_mul_coeff(nmod_mat_t coeff,
                             const nmod_mat_poly_t mat1,
                             const nmod_mat_poly_t mat2,
                             slong k);

/* TODO test */
void nmod_mat_poly_evaluate_nmod(nmod_mat_t eval,
                                 const nmod_mat_poly_t matp,
                                 ulong pt);

/*------------------------------------------------------------*/
/* Set from constant matrix and polynomial matrix             */
/*------------------------------------------------------------*/

/* TODO init-set variants */

/* TODO to be written
 * careful: probably better to use nmod_poly_init with preinv...
 * but this should have been done in Flint's native poly_mat_init too? */
void nmod_mat_poly_init_set_from_nmod_mat(nmod_mat_poly_t matp,
                                          const nmod_mat_t cmat);

void nmod_mat_poly_set_from_nmod_mat(nmod_mat_poly_t matp, const nmod_mat_t cmat);

void nmod_mat_poly_set_trunc_from_poly_mat(nmod_mat_poly_t matp,
                                      const nmod_poly_mat_t pmat,
                                      slong order);

NMOD_MAT_POLY_INLINE void
nmod_mat_poly_set_from_poly_mat(nmod_mat_poly_t matp, const nmod_poly_mat_t pmat)
{
    nmod_mat_poly_set_trunc_from_poly_mat(matp, pmat, nmod_poly_mat_max_length(pmat));
}

/*------------------------------------------------------------*/
/* M-Basis algorithm (uniform approximant order)              */
/*------------------------------------------------------------*/

void nmod_mat_poly_mbasis_rescomp(nmod_mat_poly_t appbas,
                                  slong * shift,
                                  const nmod_mat_poly_t matp,
                                  slong order);

void nmod_mat_poly_mbasis_resupdate(nmod_mat_poly_t appbas,
                                    slong * shift,
                                    const nmod_mat_poly_t matp,
                                    slong order);

void nmod_mat_poly_mbasis(nmod_mat_poly_t appbas,
                          slong * shift,
                          const nmod_mat_poly_t matp,
                          slong order);

/*---------------------------------------------------------------*/
/* M-IntBasis algorithm (uniform number of interpolation points) */
/*---------------------------------------------------------------*/

void nmod_mat_poly_mintbasis_rescomp(nmod_mat_poly_t intbas,
                                     slong * shift,
                                     const ulong * pts,
                                     const nmod_mat_struct * E,
                                     slong d);

void nmod_mat_poly_mintbasis_resupdate(nmod_mat_poly_t intbas,
                                       slong * shift,
                                       const ulong * pts,
                                       const nmod_mat_struct * E,
                                       slong d);

void nmod_mat_poly_mintbasis(nmod_mat_poly_t intbas,
                             slong * shift,
                             const ulong * pts,
                             const nmod_mat_struct * E,
                             slong d);

#ifdef __cplusplus
}
#endif

#endif /* NMOD_MAT_POLY_H */

/* -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*- */
// vim:sts=4:sw=4:ts=4:et:sr:cino=>s,f0,{0,g0,(0,\:0,t0,+0,=s
