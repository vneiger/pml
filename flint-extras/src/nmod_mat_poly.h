/*
    Copyright (C) 2025 Vincent Neiger, Kevin Tran

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/**
 * \file nmod_mat_poly.h
 * \brief Main header for univariate polynomial with matrix coefficients modulo word-size prime
 * \version 0.0
 * \date 2023-02-13
 *
 * This is the main header for functions for univariate polynomials with
 * coefficients that are matrices over a finite field Z/pZ for "small" p
 * (word-size, so that we use a representation with flint's ``nmod``). Only
 * operations for which this `nmod_mat_poly` format is best suited are
 * provided. For other operations it is suggested to rely the conversions to and
 * from `nmod_poly_mat` format and use the relevant functions for that format.
 *
 * \todo benchmark performance
 * \todo more tests for memory leaks
 * \todo Note: all parameters are supposed init
 *
 * \todo transpose, swap/permute rows/cols
 * \todo set, init_set, swap
 * \todo init2_mod for init from mod with given alloc
 * \todo set_trunc, set_shift, attach_trunc, attach_shift
 * \todo windows?
 */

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
/* struct, typedefs                                           */
/*------------------------------------------------------------*/

/** Struct for matrix polynomials.
 *
 * Storage is a dynamic array of coefficients. Each coefficient is an `r x c`
 * matrix over `nmod` stored in row-major order, and `coeffs[k]` points at the
 * entries of the coefficient of degree `k`: the entry in row `i` and column
 * `j` of that coefficient is `coeffs[k][i*stride + j]`. The dimensions `r` and
 * `c`, the row stride `stride`, and the modulus `mod` are common to all
 * coefficients and stored once, here; the coefficients themselves carry no
 * header. Use ::nmod_mat_poly_coeff_attach to obtain, without copying, an
 * `nmod_mat_t` view on one coefficient, so that it can be handed to the
 * functions of the `nmod_mat` module.
 *
 * The maximum number of coefficients is `alloc` and the actual number of
 * coefficients (which is the degree plus 1) is `length`. Only the entry arrays
 * `coeffs[0], ..., coeffs[length-1]` are allocated; the pointers beyond
 * `length` are unused, and those beyond `alloc` do not exist.
 *
 * Each entry array is allocated with an alignment of ::NMOD_MAT_POLY_ALIGN
 * bytes (see ::_nmod_mat_poly_coeff_alloc), which is what makes vectorized
 * sweeps over a coefficient, or across the coefficients, hit whole cache
 * lines.
 *
 * All the initialisation functions set `stride` to `c`, so that initially the
 * entries of a coefficient are one contiguous run of `r*c` words.
 * In the provided functions, e.g. for modifying a coefficient, it is not
 * checked that the dimensions of the modified coefficient are indeed `r x c`.
 */
typedef struct
{
    nn_ptr * coeffs;          /**< array of coefficient entry arrays */
    slong alloc;              /**< allocated length */
    slong length;             /**< actual length */
    slong r;                  /**< number of rows */
    slong c;                  /**< number of columns */
    slong stride;             /**< row stride */
    nmod_t mod;               /**< modulus */
} nmod_mat_poly_struct;

/** nmod_mat_poly_t allows reference-like semantics for nmod_mat_poly_struct */
typedef nmod_mat_poly_struct nmod_mat_poly_t[1];

/** Alignment, in bytes, of the entry array of each coefficient. A cache line
 * on current hardware: with it, and since the row stride is the number of
 * columns, a vector load or store of 8 words taken at an index multiple of 8
 * inside a coefficient never straddles two cache lines. */
#define NMOD_MAT_POLY_ALIGN 64

/** Allocates and zeroes the entry array of one coefficient of an `r x c`
 * matrix polynomial of row stride `stride`, aligned on
 * ::NMOD_MAT_POLY_ALIGN bytes. The allocated size is rounded up to a multiple
 * of the alignment, as `flint_aligned_alloc` requires; the padding words are
 * zeroed as well. Returns `NULL` if there is nothing to allocate. */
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

/** Frees an entry array allocated by ::_nmod_mat_poly_coeff_alloc. */
NMOD_MAT_POLY_INLINE void
_nmod_mat_poly_coeff_free(nn_ptr entries)
{
    if (entries)
        flint_aligned_free(entries);
}

/** Sets `cmat` to a view on the coefficient of degree `k` of `matp`: no data
 * is copied, `cmat` shares its entries with `matp`. Requires `k < matp->length`.
 *
 * The view is not an owner: it must not be cleared, and it becomes invalid as
 * soon as that coefficient of `matp` is freed, i.e. as soon as the length of
 * `matp` drops to `k` or below, or `matp` is cleared. Writing through the view
 * writes into `matp`. */
NMOD_MAT_POLY_INLINE void
nmod_mat_poly_coeff_attach(nmod_mat_t cmat, const nmod_mat_poly_t matp, slong k)
{
    cmat->entries = matp->coeffs[k];
    cmat->r = matp->r;
    cmat->c = matp->c;
    cmat->stride = matp->stride;
    cmat->mod = matp->mod;
}

/** Returns the entry array of the coefficient of degree `k` of `matp`, or
 * `NULL` when `k` exceeds the degree. The entry in row `i`, column `j` of that
 * coefficient is at offset `i * matp->stride + j`. */
#define nmod_mat_poly_coeff_ptr(matp, k) \
    ((k) < (matp)->length ? (matp)->coeffs[(k)] : NULL)

/*------------------------------------------------------------*/
/* memory management                                          */
/*------------------------------------------------------------*/

/** @name Memory management for matrix polynomials
 */
//@{

/** Initialises `matp`. It will have dimensions `r x c` and coefficients modulo
 * `n`. */
void nmod_mat_poly_init(nmod_mat_poly_t matp,
                        slong r, slong c,
                        ulong n);

/** Initialises `matp`. It will have dimensions `r x c` and coefficients modulo
 * `n`. The caller supplies a precomputed inverse limb generated by
 * `n_preinvert_limb()`. */
void nmod_mat_poly_init_preinv(nmod_mat_poly_t matp,
                               slong r, slong c,
                               ulong n, ulong ninv);

/** Initialises `matp`. It will have dimensions `r x c` and coefficients modulo
 * `n`. Up to alloc coefficients may be stored in `matp`. Implementation note:
 * the `alloc` matrix coefficients are not initialized. */
void nmod_mat_poly_init2(nmod_mat_poly_t matp,
                         slong r, slong c,
                         ulong n,
                         slong alloc);

/** Initialises `matp`. It will have dimensions `r x c` and coefficients
 * modulo~`n`. The caller supplies a precomputed inverse limb generated by
 * n_preinvert_limb(). Up to alloc coefficients may be stored in `matp`.
 * Implementation note: the `alloc` matrix coefficients are not initialized. */
void nmod_mat_poly_init2_preinv(nmod_mat_poly_t matp,
                                slong r, slong c,
                                ulong n, ulong ninv,
                                slong alloc);

/** Sets `matp1` to equal `matp2`. It is assumed that these matrices
 * have identical dimensions and modulus. */
void nmod_mat_poly_set(nmod_mat_poly_t matp1, const nmod_mat_poly_t matp2);


/** Initialises `matp` using an already initialised modulus `mod`. */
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

/** Set the modulus to `mod`. */
NMOD_MAT_POLY_INLINE
void nmod_mat_poly_set_mod(nmod_mat_poly_t matp, const nmod_t mod)
{
    matp->mod = mod;
}

/** Reallocates `matp` to the given length `alloc`. If the current `length` is
 * more than `alloc`, the polynomial is truncated and normalised. If `alloc` is
 * zero, the polynomial is cleared. */
void nmod_mat_poly_realloc(nmod_mat_poly_t matp, slong alloc);

/** Clears `matp` and releases any memory it used. The matrix polynomial cannot be
used again until it is initialised. */
void nmod_mat_poly_clear(nmod_mat_poly_t matp);

/** Ensures `matp` has space for at least `alloc` coefficients. This function
 * only ever grows the allocated space, so no data loss can occur. */
void nmod_mat_poly_fit_length(nmod_mat_poly_t matp, slong alloc);

/** Sets the length of `matp` to `length`. If `length < matp->length` then the
 * matrix coefficients of `matp` beyond `length` are cleared; otherwise, the
 * matrix coefficients of `matp` are initialized up to `length`. Note: `matp`
 * may not be normalized after this. The provided `length` must be less than
 * `matp->alloc`. */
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


/** Normalises a matrix polynomial `matp` so that the top coefficient, if there
 * is one at all, is not zero. */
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

//@} // doxygen group:  Memory management for matrix polynomials

/*------------------------------------------------------------*/
/* Zero and Identity                                          */
/*------------------------------------------------------------*/

/** @name Zero and Identity
 * Functions to set an already initialized matrix polynomial `matp` to zero or
 * to one (this is the identity matrix if `matp` is square; in general this
 * puts `1` on the main diagonal and `0` elsewhere). Functions to test whether
 * a matrix polynomial is zero or one.
 */
//@{

/** Sets `matp` to the zero matrix polynomial */
NMOD_MAT_POLY_INLINE void
nmod_mat_poly_zero(nmod_mat_poly_t matp)
{
   _nmod_mat_poly_set_length(matp, 0);
}

/** \def nmod_mat_poly_is_zero(matp)
 * Tests whether `matp` is the zero matrix polynomial
 */
#define nmod_mat_poly_is_zero(matp) \
    ((matp)->length == 0)

/** Sets `matp` to the identity matrix polynomial. If `matp` has no row or no
 * column, this is the zero matrix polynomial, of length 0. */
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

/** Tests whether `matp` is one (i.e., if square, the identity matrix
 * polynomial; otherwise `1` on the main diagonal and `0` elsewhere). */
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

//@} // doxygen group:  Zero and Identity

/*------------------------------------------------------------*/
/* Accessing struct info and coefficients                     */
/*------------------------------------------------------------*/

/** @name Accessing struct info and matrix coefficients
 * Get the number of rows, the number of columns, the length, or the degree of
 * this matrix polynomial. Get a reference to the leading coefficient matrix,
 * or to the coefficient of degree `k`, or to the entry `i,j` of the
 * coefficient of degree `k`. Get or set the latter entry.
 */
//@{

/** Returns the number of rows of `matp`. */
NMOD_MAT_POLY_INLINE slong
nmod_mat_poly_nrows(const nmod_mat_poly_t matp)
{
    return matp->r;
}

/** Returns the number of cols of `matp`. */
NMOD_MAT_POLY_INLINE slong
nmod_mat_poly_ncols(const nmod_mat_poly_t matp)
{
    return matp->c;
}

/** Returns the length of `matp`. */
NMOD_MAT_POLY_INLINE slong
nmod_mat_poly_length(const nmod_mat_poly_t matp)
{
    return matp->length;
}

/** Returns the degree of `matp`. By convention the zero matrix polynomial has
 * degree `-1`. */
NMOD_MAT_POLY_INLINE slong
nmod_mat_poly_degree(const nmod_mat_poly_t matp)
{
    return matp->length - 1;
}

/* Accessing one coefficient without copying: see
 * ::nmod_mat_poly_coeff_attach and ::nmod_mat_poly_coeff_ptr . */

/** Get the coefficient of degree `k` in the matrix polynomial `matp`. Zeroes
 * the output matrix when `k` exceeds the degree of the matrix polynomial. */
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

/** Sets `cmat` to a view on the leading coefficient of `matp`, as
 * ::nmod_mat_poly_coeff_attach does; requires `matp` to be nonzero. */
NMOD_MAT_POLY_INLINE void
nmod_mat_poly_lead_attach(nmod_mat_t cmat, const nmod_mat_poly_t matp)
{
    nmod_mat_poly_coeff_attach(cmat, matp, matp->length - 1);
}

/** \def nmod_mat_poly_lead_ptr(matp)
 * Returns the entry array of the leading coefficient of `matp`, or `NULL` when
 * the matrix polynomial is zero. This does not make a copy of the data.
 */
#define nmod_mat_poly_lead_ptr(matp) \
    ((matp)->length ? (matp)->coeffs[(matp)->length - 1] : NULL)

/** \def nmod_mat_poly_entry(matp,k,i,j)
 * Directly accesses the entry in the coefficient of `matp` of degree `k`, in
 * row `i` and column `j` (indexed from zero). No bounds checking is performed.
 * This macro can be used both for reading and writing coefficients.
 */
#define nmod_mat_poly_entry(matp, k, i, j) \
    ((matp)->coeffs[(k)][(i) * (matp)->stride + (j)])

/** Get the entry at row `i` and column `j` in the coefficient of
 * degree `k` of the matrix polynomial `matp`. */
NMOD_MAT_POLY_INLINE ulong
nmod_mat_poly_get_entry(const nmod_mat_poly_t matp,
                        slong k, slong i, slong j)
{
   return nmod_mat_poly_entry(matp, k, i, j);
}

/** Return a pointer to the entry at row `i` and column `j` of the coefficient
 * of degree `k` of the matrix polynomial `matp` */
NMOD_MAT_POLY_INLINE ulong *
nmod_mat_poly_entry_ptr(const nmod_mat_poly_t matp,
                        slong k, slong i, slong j)
{
   return &nmod_mat_poly_entry(matp, k, i, j);
}

/** Set to `x` the entry at row `i` and column `j` in the coefficient of degree
 * `k` of the matrix polynomial `matp`. */
NMOD_MAT_POLY_INLINE void
nmod_mat_poly_set_entry(nmod_mat_poly_t matp,
                        slong k, slong i, slong j,
                        ulong x)
{
    nmod_mat_poly_entry(matp, k, i, j) = x;
}

//@} // doxygen group:  Accessing struct info and matrix coefficients

/*------------------------------------------------------------*/
/* Equality test                                              */
/*------------------------------------------------------------*/

/** @name Equality test  
 * Function to test whether two matrix polynomials are equal. 
 * Compare coefficient  * by coefficient up to the longer of the two lengths 
 * (missing coefficients  * on the shorter side are implicitly zero). */
//@{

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

//@} // doxygen group:  Equality test 

/*------------------------------------------------------------*/
/* Truncate, Shift, Reverse, Permute                          */
/*------------------------------------------------------------*/

/** @name Truncate, shift, reverse, permute
 * \todo TODO
 */
//@{

/** Tests whether `matp` is a constant matrix, that is, zero or of degree 0 */
NMOD_MAT_POLY_INLINE int
nmod_mat_poly_is_constant(const nmod_mat_poly_t matp)
{
    return matp->length <= 1;
}

/** Truncates `matp` to the given `order` and normalises it. If `order` is
 * greater than or equal to the current length of `matp`, then nothing happens.
 */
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

/** Sets `(smatp, len + n)` to `(matp, len)` shifted left by `n` coefficients.
 * Inserts zero coefficients at the lower end. Assumes that `len` and `n`
 are positive, and that `smatp` has length at least `len + n` (its
 coefficients being already allocated). Supports aliasing between res and
 poly, in which case the coefficients are moved by exchanging their entry
 arrays rather than copied. */
void _nmod_mat_poly_shift_left(nmod_mat_poly_t smatp,
                               const nmod_mat_poly_t matp,
                               slong len,
                               slong n);

// TODO
//void _nmod_mat_poly_shift_right(nmod_mat_poly_t smatp,
//                          const nmod_mat_poly_t matp,
//                          slong len,
//                          slong n);

/** Sets `smatp` to `matp` shifted left by `n` coeffs. Zero coefficients are
 * inserted. */
void nmod_mat_poly_shift_left(nmod_mat_poly_t smatp,
                              const nmod_mat_poly_t matp,
                              slong n);

// TODO
//void nmod_mat_poly_shift_right(nmod_mat_poly_t smatp,
//                          const nmod_mat_poly_t matp,
//                          slong n);
//

/** Permute rows of a matrix polynomial `matp` according to `perm_act`, and
 * propagate the action on `perm_store`.
 * That is, performs for each appropriate index `i`, the operations
 * `perm_store[i] <- perm_store[perm_act[i]]`
 * `rows[i] <- rows[perm_act[i]]` */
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

//@} // doxygen group:  Truncate, shift, reverse, permute


/*------------------------------------------------------------*/
/* Intput / Output                                            */
/*------------------------------------------------------------*/


/** @name Input / Output
 * Printing, writing to a file, reading from a file.
 * \todo
 */
//@{

/** Basic print to standard output */
void nmod_mat_poly_print(const nmod_mat_poly_t matp);

/** Pretty print to standard output */
void nmod_mat_poly_print_pretty(const nmod_mat_poly_t matp);

//@} // doxygen group:  Input / Output


/*------------------------------------------------------------*/
/* Random filling                                             */
/*------------------------------------------------------------*/


/** @name Random
 * \todo Doc
 */
//@{

/** Generates a random matrix polynomial with length up to `len`,
 * with `randtest` generation for `nmod` elements. */
void nmod_mat_poly_randtest(nmod_mat_poly_t matp,
                            flint_rand_t state,
                            slong len);

/** Generates a random matrix polynomial with length up to `len`, with
 * uniform random generation for `nmod` elements. */
void nmod_mat_poly_rand(nmod_mat_poly_t matp,
                        flint_rand_t state,
                        slong len);

//@} // doxygen group:  Random

/*------------------------------------------------------------*/
/* Basic arithmetic                                           */
/*------------------------------------------------------------*/

/** @name Basic arithmetic
 * \todo doc
 */
//@{

/** Compute the coefficient of degree `k` in the product of the two matrix
 * polynomials. Precisely, if `mat1` is some matrix `A = sum^{deg_A}_{i=0} a_i
 * x^i` and `mat2` is some matrix `B = sum^{deg_B}_{i=0} b_i x^i`, then `coeff`
 * will get the coefficient `k` of the product `AB`, which is `c_k =
 * sum^{i=0}_{k} a_i b_{k-i}`. It is not checked that dimensions or moduli are
 * compatible. The output `coeff` must already be initialized with dimensions
 * `mat1->r x mat2->c`.
 */
void nmod_mat_poly_mul_coeff(nmod_mat_t coeff,
                             const nmod_mat_poly_t mat1,
                             const nmod_mat_poly_t mat2,
                             slong k);

/** Evaluate the matrix polynomial at a point in `nmod`. */
// TODO test
void nmod_mat_poly_evaluate_nmod(nmod_mat_t eval,
                                 const nmod_mat_poly_t matp,
                                 ulong pt);

//@} // doxygen group:  Basic arithmetic

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* SET FROM CONSTANT OR PMAT                                  */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/** @name Set from constant matrix and polynomial matrix.
 *
 * Provides `set` and `init_set`, from either a constant matrix,
 * or from a `nmod_poly_mat_t`.
 *
 * Two main representations are used for polynomial matrices:
 *    - a polynomial matrix stored as a matrix with polynomial entries, that
 *    is, of type `nmod_poly_mat_t`
 *    - a polynomial matrix stored as a polynomial with matrix coefficients,
 *    that is, of type `nmod_mat_poly_t`
 *
 * The following functions perform conversions between these types, with two
 * variants: either the degree is deduced from the input, or a user-provided
 * truncation order is used.
 *
 * \todo init-set variants
 */
//@{

/** Initialize a polynomial matrix `pmat` of the same dimensions and modulus as
 * a constant matrix `mat`, and set its constant coefficient to `mat`.
 * \todo to be written
 * careful: probably better to use nmod_poly_init with preinv...
 * but this should have been done in Flint's native poly_mat_init too?
 **/
void nmod_mat_poly_init_set_from_nmod_mat(nmod_mat_poly_t matp,
                                          const nmod_mat_t cmat);

/** Set the polynomial matrix `pmat` to be a constant polynomial matrix whose
 * constant coefficient is a copy of `cmat`. This assumes `pmat` is already
 * initialized with the same modulus and dimensions as `cmat`.  */
void nmod_mat_poly_set_from_nmod_mat(nmod_mat_poly_t matp, const nmod_mat_t cmat);

/** Set from polynomial with matrix coefficients `matp`, truncated at the
 * specified `order` (a nonnegative integer).
 *
 * This conversion is a transposition: writing `n = r*c` for the number of
 * matrix entries, the input is an `n x order` array stored by rows (one
 * contiguous coefficient array per polynomial entry) and the output is an
 * `order x n` array stored by rows (one contiguous entry array per
 * coefficient). It is performed by blocks, so that every cache line touched
 * is read, respectively written, in full; see the implementation notes in
 * `nmod_mat_poly_extra/nmod_mat_poly_set_from.c`. */
void nmod_mat_poly_set_trunc_from_poly_mat(nmod_mat_poly_t matp,
                                      const nmod_poly_mat_t pmat,
                                      slong order);

/** Set from polynomial with matrix coefficients `matp`. */
NMOD_MAT_POLY_INLINE void
nmod_mat_poly_set_from_poly_mat(nmod_mat_poly_t matp, const nmod_poly_mat_t pmat)
{
    nmod_mat_poly_set_trunc_from_poly_mat(matp, pmat, nmod_poly_mat_max_length(pmat));
}

//@} // doxygen group: Conversion from constant matrix and polynomial matrix


/** @name M-Basis algorithm (uniform approximant order)
 * \anchor mbasis
 *
 * See .nmod_poly_mat_approximant.h for general definitions and conventions
 * about approximant bases in PML.
 *
 * The functions here compute a `shift`-minimal ordered weak Popov approximant
 * basis for `(pmat,orders)` in the case where `orders` is given by a single
 * integer `orders = (order,...order)`. They iterate from `1` to `order`,
 * computing at each step a basis at order `1` and using it
 * to update the output `appbas`, the so-called _residual matrix_, and the
 * considered shift. At step `d`, we have `appbas*pmat = 0 mod x^{d-1}`, and we
 * want to update `appbas` so that this becomes zero modulo `x^d`.
 *
 * In this context, the residual matrix is a constant matrix with the same
 * dimensions as `pmat` which, at the iteration `d`, is equal to the
 * coefficient of degree `d` of `appbas*pmat` (the coefficients of lower degree
 * being already zero).
 *
 * At the end of the computation, the vector `shift` contains the shifted row
 * degree of `appbas`, for the input shift. 
 *
 * The order is nonnegative (checked with FLINT_ASSERT). For order 0, as when
 * `pmat` is zero modulo `x^order`, the output is the identity and `shift` is
 * unchanged (see "Order zero" in nmod_poly_mat_approximant.h).
 *
 * Size of the integers (see @ref IntegerSizes): each entry of `shift`
 * increases by at most `order` during the computation; it is assumed that
 * `max(shift) + order <= WORD_MAX` for the input `shift`.
 *
 * This is inspired from the algorithm _mbasis_ described in
 *  - P. Giorgi, C.-P. Jeannerod, G. Villard. Proceeding ISSAC 2003,
 *  - P. Giorgi, R. Lebreton. Proceedings ISSAC 2014.
 */
//@{
/** Variant of `mbasis` (see @ref mbasis) where the residual matrix is computed
 * from `appbas` and `pmat` at each iteration.
 *
 * Complexity: `pmat` is `m x n`.
 *   - `order` calls to constant nullspace with dimension `m x n`, each one
 *     gives a constant matrix `K` which is generically `(m-n) x m` (may have
 *     more rows in exceptional cases);
 *   - `order` products `(X Id + K) * appbas` to update the approximant basis;
 *   - `order` computations of "coefficient `k` of `appbas*pmat`" to find
 *     residuals.
 * Assuming the degree of `appbas` at iteration `ord` is `n*ord/m` (this holds
 * at least generically, and exactly for the uniform shift with generic
 * `pmat`), the third item costs `O(m n^2 order^2 / 2)` operations, assuming
 * cubic matrix multiplication over the field (less when `deg(pmat) < order`:
 * only the coefficients of `pmat` are used). Each residual is one matrix
 * product, with inner dimension `m` times the length of `appbas`. See
 * @ref mbasis_resupdate for a variant with fewer operations. */
void nmod_mat_poly_mbasis_rescomp(nmod_mat_poly_t appbas,
                                  slong * shift,
                                  const nmod_mat_poly_t matp,
                                  slong order);

/** Variant of `mbasis` (see @ref mbasis) where we store a vector of residual
 * matrices, initially the coefficients of `pmat`, and update all of them at
 * each iteration (instead of recomputing the current residual from `appbas`
 * and `pmat` from scratch, as @ref nmod_mat_poly_mbasis_rescomp does); at
 * iteration `d` we use the `d`-th matrix in this vector as the current
 * residual.
 *
 * Complexity: `pmat` is `m x n`.
 *   - `order` calls to constant nullspace with dimension `m x n`, each one
 *     gives a constant matrix `K` which is generically `(m-n) x m`;
 *   - `order` products `(X Id + K) * appbas` to update the approximant basis;
 *   - `order-1` products `(X Id + K) * (matrix of degree order-ord)` to
 *     update the residual, for `ord = 1 .. order-1`.
 * Assuming cubic matrix multiplication over the field, and since `K` is
 * the identity on `m-n` rows plus a `(m-n) x n` matrix, the third item costs
 * `O((m-n) n^2 order^2 / 2)` operations -- a factor `m/(m-n)` fewer than
 * rescomp's residual recomputation, but the products have inner dimension
 * the rank of the residual, generically `n` (see @ref nmod_mat_poly_mbasis
 * for the choice between the two). Output is identical to
 * @ref nmod_mat_poly_mbasis_rescomp on identical input: both variants apply
 * the same row operations and the same nullspace pivot choice, only the
 * residual bookkeeping differs. */
void nmod_mat_poly_mbasis_resupdate(nmod_mat_poly_t appbas,
                                    slong * shift,
                                    const nmod_mat_poly_t matp,
                                    slong order);




/** Main `mbasis` function which chooses the most efficient variant depending
 * on the parameters (dimensions and order).
 *
 * \todo integrate
 * \todo current choice is not perfectly tuned
 *    - might be wrong for a very small number of columns (but this is not the
 *    best algorithm in that case; one should rely on partial linearization,
 *    not implemented yet)
 *    - might be wrong for large orders (but one should call `pmbasis` in this case)
 *    - might not be right when the shift is far from uniform (todo: perform
 *    some tests; again, this is not the best known algorithm in this case)
 */
//inline void mbasis(
//                   nmod_poly_mat_t appbas,
//                   slong * shift,
//                   const nmod_mat_poly_t pmat,
//                   slong order
//                  )
//{
//    if (pmat.NumCols() > pmat.NumRows()/2 + 1)
//        mbasis_resupdate(appbas, pmat, order, shift);
//    else
//        mbasis_rescomp(appbas, pmat, order, shift);
//    // To understand the threshold (cdim > rdim/2 + 1), see the complexities
//    // mentioned above for these two variants of mbasis
//}
// TODO general version with choice

/** Main `mbasis` function: chooses between @ref nmod_mat_poly_mbasis_rescomp
 * and @ref nmod_mat_poly_mbasis_resupdate depending on the dimensions `m x n`
 * of `matp` and the order.
 */
void nmod_mat_poly_mbasis(nmod_mat_poly_t appbas,
                          slong * shift,
                          const nmod_mat_poly_t matp,
                          slong order);


//@} // doxygen group: M-Basis algorithm (uniform approximant order)


/** @name M-IntBasis algorithm (uniform number of interpolation points)
 * \anchor mintbasis
 *
 * The functions here compute a `shift`-minimal ordered weak Popov
 * interpolant basis for `(E,pts)`: for `E = (E_1,...,E_d)` in `K^{m x n}`
 * and points `pts = (pts_1,...,pts_d)` in `K`, this is a
 * basis of `{p in K[x]^{1 x m} : p(pts_k)*E_k = 0 for 1<=k<=d}`. This is
 * the point-evaluation analogue of `mbasis` (see @ref mbasis): the same
 * iterative construction, with "coefficient of `P*F`" (order truncation)
 * replaced by "evaluation `P(pts_k)*E_k`" (interpolation).
 * 
 * No assumption such that pairwise distinct points, even though, for now, 
 * applications of the non-distinct case are not included in pml.
 *
 * The length of pts is at least d.
 * 
 * `E` is a plain, flat array of `nmod_mat_struct` (`nmod_mat_struct *`),
 *  a container for a  * sequence of `d` constant matrices,
 *  its length is also at least d.
 * 
 * * * `d`, the number of points to use, is a separate explicit parameter
 * rather than being read off from pts or E, 
 * d <= (actual length of pts)
 * d <= (actual length of E)
 * 
 * At the end of the computation, the vector `shift` contains the shifted
 * row degree of `intbas`, for the input shift.
 *
 * The number of points `d` is nonnegative (checked with FLINT_ASSERT). For
 * `d = 0` the output is the identity, `shift` is unchanged, and `pts` and `E`
 * are not read (they may be `NULL`).
 *
 * Size of the integers (see @ref IntegerSizes): each entry of `shift`
 * increases by at most `d` (the number of points) during the computation; it
 * is assumed that `max(shift) + d <= WORD_MAX` for the input `shift`.
 *
 * This is the algorithm M-IntBasis inspired from: 
 *   - B. Beckermann and G. Labahn. 2000. Fraction-free computation of matrix 
 *     rational interpolant and matrix gcds. 
 *     SIAM J. Matrix Anal. Appl. 22, 1 (2000), 114–144.
 *   - C.-P. Jeannerod, V. Neiger, É. Schost, and G. Villard. 2017. 
 *     Computing minimal interpolation bases. 
 *     J. Symbolic Comput. 83 (2017), 272–314.
 * and that can be found in 
 *  - S. Hyun, V. Neiger, E. Schost. Proceedings ISSAC 2019. 
 *
 * There are two variants `rescomp`/`resupdate` 
 * see  * @ref nmod_mat_poly_mintbasis for the resulting (measured)
 * dispatch condition.
 */
//@{

/** Variant of `mintbasis` (see @ref mintbasis) where the residual matrix
 * `intbas(pts[k])*E_k` is recomputed from scratch at every iteration: the
 * evaluation of `intbas` at `pts[k]` (one vector-matrix product per row of
 * `intbas`, the powers of `pts[k]` times its coefficients) and its product
 * by `E_k`; for `n = 1`, directly one matrix-vector product, the
 * coefficients of `intbas` times the powers of `pts[k]` times `E_k`.
 *
 * Complexity: `E` is `d` points `m x n`, 
 *   - `d` calls to constant nullspace with dimension `m x n`, each one
 *     gives a constant matrix `K` which is generically `(m-n) x m` (may
 *     have more rows in exceptional cases);
 *   - `d` products `(X-pts[k]) Id + K) * intbas` to update the
 *     interpolant basis (note the `(X-pts[k])` recentering, not plain
 *     `X` as in `mbasis`'s degree-bump -- interpolant validity at a new
 *     point has no order-truncation-style absorbing property, so the
 *     degree-1 correction cannot be chosen freely the way `mbasis`'s can);
 *     the part `K * intbas` is one matrix product per iteration, of the
 *     nullspace (without its identity part) by the pivot rows of `intbas`,
 *     with all their coefficients (scalar times row operations instead when
 *     the rank of the residual is small);
 *   - `d` evaluations of `intbas` at `pts[k]` plus `d` products
 *     `intbas(pts[k])*E_k` to find residuals.
 * See @ref nmod_mat_poly_mintbasis_resupdate for a variant that skips the
 * evaluation and the product by `E_k` at every iteration, at the cost of a
 * different residual-maintenance overhead. */
void nmod_mat_poly_mintbasis_rescomp(nmod_mat_poly_t intbas,
                                     slong * shift,
                                     const ulong * pts,
                                     const nmod_mat_struct * E,
                                     slong d);

/** Variant of `mintbasis` (see @ref mintbasis) where we store the vector
 * of future residual values `Res[j] = intbas(pts[j])*E_j`, `j =
 * k..d-1`, and update it via the SAME elementary row operations applied
 * to `intbas` at each iteration, instead of recomputing the current
 * residual by evaluation as
 * @ref nmod_mat_poly_mintbasis_rescomp does.
 *
 * Unlike `mbasis`'s own `resupdate` (see @ref mbasis), whose win comes
 * from an asymptotically cheaper residual-maintenance cost as `n`
 * approaches `m`, this variant's `(X-pts[k])` recentering step is a
 * genuine scalar multiply on every entry of every live residual, every
 * iteration -- an `O(d^2 m n)`-ish cost with no counterpart in `mbasis`'s
 * `resupdate` (whose analogous "X-shift" step is a pure pointer
 * relabeling). So this variant is not generically cheaper the way
 * `mbasis`'s `resupdate` is; what it does win on is skipping the evaluation
 * and the matrix product (`intbas(pts[k])*E_k`) that `rescomp` pays every
 * iteration. That
 * saving dominates, and this variant is measured faster, when `d` (the
 * number of points) is small relative to `m`, and/or `m-n` is small
 * (i.e. `n` close to `m`) -- see @ref nmod_mat_poly_mintbasis for the
 * measured dispatch condition and the PR description for the full
 * measured table. Output is bit-for-bit identical to
 * @ref nmod_mat_poly_mintbasis_rescomp on identical input: both variants
 * apply the same row operations and the same nullspace pivot choice, only
 * the residual bookkeeping differs. */
void nmod_mat_poly_mintbasis_resupdate(nmod_mat_poly_t intbas,
                                       slong * shift,
                                       const ulong * pts,
                                       const nmod_mat_struct * E,
                                       slong d);

/** Main `mintbasis` function: chooses between
 * @ref nmod_mat_poly_mintbasis_rescomp and
 * @ref nmod_mat_poly_mintbasis_resupdate depending on the shape of `E`
 * and its number of points `d`.
 */
void nmod_mat_poly_mintbasis(nmod_mat_poly_t intbas,
                             slong * shift,
                             const ulong * pts,
                             const nmod_mat_struct * E,
                             slong d);

//@} // doxygen group: M-IntBasis algorithm (uniform number of interpolation points)

#ifdef __cplusplus
}
#endif

#endif /* NMOD_MAT_POLY_H */

/* -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*- */
// vim:sts=4:sw=4:ts=4:et:sr:cino=>s,f0,{0,g0,(0,\:0,t0,+0,=s
