/*
    Copyright (C) 2025 Vincent Neiger, Éric Schost

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef __FMPZ_EXTRA__H
#define __FMPZ_EXTRA__H

#include <gmp.h> // TODO for mpz_t temp; could probably use fmpz instead?
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/nmod.h>
#include <flint/nmod_vec.h>

#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

/** \brief Multimodular reduction and Chinese remaindering, word-size moduli
 *
 * These functions are only used by ::fmpz_mat_mul_multimod, and not in the main
 * algorithms of PML (polynomial matrices). FLINT has equivalents:
 * `fmpz_comb_init`, `fmpz_multi_mod_ui`, `fmpz_multi_CRT_ui`, and
 * `fmpz_multi_mod_t`, `fmpz_multi_CRT_t` for moduli of any size.
 *
 * Comparison of `fmpz_multimod_CRT_*` with `fmpz_comb_*` and `fmpz_multi_*_ui`
 * on 30 cases, with 5 to 4000 primes of 29 to 63 bits (December 2026, FLINT
 * 3.7.0-dev, one x86-64 machine with AVX-512). FLINT is
 * - up to 20 times faster for the initialization;
 * - 1.02 to 4.2 times faster for Chinese remaindering;
 * - 1.05 to 2.2 times faster for the reduction, except in 3 cases, where PML is
 *   1.05 to 1.2 times faster.
 */

/* ------------------------------------------------------------ */
/* ------------------------------------------------------------ */
/* data structure for multi-modular reduction                   */
/* naive algorithms, word-size moduli                           */
/* ------------------------------------------------------------ */
/* ------------------------------------------------------------ */
typedef struct
{
    flint_bitcnt_t prime_bit_length; 
    nn_ptr primes;
    nn_ptr *powers_of_two;
    nmod_t *mod;
    ulong num_primes;
    ulong num_limbs;
    fmpz_t prod;
    int small_moduli;
}
fmpz_multimod_naive_struct;

typedef fmpz_multimod_naive_struct fmpz_multimod_naive_t[1];

/* ------------------------------------------------------------ */
/* copies primes in mmod-> primes (length is num_primes)        */
/* ------------------------------------------------------------ */
void fmpz_multimod_naive_init(fmpz_multimod_naive_t mmod, nn_srcptr primes, ulong num_primes);

/* ------------------------------------------------------------ */
/* frees all memory in mmod                                     */
/* ------------------------------------------------------------ */
void fmpz_multimod_naive_clear(fmpz_multimod_naive_t mmod);

/* ------------------------------------------------------------ */
/* computes A mod mmod[i] for all i                             */
/* ------------------------------------------------------------ */
void fmpz_multimod_naive_reduce(ulong * out, const fmpz_t A, const fmpz_multimod_naive_t mmod);

/* ------------------------------------------------------------ */
/* ------------------------------------------------------------ */
/* data structure for Chinese Remaindering                      */
/* naive algorithms, word-size moduli                           */
/* ------------------------------------------------------------ */
/* ------------------------------------------------------------ */
typedef struct
{
    fmpz_t prod; /* product of all primes */
    flint_bitcnt_t prime_bit_length; /* common bit-length of all primes */
    nn_ptr primes; 
    nn_ptr inverses;  /* 1/prod_{j ne i} primes[j] mod primes[i] */
    nn_ptr * coefficients; /* coefficients[i][j] = i-th limb of prod_{k ne j} primes[k] */
    mpz_t temp;  /* tmp space for reconstruction */
    nmod_t * mod; /* mod[i] = Z/primes[i]Z */
    ulong num_primes; /* number of primes */
    ulong num_limbs; /* number of limbs of prod */
}
fmpz_CRT_naive_struct;

typedef fmpz_CRT_naive_struct fmpz_CRT_naive_t[1];

/* ------------------------------------------------------------ */
/* prepares the vectors of coefficients and inverses            */
/* ------------------------------------------------------------ */
void fmpz_CRT_naive_init(fmpz_CRT_naive_t mmod, nn_srcptr primes, ulong num_primes);

/* ------------------------------------------------------------ */
/* clears all memory                                            */
/* ------------------------------------------------------------ */
void fmpz_CRT_naive_clear(fmpz_CRT_naive_t mCRT);

/* ------------------------------------------------------------ */
/* compute A = sum_i m[i] \prod_{j \ne i} primes[j]             */
/* ------------------------------------------------------------ */
void fmpz_CRT_naive_combine(fmpz_t A, nn_srcptr m, const fmpz_CRT_naive_t mCRT);

/* ------------------------------------------------------------ */
/* compute A s.t. A mod primes[j] = m[j] for all j              */
/* ------------------------------------------------------------ */
void fmpz_CRT_naive_CRT(fmpz_t A, nn_srcptr m, const fmpz_CRT_naive_t mCRT);


/* ------------------------------------------------------------ */
/* ------------------------------------------------------------ */
/* data structure for multimod and Chinese Remaindering         */
/* subproduct trees + naive algorithms, word-size moduli        */
/* ------------------------------------------------------------ */
/* ------------------------------------------------------------ */
typedef struct
{
    ulong num_primes;
    ulong size_leaves;
    ulong num_leaves;
    nn_ptr inverse_cofactors;
    fmpz_multimod_naive_t * leaves_mod;
    fmpz_CRT_naive_t * leaves_CRT;
    fmpz * products_leaves;
    fmpz_multi_mod_t top_mod;
    fmpz_multi_CRT_t top_CRT;
    fmpz_t product_primes;
}
fmpz_multimod_CRT_struct;

typedef fmpz_multimod_CRT_struct fmpz_multimod_CRT_t[1];

#define MULTIMOD_CRT_LEAF_SIZE 200

/* ------------------------------------------------------------ */
/* prepares the vectors of coefficients and inverses            */
/* ------------------------------------------------------------ */
void fmpz_multimod_CRT_init(fmpz_multimod_CRT_t mmod, nn_srcptr primes, ulong num_primes);

/* ------------------------------------------------------------ */
/*  clears all memory used by mmod                              */
/* ------------------------------------------------------------ */
void fmpz_multimod_CRT_clear(fmpz_multimod_CRT_t mmod);

/* ------------------------------------------------------------ */
/* computes A mod mmod[i] for all i                             */
/* ------------------------------------------------------------ */
void fmpz_multimod_CRT_reduce(ulong * out, const fmpz_t A, const fmpz_multimod_CRT_t mmod);

/* ------------------------------------------------------------ */
/* compute A s.t. A mod primes[j] = m[j] for all j              */
/* ------------------------------------------------------------ */
void fmpz_multimod_CRT_CRT(fmpz_t A, nn_srcptr m, const fmpz_multimod_CRT_t mmod);


/*-------------------------------------------------------------------*/
/* helper function                                                   */
/* similar to fmpz_multi_CRT_precomp, except that we do not multiply */
/* by cofactors at the leaves                                        */
/* result is still reduced modulo the product of moduli              */
/*-------------------------------------------------------------------*/
void _fmpz_multi_CRT_combine(fmpz * outputs,
                             const fmpz_multi_CRT_t P,
                             fmpz * inputs);

void fmpz_multi_CRT_combine(fmpz_t output,
                            const fmpz_multi_CRT_t P,
                            fmpz * inputs);


#ifdef __cplusplus
}
#endif


#endif

