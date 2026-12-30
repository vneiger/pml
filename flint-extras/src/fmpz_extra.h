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

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/nmod.h>
#include <flint/nmod_vec.h>

#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/* Multimodular reduction, naive algorithms                   */
/*------------------------------------------------------------*/
typedef struct
{
    nn_ptr primes;         /* the primes */
    nn_ptr *powers_of_two; /* powers_of_two[i]: powers of two modulo primes[i] */
    nmod_t *mod;           /* mod[i] = Z/primes[i]Z */
    ulong num_primes;      /* number of primes */
    ulong num_limbs;       /* number of limbs of prod */
    fmpz_t prod;           /* product of all primes */
    int small_moduli;      /* whether all primes are less than 2^30 */
}
fmpz_multimod_naive_struct;

typedef fmpz_multimod_naive_struct fmpz_multimod_naive_t[1];

void fmpz_multimod_naive_init(fmpz_multimod_naive_t mmod, nn_srcptr primes, ulong num_primes);

void fmpz_multimod_naive_clear(fmpz_multimod_naive_t mmod);

void fmpz_multimod_naive_reduce(ulong * out, const fmpz_t A, const fmpz_multimod_naive_t mmod);

/*------------------------------------------------------------*/
/* Chinese remaindering, naive algorithms                     */
/*------------------------------------------------------------*/
typedef struct
{
    fmpz_t prod; /* product of all primes */
    flint_bitcnt_t prime_bit_length; /* maximum bit-length of all primes */
    nn_ptr primes; 
    nn_ptr inverses;  /* 1/prod_{j ne i} primes[j] mod primes[i] */
    nn_ptr * coefficients; /* coefficients[i][j] = i-th limb of prod_{k ne j} primes[k] */
    nmod_t * mod; /* mod[i] = Z/primes[i]Z */
    ulong num_primes; /* number of primes */
    ulong num_limbs; /* number of limbs of prod */
}
fmpz_CRT_naive_struct;

typedef fmpz_CRT_naive_struct fmpz_CRT_naive_t[1];

void fmpz_CRT_naive_init(fmpz_CRT_naive_t mmod, nn_srcptr primes, ulong num_primes);

void fmpz_CRT_naive_clear(fmpz_CRT_naive_t mCRT);

void fmpz_CRT_naive_combine(fmpz_t A, nn_srcptr m, const fmpz_CRT_naive_t mCRT);

void fmpz_CRT_naive_CRT(fmpz_t A, nn_srcptr m, const fmpz_CRT_naive_t mCRT);

/*------------------------------------------------------------*/
/* Multimodular reduction and CRT, subproduct trees           */
/*------------------------------------------------------------*/
typedef struct
{
    ulong num_primes;                   /* number of primes */
    ulong size_leaves;                  /* number of primes in each leaf (possibly less in the last one) */
    ulong num_leaves;                   /* number of leaves */
    nn_ptr inverse_cofactors;           /* inverses of the cofactors, modulo each prime */
    fmpz_multimod_naive_t * leaves_mod; /* data for the naive reduction at the leaves */
    fmpz_CRT_naive_t * leaves_CRT;      /* data for the naive CRT at the leaves */
    fmpz * products_leaves;             /* products of the primes of each leaf */
    fmpz_multi_mod_t top_mod;           /* data for fmpz_multi_mod, for the products of the leaves */
    fmpz_multi_CRT_t top_CRT;           /* data for fmpz_multi_CRT, for the products of the leaves */
    fmpz_t product_primes;              /* product of all primes */
}
fmpz_multimod_CRT_struct;

typedef fmpz_multimod_CRT_struct fmpz_multimod_CRT_t[1];

/* maximum number of primes in a leaf */
#define MULTIMOD_CRT_LEAF_SIZE 200

void fmpz_multimod_CRT_init(fmpz_multimod_CRT_t mmod, nn_srcptr primes, ulong num_primes);

void fmpz_multimod_CRT_clear(fmpz_multimod_CRT_t mmod);

void fmpz_multimod_CRT_reduce(ulong * out, const fmpz_t A, const fmpz_multimod_CRT_t mmod);

void fmpz_multimod_CRT_CRT(fmpz_t A, nn_srcptr m, const fmpz_multimod_CRT_t mmod);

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

