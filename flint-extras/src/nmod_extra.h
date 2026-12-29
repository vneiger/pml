/*
    Copyright (C) 2025 Vincent Neiger, Éric Schost

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef __NMOD_EXTRA__H
#define __NMOD_EXTRA__H

#include <flint/flint.h>
#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/mpn_extras.h>
#include <flint/longlong.h>
#include <flint/ulong_extras.h>

#include "pml.h"

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/* A few extra functionalities for Fp                         */
/*------------------------------------------------------------*/

ulong nmod_find_root(ulong n, nmod_t mod);

/*------------------------------------------------------------*/
/* CRT and multimod                                           */
/*------------------------------------------------------------*/

/* TODO: set a macro for testing large/small modulus */

/* PRIME0 < PRIME1 < PRIME2 < PRIME3 needed for the double implementation
 * TODO 4 primes should be enough for all practical purposes involving nmods:
 * make sure we test if so, just in case? */
#define PRIME0 UWORD(659706976665601)
#define PRIME1 UWORD(910395627798529)
#define PRIME2 UWORD(1086317488242689)
#define PRIME3 UWORD(1108307720798209)

typedef struct {
    ulong num_primes;           /* number of hard-coded primes used */
    ulong p;                    /* the modulus p */
    nmod_t mod;

    nn_ptr data;                /* for p >= 2^50 */
    double pinv;                /* for p < 2^50 */
    nmod_t mod_primes[4];
    ulong primes[4];            /* the hard-coded primes */
    double primes_inv[4];
    ulong inverse_cofactors[4]; /* for p >= 2^50 */
    /* for p < 2^50 */
    double p0_red, p1_red, p0p1_red, p0p1p2_red, invp0_p1, invp0p1_p2, p0p1_red3, invp0p1p2_p3;
} nmod_multimod_CRT_struct;

typedef nmod_multimod_CRT_struct nmod_multimod_CRT_t[1];

void nmod_multimod_CRT_init(nmod_multimod_CRT_t C, ulong p, ulong num_primes);

void nmod_multimod_CRT_clear(nmod_multimod_CRT_t C);

void nmod_multimod_CRT_CRT(nn_ptr out, nn_ptr *residues, ulong nb, nmod_multimod_CRT_t C);

void nmod_multimod_CRT_reduce(nn_ptr *residues, nn_ptr input, ulong nb, nmod_multimod_CRT_t C);

#ifdef __cplusplus
}
#endif

#endif
