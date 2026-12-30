/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_MAT_DIVISION_H
#define NMOD_POLY_MAT_DIVISION_H

#include <flint/nmod_types.h>

#include "pml.h"
#include "nmod_poly_mat_forms.h"     /* for orientation_t */
#include "nmod_poly_mat_multiply.h"  /* for nmod_poly_mat_mulmid_precomp_right_t */

#ifdef __cplusplus
extern "C" {
#endif

/*------------------------------------------------------------*/
/* Division with remainder                                    */
/*------------------------------------------------------------*/

int nmod_poly_mat_divrem_right_shifts(nmod_poly_mat_t Q,
                                      nmod_poly_mat_t R,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t B,
                                      const slong * rshift,
                                      const slong * cshift);

int _nmod_poly_mat_divrem_right_shifts(nmod_poly_mat_t Q,
                                       nmod_poly_mat_t R,
                                       const nmod_poly_mat_t A,
                                       const nmod_poly_mat_t B,
                                       const slong * rshift,
                                       const slong * cshift,
                                       int method,
                                       int rem);

int nmod_poly_mat_divrem_right_column_reduced(nmod_poly_mat_t Q,
                                              nmod_poly_mat_t R,
                                              const nmod_poly_mat_t A,
                                              const nmod_poly_mat_t B);

int _nmod_poly_mat_divrem_right_column_reduced(nmod_poly_mat_t Q,
                                               nmod_poly_mat_t R,
                                               const nmod_poly_mat_t A,
                                               const nmod_poly_mat_t B,
                                               int method,
                                               int rem);

int nmod_poly_mat_divrem_right_row_reduced(nmod_poly_mat_t Q,
                                           nmod_poly_mat_t R,
                                           const nmod_poly_mat_t A,
                                           const nmod_poly_mat_t B,
                                           const slong * shift);

int _nmod_poly_mat_divrem_right_row_reduced(nmod_poly_mat_t Q,
                                            nmod_poly_mat_t R,
                                            slong * pivind,
                                            const nmod_poly_mat_t A,
                                            const nmod_poly_mat_t B,
                                            const slong * shift,
                                            int method,
                                            int rem);

int nmod_poly_mat_divrem_right(nmod_poly_mat_t Q,
                               nmod_poly_mat_t R,
                               const nmod_poly_mat_t A,
                               const nmod_poly_mat_t B);

/* the cases of nmod_poly_mat_divrem_right, as reported by its underscore variant */
#define NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCED 0   /* column reduced (or `m = 0`) */
#define NMOD_POLY_MAT_DIVREM_PATH_ROW_REDUCED 1      /* row reduced */
#define NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCTION 2 /* column reduced form */
#define NMOD_POLY_MAT_DIVREM_PATH_NORMAL_FORM 3      /* normal form */
#define NMOD_POLY_MAT_DIVREM_PATH_POTENTIALS 4       /* shifts from the potentials */

int _nmod_poly_mat_divrem_right(nmod_poly_mat_t Q,
                                nmod_poly_mat_t R,
                                const nmod_poly_mat_t A,
                                const nmod_poly_mat_t B,
                                int method,
                                int rem,
                                int potentials,
                                int * path);

int nmod_poly_mat_divrem_left(nmod_poly_mat_t Q,
                              nmod_poly_mat_t R,
                              const nmod_poly_mat_t A,
                              const nmod_poly_mat_t B);

/*------------------------------------------------------------*/
/* Division by a fixed divisor                                */
/*------------------------------------------------------------*/

typedef struct
{
    const nmod_poly_mat_struct * B;  /* the divisor (not copied) */
    slong sigma;                     /* bound on the quotient length */
    int method;                      /* 0: series, 1: none, 2: schoolbook */
    void * data;                     /* precomputed data, see division.c */
}
nmod_poly_mat_divrem_precomp_struct;

typedef nmod_poly_mat_divrem_precomp_struct nmod_poly_mat_divrem_precomp_t[1];

int nmod_poly_mat_divrem_precomp_init(nmod_poly_mat_divrem_precomp_t pre,
                                      const nmod_poly_mat_t B,
                                      slong sigma);

int _nmod_poly_mat_divrem_precomp_init(nmod_poly_mat_divrem_precomp_t pre,
                                       const nmod_poly_mat_t B,
                                       slong sigma,
                                       int method);

void nmod_poly_mat_divrem_precomp(nmod_poly_mat_t Q,
                                  nmod_poly_mat_t R,
                                  const nmod_poly_mat_t A,
                                  const nmod_poly_mat_divrem_precomp_t pre);

void nmod_poly_mat_divrem_precomp_clear(nmod_poly_mat_divrem_precomp_t pre);

/*------------------------------------------------------------*/
/* Normal forms                                               */
/*------------------------------------------------------------*/

int nmod_poly_mat_reduce_popov(nmod_poly_mat_t R,
                               nmod_poly_mat_t Q,
                               const nmod_poly_mat_t A,
                               const nmod_poly_mat_t P,
                               const slong * shift,
                               orientation_t orient);

int nmod_poly_mat_reduce_weak_popov(nmod_poly_mat_t R,
                                    nmod_poly_mat_t Q,
                                    const nmod_poly_mat_t A,
                                    const nmod_poly_mat_t W,
                                    const slong * shift,
                                    orientation_t orient);

slong nmod_poly_mat_reduce(nmod_poly_mat_t R,
                           nmod_poly_mat_t Q,
                           const nmod_poly_mat_t A,
                           const nmod_poly_mat_t B,
                           const slong * shift,
                           orientation_t orient);

slong _nmod_poly_mat_reduce(nmod_poly_mat_t R,
                            nmod_poly_mat_t Q,
                            const nmod_poly_mat_t A,
                            const nmod_poly_mat_t B,
                            const slong * shift,
                            orientation_t orient,
                            int method,
                            int rem);

int nmod_poly_mat_reduce_with_pivots(nmod_poly_mat_t R,
                                     nmod_poly_mat_t Q,
                                     const nmod_poly_mat_t A,
                                     const nmod_poly_mat_t B,
                                     const slong * pivind,
                                     const slong * pivdeg);

int _nmod_poly_mat_reduce_with_pivots(nmod_poly_mat_t R,
                                      nmod_poly_mat_t Q,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t B,
                                      const slong * pivind,
                                      const slong * pivdeg,
                                      int method,
                                      int rem);

#ifdef __cplusplus
}
#endif

#endif /* NMOD_POLY_MAT_DIVISION_H */
