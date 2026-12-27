/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/test_helpers.h>
#include <flint/ulong_extras.h>

#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_utils.h"

/* The functions which test the forms (reduced, weak Popov, ordered weak Popov,
 * Popov, echelon, Hermite) must agree with the definitions, written naively
 * below for ROW_LOWER only: for the three other orientations, the matrix is
 * transposed and/or its rows and columns are reversed. Most matrices are in
 * Popov or Hermite form, or are obtained from such a matrix by one or two small
 * modifications: each form is then both accepted and refused often. */

#define _ISFORM_MAXDIM 5

/* definition of the forms for ROW_LOWER; dimensions at most _ISFORM_MAXDIM */
static int _isform_definition(const nmod_poly_mat_t A, poly_mat_form_t form, const slong * shift)
{
    const slong r = A->r, c = A->c;
    const int echelon = (form == ECHELON || form == HERMITE);
    slong piv[_ISFORM_MAXDIM];
    int res = 1;

    if (form == REDUCED)
    {
        nmod_mat_t L;
        nmod_mat_init(L, r, c, A->modulus);
        for (slong i = 0; i < r; i++)
        {
            /* a leading coefficient is kept if no entry of the row has a
             * larger shifted degree */
            for (slong j = 0; j < c; j++)
            {
                const nmod_poly_struct * f = nmod_poly_mat_entry(A, i, j);
                int max = (f->length > 0);
                for (slong jj = 0; max && jj < c; jj++)
                {
                    const slong len = nmod_poly_mat_entry(A, i, jj)->length;
                    if (len > 0 && len + shift[jj] > f->length + shift[j])
                        max = 0;
                }
                nmod_mat_entry(L, i, j) = max ? f->coeffs[f->length - 1] : 0;
            }
        }
        res = (nmod_mat_rank(L) == r);
        nmod_mat_clear(L);
        return res;
    }

    /* pivots: rightmost nonzero entry for the echelon forms, and otherwise
     * rightmost entry of largest shifted degree; -1 for a zero row */
    for (slong i = 0; i < r; i++)
    {
        slong max = 0;
        piv[i] = -1;
        for (slong j = 0; j < c; j++)
        {
            const slong len = nmod_poly_mat_entry(A, i, j)->length;
            if (len > 0 && (echelon || piv[i] == -1 || len + shift[j] >= max))
            {
                piv[i] = j;
                max = len + shift[j];
            }
        }
    }

    if (form == ECHELON)  /* zero rows, if any, are the first ones */
    {
        for (slong i = 0; i < r - 1; i++)
            if (piv[i] >= piv[i + 1] && piv[i] != -1)
                res = 0;
        return res;
    }

    for (slong i = 0; i < r; i++)
    {
        if (piv[i] == -1)
            return 0;
        for (slong ii = i + 1; ii < r; ii++)
            if (piv[i] == piv[ii] || (form != WEAK_POPOV && piv[i] > piv[ii]))
                res = 0;
    }

    if (form == POPOV || form == HERMITE)
        for (slong i = 0; i < r; i++)
        {
            const nmod_poly_struct * f = nmod_poly_mat_entry(A, i, piv[i]);
            if (f->coeffs[f->length - 1] != 1)
                res = 0;
            for (slong ii = 0; ii < r; ii++)
                if (ii != i && nmod_poly_mat_entry(A, ii, piv[i])->length >= f->length)
                    res = 0;
        }

    return res;
}

/* random ROW_LOWER matrix: shift-Popov form, which is a Hermite form for a
 * shift of large amplitude, or arbitrary with small degrees */
static void _isform_rand(nmod_poly_mat_t A, slong * shift, flint_rand_t state)
{
    const slong r = A->r, c = A->c;
    slong pivind[_ISFORM_MAXDIM], pivdeg[_ISFORM_MAXDIM];
    const int kind = n_randint(state, 4);

    for (slong j = 0; j < c; j++)
        shift[j] = (kind == 0) ? 0 : (kind == 1) ? 10 * j : (slong) n_randint(state, 7) - 3;

    if (r > c || n_randint(state, 5) == 0)
    {
        nmod_poly_mat_randtest_sparse(A, state, 3, 0.6);
        return;
    }

    /* r increasing pivot indices among 0, ..., c-1 */
    for (slong i = 0, j = 0; i < r; j++)
        if ((slong) n_randint(state, c - j) < r - i)
            pivind[i++] = j;
    for (slong i = 0; i < r; i++)
        pivdeg[i] = n_randint(state, 4);
    if (r > 0)
        nmod_poly_mat_rand_popov(A, state, pivind, pivdeg, shift, ROW_LOWER);
}

/* small modification, which may or may not keep the form */
static void _isform_modify(nmod_poly_mat_t A, flint_rand_t state)
{
    const slong i = n_randint(state, A->r), k = n_randint(state, A->r);
    const ulong a = 1 + n_randint(state, A->modulus - 1);
    nmod_poly_struct * f = nmod_poly_mat_entry(A, i, n_randint(state, A->c));

    switch (n_randint(state, 5))
    {
        case 0:  /* one coefficient */
            nmod_poly_set_coeff_ui(f, n_randint(state, f->length + 1), a);
            break;
        case 1:  /* exchange two rows */
            nmod_poly_mat_swap_rows(A, NULL, i, k);
            break;
        case 2:  /* zero row */
            for (slong j = 0; j < A->c; j++)
                nmod_poly_zero(nmod_poly_mat_entry(A, i, j));
            break;
        case 3:  /* pivots not monic */
            for (slong j = 0; j < A->c; j++)
                nmod_poly_scalar_mul_nmod(nmod_poly_mat_entry(A, i, j), nmod_poly_mat_entry(A, i, j), a);
            break;
        default:  /* add a row to another one */
            for (slong j = 0; i != k && j < A->c; j++)
                nmod_poly_add(nmod_poly_mat_entry(A, i, j), nmod_poly_mat_entry(A, i, j), nmod_poly_mat_entry(A, k, j));
    }
}

TEST_FUNCTION_START(nmod_poly_mat_is_form, state)
{
    for (slong iter = 0; iter < 10000 * flint_test_multiplier(); iter++)
    {
        const ulong prime = n_randtest_prime(state, 1);
        const slong r = n_randint(state, _ISFORM_MAXDIM + 1);
        const slong c = n_randint(state, _ISFORM_MAXDIM + 1);
        slong shift[_ISFORM_MAXDIM], rshift[_ISFORM_MAXDIM];
        nmod_poly_mat_t A, B, C;

        nmod_poly_mat_init(A, r, c, prime);
        nmod_poly_mat_init(C, c, r, prime);
        _isform_rand(A, shift, state);
        for (slong k = n_randint(state, 3); r > 0 && c > 0 && k > 0; k--)
            _isform_modify(A, state);

        /* B: A with reversed rows and columns, for ROW_UPPER */
        nmod_poly_mat_init_set(B, A);
        nmod_poly_mat_invert_rows(B, NULL);
        nmod_poly_mat_invert_columns(B, NULL);
        int zero_shift = 1;
        for (slong j = 0; j < c; j++)
        {
            rshift[j] = shift[c - 1 - j];
            zero_shift = zero_shift && (shift[j] == 0);
        }
        const int null_shift = zero_shift && n_randint(state, 2);
        const slong * s = null_shift ? NULL : shift;
        const slong * rs = null_shift ? NULL : rshift;

        for (poly_mat_form_t form = REDUCED; form <= HERMITE; form++)
        {
            const int def = _isform_definition(A, form, shift);
            int res[4];

            res[ROW_LOWER] = nmod_poly_mat_is_form(A, form, s, ROW_LOWER);
            res[ROW_UPPER] = nmod_poly_mat_is_form(B, form, rs, ROW_UPPER);
            nmod_poly_mat_transpose(C, A);
            res[COL_UPPER] = nmod_poly_mat_is_form(C, form, s, COL_UPPER);
            nmod_poly_mat_transpose(C, B);
            res[COL_LOWER] = nmod_poly_mat_is_form(C, form, rs, COL_LOWER);

            for (slong o = 0; o < 4; o++)
                if (res[o] != def)
                    TEST_FUNCTION_FAIL("form = %d, orient = %wd, r = %wd, c = %wd, p = %wu: %d instead of %d\n",
                                       (int) form, o, r, c, prime, res[o], def);
        }

        nmod_poly_mat_clear(A);
        nmod_poly_mat_clear(B);
        nmod_poly_mat_clear(C);
    }

    TEST_FUNCTION_END(state);
}
