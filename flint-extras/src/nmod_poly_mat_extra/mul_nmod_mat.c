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

#include "nmod_poly_mat_arith.h"
#include "nmod_poly_mat_forms.h"   /* row and column degrees */
#include "nmod_poly_mat_utils.h"   /* linearization */

/* Two methods: one product of constant matrices on the linearization (see the
 * documentation of nmod_poly_mat_utils.h), or the naive product, entry by
 * entry, by scalar times polynomial updates (vectorized in FLINT). The latter wins for long
 * entries when each output entry combines few inputs, for very small
 * products, and more often above 52 bits, where nmod_mat_mul is slower.
 * Provisional rule, measured on left products of dense random matrices on a
 * Sapphire Rapids VM (31 and 60 bits; 1.43 and 1.47 times faster than the
 * linearization alone, geometric mean over 1104 shapes): k x m times m x n
 * (left) or n x m times m x k (right), len the mean length of the entries of
 * the polynomial matrix (from its column or row degrees). It is also applied,
 * unmeasured, to right products and to the triangular constant matrices of
 * the Popov step (TODO check these cases). */
static int
_mul_nmod_mat_entrywise(slong k, slong m, slong n, slong len, ulong modulus)
{
    const slong km = k * m;

    if (km * n <= 16 || (k == 1 && len >= 32))
        return 1;
    if (FLINT_BIT_COUNT(modulus) <= 52)
        return km <= 64 && len >= 2 * km;
    return (km <= 64 && len >= FLINT_MAX(16, km / 2))
        || (km <= 256 && len >= 64)
        || (km <= 1024 && len >= 128)
        || len >= 256;
}

/* c = a * b, entry by entry; c does not alias b */
static void
_mul_left_nmod_mat_entrywise(nmod_poly_mat_t c, const nmod_mat_t a,
                             const nmod_poly_mat_t b)
{
    for (slong i = 0; i < a->r; i++)
        for (slong j = 0; j < b->c; j++)
        {
            nmod_poly_struct * cij = nmod_poly_mat_entry(c, i, j);
            int first = 1;

            for (slong l = 0; l < a->c; l++)
            {
                const ulong x = nmod_mat_entry(a, i, l);
                if (x == 0)
                    continue;
                if (first)
                    nmod_poly_scalar_mul_nmod(cij, nmod_poly_mat_entry(b, l, j), x);
                else
                    nmod_poly_scalar_addmul_nmod(cij, nmod_poly_mat_entry(b, l, j), x);
                first = 0;
            }
            if (first)
                nmod_poly_zero(cij);
        }
}

/* c = a * b, entry by entry; c does not alias a */
static void
_mul_right_nmod_mat_entrywise(nmod_poly_mat_t c, const nmod_poly_mat_t a,
                              const nmod_mat_t b)
{
    for (slong i = 0; i < a->r; i++)
        for (slong j = 0; j < b->c; j++)
        {
            nmod_poly_struct * cij = nmod_poly_mat_entry(c, i, j);
            int first = 1;

            for (slong l = 0; l < b->r; l++)
            {
                const ulong x = nmod_mat_entry(b, l, j);
                if (x == 0)
                    continue;
                if (first)
                    nmod_poly_scalar_mul_nmod(cij, nmod_poly_mat_entry(a, i, l), x);
                else
                    nmod_poly_scalar_addmul_nmod(cij, nmod_poly_mat_entry(a, i, l), x);
                first = 0;
            }
            if (first)
                nmod_poly_zero(cij);
        }
}

void
nmod_poly_mat_mul_left_nmod_mat(nmod_poly_mat_t c,
                                const nmod_mat_t a,
                                const nmod_poly_mat_t b)
{
    const slong n = b->c;
    slong * orders = (slong *) flint_malloc(FLINT_MAX(n, 1) * sizeof(slong));
    slong D = 0;
    nmod_mat_t bl, cl;

    /* orders: the lengths of the columns of b */
    nmod_poly_mat_column_degree(orders, b, NULL);
    for (slong j = 0; j < n; j++)
    {
        orders[j] += 1;
        D += orders[j];
    }

    if (n > 0 && _mul_nmod_mat_entrywise(a->r, b->r, n, D / n, a->mod.n))
    {
        if (c == b)
        {
            nmod_poly_mat_t t;
            nmod_poly_mat_init(t, a->r, n, a->mod.n);
            _mul_left_nmod_mat_entrywise(t, a, b);
            nmod_poly_mat_swap_entrywise(c, t);
            nmod_poly_mat_clear(t);
        }
        else
            _mul_left_nmod_mat_entrywise(c, a, b);
        flint_free(orders);
        return;
    }

    nmod_mat_init(bl, b->r, D, a->mod.n);
    nmod_mat_init(cl, a->r, D, a->mod.n);

    nmod_poly_mat_linearize_columns(bl, b, orders);
    nmod_mat_mul(cl, a, bl);
    nmod_poly_mat_polynomialize_columns(c, cl, orders);

    nmod_mat_clear(cl);
    nmod_mat_clear(bl);
    flint_free(orders);
}

void
nmod_poly_mat_mul_right_nmod_mat(nmod_poly_mat_t c,
                                 const nmod_poly_mat_t a,
                                 const nmod_mat_t b)
{
    const slong m = a->r;
    slong * orders = (slong *) flint_malloc(FLINT_MAX(m, 1) * sizeof(slong));
    slong D = 0;
    nmod_mat_t al, cl;

    /* orders: the lengths of the rows of a */
    nmod_poly_mat_row_degree(orders, a, NULL);
    for (slong i = 0; i < m; i++)
    {
        orders[i] += 1;
        D += orders[i];
    }

    if (m > 0 && _mul_nmod_mat_entrywise(b->c, b->r, m, D / m, b->mod.n))
    {
        if (c == a)
        {
            nmod_poly_mat_t t;
            nmod_poly_mat_init(t, m, b->c, b->mod.n);
            _mul_right_nmod_mat_entrywise(t, a, b);
            nmod_poly_mat_swap_entrywise(c, t);
            nmod_poly_mat_clear(t);
        }
        else
            _mul_right_nmod_mat_entrywise(c, a, b);
        flint_free(orders);
        return;
    }

    nmod_mat_init(al, D, a->c, b->mod.n);
    nmod_mat_init(cl, D, b->c, b->mod.n);

    nmod_poly_mat_linearize_rows(al, a, orders);
    nmod_mat_mul(cl, al, b);
    nmod_poly_mat_polynomialize_rows(c, cl, orders);

    nmod_mat_clear(cl);
    nmod_mat_clear(al);
    flint_free(orders);
}
