/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include "nmod_poly_mat_utils.h"
#include "nmod_poly_mat_relation_basis.h"
#include "nmod_poly_mat_approximant.h"
#include "nmod_poly_mat_interpolant.h"

/*
    The three functions below form the m x D matrix V, D = sum of the
    orders, whose block b of columns holds the first orders[b] coefficients
    of column b of F (or of its expansion at the point pts[b]), and compute
    the kernel of the Krylov matrix of V with respect to the Jordan matrix
    with blocks (pts[b], orders[b]) (JNSV 2017, Section 1.2): for such a
    block, the product p * v of a polynomial p by the coefficient vector v
    of a polynomial f is the coefficient vector of p(x + pts[b]) f mod
    x^orders[b].
*/

void
nmod_poly_mat_approximant_basis_krylov(nmod_poly_mat_t P,
        const nmod_poly_mat_t F, const slong * orders, const slong * shift)
{
    slong m = F->r, n = F->c, j, D, nb;
    slong * sizes;
    nmod_mat_t V;

    if (P->r != m || P->c != m)
        flint_throw(FLINT_ERROR, "nmod_poly_mat_approximant_basis_krylov: P must be F->r x F->r\n");

    D = 0;
    for (j = 0; j < n; j++)
    {
        if (orders[j] < 0)
            flint_throw(FLINT_ERROR, "nmod_poly_mat_approximant_basis_krylov: negative order\n");
        D += orders[j];
    }

    sizes = flint_malloc((n + 1) * sizeof(slong));
    nmod_mat_init(V, m, D, nmod_poly_mat_modulus(F));
    nmod_poly_mat_linearize_columns(V, F, orders);

    nb = 0;
    for (j = 0; j < n; j++)
        if (orders[j] > 0)
            sizes[nb++] = orders[j];

    if (!nmod_poly_mat_krylov_kernel_basis_jordan(P, V, NULL, sizes, nb,
                                                  shift, NULL))
        flint_throw(FLINT_ERROR, "nmod_poly_mat_approximant_basis_krylov: unexpected failure\n");

    nmod_mat_clear(V);
    flint_free(sizes);
}

void
nmod_poly_mat_interpolant_basis_krylov(nmod_poly_mat_t P, const nmod_mat_t V,
        nn_srcptr pts, const slong * shift)
{
    if (P->r != V->r || P->c != V->r)
        flint_throw(FLINT_ERROR, "nmod_poly_mat_interpolant_basis_krylov: P must be V->r x V->r\n");

    if (!nmod_poly_mat_krylov_kernel_basis_jordan(P, V, pts, NULL, V->c,
                                                  shift, NULL))
        flint_throw(FLINT_ERROR, "nmod_poly_mat_interpolant_basis_krylov: unexpected failure\n");
}

void
nmod_poly_mat_mpade_basis_krylov(nmod_poly_mat_t P, const nmod_poly_mat_t F,
        nn_srcptr pts, const slong * orders, const slong * shift)
{
    slong m = F->r, n = F->c, i, j, D, nb, off;
    slong * sizes;
    nn_ptr eig;
    nmod_mat_t V;
    nmod_t mod;
    nmod_poly_t mon, g;

    if (P->r != m || P->c != m)
        flint_throw(FLINT_ERROR, "nmod_poly_mat_mpade_basis_krylov: P must be F->r x F->r\n");

    nmod_init(&mod, nmod_poly_mat_modulus(F));

    D = 0;
    for (j = 0; j < n; j++)
    {
        if (orders[j] < 0)
            flint_throw(FLINT_ERROR, "nmod_poly_mat_mpade_basis_krylov: negative order\n");
        D += orders[j];
    }

    sizes = flint_malloc((n + 1) * sizeof(slong));
    eig = _nmod_vec_init(n + 1);
    nmod_mat_init(V, m, D, mod.n);
    nmod_poly_init_mod(mon, mod);
    nmod_poly_init_mod(g, mod);

    nb = 0;
    off = 0;
    for (j = 0; j < n; j++)
    {
        if (orders[j] == 0)
            continue;

        NMOD_RED(eig[nb], pts[j], mod);

        /* mon = (x - pts[j])^orders[j] */
        nmod_poly_zero(mon);
        nmod_poly_set_coeff_ui(mon, 1, 1);
        nmod_poly_set_coeff_ui(mon, 0, nmod_neg(eig[nb], mod));
        nmod_poly_pow(mon, mon, orders[j]);

        /* coefficients of f(x + pts[j]) mod x^orders[j] */
        for (i = 0; i < m; i++)
        {
            const nmod_poly_struct * f = nmod_poly_mat_entry(F, i, j);

            if (eig[nb] == 0)
                nmod_poly_set_trunc(g, f, orders[j]);
            else
            {
                nmod_poly_rem(g, f, mon);
                nmod_poly_taylor_shift(g, g, eig[nb]);
            }
            _nmod_vec_set(nmod_mat_entry_ptr(V, i, off), g->coeffs, g->length);
        }

        sizes[nb++] = orders[j];
        off += orders[j];
    }

    if (!nmod_poly_mat_krylov_kernel_basis_jordan(P, V, eig, sizes, nb,
                                                  shift, NULL))
        flint_throw(FLINT_ERROR, "nmod_poly_mat_mpade_basis_krylov: unexpected failure\n");

    nmod_mat_clear(V);
    nmod_poly_clear(mon);
    nmod_poly_clear(g);
    _nmod_vec_clear(eig);
    flint_free(sizes);
}
