/*
    Copyright (C) 2026 Vincent Neiger, Gilles Villard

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
#include <flint/nmod_vec.h>
#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_extra.h"  /* for prototypes */
#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_interpolant.h"

int nmod_poly_mat_is_approximant_basis(const nmod_poly_mat_t appbas,
                                       const nmod_poly_mat_t pmat,
                                       slong order,
                                       const slong * shift,
                                       orientation_t orient)
{
    const slong rdim = pmat->r;
    const slong cdim = pmat->c;
    const ulong prime = pmat->modulus;

    if (orient != ROW_LOWER && orient != ROW_UPPER)
        flint_throw(FLINT_ERROR, "Exception (nmod_poly_mat_is_approximant_basis). Requested orientation not implemented.");

    /* check appbas is square with the right dimension */
    if (appbas->r != rdim || appbas->c != rdim)
        return 0;

    nmod_poly_mat_t residual;
    nmod_poly_t pol;
    nmod_mat_t CP0;

    nmod_poly_init(pol, prime);
    nmod_poly_mat_init(residual, rdim, cdim, prime);
    nmod_mat_init(CP0, rdim, rdim+cdim, prime);

    int success = 1;

    /* check appbas is shifted reduced */
    if (!nmod_poly_mat_is_ordered_weak_popov(appbas, shift, orient))
        success = 0;

    /* compute residual, check rows of appbas are approximants */
    nmod_poly_mat_multiply(residual, appbas, pmat);

    for (slong i = 0; i < rdim; i++)
    {
        for (slong j = 0; j < cdim; j++)
        {
            nmod_poly_set_trunc(pol, nmod_poly_mat_entry(residual, i, j), order);
            if (!nmod_poly_is_zero(pol))
                success = 0;
        }
    }

    /* check generation: follows ideas from Algorithm 1 in Giorgi-Neiger, ISSAC 2018 */

    /* generation, test 1: check determinant of appbas is lambda * x**D      *
     * since ordered weak Popov, deg(det(appbas)) is sum of diagonal degrees *
     */
    slong D = 0;
    for (slong i = 0; i < rdim; i++)
        D += nmod_poly_degree(nmod_poly_mat_entry(appbas, i, i));
    nmod_poly_mat_det(pol, appbas);
    if (nmod_poly_degree(pol) != D || !_nmod_vec_is_zero(pol->coeffs, D))
        success = 0;

    /* generation, test 2: check that [P(0)  C] has full rank *
     * where C = (appbas * pmat * X^{-order})  mod X          *
     * (coefficient "C" of degree order of the residual)      *
     **/
    for (slong i = 0; i < rdim; i++)
    {
        for (slong j = 0; j < rdim; j++)
        {
            ulong c = nmod_poly_get_coeff_ui(nmod_poly_mat_entry(appbas, i, j), 0);
            nmod_mat_set_entry(CP0, i, j, c);
        }
        for (slong j = 0; j < cdim; j++)
        {
            ulong c = nmod_poly_get_coeff_ui(nmod_poly_mat_entry(residual, i, j), order);
            nmod_mat_set_entry(CP0, i, rdim+j, c);
        }
    }

    slong rank = nmod_mat_rank(CP0);
    if (rank != rdim)
        success = 0;

    nmod_poly_clear(pol);
    nmod_poly_mat_clear(residual);
    nmod_mat_clear(CP0);

    return success;
}

/* sum over the distinct points v of rank(S_v), where S_v is the horizontal
 * concatenation of the E[k] such that pts[k] == v (each of them is m x n) */
static slong _sum_rank_stacked_per_point(const nmod_mat_struct * E,
                                         const ulong * pts, slong d,
                                         slong m, slong n, ulong prime)
{
    slong sum = 0;
    for (slong k = 0; k < d; k++)
    {
        /* skip the points already seen */
        slong j = 0;
        while (pts[j] != pts[k])
            j++;
        if (j < k)
            continue;

        slong mult = 0;
        for (j = k; j < d; j++)
            if (pts[j] == pts[k])
                mult++;

        nmod_mat_t stacked, window;
        nmod_mat_init(stacked, m, n * mult, prime);
        slong col = 0;
        for (j = k; j < d; j++)
            if (pts[j] == pts[k])
            {
                nmod_mat_window_init(window, stacked, 0, col, m, col + n);
                nmod_mat_set(window, E + j);
                nmod_mat_window_clear(window);
                col += n;
            }
        sum += nmod_mat_rank(stacked);
        nmod_mat_clear(stacked);
    }
    return sum;
}

/* Proof of the verification. Let K be the field of the coefficients. The
 * interpolants are the elements of the K[x]-module
 *     I = { p in K[x]^(1 x m)  |  p(pts[k]) * E[k] = 0 for 0 <= k < d }.
 * Let v range over the distinct points, and S_v be the horizontal concatenation
 * of the E[k] such that pts[k] == v. Then I is the kernel of the K-linear map
 *     f : K[x]^(1 x m) -> prod_v K^(1 x c_v),  p -> (p(v) * S_v)_v,
 * where c_v is the number of columns of S_v.
 *
 * (1) dim(K[x]^(1 x m) / I) = sum_v rank(S_v). This dimension is that of the
 * image of f. The points v are distinct, hence by Lagrange interpolation
 * (p(v))_v takes all the values in prod_v K^(1 x m). So the image of f is the
 * product of the row spaces of the matrices S_v.
 *
 * (2) I has a basis of m elements. If P is the m x m matrix whose rows are
 * these elements, then deg(det(P)) = dim(K[x]^(1 x m) / I). Indeed, the
 * multiples of prod_v (x - v) are in I, so I is a submodule of rank m of
 * K[x]^(1 x m), and the second claim follows from the Smith form of P.
 *
 * (3) Let B be an m x m nonsingular matrix whose rows are in I. Then B = U P
 * for some matrix U over K[x], and deg(det(B)) = deg(det(U)) + deg(det(P)).
 * The rows of B form a basis of I if and only if U is unimodular, that is,
 * deg(det(U)) = 0. By (1) and (2), this is equivalent to
 *     deg(det(B)) = sum_v rank(S_v).
 *
 * So it is enough to check that intbas is in shifted ordered weak Popov form
 * (hence nonsingular, and shift-minimal if it is a basis), that its rows are
 * in I, and that the degree of its determinant is the sum in (3). This is
 * exact: there is no random choice. */
int nmod_poly_mat_is_interpolant_basis(const nmod_poly_mat_t intbas,
                                       const ulong * pts,
                                       const nmod_mat_struct * E,
                                       slong d,
                                       const slong * shift,
                                       orientation_t orient)
{
    if (orient != ROW_LOWER && orient != ROW_UPPER)
        flint_throw(FLINT_ERROR, "Exception (nmod_poly_mat_is_interpolant_basis). Requested orientation not implemented.");

    /* check intbas is square with the right dimension */
    if (intbas->r != intbas->c || (d > 0 && intbas->r != E[0].r))
        return 0;

    const slong m = intbas->r;
    const slong n = (d > 0) ? E[0].c : 0;
    const ulong prime = intbas->modulus;

    int success = 1;

    /* check intbas is in shifted ordered weak Popov form */
    if (!nmod_poly_mat_is_ordered_weak_popov(intbas, shift, orient))
        success = 0;

    /* check rows of intbas are interpolants: intbas(pts[k]) * E[k] == 0 */
    nmod_mat_t Ik, prod;
    nmod_mat_init(Ik, m, m, prime);
    nmod_mat_init(prod, m, n, prime);
    for (slong k = 0; k < d; k++)
    {
        nmod_poly_mat_evaluate_nmod(Ik, intbas, pts[k]);
        nmod_mat_mul(prod, Ik, E + k);
        if (!nmod_mat_is_zero(prod))
            success = 0;
    }
    nmod_mat_clear(Ik);
    nmod_mat_clear(prod);

    /* D = sum of the diagonal degrees; since ordered weak Popov, this must be
     * deg(det(intbas)) (computing the determinant is only a safety net) */
    slong D = 0;
    for (slong i = 0; i < m; i++)
        D += nmod_poly_degree(nmod_poly_mat_entry(intbas, i, i));

    nmod_poly_t det;
    nmod_poly_init(det, prime);
    nmod_poly_mat_det(det, intbas);
    if (nmod_poly_degree(det) != D)
        success = 0;
    nmod_poly_clear(det);

    /* check generation, see (3) above */
    if (D != _sum_rank_stacked_per_point(E, pts, d, m, n, prime))
        success = 0;

    return success;
}


/* Whether the rows of mat generate K[x]^(1 x mat->c); mat is modified.
 *
 * They do if and only if any basis of their row space is unimodular. A weak
 * Popov form is reduced, and a reduced unimodular matrix is constant: so this
 * is the case if and only if the weak Popov form of mat has mat->c nonzero
 * rows, all of degree 0. The iterative algorithm is used, which does not rely
 * on kernel bases.
 *
 * TODO add more generally a (fast) function for testing row/column saturation
 */
static int _nmod_poly_mat_rows_generate_all(nmod_poly_mat_t mat)
{
    const slong n = mat->c;
    int res = 1;
    slong * pivind = FLINT_ARRAY_ALLOC(mat->r, slong);

    if (nmod_poly_mat_weak_popov_iter(mat, NULL, NULL, pivind, NULL, ROW_LOWER) != n)
        res = 0;

    for (slong i = 0; i < n && res; i++)
        for (slong j = 0; j < n && res; j++)
            if (nmod_poly_mat_entry(mat, i, j)->length > 1)
                res = 0;

    flint_free(pivind);
    return res;
}

/* Generation: when the rows of ker are in the left kernel of mat and their
 * number is the rank of this kernel, they form a basis of it if and only if
 * ker is left prime, that is, if and only if its columns generate the whole
 * space K[x]^(ker->r); similarly for right kernels, with rows and columns
 * exchanged. */
int nmod_poly_mat_is_kernel(const nmod_poly_mat_t ker,
                            const slong * shift,
                            const nmod_poly_mat_t mat,
                            poly_mat_form_t form,
                            orientation_t orient)
{
    if (orient == ROW_UPPER || orient == ROW_LOWER)
    {
        const slong rdim = mat->r;
        const slong cdim = mat->c;
        const ulong prime = mat->modulus;

        /* check kernel has the right column dimension */
        if (ker->c != rdim)
            return 0;

        nmod_poly_mat_t residual;
        nmod_poly_mat_init(residual, ker->r, cdim, prime);

        int success = 1;

        /* check rank */
        slong rk = nmod_poly_mat_rank(mat);
        if (ker->r != rdim - rk)
            success = 0;

        /* check kernel has the right form */
        if (!nmod_poly_mat_is_form(ker, form, shift, orient))
            success = 0;

        /* compute residual, check rows of ker are in the kernel */
        if (success)
            nmod_poly_mat_multiply(residual, ker, mat);
        if (success && !nmod_poly_mat_is_zero(residual))
            success = 0;

        /* check generation */
        if (success)
        {
            nmod_poly_mat_t tker;
            nmod_poly_mat_init(tker, ker->c, ker->r, prime);
            nmod_poly_mat_transpose(tker, ker);
            if (!_nmod_poly_mat_rows_generate_all(tker))
                success = 0;
            nmod_poly_mat_clear(tker);
        }

        nmod_poly_mat_clear(residual);

        return success;
    }

    if (orient == COL_UPPER || orient == COL_LOWER)
    {
        const slong rdim = mat->r;
        const slong cdim = mat->c;
        const ulong prime = mat->modulus;

        /* check kernel has the right row dimension */
        if (ker->r != cdim)
            return 0;

        nmod_poly_mat_t residual;
        nmod_poly_mat_init(residual, rdim, ker->c, prime);

        int success = 1;

        /* check rank */
        slong rk = nmod_poly_mat_rank(mat);
        if (ker->c != cdim - rk)
            success = 0;

        /* check kernel has the right form */
        if (!nmod_poly_mat_is_form(ker, form, shift, orient))
            success = 0;

        /* compute residual, check columns of ker are in the kernel */
        if (success)
            nmod_poly_mat_multiply(residual, mat, ker);
        if (success && !nmod_poly_mat_is_zero(residual))
            success = 0;

        /* check generation */
        if (success)
        {
            nmod_poly_mat_t cker;
            nmod_poly_mat_init_set(cker, ker);
            if (!_nmod_poly_mat_rows_generate_all(cker))
                success = 0;
            nmod_poly_mat_clear(cker);
        }

        nmod_poly_mat_clear(residual);

        return success;
    }

    flint_throw(FLINT_ERROR, "Exception (nmod_poly_mat_is_kernel). Requested orientation not implemented.");
}
