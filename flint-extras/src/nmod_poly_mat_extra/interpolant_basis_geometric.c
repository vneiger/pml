/*
    Copyright (C) 2026 Gilles Villard
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod.h>

#include "nmod_extra.h"
#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_interpolant.h"
#include "nmod_mat_poly.h"
#include "nmod_poly_mat_utils.h"
#include "impl.h"  /* for _nmod_poly_mat_evaluate_geometric and the Krylov leaf */

/* Block b holds the points z_b q^t, z_b = z q^(b s), for 0 <= t < s_b, where
   s_b = min(s, npts - b s). For each entry of E, the s_b values of block b
   are interpolated at 1, q, ..., q^(s_b - 1) and the variable is scaled by
   1 / z_b: F_b(x) = f(x / z_b) takes these values at the points of the block.
   Then T_b = P F_b takes the values P(z_b q^t) E[b s + t]. The blocks are
   processed by groups, each with one product P [F_b | F_(b+1) | ...]. */
void _nmod_poly_mat_evaluate_mul_geometric_blocks(nmod_mat_struct * R,
                                                  const nmod_poly_mat_t P,
                                                  const nmod_mat_struct * E,
                                                  ulong z, ulong r,
                                                  slong npts, slong s)
{
    const slong m = P->r, k = P->c;
    const slong n = (npts > 0) ? E[0].c : 0;
    const slong len = nmod_poly_mat_max_length(P);
    slong nb, g, b0;
    ulong qs, iqs, zb, izb;
    nmod_t mod;
    nmod_geometric_progression_t Gi, Ge;
    nn_ptr vals, ipow;

    if (npts <= 0 || m == 0 || n == 0)
        return;

    if (len == 0)
    {
        for (slong i = 0; i < npts; i++)
            nmod_mat_zero(R + i);
        return;
    }

    FLINT_ASSERT(s >= 1);
    s = FLINT_MIN(s, npts);
    nb = (npts + s - 1) / s;
    /* blocks per product: about 2 max(m, k) columns for F, at least one block */
    g = FLINT_MAX(1, 2 * FLINT_MAX(m, k) / n);

    nmod_init(&mod, P->modulus);
    /* interpolation at s points (its precomputation inverts q^i - 1 for
       0 < i < Gi->len), evaluation of polynomials of length len + s - 1 at
       s points (Ge->len must be at least that length) */
    _nmod_geometric_progression_init_function(Gi, r, s, mod, UWORD(2));
    _nmod_geometric_progression_init_fft(Gi, 0, s, 0);
    _nmod_geometric_progression_init_function(Ge, r, len + s - 1, mod, UWORD(1));
    _nmod_geometric_progression_init_fft(Ge, len + s - 1, 0, 0);

    qs = nmod_pow_ui(nmod_mul(r, r, mod), s, mod);
    iqs = nmod_inv(qs, mod);
    zb = z;
    izb = nmod_inv(z, mod);

    vals = _nmod_vec_init(m * n * s);
    ipow = _nmod_vec_init(s);

    for (b0 = 0; b0 < nb; b0 += g)
    {
        const slong gb = FLINT_MIN(g, nb - b0);
        nmod_poly_mat_t F, T, W;

        nmod_poly_mat_init(F, k, n * gb, mod.n);
        nmod_poly_mat_init(T, m, n * gb, mod.n);

        for (slong b = 0; b < gb; b++)
        {
            const slong i0 = (b0 + b) * s;
            const slong sb = FLINT_MIN(s, npts - i0);

            ipow[0] = 1;
            for (slong t = 1; t < sb; t++)
                ipow[t] = nmod_mul(ipow[t - 1], izb, mod);

            for (slong i = 0; i < k; i++)
                for (slong j = 0; j < n; j++)
                {
                    nmod_poly_struct * f = nmod_poly_mat_entry(F, i, b * n + j);
                    for (slong t = 0; t < sb; t++)
                        vals[t] = nmod_mat_entry(E + (i0 + t), i, j);
                    nmod_poly_fit_length(f, sb);
                    _nmod_poly_interpolate_geometric_nmod_vec_fast_precomp(f->coeffs, vals, Gi, sb, mod);
                    _nmod_vec_mul(f->coeffs, f->coeffs, ipow, sb, mod);
                    _nmod_poly_set_length(f, sb);
                    _nmod_poly_normalise(f);
                }

            izb = nmod_mul(izb, iqs, mod);
        }

        nmod_poly_mat_multiply(T, P, F);
        nmod_poly_mat_clear(F);

        for (slong b = 0; b < gb; b++)
        {
            const slong i0 = (b0 + b) * s;
            const slong sb = FLINT_MIN(s, npts - i0);

            /* vals[(i n + j) sb + t] = T_b[i, j](zb q^t) */
            nmod_poly_mat_window_init(W, T, 0, b * n, m, (b + 1) * n);
            _nmod_poly_mat_evaluate_geometric(vals, W, zb, Ge, sb);
            nmod_poly_mat_window_clear(W);

            for (slong i = 0; i < m; i++)
                for (slong j = 0; j < n; j++)
                    for (slong t = 0; t < sb; t++)
                        nmod_mat_entry(R + (i0 + t), i, j) = vals[(i * n + j) * sb + t];

            zb = nmod_mul(zb, qs, mod);
        }

        nmod_poly_mat_clear(T);
    }

    _nmod_vec_clear(vals);
    _nmod_vec_clear(ipow);
    nmod_geometric_progression_clear(Gi);
    nmod_geometric_progression_clear(Ge);
}

/* Same D&C shape as nmod_poly_mat_pmintbasis (interpolant_basis.c), but
   points are rho_start * rho^k (k=0..d-1), rho = r^2, using one shared,
   already-built G (see nmod_poly_mat_pmintbasis_geometric below).
   rho_start is passed down as a single field element rather than an
   index, so no point array needs to be materialized except at the base
   case. rho_order = min(order of rho, number of points of the top call):
   the residual by blocks needs s <= rho_order, so that the s points of a
   block are pairwise distinct. */
static void _pmintbasis_geometric_rec(nmod_poly_mat_t intbas,
                                      slong * shift,
                                      const nmod_mat_struct * E,
                                      slong n,
                                      ulong r,
                                      ulong rho_start,
                                      slong d,
                                      nmod_t mod,
                                      const nmod_geometric_progression_t G,
                                      slong rho_order,
                                      double krylov_cutoff,
                                      slong thres)
{
    ulong rho = nmod_mul(r, r, mod);
    const slong m = intbas->r;

    /* Krylov leaf: replaces the subtree below this node */
    if (_nmod_poly_mat_krylov_wanted(m, n, n * d, krylov_cutoff))
    {
        ulong * pts = (ulong *) flint_malloc(d * sizeof(ulong));
        ulong cur = rho_start;
        for (slong k = 0; k < d; k++)
        {
            pts[k] = cur;
            cur = nmod_mul(cur, rho, mod);
        }
        _nmod_poly_mat_pmintbasis_krylov_leaf(intbas, shift, pts, E, d);
        flint_free(pts);
        return;
    }

    if (d <= thres)
    {
        ulong * pts = (ulong *) flint_malloc(d * sizeof(ulong));
        ulong cur = rho_start;
        for (slong k = 0; k < d; k++)
        {
            pts[k] = cur;
            cur = nmod_mul(cur, rho, mod);
        }
        nmod_poly_mat_mintbasis(intbas, shift, pts, E, d);
        flint_free(pts);
        return;
    }

    const slong d1 = (d + 1) / 2;
    const slong d2 = d - d1;

    /* No truncated copy of E needed for the first half -- E may be longer
       than d1, extra entries simply unused. */
    nmod_poly_mat_t P1;
    nmod_poly_mat_init(P1, m, m, intbas->modulus);
    _pmintbasis_geometric_rec(P1, shift, E, n, r, rho_start, d1, mod, G, rho_order, krylov_cutoff, thres);

     /* R_i = P1(zeta*rho^i) * E_{d1+i}, i=0..d2-1, zeta = rho_start*rho^d1
       (the absolute start of the second half's points). Evaluating P1's
       entries at zeta*rho^i is done by rescaling each entry's coefficient
       k by zeta^k (Q(x) := entry(zeta*x)) and then evaluating the rescaled
       polynomial at the *first* d2 points of the shared G -- no offset
       handling needed inside G itself (see _nmod_poly_mat_evaluate_geometric).
       P1vals[(i*m + j)*d2 + idx] = P1[i][j](zeta*rho^idx). */
    ulong zeta = nmod_mul(rho_start, nmod_pow_ui(rho, d1, mod), mod);

    /* a row of an order-d1 interpolant basis can have degree up to d1
       (length up to d1+1): the trivial witness M(x)*e_i, where M is the
       degree-d1 polynomial vanishing at all d1 points, is always a valid
       (if non-minimal) solution, so minimality never needs to exceed this
       -- same role X^d1*e_i plays for approximants, just a different
       degree-d1 witness since X^d1 alone isn't in the interpolant module
       (evaluation doesn't vanish automatically the way truncation does).
       In particular, the entries of P1 are not longer than G->len, as
       _nmod_poly_mat_evaluate_geometric requires. */
    /* The residual, by the first method that applies (rules in impl.h):
       - by blocks of s consecutive points, if
         _nmod_poly_mat_pmintbasis_geometric_block_length gives s > 0 and
         s <= rho_order;
       - from the coefficients of P1, if its degree is small
         (_nmod_poly_mat_evaluate_mul_columns_wanted_geometric), as in
         pmintbasis;
       - by evaluating all the entries of P1 at the d2 points.
       For the first two, the R_i are windows of Rcat = [R_0 | ... | R_{d2-1}]. */
    nmod_mat_struct * R = (nmod_mat_struct *) flint_malloc(FLINT_MAX(d2, 1) * sizeof(nmod_mat_struct));
    nmod_mat_t Rcat;
    const slong deg1 = nmod_poly_mat_degree(P1);
    slong s = _nmod_poly_mat_pmintbasis_geometric_block_length(m, n, deg1, d2,
                                                                intbas->modulus);
    if (s > rho_order)
        s = 0;
    const int coeffs = (s == 0)
        && _nmod_poly_mat_evaluate_mul_columns_wanted_geometric(m, n, deg1, intbas->modulus);
    const int windows = (s > 0 || coeffs);
    if (s > 0)
    {
        nmod_mat_init(Rcat, m, n * d2, intbas->modulus);
        for (slong idx = 0; idx < d2; idx++)
            nmod_mat_window_init(R + idx, Rcat, 0, idx * n, m, (idx + 1) * n);
        _nmod_poly_mat_evaluate_mul_geometric_blocks(R, P1, E + d1, zeta, r, d2, s);
    }
    else if (coeffs)
    {
        nmod_mat_t Ecat, W;
        nn_ptr cpts = _nmod_vec_init(FLINT_MAX(n * d2, 1));
        ulong cur = zeta;
        nmod_mat_init(Ecat, m, n * d2, intbas->modulus);
        nmod_mat_init(Rcat, m, n * d2, intbas->modulus);
        for (slong idx = 0; idx < d2; idx++)
        {
            nmod_mat_window_init(W, Ecat, 0, idx * n, m, (idx + 1) * n);
            nmod_mat_set(W, E + (d1 + idx));
            nmod_mat_window_clear(W);
            for (slong j = 0; j < n; j++)
                cpts[idx * n + j] = cur;
            cur = nmod_mul(cur, rho, mod);
        }
        _nmod_poly_mat_evaluate_mul_columns(Rcat, P1, Ecat, cpts);
        for (slong idx = 0; idx < d2; idx++)
            nmod_mat_window_init(R + idx, Rcat, 0, idx * n, m, (idx + 1) * n);
        nmod_mat_clear(Ecat);
        _nmod_vec_clear(cpts);
    }
    else
    {
        ulong * P1vals = (ulong *) flint_malloc(m * m * d2 * sizeof(ulong));
        _nmod_poly_mat_evaluate_geometric(P1vals, P1, zeta, G, d2);

        /* R, the "new E" for the second half's recursive call, is a plain
           array too -- nmod_mat_mul writes each R_i directly. */
        nmod_mat_t evalP1;
        nmod_mat_init(evalP1, m, m, intbas->modulus);
        for (slong idx = 0; idx < d2; idx++)
        {
            for (slong i = 0; i < m; i++)
                for (slong j = 0; j < m; j++)
                    nmod_mat_entry(evalP1, i, j) = P1vals[(i * m + j) * d2 + idx];
            nmod_mat_init(R + idx, m, n, intbas->modulus);
            nmod_mat_mul(R + idx, evalP1, E + (d1 + idx));
        }
        nmod_mat_clear(evalP1);
        flint_free(P1vals);
    }

    nmod_poly_mat_t P2;
    nmod_poly_mat_init(P2, m, m, intbas->modulus);
    _pmintbasis_geometric_rec(P2, shift, R, n, r, zeta, d2, mod, G, rho_order, krylov_cutoff, thres);
    for (slong idx = 0; idx < d2; idx++)
    {
        if (windows)
            nmod_mat_window_clear(R + idx);
        else
            nmod_mat_clear(R + idx);
    }
    if (windows)
        nmod_mat_clear(Rcat);
    flint_free(R);

    nmod_poly_mat_multiply(intbas, P2, P1);

    nmod_poly_mat_clear(P1);
    nmod_poly_mat_clear(P2);
}

void _nmod_poly_mat_pmintbasis_geometric(nmod_poly_mat_t intbas,
                                         slong * shift,
                                         ulong * pts,
                                         const nmod_mat_struct * E,
                                         ulong r,
                                         slong d,
                                         double krylov_cutoff,
                                         slong thres)
{
    FLINT_ASSERT(d >= 0);

    /* no point: the identity, shift unchanged, E and r not read, pts not
       written (as for pmintbasis; the recursion never creates such a node,
       see the assertion on thres) */
    if (d <= 0)
    {
        nmod_poly_mat_one(intbas);
        return;
    }

    const slong n = E[0].c;

    nmod_t mod;
    nmod_init(&mod, intbas->modulus);

    if (pts)
    {
        ulong rho = nmod_mul(r, r, mod);
        ulong cur = 1;
        for (slong k = 0; k < d; k++)
        {
            pts[k] = cur;
            cur = nmod_mul(cur, rho, mod);
        }
    }

    /* no column: no condition, whatever r */
    if (n == 0)
    {
        nmod_poly_mat_one(intbas);
        return;
    }

    FLINT_ASSERT(thres >= 1);

    if (r == 0)
    flint_throw(FLINT_ERROR,
                "Exception (nmod_poly_mat_pmintbasis_geometric). "
                "r must be nonzero (r=0 degenerates FLINT's geometric-"
                "progression setup, which computes 1/r unconditionally).\n");

    nmod_geometric_progression_t G;
    _nmod_geometric_progression_init_function(G, r, d, mod, 1); /* 1 = evaluation only */

    /* rho_order = min(order of rho = r^2, d), see _pmintbasis_geometric_rec */
    slong rho_order = 1;
    {
        const ulong rho = nmod_mul(r, r, mod);
        ulong c = rho;
        while (rho_order < d && c != 1)
        {
            c = nmod_mul(c, rho, mod);
            rho_order++;
        }
    }

    _pmintbasis_geometric_rec(intbas, shift, E, n, r, 1, d, mod, G, rho_order, krylov_cutoff, thres);

    nmod_geometric_progression_clear(G);
}

void nmod_poly_mat_pmintbasis_geometric(nmod_poly_mat_t intbas,
                                        slong * shift,
                                        ulong * pts,
                                        const nmod_mat_struct * E,
                                        ulong r,
                                        slong d)
{
    /* d = 0: E, which may be NULL, is not read (identity) */
    _nmod_poly_mat_pmintbasis_geometric(intbas, shift, pts, E, r, d,
                                        _nmod_poly_mat_pmbasis_krylov_cutoff(intbas->r),
                                        (d > 0) ? _nmod_poly_mat_pmintbasis_geometric_threshold(intbas->r, E[0].c,
                                                                                                intbas->modulus) : 1);
}

/** Targets the pairwise distinct points case.    
 * 
 * Tries `nmod_find_root` (`nmod_extra.h`) first, rather than going
 * straight to `n_primitive_root_prime`, the algorithm only needs an 
 * element of multiplicative order order at least 2d−1, so that 
 *  rho = r^2 has order at least d and the d points 
 * are distinct; 
 * TO SEE: nmod_find_root(2*d) is documented to return order at least 2d, 
 * which suffices. 
 * 
 * Passing `2*d-1` would already suffice; `2*d` is used both for one unit
 * of margin and because `nmod_find_root` then returns 0 exactly when
 * `p <= 2*d+1`, that is, exactly when the precondition `p > 2*d+1` fails 
 *  (one unit of margin is kept too). 
 * `2*d`also matches the 2*len convention used by mul_geometric.c and mulmid.c.
 * */
void nmod_poly_mat_pmintbasis_geometric_auto(nmod_poly_mat_t intbas,
                                             slong * shift,
                                             ulong * pts,
                                             const nmod_mat_struct * E,
                                             slong d)
{
    FLINT_ASSERT(d >= 0);

    /** With the best possible r (a primitive root), rho = r^2 has 
     * order (p-1)/2, so d distinct points exist iff (p-1)/2 >= d, 
     * i.e. p >= 2*d+1; we require the documented p > 2*d+1.
     * Not needed without point or column: r is then only used for pts. */
    if (d > 0 && E[0].c > 0 && intbas->modulus <= (ulong) (2 * d + 1))
        flint_throw(FLINT_ERROR,
                    "Exception (nmod_poly_mat_pmintbasis_geometric_auto). "
                    "Modulus %wu too small for d = %wd points "
                    "(requires p > 2*d+1 = %wd).\n",
                    intbas->modulus, d, 2 * d + 1);

    nmod_t mod;
    nmod_init(&mod, intbas->modulus);

    ulong r = nmod_find_root(2 * d, mod);
    
    // if (r == 0)                     /* not reachable under the check above:
    //                                    find_root(2*d) returns 0 iff p <= 2*d+1.
    //                                    Kept as a potential guard in case the check or the
    //                                    argument is ever changed independently. */
    //     r = n_primitive_root_prime(mod.n);

    nmod_poly_mat_pmintbasis_geometric(intbas, shift, pts, E, r, d);
}

