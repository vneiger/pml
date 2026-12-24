/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/flint.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/profiler.h>

#include "nmod_poly_mat_approximant.h"
#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_linsolve.h"
#include "nmod_poly_mat_utils.h"
#include "nmod_poly_mat_relation_basis.h"

#include "impl.h"  /* for the clamp, _nmod_poly_is_monomial, the Krylov leaves of pmbasis */

/* Congruence denominator bases via duality, see nmod_poly_mat_relation_basis.h.
 *
 * Notation: F is m x n, moduli f_j = moduli[j] of degree d_j, dmax =
 * max(d_j), bounds dden (length m, tau = max(dden)) and dnum (length n); a
 * solution p (1 x m) has numerators q (1 x n), quotients u (1 x n) and
 * completion [q | p] (numerators first), with shift -(dnum | dden); P is the
 * solution basis; B = B2 B1 is the dual approximant basis; i indexes the
 * rows of F (denominators), j its columns (moduli, numerators).
 *
 * Simultaneous Hermite-Pade approximation via duality, [RS21, Sec. 3 and
 * Algo. 2], transposed to PML's conventions (left approximants, rows are
 * basis elements, ROW_LOWER pivots).
 *
 * Primal problem. The unknowns are ordered (q | p | u), dim = 2n + m, and
 *          [  I_n    ]
 *      K = [  -F     ]   (dim x n),  shat = (dnum | dden | tau, ..., tau),  D = tau + dmax.
 *          [ diag(f) ]
 * The rows of negative (-shat)-degree of a (-shat)-ordered weak Popov
 * (ROW_LOWER) left approximant basis X of K at order D form the sought
 * solution basis (columns p), with pivot index < n + m [RS21, Thm. 2.7],
 * [KN26, Lem. on the kernel of the matrix called G there, with tau in the
 * shift and orders tau + d_j].
 *
 * Duality [RS21, Lem. 3.1-3.3, Prop. 3.4, Thm. 3.10]. With Khat = [K | x^D
 * E], where E selects the columns p and u, one has x^D Khat^{-1} =
 *          [ x^D I_n   0     0  ]
 *          [    F     I_m    0  ]
 *          [ -diag(f)  0    I_n ]
 * so that, transposing RS21's right approximants into left ones, if B is a
 * shat-reduced left approximant basis at order D of the dim x (m + n) matrix
 *          [ F^T  -diag(f) ]   rows q
 *    A^T = [ I_m     0     ]   rows p
 *          [  0     I_n    ]   rows u
 * then X = x^D B^{-T} is a (-shat)-reduced left approximant basis of K at
 * order D. Writing eta = rdeg_shat(B): rdeg_{-shat}(X) = D - eta, and the
 * (-shat)-leading matrix of X is exactly lm_shat(B)^{-T} (from x^{eta - D} X
 * x^{-shat} (x^{-eta} B x^{shat})^T = I, expanded at infinity). Hence X is
 * (-shat)-ordered weak Popov in the ROW_LOWER sense (lower triangular
 * leading matrix) if and only if B is shat-ordered weak Popov in the
 * ROW_UPPER sense (upper triangular leading matrix).
 *
 * Reversed ordering. PML computes ROW_LOWER forms, and ROW_UPPER is obtained
 * by reversing both rows and columns. So all computations below are done
 * with the dual unknowns in reversed order: the index r in 0..dim-1 stands
 * for the natural index dim-1-r, that is,
 *      u_j at n-1-j,   p_i at n+m-1-i,   q_j at 2n+m-1-j
 * (power moduli, no u: p_i at m-1-i, q_j at n+m-1-j). The bases computed
 * are ROW_LOWER ordered weak Popov, Popov for B2, for the reversed shift; in
 * the natural ordering, they are ROW_UPPER.
 *
 * B = B2 B1 [RS21, Lem. 2.4, Lem. 3.11]. The columns of A^T split as [A2 |
 * A1], with A1 the u-columns [-diag(f); 0; I_n]: a basis B1 of A1 is the
 * identity on the p rows, and on rows (u_j, q_j) a 2 x 2 basis H_j of the
 * column [1; -f_j] (reversed order) with shift (tau, dnum[j]) at order D.
 * The residual B1 A2 mod x^D has rows p = I_m and, on the rows (u_j, q_j),
 * the products H_j[:, q_j] * F[:, j]^T mod x^D. With h = rdeg_shat(B1), B2
 * is the h-Popov approximant basis of this residual G ((2n + m) x m) at
 * order D, and eta = rdeg_h(B2). By the predictable pivot property, B2 B1 is
 * ordered weak Popov.
 *
 * Extracting the solutions. B1 is the identity on the p rows and columns,
 * hence the p columns of X = x^D B1^{-T} B2^{-T} are the transposes of the p
 * rows of x^D B2^{-1}: with Y = E_p^T x^D B2^{-1} (m x dim), X[k, p_i] =
 * Y[i, k]. The negative rows of X are the k with eta_k > D (in natural
 * order: reversed indices in decreasing order); their degree is D - eta_k
 * and their pivot index k.
 *
 * Computing Y [RS21, Thm. 3.5, Lem. 3.6-3.9], with the expansion at infinity
 * instead of the expansion at x = 1 of RS21.
 * - B2 is Popov, so its column r has degree c_r = deg(B2[r,r]), the
 *   diagonal entry is monic and has larger degree than the rest of the
 *   column: B2 is column reduced, with column leading matrix the identity;
 *   also, sum(c) = deg(det(B2)) <= m D.
 * - Columns with c_r = 0 are unit vectors: with Z = {r : c_r = 0} and C its
 *   complement, B2[C, Z] = 0, B2[Z, Z] = I, and from Y B2 = x^D E_p^T:
 *   Y[:, Z] = x^D E_p^T[:, Z], and Y[:, C] = x^D W R^{-1} with R = B2[C, C],
 *   W[i, :] = e_{p_i} if p_i is in C, and W[i, :] = -B2[p_i, C] if p_i is
 *   in Z.
 * - Expansion at infinity: R = Rrev(1/x) x^c with Rrev = column reversal of
 *   R with respect to c, Rrev(0) = column leading matrix of R (the
 *   identity). Since x^D B2^{-1} has degree at most D, Y[:, C] is the
 *   reversal at degree D of the power series solution, at precision D + 1,
 *   of Yrev Rrev = Wrev, where Wrev is the column reversal of W with respect
 *   to c (a polynomial matrix: deg(W[:, r]) < c_r by the Popov property).
 * - Partial linearization [Gupta, Sarkar, Storjohann, Valeriote 2012], so
 *   that the system has degree about the average delta = ceil(sum(c) / |C|)
 *   instead of max(c): see _dual_solve below.
 */

/*------------------------------------------------------------*/
/* helpers                                                    */
/*------------------------------------------------------------*/

/* timings (microseconds, wall clock), for profiles */
static void
_dual_timer_start(timeit_t timer, const slong * timings)
{
    if (timings)
        timeit_start_us(timer);
}

static void
_dual_timer_stop(timeit_t timer, slong * timings, slong k)
{
    if (timings)
    {
        timeit_stop_us(timer);
        timings[k] += timer->wall;
    }
}

/*------------------------------------------------------------*/
/* the Popov basis B2                                         */
/*------------------------------------------------------------*/

/* Sets B2 to the h-Popov approximant basis (ROW_LOWER) of G (dim x m) at
 * order D, and eta to its h-row degree, where the row denrow[i] of G is the
 * unit vector e_i, for 0 <= i < m.
 *
 * The shift h may be far from uniform: in the general case, the p rows have
 * shift dden[i] while the other rows have shift about tau + D/2, and the
 * pivot degrees of the p rows are then about D/2, those of the other rows
 * being small (their sum is m D). PML's approximant bases (pmbasis) cost
 * about dim^omega times the largest of these degrees. Instead, the p rows
 * are expanded (partial linearization of the output), which is valid thanks
 * to a lower bound on their pivot degrees:
 *
 * Lower bound. Let pi_r be the h-pivot degree of the row r of B2 (the
 * degree of B2[r,r]). For a p row r, if h_r + pi_r < h_s for all the other
 * rows s, then the row r of B2 is zero outside the p rows (an entry at s
 * has h-degree at most h_r + pi_r); since G is the identity on the p rows,
 * this row times G is its restriction to the p columns, which must be zero
 * modulo x^D, so pi_r >= D. Hence pi_r >= L_r = min(D, hmin - h_r), where
 * hmin is the minimum of h outside the p rows.
 *
 * Expansion. Choose delta > 0 and e_r = floor(L_r / delta) for the p rows
 * (e_r = 0 for the other rows). The row r is replaced by e_r + 1 rows (r,
 * e_r), ..., (r, 1), (r, 0), in this order, with rows x^(k delta) G[r,:] mod
 * x^D and shifts h_r + k delta; a vector v of the expanded problem is
 * compressed into v_r = sum_k x^(k delta) v_(r,k). Let B2 be the h-Popov
 * basis, with pivot degrees pi. Then the expanded module (the approximant
 * module of the expanded matrix) is generated by the lifts of the rows of B2
 * (row r of B2 cut into the pieces of degree < delta for k < e_r, the top
 * piece k = e_r holding the rest) and by the relations x^delta e_(r,k) -
 * e_(r,k+1), k < e_r. Since e_r delta <= pi_r, the lift of row r has its
 * pivot at (r, e_r), with pivot degree pi_r - e_r delta, and the relation has
 * its pivot at (r, k) (rightmost entry of largest shifted degree), with
 * pivot degree delta: these vectors form a weak Popov basis of the expanded
 * module. Its Popov basis has the same pivot degrees, so that the
 * compression of its rows whose pivots are at the positions (r, e_r) is in
 * h-ordered weak Popov form with pivot degrees pi: this is a basis of the
 * module, and it is h-Popov (the pieces k < e_r in a column (r, k) have
 * degree < delta, being reduced by the relations, and the top piece has
 * degree < pi_r - e_r delta). So this compression is B2, whatever the
 * genericity of the input: the expansion only needs the lower bound.
 *
 * With delta about the average of the pivot degrees after expansion, max((m
 * D - sum(L)) / dim, sum(L) / dim), the expanded problem has fewer than 2
 * dim rows and balanced degrees.
 *
 * There is no expansion (one call to nmod_poly_mat_approximant_basis) when
 * no row would be expanded (e.g. for power moduli, where the shifts are
 * balanced), and if expand is 0. If expand is 1 (the default), there is no
 * expansion either when the problem is small enough for pmbasis to compute
 * it directly by linear algebra on a Krylov matrix (whose cost does not
 * depend on the shift), and when a rough cost model predicts no gain. The
 * expansion reduces the degree of the bases in pmbasis from about max(L) to
 * about delta, but it increases the dimension from dim to dimhat = dim +
 * sum(e), also in the computation of the residuals, whose cost does not
 * depend on the shift. Counting dim^3 deg for the products of bases and
 * dim^2 m D for the residuals, the expansion is done if
 *      dimhat^3 delta + dimhat^2 m D <= dim^3 max(L) + dim^2 m D.
 * Measured (30-bit prime, common modulus, m = 1, 2, 4, dim = 9 to 132, D =
 * 100 to 2000, see p-congruence_denom_basis): when this rule expands, the
 * expansion is 1.2 to 6 times faster; when it does not, it would be up to 4
 * times slower, except in two small cases (m = 1, dim = 9, D = 462, and m =
 * 4, dim = 36, D = 117) where it would be about 1.5 times faster. If expand
 * is 2, the rows are expanded whenever some e_r is positive (for tests). */
static void
_dual_popov_basis(nmod_poly_mat_t B2, slong * eta, const nmod_poly_mat_t G,
                  const slong * h, const slong * denrow, slong D, int expand)
{
    const slong dim = G->r, m = G->c;
    const ulong prime = G->modulus;
    slong hmin = WORD_MAX, sumL = 0, maxL = 0, delta = 1, E = 0, dimhat;
    slong * orders;
    slong * e;
    int * isden;

    orders = FLINT_ARRAY_ALLOC(m, slong);
    for (slong i = 0; i < m; i++)
        orders[i] = D;

    e = FLINT_ARRAY_ALLOC(dim, slong);
    isden = FLINT_ARRAY_ALLOC(dim, int);
    for (slong r = 0; r < dim; r++)
    {
        e[r] = 0;
        isden[r] = 0;
    }
    for (slong i = 0; i < m; i++)
        isden[denrow[i]] = 1;
    for (slong r = 0; r < dim; r++)
        if (!isden[r])
            hmin = FLINT_MIN(hmin, h[r]);

    if (expand && hmin != WORD_MAX && D > 0
        && (expand == 2 || !_nmod_poly_mat_krylov_wanted(dim, m, m * D, _nmod_poly_mat_pmbasis_krylov_cutoff(dim))))
    {
        /* lower bounds L_r, stored in e for now */
        for (slong i = 0; i < m; i++)
        {
            const slong r = denrow[i];
            e[r] = FLINT_MAX(0, FLINT_MIN(D, hmin - h[r]));
            sumL += e[r];
            maxL = FLINT_MAX(maxL, e[r]);
        }
        FLINT_ASSERT(sumL <= m * D);
        delta = FLINT_MAX(1, (m * D - sumL + dim - 1) / dim);
        delta = FLINT_MAX(delta, (sumL + dim - 1) / dim);
        for (slong i = 0; i < m; i++)
        {
            e[denrow[i]] /= delta;
            E += e[denrow[i]];
        }

        /* cost model, see above */
        if (expand == 1 && E > 0)
        {
            const double ddim = (double) dim, ddimh = (double) (dim + E);
            const double res = (double) m * (double) D;
            if (ddimh * ddimh * (ddimh * (double) delta + res) > ddim * ddim * (ddim * (double) maxL + res))
            {
                for (slong i = 0; i < m; i++)
                    e[denrow[i]] = 0;
                E = 0;
            }
        }
    }

    if (E == 0)
    {
        nmod_poly_mat_approximant_basis(B2, eta, G, orders, h, POPOV);
    }
    else
    {
        nmod_poly_mat_t Ghat, Bhat, Btop;
        slong * start;
        slong * hhat;
        slong * etahat;
        slong * corders;

        dimhat = dim + E;
        FLINT_ASSERT(E <= dim);
        start = FLINT_ARRAY_ALLOC(dim, slong);
        hhat = FLINT_ARRAY_ALLOC(dimhat, slong);
        etahat = FLINT_ARRAY_ALLOC(dimhat, slong);
        corders = FLINT_ARRAY_ALLOC(dim, slong);
        nmod_poly_mat_init(Ghat, dimhat, m, prime);
        nmod_poly_mat_init(Bhat, dimhat, dimhat, prime);

        /* expanded rows: (r, e_r), ..., (r, 0) at start[r], ..., start[r] + e_r */
        for (slong r = 0, rhat = 0; r < dim; r++)
        {
            start[r] = rhat;
            for (slong k = e[r]; k >= 0; k--, rhat++)
            {
                for (slong i = 0; i < m; i++)
                {
                    const nmod_poly_struct * gri = nmod_poly_mat_entry(G, r, i);
                    if (k == 0)
                        nmod_poly_set(nmod_poly_mat_entry(Ghat, rhat, i), gri);
                    else if (k * delta < D)
                    {
                        nmod_poly_shift_left(nmod_poly_mat_entry(Ghat, rhat, i), gri, k * delta);
                        nmod_poly_truncate(nmod_poly_mat_entry(Ghat, rhat, i), D);
                    }
                }
                hhat[rhat] = h[r] + k * delta;
            }
            corders[r] = (e[r] + 1) * delta;
        }

        nmod_poly_mat_approximant_basis(Bhat, etahat, Ghat, orders, hhat, POPOV);

        /* rows with pivot at (r, e_r), pieces in increasing order of k, then
         * compressed */
        nmod_poly_mat_init(Btop, dim, dimhat, prime);
        for (slong r = 0; r < dim; r++)
        {
            eta[r] = etahat[start[r]];
            for (slong s = 0; s < dim; s++)
                for (slong k = 0; k <= e[s]; k++)
                    nmod_poly_swap(nmod_poly_mat_entry(Btop, r, start[s] + k),
                                   nmod_poly_mat_entry(Bhat, start[r], start[s] + e[s] - k));
        }
        nmod_poly_mat_compress_columns(B2, Btop, corders, delta);

        nmod_poly_mat_clear(Ghat);
        nmod_poly_mat_clear(Bhat);
        nmod_poly_mat_clear(Btop);
        flint_free(start);
        flint_free(hhat);
        flint_free(etahat);
        flint_free(corders);
    }

    flint_free(orders);
    flint_free(e);
    flint_free(isden);
}

/*------------------------------------------------------------*/
/* solving Y R = x^D W                                        */
/*------------------------------------------------------------*/

/* R is k x k, column reduced with column degrees c (all positive), with
 * column leading matrix invertible (here: the identity, since R is a
 * principal submatrix of a Popov matrix); W is m x k with deg(W[:, j]) <
 * c_j; and x^D W R^{-1} is a polynomial matrix of degree at most D.
 * Computes Yrev = y^D Y(1/y) for Y = x^D W R^{-1}, that is, the column
 * reversal of Y at degree D (the caller reverses the entries it needs).
 * R and W are destroyed.
 *
 * Partial linearization: with delta = ceil(sum(c) / k), column j of R is
 * split into e_j = ceil(c_j / delta) pieces of delta coefficients, the top
 * piece having degree r_j = c_j - (e_j - 1) delta in 1..delta (it holds the
 * leading coefficient of R[j,j]). The kbar x kbar matrix (kbar = sum(e_j) <
 * 2k)
 *         [ pieces of the columns of R, side by side ]   k rows
 *  Rhat = [ link rows                                 ]   kbar - k rows
 * where, for each j and 1 <= l < e_j, a link row has -x^delta in the column
 * of the piece (j, l-1) and 1 in the column of the piece (j, l), satisfies
 * Rhat U = [[R, *], [0, L]] for the unimodular U whose column j is the sum
 * of the x^(l delta) e_(j,l) (and with unit vectors e_(j,l), l >= 1, as its
 * other columns), and L unimodular (unit lower triangular). Hence, with What
 * the same expansion of W (zero on the link columns of the solution), the
 * solution V of V Rhat = What satisfies V[:, 0:k] R = W: the first k
 * columns of What Rhat^{-1} are W R^{-1}.
 *
 * Rhat is column reduced: the column (j, l) with l < e_j - 1 has degree
 * delta, reached only at the link row (j, l+1) (coefficient -1), and the
 * top column (j, e_j - 1) has degree r_j >= 1, reached only at row j
 * (leading coefficient of R[j,j]). So the column reversal of Rhat with
 * respect to these degrees chat has an invertible constant coefficient, and
 * the pieces of W have degree less than chat. Then, as above, the first k
 * columns of the series solution of Xrev Rhatrev = Whatrev at precision D +
 * 1 are the column reversal of Y at degree D.
 *
 * The system has dimension kbar < 2k and degree at most delta. When delta >=
 * max(c), there is no linearization (e_j = 1, Rhat = R). */
static void
_dual_solve(nmod_poly_mat_t Yrev, nmod_poly_mat_t R, nmod_poly_mat_t W,
            const slong * c, slong D)
{
    const slong k = R->r, m = W->r;
    const ulong prime = R->modulus;
    slong sumc = 0, delta, kbar = 0;
    slong * e;
    slong * chat;
    nmod_poly_mat_t Rhat, What, X;
    int ok;

    for (slong j = 0; j < k; j++)
        sumc += c[j];
    delta = (sumc + k - 1) / k;

    e = FLINT_ARRAY_ALLOC(k, slong);
    for (slong j = 0; j < k; j++)
    {
        FLINT_ASSERT(c[j] >= 1);
        e[j] = (c[j] + delta - 1) / delta;
        kbar += e[j];
    }
    FLINT_ASSERT(kbar < 2 * k);

    chat = FLINT_ARRAY_ALLOC(kbar, slong);

    if (kbar == k)
    {
        /* no linearization: Rhat = R */
        nmod_poly_mat_init(Rhat, k, k, prime);
        nmod_poly_mat_init(What, m, k, prime);
        nmod_poly_mat_swap(Rhat, R);
        nmod_poly_mat_swap(What, W);
        for (slong j = 0; j < k; j++)
            chat[j] = c[j];
    }
    else
    {
        nmod_poly_mat_t top;
        slong row = k, off = 0;

        nmod_poly_mat_init(Rhat, kbar, kbar, prime);
        nmod_poly_mat_init(What, m, kbar, prime);

        /* pieces of R, coefficients 0 .. c_j - 1 of column j (the
         * coefficient of degree c_j is that of the pivot R[j,j], added
         * below); and pieces of W, which has degree < c_j in column j */
        nmod_poly_mat_window_init(top, Rhat, 0, 0, k, kbar);
        nmod_poly_mat_expand_columns(top, R, c, delta);
        nmod_poly_mat_window_clear(top);
        nmod_poly_mat_expand_columns(What, W, c, delta);

        for (slong j = 0; j < k; j++)
        {
            const slong r = c[j] - (e[j] - 1) * delta;
            const nmod_poly_struct * piv = nmod_poly_mat_entry(R, j, j);
            FLINT_ASSERT(1 <= r && r <= delta);
            FLINT_ASSERT(nmod_poly_degree(piv) == c[j]);

            /* leading coefficient of the pivot, at the top piece */
            nmod_poly_set_coeff_ui(nmod_poly_mat_entry(Rhat, j, off + e[j] - 1),
                                   r, piv->coeffs[c[j]]);

            /* link rows */
            for (slong l = 1; l < e[j]; l++, row++)
            {
                nmod_poly_set_coeff_ui(nmod_poly_mat_entry(Rhat, row, off + l - 1),
                                       delta, prime - 1);
                nmod_poly_one(nmod_poly_mat_entry(Rhat, row, off + l));
            }

            for (slong l = 0; l < e[j] - 1; l++)
                chat[off + l] = delta;
            chat[off + e[j] - 1] = r;
            off += e[j];
        }
        FLINT_ASSERT(row == kbar && off == kbar);
    }

    /* expansion at infinity */
    nmod_poly_mat_reverse_columnwise(Rhat, Rhat, chat);
    nmod_poly_mat_reverse_columnwise(What, What, chat);

    nmod_poly_mat_init(X, m, kbar, prime);
    ok = nmod_poly_mat_solve_series(X, Rhat, What, D + 1);
    if (!ok)
        flint_throw(FLINT_ERROR, "nmod_poly_mat_congruence_denom_basis_dual: "
                                 "singular leading matrix (should not happen)\n");

    for (slong i = 0; i < m; i++)
        for (slong j = 0; j < k; j++)
            nmod_poly_swap(nmod_poly_mat_entry(Yrev, i, j), nmod_poly_mat_entry(X, i, j));

    nmod_poly_mat_clear(X);
    nmod_poly_mat_clear(Rhat);
    nmod_poly_mat_clear(What);
    flint_free(e);
    flint_free(chat);
}

/*------------------------------------------------------------*/
/* main function                                              */
/*------------------------------------------------------------*/

/* core function, without checks nor clamp */
static slong
_congruence_denom_basis_dual(nmod_poly_mat_t P, slong * rdeg, slong * pivind,
                             const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                             const slong * dden, const slong * dnum,
                             int flags, slong * timings)
{
    const slong m = F->r, n = F->c;
    const ulong prime = F->modulus;
    slong tau = 0, dmax = 0, D, dim, ell = 0, nI = 0, nC = 0;
    int power = !(flags & 1);
    nmod_poly_mat_t G, B2;
    slong * h;
    slong * eta;
    slong * denrow;   /* reversed index of p_i */
    slong * I;        /* reversed indices of the negative rows, decreasing */
    slong * pos;      /* position of a reversed index in C, or -1 if in Z */
    slong * Cidx;     /* the indices in C, increasing */
    slong * c;        /* the column degrees of B2 on C */
    timeit_t timer;

    timer->cpu = timer->wall = 0;

    if (timings)
        for (slong k = 0; k < 4; k++)
            timings[k] = 0;

    if (m == 0)
        return 0;

    /* no condition: every p with deg(p_i) < dden[i] is a solution */
    if (n == 0)
    {
        for (slong k = 0; k < m; k++)
        {
            for (slong i = 0; i < m; i++)
                nmod_poly_zero(nmod_poly_mat_entry(P, k, i));
            nmod_poly_one(nmod_poly_mat_entry(P, k, k));
            if (rdeg)
                rdeg[k] = -dden[k];
            if (pivind)
                pivind[k] = k;
        }
        return m;
    }

    for (slong j = 0; j < n; j++)
    {
        dmax = FLINT_MAX(dmax, nmod_poly_degree(moduli + j));
        if (power)
            power = _nmod_poly_is_monomial(moduli + j);
    }
    for (slong i = 0; i < m; i++)
        tau = FLINT_MAX(tau, dden[i]);

    /* power moduli f_j = c_j x^(d_j): no u block; column j of F is replaced
     * by x^(D - d_j) (F[:,j] mod x^(d_j)) and dnum[j] by dnum[j] + D - d_j,
     * with D = dmax: the completions become [x^(D - d_j) q_j | p], with the
     * same shifted degrees and pivot indices, and the approximants of
     * negative degree at order D are exactly these completions */
    D = power ? dmax : tau + dmax;
    dim = power ? n + m : 2 * n + m;

    nmod_poly_mat_init(G, dim, m, prime);
    h = FLINT_ARRAY_ALLOC(dim, slong);
    eta = FLINT_ARRAY_ALLOC(dim, slong);
    denrow = FLINT_ARRAY_ALLOC(m, slong);

    /* rows p of the residual: identity, shift dden */
    for (slong i = 0; i < m; i++)
    {
        denrow[i] = (power ? m : n + m) - 1 - i;
        nmod_poly_one(nmod_poly_mat_entry(G, denrow[i], i));
        h[denrow[i]] = dden[i];
    }

    if (power)
    {
        _dual_timer_start(timer, timings);
        for (slong j = 0; j < n; j++)
        {
            const slong d = nmod_poly_degree(moduli + j);
            const slong r = n + m - 1 - j;
            for (slong i = 0; i < m; i++)
            {
                nmod_poly_struct * gri = nmod_poly_mat_entry(G, r, i);
                nmod_poly_set_trunc(gri, nmod_poly_mat_entry(F, i, j), d);
                nmod_poly_shift_left(gri, gri, D - d);
            }
            h[r] = dnum[j] + D - d;
        }
        _dual_timer_stop(timer, timings, 1);
    }
    else
    {
        /* for each j, H = 2 x 2 ordered weak Popov approximant basis of
         * [1; -f_j] (rows u_j, q_j) with shift (tau, dnum[j]) at order D; the
         * basis is reused for consecutive equal (f_j, dnum[j]) (common
         * modulus) */
        nmod_poly_mat_t H, Aj;
        nmod_poly_t s;
        slong hrd[2];

        nmod_poly_mat_init(H, 2, 2, prime);
        nmod_poly_mat_init(Aj, 2, 1, prime);
        nmod_poly_init(s, prime);
        nmod_poly_one(nmod_poly_mat_entry(Aj, 0, 0));

        for (slong j = 0; j < n; j++)
        {
            const slong ru = n - 1 - j, rq = 2 * n + m - 1 - j;

            _dual_timer_start(timer, timings);
            if (j == 0 || dnum[j] != dnum[j-1] || !nmod_poly_equal(moduli + j, moduli + j - 1))
            {
                slong hshift[2];
                hshift[0] = tau;
                hshift[1] = dnum[j];
                nmod_poly_neg(nmod_poly_mat_entry(Aj, 1, 0), moduli + j);
                nmod_poly_mat_approximant_basis(H, hrd, Aj, &D, hshift, ORD_WEAK_POPOV);
            }
            _dual_timer_stop(timer, timings, 0);

            /* residual: rows (u_j, q_j) are H[:, 1] * (F[:, j] rem f_j)^T */
            _dual_timer_start(timer, timings);
            h[ru] = hrd[0];
            h[rq] = hrd[1];
            for (slong i = 0; i < m; i++)
            {
                nmod_poly_rem(s, nmod_poly_mat_entry(F, i, j), moduli + j);
                nmod_poly_mullow(nmod_poly_mat_entry(G, ru, i), nmod_poly_mat_entry(H, 0, 1), s, D);
                nmod_poly_mullow(nmod_poly_mat_entry(G, rq, i), nmod_poly_mat_entry(H, 1, 1), s, D);
            }
            _dual_timer_stop(timer, timings, 1);
        }

        nmod_poly_mat_clear(H);
        nmod_poly_mat_clear(Aj);
        nmod_poly_clear(s);
    }

    /* B2: h-Popov approximant basis of G at order D; eta = rdeg_h(B2) */
    _dual_timer_start(timer, timings);
    nmod_poly_mat_init(B2, dim, dim, prime);
    _dual_popov_basis(B2, eta, G, h, denrow, D, (flags & 2) ? 0 : (flags & 4) ? 2 : 1);
    nmod_poly_mat_clear(G);
    _dual_timer_stop(timer, timings, 2);

    _dual_timer_start(timer, timings);

    /* negative rows of X: eta_r > D, natural index dim - 1 - r increasing */
    I = FLINT_ARRAY_ALLOC(dim, slong);
    for (slong r = dim - 1; r >= 0; r--)
        if (eta[r] > D)
            I[nI++] = r;

    if (nI > 0)
    {
        pos = FLINT_ARRAY_ALLOC(dim, slong);
        Cidx = FLINT_ARRAY_ALLOC(dim, slong);
        c = FLINT_ARRAY_ALLOC(dim, slong);

        /* C = nontrivial columns of B2 */
        for (slong r = 0; r < dim; r++)
        {
            const slong cr = nmod_poly_degree(nmod_poly_mat_entry(B2, r, r));
            FLINT_ASSERT(cr >= 0);
            if (cr > 0)
            {
                pos[r] = nC;
                Cidx[nC] = r;
                c[nC] = cr;
                nC++;
            }
            else
                pos[r] = -1;
        }

        /* Y[:, C] = x^D W R^{-1}, if some negative row is in C */
        {
            int needC = 0;
            nmod_poly_mat_t R, W, Yrev;
            for (slong k = 0; k < nI && !needC; k++)
                needC = (pos[I[k]] >= 0);

            if (needC)
            {
                nmod_poly_mat_init(R, nC, nC, prime);
                nmod_poly_mat_init(W, m, nC, prime);
                nmod_poly_mat_init(Yrev, m, nC, prime);
                for (slong a = 0; a < nC; a++)
                    for (slong b = 0; b < nC; b++)
                        nmod_poly_swap(nmod_poly_mat_entry(R, a, b),
                                       nmod_poly_mat_entry(B2, Cidx[a], Cidx[b]));
                for (slong i = 0; i < m; i++)
                {
                    const slong r = denrow[i];
                    if (pos[r] >= 0)
                        nmod_poly_one(nmod_poly_mat_entry(W, i, pos[r]));
                    else
                        for (slong b = 0; b < nC; b++)
                            nmod_poly_neg(nmod_poly_mat_entry(W, i, b),
                                          nmod_poly_mat_entry(B2, r, Cidx[b]));
                }

                _dual_solve(Yrev, R, W, c, D);

                /* P[ell, i] = Y[i, r] = reversal of Yrev[i, pos[r]] at degree D */
                for (slong k = 0; k < nI; k++)
                    if (pos[I[k]] >= 0)
                        for (slong i = 0; i < m; i++)
                            nmod_poly_reverse(nmod_poly_mat_entry(P, k, i),
                                              nmod_poly_mat_entry(Yrev, i, pos[I[k]]), D + 1);

                nmod_poly_mat_clear(R);
                nmod_poly_mat_clear(W);
                nmod_poly_mat_clear(Yrev);
            }
        }

        /* Y[:, Z] = x^D E_p^T[:, Z]; this happens for a negative row only
         * if it is the p row i with dden[i] > D (possible for power moduli) */
        for (slong k = 0; k < nI; k++)
        {
            const slong r = I[k];
            if (pos[r] < 0)
            {
                for (slong i = 0; i < m; i++)
                {
                    nmod_poly_zero(nmod_poly_mat_entry(P, k, i));
                    if (denrow[i] == r)
                        nmod_poly_set_coeff_ui(nmod_poly_mat_entry(P, k, i), D, 1);
                }
            }
        }

        for (slong k = 0; k < nI; k++)
        {
            FLINT_ASSERT(dim - 1 - I[k] < n + m);
            if (rdeg)
                rdeg[k] = D - eta[I[k]];
            if (pivind)
                pivind[k] = dim - 1 - I[k];
        }
        ell = nI;

        flint_free(pos);
        flint_free(Cidx);
        flint_free(c);
    }

    _dual_timer_stop(timer, timings, 3);

    nmod_poly_mat_clear(B2);
    flint_free(h);
    flint_free(eta);
    flint_free(denrow);
    flint_free(I);

    return ell;
}

slong
_nmod_poly_mat_congruence_denom_basis_dual(nmod_poly_mat_t P, slong * rdeg, slong * pivind,
                                           const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                                           const slong * dden, const slong * dnum,
                                           int flags, slong * timings)
{
    const slong m = F->r, n = F->c;
    slong ell;
    slong * cl;
    slong * pv = pivind;

    _nmod_poly_mat_congruence_denom_basis_check("nmod_poly_mat_congruence_denom_basis_dual",
                                                P, F, moduli, dden, dnum);
    cl = _nmod_poly_mat_congruence_denom_basis_clamp(moduli, dden, dnum, m, n);
    if (cl == NULL)
        return _congruence_denom_basis_dual(P, rdeg, pivind, F, moduli, dden, dnum, flags, timings);

    if (rdeg != NULL && pivind == NULL)
        pv = FLINT_ARRAY_ALLOC(n + m, slong);
    ell = _congruence_denom_basis_dual(P, rdeg, pv, F, moduli, cl, dnum, flags, timings);
    if (rdeg != NULL)
        _nmod_poly_mat_congruence_denom_basis_unclamp(rdeg, pv, cl, ell, m, n);

    if (pv != pivind)
        flint_free(pv);
    flint_free(cl);
    return ell;
}

slong
nmod_poly_mat_congruence_denom_basis_dual(nmod_poly_mat_t P, slong * rdeg, slong * pivind,
                                          const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                                          const slong * dden, const slong * dnum)
{
    return _nmod_poly_mat_congruence_denom_basis_dual(P, rdeg, pivind, F, moduli, dden, dnum, 0, NULL);
}
