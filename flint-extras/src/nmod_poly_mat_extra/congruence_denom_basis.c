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
#include <flint/fmpz.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>

#include "nmod_poly_mat_approximant.h"
#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_relation_basis.h"
#include "impl.h"  /* for the clamp and the choice of the method */

/* Congruence denominator bases (simultaneous Hermite-Pade approximation), see
 * nmod_poly_mat_relation_basis.h.
 *
 * Notation: F is m x n, moduli f_j = moduli[j] of degree d_j, sigma = d_0 +
 * ... + d_{n-1}, bounds dden (length m) and dnum (length n); a solution p (1
 * x m) has numerators q (1 x n) and completion [q | p]; P is the solution
 * basis, Q its numerators, B a congruence or approximant basis; i indexes the
 * rows of F (denominators), j its columns (moduli, numerators).
 *
 * Completions have the numerators first, and the shift is -(dnum | dden).
 * Placing the denominators last is what gives ordered weak Popov forms with
 * ROW_LOWER pivots (rightmost entry), see [KN26, Rmk. on the order of
 * numerators and denominators]. */

/*------------------------------------------------------------*/
/* input checks                                               */
/*------------------------------------------------------------*/

void
_nmod_poly_mat_congruence_denom_basis_check(const char * fname,
                                            const nmod_poly_mat_t P,
                                            const nmod_poly_mat_t F,
                                            const nmod_poly_struct * moduli,
                                            const slong * dden,
                                            const slong * dnum)
{
    const slong m = F->r, n = F->c;

    if (P->c != m || P->r < n + m || P->modulus != F->modulus)
        flint_throw(FLINT_ERROR, "%s: P must have F->r columns, at least F->r + F->c rows, and the modulus of F\n", fname);
    for (slong i = 0; i < m; i++)
        if (dden[i] < 1)
            flint_throw(FLINT_ERROR, "%s: denominator bounds must be positive\n", fname);
    for (slong j = 0; j < n; j++)
    {
        if (nmod_poly_is_zero(moduli + j) || moduli[j].mod.n != F->modulus)
            flint_throw(FLINT_ERROR, "%s: zero modulus, or modulus over another field\n", fname);
        if (dnum[j] < 0 || dnum[j] > nmod_poly_degree(moduli + j))
            flint_throw(FLINT_ERROR, "%s: numerator bounds must be in 0 ... deg(modulus)\n", fname);
    }
}

/*------------------------------------------------------------*/
/* clamp of the denominator bounds                            */
/*------------------------------------------------------------*/

/* Proof of the clamp (the greedy steps are described in the header). Let s =
 * -(dnum | dden), g = max(dnum), and let B be the s-Popov basis of the module
 * of completions, that is, of all [q | p] with q_j = p F[:,j] mod f_j (any
 * degrees). This module has the basis [[diag(f), 0], [F, I_m]], so det(B) is
 * prod(f_j) up to a constant: the pivot degrees of B add up to sigma, hence
 * each of them is at most sigma, and the other entries of each column of B
 * have degree less than sigma.
 *
 * One step reduces the bounds of a set A of denominators by the same c > 0,
 * to dden'_i = dden_i - c >= sigma + 1 + max(g, max_{i' not in A} dden_i')
 * for all i in A. Let s' = -(dnum | dden'), which adds c to s on the columns
 * of A only.
 * (a) B is s'-Popov. In a row whose pivot is not in A, an entry in a column i
 * of A is not a pivot, so its s'-degree is less than sigma - dden'_i <= -1 -
 * max(g, max_{i' not in A} dden_i'), whereas the pivot has s'-degree at least
 * -dnum[j] >= -g or -dden_i' with i' not in A: the s'-degree and the pivot of
 * the row are those for s. In a row whose pivot is in A, the entries in A
 * gain c and the others nothing: the pivot is the same. The other conditions
 * of the Popov form do not depend on the shift.
 * (b) A row of B with pivot in A has s'-degree at most sigma - dden'_i < 0,
 * and its s-degree is smaller by c; the other rows have the same degree for s
 * and s'. So the rows of negative degree of B are the same for s and s', with
 * degrees differing by c on the rows with pivot in A.
 * (c) Let C = [Q | P] for a solution basis P for dden' (any one, as returned
 * by the methods). Its pivot indices and pivot degrees are those of the rows
 * of negative s'-degree of B (they do not depend on the basis, see the
 * header), so a row of C with pivot i in A has s'-degree at most sigma -
 * dden'_i <= -1 - max(g, max_{i' not in A} dden_i'): its numerators and its
 * entries outside A are zero, and for s all its nonzero entries lose c, so
 * that its pivot is the same and its degree decreases by c. A row of C with
 * pivot not in A keeps its pivot and degree for s, since its entries in A
 * only lose c. So C is s-ordered weak Popov with negative degrees, its rows
 * are completions of solutions for dden, and they generate a space of
 * solutions of dimension minus the sum of their s-degrees. These are their
 * s'-degrees minus c on the rows with pivot in A, and the same holds for the
 * rows of negative degree of B by (b), with the same pivots and s'-degrees:
 * this dimension is minus the sum of the s-degrees of the rows of negative
 * s-degree of B, which is the dimension of the space of solutions for dden.
 * So P is a solution basis for dden.
 * The steps of the greedy algorithm are of this form, with A the k largest
 * bounds and dden'_i >= sigma + 1 + max(g, d(k+1)) for i in A, and they
 * compose: each one applies to any solution basis for the bounds it
 * produces. */

/* decreasing order of the bounds dden[i], for flint_merge_sort on indices */
static int
_congruence_denom_basis_cmp_bounds(const void * a, const void * b, void * dden)
{
    const slong x = ((const slong *) dden)[*(const slong *) a];
    const slong y = ((const slong *) dden)[*(const slong *) b];
    return (x < y) - (x > y);
}

slong *
_nmod_poly_mat_congruence_denom_basis_clamp(const nmod_poly_struct * moduli,
                                            const slong * dden, const slong * dnum,
                                            slong m, slong n)
{
    slong sigma = 0, g = 0, tau = 0, c = 0, prev = 0;
    slong * cl;
    slong * idx;

    for (slong j = 0; j < n; j++)
    {
        sigma += nmod_poly_degree(moduli + j);
        g = FLINT_MAX(g, dnum[j]);
    }
    for (slong i = 0; i < m; i++)
        tau = FLINT_MAX(tau, dden[i]);
    if (tau <= sigma + 1 + g)
        return NULL;

    cl = FLINT_ARRAY_ALLOC(3 * m, slong);
    idx = cl + 2 * m;
    for (slong i = 0; i < m; i++)
        idx[i] = i;
    flint_merge_sort(idx, m, sizeof(slong), _congruence_denom_basis_cmp_bounds, (void *) dden);

    /* step k, from the smallest bound: c is the sum of the reductions of the
     * previous steps, which all apply to the bounds idx[0], ..., idx[k], and
     * prev is the reduced bound of idx[k + 1] (0 for k = m - 1) */
    for (slong k = m - 1; k >= 0; k--)
    {
        const slong i = idx[k];
        const slong cap = sigma + 1 + FLINT_MAX(g, prev);
        if (dden[i] - c > cap)
            c = dden[i] - cap;
        cl[m + i] = c;
        cl[i] = prev = dden[i] - c;
    }

    if (c == 0)
    {
        flint_free(cl);
        return NULL;
    }
    return cl;
}

/*------------------------------------------------------------*/
/* numerators                                                 */
/*------------------------------------------------------------*/

void
nmod_poly_mat_congruence_numerators(nmod_poly_mat_t Q,
                                    const nmod_poly_mat_t P,
                                    const nmod_poly_mat_t F,
                                    const nmod_poly_struct * moduli)
{
    nmod_poly_mat_multiply(Q, P, F);
    for (slong j = 0; j < F->c; j++)
        for (slong k = 0; k < Q->r; k++)
            nmod_poly_rem(nmod_poly_mat_entry(Q, k, j), nmod_poly_mat_entry(Q, k, j), moduli + j);
}

/*------------------------------------------------------------*/
/* direct method                                              */
/*------------------------------------------------------------*/

/* B, (n+m) x (n+m): the -(dnum | dden)-ordered weak Popov basis of the module
 * of completions, that is, of the congruences of [I_n; -F] modulo the moduli,
 * given by nmod_poly_mat_congruence_basis, and shift its -(dnum | dden)-row
 * degree; B is square, so the pivot of its row k is at column k */
static void
_congruence_denom_basis_completions(nmod_poly_mat_t B, slong * shift,
                                    const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                                    const slong * dden, const slong * dnum)
{
    const slong m = F->r, n = F->c;
    nmod_poly_mat_t G;

    nmod_poly_mat_init(G, n + m, n, F->modulus);
    for (slong j = 0; j < n; j++)
    {
        nmod_poly_one(nmod_poly_mat_entry(G, j, j));
        shift[j] = -dnum[j];
    }
    for (slong i = 0; i < m; i++)
    {
        for (slong j = 0; j < n; j++)
            nmod_poly_neg(nmod_poly_mat_entry(G, n + i, j), nmod_poly_mat_entry(F, i, j));
        shift[n + i] = -dden[i];
    }

    nmod_poly_mat_congruence_basis(B, shift, G, moduli, shift, ORD_WEAK_POPOV);

    nmod_poly_mat_clear(G);
}

/* core function, without checks nor clamp; works on any window F and on any
 * P with at least n+m rows and at least m columns */
static slong
_congruence_denom_basis_direct(nmod_poly_mat_t P, slong * rdeg, slong * pivind,
                               const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                               const slong * dden, const slong * dnum)
{
    const slong m = F->r, n = F->c;
    slong ell = 0;
    nmod_poly_mat_t B;
    slong * shift;

    if (m == 0)
        return 0;

    nmod_poly_mat_init(B, n + m, n + m, F->modulus);
    shift = FLINT_ARRAY_ALLOC(n + m, slong);
    _congruence_denom_basis_completions(B, shift, F, moduli, dden, dnum);

    /* the rows of negative degree, with their pivot indices */
    for (slong k = 0; k < n + m; k++)
    {
        if (shift[k] < 0)
        {
            for (slong i = 0; i < m; i++)
                nmod_poly_swap(nmod_poly_mat_entry(P, ell, i), nmod_poly_mat_entry(B, k, n + i));
            if (rdeg)
                rdeg[ell] = shift[k];
            if (pivind)
                pivind[ell] = k;
            ell++;
        }
    }

    nmod_poly_mat_clear(B);
    flint_free(shift);

    return ell;
}

slong
nmod_poly_mat_congruence_denom_basis_direct(nmod_poly_mat_t P, slong * rdeg, slong * pivind,
                                            const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                                            const slong * dden, const slong * dnum)
{
    const slong m = F->r, n = F->c;
    slong ell;
    slong * cl;
    slong * pv = pivind;

    _nmod_poly_mat_congruence_denom_basis_check("nmod_poly_mat_congruence_denom_basis_direct",
                                                P, F, moduli, dden, dnum);
    cl = _nmod_poly_mat_congruence_denom_basis_clamp(moduli, dden, dnum, m, n);
    if (cl == NULL)
        return _congruence_denom_basis_direct(P, rdeg, pivind, F, moduli, dden, dnum);

    if (rdeg != NULL && pivind == NULL)
        pv = FLINT_ARRAY_ALLOC(n + m, slong);
    ell = _congruence_denom_basis_direct(P, rdeg, pv, F, moduli, cl, dnum);
    if (rdeg != NULL)
        _nmod_poly_mat_congruence_denom_basis_unclamp(rdeg, pv, cl, ell, m, n);

    if (pv != pivind)
        flint_free(pv);
    flint_free(cl);
    return ell;
}

/*------------------------------------------------------------*/
/* divide and conquer via intersections                       */
/*------------------------------------------------------------*/

/* Intersection step, from the solution bases (P1, rdeg1, piv1) and (P2,
 * rdeg2, piv2) of the two halves (n1 and n2 columns of F), with C1 = [Q1 |
 * P1] and C2 = [Q2 | P2] their completions, which are ordered weak Popov
 * with row degrees rdeg1 and rdeg2 for the shifts -(dnum1 | dden) and
 * -(dnum2 | dden), where dnum = (dnum1 | dnum2).
 *
 * For [w1 | w2] in the left kernel of
 *
 *      K = [  P1 ]      ((ell1 + ell2) x m),
 *          [ -P2 ]
 *
 * let p = w1 P1 = w2 P2 and V = [w1 Q1 | w2 Q2 | p]. By the predictable
 * degree property applied to w1 C1 and w2 C2, the -(dnum | dden)-degree of V
 * is the (rdeg1, rdeg2)-degree of [w1 | w2]. If this degree is negative,
 * then the entries of w1 Q1 and w2 Q2 have degree less than dnum[j] <=
 * deg(f_j), so they are the numerators of p (no reduction modulo f_j is
 * needed) and V is the completion of the solution p; conversely the
 * completion of any solution is obtained in this way, since it is a
 * combination of the rows of C1 and also of those of C2, with coefficients
 * of negative shifted degree. (For kernel vectors of nonnegative degree, V
 * is not a completion in general.) So the solution basis is given by the
 * rows of negative degree of a (rdeg1, rdeg2)-ordered weak Popov basis of
 * the left kernel of K.
 *
 * These rows are also the rows of negative degree of an approximant basis of
 * K at orders dden: if [w1 | w2] has negative degree then deg(w1[k]) <
 * -rdeg1[k] and deg(P1[k,i]) <= dden[i] + rdeg1[k], hence column i of [w1 |
 * w2] K has degree less than dden[i].
 *
 * Pivots: [w1 C1 | w2 C2] = [w1 Q1 | p | w2 Q2 | p] is the product of an
 * ordered weak Popov matrix by the block diagonal ordered weak Popov matrix
 * diag(C1, C2), so (predictable pivot property, [KN26, Lem.
 * weak_popov_product]) it is ordered weak Popov, the pivot of its row coming
 * from the row k of the approximant basis B being the pivot of row k of
 * diag(C1, C2). Merging the two copies of p and moving them last keeps
 * these pivots: a pivot in the first half is never in its copy of p (the
 * second copy, further right, has the same degree), so it is a numerator of
 * the first half; a pivot in the second half is a numerator of the second
 * half, or an entry of p.
 *
 * In [RS21, Thm. 4.2] and [KN26, Lem. intersection] the matrix has 2m
 * columns and ell1 + ell2 + m rows, with unknown [w1 | w2 | p] (in the
 * notation of this file):
 *
 *      R = [ -P1    0  ]
 *          [  0    -P2 ]      shift (rdeg1, rdeg2, -dden), orders (dden, dden).
 *          [ I_m   I_m ]
 *
 * Cost of the product w P_h (default variant): column k of w has degree
 * less than -rdeg_h[k], and these bounds sum to at most sum(dden), while row
 * k of P_h has degree at most max(dden) + rdeg_h[k]. Staying within the cost
 * bound of the references requires a product which exploits this (partial
 * linearization of the columns of w); nmod_poly_mat_multiply is used for now.
 *
 * The step of the references gives P without the product w P_h, and the rows
 * of negative degree of its basis have the same degrees and pivots as those
 * above (both give solution bases). But this basis has m more rows and
 * columns, and its pivot degrees add up to exactly sum(dden) more than those
 * of the basis B for K: their sums are the degrees of the determinants, and
 * [[B, B1 P1], [0, diag(x^dden)]], with B1 the first ell1 columns of B, is a
 * basis of the approximants of R at orders (dden, dden). The pivot degrees
 * of B add up to at most sum(dden), with equality if and only if K(0) has
 * rank m (the generic case). The rows of the basis for R whose pivot is in
 * the last block have pivot degree at most dden[i]. Measured (one machine,
 * Dec 2026, 30-bit prime, moduli x^d or a common modulus, m = 1 to 4, n = 4
 * to 64, d = 64 and 256): 1.4 to 12 times slower than the default step. It
 * is kept as `variant = 1`, for comparison. */
static slong
_congruence_denom_basis_intersect(nmod_poly_mat_t P, slong * rdeg, slong * pivind,
                                  const nmod_poly_mat_t P1, const slong * rdeg1, const slong * piv1,
                                  const nmod_poly_mat_t P2, const slong * rdeg2, const slong * piv2,
                                  slong ell1, slong ell2, slong n1, slong n2,
                                  const slong * dden, int variant)
{
    const slong m = P1->c, n = n1 + n2;
    const slong dim = (variant == 1) ? ell1 + ell2 + m : ell1 + ell2;
    const slong col2 = (variant == 1) ? m : 0;
    slong ell = 0;
    nmod_poly_mat_t K, B;
    slong * shift = FLINT_ARRAY_ALLOC(dim, slong);
    slong * orders = FLINT_ARRAY_ALLOC(2 * m, slong);

    nmod_poly_mat_init(K, dim, (variant == 1) ? 2 * m : m, P1->modulus);
    nmod_poly_mat_init(B, dim, dim, P1->modulus);

    for (slong k = 0; k < ell1; k++)
    {
        for (slong i = 0; i < m; i++)
        {
            if (variant == 1)
                nmod_poly_neg(nmod_poly_mat_entry(K, k, i), nmod_poly_mat_entry(P1, k, i));
            else
                nmod_poly_set(nmod_poly_mat_entry(K, k, i), nmod_poly_mat_entry(P1, k, i));
        }
        shift[k] = rdeg1[k];
    }
    for (slong k = 0; k < ell2; k++)
    {
        for (slong i = 0; i < m; i++)
            nmod_poly_neg(nmod_poly_mat_entry(K, ell1 + k, col2 + i), nmod_poly_mat_entry(P2, k, i));
        shift[ell1 + k] = rdeg2[k];
    }
    for (slong i = 0; i < m; i++)
    {
        orders[i] = orders[m + i] = dden[i];
        if (variant == 1)
        {
            nmod_poly_one(nmod_poly_mat_entry(K, ell1 + ell2 + i, i));
            nmod_poly_one(nmod_poly_mat_entry(K, ell1 + ell2 + i, m + i));
            shift[ell1 + ell2 + i] = -dden[i];
        }
    }

    nmod_poly_mat_approximant_basis(B, shift, K, orders, shift, ORD_WEAK_POPOV);

    /* B is ordered weak Popov: the pivot of row k is at column k */
    for (slong k = 0; k < dim; k++)
    {
        if (shift[k] < 0)
        {
            rdeg[ell] = shift[k];
            if (k < ell1)
            {
                FLINT_ASSERT(piv1[k] < n1);
                pivind[ell] = piv1[k];
            }
            else if (k < ell1 + ell2)
            {
                /* variant 1: the pivot is a numerator (an entry of p would
                 * give a pivot in the last block of B) */
                FLINT_ASSERT(variant != 1 || piv2[k - ell1] < n2);
                pivind[ell] = n1 + piv2[k - ell1];
            }
            else
                pivind[ell] = n + k - ell1 - ell2;
            ell++;
        }
    }

    if (variant == 1)
    {
        slong r = 0;
        for (slong k = 0; k < dim; k++)
        {
            if (shift[k] < 0)
            {
                for (slong i = 0; i < m; i++)
                    nmod_poly_swap(nmod_poly_mat_entry(P, r, i), nmod_poly_mat_entry(B, k, ell1 + ell2 + i));
                r++;
            }
        }
    }
    else if (ell > 0)
    {
        /* P = w P_h for the half h with fewer rows */
        const slong off = (ell1 <= ell2) ? 0 : ell1;
        const slong ellh = (ell1 <= ell2) ? ell1 : ell2;
        nmod_poly_mat_t W, Ph, Pw;
        slong r = 0;

        nmod_poly_mat_init(W, ell, ellh, P1->modulus);
        for (slong k = 0; k < dim; k++)
        {
            if (shift[k] < 0)
            {
                for (slong s = 0; s < ellh; s++)
                    nmod_poly_swap(nmod_poly_mat_entry(W, r, s), nmod_poly_mat_entry(B, k, off + s));
                r++;
            }
        }
        nmod_poly_mat_window_init(Ph, (ell1 <= ell2) ? P1 : P2, 0, 0, ellh, m);
        nmod_poly_mat_window_init(Pw, P, 0, 0, ell, m);
        nmod_poly_mat_multiply(Pw, W, Ph);
        nmod_poly_mat_window_clear(Ph);
        nmod_poly_mat_window_clear(Pw);
        nmod_poly_mat_clear(W);
    }

    nmod_poly_mat_clear(K);
    nmod_poly_mat_clear(B);
    flint_free(shift);
    flint_free(orders);

    return ell;
}

/* rdeg and pivind are not NULL here; P has at least n + m rows */
static slong
_congruence_denom_basis_intersection(nmod_poly_mat_t P, slong * rdeg, slong * pivind,
                                     const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                                     const slong * dden, const slong * dnum,
                                     slong base_n, int variant)
{
    const slong m = F->r, n = F->c;
    const slong n1 = n / 2, n2 = n - n1;
    slong ell = 0, ell1, ell2 = 0;
    nmod_poly_mat_t F1, F2, P1, P2;
    slong * rdeg12;
    slong * piv12;

    if (m == 0)
        return 0;
    if (n <= 1 || n <= (base_n > 0 ? base_n : m))
        return _congruence_denom_basis_direct(P, rdeg, pivind, F, moduli, dden, dnum);

    /* the two halves; rdeg12 and piv12 hold (rdeg1, rdeg2) and (piv1, piv2),
     * with n1 + m entries reserved for the first half; if one half has no
     * nonzero solution, then there is none */
    rdeg12 = FLINT_ARRAY_ALLOC(n + 2 * m, slong);
    piv12 = FLINT_ARRAY_ALLOC(n + 2 * m, slong);
    nmod_poly_mat_init(P1, n1 + m, m, F->modulus);
    nmod_poly_mat_init(P2, n2 + m, m, F->modulus);

    nmod_poly_mat_window_init(F1, F, 0, 0, m, n1);
    ell1 = _congruence_denom_basis_intersection(P1, rdeg12, piv12, F1, moduli, dden, dnum, base_n, variant);
    nmod_poly_mat_window_clear(F1);

    if (ell1 > 0)
    {
        nmod_poly_mat_window_init(F2, F, 0, n1, m, n);
        ell2 = _congruence_denom_basis_intersection(P2, rdeg12 + n1 + m, piv12 + n1 + m,
                                                    F2, moduli + n1, dden, dnum + n1, base_n, variant);
        nmod_poly_mat_window_clear(F2);
    }

    if (ell1 > 0 && ell2 > 0)
        ell = _congruence_denom_basis_intersect(P, rdeg, pivind,
                                                P1, rdeg12, piv12,
                                                P2, rdeg12 + n1 + m, piv12 + n1 + m,
                                                ell1, ell2, n1, n2, dden, variant);

    nmod_poly_mat_clear(P1);
    nmod_poly_mat_clear(P2);
    flint_free(rdeg12);
    flint_free(piv12);

    return ell;
}

slong
_nmod_poly_mat_congruence_denom_basis_intersection(nmod_poly_mat_t P, slong * rdeg, slong * pivind,
                                                   const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                                                   const slong * dden, const slong * dnum,
                                                   slong base_n, int variant)
{
    const slong m = F->r, n = F->c;
    slong ell;
    slong * cl;
    slong * rd = rdeg;
    slong * pv = pivind;

    _nmod_poly_mat_congruence_denom_basis_check("nmod_poly_mat_congruence_denom_basis_intersection",
                                                P, F, moduli, dden, dnum);
    cl = _nmod_poly_mat_congruence_denom_basis_clamp(moduli, dden, dnum, m, n);
    if (rd == NULL)
        rd = FLINT_ARRAY_ALLOC(n + m, slong);
    if (pv == NULL)
        pv = FLINT_ARRAY_ALLOC(n + m, slong);

    ell = _congruence_denom_basis_intersection(P, rd, pv, F, moduli, (cl != NULL) ? cl : dden, dnum,
                                               base_n, variant);
    if (cl != NULL)
    {
        _nmod_poly_mat_congruence_denom_basis_unclamp(rd, pv, cl, ell, m, n);
        flint_free(cl);
    }

    if (rdeg == NULL)
        flint_free(rd);
    if (pivind == NULL)
        flint_free(pv);
    return ell;
}

slong
nmod_poly_mat_congruence_denom_basis_intersection(nmod_poly_mat_t P, slong * rdeg, slong * pivind,
                                                  const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                                                  const slong * dden, const slong * dnum)
{
    return _nmod_poly_mat_congruence_denom_basis_intersection(P, rdeg, pivind, F, moduli, dden, dnum, 0, 0);
}

/*------------------------------------------------------------*/
/* general interface                                          */
/*------------------------------------------------------------*/

/* F is m x n (row-wise); each method checks its input and clamps the bounds */
static slong
_congruence_denom_basis_auto(nmod_poly_mat_t P, slong * rdeg, slong * pivind,
                             const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                             const slong * dden, const slong * dnum)
{
    switch (_nmod_poly_mat_congruence_denom_basis_choice(F->r, F->c, moduli))
    {
        case _NMOD_POLY_MAT_CONGRUENCE_DENOM_BASIS_DIRECT:
            return nmod_poly_mat_congruence_denom_basis_direct(P, rdeg, pivind, F, moduli, dden, dnum);
        case _NMOD_POLY_MAT_CONGRUENCE_DENOM_BASIS_DUAL:
            return nmod_poly_mat_congruence_denom_basis_dual(P, rdeg, pivind, F, moduli, dden, dnum);
        default:
            return nmod_poly_mat_congruence_denom_basis_intersection(P, rdeg, pivind, F, moduli, dden, dnum);
    }
}

slong
nmod_poly_mat_congruence_denom_basis(nmod_poly_mat_t P, slong * rdeg, slong * pivind,
                                     const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                                     const slong * dden, const slong * dnum, orientation_t orient)
{
    const char * fname = "nmod_poly_mat_congruence_denom_basis";
    slong ell;
    nmod_poly_mat_t Ft, Pt, Pw, Ptw;

    if (orient == ROW_LOWER)
    {
        _nmod_poly_mat_congruence_denom_basis_check(fname, P, F, moduli, dden, dnum);
        return _congruence_denom_basis_auto(P, rdeg, pivind, F, moduli, dden, dnum);
    }
    if (orient != COL_UPPER)
        flint_throw(FLINT_ERROR, "%s: orientation must be ROW_LOWER or COL_UPPER\n", fname);

    /* COL_UPPER: F is n x m, P is m x (at least n + m), and the output is
     * the transpose of the row-wise solution basis Pt for F^T */
    if (P->r != F->c || P->c < F->r + F->c || P->modulus != F->modulus)
        flint_throw(FLINT_ERROR, "%s: with COL_UPPER, P must have F->c rows, at least F->r + F->c columns, and the modulus of F\n", fname);

    nmod_poly_mat_init(Ft, F->c, F->r, F->modulus);
    nmod_poly_mat_init(Pt, F->r + F->c, F->c, F->modulus);
    nmod_poly_mat_transpose(Ft, F);
    _nmod_poly_mat_congruence_denom_basis_check(fname, Pt, Ft, moduli, dden, dnum);

    ell = _congruence_denom_basis_auto(Pt, rdeg, pivind, Ft, moduli, dden, dnum);

    nmod_poly_mat_window_init(Ptw, Pt, 0, 0, ell, F->c);
    nmod_poly_mat_window_init(Pw, P, 0, 0, F->c, ell);
    nmod_poly_mat_transpose(Pw, Ptw);
    nmod_poly_mat_window_clear(Ptw);
    nmod_poly_mat_window_clear(Pw);

    nmod_poly_mat_clear(Ft);
    nmod_poly_mat_clear(Pt);
    return ell;
}

/*------------------------------------------------------------*/
/* verification                                               */
/*------------------------------------------------------------*/

/* the constant matrix of the rank count has at most this number of entries
 * (counting at least one column) in the automatic choice */
#define _CONGRUENCE_DENOM_BASIS_RANK_COUNT_MAX_ENTRIES (WORD(1) << 22)

/* method 0 of _nmod_poly_mat_is_congruence_denom_basis: 1 (rank count) if n >
 * 4 m and the constant matrix is small, 2 (congruence count) otherwise;
 * sum(dden) is bounded without overflow */
static int
_congruence_denom_basis_count_choice(const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                                     const slong * dden, const slong * dnum)
{
    const slong m = F->r, n = F->c;
    slong neq = 0, rows = 0, maxrows, i;

    if (n <= 4 * m)
        return 2;
    for (slong j = 0; j < n; j++)
        neq += nmod_poly_degree(moduli + j) - dnum[j];
    maxrows = _CONGRUENCE_DENOM_BASIS_RANK_COUNT_MAX_ENTRIES / FLINT_MAX(neq, 1);
    for (i = 0; i < m && dden[i] <= maxrows - rows; i++)
        rows += dden[i];
    return (i == m) ? 1 : 2;
}

int
_nmod_poly_mat_is_congruence_denom_basis(const nmod_poly_mat_t P, const slong * rdeg, const slong * pivind,
                                         const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                                         const slong * dden, const slong * dnum, int method)
{
    const slong m = F->r, n = F->c, ell = P->r;
    int res = 1;
    fmpz_t dim;  /* -sum(rdeg) minus the dimension of the solution space;
                    these may exceed WORD_MAX for huge bounds */

    if (P->c != m || ell > n + m)
        return 0;

    fmpz_init(dim);

    /* completion C = [Q | P]: ordered weak Popov for -(dnum | dden), with the
     * given degrees (all negative) and pivot indices */
    if (ell > 0)
    {
        nmod_poly_mat_t Q, C;
        slong * shift = FLINT_ARRAY_ALLOC(n + m, slong);
        slong * rd = FLINT_ARRAY_ALLOC(ell, slong);
        slong * pv = FLINT_ARRAY_ALLOC(ell, slong);

        nmod_poly_mat_init(Q, ell, n, F->modulus);
        nmod_poly_mat_init(C, ell, n + m, F->modulus);
        nmod_poly_mat_congruence_numerators(Q, P, F, moduli);
        for (slong k = 0; k < ell; k++)
        {
            for (slong j = 0; j < n; j++)
                nmod_poly_swap(nmod_poly_mat_entry(C, k, j), nmod_poly_mat_entry(Q, k, j));
            for (slong i = 0; i < m; i++)
                nmod_poly_set(nmod_poly_mat_entry(C, k, n + i), nmod_poly_mat_entry(P, k, i));
        }
        for (slong j = 0; j < n; j++)
            shift[j] = -dnum[j];
        for (slong i = 0; i < m; i++)
            shift[n + i] = -dden[i];

        if (nmod_poly_mat_row_degree(rd, C, shift) != (ulong) ell)
            res = 0;  /* zero row */
        if (res && !nmod_poly_mat_is_ordered_weak_popov(C, shift, ROW_LOWER))
            res = 0;
        if (res)
        {
            nmod_poly_mat_pivot_index(pv, C, shift, ROW_LOWER);
            for (slong k = 0; k < ell && res; k++)
            {
                if (rd[k] >= 0 || (rdeg && rdeg[k] != rd[k]) || (pivind && pivind[k] != pv[k]))
                    res = 0;
                fmpz_sub_si(dim, dim, rd[k]);
            }
        }

        nmod_poly_mat_clear(Q);
        nmod_poly_mat_clear(C);
        flint_free(shift);
        flint_free(rd);
        flint_free(pv);
    }

    if (!res)
    {
        fmpz_clear(dim);
        return 0;
    }

    /* generation: the rows of C are solutions and C is reduced, so they
     * generate a space of solutions of dimension -sum(rdeg); compare with the
     * dimension of the solution space */
    if (method == 0)
        method = _congruence_denom_basis_count_choice(F, moduli, dden, dnum);

    if (method == 2)
    {
        /* minus the sum of the degrees of the rows of negative degree of the
         * basis of the module of completions */
        nmod_poly_mat_t B;
        slong * shift = FLINT_ARRAY_ALLOC(n + m, slong);

        nmod_poly_mat_init(B, n + m, n + m, F->modulus);
        _congruence_denom_basis_completions(B, shift, F, moduli, dden, dnum);
        for (slong k = 0; k < n + m; k++)
            if (shift[k] < 0)
                fmpz_add_si(dim, dim, shift[k]);
        nmod_poly_mat_clear(B);
        flint_free(shift);
    }
    else
    {
        /* the left nullity of the constant matrix M with one row per
         * coefficient x^e of p_i (e < dden[i]) and whose columns are, for each
         * j, the coefficients of degree dnum[j] ... deg(f_j) - 1 of (x^e
         * F[i,j]) rem f_j */
        slong sumdden = 0, neq = 0, rank = 0;

        for (slong i = 0; i < m; i++)
            sumdden += dden[i];
        for (slong j = 0; j < n; j++)
            neq += nmod_poly_degree(moduli + j) - dnum[j];

        if (neq > 0 && sumdden > 0)
        {
            nmod_mat_t M;
            nmod_poly_t a;
            slong row = 0, col = 0;

            nmod_mat_init(M, sumdden, neq, F->modulus);
            nmod_poly_init(a, F->modulus);
            for (slong j = 0; j < n; j++)
            {
                const slong d = nmod_poly_degree(moduli + j);
                row = 0;
                for (slong i = 0; i < m; i++)
                {
                    nmod_poly_rem(a, nmod_poly_mat_entry(F, i, j), moduli + j);
                    for (slong e = 0; e < dden[i]; e++)
                    {
                        for (slong c = dnum[j]; c < d; c++)
                            nmod_mat_set_entry(M, row, col + c - dnum[j], nmod_poly_get_coeff_ui(a, c));
                        row++;
                        nmod_poly_shift_left(a, a, 1);
                        nmod_poly_rem(a, a, moduli + j);
                    }
                }
                col += d - dnum[j];
            }
            rank = nmod_mat_rank(M);
            nmod_mat_clear(M);
            nmod_poly_clear(a);
        }
        fmpz_sub_si(dim, dim, sumdden - rank);
    }

    res = fmpz_is_zero(dim);
    fmpz_clear(dim);
    return res;
}

int
nmod_poly_mat_is_congruence_denom_basis(const nmod_poly_mat_t P, const slong * rdeg, const slong * pivind,
                                        const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
                                        const slong * dden, const slong * dnum)
{
    return _nmod_poly_mat_is_congruence_denom_basis(P, rdeg, pivind, F, moduli, dden, dnum, 0);
}
