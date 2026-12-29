/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <stdlib.h>   /* qsort */

#include <flint/nmod.h>
#include <flint/nmod_vec.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include "nmod_poly_mat_utils.h"
#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_approximant.h"
#include "nmod_poly_mat_kernel.h"
#include "nmod_poly_mat_relation_basis.h"
#include "nmod_mat_extra/krylov_impl.h"
#include "nmod_poly_mat_extra/impl.h"

/*
    Congruence bases: relation bases modulo polynomials (systems of modular
    equations).

    Notation: F is m x n, the moduli f_0, ..., f_{n-1} have degrees d_j >= 1,
    D = d_0 + ... + d_{n-1}, deg(F[:,j]) < d_j, s is the shift. The module is
    { p : p F[:,j] = 0 mod f_j for all j }; its s-Popov basis P* has s-pivot
    degree delta*, with |delta*| <= D.

    Reference: V. Neiger, Fast computation of shifted Popov forms of
    polynomial matrices via systems of modular polynomial equations, ISSAC
    2016, Section 2 (Lemmas 2.1 and 2.5).

    Approximant bases of N = [F; diag(f)] ((m+n) x n) for the shift u = (s,
    min(s), ..., min(s)). Let A be a u-ordered weak Popov approximant basis
    of N at orders tau_j, and [p | q] be row i of A for i < m, with u-row
    degree r_i = s_i + delta_i (pivot on the diagonal, ROW_LOWER).
    (a) delta_i <= delta*_i: by [Neiger 2016, Lemma 2.1], [P* | Q*] with
        Q* = -P* F / diag(f) is in u-Popov form with pivots in its first m
        columns; its rows are approximants of N at any order, and a vector
        of the row space of a weak Popov matrix has pivot degree at least
        that of the row with the same pivot index.
    (b) deg(p_k) <= r_i - s_k and deg(q_j) < r_i - min(s), hence
        deg(p F[:,j] + q_j f_j) < r_i - min(s) + d_j. So if tau_j >= e + d_j
        for all j, with e >= max_i(r_i) - min(s), then [p | q] N = 0 and p is
        in the module with s-pivot index i and degree delta_i >= delta*_i.
    From (a) and (b), the leading principal m x m submatrix of A is an
    s-ordered weak Popov basis of the module. Since delta_i <= delta*_i <= D,
    e = max(s) - min(s) + D always works (for n = 1 this is Lemma 2.5); for
    generic F the pivot degrees are those of the first D rows of the Krylov
    matrix, and e is the smallest integer such that sum_i max(0, e - (s_i -
    min(s))) >= D: for the uniform shift, e = ceil(D / m), so that the
    orders are d_j + ceil(D / m) instead of d_j + D.

    _nmod_poly_mat_congruence_basis_approx starts from the generic value plus
    one (over very small fields, the generic value is often not enough for a
    random F) and tests (b) row by row on the actual degrees of the entries of
    A, which proves that the rows which pass are in the kernel of N. The other
    rows are completed as in the kernel basis algorithm of Zhou, Labahn and
    Storjohann (ISSAC 2012, Theorem 3.9): let B be the submatrix of the rows of
    A which do not pass, including its last n rows (their pivots are in the
    last n columns: they are never in the kernel), let t be their u-row degrees
    and K be a t-ordered weak Popov kernel basis of the residual x^(-tau) B N;
    then the rows of A which pass and those of K B form a u-weak Popov kernel
    basis of N, the pivot index of a row of K B being the index in A of the row
    of B at the pivot index of the row of K (the rows of B are kept in the
    order of A, which has its pivots on the diagonal). The number of rows of K
    is the number of rows of the first m which do not pass.
*/

/* smallest e >= 0 such that sum_i max(0, e - (s_i - min(s))) >= Dg */
slong
_nmod_poly_mat_congruence_basis_generic_level(const slong * shift, slong m, slong Dg)
{
    slong * t;
    slong i, k, smin, sum, e;

    if (m == 0 || Dg <= 0)
        return 0;

    t = flint_malloc(m * sizeof(slong));
    smin = shift[0];
    for (i = 1; i < m; i++)
        smin = FLINT_MIN(smin, shift[i]);
    for (i = 0; i < m; i++)
        t[i] = shift[i] - smin;
    qsort(t, m, sizeof(slong), _slong_comparator);

    /* with the k smallest entries below the level e: k e - sum >= Dg */
    sum = 0;
    e = 0;
    for (k = 1; k <= m; k++)
    {
        sum += t[k - 1];
        e = (Dg + sum + k - 1) / k;
        if (k == m || e <= t[k])
            break;
    }

    flint_free(t);
    return e;
}

/* F m x n with deg(F[:,j]) < deg(moduli[j]), deg(moduli[j]) >= 1, n >= 1,
 * m >= 1; shift: input shift, then shifted row degree of P; e0 < 0: generic
 * value. Returns the number of rows completed by a kernel basis of the
 * residual. */
static slong
_congruence_basis_approx_nonzero(nmod_poly_mat_t P, slong * shift,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli, slong e0,
        const _nmod_poly_mat_relation_basis_dac_params_t prm);

/* the indices of the nonzero rows of F, in increasing order, in nz; returns
 * their number */
static slong
_congruence_basis_nonzero_rows(slong * nz, const nmod_poly_mat_t F)
{
    slong i, j, mz = 0;

    for (i = 0; i < F->r; i++)
    {
        for (j = 0; j < F->c; j++)
            if (!nmod_poly_is_zero(nmod_poly_mat_entry(F, i, j)))
                break;
        if (j < F->c)
            nz[mz++] = i;
    }
    return mz;
}

slong
_nmod_poly_mat_congruence_basis_approx(nmod_poly_mat_t P, slong * shift,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli, slong e0,
        const _nmod_poly_mat_relation_basis_dac_params_t prm)
{
    const slong m = F->r, n = F->c;
    slong i, k, mz, nb;
    slong * nz, * sz;
    nmod_poly_mat_t Fz, Pz;

    /* a zero row of F gives the relation e_i, and the other rows of the
     * basis are relations between the nonzero rows of F: these are computed
     * in dimension mz (zero rows are frequent in the residuals of the divide
     * and conquer, e.g. with equal moduli and n > m) */
    nz = flint_malloc(2 * m * sizeof(slong));
    sz = nz + m;
    mz = _congruence_basis_nonzero_rows(nz, F);
    for (i = 0; i < mz; i++)
        sz[i] = shift[nz[i]];

    if (mz == m)
    {
        flint_free(nz);
        return _congruence_basis_approx_nonzero(P, shift, F, moduli, e0, prm);
    }

    nmod_poly_mat_one(P);
    nb = 0;
    if (mz > 0)
    {
        _nmod_poly_mat_view_init_submatrix(Fz, F, nz, mz, NULL, n);
        nmod_poly_mat_init(Pz, mz, mz, F->modulus);
        nb = _congruence_basis_approx_nonzero(Pz, sz, Fz, moduli, e0, prm);
        for (i = 0; i < mz; i++)
        {
            for (k = 0; k < mz; k++)
                nmod_poly_swap(nmod_poly_mat_entry(P, nz[i], nz[k]), nmod_poly_mat_entry(Pz, i, k));
            shift[nz[i]] = sz[i];
        }
        nmod_poly_mat_clear(Pz);
        _nmod_poly_mat_view_clear(Fz);
    }

    flint_free(nz);
    return nb;
}

/* same, F without zero row */
static slong
_congruence_basis_approx_nonzero(nmod_poly_mat_t P, slong * shift,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli, slong e0,
        const _nmod_poly_mat_relation_basis_dac_params_t prm)
{
    const slong m = F->r, n = F->c;
    slong i, j, k, D, Dg, smin, smax, e, emax, nb;
    slong * orders, * u, * uu, * degs, * idx;
    nmod_poly_mat_t N, A;
    int ok;

    orders = flint_malloc((3 * n + 2 * (m + n)) * sizeof(slong));
    degs = orders + n;
    u = degs + 2 * n;
    uu = u + m + n;

    smin = smax = shift[0];
    for (i = 1; i < m; i++)
    {
        smin = FLINT_MIN(smin, shift[i]);
        smax = FLINT_MAX(smax, shift[i]);
    }

    D = 0;
    for (j = 0; j < n; j++)
    {
        degs[j] = nmod_poly_degree(moduli + j);
        D += degs[j];
    }
    /* if all the moduli divide the one of largest degree dmax, then it is
     * a multiple of the minimal polynomial: delta*_i <= dmax, and generically
     * |delta*| is the sum of the min(m,n) largest degrees when the moduli
     * divide one another */
    {
        slong jmax = 0;
        int chain = 1;
        nmod_poly_t rem;

        for (j = 1; j < n; j++)
            if (degs[j] > degs[jmax])
                jmax = j;
        nmod_poly_init(rem, F->modulus);
        for (j = 0; j < n && chain; j++)
            if (j != jmax)
            {
                nmod_poly_rem(rem, moduli + jmax, moduli + j);
                chain = nmod_poly_is_zero(rem);
            }
        nmod_poly_clear(rem);

        emax = smax - smin + (chain ? degs[jmax] : D);
        Dg = D;
        if (chain && n > m)
        {
            slong * dd = degs + n;
            for (j = 0; j < n; j++)
                dd[j] = degs[j];
            qsort(dd, n, sizeof(slong), _slong_comparator);
            Dg = 0;
            for (j = n - m; j < n; j++)
                Dg += dd[j];
        }
    }

    if (e0 < 0)
        e = _nmod_poly_mat_congruence_basis_generic_level(shift, m, Dg) + 1;
    else
        e = e0;
    e = FLINT_MIN(e, emax);

    nmod_poly_mat_init(N, m + n, n, F->modulus);
    for (j = 0; j < n; j++)
    {
        for (i = 0; i < m; i++)
            nmod_poly_set(nmod_poly_mat_entry(N, i, j), nmod_poly_mat_entry(F, i, j));
        nmod_poly_set(nmod_poly_mat_entry(N, m + j, j), moduli + j);
    }
    for (i = 0; i < m; i++)
        u[i] = shift[i];
    for (j = 0; j < n; j++)
        u[m + j] = smin;

    nmod_poly_mat_init(A, m + n, m + n, F->modulus);

    for (j = 0; j < n; j++)
        orders[j] = degs[j] + e;
    for (i = 0; i < m + n; i++)
        uu[i] = u[i];
    _nmod_poly_mat_approximant_basis(A, uu, N, orders, prm);

    /* test (b) on the actual degrees, row by row; the rows which pass are
     * rows of the output, idx lists the others */
    idx = u;
    nb = 0;
    for (i = 0; i < m; i++)
    {
        ok = 1;
        for (j = 0; j < n && ok; j++)
        {
            slong dg = nmod_poly_degree(nmod_poly_mat_entry(A, i, m + j));
            if (dg >= 0)
                dg += degs[j];
            for (k = 0; k < m; k++)
            {
                slong da = nmod_poly_degree(nmod_poly_mat_entry(A, i, k));
                slong df = nmod_poly_degree(nmod_poly_mat_entry(F, k, j));
                if (da >= 0 && df >= 0)
                    dg = FLINT_MAX(dg, da + df);
            }
            if (dg >= orders[j])
                ok = 0;
        }

        if (ok)
        {
            for (k = 0; k < m; k++)
                nmod_poly_swap(nmod_poly_mat_entry(P, i, k), nmod_poly_mat_entry(A, i, k));
            shift[i] = uu[i];
        }
        else
            idx[nb++] = i;
    }

    if (nb > 0)
    {
        const slong nr = nb + n;
        slong nullity;
        slong * t, * pivind;
        nmod_poly_mat_t B, G, K, Kw, Bw, KB;

        t = flint_malloc(2 * nr * sizeof(slong));
        pivind = t + nr;
        for (j = 0; j < n; j++)
            idx[nb + j] = m + j;

        nmod_poly_mat_init(B, nr, m + n, F->modulus);
        for (i = 0; i < nr; i++)
        {
            for (k = 0; k < m + n; k++)
                nmod_poly_swap(nmod_poly_mat_entry(B, i, k), nmod_poly_mat_entry(A, idx[i], k));
            t[i] = uu[idx[i]];
        }

        /* residual */
        nmod_poly_mat_init(G, nr, n, F->modulus);
        nmod_poly_mat_multiply(G, B, N);
        for (i = 0; i < nr; i++)
            for (j = 0; j < n; j++)
                nmod_poly_shift_right(nmod_poly_mat_entry(G, i, j), nmod_poly_mat_entry(G, i, j), orders[j]);

        nmod_poly_mat_init(K, nr, nr, F->modulus);
        nullity = nmod_poly_mat_kernel(K, pivind, t, G, ORD_WEAK_POPOV, ROW_LOWER);
        if (nullity != nb)
            flint_throw(FLINT_ERROR, "_nmod_poly_mat_congruence_basis_approx: unexpected nullity\n");

        nmod_poly_mat_window_init(Kw, K, 0, 0, nb, nr);
        nmod_poly_mat_window_init(Bw, B, 0, 0, nr, m);
        nmod_poly_mat_init(KB, nb, m, F->modulus);
        nmod_poly_mat_multiply(KB, Kw, Bw);
        for (i = 0; i < nb; i++)
        {
            const slong r = idx[pivind[i]];
            if (r >= m)
                flint_throw(FLINT_ERROR, "_nmod_poly_mat_congruence_basis_approx: unexpected pivot\n");
            for (k = 0; k < m; k++)
                nmod_poly_swap(nmod_poly_mat_entry(P, r, k), nmod_poly_mat_entry(KB, i, k));
            shift[r] = t[i];
        }

        nmod_poly_mat_clear(KB);
        nmod_poly_mat_window_clear(Kw);
        nmod_poly_mat_window_clear(Bw);
        nmod_poly_mat_clear(K);
        nmod_poly_mat_clear(G);
        nmod_poly_mat_clear(B);
        flint_free(t);
    }

    nmod_poly_mat_clear(A);
    nmod_poly_mat_clear(N);
    flint_free(orders);

    return nb;
}

/* same contract; kernel basis of [F; diag(f)] for the shift (s, min(s), ...)
 * (Lemma 2.1) */
void
_nmod_poly_mat_congruence_basis_kernel(nmod_poly_mat_t P, slong * shift,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli)
{
    const slong m = F->r, n = F->c;
    slong i, j, k, smin, nullity;
    slong * u, * pivind;
    nmod_poly_mat_t N, K;

    u = flint_malloc(2 * (m + n) * sizeof(slong));
    pivind = u + m + n;

    smin = shift[0];
    for (i = 1; i < m; i++)
        smin = FLINT_MIN(smin, shift[i]);

    nmod_poly_mat_init(N, m + n, n, F->modulus);
    for (j = 0; j < n; j++)
    {
        for (i = 0; i < m; i++)
            nmod_poly_set(nmod_poly_mat_entry(N, i, j), nmod_poly_mat_entry(F, i, j));
        nmod_poly_set(nmod_poly_mat_entry(N, m + j, j), moduli + j);
    }
    for (i = 0; i < m; i++)
        u[i] = shift[i];
    for (j = 0; j < n; j++)
        u[m + j] = smin;

    nmod_poly_mat_init(K, m + n, m + n, F->modulus);
    nullity = nmod_poly_mat_kernel(K, pivind, u, N, ORD_WEAK_POPOV, ROW_LOWER);
    if (nullity != m)
        flint_throw(FLINT_ERROR, "_nmod_poly_mat_congruence_basis_kernel: unexpected nullity\n");

    for (i = 0; i < m; i++)
    {
        if (pivind[i] != i)
            flint_throw(FLINT_ERROR, "_nmod_poly_mat_congruence_basis_kernel: unexpected pivot\n");
        for (k = 0; k < m; k++)
            nmod_poly_swap(nmod_poly_mat_entry(P, i, k), nmod_poly_mat_entry(K, i, k));
        shift[i] = u[i];
    }

    nmod_poly_mat_clear(K);
    nmod_poly_mat_clear(N);
    flint_free(u);
}

/* res = A B for operands whose degrees may be unbalanced, as are bases of
 * relations and residuals for inputs which are not generic (one product at
 * the largest length would cost as if all entries had this length). The
 * rows of A are grouped by the bit length of their degree; for each group I,
 * the inner indices c are grouped by the bit length of deg(A[I,c]) +
 * deg(B[c,:]), and there is one product per group. With a single group, this
 * is nmod_poly_mat_multiply. res must not alias A or B. */
static void
_congruence_basis_mul_unbalanced(nmod_poly_mat_t res, const nmod_poly_mat_t A,
                                 const nmod_poly_mat_t B)
{
    const slong m = A->r, k = A->c, n = B->c;
    slong i, j, c, a, b, ni, nc, single;
    slong * rcl, * ccl, * ridx, * cidx, * brdeg;
    nmod_poly_mat_t Av, Bv, T;

    if (m == 0 || k == 0 || n == 0)
    {
        nmod_poly_mat_zero(res);
        return;
    }

    rcl = flint_malloc((2 * m + 4 * k) * sizeof(slong));
    ridx = rcl + m;
    ccl = ridx + m;
    cidx = ccl + k;
    brdeg = cidx + k;

    /* classes of the rows of A (-1: zero row), degrees of the rows of B */
    single = 1;
    for (i = 0; i < m; i++)
    {
        slong d = -1;
        for (c = 0; c < k; c++)
            d = FLINT_MAX(d, nmod_poly_degree(nmod_poly_mat_entry(A, i, c)));
        rcl[i] = (d < 0) ? -1 : (slong) FLINT_BIT_COUNT(d);
        if (rcl[i] != rcl[0])
            single = 0;
    }
    for (c = 0; c < k; c++)
    {
        slong d = -1;
        for (j = 0; j < n; j++)
            d = FLINT_MAX(d, nmod_poly_degree(nmod_poly_mat_entry(B, c, j)));
        brdeg[c] = d;
    }
    if (single)
    {
        /* classes of the inner indices for all the rows of A */
        slong first = -2;
        for (c = 0; c < k && single; c++)
        {
            slong d = -1;
            for (i = 0; i < m; i++)
                d = FLINT_MAX(d, nmod_poly_degree(nmod_poly_mat_entry(A, i, c)));
            if (d < 0 || brdeg[c] < 0)
                continue;
            d = FLINT_BIT_COUNT(d + brdeg[c]);
            if (first == -2)
                first = d;
            else if (d != first)
                single = 0;
        }
    }
    if (single)
    {
        nmod_poly_mat_multiply(res, A, B);
        flint_free(rcl);
        return;
    }

    nmod_poly_mat_zero(res);
    for (a = 0; a <= FLINT_BITS; a++)
    {
        ni = 0;
        for (i = 0; i < m; i++)
            if (rcl[i] == a)
                ridx[ni++] = i;
        if (ni == 0)
            continue;

        for (c = 0; c < k; c++)
        {
            slong d = -1;
            for (i = 0; i < ni; i++)
                d = FLINT_MAX(d, nmod_poly_degree(nmod_poly_mat_entry(A, ridx[i], c)));
            ccl[c] = (d < 0 || brdeg[c] < 0) ? -1 : (slong) FLINT_BIT_COUNT(d + brdeg[c]);
        }

        for (b = 0; b <= FLINT_BITS; b++)
        {
            nc = 0;
            for (c = 0; c < k; c++)
                if (ccl[c] == b)
                    cidx[nc++] = c;
            if (nc == 0)
                continue;

            _nmod_poly_mat_view_init_submatrix(Av, A, ridx, ni, cidx, nc);
            _nmod_poly_mat_view_init_submatrix(Bv, B, cidx, nc, NULL, n);
            nmod_poly_mat_init(T, ni, n, A->modulus);
            nmod_poly_mat_multiply(T, Av, Bv);
            for (i = 0; i < ni; i++)
                for (j = 0; j < n; j++)
                    nmod_poly_add(nmod_poly_mat_entry(res, ridx[i], j),
                                  nmod_poly_mat_entry(res, ridx[i], j),
                                  nmod_poly_mat_entry(T, i, j));
            nmod_poly_mat_clear(T);
            _nmod_poly_mat_view_clear(Av);
            _nmod_poly_mat_view_clear(Bv);
        }
    }

    flint_free(rcl);
}

/* Krylov leaf of the divide and conquer, for n < m columns with moduli of
 * total degree D and mz nonzero rows of F (the approximant leaves set the
 * zero rows aside, the Krylov kernel does not), the shift having amplitude
 * a on these rows: D <= c mz, with c =
 * NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_CUTOFF_HERMITE if a >= D (Hermite
 * type: the approximant leaves are slow), c = ..._CUTOFF_SPREAD if a mz >=
 * ..._SPREAD D (spread pivot degrees, such as with the shift (0, 1, ...,
 * m-1) for m >= 32) and the modulus has at most ..._SPREAD_BITS bits (the
 * sizes where nmod_mat_mul has its fast kernel), and c = ..._CUTOFF
 * otherwise. There is no factor in n: the alternative to Krylov at a node
 * is to split it, with Krylov at the smaller nodes. prm->leaf_cutoff = 0
 * disables the Krylov leaves and a positive value replaces c, for any shift
 * (tests and profiles). Timings of Dec 2026 (m = 16 to 128, n = 1 to 64,
 * D = 4m to 16m, random and chain moduli; six machines with and without
 * IFMA at 30 and 60 bits, two without IFMA at 40 and 50 bits, one with
 * IFMA at 36 to 50 bits): at most 1.04 times the best variant
 * measured, in geometric mean for each machine, modulus size and shift
 * (uniform, (0, 1, ..., m-1), random). */
static int
_congruence_basis_krylov_wanted(const nmod_poly_mat_t F, slong D, const slong * shift,
                                const _nmod_poly_mat_relation_basis_dac_params_t prm)
{
    const slong m = F->r, n = F->c;
    slong i, mz, smin, smax;
    slong * nz;
    double c;

    if (n < 1 || n >= m || D < 1 || prm->leaf_cutoff == 0.0)
        return 0;

    nz = flint_malloc(m * sizeof(slong));
    mz = _congruence_basis_nonzero_rows(nz, F);
    if (mz == 0)
    {
        flint_free(nz);
        return 0;
    }
    smin = smax = shift[nz[0]];
    for (i = 1; i < mz; i++)
    {
        smin = FLINT_MIN(smin, shift[nz[i]]);
        smax = FLINT_MAX(smax, shift[nz[i]]);
    }
    flint_free(nz);

    if (prm->leaf_cutoff > 0.0)
        c = prm->leaf_cutoff;
    else if (smax - smin >= D)
        c = NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_CUTOFF_HERMITE;
    else if (FLINT_BIT_COUNT(F->modulus) <= NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_SPREAD_BITS
             && (double) (smax - smin) * (double) mz >= NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_SPREAD * (double) D)
        c = NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_CUTOFF_SPREAD;
    else
        c = NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV_CUTOFF;

    return (double) D <= c * (double) mz;
}

/* one step of the divide and conquer: basis P1 for the first n1 columns,
 * residual P1 F[:, n1:] mod moduli, its basis P2 for the shift rdeg(P1),
 * and P = P2 P1. If bound >= 0 and the pivot degrees of P1 add up to bound,
 * P1 is already the basis for all the columns and P = P1 (see the
 * divisibility chains in _congruence_basis_core). */
static void
_congruence_basis_dac_step(nmod_poly_mat_t P, slong * shift,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli, slong n1,
        slong bound, slong nleaf, const _nmod_poly_mat_relation_basis_dac_params_t prm)
{
    const slong m = F->r, n = F->c;
    slong i, j, sum;
    nmod_poly_mat_t F1, F2, R, P1, P2;

    nmod_poly_mat_window_init(F1, F, 0, 0, m, n1);
    nmod_poly_mat_window_init(F2, F, 0, n1, m, n);

    nmod_poly_mat_init(P1, m, m, F->modulus);
    sum = 0;
    for (i = 0; i < m; i++)
        sum -= shift[i];
    _nmod_poly_mat_congruence_basis_dac(P1, shift, F1, moduli, nleaf, prm);
    for (i = 0; i < m; i++)
        sum += shift[i];

    if (sum == bound)
    {
        nmod_poly_mat_swap_entrywise(P, P1);  /* P may be a window */
    }
    else
    {
        /* residual */
        nmod_poly_mat_init(R, m, n - n1, F->modulus);
        _congruence_basis_mul_unbalanced(R, P1, F2);
        for (i = 0; i < m; i++)
            for (j = 0; j < n - n1; j++)
                nmod_poly_rem(nmod_poly_mat_entry(R, i, j), nmod_poly_mat_entry(R, i, j), moduli + n1 + j);

        nmod_poly_mat_init(P2, m, m, F->modulus);
        _nmod_poly_mat_congruence_basis_dac(P2, shift, R, moduli + n1, nleaf, prm);

        _congruence_basis_mul_unbalanced(P, P2, P1);

        nmod_poly_mat_clear(P2);
        nmod_poly_mat_clear(R);
    }

    nmod_poly_mat_clear(P1);
    nmod_poly_mat_window_clear(F1);
    nmod_poly_mat_window_clear(F2);
}

/* same contract; divide and conquer on the columns [Neiger 2016, Algorithm
 * 3, without the final recomputation from the known degrees: the product of
 * the two bases is returned]. Leaves: nodes with few conditions compared to
 * m are solved by linear algebra (_congruence_basis_krylov_wanted), the
 * other nodes with at most nleaf columns by
 * _nmod_poly_mat_congruence_basis_approx. */
void
_nmod_poly_mat_congruence_basis_dac(nmod_poly_mat_t P, slong * shift,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli, slong nleaf,
        const _nmod_poly_mat_relation_basis_dac_params_t prm)
{
    const slong m = F->r, n = F->c;
    slong i, j, n1, D, half;

    D = 0;
    for (j = 0; j < n; j++)
        D += nmod_poly_degree(moduli + j);

    /* leaves: linear algebra, which gives the shift-Popov basis; one
     * approximant basis */
    if (_congruence_basis_krylov_wanted(F, D, shift, prm))
    {
        _nmod_poly_mat_congruence_basis_krylov(P, shift, F, moduli);
        for (i = 0; i < m; i++)
            shift[i] += nmod_poly_degree(nmod_poly_mat_entry(P, i, i));
        return;
    }
    if (n <= FLINT_MAX(nleaf, 1))
    {
        /* the pivot degrees of this basis are at most D, the degree of its
         * moduli: the shift is normalized for D (it may come normalized for
         * a much larger total degree, e.g. a Hermite-type shift), which keeps
         * the orders and degrees inside the leaf small */
        slong * s1 = flint_malloc(2 * m * sizeof(slong));
        slong * s2 = s1 + m;
        _nmod_mat_krylov_normalize_shift(s1, shift, m, D);
        for (i = 0; i < m; i++)
            s2[i] = s1[i];
        _nmod_poly_mat_congruence_basis_approx(P, s1, F, moduli, -1, prm);
        for (i = 0; i < m; i++)
            shift[i] += s1[i] - s2[i];
        flint_free(s1);
        return;
    }

    /* split: about half of the conditions on each side */
    half = 0;
    for (n1 = 0; n1 < n - 1 && 2 * half < D; n1++)
        half += nmod_poly_degree(moduli + n1);
    n1 = FLINT_MAX(n1, 1);

    _congruence_basis_dac_step(P, shift, F, moduli, n1, -1, nleaf, prm);
}

/* the s-Popov basis by linear algebra: Krylov matrix of the coefficient
 * vectors of F with respect to diag(C_{f_0}, ..., C_{f_{n-1}}) */
void
_nmod_poly_mat_congruence_basis_krylov(nmod_poly_mat_t P, const slong * shift,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli)
{
    const slong m = F->r, n = F->c;
    slong j, D, off;
    slong * sizes;
    nn_ptr top;
    nmod_mat_t V;
    nmod_t mod;

    nmod_init(&mod, F->modulus);

    sizes = flint_malloc(n * sizeof(slong));
    D = 0;
    for (j = 0; j < n; j++)
    {
        sizes[j] = nmod_poly_degree(moduli + j);
        D += sizes[j];
    }

    nmod_mat_init(V, m, D, mod.n);
    nmod_poly_mat_linearize_columns(V, F, sizes);

    /* top of block j: x^(d_j) = -(f_j - lc x^(d_j)) / lc mod f_j */
    top = _nmod_vec_init(D);
    off = 0;
    for (j = 0; j < n; j++)
    {
        const nmod_poly_struct * f = moduli + j;
        _nmod_vec_scalar_mul_nmod(top + off, f->coeffs, sizes[j],
                                  nmod_neg(nmod_inv(f->coeffs[sizes[j]], mod), mod), mod);
        off += sizes[j];
    }

    if (!nmod_poly_mat_krylov_kernel_basis_diag_companion(P, V, top, sizes, n, shift, NULL))
        flint_throw(FLINT_ERROR, "_nmod_poly_mat_congruence_basis_krylov: unexpected failure\n");

    _nmod_vec_clear(top);
    nmod_mat_clear(V);
    flint_free(sizes);
}

/*------------------------------------------------------------*/
/* public interfaces                                          */
/*------------------------------------------------------------*/

typedef struct
{
    const nmod_poly_mat_struct * F;
    const nmod_poly_struct * moduli;
    slong e0;
    int method;
    slong nleaf;
    int chain;
    const _nmod_poly_mat_relation_basis_dac_params_struct * prm;
}
_congruence_basis_data_struct;

/* chain: the moduli form a divisibility chain, n > m and the first m
 * columns hold the m largest moduli (in any order). The divide and conquer
 * then starts with these m columns: if the pivot degrees of their basis
 * add up to the sum d of their degrees, this basis is the basis for all
 * the columns. Indeed the quotient of K[x]^m by the module is isomorphic to
 * the submodule of K[x]/(f_0) x ... x K[x]/(f_{n-1}) spanned by the m rows
 * of F, whose dimension is at most d since the f_j form a chain; the
 * module for the first m columns contains the module for all the columns
 * and has the same degree of determinant d, so that they are equal. This
 * holds for generic F: the other n - m columns then cost nothing. */
static void
_congruence_basis_core(nmod_poly_mat_t P, slong * shift, const nmod_poly_mat_t F,
        const nmod_poly_struct * moduli, slong e0, int method, slong nleaf, int chain,
        const _nmod_poly_mat_relation_basis_dac_params_t prm)
{
    const slong m = F->r, n = F->c;

    if (method == _NMOD_POLY_MAT_CONGRUENCE_BASIS_KERNEL)
        _nmod_poly_mat_congruence_basis_kernel(P, shift, F, moduli);
    else if (method == _NMOD_POLY_MAT_CONGRUENCE_BASIS_DAC && chain && n > m)
    {
        slong j, bound = 0;
        for (j = 0; j < m; j++)
            bound += nmod_poly_degree(moduli + j);
        _congruence_basis_dac_step(P, shift, F, moduli, m, bound, nleaf, prm);
    }
    else if (method == _NMOD_POLY_MAT_CONGRUENCE_BASIS_DAC)
        _nmod_poly_mat_congruence_basis_dac(P, shift, F, moduli, nleaf, prm);
    else
        _nmod_poly_mat_congruence_basis_approx(P, shift, F, moduli, e0, prm);
}

static void
_congruence_basis_callback(nmod_poly_mat_t P, slong * shift, const void * data)
{
    const _congruence_basis_data_struct * dt = data;
    _congruence_basis_core(P, shift, dt->F, dt->moduli, dt->e0, dt->method, dt->nleaf,
                           dt->chain, dt->prm);
}

/* whether moduli[col[j + 1]] divides moduli[col[j]] for all j < na - 1 */
static int
_congruence_basis_is_chain(const nmod_poly_struct * moduli, const slong * col, slong na)
{
    nmod_poly_t r;
    slong j;
    int chain = 1;

    nmod_poly_init_mod(r, moduli[col[0]].mod);
    for (j = 0; chain && j + 1 < na; j++)
    {
        nmod_poly_rem(r, moduli + col[j], moduli + col[j + 1]);
        chain = nmod_poly_is_zero(r);
    }
    nmod_poly_clear(r);
    return chain;
}

void
_nmod_poly_mat_congruence_basis_method(nmod_poly_mat_t P, slong * rdeg,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
        const slong * shift, poly_mat_form_t form, int method, slong nleaf)
{
    const slong m = F->r, n = F->c;
    slong i, j, na, nb, D;
    slong * s, * s0, * col;
    int chain;
    nmod_poly_mat_t Fa;
    nmod_poly_struct * fa;
    _nmod_poly_mat_relation_basis_dac_params_t prm;

    if (P->r != m || P->c != m)
        flint_throw(FLINT_ERROR, "nmod_poly_mat_congruence_basis: P must be F->r x F->r\n");
    if (form > POPOV)
        flint_throw(FLINT_ERROR, "nmod_poly_mat_congruence_basis: form must be at most POPOV\n");
    for (j = 0; j < n; j++)
        if (nmod_poly_is_zero(moduli + j))
            flint_throw(FLINT_ERROR, "nmod_poly_mat_congruence_basis: zero modulus\n");

    if (m == 0)
        return;

    /* columns with a nonconstant modulus, reduced */
    na = 0;
    D = 0;
    for (j = 0; j < n; j++)
        if (nmod_poly_degree(moduli + j) > 0)
        {
            na++;
            D += nmod_poly_degree(moduli + j);
        }

    if (na == 0)
    {
        nmod_poly_mat_one(P);
        if (rdeg != NULL)
            for (i = 0; i < m; i++)
                rdeg[i] = shift ? shift[i] : 0;
        return;
    }

    /* one row: p F[0,j] = 0 mod f_j if and only if f_j / gcd(f_j, F[0,j])
     * divides p */
    if (m == 1 && method == _NMOD_POLY_MAT_CONGRUENCE_BASIS_AUTO)
    {
        nmod_poly_struct * p = nmod_poly_mat_entry(P, 0, 0);
        nmod_poly_t g, h;

        nmod_poly_init(g, F->modulus);
        nmod_poly_init(h, F->modulus);
        nmod_poly_one(p);
        for (j = 0; j < n; j++)
        {
            if (nmod_poly_degree(moduli + j) <= 0)
                continue;
            nmod_poly_gcd(g, moduli + j, nmod_poly_mat_entry(F, 0, j));
            nmod_poly_div(g, moduli + j, g);
            /* p = lcm(p, g) */
            nmod_poly_gcd(h, p, g);
            nmod_poly_div(g, g, h);
            nmod_poly_mul(p, p, g);
        }
        nmod_poly_make_monic(p, p);
        nmod_poly_clear(g);
        nmod_poly_clear(h);
        if (rdeg != NULL)
            rdeg[0] = (shift ? shift[0] : 0) + nmod_poly_degree(p);
        return;
    }

    /* moduli c x^d: approximants */
    if (method == _NMOD_POLY_MAT_CONGRUENCE_BASIS_AUTO)
    {
        for (j = 0; j < n; j++)
            if (_nmod_vec_is_zero(moduli[j].coeffs, moduli[j].length - 1) == 0)
                break;
        if (j == n)
        {
            /* s0: equivalent shift with small entries, as below */
            slong * orders = flint_malloc((n + m) * sizeof(slong));
            s0 = orders + n;
            for (j = 0; j < n; j++)
                orders[j] = nmod_poly_degree(moduli + j);
            _nmod_mat_krylov_normalize_shift(s0, shift, m, D);
            nmod_poly_mat_approximant_basis(P, NULL, F, orders, s0, form);
            /* pivots on the diagonal; rdeg may alias shift */
            if (rdeg != NULL)
                for (i = 0; i < m; i++)
                    rdeg[i] = (shift ? shift[i] : 0) + nmod_poly_degree(nmod_poly_mat_entry(P, i, i));
            flint_free(orders);
            return;
        }
    }

    /* the columns with a nonconstant modulus, sorted, and reduced. Any order
     * is valid; the columns are taken by increasing degree of the modulus:
     * the residual products P1 F2 are then computed for a few large moduli
     * instead of many small ones, whose reduction would discard most of
     * them (decreasing order: up to 1.4 times slower). Two exceptions, for
     * moduli forming a divisibility chain (f_{j+1} divides f_j):
     * - if n > m, the m largest moduli come first, so that the other
     *   columns usually cost nothing (see _congruence_basis_core);
     * - with a Hermite-type shift (amplitude at least the degree D of the
     *   moduli concerned), decreasing order: the increasing order makes the
     *   residuals non-generic, which costs completions (up to 5.5 times
     *   slower at m = 16, n = 4). */
    nmod_poly_mat_init(Fa, m, na, F->modulus);
    fa = flint_malloc(na * sizeof(nmod_poly_struct));
    col = flint_malloc(na * sizeof(slong));
    na = 0;
    for (j = 0; j < n; j++)
    {
        slong k;
        if (nmod_poly_degree(moduli + j) <= 0)
            continue;
        for (k = na; k > 0 && moduli[col[k - 1]].length < moduli[j].length; k--)
            col[k] = col[k - 1];
        col[k] = j;
        na++;
    }
    chain = _congruence_basis_is_chain(moduli, col, na);
    nb = chain ? FLINT_MIN(na, m) : na;
    {
        slong Db = 0, smin = 0, smax = 0;
        for (j = 0; j < nb; j++)
            Db += nmod_poly_degree(moduli + col[j]);
        if (shift != NULL)
        {
            smin = smax = shift[0];
            for (i = 1; i < m; i++)
            {
                smin = FLINT_MIN(smin, shift[i]);
                smax = FLINT_MAX(smax, shift[i]);
            }
        }
        if (!chain || smax - smin < Db)
            for (j = 0; j < nb / 2; j++)
                FLINT_SWAP(slong, col[j], col[nb - 1 - j]);
    }
    chain = chain && (na > m);
    for (j = 0; j < na; j++)
    {
        fa[j] = moduli[col[j]];  /* shallow copy, read only */
        for (i = 0; i < m; i++)
        {
            const nmod_poly_struct * f = nmod_poly_mat_entry(F, i, col[j]);
            if (f->length >= fa[j].length)
                nmod_poly_rem(nmod_poly_mat_entry(Fa, i, j), f, fa + j);
            else
                nmod_poly_set(nmod_poly_mat_entry(Fa, i, j), f);
        }
    }
    flint_free(col);

    /* s0: a shift with entries in [0, (m-1)(D+1)] which gives the same
     * bases (the pivot degrees are at most D, so that gaps larger than D + 1
     * between the sorted entries can be replaced by D + 1); the methods
     * below then work with small integers whatever the input shift, and the
     * orders of the leaves do not grow with useless amplitude */
    s = flint_malloc(2 * m * sizeof(slong));
    s0 = s + m;
    _nmod_mat_krylov_normalize_shift(s0, shift, m, D);
    for (i = 0; i < m; i++)
        s[i] = s0[i];

    _nmod_poly_mat_relation_basis_dac_params_init(prm);

    if (method == _NMOD_POLY_MAT_CONGRUENCE_BASIS_AUTO)
    {
        method = _NMOD_POLY_MAT_CONGRUENCE_BASIS_DAC;
        nleaf = 1;
    }

    if (method == _NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV)
    {
        _nmod_poly_mat_congruence_basis_krylov(P, s0, Fa, fa);
    }
    else
    {
        _congruence_basis_core(P, s, Fa, fa, -1, method, nleaf, chain, prm);

        if (form == POPOV && !nmod_poly_mat_is_popov(P, s0, ROW_LOWER))
        {
            _congruence_basis_data_struct dt = {Fa, fa, 0, method, nleaf, chain, prm};
            /* with the shift -delta the level is max(delta) */
            for (i = 0; i < m; i++)
                dt.e0 = FLINT_MAX(dt.e0, s[i] - s0[i]);
            _nmod_poly_mat_relation_basis_popov(P, s0, s,
                    _nmod_poly_mat_relation_basis_popov_max_ops(m, D),
                    _congruence_basis_callback, &dt);
        }
    }

    /* pivots on the diagonal; rdeg may alias shift */
    if (rdeg != NULL)
        for (i = 0; i < m; i++)
            rdeg[i] = (shift ? shift[i] : 0) + nmod_poly_degree(nmod_poly_mat_entry(P, i, i));

    flint_free(s);
    flint_free(fa);
    nmod_poly_mat_clear(Fa);
}

void
nmod_poly_mat_congruence_basis(nmod_poly_mat_t P, slong * rdeg,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
        const slong * shift, poly_mat_form_t form)
{
    _nmod_poly_mat_congruence_basis_method(P, rdeg, F, moduli, shift, form,
                                           _NMOD_POLY_MAT_CONGRUENCE_BASIS_AUTO, 1);
}

void
nmod_poly_mat_congruence_basis_krylov(nmod_poly_mat_t P,
        const nmod_poly_mat_t F, const nmod_poly_struct * moduli,
        const slong * shift)
{
    _nmod_poly_mat_congruence_basis_method(P, NULL, F, moduli, shift, POPOV,
                                           _NMOD_POLY_MAT_CONGRUENCE_BASIS_KRYLOV, 1);
}
