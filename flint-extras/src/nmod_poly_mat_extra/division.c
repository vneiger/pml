/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <stdlib.h>  /* for qsort */

#include <flint/flint.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/nmod_vec.h>

#include "nmod_poly_mat_division.h"
#include "nmod_poly_mat_forms.h"
#include "nmod_poly_mat_inverse.h"
#include "nmod_poly_mat_linsolve.h"
#include "nmod_poly_mat_multiply.h"
#include "nmod_poly_mat_utils.h"
#include "impl.h"  /* for views */

/* default computation of the remainder: 3 for products by groups of columns,
 * wrapped or low (see _nmod_poly_mat_sub_mul_wrap) */
#define DIVREM_REM_DEFAULT 3

/*------------------------------------------------------------*/
/* groups of close lengths                                    */
/*------------------------------------------------------------*/

/* The rows of A in the series solution, and the columns of B in the
 * products of the remainder, are processed by groups of close lengths (the
 * quotient length a[i] - min(rshift) + 1 of a row, the degree bound of a column
 * of the remainder): sorted by increasing length, a group starting at length
 * v0 receives the next lengths v such that v < 2 v0 or v < gmin, with gmin =
 * DIVREM_GROUP_MIN_ROWS for the rows and DIVREM_GROUP_MIN_COLS for the
 * columns. So all the lengths below gmin are in the first group, and each
 * other group has lengths in [v0, 2 v0). One series solution (resp. one
 * product) is computed per group, at the largest length of the group.
 *
 * Grouping the rows pays when part of the rows of A have a short quotient,
 * and grouping the columns when the column degrees of B are unbalanced.
 *
 * Measured on five machines (2026-12); to be retuned per machine. */
#define DIVREM_GROUP_MIN_ROWS 32
#define DIVREM_GROUP_MIN_COLS 8

typedef struct
{
    slong key;  /* length */
    slong idx;  /* row or column index */
}
_divrem_key_struct;

static int _divrem_key_cmp(const void * a, const void * b)
{
    const _divrem_key_struct * x = a;
    const _divrem_key_struct * y = b;
    if (x->key != y->key)
        return (x->key > y->key) - (x->key < y->key);
    return (x->idx > y->idx) - (x->idx < y->idx);
}

/* sorts v[0..n) by increasing key and splits it into groups as described
 * above, with the minimal length gmin (one group if split is zero): group g
 * is v[start[g]..start[g+1]), start has room for n + 1 entries; returns the
 * number of groups */
static slong _divrem_groups(slong * start, _divrem_key_struct * v, slong n, int split,
                            slong gmin)
{
    slong ng = 0;
    qsort(v, n, sizeof(_divrem_key_struct), _divrem_key_cmp);
    for (slong t = 0; t < n; t++)
        if (t == 0 || (split && v[t].key >= gmin
                       && v[t].key / 2 >= v[start[ng - 1]].key))
            start[ng++] = t;
    start[ng] = n;
    return ng;
}

/*------------------------------------------------------------*/
/* quotient at infinity                                       */
/*------------------------------------------------------------*/

/* B is m x m, A is k x m, Q is k x m and aliases neither; rshift, cshift of
 * length m, NULL meaning zero. If rdeg_{-cshift}(B) == rshift and the
 * (-cshift)-leading matrix L of B is invertible (this is the condition
 * deg(B[i,j]) <= rshift[i] + cshift[j] with the matrix of coefficients of
 * degree rshift[i] + cshift[j] invertible), sets Q to the polynomial part of A
 * B^{-1} and returns 1; otherwise returns 0 and Q is not modified. The rows of
 * A are grouped by quotient length if group is nonzero (see
 * DIVREM_GROUP_MIN_ROWS), otherwise there is one series solution for all of
 * them. See the documentation of nmod_poly_mat_divrem_right_shifts. */
static int _divrem_quotient(nmod_poly_mat_t Q,
                            const nmod_poly_mat_t A,
                            const nmod_poly_mat_t B,
                            const slong * rshift,
                            const slong * cshift,
                            int group)
{
    const slong m = B->r;
    const slong k = A->r;

    if (m == 0)
        return 1;  /* Q has no column */

    /* mcs = -cshift, mrs = -rshift, e = rdeg_{-cshift}(B), a =
     * rdeg_{-cshift}(A); v = rows of A whose quotient may be nonzero, with
     * their quotient length; start = groups of v; idx and act = rows of a
     * group and a on these rows */
    slong * buf = FLINT_ARRAY_ALLOC(3 * m + 4 * k + 1, slong);
    slong * mcs = buf;
    slong * mrs = buf + m;
    slong * e = buf + 2 * m;
    slong * a = buf + 3 * m;
    slong * idx = a + k;
    slong * act = idx + k;
    slong * start = act + k;
    _divrem_key_struct * v = FLINT_ARRAY_ALLOC(FLINT_MAX(k, 1), _divrem_key_struct);
    for (slong j = 0; j < m; j++)
    {
        mcs[j] = cshift ? -cshift[j] : 0;
        mrs[j] = rshift ? -rshift[j] : 0;
    }

    int ok = 1;

    /* the shifts must satisfy rshift = rdeg_{-cshift}(B): otherwise, either
     * some deg(B[i,j]) > rshift[i] + cshift[j], or L has a zero row */
    nmod_poly_mat_row_degree(e, B, mcs);
    for (slong i = 0; i < m && ok; i++)
        if (e[i] != -mrs[i])
            ok = 0;

    /* row i of Q has degree at most a[i] - min(rshift): it is zero if a[i] <
     * min(rshift), which is the case for zero rows of A (a[i] =
     * -max(cshift) - 1, while rshift[l] = rdeg_{-cshift}(B)[l] >= -max(cshift)
     * for nonzero rows of B, and B has no zero row if L is invertible); its
     * length is a[i] - min(rshift) + 1 */
    slong minrs = -mrs[0];
    for (slong j = 1; j < m; j++)
        minrs = FLINT_MIN(minrs, -mrs[j]);

    slong nact = 0;
    if (ok)
    {
        nmod_poly_mat_row_degree(a, A, mcs);
        for (slong i = 0; i < k; i++)
            if (a[i] >= minrs)
            {
                v[nact].key = a[i] - minrs + 1;
                v[nact].idx = i;
                nact++;
            }
    }

    if (ok && nact == 0)
    {
        /* Q is zero, no series solution: L is checked here */
        nmod_mat_t L;
        nmod_mat_init(L, m, m, B->modulus);
        nmod_poly_mat_leading_matrix(L, B, mcs, ROW_LOWER);
        ok = (nmod_mat_rank(L) == m);
        nmod_mat_clear(L);
        if (ok)
            nmod_poly_mat_zero(Q);
    }

    else if (ok)
    {
        /* expansion at infinity: as polynomial matrices in y = 1/x,
         *    Bt = x^{-rshift} B x^{-cshift},  At = x^{-a} A x^{-cshift},
         *    S = At Bt^{-1},
         * with Bt(0) = L, whose invertibility is checked by the series
         * solution of the first group; Bt is reversed once, at the largest
         * precision sigma (nmod_poly_mat_solve_series only reads the
         * coefficients below the precision it is given) */
        const slong ng = _divrem_groups(start, v, nact, group, DIVREM_GROUP_MIN_ROWS);
        const slong sigma = v[nact - 1].key;
        nmod_poly_mat_t Bt;
        nmod_poly_mat_init(Bt, m, m, B->modulus);
        nmod_poly_mat_reverse_trunc(Bt, B, rshift, cshift, sigma);

        for (slong g = 0; g < ng && ok; g++)
        {
            const slong nr = start[g + 1] - start[g];
            const slong sg = v[start[g + 1] - 1].key;
            for (slong t = 0; t < nr; t++)
            {
                idx[t] = v[start[g] + t].idx;
                act[t] = a[idx[t]];
            }

            nmod_poly_mat_t Ag, At, S;
            _nmod_poly_mat_view_init_submatrix(Ag, A, idx, nr, NULL, m);
            nmod_poly_mat_init(At, nr, m, B->modulus);
            nmod_poly_mat_init(S, nr, m, B->modulus);
            nmod_poly_mat_reverse_trunc(At, Ag, act, cshift, sg);
            _nmod_poly_mat_view_clear(Ag);

            ok = nmod_poly_mat_solve_series(S, Bt, At, sg);

            if (ok)
            {
                /* Q[i,j] is the reverse of S[i,j] with respect to a[i] -
                 * rshift[j] */
                if (g == 0)
                    nmod_poly_mat_zero(Q);
                nmod_poly_mat_reverse_trunc(S, S, act, mrs, -1);
                for (slong t = 0; t < nr; t++)
                    for (slong j = 0; j < m; j++)
                        nmod_poly_swap(nmod_poly_mat_entry(Q, idx[t], j),
                                       nmod_poly_mat_entry(S, t, j));
            }
            nmod_poly_mat_clear(At);
            nmod_poly_mat_clear(S);
        }

        nmod_poly_mat_clear(Bt);
    }

    flint_free(v);
    flint_free(buf);
    return ok;
}

/*------------------------------------------------------------*/
/* remainder                                                  */
/*------------------------------------------------------------*/

/* the columns cols[0..nc) of R = A - Q B: if N < 0, by a full product;
 * otherwise, deg(R[:,j]) < bound[j] <= N is known for these columns, and
 * they are computed by _nmod_poly_mat_sub_mul_wrap (rule) if wrap is
 * nonzero, or by one low product Q B[:,cols] modulo x^N, the column j being
 * truncated at bound[j] */
static void _divrem_remainder_columns(nmod_poly_mat_t R,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t Q,
                                      const nmod_poly_mat_t B,
                                      const slong * cols, slong nc,
                                      slong N, const slong * bound, int wrap)
{
    const slong k = A->r;
    nmod_poly_mat_t Bv, P;
    _nmod_poly_mat_view_init_submatrix(Bv, B, NULL, B->r, cols, nc);
    nmod_poly_mat_init(P, k, nc, B->modulus);

    if (N >= 0 && wrap)
    {
        /* P = A[:,cols] - Q B[:,cols], whose entries have length <= N */
        nmod_poly_mat_t Av;
        _nmod_poly_mat_view_init_submatrix(Av, A, NULL, k, cols, nc);
        _nmod_poly_mat_sub_mul_wrap(P, Av, Q, Bv, N, -1);
        _nmod_poly_mat_view_clear(Av);
        _nmod_poly_mat_view_clear(Bv);
        for (slong i = 0; i < k; i++)
            for (slong t = 0; t < nc; t++)
                nmod_poly_swap(nmod_poly_mat_entry(R, i, cols[t]), nmod_poly_mat_entry(P, i, t));
        nmod_poly_mat_clear(P);
        return;
    }

    if (N >= 0)
        nmod_poly_mat_mulmid(P, Q, Bv, 0, N);
    else
        nmod_poly_mat_multiply(P, Q, Bv);
    _nmod_poly_mat_view_clear(Bv);
    for (slong i = 0; i < k; i++)
        for (slong t = 0; t < nc; t++)
        {
            const slong j = cols[t];
            if (N >= 0)
                nmod_poly_sub_series(nmod_poly_mat_entry(R, i, j), nmod_poly_mat_entry(A, i, j),
                                     nmod_poly_mat_entry(P, i, t), bound[j]);
            else
                nmod_poly_sub(nmod_poly_mat_entry(R, i, j), nmod_poly_mat_entry(A, i, j),
                              nmod_poly_mat_entry(P, i, t));
        }
    nmod_poly_mat_clear(P);
}

/* R = A - Q B, for A of size k x n, Q of size k x m, B of size m x n; R
 * (k x n) may alias A, not Q or B. If bound is not NULL, the columns j such
 * that bound[j] >= 0 are those for which deg(R[:,j]) < bound[j] is known.
 * With rem == 0, all columns are computed by a full product; with rem == 1,
 * the columns with a bound are computed by one low product modulo
 * x^max(bound[j]) and truncated at bound[j]; with rem == 2 (resp. 3), the
 * columns with bound 0 are zero, and the others are computed by one low
 * product (resp. one call to _nmod_poly_mat_sub_mul_wrap with its rule) per
 * group of columns of close bounds (see DIVREM_GROUP_MIN_COLS). The columns
 * without bound are computed by a full product. */
static void _divrem_remainder(nmod_poly_mat_t R,
                              const nmod_poly_mat_t A,
                              const nmod_poly_mat_t Q,
                              const nmod_poly_mat_t B,
                              const slong * bound,
                              int rem)
{
    const slong k = A->r;
    const slong n = A->c;
    const slong m = B->r;

    if (k == 0 || n == 0)
        return;

    if (m == 0)
    {
        if (R != A)
            nmod_poly_mat_set(R, A);
        return;
    }

    /* v: the columns with a (nonzero, for rem >= 2) bound; cols: the columns
     * without bound, then the columns of a group; start: the groups of v */
    _divrem_key_struct * v = FLINT_ARRAY_ALLOC(n, _divrem_key_struct);
    slong * cols = FLINT_ARRAY_ALLOC(2 * n + 1, slong);
    slong * start = cols + n;
    slong nb = 0, nu = 0;
    for (slong j = 0; j < n; j++)
    {
        if (rem == 0 || bound == NULL || bound[j] < 0)
            cols[nu++] = j;
        else if (rem >= 2 && bound[j] == 0)
            for (slong i = 0; i < k; i++)
                nmod_poly_zero(nmod_poly_mat_entry(R, i, j));
        else
        {
            v[nb].key = bound[j];
            v[nb].idx = j;
            nb++;
        }
    }

    if (nu > 0)
        _divrem_remainder_columns(R, A, Q, B, cols, nu, -1, NULL, 0);

    if (nb > 0)
    {
        const slong ng = _divrem_groups(start, v, nb, rem >= 2, DIVREM_GROUP_MIN_COLS);
        for (slong g = 0; g < ng; g++)
        {
            const slong nc = start[g + 1] - start[g];
            for (slong t = 0; t < nc; t++)
                cols[t] = v[start[g] + t].idx;
            _divrem_remainder_columns(R, A, Q, B, cols, nc, v[start[g + 1] - 1].key, bound,
                                      rem == 3);
        }
    }

    flint_free(v);
    flint_free(cols);
}

/*------------------------------------------------------------*/
/* division with rshift = 0: schoolbook or series             */
/*------------------------------------------------------------*/

/* Choice between the schoolbook and the series solution, for the shifts
 * rshift = 0 (B column reduced, or the pivot columns of a Popov form): the
 * schoolbook if D sigma <= DIVREM_SCHOOLBOOK_THRES(m, k, b), where D = S / m is
 * the average column degree of B, S being the sum of the column degrees of
 * all its columns (including those outside the pivots, which are part of the
 * products of the schoolbook; zero columns count 0), sigma the largest
 * quotient length, k the number of rows of A with a nonzero quotient and b
 * the number of bits of the modulus. The schoolbook costs about k m (m + S)
 * sigma operations: with unbalanced column degrees, max(cdeg(B))
 * overestimates it (with m = 16, k = 1, column degrees from 0 to 64 and
 * sigma = 80, the schoolbook is 2.4 to 3.3 times faster than the series
 * solution, while max(cdeg(B)) sigma = 5120). Computed as sigma <= m THRES /
 * S, which is sigma <= THRES / D for balanced degrees.
 *
 * Measured on five machines (2026-12); to be retuned per machine. The
 * threshold is larger for moduli of at most 52 bits, where the schoolbook
 * wins up to larger D sigma.
 *
 * If only the quotient is wanted (R is NULL), the schoolbook if k D sigma <=
 * DIVREM_SCHOOLBOOK_QUO_THRES: the series solution then has no product to add
 * for the remainder, while the schoolbook still updates it. Also, the basecase
 * of nmod_poly_mat_solve_series is a similar schoolbook, restricted to the
 * coefficients that matter for Q; the one here only avoids its setup (products
 * of the coefficients of B by L^{-1}), whose cost is shared among the k rows.
 * Measured on one machine (Intel Sapphire Rapids, 2026-12). */
#define DIVREM_SCHOOLBOOK_THRES(m, k, b) \
    (((k) <= 1 && (m) >= 16) ? 4608 : ((b) > 52) ? 512 : 1024)
#define DIVREM_SCHOOLBOOK_QUO_THRES 128

/* Schoolbook division for the shifts rshift = 0. Setup: B is m x n (m >=
 * 1), with m pairwise distinct columns J (J NULL: n = m and J = (0, ...,
 * m-1)) such that deg(B[i, J[l]]) <= c[l] for all i, l, and the matrix L of
 * the coefficients of degree c[l] of the B[i, J[l]] is invertible; the setup
 * stores L^{-1} and the column linearization Bc of B (column j of B with
 * cdeg(B)[j] + 1 coefficients), and returns 0 (with nothing to clear) if the
 * condition does not hold. B is not used afterwards.
 *
 * Run, for A (k x n): Q (k x m, aliasing neither A nor B) receives the
 * quotient of A[:,J] by B[:,J], and R (k x n, may be NULL, may alias A) the
 * remainder A - Q B. Level by level from the top, t = sigma - 1, ..., 0
 * (sigma: the largest quotient length): with V the matrix of the
 * coefficients of degree t + c[l] of the current remainder W[:, J[l]], the
 * coefficient of degree t of Q is Q_t = V L^{-1}, and W -= x^t Q_t B,
 * computed as one product of Q_t by Bc. The rows of A are sorted by
 * decreasing quotient length, so that only those whose quotient has degree
 * at least t take part in level t. */
typedef struct
{
    slong m;
    slong n;
    slong * J;       /* the pivot columns (NULL: 0, ..., m-1) */
    slong * c;       /* their degrees, and mc = -c (2 m entries) */
    slong * orders;  /* cdeg(B) + 1 (n entries), then the offsets of the
                        blocks of Bc (n + 1 entries) */
    int ident;       /* L is the identity */
    nmod_mat_t Linv;
    nmod_mat_t Bc;
}
_divrem_sb_struct;

static void _divrem_sb_clear(_divrem_sb_struct * sb)
{
    flint_free(sb->J);
    flint_free(sb->c);
    flint_free(sb->orders);
    nmod_mat_clear(sb->Linv);
    nmod_mat_clear(sb->Bc);
}

static int _divrem_sb_init(_divrem_sb_struct * sb,
                           const nmod_poly_mat_t B,
                           const slong * J,
                           const slong * c)
{
    const slong m = B->r;
    const slong n = B->c;

    sb->m = m;
    sb->n = n;
    sb->J = NULL;
    if (J != NULL)
    {
        sb->J = FLINT_ARRAY_ALLOC(m, slong);
        for (slong l = 0; l < m; l++)
            sb->J[l] = J[l];
    }
    sb->c = FLINT_ARRAY_ALLOC(2 * m, slong);
    for (slong l = 0; l < m; l++)
    {
        sb->c[l] = c[l];
        sb->c[m + l] = -c[l];
    }
    sb->orders = FLINT_ARRAY_ALLOC(2 * n + 1, slong);
    nmod_mat_init(sb->Linv, m, m, B->modulus);
    nmod_mat_init(sb->Bc, 0, 0, B->modulus);

    /* B[:,J] must have (-c)-row degree zero and an invertible (-c)-leading
     * matrix L */
    int ok = 1;
    slong * e = FLINT_ARRAY_ALLOC(m, slong);
    nmod_poly_mat_t BJ;
    _nmod_poly_mat_view_init_submatrix(BJ, B, NULL, m, J, m);
    nmod_poly_mat_row_degree(e, BJ, sb->c + m);
    for (slong i = 0; i < m && ok; i++)
        if (e[i] != 0)
            ok = 0;
    if (ok)
    {
        nmod_mat_t L;
        nmod_mat_init(L, m, m, B->modulus);
        nmod_poly_mat_leading_matrix(L, BJ, sb->c + m, ROW_LOWER);
        ok = nmod_mat_inv(sb->Linv, L);
        sb->ident = nmod_mat_is_one(L);
        nmod_mat_clear(L);
    }
    _nmod_poly_mat_view_clear(BJ);
    flint_free(e);

    if (!ok)
    {
        _divrem_sb_clear(sb);
        return 0;
    }

    /* column linearization of B: m x T, T = sum(cdeg(B) + 1) */
    slong * orders = sb->orders;
    slong * off = sb->orders + n;
    nmod_poly_mat_column_degree(orders, B, NULL);
    off[0] = 0;
    for (slong j = 0; j < n; j++)
    {
        orders[j] += 1;
        off[j + 1] = off[j] + orders[j];
    }
    nmod_mat_clear(sb->Bc);
    nmod_mat_init(sb->Bc, m, off[n], B->modulus);
    nmod_poly_mat_linearize_columns(sb->Bc, B, orders);
    return 1;
}

static void _divrem_sb_run(nmod_poly_mat_t Q,
                           nmod_poly_mat_t R,
                           const nmod_poly_mat_t A,
                           const _divrem_sb_struct * sb)
{
    const slong k = A->r;
    const slong n = sb->n;
    const slong m = sb->m;
    const slong * J = sb->J;
    const slong * c = sb->c;
    const slong * orders = sb->orders;
    const slong * off = sb->orders + n;
    nmod_t mod;
    nmod_init(&mod, A->modulus);

    /* a = rdeg_{-c}(A[:,J]); v = rows with a nonzero quotient, by decreasing
     * quotient length */
    slong * a = FLINT_ARRAY_ALLOC(FLINT_MAX(k, 1), slong);
    _divrem_key_struct * v = FLINT_ARRAY_ALLOC(FLINT_MAX(k, 1), _divrem_key_struct);
    slong nact = 0;
    {
        nmod_poly_mat_t AJ;
        _nmod_poly_mat_view_init_submatrix(AJ, A, NULL, k, J, m);
        nmod_poly_mat_row_degree(a, AJ, c + m);
        _nmod_poly_mat_view_clear(AJ);
    }
    for (slong i = 0; i < k; i++)
        if (a[i] >= 0)
        {
            v[nact].key = -a[i];
            v[nact].idx = i;
            nact++;
        }
    qsort(v, nact, sizeof(_divrem_key_struct), _divrem_key_cmp);

    /* working remainder W: R, or a copy of A */
    nmod_poly_mat_t Wc;
    nmod_poly_mat_struct * W = R;
    if (R == NULL)
    {
        nmod_poly_mat_init_set(Wc, A);
        W = Wc;
    }
    else if (R != A)
        nmod_poly_mat_set(R, A);
    nmod_poly_mat_zero(Q);

    if (nact > 0)
    {
        const slong sigma = -v[0].key + 1;
        nmod_mat_t V, Qt, P;
        nmod_mat_init(V, nact, m, A->modulus);
        nmod_mat_init(Qt, nact, m, A->modulus);
        nmod_mat_init(P, nact, off[n], A->modulus);

        /* room for the coefficients of the active rows of W and Q,
         * temporarily not normalized: row i of W up to a[i] + orders[j],
         * row i of Q up to a[i] + 1 */
        for (slong t = 0; t < nact; t++)
        {
            const slong i = v[t].idx;
            for (slong j = 0; j < n; j++)
            {
                nmod_poly_struct * w = nmod_poly_mat_entry(W, i, j);
                const slong len = a[i] + orders[j];
                if (w->length < len)
                {
                    nmod_poly_fit_length(w, len);
                    _nmod_vec_zero(w->coeffs + w->length, len - w->length);
                    w->length = len;
                }
            }
            for (slong l = 0; l < m; l++)
            {
                nmod_poly_struct * q = nmod_poly_mat_entry(Q, i, l);
                nmod_poly_fit_length(q, a[i] + 1);
                _nmod_vec_zero(q->coeffs, a[i] + 1);
                q->length = a[i] + 1;
            }
        }

        for (slong d = sigma - 1, nt = 0; d >= 0; d--)
        {
            /* rows whose quotient has degree at least d: the first nt
             * ones (sorted by decreasing degree) */
            while (nt < nact && -v[nt].key >= d)
                nt++;
            nmod_mat_t Vw, Qw, Pw;
            nmod_mat_window_init(Vw, V, 0, 0, nt, m);
            nmod_mat_window_init(Qw, Qt, 0, 0, nt, m);
            nmod_mat_window_init(Pw, P, 0, 0, nt, off[n]);
            for (slong t = 0; t < nt; t++)
                for (slong l = 0; l < m; l++)
                {
                    const slong jl = (J != NULL) ? J[l] : l;
                    nmod_mat_entry(Vw, t, l) =
                        nmod_poly_mat_entry(W, v[t].idx, jl)->coeffs[d + c[l]];
                }
            if (!sb->ident)
                nmod_mat_mul(Qw, Vw, sb->Linv);
            for (slong t = 0; t < nt; t++)
                for (slong l = 0; l < m; l++)
                    nmod_poly_mat_entry(Q, v[t].idx, l)->coeffs[d] =
                        nmod_mat_entry(sb->ident ? Vw : Qw, t, l);
            nmod_mat_mul(Pw, sb->ident ? Vw : Qw, sb->Bc);
            for (slong t = 0; t < nt; t++)
                for (slong j = 0; j < n; j++)
                {
                    nn_ptr w = nmod_poly_mat_entry(W, v[t].idx, j)->coeffs + d;
                    _nmod_vec_sub(w, w, nmod_mat_entry_ptr(Pw, t, off[j]), orders[j], mod);
                }
            nmod_mat_window_clear(Vw);
            nmod_mat_window_clear(Qw);
            nmod_mat_window_clear(Pw);
        }

        for (slong t = 0; t < nact; t++)
        {
            const slong i = v[t].idx;
            for (slong j = 0; j < n; j++)
                _nmod_poly_normalise(nmod_poly_mat_entry(W, i, j));
            for (slong l = 0; l < m; l++)
                _nmod_poly_normalise(nmod_poly_mat_entry(Q, i, l));
        }

        nmod_mat_clear(V);
        nmod_mat_clear(Qt);
        nmod_mat_clear(P);
    }

    if (R == NULL)
        nmod_poly_mat_clear(Wc);
    flint_free(v);
    flint_free(a);
}

/* setup and run: returns 0 if the condition on B, J, c does not hold, and
 * then Q and R are not modified */
static int _divrem_schoolbook(nmod_poly_mat_t Q,
                              nmod_poly_mat_t R,
                              const nmod_poly_mat_t A,
                              const nmod_poly_mat_t B,
                              const slong * J,
                              const slong * c)
{
    _divrem_sb_struct sb;
    if (!_divrem_sb_init(&sb, B, J, c))
        return 0;
    _divrem_sb_run(Q, R, A, &sb);
    _divrem_sb_clear(&sb);
    return 1;
}

/* Division for the shifts rshift = 0, with B (m x n), J and c as in
 * _divrem_schoolbook: Q (k x m) and R (k x n), either may be NULL, may alias
 * A, not B; by the schoolbook (method 2) or the series solution (method 0:
 * rows grouped, 1: not grouped) followed by the remainder (the columns J with
 * bounds c, the other ones by a full product); method < 0: the rule above.
 * Returns 0 if the condition on B and c does not hold (with rshift = 0, this
 * includes any negative c[l], since the column l of L would be zero), and
 * then Q and R are not modified. */
static int _divrem_pivots(nmod_poly_mat_t Q,
                          nmod_poly_mat_t R,
                          const nmod_poly_mat_t A,
                          const nmod_poly_mat_t B,
                          const slong * J,
                          const slong * c,
                          int method,
                          int rem)
{
    const slong k = A->r;
    const slong n = A->c;
    const slong m = B->r;

    for (slong l = 0; l < m; l++)
        if (c[l] < 0)
            return 0;

    if (m == 0)
    {
        if (R != NULL && R != A)
            nmod_poly_mat_set(R, A);
        return 1;  /* Q has no column */
    }

    if (method < 0)
    {
        /* S = sum(cdeg(B)), sigma = largest quotient length (0 if none) */
        slong * buf = FLINT_ARRAY_ALLOC(n + k + m, slong);
        slong * cdeg = buf;
        slong * a = buf + n;
        slong * mc = a + k;
        nmod_poly_mat_t AJ;
        slong S = 0, sigma = 0;
        nmod_poly_mat_column_degree(cdeg, B, NULL);
        for (slong j = 0; j < n; j++)
            S += FLINT_MAX(cdeg[j], 0);
        for (slong l = 0; l < m; l++)
            mc[l] = -c[l];
        _nmod_poly_mat_view_init_submatrix(AJ, A, NULL, k, J, m);
        nmod_poly_mat_row_degree(a, AJ, mc);
        _nmod_poly_mat_view_clear(AJ);
        slong nact = 0;
        for (slong i = 0; i < k; i++)
        {
            sigma = FLINT_MAX(sigma, a[i] + 1);
            nact += (a[i] >= 0);
        }
        const slong T = (R == NULL) ? DIVREM_SCHOOLBOOK_QUO_THRES / FLINT_MAX(nact, 1)
                      : DIVREM_SCHOOLBOOK_THRES(m, nact, FLINT_BIT_COUNT(B->modulus));
        method = (sigma <= m * T / FLINT_MAX(S, 1)) ? 2 : 0;
        flint_free(buf);
    }

    /* the quotient in a temporary: Q may alias A, which is needed for R */
    nmod_poly_mat_t Qt;
    nmod_poly_mat_init(Qt, k, m, B->modulus);
    int ok;

    if (method == 2)
        ok = _divrem_schoolbook(Qt, R, A, B, J, c);
    else
    {
        nmod_poly_mat_t AJ, BJ;
        _nmod_poly_mat_view_init_submatrix(AJ, A, NULL, k, J, m);
        _nmod_poly_mat_view_init_submatrix(BJ, B, NULL, m, J, m);
        ok = _divrem_quotient(Qt, AJ, BJ, NULL, c, method == 0);
        _nmod_poly_mat_view_clear(AJ);
        _nmod_poly_mat_view_clear(BJ);

        if (ok && R != NULL)
        {
            /* columns J: deg(R[:, J[l]]) < c[l]; no bound on the other ones */
            slong * bound = FLINT_ARRAY_ALLOC(n, slong);
            for (slong j = 0; j < n; j++)
                bound[j] = -1;
            for (slong l = 0; l < m; l++)
                bound[(J != NULL) ? J[l] : l] = c[l];
            _divrem_remainder(R, A, Qt, B, bound, rem);
            flint_free(bound);
        }
    }

    if (ok && Q != NULL)
        nmod_poly_mat_swap_entrywise(Q, Qt);
    nmod_poly_mat_clear(Qt);
    return ok;
}

/* checks the options method and rem of the underscore variants, and sets
 * their default values */
static void _divrem_options(int * method, int * rem)
{
    if (*method > 2 || *rem > 3)
        flint_throw(FLINT_ERROR, "Exception (nmod_poly_mat division). Invalid option "
                    "(method %d, rem %d).\n", *method, *rem);
    if (*method < 0)
        *method = -1;  /* rule, see DIVREM_SCHOOLBOOK_THRES */
    if (*rem < 0)
        *rem = DIVREM_REM_DEFAULT;
}

/*------------------------------------------------------------*/
/* division with given shifts                                 */
/*------------------------------------------------------------*/

int _nmod_poly_mat_divrem_right_shifts(nmod_poly_mat_t Q,
                                       nmod_poly_mat_t R,
                                       const nmod_poly_mat_t A,
                                       const nmod_poly_mat_t B,
                                       const slong * rshift,
                                       const slong * cshift,
                                       int method,
                                       int rem)
{
    const slong k = A->r;
    const slong m = B->r;

    _divrem_options(&method, &rem);

    /* rshift = (v, ..., v), the same as the shifts 0 and cshift + v:
     * schoolbook or series */
    const slong v = (rshift != NULL && m > 0) ? rshift[0] : 0;
    int constant_rshift = 1;
    for (slong i = 1; rshift != NULL && i < m && constant_rshift; i++)
        if (rshift[i] != v)
            constant_rshift = 0;
    if (constant_rshift)
    {
        slong * c = FLINT_ARRAY_ALLOC(FLINT_MAX(m, 1), slong);
        for (slong j = 0; j < m; j++)
            c[j] = (cshift ? cshift[j] : 0) + v;
        const int ok = _divrem_pivots(Q, R, A, B, NULL, c, method, rem);
        flint_free(c);
        return ok;
    }

    /* the quotient in a temporary: Q may alias A, which is needed for R */
    nmod_poly_mat_t Qt;
    nmod_poly_mat_init(Qt, k, m, B->modulus);
    const int ok = _divrem_quotient(Qt, A, B, rshift, cshift, method != 1);

    if (ok)
    {
        if (R != NULL)
        {
            /* deg(R[:,j]) < cdeg(B)[j], which is nonnegative since L is
             * invertible */
            slong * cdeg = FLINT_ARRAY_ALLOC(FLINT_MAX(m, 1), slong);
            nmod_poly_mat_column_degree(cdeg, B, NULL);
            _divrem_remainder(R, A, Qt, B, cdeg, rem);
            flint_free(cdeg);
        }
        if (Q != NULL)
            nmod_poly_mat_swap_entrywise(Q, Qt);
    }

    nmod_poly_mat_clear(Qt);
    return ok;
}

int nmod_poly_mat_divrem_right_shifts(nmod_poly_mat_t Q,
                                      nmod_poly_mat_t R,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t B,
                                      const slong * rshift,
                                      const slong * cshift)
{
    return _nmod_poly_mat_divrem_right_shifts(Q, R, A, B, rshift, cshift, -1, -1);
}

/*------------------------------------------------------------*/
/* column reduced divisor                                     */
/*------------------------------------------------------------*/

/* For m = 1 (B = [b]), the default computes the quotient and remainder of each
 * entry of A by b with nmod_poly_divrem when deg(b) < DIVREM_ENTRYWISE_DEG or
 * when the quotient is short, lq <= deg(b) / DIVREM_ENTRYWISE_QUO_RATIO, with
 * lq = max_i deg(A[i,0]) - deg(b) + 1 the largest quotient length; it uses
 * the matrix code otherwise.
 *
 * Measured on five machines (2026-12); to be retuned per machine. */
#define DIVREM_ENTRYWISE_DEG 256
#define DIVREM_ENTRYWISE_QUO_RATIO 4

int _nmod_poly_mat_divrem_right_column_reduced(nmod_poly_mat_t Q,
                                               nmod_poly_mat_t R,
                                               const nmod_poly_mat_t A,
                                               const nmod_poly_mat_t B,
                                               int method,
                                               int rem)
{
    const slong k = A->r;
    const slong m = B->r;

    _divrem_options(&method, &rem);

    if (m == 1 && method < 0)
    {
        const nmod_poly_struct * b = nmod_poly_mat_entry(B, 0, 0);
        if (nmod_poly_is_zero(b))
            return 0;
        const slong db = nmod_poly_degree(b);
        const slong lq = nmod_poly_mat_max_length(A) - db;  /* largest quotient length */
        if (db < DIVREM_ENTRYWISE_DEG || lq <= db / DIVREM_ENTRYWISE_QUO_RATIO)
        {
            nmod_poly_t q, r;
            nmod_poly_init_mod(q, b->mod);
            nmod_poly_init_mod(r, b->mod);
            for (slong i = 0; i < k; i++)
            {
                nmod_poly_divrem(q, r, nmod_poly_mat_entry(A, i, 0), b);
                if (Q != NULL)
                    nmod_poly_swap(nmod_poly_mat_entry(Q, i, 0), q);
                if (R != NULL)
                    nmod_poly_swap(nmod_poly_mat_entry(R, i, 0), r);
            }
            nmod_poly_clear(q);
            nmod_poly_clear(r);
            return 1;
        }
    }

    /* zero column: cdeg -1, rejected by _divrem_pivots */
    slong * cdeg = FLINT_ARRAY_ALLOC(FLINT_MAX(m, 1), slong);
    nmod_poly_mat_column_degree(cdeg, B, NULL);
    const int ok = _divrem_pivots(Q, R, A, B, NULL, cdeg, method, rem);
    flint_free(cdeg);
    return ok;
}

int nmod_poly_mat_divrem_right_column_reduced(nmod_poly_mat_t Q,
                                              nmod_poly_mat_t R,
                                              const nmod_poly_mat_t A,
                                              const nmod_poly_mat_t B)
{
    return _nmod_poly_mat_divrem_right_column_reduced(Q, R, A, B, -1, -1);
}

/*------------------------------------------------------------*/
/* row reduced divisor                                        */
/*------------------------------------------------------------*/

/* B (m x n, m >= 1): if B has full row rank and is shift-row reduced, sets
 * J (m entries) to m columns such that the shift-leading matrix L of B
 * restricted to them is invertible, and returns 1; otherwise returns 0. J is
 * the shift-pivot index (ROW_LOWER) if it has pairwise distinct entries (B
 * is in shift-weak Popov form; then L[:,J] is triangular up to permutation,
 * with a nonzero diagonal), and otherwise the column rank profile of L (its
 * first independent columns, the pivots of its reduced row echelon form). */
static int _row_reduced_columns(slong * J, const nmod_poly_mat_t B, const slong * shift)
{
    const slong m = B->r;
    const slong n = B->c;
    slong * pdeg = FLINT_ARRAY_ALLOC(m, slong);
    char * seen = flint_calloc(FLINT_MAX(n, 1), 1);
    int res = 1, wpopov = 1;

    if ((slong) nmod_poly_mat_pivot_profile(J, pdeg, B, shift, ROW_LOWER) != m)
        res = 0;  /* zero row */
    for (slong i = 0; i < m && res && wpopov; i++)
    {
        if (seen[J[i]])
            wpopov = 0;
        seen[J[i]] = 1;
    }

    if (res && !wpopov)
    {
        nmod_mat_t L;
        nmod_mat_init(L, m, n, B->modulus);
        nmod_poly_mat_leading_matrix(L, B, shift, ROW_LOWER);
        if (nmod_mat_rref(L) != m)
            res = 0;
        else
            for (slong i = 0; i < m; i++)
            {
                slong j = 0;
                while (nmod_mat_entry(L, i, j) == 0)
                    j++;
                J[i] = j;
            }
        nmod_mat_clear(L);
    }

    flint_free(seen);
    flint_free(pdeg);
    return res;
}

int _nmod_poly_mat_divrem_right_row_reduced(nmod_poly_mat_t Q,
                                            nmod_poly_mat_t R,
                                            slong * pivind,
                                            const nmod_poly_mat_t A,
                                            const nmod_poly_mat_t B,
                                            const slong * shift,
                                            int method,
                                            int rem)
{
    const slong k = A->r;
    const slong n = A->c;
    const slong m = B->r;

    _divrem_options(&method, &rem);

    if (m == 0)
    {
        if (R != NULL && R != A)
            nmod_poly_mat_set(R, A);
        return 1;  /* Q has no column */
    }

    /* J, d = rdeg_shift(B), cs = -shift[J] */
    slong * buf = FLINT_ARRAY_ALLOC(3 * m + n, slong);
    slong * J = buf;
    slong * d = buf + m;
    slong * cs = buf + 2 * m;
    slong * bound = buf + 3 * m;
    int ok = _row_reduced_columns(J, B, shift);

    if (ok)
    {
        nmod_poly_mat_row_degree(d, B, shift);
        int constant_d = 1;
        for (slong l = 0; l < m; l++)
        {
            cs[l] = shift ? -shift[J[l]] : 0;
            if (d[l] != d[0])
                constant_d = 0;
        }

        if (constant_d)
        {
            /* the same as the shifts 0 and cs + d[0]: deg(B[i,J[l]]) <=
             * cs[l] + d[0] (which is thus nonnegative) */
            for (slong l = 0; l < m; l++)
                cs[l] += d[0];
            ok = _divrem_pivots(Q, R, A, B, J, cs, method, rem);
        }
        else
        {
            /* B[:,J] is (-cs)-row reduced with (-cs)-row degree d: quotient
             * with the shifts (d, cs); deg(R[:,J[l]]) < cdeg(B)[J[l]], no
             * bound on the other columns */
            nmod_poly_mat_t Qt, AJ, BJ;
            nmod_poly_mat_init(Qt, k, m, B->modulus);
            _nmod_poly_mat_view_init_submatrix(AJ, A, NULL, k, J, m);
            _nmod_poly_mat_view_init_submatrix(BJ, B, NULL, m, J, m);
            ok = _divrem_quotient(Qt, AJ, BJ, d, cs, method != 1);
            _nmod_poly_mat_view_clear(AJ);
            _nmod_poly_mat_view_clear(BJ);
            if (ok && R != NULL)
            {
                nmod_poly_mat_column_degree(bound, B, NULL);
                char * inJ = flint_calloc(n, 1);
                for (slong l = 0; l < m; l++)
                    inJ[J[l]] = 1;
                for (slong j = 0; j < n; j++)
                    if (!inJ[j])
                        bound[j] = -1;
                flint_free(inJ);
                _divrem_remainder(R, A, Qt, B, bound, rem);
            }
            if (ok && Q != NULL)
                nmod_poly_mat_swap_entrywise(Q, Qt);
            nmod_poly_mat_clear(Qt);
        }
    }

    if (ok && pivind != NULL)
        for (slong l = 0; l < m; l++)
            pivind[l] = J[l];

    flint_free(buf);
    return ok;
}

int nmod_poly_mat_divrem_right_row_reduced(nmod_poly_mat_t Q,
                                           nmod_poly_mat_t R,
                                           const nmod_poly_mat_t A,
                                           const nmod_poly_mat_t B,
                                           const slong * shift)
{
    return _nmod_poly_mat_divrem_right_row_reduced(Q, R, NULL, A, B, shift, -1, -1);
}

/*------------------------------------------------------------*/
/* normal form: direct method                                 */
/*------------------------------------------------------------*/

int _nmod_poly_mat_reduce_with_pivots(nmod_poly_mat_t R,
                                      nmod_poly_mat_t Q,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t B,
                                      const slong * pivind,
                                      const slong * pivdeg,
                                      int method,
                                      int rem)
{
    _divrem_options(&method, &rem);

    /* (Q, R[:,J]) = division of A[:,J] by B[:,J], shifts rshift = 0, cshift
     * = pivdeg; the other columns of R are those of A - Q B */
    return _divrem_pivots(Q, R, A, B, pivind, pivdeg, method, rem);
}

int nmod_poly_mat_reduce_with_pivots(nmod_poly_mat_t R,
                                     nmod_poly_mat_t Q,
                                     const nmod_poly_mat_t A,
                                     const nmod_poly_mat_t B,
                                     const slong * pivind,
                                     const slong * pivdeg)
{
    return _nmod_poly_mat_reduce_with_pivots(R, Q, A, B, pivind, pivdeg, -1, -1);
}

/*------------------------------------------------------------*/
/* normal form: Popov and weak Popov forms                    */
/*------------------------------------------------------------*/

/* W (r x n) in weak Popov form with pivot index pivind and pivot degree
 * pivdeg: returns 1 if W[:,pivind] has (-pivdeg)-row degree zero, that is, if
 * the direct method applies to W (the transformation from W to its Popov form
 * is then constant); this is the excess computed in
 * _nmod_poly_mat_popov_from_weak_popov */
static int _pivot_columns_reduced(const nmod_poly_mat_t W,
                                  const slong * pivind,
                                  const slong * pivdeg)
{
    const slong r = W->r;
    if (r == 0)
        return 1;
    slong * buf = FLINT_ARRAY_ALLOC(2 * r, slong);
    slong * mdeg = buf;
    slong * exc = buf + r;
    for (slong l = 0; l < r; l++)
        mdeg[l] = -pivdeg[l];
    nmod_poly_mat_t WJ;
    _nmod_poly_mat_view_init_submatrix(WJ, W, NULL, r, pivind, r);
    nmod_poly_mat_row_degree(exc, WJ, mdeg);
    _nmod_poly_mat_view_clear(WJ);
    int res = 1;
    for (slong i = 0; i < r && res; i++)
        if (exc[i] != 0)
            res = 0;
    flint_free(buf);
    return res;
}

/* Row-wise (orient ROW_LOWER or ROW_UPPER). W (r x n) is in shift-weak Popov
 * form with pivot index pivind and pivot degree pivdeg (no zero row,
 * pairwise distinct pivots). Computes the normal form R of A (k x n) and, if
 * Q is not NULL, Q = Q' U, where A = Q' W + R and U (r x mq) is given (U
 * NULL: the identity, Q is then k x r). If the direct method does not apply
 * to W: returns 0 if normalize is zero (outputs not modified); otherwise W is
 * normalized in a copy, with the transformation applied to a copy of U.
 * Returns 1 on success. Q must not alias U. */
static int _reduce_wpopov_rowwise(nmod_poly_mat_t R,
                                  nmod_poly_mat_t Q,
                                  const nmod_poly_mat_t A,
                                  const nmod_poly_mat_t W,
                                  const slong * pivind,
                                  const slong * pivdeg,
                                  const nmod_poly_mat_t U,
                                  const slong * shift,
                                  orientation_t orient,
                                  int normalize,
                                  int method,
                                  int rem)
{
    const slong k = A->r;
    const slong r = W->r;
    const ulong mod = W->modulus;
    const int direct = _pivot_columns_reduced(W, pivind, pivdeg);
    nmod_poly_mat_t Wn, T, Qr;
    const nmod_poly_mat_struct * Wd = W;
    const nmod_poly_mat_struct * Td = U;

    if (!direct && !normalize)
        return 0;

    if (!direct)
    {
        /* copy of W normalized, with the transformation applied to a copy
         * of U (or to the identity) */
        nmod_poly_mat_init_set(Wn, W);
        if (Q != NULL)
        {
            if (U != NULL)
                nmod_poly_mat_init_set(T, U);
            else
            {
                nmod_poly_mat_init(T, r, r, mod);
                nmod_poly_mat_one(T);
            }
            Td = T;
        }
        _nmod_poly_mat_popov_from_weak_popov(Wn, shift, (Q != NULL) ? T : NULL,
                                             pivind, pivdeg, -1, orient);
        Wd = Wn;
    }

    if (Q != NULL)
        nmod_poly_mat_init(Qr, k, r, mod);
    /* cannot fail: Wd[:,pivind] has (-pivdeg)-row degree 0 and its leading
     * matrix is the (constant) transformation to Popov */
    _nmod_poly_mat_reduce_with_pivots(R, (Q != NULL) ? Qr : NULL, A, Wd,
                                      pivind, pivdeg, method, rem);
    if (Q != NULL)
    {
        if (Td != NULL)
            nmod_poly_mat_multiply(Q, Qr, Td);
        else
            nmod_poly_mat_swap_entrywise(Q, Qr);
        nmod_poly_mat_clear(Qr);
    }

    if (!direct)
    {
        nmod_poly_mat_clear(Wn);
        if (Q != NULL)
            nmod_poly_mat_clear(T);
    }
    return 1;
}

/* the transposes, for the column-wise orientations: calls fun on A^T and
 * B^T with the row-wise orientation, R^T and Q^T as outputs */
typedef slong (*_reduce_rowwise_fn)(nmod_poly_mat_t, nmod_poly_mat_t,
                                     const nmod_poly_mat_t, const nmod_poly_mat_t,
                                     const slong *, orientation_t, int, int);

static slong _reduce_transposed(nmod_poly_mat_t R,
                                nmod_poly_mat_t Q,
                                const nmod_poly_mat_t A,
                                const nmod_poly_mat_t B,
                                const slong * shift,
                                orientation_t orient,
                                int method,
                                int rem,
                                _reduce_rowwise_fn fun,
                                slong fail)
{
    const ulong mod = B->modulus;
    nmod_poly_mat_t At, Bt, Rt, Qt;
    nmod_poly_mat_init(At, A->c, A->r, mod);
    nmod_poly_mat_init(Bt, B->c, B->r, mod);
    nmod_poly_mat_transpose(At, A);
    nmod_poly_mat_transpose(Bt, B);
    if (R != NULL)
        nmod_poly_mat_init(Rt, A->c, A->r, mod);
    if (Q != NULL)
        nmod_poly_mat_init(Qt, A->c, B->c, mod);

    const slong res = fun((R != NULL) ? Rt : NULL, (Q != NULL) ? Qt : NULL, At, Bt, shift,
                          (orient == COL_UPPER) ? ROW_LOWER : ROW_UPPER, method, rem);

    if (R != NULL)
    {
        if (res != fail)
            nmod_poly_mat_transpose(R, Rt);
        nmod_poly_mat_clear(Rt);
    }
    if (Q != NULL)
    {
        if (res != fail)
            nmod_poly_mat_transpose(Q, Qt);
        nmod_poly_mat_clear(Qt);
    }
    nmod_poly_mat_clear(At);
    nmod_poly_mat_clear(Bt);
    return res;
}

/* row-wise: W in shift-weak Popov form (or Popov form if normalize is
 * zero), checked to have no zero row and pairwise distinct pivots */
static slong _reduce_wpopov_checked(nmod_poly_mat_t R,
                                    nmod_poly_mat_t Q,
                                    const nmod_poly_mat_t A,
                                    const nmod_poly_mat_t W,
                                    const slong * shift,
                                    orientation_t orient,
                                    int normalize,
                                    int method,
                                    int rem)
{
    const slong r = W->r;
    const slong n = W->c;
    slong * buf = FLINT_ARRAY_ALLOC(2 * FLINT_MAX(r, 1), slong);
    slong * pivind = buf;
    slong * pivdeg = buf + FLINT_MAX(r, 1);
    char * seen = flint_calloc(FLINT_MAX(n, 1), 1);
    int ok = ((slong) nmod_poly_mat_pivot_profile(pivind, pivdeg, W, shift, orient) == r);
    for (slong i = 0; i < r && ok; i++)
    {
        if (seen[pivind[i]])
            ok = 0;
        seen[pivind[i]] = 1;
    }
    if (ok)
        ok = _reduce_wpopov_rowwise(R, Q, A, W, pivind, pivdeg, NULL, shift, orient,
                                    normalize, method, rem);
    flint_free(seen);
    flint_free(buf);
    return ok;
}

static slong _reduce_popov_rowwise(nmod_poly_mat_t R, nmod_poly_mat_t Q,
                                   const nmod_poly_mat_t A, const nmod_poly_mat_t P,
                                   const slong * shift, orientation_t orient,
                                   int method, int rem)
{
    return _reduce_wpopov_checked(R, Q, A, P, shift, orient, 0, method, rem);
}

static slong _reduce_weak_popov_rowwise(nmod_poly_mat_t R, nmod_poly_mat_t Q,
                                        const nmod_poly_mat_t A, const nmod_poly_mat_t W,
                                        const slong * shift, orientation_t orient,
                                        int method, int rem)
{
    return _reduce_wpopov_checked(R, Q, A, W, shift, orient, 1, method, rem);
}

int nmod_poly_mat_reduce_popov(nmod_poly_mat_t R,
                               nmod_poly_mat_t Q,
                               const nmod_poly_mat_t A,
                               const nmod_poly_mat_t P,
                               const slong * shift,
                               orientation_t orient)
{
    if (orient == ROW_LOWER || orient == ROW_UPPER)
        return _reduce_popov_rowwise(R, Q, A, P, shift, orient, -1, -1);
    return _reduce_transposed(R, Q, A, P, shift, orient, -1, -1, _reduce_popov_rowwise, 0);
}

int nmod_poly_mat_reduce_weak_popov(nmod_poly_mat_t R,
                                    nmod_poly_mat_t Q,
                                    const nmod_poly_mat_t A,
                                    const nmod_poly_mat_t W,
                                    const slong * shift,
                                    orientation_t orient)
{
    if (orient == ROW_LOWER || orient == ROW_UPPER)
        return _reduce_weak_popov_rowwise(R, Q, A, W, shift, orient, -1, -1);
    return _reduce_transposed(R, Q, A, W, shift, orient, -1, -1, _reduce_weak_popov_rowwise, 0);
}

/*------------------------------------------------------------*/
/* normal form: any matrix                                    */
/*------------------------------------------------------------*/

/* row-wise version of _nmod_poly_mat_reduce (orient is ROW_LOWER or
 * ROW_UPPER) */
static slong _reduce_rowwise(nmod_poly_mat_t R,
                             nmod_poly_mat_t Q,
                             const nmod_poly_mat_t A,
                             const nmod_poly_mat_t B,
                             const slong * shift,
                             orientation_t orient,
                             int method,
                             int rem)
{
    const slong k = A->r;
    const slong n = B->c;
    const slong m = B->r;
    const ulong mod = B->modulus;

    slong * buf = FLINT_ARRAY_ALLOC(3 * FLINT_MAX(m, 1) + FLINT_MAX(n, 1), slong);
    slong * pivind = buf;
    slong * pivdeg = buf + FLINT_MAX(m, 1);
    slong * rows = buf + 2 * FLINT_MAX(m, 1);
    slong * seen = buf + 3 * FLINT_MAX(m, 1);

    /* are the nonzero rows of B in shift-weak Popov form? */
    nmod_poly_mat_pivot_profile(pivind, pivdeg, B, shift, orient);
    for (slong j = 0; j < n; j++)
        seen[j] = 0;
    slong r = 0;
    int wpopov = 1;
    for (slong i = 0; i < m && wpopov; i++)
        if (pivdeg[i] >= 0)
        {
            if (seen[pivind[i]])
                wpopov = 0;
            else
            {
                seen[pivind[i]] = 1;
                rows[r] = i;
                pivind[r] = pivind[i];
                pivdeg[r] = pivdeg[i];
                r++;
            }
        }

    if (wpopov)
    {
        /* W = B[rows,:] (a view if r < m), rank r; Q[:,rows] = Q' */
        nmod_poly_mat_t Wv, Qr;
        if (r < m)
            _nmod_poly_mat_view_init_submatrix(Wv, B, rows, r, NULL, n);
        if (Q != NULL)
            nmod_poly_mat_init(Qr, k, r, mod);
        if (R != NULL || Q != NULL)
            _reduce_wpopov_rowwise(R, (Q != NULL) ? Qr : NULL, A, (r < m) ? Wv : B,
                                   pivind, pivdeg, NULL, shift, orient, 1, method, rem);
        if (Q != NULL)
        {
            nmod_poly_mat_zero(Q);
            for (slong i = 0; i < k; i++)
                for (slong t = 0; t < r; t++)
                    nmod_poly_swap(nmod_poly_mat_entry(Q, i, rows[t]),
                                   nmod_poly_mat_entry(Qr, i, t));
            nmod_poly_mat_clear(Qr);
        }
        if (r < m)
            _nmod_poly_mat_view_clear(Wv);
    }

    else
    {
        /* ordered weak Popov form W = U B, rank r, nonzero rows on top;
         * Q = Q' U[0:r,:] */
        nmod_poly_mat_t W, U, Wtop, Utop;
        nmod_poly_mat_init_set(W, B);
        if (Q != NULL)
        {
            nmod_poly_mat_init(U, m, m, mod);
            nmod_poly_mat_one(U);
        }
        r = nmod_poly_mat_ordered_weak_popov_iter(W, shift, (Q != NULL) ? U : NULL,
                                                  pivind, NULL, orient);
        nmod_poly_mat_window_init(Wtop, W, 0, 0, r, n);
        if (Q != NULL)
            nmod_poly_mat_window_init(Utop, U, 0, 0, r, m);
        for (slong i = 0; i < r; i++)
            pivdeg[i] = nmod_poly_degree(nmod_poly_mat_entry(W, i, pivind[i]));

        if (R != NULL || Q != NULL)
            _reduce_wpopov_rowwise(R, Q, A, Wtop, pivind, pivdeg, (Q != NULL) ? Utop : NULL,
                                   shift, orient, 1, method, rem);

        nmod_poly_mat_window_clear(Wtop);
        nmod_poly_mat_clear(W);
        if (Q != NULL)
        {
            nmod_poly_mat_window_clear(Utop);
            nmod_poly_mat_clear(U);
        }
    }

    flint_free(buf);
    return r;
}

slong _nmod_poly_mat_reduce(nmod_poly_mat_t R,
                            nmod_poly_mat_t Q,
                            const nmod_poly_mat_t A,
                            const nmod_poly_mat_t B,
                            const slong * shift,
                            orientation_t orient,
                            int method,
                            int rem)
{
    _divrem_options(&method, &rem);

    if (orient == ROW_LOWER || orient == ROW_UPPER)
        return _reduce_rowwise(R, Q, A, B, shift, orient, method, rem);
    return _reduce_transposed(R, Q, A, B, shift, orient, method, rem, _reduce_rowwise, -1);
}

slong nmod_poly_mat_reduce(nmod_poly_mat_t R,
                           nmod_poly_mat_t Q,
                           const nmod_poly_mat_t A,
                           const nmod_poly_mat_t B,
                           const slong * shift,
                           orientation_t orient)
{
    return _nmod_poly_mat_reduce(R, Q, A, B, shift, orient, -1, -1);
}

/*------------------------------------------------------------*/
/* division with remainder: general interface                 */
/*------------------------------------------------------------*/

/* B square m x m, m >= 1: column reduced form Bc = B V with V unimodular, as
 * Bc = W^T with W = U B^T a weak Popov form of B^T (and V = U^T); if B is
 * nonsingular, sets Q (k x m) to the quotient at infinity of A V by Bc, which
 * is the polynomial part of A B^{-1} = (A V) Bc^{-1}, and returns 1;
 * otherwise returns 0 */
static int _quotient_column_reduction(nmod_poly_mat_t Q,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t B,
                                      int group)
{
    const slong m = B->r;
    const ulong mod = B->modulus;
    nmod_poly_mat_t W, U;
    nmod_poly_mat_init(W, m, m, mod);
    nmod_poly_mat_init(U, m, m, mod);
    nmod_poly_mat_transpose(W, B);
    nmod_poly_mat_one(U);
    slong * buf = FLINT_ARRAY_ALLOC(2 * m, slong);
    slong * pivind = buf;
    slong * cdeg = buf + m;

    int ok = (nmod_poly_mat_weak_popov_iter(W, NULL, U, pivind, NULL, ROW_LOWER) == m);

    if (ok)
    {
        /* W is row reduced: Bc = W^T is column reduced, cdeg(Bc) = rdeg(W) */
        nmod_poly_mat_t Bc, AV;
        nmod_poly_mat_init(Bc, m, m, mod);
        nmod_poly_mat_init(AV, A->r, m, mod);
        nmod_poly_mat_transpose(Bc, W);
        nmod_poly_mat_transpose(W, U);  /* W = V */
        nmod_poly_mat_multiply(AV, A, W);
        nmod_poly_mat_column_degree(cdeg, Bc, NULL);
        ok = _divrem_quotient(Q, AV, Bc, NULL, cdeg, group);
        nmod_poly_mat_clear(Bc);
        nmod_poly_mat_clear(AV);
    }

    flint_free(buf);
    nmod_poly_mat_clear(W);
    nmod_poly_mat_clear(U);
    return ok;
}

int _nmod_poly_mat_divrem_right(nmod_poly_mat_t Q,
                                nmod_poly_mat_t R,
                                const nmod_poly_mat_t A,
                                const nmod_poly_mat_t B,
                                int method,
                                int rem,
                                int potentials,
                                int * path)
{
    const slong k = A->r;
    const slong n = A->c;
    const slong m = B->r;
    const ulong mod = B->modulus;
    int p = NMOD_POLY_MAT_DIVREM_PATH_NORMAL_FORM;

    _divrem_options(&method, &rem);

    /* results in temporaries, moved to Q and R on success */
    nmod_poly_mat_t Qt, Rt;
    nmod_poly_mat_init(Qt, k, m, mod);
    nmod_poly_mat_init(Rt, k, n, mod);
    nmod_poly_mat_struct * Rw = (R != NULL) ? Rt : NULL;
    slong * cdeg = FLINT_ARRAY_ALLOC(FLINT_MAX(n, 1), slong);
    nmod_poly_mat_column_degree(cdeg, B, NULL);
    int ok = 0, done = 0;

    /* square: quotient at infinity, if B is nonsingular */
    if (m == n)
    {
        if (m == 0)
        {
            ok = done = 1;
            p = NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCED;
        }
        else if ((m == 1 && !nmod_poly_is_zero(nmod_poly_mat_entry(B, 0, 0)))
                 || (m > 1 && nmod_poly_mat_is_reduced(B, NULL, COL_UPPER)))
        {
            ok = done = _nmod_poly_mat_divrem_right_column_reduced(Qt, Rw, A, B, method, rem);
            p = NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCED;
        }
        else if (m > 1 && nmod_poly_mat_is_reduced(B, NULL, ROW_LOWER))
        {
            ok = done = _nmod_poly_mat_divrem_right_row_reduced(Qt, Rw, NULL, A, B, NULL,
                                                                method, rem);
            p = NMOD_POLY_MAT_DIVREM_PATH_ROW_REDUCED;
        }
        else if (m > 1)
        {
            /* shifts from the dual potentials of the assignment problem on
             * the degrees of B: valid if the bound on deg(det(B)) is
             * reached (generic coefficients for this degree pattern) */
            if (potentials)
            {
                slong * pot = FLINT_ARRAY_ALLOC(2 * m, slong);
                if (_nmod_poly_mat_degree_det_bound_potentials(pot, pot + m, NULL, B, NULL,
                                                               ROW_LOWER) >= 0)
                    ok = done = _nmod_poly_mat_divrem_right_shifts(Qt, Rw, A, B, pot, pot + m,
                                                                   method, rem);
                flint_free(pot);
                p = NMOD_POLY_MAT_DIVREM_PATH_POTENTIALS;
            }
            if (!done)
            {
                ok = _quotient_column_reduction(Qt, A, B, method != 1);
                if (ok)
                {
                    /* B nonsingular: deg(R[:,j]) < cdeg(B)[j] */
                    if (R != NULL)
                        _divrem_remainder(Rt, A, Qt, B, cdeg, rem);
                    done = 1;
                    p = NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCTION;
                }
            }
        }
    }

    /* rectangular or singular: normal form for the shift -cdeg(B); a zero
     * column of B gets the shift 1, and the remainder must be zero on it
     * (this is the degree condition deg(R[:,j]) < max(cdeg(B)[j], 0); note
     * that SageMath tests cdeg(R)[j] < cdeg(B)[j] with the degree -1 for zero
     * polynomials, which rejects any B with a zero column) */
    if (!done)
    {
        slong * shift = FLINT_ARRAY_ALLOC(FLINT_MAX(n, 1), slong);
        slong * cdegR = FLINT_ARRAY_ALLOC(FLINT_MAX(n, 1), slong);
        for (slong j = 0; j < n; j++)
            shift[j] = -cdeg[j];
        _nmod_poly_mat_reduce(Rt, Qt, A, B, shift, ROW_LOWER, method, rem);
        nmod_poly_mat_column_degree(cdegR, Rt, NULL);
        ok = 1;
        for (slong j = 0; j < n && ok; j++)
            if (cdegR[j] >= FLINT_MAX(cdeg[j], 0))
                ok = 0;
        flint_free(shift);
        flint_free(cdegR);
        p = NMOD_POLY_MAT_DIVREM_PATH_NORMAL_FORM;
    }

    if (ok)
    {
        if (Q != NULL)
            nmod_poly_mat_swap_entrywise(Q, Qt);
        if (R != NULL)
            nmod_poly_mat_swap_entrywise(R, Rt);
    }
    if (path != NULL)
        *path = p;

    flint_free(cdeg);
    nmod_poly_mat_clear(Qt);
    nmod_poly_mat_clear(Rt);
    return ok;
}

int nmod_poly_mat_divrem_right(nmod_poly_mat_t Q,
                               nmod_poly_mat_t R,
                               const nmod_poly_mat_t A,
                               const nmod_poly_mat_t B)
{
    return _nmod_poly_mat_divrem_right(Q, R, A, B, -1, -1, 1, NULL);
}

int nmod_poly_mat_divrem_left(nmod_poly_mat_t Q,
                              nmod_poly_mat_t R,
                              const nmod_poly_mat_t A,
                              const nmod_poly_mat_t B)
{
    /* A^T = Q^T B^T + R^T */
    const ulong mod = B->modulus;
    nmod_poly_mat_t At, Bt, Qt, Rt;
    nmod_poly_mat_init(At, A->c, A->r, mod);
    nmod_poly_mat_init(Bt, B->c, B->r, mod);
    nmod_poly_mat_transpose(At, A);
    nmod_poly_mat_transpose(Bt, B);
    if (Q != NULL)
        nmod_poly_mat_init(Qt, A->c, B->c, mod);
    if (R != NULL)
        nmod_poly_mat_init(Rt, A->c, A->r, mod);

    const int ok = nmod_poly_mat_divrem_right((Q != NULL) ? Qt : NULL, (R != NULL) ? Rt : NULL,
                                              At, Bt);

    if (Q != NULL)
    {
        if (ok)
            nmod_poly_mat_transpose(Q, Qt);
        nmod_poly_mat_clear(Qt);
    }
    if (R != NULL)
    {
        if (ok)
            nmod_poly_mat_transpose(R, Rt);
        nmod_poly_mat_clear(Rt);
    }
    nmod_poly_mat_clear(At);
    nmod_poly_mat_clear(Bt);
    return ok;
}

/*------------------------------------------------------------*/
/* fixed divisor                                              */
/*------------------------------------------------------------*/

/* Choice of the precomputation, for the bound sigma on the quotient length,
 * D = max(cdeg(B)) and the average column degree Da = sum(cdeg(B)) / m: the
 * schoolbook if Da sigma <= DIVREM_PRECOMP_SCHOOLBOOK_THRES (Da rather than
 * D, as for one division: the cost of the schoolbook follows sum(cdeg(B)),
 * and that of the series remainder, one product at D, does not); otherwise,
 * nothing if m <= 4, sigma <= 8 and D >= 256 (each division calls
 * nmod_poly_mat_divrem_right_column_reduced); otherwise the series with
 * stored transforms. The schoolbook threshold was measured on five machines
 * (2026-12), the case without precomputation on one machine only (there,
 * with m = 4, sigma = 8 and deg(B) >= 256, the series was up to 1.5 times
 * slower than no precomputation); to be retuned per machine. */
#define DIVREM_PRECOMP_SCHOOLBOOK_THRES 224
#define DIVREM_PRECOMP_NONE(m, sigma, D) ((m) <= 4 && (sigma) <= 8 && (D) >= 256)

typedef struct
{
    slong m;
    slong * cdeg;    /* column degrees of B */
    slong N;         /* max(cdeg) */
    _divrem_sb_struct sb;    /* L^{-1}, linearized B (both methods) */
    nmod_poly_mat_t Binv;    /* method 0: inverse of x^{-cdeg} B(1/y) mod y^sigma */
    nmod_poly_mat_mulmid_precomp_right_t preQ;  /* method 0: products by Binv */
    _nmod_poly_mat_sub_mul_wrap_precomp_t preR; /* method 0: remainders */
}
_divrem_precomp_data_struct;

int _nmod_poly_mat_divrem_precomp_init(nmod_poly_mat_divrem_precomp_t pre,
                                       const nmod_poly_mat_t B,
                                       slong sigma,
                                       int method)
{
    const slong m = B->r;
    pre->B = B;
    pre->sigma = FLINT_MAX(sigma, 1);
    pre->method = 2;
    pre->data = NULL;

    if (method > 2)
        flint_throw(FLINT_ERROR, "Exception (nmod_poly_mat_divrem_precomp_init). "
                    "Invalid method %d.\n", method);

    _divrem_precomp_data_struct * D = flint_malloc(sizeof(_divrem_precomp_data_struct));
    D->m = m;
    D->cdeg = FLINT_ARRAY_ALLOC(FLINT_MAX(m, 1), slong);
    nmod_poly_mat_column_degree(D->cdeg, B, NULL);
    D->N = 0;
    slong S = 0;  /* sum(cdeg(B)) */
    int ok = 1;
    for (slong j = 0; j < m; j++)
    {
        D->N = FLINT_MAX(D->N, D->cdeg[j]);
        S += FLINT_MAX(D->cdeg[j], 0);
        if (D->cdeg[j] < 0)
            ok = 0;  /* zero column */
    }
    if (ok && m > 0)
        ok = _divrem_sb_init(&D->sb, B, NULL, D->cdeg);
    if (!ok)
    {
        flint_free(D->cdeg);
        flint_free(D);
        return 0;
    }

    if (m > 0)
    {
        if (method < 0)
            method = (pre->sigma <= m * DIVREM_PRECOMP_SCHOOLBOOK_THRES / FLINT_MAX(S, 1)) ? 2 :
                     DIVREM_PRECOMP_NONE(m, pre->sigma, D->N) ? 1 : 0;
        pre->method = method;
    }

    if (m > 0 && pre->method == 0)
    {
        /* Bt = x^{-cdeg} B(1/y), Bt(0) = L; Binv = Bt^{-1} mod y^sigma */
        nmod_poly_mat_t Bt;
        nmod_poly_mat_init(Bt, m, m, B->modulus);
        nmod_poly_mat_init(D->Binv, m, m, B->modulus);
        nmod_poly_mat_reverse_trunc(Bt, B, NULL, D->cdeg, pre->sigma);
        _nmod_poly_mat_inv_series(D->Binv, Bt, D->sb.Linv, pre->sigma);
        nmod_poly_mat_clear(Bt);
        nmod_poly_mat_mulmid_precomp_right_init(D->preQ, D->Binv, pre->sigma, 0, pre->sigma);
        _nmod_poly_mat_sub_mul_wrap_precomp_init(D->preR, B, pre->sigma, D->N, -1);
    }

    pre->data = D;
    return 1;
}

int nmod_poly_mat_divrem_precomp_init(nmod_poly_mat_divrem_precomp_t pre,
                                      const nmod_poly_mat_t B,
                                      slong sigma)
{
    return _nmod_poly_mat_divrem_precomp_init(pre, B, sigma, -1);
}

void nmod_poly_mat_divrem_precomp_clear(nmod_poly_mat_divrem_precomp_t pre)
{
    _divrem_precomp_data_struct * D = pre->data;
    if (D == NULL)
        return;
    if (D->m > 0)
    {
        if (pre->method == 0)
        {
            nmod_poly_mat_mulmid_precomp_right_clear(D->preQ);
            _nmod_poly_mat_sub_mul_wrap_precomp_clear(D->preR);
            nmod_poly_mat_clear(D->Binv);
        }
        _divrem_sb_clear(&D->sb);
    }
    flint_free(D->cdeg);
    flint_free(D);
    pre->data = NULL;
}

/* R = A - Q B with the stored transforms of B: one wrapped or low product
 * for all columns (no groups; every entry of R has length at most
 * max(cdeg)) */
static void _divrem_precomp_remainder(nmod_poly_mat_t R,
                                      const nmod_poly_mat_t A,
                                      const nmod_poly_mat_t Q,
                                      const _divrem_precomp_data_struct * D)
{
    _nmod_poly_mat_sub_mul_wrap_precomp(R, A, Q, D->preR);
}

void nmod_poly_mat_divrem_precomp(nmod_poly_mat_t Q,
                                  nmod_poly_mat_t R,
                                  const nmod_poly_mat_t A,
                                  const nmod_poly_mat_divrem_precomp_t pre)
{
    const _divrem_precomp_data_struct * D = pre->data;
    const slong k = A->r;
    const slong m = D->m;

    if (m == 0)
    {
        if (R != NULL && R != A)
            nmod_poly_mat_set(R, A);
        return;
    }

    /* a = rdeg_{-cdeg}(A): rows with a[i] >= 0 have a nonzero quotient, of
     * length a[i] + 1 */
    slong * buf = FLINT_ARRAY_ALLOC(3 * FLINT_MAX(k, 1) + m, slong);
    slong * a = buf;
    slong * idx = a + k;
    slong * act = idx + k;
    slong * mc = act + k;
    for (slong j = 0; j < m; j++)
        mc[j] = -D->cdeg[j];
    nmod_poly_mat_row_degree(a, A, mc);
    slong nact = 0, sig = 0;
    for (slong i = 0; i < k; i++)
        if (a[i] >= 0)
        {
            idx[nact] = i;
            act[nact] = a[i];
            sig = FLINT_MAX(sig, a[i] + 1);
            nact++;
        }

    if (sig > pre->sigma)
    {
        /* quotient longer than supported: no precomputation */
        nmod_poly_mat_divrem_right_column_reduced(Q, R, A, pre->B);
        flint_free(buf);
        return;
    }

    nmod_poly_mat_t Qt;
    nmod_poly_mat_init(Qt, k, m, A->modulus);

    if (pre->method == 1)
    {
        nmod_poly_mat_clear(Qt);
        flint_free(buf);
        nmod_poly_mat_divrem_right_column_reduced(Q, R, A, pre->B);
        return;
    }

    if (pre->method == 2)
        _divrem_sb_run(Qt, R, A, &D->sb);
    else
    {
        if (nact > 0)
        {
            /* S = At Binv mod y^sig, Q[i,:] = rev(S[i,:], a[i]) */
            nmod_poly_mat_t Aact, At, S;
            _nmod_poly_mat_view_init_submatrix(Aact, A, idx, nact, NULL, m);
            nmod_poly_mat_init(At, nact, m, A->modulus);
            nmod_poly_mat_init(S, nact, m, A->modulus);
            nmod_poly_mat_reverse_trunc(At, Aact, act, D->cdeg, sig);
            _nmod_poly_mat_view_clear(Aact);
            nmod_poly_mat_mulmid_precomp_right(S, At, D->preQ, sig);
            nmod_poly_mat_reverse_trunc(S, S, act, NULL, -1);
            for (slong t = 0; t < nact; t++)
                for (slong j = 0; j < m; j++)
                    nmod_poly_swap(nmod_poly_mat_entry(Qt, idx[t], j), nmod_poly_mat_entry(S, t, j));
            nmod_poly_mat_clear(At);
            nmod_poly_mat_clear(S);
        }
        if (R != NULL)
            _divrem_precomp_remainder(R, A, Qt, D);
    }

    if (Q != NULL)
        nmod_poly_mat_swap_entrywise(Q, Qt);
    nmod_poly_mat_clear(Qt);
    flint_free(buf);
}
