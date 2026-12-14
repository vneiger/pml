/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <stdlib.h> // for qsort
#include <flint/nmod_poly.h>
#include <flint/nmod_vec.h>
#include "nmod_poly_mat_utils.h"
#include "nmod_mat_poly.h"
#include "nmod_mat_poly_extra/impl.h"   /* _pml_transpose */
#include "nmod_poly_mat_extra/impl.h"

/**********************************************************************
*                    ROW ROTATION DOWNWARD/UPWARD                    *
**********************************************************************/

void _nmod_poly_mat_rotate_rows_downward(nmod_poly_mat_t mat, slong * vec, slong i, slong j)
{
    if (i != j)
    {
        if (vec != NULL)
        {
            slong tmp_vec = vec[j];
            for (slong ii = j; ii > i; ii--)
                vec[ii] = vec[ii-1];
            vec[i] = tmp_vec;
        }

#if __FLINT_VERSION < 3 || (__FLINT_VERSION == 3 && __FLINT_VERSION_MINOR < 3)
        nmod_poly_struct * tmp_mat = mat->rows[j];
        for (slong ii = j; ii > i; ii--)
            mat->rows[ii] = mat->rows[ii-1];
        mat->rows[i] = tmp_mat;
#else
        nmod_poly_struct * tmp_row = flint_malloc(mat->c * sizeof(nmod_poly_struct));
        for (slong jj = 0; jj < mat->c; jj++)
            tmp_row[jj] = *nmod_poly_mat_entry(mat, j, jj);
        for (slong ii = j; ii > i; ii--)
            for (slong jj = 0; jj < mat->c; jj++)
                *nmod_poly_mat_entry(mat, ii, jj) = *nmod_poly_mat_entry(mat, ii-1, jj);
        for (slong jj = 0; jj < mat->c; jj++)
            *nmod_poly_mat_entry(mat, i, jj) = tmp_row[jj];
        flint_free(tmp_row);
#endif
    }
}

void _nmod_poly_mat_rotate_rows_upward(nmod_poly_mat_t mat, slong * vec, slong i, slong j)
{
    if (i != j)
    {
        if (vec != NULL)
        {
            slong tmp_vec = vec[i];
            for (slong ii = i; ii < j; ii++)
                vec[ii] = vec[ii+1];
            vec[j] = tmp_vec;
        }

#if __FLINT_VERSION < 3 || (__FLINT_VERSION == 3 && __FLINT_VERSION_MINOR < 3)
        nmod_poly_struct * tmp_mat = mat->rows[i];
        for (slong ii = i; ii < j; ii++)
            mat->rows[ii] = mat->rows[ii+1];
        mat->rows[j] = tmp_mat;
#else
        nmod_poly_struct * tmp_row = flint_malloc(mat->c * sizeof(nmod_poly_struct));
        for (slong jj = 0; jj < mat->c; jj++)
            tmp_row[jj] = *nmod_poly_mat_entry(mat, i, jj);
        for (slong ii = i; ii < j; ii++)
            for (slong jj = 0; jj < mat->c; jj++)
                *nmod_poly_mat_entry(mat, ii, jj) = *nmod_poly_mat_entry(mat, ii+1, jj);
        for (slong jj = 0; jj < mat->c; jj++)
            *nmod_poly_mat_entry(mat, j, jj) = tmp_row[jj];
        flint_free(tmp_row);
#endif
    }
}

/**********************************************************************
*                    PERMUTE ROWS BY SORTING VEC                     *
**********************************************************************/

/* type for stable sort while retaining the permutation */
typedef struct
{
    slong value;
    slong index;
} slong_pair;

/* comparator for quicksort, lexicographic (total) order to ensure stable sort */
static inline int _slong_pair_compare(const void * a, const void * b)
{
    slong_pair aa = * (const slong_pair *) a;
    slong_pair bb = * (const slong_pair *) b;
    if (aa.value == bb.value)
    {
        if (aa.index < bb.index)
            return -1;
        else if (aa.index > bb.index)
            return 1;
        else // aa.index == bb.index
            return 0;
    }
    else if (aa.value < bb.value)
        return -1;
    else // aa.value > bb.value
        return 1;
}

/** Creates a permutation from the sorting of a list of integers
 * After running this, perm is the unique list of integers which sorts
 * the pairs (vec,index) increasingly, i.e.
 * vec[perm[0]] <= vec[perm[1]] < ... < vec[perm[n-1]]
 * All inputs must be already initialized/allocated. sorted_vec can alias vec.
 * If sorted_vec is NULL, it is simply ignored, the permuted vec is not
 * returned.
 *
 * \param perm permutation (list of integers), length n
 * \param sorted_vec list of integer sorted nondecreasingly, length n
 * \param vec list of integer to be sorted nondecreasingly, length n
 * \param n length
 * \param pair_tmp temporary storage, length n
 *
 */
static inline void _vec_sort_permutation(slong * perm,
                                         slong * sorted_vec,
                                         const slong * vec,
                                         slong n,
                                         slong_pair * pair_tmp)
{
    for (slong i = 0; i < n; i++)
    {
        pair_tmp[i].value = vec[i];
        pair_tmp[i].index = i;
    }

    qsort(pair_tmp, n, sizeof(slong_pair), _slong_pair_compare);

    for (slong i = 0; i < n; i++)
        perm[i] = pair_tmp[i].index;
    if (sorted_vec)
        for (slong i = 0; i < n; i++)
            sorted_vec[i] = pair_tmp[i].value;
}

void _nmod_poly_mat_permute_rows_by_sorting_vec(nmod_poly_mat_t mat,
                                                slong r,
                                                slong * vec,
                                                slong * perm)
{
    slong_pair * tmp = flint_malloc(r * sizeof(slong_pair));
    _vec_sort_permutation(perm, vec, vec, r, tmp);
    for (slong i = r; i < mat->r; i++)
        perm[i] = i;
    flint_free(tmp);
    nmod_poly_mat_permute_rows(mat, perm, NULL);
}


void _nmod_poly_mat_permute_columns_by_sorting_vec(nmod_poly_mat_t mat,
                                                slong r,
                                                slong * vec,
                                                slong * perm)
{
    slong_pair * tmp = flint_malloc(r * sizeof(slong_pair));
    _vec_sort_permutation(perm, vec, vec, r, tmp);
    for (slong i = r; i < mat->c; i++)
        perm[i] = i;
    flint_free(tmp);
    nmod_poly_mat_permute_columns(mat, perm, NULL);
}


/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* VIEWS (SHALLOW COPIES OF ENTRIES, see impl.h)              */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

void _nmod_poly_mat_view_init_submatrix(nmod_poly_mat_t view, const nmod_poly_mat_t pmat,
                                        const slong * ridx, slong nr,
                                        const slong * cidx, slong nc)
{
    nmod_poly_mat_init(view, nr, nc, pmat->modulus);
    for (slong i = 0; i < nr; i++)
        for (slong j = 0; j < nc; j++)
            *nmod_poly_mat_entry(view, i, j) =
                *nmod_poly_mat_entry(pmat, ridx ? ridx[i] : i, cidx ? cidx[j] : j);
}

/* v = (p mod x^h) div x^k, normalized, as a shallow copy (k >= 0); v is an
 * entry of a view, zero when this is called */
static void
_view_coeffs(nmod_poly_struct * v, const nmod_poly_struct * p, slong k, slong h)
{
    slong len = FLINT_MIN(p->length, h) - k;
    while (len > 0 && p->coeffs[k + len - 1] == 0)
        len--;
    if (len > 0)
    {
        v->coeffs = p->coeffs + k;
        v->alloc = len;
        v->length = len;
    }
}

void _nmod_poly_mat_view_init_coeffs(nmod_poly_mat_t view, const nmod_poly_mat_t pmat,
                                     slong k, slong h)
{
    nmod_poly_mat_init(view, pmat->r, pmat->c, pmat->modulus);
    for (slong i = 0; i < pmat->r; i++)
        for (slong j = 0; j < pmat->c; j++)
            _view_coeffs(nmod_poly_mat_entry(view, i, j),
                         nmod_poly_mat_entry(pmat, i, j), k, h);
}

void _nmod_poly_mat_view_init_slices_columns(nmod_poly_mat_t view,
                                             const nmod_poly_mat_t pmat,
                                             slong e, slong s, slong d,
                                             slong l, slong h)
{
    nmod_poly_mat_init(view, pmat->r, e * pmat->c, pmat->modulus);
    for (slong i = 0; i < pmat->r; i++)
        for (slong b = 0; b < pmat->c; b++)
        {
            const nmod_poly_struct * p = nmod_poly_mat_entry(pmat, i, b);
            for (slong j = 0, k = s; j < e && k < p->length; j++, k += d)
                _view_coeffs(nmod_poly_mat_entry(view, i, b * e + j), p,
                             k, FLINT_MIN(k + l, h));
        }
}

void _nmod_poly_mat_view_init_slices_rows(nmod_poly_mat_t view,
                                          const nmod_poly_mat_t pmat,
                                          slong e, slong s, slong d,
                                          slong l, slong h)
{
    nmod_poly_mat_init(view, e * pmat->r, pmat->c, pmat->modulus);
    for (slong a = 0; a < pmat->r; a++)
        for (slong t = 0; t < pmat->c; t++)
        {
            const nmod_poly_struct * p = nmod_poly_mat_entry(pmat, a, t);
            for (slong j = 0, k = s; j < e && k < p->length; j++, k += d)
                _view_coeffs(nmod_poly_mat_entry(view, a * e + j, t), p,
                             k, FLINT_MIN(k + l, h));
        }
}

void _nmod_poly_mat_view_clear(nmod_poly_mat_t view)
{
    for (slong i = 0; i < view->r; i++)
    {
        for (slong j = 0; j < view->c; j++)
        {
            nmod_poly_struct * v = nmod_poly_mat_entry(view, i, j);
            v->coeffs = NULL;
            v->alloc = 0;
            v->length = 0;
        }
    }
    nmod_poly_mat_clear(view);
}


/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* EVALUATION AT A GEOMETRIC PROGRESSION, BY CHUNKS (impl.h)  */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

void _nmod_poly_mat_evaluate_geometric(nn_ptr vals, const nmod_poly_mat_t pmat, ulong z,
                                       const nmod_geometric_progression_t G, slong npts)
{
    const nmod_t mod = G->mod;
    const slong len = nmod_poly_mat_max_length(pmat);

    /* zpow: powers of z, for the entries of length at least 2 */
    nn_ptr zpow = NULL, scaled = NULL;
    if (z != 1 && len > 1)
    {
        zpow = _nmod_vec_init(2 * len);
        scaled = zpow + len;
        zpow[0] = 1;
        for (slong t = 1; t < len; t++)
            zpow[t] = nmod_mul(zpow[t - 1], z, mod);
    }

    for (slong i = 0; i < pmat->r; i++)
        for (slong j = 0; j < pmat->c; j++)
        {
            const nmod_poly_struct * f = nmod_poly_mat_entry(pmat, i, j);
            nn_ptr v = vals + (i * pmat->c + j) * npts;
            if (f->length <= 1)
            {
                const ulong f0 = (f->length == 1) ? f->coeffs[0] : 0;
                for (slong k = 0; k < npts; k++)
                    v[k] = f0;
            }
            else if (zpow == NULL)
                _nmod_poly_evaluate_geometric_nmod_vec_fast_precomp(v, f->coeffs, f->length, G, npts, mod);
            else
            {
                for (slong t = 0; t < f->length; t++)
                    scaled[t] = nmod_mul(f->coeffs[t], zpow[t], mod);
                _nmod_poly_evaluate_geometric_nmod_vec_fast_precomp(v, scaled, f->length, G, npts, mod);
            }
        }

    if (zpow != NULL)
        _nmod_vec_clear(zpow);
}

slong _nmod_poly_mat_evaluate_geometric_chunk_length(const nmod_poly_mat_t pmat,
                                                     slong npts, slong chunk)
{
    const slong len = nmod_poly_mat_max_length(pmat);
    if (chunk <= 0)
    {
        const slong entries = FLINT_MAX(pmat->r * pmat->c, 1);
        chunk = (WORD(1) << 22) / entries;
    }
    return FLINT_MIN(npts, FLINT_MAX(len, chunk));
}


/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* COMBINED LEFT SHIFT AND ADDITION/SUBTRACTION               */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/* c = a + x^k b if sub == 0, c = a - x^k b otherwise; k >= 0 */
static void _nmod_poly_addsub_shift_left(nmod_poly_t c,
                                         const nmod_poly_t a,
                                         const nmod_poly_t b,
                                         slong k, int sub)
{
    const slong lena = a->length;
    const slong lenb = b->length;
    const nmod_t mod = b->mod;

    if (lenb == 0)
    {
        nmod_poly_set(c, a);
        return;
    }

    if (c == b)  /* c may also alias a */
    {
        nmod_poly_t t;
        nmod_poly_init_mod(t, mod);
        _nmod_poly_addsub_shift_left(t, a, b, k, sub);
        nmod_poly_swap(c, t);
        nmod_poly_clear(t);
        return;
    }

    /* from now on, c does not alias b (fit_length keeps a valid if c == a) */
    const slong len = FLINT_MAX(lena, k + lenb);
    nmod_poly_fit_length(c, len);

    /* coefficients below k: those of a, then zero if length(a) < k */
    if (c != a)
        _nmod_vec_set(c->coeffs, a->coeffs, FLINT_MIN(lena, k));
    if (lena < k)
        _nmod_vec_zero(c->coeffs + lena, k - lena);

    /* coefficients from k: (a div x^k) +- b; if length(a) <= k, this only
     * copies (or negates) b, the fast path without arithmetic operations;
     * ahi is not read in that case (and avoids offsetting a NULL pointer) */
    const slong lenahi = FLINT_MAX(lena - k, 0);
    nn_srcptr ahi = (lenahi > 0) ? a->coeffs + k : c->coeffs + k;
    if (sub)
        _nmod_poly_sub(c->coeffs + k, ahi, lenahi, b->coeffs, lenb, mod);
    else
        _nmod_poly_add(c->coeffs + k, ahi, lenahi, b->coeffs, lenb, mod);

    _nmod_poly_set_length(c, len);
    _nmod_poly_normalise(c);  /* cancellation if lena == k + lenb */
}

void nmod_poly_mat_add_shift_left(nmod_poly_mat_t c,
                                  const nmod_poly_mat_t a,
                                  const nmod_poly_mat_t b,
                                  slong k)
{
    for (slong i = 0; i < c->r; i++)
        for (slong j = 0; j < c->c; j++)
            _nmod_poly_addsub_shift_left(nmod_poly_mat_entry(c, i, j),
                                         nmod_poly_mat_entry(a, i, j),
                                         nmod_poly_mat_entry(b, i, j),
                                         k, 0);
}

void nmod_poly_mat_sub_shift_left(nmod_poly_mat_t c,
                                  const nmod_poly_mat_t a,
                                  const nmod_poly_mat_t b,
                                  slong k)
{
    for (slong i = 0; i < c->r; i++)
        for (slong j = 0; j < c->c; j++)
            _nmod_poly_addsub_shift_left(nmod_poly_mat_entry(c, i, j),
                                         nmod_poly_mat_entry(a, i, j),
                                         nmod_poly_mat_entry(b, i, j),
                                         k, 1);
}

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* COMBINED RIGHT SHIFT AND TRUNCATION                        */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/* res = (pmat div x^k) mod x^len, k >= 0 */
void nmod_poly_mat_shift_right_trunc(nmod_poly_mat_t res,
                                     const nmod_poly_mat_t pmat,
                                     slong k, slong len)
{
    for (slong i = 0; i < res->r; i++)
        for (slong j = 0; j < res->c; j++)
        {
            nmod_poly_struct * r = nmod_poly_mat_entry(res, i, j);
            const nmod_poly_struct * p = nmod_poly_mat_entry(pmat, i, j);
            const slong l = FLINT_MIN(p->length - k, len);
            if (l <= 0)
            {
                nmod_poly_zero(r);
                continue;
            }
            /* no-op if r == p, since l <= length <= alloc */
            nmod_poly_fit_length(r, l);
            /* forward copy, valid for r == p since k >= 0 */
            _nmod_poly_shift_right(r->coeffs, p->coeffs, l, k);
            _nmod_poly_set_length(r, l);
            _nmod_poly_normalise(r);
        }
}

/*------------------------------------------------------------*/
/*------------------------------------------------------------*/
/* SET FROM MATRIX POLYNOMIAL                                 */
/*------------------------------------------------------------*/
/*------------------------------------------------------------*/

/* This is the transposition of the conversion in the other direction, so it
   runs on the same blocked kernels; see nmod_mat_poly_extra/impl.h.  The two
   sides are exchanged, and with them their alignments: here the source rows
   (the coefficients of `matp`) are the 64-byte aligned ones and the
   destination rows (the coefficient arrays of the entries of `pmat`) are
   whatever `flint_realloc` returned, which is why this direction does not
   pick the same default kernel as the other one. */

/* Below this many words the pointer tables and their allocation dominate;
   just run the naive loop. */
#define _PML_SETFROM_TINY 512

/* Default kernel: the widest one available while the data is small, the
   4-wide one above that.

   The destination rows here are the coefficient arrays of nmod_poly entries,
   16-byte aligned at best, so a 64-byte store straddles two cache lines every
   single time whereas a 32-byte one does so only half the time.  While the
   working set is in cache both halves of such a store are there too and the
   split costs next to nothing, so the wider kernel wins on its lower
   instruction count; once the data no longer fits, those split stores compete
   for the same store buffers and line fills as the misses, and the narrower
   kernel wins.

   Set the threshold to 0 to always use the 4-wide kernel, or to SIZE_MAX to
   always use the widest one.  It is flat between about 256 KB and 4 MB. */
#ifndef PML_SETFROM_MAT_POLY_WIDE_BYTES
# define PML_SETFROM_MAT_POLY_WIDE_BYTES (1024 * 1024)
#endif

/* Default schedule: always sweep the destination rows, that is, write each
   output polynomial from its constant coefficient upwards.  This direction
   does not need the target test that PML_CONV_DST_MAJOR makes for the other
   one, and for the same reason: what one wants is the *aligned* side of the
   transposition to be the scattered one.  Here that side is the source (the
   coefficients of the nmod_mat_poly, 64-byte aligned), so scattering the
   loads and sweeping the stores is right everywhere -- and on Apple silicon
   it is what the 128-byte cache line asks for anyway.  Measured on Zen 4 the
   other schedule is 20% to 80% slower over the same grid. */
#ifndef PML_SETFROM_MAT_POLY_DST_MAJOR
# define PML_SETFROM_MAT_POLY_DST_MAJOR 1
#endif

void _nmod_poly_mat_set_trunc_from_mat_poly(nmod_poly_mat_t pmat,
                                            const nmod_mat_poly_t matp,
                                            slong order,
                                            int kern,
                                            int dmaj)
{
    if (order > matp->length)
        order = matp->length;

    const slong r = pmat->r;
    const slong c = pmat->c;

    // prepare memory
    for (slong i = 0; i < r; i++)
        for (slong j = 0; j < c; j++)
            nmod_poly_fit_length(nmod_poly_mat_entry(pmat, i, j), order);

    if (order == 0 || r == 0 || c == 0)
    {
        for (slong i = 0; i < r; i++)
            for (slong j = 0; j < c; j++)
                _nmod_poly_set_length(nmod_poly_mat_entry(pmat, i, j), 0);
        return;
    }

    if ((double) r * (double) c * (double) order < (double) _PML_SETFROM_TINY)
    {
        for (slong k = 0; k < order; k++)
            for (slong i = 0; i < r; i++)
                for (slong j = 0; j < c; j++)
                    nmod_poly_mat_entry(pmat, i, j)->coeffs[k] = nmod_mat_poly_entry(matp, k, i, j);
    }
    else
    {
        /* Effective number of rows of the destination: the whole matrix when
           the coefficients of `matp` are contiguous, one matrix row otherwise. */
        const slong ndst = (matp->stride == c) ? r * c : c;

        if (kern < 0 || kern > NMOD_MAT_POLY_CONV_VEC8)
            kern = ((double) r * (double) c * (double) order * sizeof(ulong)
                        <= (double) PML_SETFROM_MAT_POLY_WIDE_BYTES)
                 ? _pml_transpose_widest_kernel()
                 : NMOD_MAT_POLY_CONV_VEC4;
        kern = _pml_transpose_narrow_kernel(kern, ndst, order);

        if (dmaj < 0 || dmaj > 1)
            dmaj = PML_SETFROM_MAT_POLY_DST_MAJOR;

        nn_ptr * dst = (nn_ptr *) flint_malloc(r * c * sizeof(nn_ptr));
        nn_srcptr * src = (nn_srcptr *) flint_malloc(order * sizeof(nn_srcptr));
        slong * slen = (slong *) flint_malloc(order * sizeof(slong));

        for (slong i = 0; i < r; i++)
            for (slong j = 0; j < c; j++)
                dst[i * c + j] = nmod_poly_mat_entry(pmat, i, j)->coeffs;

        /* every source row is full: the coefficients of `matp` hold all the
           entries of a matrix, with no truncation */
        for (slong k = 0; k < order; k++)
            slen[k] = ndst;

        if (ndst == r * c)
        {
            for (slong k = 0; k < order; k++)
                src[k] = matp->coeffs[k];
            _pml_transpose(dst, r * c, src, slen, order, kern, dmaj);
        }
        else
            for (slong i = 0; i < r; i++)
            {
                for (slong k = 0; k < order; k++)
                    src[k] = matp->coeffs[k] + i * matp->stride;
                _pml_transpose(dst + i * c, c, src, slen, order, kern, dmaj);
            }

        flint_free(dst);
        flint_free(src);
        flint_free(slen);
    }

    // normalize
    for (slong i = 0; i < r; i++)
        for (slong j = 0; j < c; j++)
        {
            _nmod_poly_set_length(nmod_poly_mat_entry(pmat, i, j), order);
            _nmod_poly_normalise(nmod_poly_mat_entry(pmat, i, j));
        }
}

void nmod_poly_mat_set_trunc_from_mat_poly(nmod_poly_mat_t pmat,
                                           const nmod_mat_poly_t matp,
                                           slong order)
{
    _nmod_poly_mat_set_trunc_from_mat_poly(pmat, matp, order, -1, -1);
}
