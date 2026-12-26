/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Shared by the tests which take the result, or an operand, as a window of a
 * larger matrix: a window does not own its entries, so that a function must
 * fill it entry by entry, and its rows are not contiguous. */

#ifndef NMOD_POLY_MAT_EXTRA_WINDOW_TEST_UTILS_H
#define NMOD_POLY_MAT_EXTRA_WINDOW_TEST_UTILS_H

#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/nmod_vec.h>

/* the entries of the larger matrix are powers of x, with this exponent */
static inline slong _window_test_exponent(slong i, slong j)
{
    return (2 * i + j) % 5;
}

/* win = an r x c window of the matrix whole, which is initialized here, with
 * nonzero entries, and is the only one to clear; if border is zero, win covers
 * the whole matrix */
static inline void
_window_test_init(nmod_poly_mat_t win, nmod_poly_mat_t whole,
                  slong r, slong c, ulong modn, int border)
{
    const slong i0 = border ? 1 : 0, j0 = border ? 2 : 0;

    nmod_poly_mat_init(whole, r + 2 * i0, c + j0 + i0, modn);
    for (slong i = 0; i < whole->r; i++)
        for (slong j = 0; j < whole->c; j++)
            nmod_poly_set_coeff_ui(nmod_poly_mat_entry(whole, i, j),
                                   _window_test_exponent(i, j), 1);
    nmod_poly_mat_window_init(win, whole, i0, j0, i0 + r, j0 + c);
}

/* whether the entries of whole outside of its window win are unchanged */
static inline int
_window_test_unchanged(const nmod_poly_mat_t win, const nmod_poly_mat_t whole)
{
    if (whole->r == win->r)   /* no border */
        return 1;

    for (slong i = 0; i < whole->r; i++)
        for (slong j = 0; j < whole->c; j++)
            if (i == 0 || i == whole->r - 1 || j < 2 || j == whole->c - 1)
            {
                const nmod_poly_struct * f = nmod_poly_mat_entry(whole, i, j);
                const slong e = _window_test_exponent(i, j);
                if (f->length != e + 1 || f->coeffs[e] != 1
                    || !_nmod_vec_is_zero(f->coeffs, e))
                    return 0;
            }
    return 1;
}

#endif
