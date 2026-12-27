/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/nmod_poly_mat.h>
#include <flint/perm.h>
#include <flint/test_helpers.h>

#include "nmod_poly_mat_utils.h"

/* Swaps, inversions, permutations and rotations of rows or columns. Each
 * function is called on a window mat of a larger random matrix; then row (resp.
 * column) k of mat must be the row (resp. column) src[k] of the input, the
 * entries outside the window must be unchanged, and the vector given to the
 * function, if any, must have undergone the same transformation. */
TEST_FUNCTION_START(nmod_poly_mat_swap_permute, state)
{
    int iter;

    for (iter = 0; iter < 2000 * flint_test_multiplier(); iter++)
    {
        const ulong prime = n_randprime(state, 2 + n_randint(state, 63), 1);
        const slong r = n_randint(state, 8);
        const slong c = n_randint(state, 8);
        const int fun = n_randint(state, 10);
        const int cols = fun % 2 && fun < 8;         /* acts on the columns */
        const slong n = cols ? c : r;
        const int with_vec = (fun == 6 || fun == 7) ? 1 : n_randint(state, 2);

        nmod_poly_mat_t big, ref, mat;
        nmod_poly_mat_init(big, r + 2, c + 3, prime);
        nmod_poly_mat_randtest(big, state, 6);
        nmod_poly_mat_init_set(ref, big);
        nmod_poly_mat_window_init(mat, big, 1, 2, 1 + r, 2 + c);

        /* small values, to have equal ones when sorting */
        slong * src = _perm_init(n);
        slong * act = _perm_init(n);
        slong * vec = flint_malloc(FLINT_MAX(1, n) * sizeof(slong));
        slong * vec0 = flint_malloc(FLINT_MAX(1, n) * sizeof(slong));
        for (slong k = 0; k < n; k++)
            vec[k] = vec0[k] = (slong) n_randint(state, 7) - 3;

        const slong j = (n > 0) ? n_randint(state, n) : 0;
        const slong i = n_randint(state, j + 1);
        const slong len = n_randint(state, n + 1);   /* length of the sort */
        slong * v = with_vec ? vec : NULL;
        int result = 1;

        switch (fun)
        {
            case 0: case 1:
                if (n > 0)
                {
                    /* in both orders */
                    const slong s = n_randint(state, 2) ? i : j;
                    if (cols)
                        nmod_poly_mat_swap_columns(mat, v, s, i + j - s);
                    else
                        nmod_poly_mat_swap_rows(mat, v, s, i + j - s);
                    src[i] = j;
                    src[j] = i;
                }
                break;
            case 2: case 3:
                if (cols)
                    nmod_poly_mat_invert_columns(mat, v);
                else
                    nmod_poly_mat_invert_rows(mat, v);
                for (slong k = 0; k < n; k++)
                    src[k] = n - 1 - k;
                break;
            case 4: case 5:
                _perm_randtest(act, n, state);
                if (cols)
                    nmod_poly_mat_permute_columns(mat, act, v);
                else
                    nmod_poly_mat_permute_rows(mat, act, v);
                _perm_set(src, act, n);
                break;
            case 6: case 7:
                /* sort the first len entries; act receives the permutation */
                if (cols)
                    _nmod_poly_mat_permute_columns_by_sorting_vec(mat, len, vec, act);
                else
                    _nmod_poly_mat_permute_rows_by_sorting_vec(mat, len, vec, act);
                for (slong k = 0; k < n && result; k++)
                {
                    if (k >= len)
                        result = (act[k] == k);
                    else  /* stable sort; a permutation if strictly increasing */
                        result = (act[k] >= 0 && act[k] < len
                                  && (k == 0 || vec0[act[k-1]] < vec0[act[k]]
                                      || (vec0[act[k-1]] == vec0[act[k]] && act[k-1] < act[k])));
                }
                if (result)
                    _perm_set(src, act, n);
                break;
            case 8:
                if (n > 0)
                    _nmod_poly_mat_rotate_rows_downward(mat, v, i, j);
                for (slong k = i; k < j; k++)
                    src[k + 1] = k;
                if (n > 0)
                    src[i] = j;
                break;
            default:
                if (n > 0)
                    _nmod_poly_mat_rotate_rows_upward(mat, v, i, j);
                for (slong k = i; k < j; k++)
                    src[k] = k + 1;
                if (n > 0)
                    src[j] = i;
        }

        for (slong k = 0; k < n; k++)
            result = result && (vec[k] == vec0[with_vec ? src[k] : k]);

        for (slong ii = 0; ii < big->r; ii++)
            for (slong jj = 0; jj < big->c; jj++)
            {
                slong si = ii, sj = jj;
                if (ii >= 1 && ii < 1 + r && jj >= 2 && jj < 2 + c)
                {
                    if (cols)
                        sj = 2 + src[jj - 2];
                    else
                        si = 1 + src[ii - 1];
                }
                result = result && nmod_poly_equal(nmod_poly_mat_entry(big, ii, jj),
                                                   nmod_poly_mat_entry(ref, si, sj));
            }

        if (!result)
            TEST_FUNCTION_FAIL("function %d, prime = %wu, r = %wd, c = %wd, i = %wd, j = %wd, len = %wd\n",
                               fun, prime, r, c, i, j, len);

        _perm_clear(src);
        _perm_clear(act);
        flint_free(vec);
        flint_free(vec0);
        nmod_poly_mat_window_clear(mat);
        nmod_poly_mat_clear(ref);
        nmod_poly_mat_clear(big);
    }

    TEST_FUNCTION_END(state);
}
