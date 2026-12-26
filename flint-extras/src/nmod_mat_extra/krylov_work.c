/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <flint/long_extras.h>
#include <flint/nmod_mat.h>
#include "nmod_mat_extra/krylov_impl.h"

/* see krylov_impl.h */
void
_nmod_mat_krylov_work_init(nmod_mat_t W, nmod_mat_t raw, slong r, slong c,
        nmod_t mod)
{
    const slong w = 64 / sizeof(ulong);  /* words in 64 bytes */
    slong s, num, k = 0;

    FLINT_ASSERT(r >= 0 && c >= 0);

    /* rows of s entries, s a multiple of w with room for the shift k < w */
    s = ((c + w - 1) & ~(w - 1)) + w;

    raw->r = r;
    raw->c = s;
    raw->stride = s;
    raw->mod = mod;
    raw->entries = NULL;

    if (r != 0 && c != 0)
    {
        if (z_mul_checked(&num, r, s))
            flint_throw(FLINT_ERROR, "nmod_mat_krylov: overflow creating a "
                        "%wd x %wd workspace\n", r, c);
        raw->entries = flint_malloc(num * sizeof(ulong));

        /* first column on 64 bytes (malloc gives at least 8) */
        k = ((64 - ((size_t) raw->entries & 63)) & 63) / sizeof(ulong);
    }

    nmod_mat_window_init(W, raw, 0, k, r, k + c);

    FLINT_ASSERT(W->entries == NULL || ((size_t) W->entries & 63) == 0);
    FLINT_ASSERT(W->stride % w == 0);
}

void
_nmod_mat_krylov_work_clear(nmod_mat_t W, nmod_mat_t raw)
{
    nmod_mat_window_clear(W);
    nmod_mat_clear(raw);
}
