/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include "nmod_mat_extra.h"

/*
    Staircases (see the documentation of nmod_mat_extra.h): the exponent
    vectors closed under division which satisfy a condition `in` stable under division, in
    increasing order for ORD_LEX (X_0 most significant), by an odometer
    on the exponents: after e, the next element is e + e_k with all the
    later entries reset to zero, for the largest k for which it satisfies
    the condition; when it does not, no exponent with this prefix and a
    larger e_k does (stability under division), and k moves to the left.
    Each element costs at most nvars + 1 evaluations of `in`. The
    staircase must be finite.
*/

typedef int (* _staircase_in_t)(const slong * e, slong nvars, const void * data);

static slong
_staircase_enum(slong * exps, slong nvars, _staircase_in_t in, const void * data)
{
    slong n = 0, k;
    slong * e = flint_calloc(nvars, sizeof(slong));

    if (in(e, nvars, data))
    {
        while (1)
        {
            if (exps != NULL)
                memcpy(exps + n * nvars, e, nvars * sizeof(slong));
            n++;

            for (k = nvars - 1; k >= 0; k--)
            {
                e[k]++;
                if (in(e, nvars, data))
                    break;
                e[k] = 0;
            }

            if (k < 0)
                break;
        }
    }

    flint_free(e);
    return n;
}

static int
_in_box(const slong * e, slong nvars, const void * data)
{
    const slong * dims = data;
    slong k;

    for (k = 0; k < nvars; k++)
        if (e[k] >= dims[k])
            return 0;

    return 1;
}

static int
_in_degree(const slong * e, slong nvars, const void * data)
{
    slong k, d = 0;

    for (k = 0; k < nvars; k++)
        d += e[k];

    return d <= *(const slong *) data;
}

typedef struct
{
    const slong * gens;
    slong ngens;
}
_staircase_gens_struct;

/* not a multiple of a generator */
static int
_in_ideal_complement(const slong * e, slong nvars, const void * data)
{
    const _staircase_gens_struct * G = data;
    slong g, k;

    for (g = 0; g < G->ngens; g++)
    {
        const slong * a = G->gens + g * nvars;

        for (k = 0; k < nvars && a[k] <= e[k]; k++)
            ;
        if (k == nvars)
            return 0;
    }

    return 1;
}

static void
_check_nvars(slong nvars)
{
    if (nvars < 1)
        flint_throw(FLINT_ERROR,
            "nmod_mat_multi_krylov_staircase: nvars must be positive\n");
}

slong
nmod_mat_multi_krylov_staircase_box(slong * exps, const slong * dims,
        slong nvars)
{
    _check_nvars(nvars);
    return _staircase_enum(exps, nvars, _in_box, dims);
}

slong
nmod_mat_multi_krylov_staircase_degree(slong * exps, slong deg, slong nvars)
{
    _check_nvars(nvars);
    return _staircase_enum(exps, nvars, _in_degree, &deg);
}

slong
nmod_mat_multi_krylov_staircase_gens(slong * exps, const slong * gens,
        slong ngens, slong nvars)
{
    slong g, k, l, nz;
    char * pure;
    _staircase_gens_struct G;

    _check_nvars(nvars);
    if (ngens < 0)
        flint_throw(FLINT_ERROR,
            "nmod_mat_multi_krylov_staircase_gens: ngens must be nonnegative\n");
    for (g = 0; g < ngens * nvars; g++)
        if (gens[g] < 0)
            flint_throw(FLINT_ERROR,
                "nmod_mat_multi_krylov_staircase_gens: negative exponent\n");

    /* finite iff J contains a power of each variable (or 1) */
    pure = flint_calloc(nvars, 1);
    for (g = 0; g < ngens; g++)
    {
        nz = 0;
        l = -1;
        for (k = 0; k < nvars; k++)
            if (gens[g * nvars + k] != 0)
            {
                nz++;
                l = k;
            }
        if (nz == 0)
            memset(pure, 1, nvars);
        else if (nz == 1)
            pure[l] = 1;
    }
    for (k = 0; k < nvars && pure[k]; k++)
        ;
    flint_free(pure);
    if (k < nvars)
        return -1;

    G.gens = gens;
    G.ngens = ngens;
    return _staircase_enum(exps, nvars, _in_ideal_complement, &G);
}
