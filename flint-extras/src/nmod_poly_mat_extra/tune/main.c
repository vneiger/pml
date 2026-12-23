/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* make tune MOD=nmod_poly_mat_extra: the tuners of this module, in layer
 * order (each one sees the values found by those before it). */

#include <string.h>
#include "tune/pml_tune.h"

#include "tune-mul.c"
#include "tune-slices.c"
#include "tune-mulmid_short.c"
#include "tune-small.c"
#include "tune-solve_series.c"
#include "tune-solve_series_choice.c"
#include "tune-divrem.c"

static const pml_tuner_struct tuners[] =
{
    { "products: table of nmod_poly_mat_multiply", tune_mul },
    { "middle products: table of _nmod_poly_mat_mulmid", tune_mulmid },
    { "products of small dimensions: FLINT's product or not", tune_mul_small },
    { "middle products of small dimensions: FLINT's product or not", tune_mulmid_small },
    { "products and middle products by slices of a long operand", tune_slices },
    { "middle products of thin shapes: one row or inner dimension 1", tune_mulmid_thin },
    { "middle products with a short left operand", tune_mulmid_short },
    { "A - Q B: wrapped or low products", tune_wrap },
    { "products by a fixed right operand: stored transforms or not", tune_mulmid_fixed },
    { "series solving: leaf widths and divide and conquer / Dixon", tune_solve_series },
    { "series solving: choice of the method", tune_solve_series_choice },
    { "division: schoolbook or series", tune_divrem_schoolbook },
    { "division: entrywise or not for m = 1", tune_divrem_entrywise },
    { "division: precomputation for a fixed divisor", tune_divrem_precomp },
    { "division: groups of rows and of columns", tune_divrem_groups },
};

int main(int argc, char ** argv)
{
    return pml_tune_main(argc, argv, "nmod_poly_mat_extra", tuners,
                         sizeof(tuners) / sizeof(tuners[0]));
}
