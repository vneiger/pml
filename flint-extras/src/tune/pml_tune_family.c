/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* The defaults of the knobs for each family of machines. A default written
 * PML_FAMILY_DEFAULT(ifma, aarch64, other) expands PML_FAMILY where it is
 * used: here, with PML_FAMILY set to each family in turn, and without the
 * values of params.h (PML_TUNE_DEFAULTS_ONLY), so that the tuners can start
 * from the defaults of every family (see tune-mul.c). Compiled without the
 * knob variables, as pml_tune.c, and with the same private headers. */

#define PML_TUNE_DEFAULTS_ONLY

#include <flint/flint.h>

#include "tune/pml_tune.h"

/* where the defaults are, one private header per registry (as in pml_tune.c) */
#include "nmod_poly_mat_extra/impl.h"

#ifdef PML_FAMILY

# undef PML_FAMILY
# define PML_FAMILY 0
static const double _pml_knob_family0[] =
{
# define PML_KNOB(name, type, lo, hi, flags, doc) (double) (name),
# include "tune/registries.def"
# undef PML_KNOB
};

# undef PML_FAMILY
# define PML_FAMILY 1
static const double _pml_knob_family1[] =
{
# define PML_KNOB(name, type, lo, hi, flags, doc) (double) (name),
# include "tune/registries.def"
# undef PML_KNOB
};

# undef PML_FAMILY
# define PML_FAMILY 2
static const double _pml_knob_family2[] =
{
# define PML_KNOB(name, type, lo, hi, flags, doc) (double) (name),
# include "tune/registries.def"
# undef PML_KNOB
};

double pml_knob_family_default(pml_knob_srcptr knob, int family)
{
    const slong i = knob - pml_knobs;
    switch (family)
    {
        case 0: return _pml_knob_family0[i];
        case 1: return _pml_knob_family1[i];
        case 2: return _pml_knob_family2[i];
        default: return knob->build_value;
    }
}

#else

double pml_knob_family_default(pml_knob_srcptr knob, int family)
{
    (void) family;
    return knob->build_value;
}

#endif
