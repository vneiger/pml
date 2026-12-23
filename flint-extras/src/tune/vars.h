/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Tuning build only: included first in every translation unit (-include),
 * together with -DNAME=_pml_tune_NAME for every registered knob, so that the
 * code reads the variables declared here. See pml_tune.h. */

#ifndef PML_TUNE_VARS_H
#define PML_TUNE_VARS_H

#include <flint/flint.h>

#define PML_KNOB(name, type, lo, hi, flags, doc) extern type _pml_tune_##name;
#include "tune/registries.def"
#undef PML_KNOB

#endif /* PML_TUNE_VARS_H */
