/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Include functions *********************************************************/

#include "t-exceptions.c"
#include "t-groebner_change_order.c"
#include "t-groebner_points.c"
#include "t-module_approximant_basis.c"
#include "t-module_groebner_change_order.c"
#include "t-module_interpolant_basis.c"
#include "t-mulmat_set_mpoly_groebner.c"
#include "t-multi_krylov_get_mpoly.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(nmod_mpoly_exceptions),
    TEST_FUNCTION(nmod_mpoly_groebner_change_order),
    TEST_FUNCTION(nmod_mpoly_groebner_points),
    TEST_FUNCTION(nmod_mpoly_groebner_points_many_variables),
    TEST_FUNCTION(nmod_mpoly_module_groebner_change_order),
    TEST_FUNCTION(nmod_mpoly_module_groebner_change_order_lazy),
    TEST_FUNCTION(nmod_mpoly_module_groebner_univariate),
    TEST_FUNCTION(nmod_mpoly_module_groebner_ideal),
    TEST_FUNCTION(nmod_mpoly_module_groebner_invalid),
    TEST_FUNCTION(nmod_mpoly_module_groebner_not_groebner),
    TEST_FUNCTION(nmod_mpoly_module_interpolant_basis),
    TEST_FUNCTION(nmod_mpoly_module_approximant_basis),
    TEST_FUNCTION(nmod_mat_mulmat_set_mpoly_groebner),
    TEST_FUNCTION(nmod_mpoly_groebner_degenerate),
    TEST_FUNCTION(nmod_mpoly_groebner_commutation),
    TEST_FUNCTION(nmod_mat_multi_krylov_get_mpoly),
};

/* main function *************************************************************/

TEST_MAIN(tests)
