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

#include "t-charpoly_lnz_block_krylov.c"
#include "t-krylov_basis.c"
#include "t-krylov_diag_companion.c"
#include "t-krylov_mosaic_companion.c"
#include "t-krylov_elim.c"
#include "t-krylov_elim_coeffs.c"
#include "t-krylov_exceptions.c"
#include "t-mulmat.c"
#include "t-multi_krylov.c"
#include "t-multi_krylov_structured.c"
#include "t-rand.c"
#include "t-rref_rows.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(nmod_mat_charpoly_lnz_block_krylov),
    TEST_FUNCTION(nmod_mat_krylov_basis),
    TEST_FUNCTION(nmod_mat_krylov_diag_companion),
    TEST_FUNCTION(nmod_mat_krylov_mosaic_companion),
    TEST_FUNCTION(nmod_mat_krylov_elim),
    TEST_FUNCTION(nmod_mat_krylov_elim_coeffs),
    TEST_FUNCTION(nmod_mat_krylov_exceptions),
    TEST_FUNCTION(nmod_mat_multi_krylov_exceptions),
    TEST_FUNCTION(nmod_mat_mulmat),
    TEST_FUNCTION(nmod_mat_mulmat_probably_commute),
    TEST_FUNCTION(nmod_mat_mulmat_lazy),
    TEST_FUNCTION(nmod_mat_multi_krylov_kernel_mosaic_companion),
    TEST_FUNCTION(nmod_mat_multi_krylov_mulmat_noncommuting),
    TEST_FUNCTION(nmod_mat_multi_krylov),
    TEST_FUNCTION(nmod_mat_multi_krylov_operators),
    TEST_FUNCTION(nmod_mat_multi_krylov_noncommuting),
    TEST_FUNCTION(nmod_mat_multi_krylov_many_variables),
    TEST_FUNCTION(nmod_mat_multi_krylov_structured_operators),
    TEST_FUNCTION(nmod_mat_multi_krylov_points),
    TEST_FUNCTION(nmod_mat_multi_krylov_points_many_variables),
    TEST_FUNCTION(nmod_mat_multi_krylov_staircase),
    TEST_FUNCTION(nmod_mat_multi_krylov_jordan),
    TEST_FUNCTION(nmod_mat_multi_krylov_kronecker),
    TEST_FUNCTION(nmod_mat_multi_krylov_kronecker_noncommuting),
    TEST_FUNCTION(nmod_mat_multi_krylov_structured_medium),
    TEST_FUNCTION(nmod_mat_rand),
    TEST_FUNCTION(nmod_mat_rref_rows),
};

/* main function *************************************************************/

TEST_MAIN(tests)
