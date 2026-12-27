/*
    Copyright (C) 2025 Vincent Neiger

    This file is part of PML.

    PML is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License version 2.0 (GPL-2.0-or-later)
    as published by the Free Software Foundation; either version 2 of the
    License, or (at your option) any later version. See
    <https://www.gnu.org/licenses/>.
*/

/* Include functions *********************************************************/

#include "t-dot_product.c"
#include "t-integer_dot_product.c"
#include "t-primes.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(nmod_vec_dot_product_unbalanced),
    TEST_FUNCTION(nmod_vec_2dot2_split),
    TEST_FUNCTION(nmod_vec_integer_dot_product),
    TEST_FUNCTION(nmod_vec_primes),
};

/* main function *************************************************************/

TEST_MAIN(tests)

