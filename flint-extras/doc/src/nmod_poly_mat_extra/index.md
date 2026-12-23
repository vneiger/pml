---
title: nmod_poly_mat_extra.h
header: nmod_poly_mat_extra.h
description: Main header for matrices with univariate polynomial entries modulo word-size prime.
category: Univariate polynomial matrices
order: 10
---

This is the main header for functions for matrices over the univariate
polynomials with coefficients in a finite field $\Z/p\Z$ for "small" $p$
(word-size, so that we use a representation with FLINT's `nmod`). The purpose
of this header is only to include all relevant headers (each one gathers
functions for a specific kind of tasks). It may contain a few declarations that
do not require a separate header (for the moment).

All parameters are supposed to be initialized.

## Included headers {#included-headers}

Besides `pml.h` and FLINT's `nmod_poly_mat.h`, this header includes, in this
order:

- [](nmod_poly_mat_utils/index), which itself includes [](nmod_mat_poly/index);
- [](nmod_poly_mat_io/index);
- [](nmod_poly_mat_forms/index);
- [](nmod_poly_mat_arith/index);
- [](nmod_poly_mat_multiply/index);
- [](nmod_poly_mat_approximant/index);
- [](nmod_poly_mat_determinant/index);
- [](nmod_poly_mat_inverse/index);
- [](nmod_poly_mat_linsolve/index);
- [](nmod_poly_mat_kernel/index);
- [](nmod_poly_mat_relation_basis/index);
- [](nmod_poly_mat_row_basis/index);
- [](nmod_poly_mat_division/index).

It does not include [](nmod_poly_mat_interpolant/index), which must be included
separately.
