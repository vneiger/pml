---
title: nmod_poly_mat_io.h
header: nmod_poly_mat_io.h
extra-headers: nmod_poly_mat_extra
description: Printing functions for univariate polynomial matrices over nmod.
category: Univariate polynomial matrices
order: 60
---

Printing functions for univariate polynomial matrices over `nmod`.

## Pretty printing {#print}

::: function
void nmod_poly_mat_print_pretty(const nmod_poly_mat_t mat, const char * var)

Matrix pretty print to standard output, with `var` as the name of the variable.
:::

::: function
void nmod_poly_mat_degree_matrix_print_pretty(const nmod_poly_mat_t mat)
void nmod_poly_mat_degree_matrix_shifted_print_pretty(const nmod_poly_mat_t mat, const slong * shift, orientation_t orient)

Print the degree matrix, see [](nmod_poly_mat_forms#degree-matrix). For uniform
shift, one can input `shift = NULL`.
:::

::: function
void nmod_poly_mat_leading_matrix_print_pretty(const nmod_poly_mat_t mat, const slong * shift, orientation_t orient)

Print the leading matrix, see [](nmod_poly_mat_forms#leading-matrix). For
uniform shift, one can input `shift = NULL`.
:::
