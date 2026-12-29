---
title: sagemath_extra.h
header: sagemath_extra.h
description: Printing towards SageMath format.
category: Interfaces
order: 10
---

Printing towards SageMath format, to standard output.

## Printing {#print}

::: function
void slongvec_print_sagemath(const slong * shift, slong length)

Prints a vector of `slong` as a list, e.g. `[1,-2,3]`, followed by a newline.
:::

::: function
void nmod_poly_print_sagemath(const nmod_poly_t pol, const char * var)

Prints an `nmod_poly`, with `var` as the name of the variable.
:::

::: function
void nmod_mat_print_sagemath(const nmod_mat_t mat)

Prints an `nmod_mat` as a list of lists, one for each row, which can be given
to SageMath's `matrix`, followed by a newline; the modulus is not printed.
:::

::: function
void nmod_poly_mat_print_sagemath(const nmod_poly_mat_t mat, const char * var)

Prints an `nmod_poly_mat` as a list of lists, one for each row, which can be
given to SageMath's `matrix`, followed by a newline; the modulus is not
printed. `var` is the name of the variable.
:::
