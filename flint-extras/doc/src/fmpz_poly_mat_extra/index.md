---
title: fmpz_poly_mat_extra.h
header: fmpz_poly_mat_extra.h
description: Multiplication of matrices of integer polynomials.
category: Integers
order: 30
---

::: warning
The two functions below are declared but **not implemented**: calling them
gives an error when linking. With FLINT, use `fmpz_poly_mat_mul`.
:::

::: function
void fmpz_poly_mat_mul_waksman(fmpz_poly_mat_t C, const fmpz_poly_mat_t A, const fmpz_poly_mat_t B)

Waksman's algorithm for matrix multiplication. Does $n^3/2 + O(n^2)$ products,
but many additions. Good for small matrices with large entries.
:::

::: function
void fmpz_poly_mat_mul_multimod(fmpz_poly_mat_t C, const fmpz_poly_mat_t A, const fmpz_poly_mat_t B)

A multimodular algorithm for matrix multiplication.
:::
