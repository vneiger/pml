---
title: fmpz_mat_extra.h
header: fmpz_mat_extra.h
description: A multimodular algorithm for the multiplication of integer matrices.
category: Integers
order: 20
---

::: function
void fmpz_mat_mul_multimod(fmpz_mat_t C, const fmpz_mat_t A, const fmpz_mat_t B)

Computes `C = A * B` with a multimodular algorithm for matrix multiplication.
This is only implemented with AVX2 instructions (`PML_HAVE_AVX2`).

::: details
Based on FLINT's `fmpz_mat_mul_multi_mod` implementation. Uses our
`fmpz_multimod_CRT` and FLINT's `nmod_mat_mul`. See
[](algorithms/low-level/multimodular#matmul).
:::
:::
