---
title: fmpz_mat_extra.h
header: fmpz_mat_extra.h
description: A multimodular algorithm for the multiplication of integer matrices.
category: Integers
order: 20
---

::: function
void fmpz_mat_mul_multimod(fmpz_mat_t C, const fmpz_mat_t A, const fmpz_mat_t B)

Computes `C = A * B` with a multimodular algorithm for matrix multiplication;
the dimensions must be compatible, and `C` may alias `A` or `B`.

::: details
Based on FLINT's `fmpz_mat_mul_multi_mod` implementation. Uses our
`fmpz_multimod_CRT` and FLINT's `nmod_mat_mul`. See
[](algorithms/low-level/multimodular#matmul).

Not used in the main algorithms of PML. With FLINT, use `fmpz_mat_mul`, which
chooses the algorithm (up to 250 times faster), or `fmpz_mat_mul_multi_mod` for
this one (1.5 to 2.2 times faster in 10 cases out of 11, equal in the last
one). December 2026, FLINT 3.7.0-dev, one x86-64 machine with AVX-512.
:::
:::
