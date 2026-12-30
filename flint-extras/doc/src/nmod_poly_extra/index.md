---
title: nmod_poly_extra.h
header: nmod_poly_extra.h
description: Complements to FLINT's nmod_poly: a test for the use of geometric progressions of points modulo a word-size prime.
category: Vectors and word-size arithmetic
order: 40
---

## Geometric progressions {#geometric}

::: macro
NMOD_POLY_CAN_USE_GEOMETRIC(modn, len)

Tests whether the prime modulus `modn` allows for evaluation, interpolation,
and extrapolation at `len` points in geometric progression. The test is
`modn >= 10 * len`.

::: details
For this, the functions currently in FLINT require to find an element of order
`>= 2*len`; `nmod_find_root`, which looks for an order larger than `2*len`,
finds one as soon as `modn > 2*len + 1`. For the moment `modn >= 10*len` is
required just to make sure that such an element is easily found with
`nmod_find_root`.
:::
:::
