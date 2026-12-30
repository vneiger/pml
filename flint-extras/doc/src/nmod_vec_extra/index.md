---
title: nmod_vec_extra.h
header: nmod_vec_extra.h
description: Extra functions for vectors over $\Z/n\Z$, mostly dot products.
category: Vectors and word-size arithmetic
order: 10
---

Some functions to deal with vectors over `nmod`.

They are not used in the main algorithms of PML (polynomial matrices), which
use FLINT's functions for dot products and vector-matrix products
(`_nmod_vec_dot`, `nmod_mat_nmod_vec_mul`, etc). The comparisons given below
are from December 2026, with FLINT 3.7.0-dev, on one x86-64 machine with
AVX-512.

::: summary algorithms/low-level/dot-products :::

## Primes {#primes}

::: function
void nmod_vec_primes(nn_ptr v, slong n, flint_bitcnt_t s)

Sets `v` to the `n` smallest primes larger than $2^{s-1}$, for `n >= 1` and `s
>= 2`. An exception is raised if they do not all have `s` bits.

::: details
Only used by `fmpz_mat_mul_multimod`. FLINT has no equivalent: a loop on
`n_nextprime`.
:::
:::

## Dot product {#dot-product}

::: function
void nmod_vec_integer_dot_product(nn_ptr res, nn_srcptr v1, nn_srcptr v2, ulong len, ulong max_bits1, ulong max_bits2)

Computes `sum(v1[i]*v2[i], 0 <= i < len)`, and stores the result in 3 limbs of
`res`, least significant limb first.

- `v1` and `v2` have length at least `len`, `len < 2^FLINT_BITS`;
- all entries of `v1` have `<= max_bits1` bits, `max_bits1 <= FLINT_BITS`;
- all entries of `v2` have `<= max_bits2` bits, `max_bits2 <= FLINT_BITS`.

::: details
Only used by `fmpz_CRT_naive_combine`. FLINT has no public equivalent.
:::
:::

::: function
ulong nmod_vec_dot_product_unbalanced(nn_srcptr v1, nn_srcptr v2, ulong len, ulong max_bits1, ulong max_bits2, nmod_t mod)

Computes `sum(v1[i]*v2[i], 0 <= i < len)` modulo `mod.n`. Does not assume input
is reduced modulo `mod.n`.

- `v1` and `v2` have length at least `len`, `len < 2^FLINT_BITS`;
- all entries of `v1` have `<= max_bits1` bits, `max_bits1 <= FLINT_BITS`;
- all entries of `v2` have `<= max_bits2` bits, `max_bits2 <= FLINT_BITS`.

::: details
The result before reduction is stored in 1, 2 or 3 limbs, depending on `len`,
`max_bits1` and `max_bits2`; see [](algorithms/low-level/dot-products#limbs).

Only used by `fmpz_multimod_naive_reduce`. When the entries are reduced modulo
`mod.n`, use FLINT's `_nmod_vec_dot`, which is 1 to 4.8 times faster;
otherwise, FLINT has no equivalent.
:::
:::

::: function
void _nmod_vec_2dot2_split(nn_ptr res, nn_srcptr vec10, nn_srcptr vec11, nn_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp)

Identical to FLINT's `_nmod_vec_dot2_split`, but handles 2 vectors at a time:
`res[0] = dot(vec10, vec2)`, `res[1] = dot(vec11, vec2)`.

The entries must be reduced modulo `mod.n`, with `mod.n <= 1515531528`, and
`pow2_precomp` must be `2^56 mod mod.n`. The length is limited as well:
`len <= 47546087` is sufficient.

::: details
This is only declared when `FLINT_BITS == 64`. It is vectorized when PML is
compiled with AVX2 instructions. See
[](algorithms/low-level/dot-products#split56).

Not used in PML. With FLINT, use two calls to `_nmod_vec_dot`, which for 30
bits take the same time at length 16, and 1.2 to 1.4 times longer above.
:::
:::
