---
title: nmod_vec_extra.h
header: nmod_vec_extra.h
description: Extra functions for vectors over $\Z/n\Z$, mostly dot products.
category: Vectors and word-size arithmetic
order: 10
---

Some functions to deal with vectors over `nmod`.

::: summary algorithms/low-level/dot-products :::

## Primes {#primes}

::: function
void nmod_vec_primes(nn_ptr v, slong n, flint_bitcnt_t s)

Vector of `n` consecutive primes of exactly `s` bits.
:::

## Dot product {#dot-product}

::: function
void nmod_vec_integer_dot_product(nn_ptr res, nn_srcptr v1, nn_srcptr v2, ulong len, ulong max_bits1, ulong max_bits2)

Computes `sum(v1[i]*v2[i], 0 <= i < len)`, and stores the result in 3 limbs of
`res`.

- `v1` and `v2` have length at least `len`, `len < 2^FLINT_BITS`;
- all entries of `v1` have `<= max_bits1` bits, `max_bits1 <= FLINT_BITS`;
- all entries of `v2` have `<= max_bits2` bits, `max_bits2 <= FLINT_BITS`.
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
:::
:::

## Dot product: draft and experiments {#experiments}

::: warning
The functions of this section are drafts and experiments: they are not properly
checked for overflow.
:::

::: function
ulong _nmod_vec_dot_product_split26(nn_srcptr v1, nn_srcptr v2, ulong len, nmod_t mod)
ulong _nmod_vec_dot_product_split26_avx(nn_srcptr v1, nn_srcptr v2, ulong len, nmod_t mod)

Dot product of `v1` and `v2`, of length `len`, modulo `mod.n`, obtained by
splitting the entries at 26 bits. The second version is only available with
AVX2 instructions (`PML_HAVE_AVX2`).

::: warning
A carry may be lost when the parts of the result are gathered, and then the
result is wrong. This can happen as soon as both vectors have entries of more
than 26 bits, even for small lengths; see
[](algorithms/low-level/dot-products#split26) for the exact condition.
:::

::: details
The version `_nmod_vec_dot_product_split26_avx` is interesting (beyond 30-31
bits) on a Zen 4 laptop: speed-up about 2 for lengths a few 100s. See
[](algorithms/low-level/dot-products#split26).
:::
:::

::: function
ulong _nmod_vec_dot_product_ifma256(nn_srcptr v1, nn_srcptr v2, ulong len, nmod_t mod)
ulong _nmod_vec_dot_product_ifma512(nn_srcptr v1, nn_srcptr v2, ulong len, nmod_t mod)

Dot product of `v1` and `v2`, of length `len`, modulo `mod.n`, with the AVX-512
IFMA instructions, on vectors of 256 bits and 512 bits, respectively. These
functions are only available with AVX-512 instructions (`PML_HAVE_AVX512`). The
entries must be less than $2^{52}$, and `len` at most 4096. In progress.

::: details
See [](algorithms/low-level/dot-products#ifma).
:::
:::

## Several dot products {#multi}

Several dot products with same left operand, as in vector-matrix product.

::: function
void nmod_vec_dot_product_multi(nn_ptr uv, nn_srcptr u, nn_srcptr * v, ulong len, ulong k, ulong max_bits_u, ulong max_bits_v, nmod_t mod)

Computes `uv[j] = sum(u[i]*v[i][j], 0 <= i < len)` modulo `mod.n`, for
`0 <= j < k`. Does not assume input entries are reduced modulo `mod.n`.

- `u` has length at least `len`, `len < 2^FLINT_BITS`;
- all entries of `u` have `<= max_bits_u` bits, `max_bits_u <= FLINT_BITS`;
- `v` points to at least `len` vectors `v[0],..,v[len-1]`, each of length at
  least `k`, with entries of `<= max_bits_v` bits, `max_bits_v <= FLINT_BITS`.

::: details
The results before reduction are stored in 1, 2 or 3 limbs, depending on `len`,
`max_bits_u` and `max_bits_v`; see [](algorithms/low-level/dot-products#limbs).
For 3 limbs, there is at the moment no attempt at blocking or other things. For
the choices that have been compared, see
[](algorithms/low-level/dot-products#multi).
:::
:::

::: function
void _nmod_vec_dot_product_multi_1_v1_8(nn_ptr uv, nn_srcptr u, nn_srcptr * v, ulong len, ulong k, nmod_t mod)
void _nmod_vec_dot_product_multi_1_v8_8(nn_ptr uv, nn_srcptr u, nn_srcptr * v, ulong len, ulong k, nmod_t mod)
void _nmod_vec_dot_product_multi_1_v8_32(nn_ptr uv, nn_srcptr u, nn_srcptr * v, ulong len, ulong k, nmod_t mod)
void _nmod_vec_dot_product_multi_1_v16_16(nn_ptr uv, nn_srcptr u, nn_srcptr * v, ulong len, ulong k, nmod_t mod)

Variants of `nmod_vec_dot_product_multi` which store the results in 1 limb
before reduction: the sums must be less than `2^FLINT_BITS`. In the suffix
`_vI_J`, `I` is the number of vectors `v[i]` and `J` the number of columns `j`
handled at a time.

::: details
The code used by `nmod_vec_dot_product_multi` for 1 limb is the same as
`_nmod_vec_dot_product_multi_1_v8_32`.
:::
:::

::: function
void _nmod_vec_dot_product_multi_2_v1_8(nn_ptr uv, nn_srcptr u, nn_srcptr * v, ulong len, ulong k, nmod_t mod)
void _nmod_vec_dot_product_multi_2_v4_8(nn_ptr uv, nn_srcptr u, nn_srcptr * v, ulong len, ulong k, nmod_t mod)
void _nmod_vec_dot_product_multi_2_v8_8(nn_ptr uv, nn_srcptr u, nn_srcptr * v, ulong len, ulong k, nmod_t mod)
void _nmod_vec_dot_product_multi_2_v4_32(nn_ptr uv, nn_srcptr u, nn_srcptr * v, ulong len, ulong k, nmod_t mod)

Same as `_nmod_vec_dot_product_multi_1_v1_8` and its variants, with the results
stored in 2 limbs before reduction: the sums must be less than
`2^(2*FLINT_BITS)`.
:::

::: function
void _nmod_vec_dot_product_multi_2_split26(nn_ptr uv, nn_srcptr u, nn_srcptr * v, ulong len, ulong k, nmod_t mod)

Variant of `nmod_vec_dot_product_multi` obtained by splitting the entries at 26
bits. Limited to entries of at most about 52 bits.

::: warning
This is a draft version, not properly checked for overflow. A carry may be lost
when the parts of the results are gathered, and then the result is wrong, as
with `_nmod_vec_dot_product_split26`; see
[](algorithms/low-level/dot-products#split26) for the exact condition.
:::
:::
