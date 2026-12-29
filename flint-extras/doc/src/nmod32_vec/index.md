---
title: nmod32_vec.h
header: nmod32_vec.h
description: Functions for vectors over $\Z/n\Z$, $n < 2^{32}$.
category: Vectors and word-size arithmetic
order: 20
---

Some functions to deal with vectors over $\Z/n\Z$ with entries stored on 32
bits. Assumes `FLINT_BITS == 64`. Assumes `unsigned int` is 32 bits.

They are not used in the main algorithms of PML. FLINT has no function for
vectors or matrices with 32-bit entries. Matrix-vector products compared with
FLINT's `nmod_mat_mul_nmod_vec`, which works on 64-bit entries, for a 30-bit
modulus (December 2026, FLINT 3.7.0-dev, one x86-64 machine with AVX-512):
`_nmod32_vec_mdot2_split_avx512` and `_nmod32_vec_mdot3_split_avx512` are 1.0
to 1.7 times faster, `_nmod32_vec_mdot_msolve_native_avx2` is 1.1 to 7 times
slower.

Programs which include this header must be compiled with the instruction set
flags that PML was built with, see [](machine_vectors).

::: summary algorithms/low-level/dot-products :::

## Types, memory management {#types}

::: type
uint

`unsigned int`; assumes this is 32 bits on this machine.
:::

::: type
n32_ptr
n32_srcptr

Pointers to a vector of `uint`, respectively `uint *` and `const uint *`.
:::

::: function
n32_ptr _nmod32_vec_init(slong len)

Returns a vector of length `len`, allocated with `flint_malloc`. Its entries
are not initialized.
:::

::: function
void _nmod32_vec_clear(n32_ptr vec)

Frees the vector `vec`, allocated with `_nmod32_vec_init`.
:::

::: function
void _nmod32_vec_rand(n32_ptr vec, flint_rand_t state, slong len, nmod_t mod)

Utility: sets the entries of `vec`, of length `len`, to uniform random integers
modulo `mod.n`.
:::

## Constraints on the modulus and the length {#constraints}

::: macro
DOT2_ACC8_MAX_MODULUS
DOT2_ACC8_MAX_LEN

The functions below accumulate 8 terms:

- the modulus is at most `DOT2_ACC8_MAX_MODULUS`, which is `1515531528` (about
  $2^{30.5}$);
- `len` is at most `DOT2_ACC8_MAX_LEN`, which is `380368697` (about
  $2^{28.5}$).

See constraints (C0-8) and (C2) at the bottom of `flint/src/nmod_vec/dot.c` for
more details; FLINT no longer needs (C2), the functions below do, since they
compute the final value in one word.
:::

::: warning
All the functions below assume both `mod.n <= DOT2_ACC8_MAX_MODULUS` and
`len <= DOT2_ACC8_MAX_LEN`. Behaviour is undefined if that is not satisfied.
:::

In all the functions below, the entries of the input vectors are reduced modulo
`mod.n`, and so are the results. When there is a parameter `pow2_precomp`, it
must be `2^56 mod mod.n`, except for the variants with IFMA instructions
(`_nmod32_vec_dot_ifma_avx2`). The functions whose name ends with `_avx2` are
only available with AVX2 instructions (`PML_HAVE_AVX2`), and those whose name
ends with `_avx512` with AVX-512 instructions (`PML_HAVE_AVX512`).

## Dot product {#dot}

::: function
uint _nmod32_vec_dot_split(n32_srcptr vec1, n32_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp)
uint _nmod32_vec_dot_split_avx2(n32_srcptr vec1, n32_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp)
uint _nmod32_vec_dot_split_avx512(n32_srcptr vec1, n32_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp)

Returns the dot product of `vec1` and `vec2`, of length `len`, modulo `mod.n`.

::: details
See [](algorithms/low-level/dot-products#split56).
:::
:::

::: function
uint _nmod32_vec_dot_msolve_avx2(n32_srcptr vec1, n32_srcptr vec2, slong len, uint PRIME)

Same as `_nmod32_vec_dot_split` modulo `PRIME`, duplicating msolve's
matrix-vector product (for a single dot product). This is slower.
:::

::: function
uint _nmod32_vec_dot_ifma_avx2(n32_srcptr vec1, n32_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp)
uint _nmod32_vec_dot_ifma_avx512(n32_srcptr vec1, n32_srcptr vec2, slong len, nmod_t mod, ulong pow2_precomp)

IFMA variant of `_nmod32_vec_dot_split`. Unfinished: requires `len` multiple of
32 (the remaining terms are ignored), and at most 4096. Here `pow2_precomp`
must be `2^52 mod mod.n`. Both are only available with AVX-512 instructions
(`PML_HAVE_AVX512`).

::: details
These were written with the `avx_ifma` flag in mind, but can probably be
discarded.
:::
:::

## 2-dot and 3-dot product {#dot2-dot3}

::: function
void _nmod32_vec_dot2_split(uint * res0, uint * res1, n32_srcptr vec1, n32_srcptr vec2_0, n32_srcptr vec2_1, slong len, nmod_t mod, ulong pow2_precomp)
void _nmod32_vec_dot2_split_avx2(uint * res0, uint * res1, n32_srcptr vec1, n32_srcptr vec2_0, n32_srcptr vec2_1, slong len, nmod_t mod, ulong pow2_precomp)
void _nmod32_vec_dot2_split_avx512(uint * res0, uint * res1, n32_srcptr vec1, n32_srcptr vec2_0, n32_srcptr vec2_1, slong len, nmod_t mod, ulong pow2_precomp)

Similar to `_nmod32_vec_dot_split`, computes `res0 = vec1 * vec2_0` and
`res1 = vec1 * vec2_1`.
:::

::: function
void _nmod32_vec_dot3_split_avx2(uint * res, n32_srcptr vec1, n32_srcptr vec2_0, n32_srcptr vec2_1, n32_srcptr vec2_2, slong len, nmod_t mod, ulong pow2_precomp)
void _nmod32_vec_dot3_split_avx512(uint * res, n32_srcptr vec1, n32_srcptr vec2_0, n32_srcptr vec2_1, n32_srcptr vec2_2, slong len, nmod_t mod, ulong pow2_precomp)

Similar to `_nmod32_vec_dot_split`, computes `res[i] = vec1 * vec2_i` for
`i = 0, 1, 2`.
:::

## Multi dot product {#mdot}

Several dot products with fixed operand, as in matrix-vector product. The
functions below compute the matrix-vector product
`mv[i] = sum(mat[i,j]*vec[j], 0 <= j < len)` modulo `mod.n`, for
`0 <= i < nrows`, where:

- `vec`: vector of length `len`;
- `mat`: matrix with `nrows` rows of length `>= len`, stored contiguously;
- `stride`: indicates how far away `mat[i,j]` and `mat[i+1,j]` are in memory.

::: function
void _nmod32_vec_mdot_split(n32_ptr mv, n32_srcptr mat, n32_srcptr vec, slong nrows, slong len, slong stride, nmod_t mod)
void _nmod32_vec_mdot_split_avx2(n32_ptr mv, n32_srcptr mat, n32_srcptr vec, slong nrows, slong len, slong stride, nmod_t mod)
void _nmod32_vec_mdot_split_avx512(n32_ptr mv, n32_srcptr mat, n32_srcptr vec, slong nrows, slong len, slong stride, nmod_t mod)

Naive via `_nmod32_vec_dot_split`.
:::

::: function
void _nmod32_vec_mdot2_split(n32_ptr mv, n32_srcptr mat, n32_srcptr vec, slong nrows, slong len, slong stride, nmod_t mod)
void _nmod32_vec_mdot2_split_avx2(n32_ptr mv, n32_srcptr mat, n32_srcptr vec, slong nrows, slong len, slong stride, nmod_t mod)
void _nmod32_vec_mdot2_split_avx512(n32_ptr mv, n32_srcptr mat, n32_srcptr vec, slong nrows, slong len, slong stride, nmod_t mod)

Like `_nmod32_vec_mdot_split` but handling 2 rows at a time, via
`_nmod32_vec_dot2_split`.
:::

::: function
void _nmod32_vec_mdot3_split_avx2(n32_ptr mv, n32_srcptr mat, n32_srcptr vec, slong nrows, slong len, slong stride, nmod_t mod)
void _nmod32_vec_mdot3_split_avx512(n32_ptr mv, n32_srcptr mat, n32_srcptr vec, slong nrows, slong len, slong stride, nmod_t mod)

Like `_nmod32_vec_mdot_split` but handling 3 rows at a time, via
`_nmod32_vec_dot3_split_avx2` and `_nmod32_vec_dot3_split_avx512`.
:::

::: function
void _nmod32_vec_mdot_msolve_via_dot_avx2(n32_ptr mv, n32_srcptr mat, n32_srcptr vec, slong nrows, slong len, slong stride, nmod_t mod)
void _nmod32_vec_mdot_msolve_native_avx2(n32_ptr mv, n32_srcptr mat, n32_srcptr vec, slong nrows, slong len, slong stride, nmod_t mod)

Duplicate msolve's matrix-vector product: the first one calls
`_nmod32_vec_dot_msolve_avx2` for each row, the second one does the computation
natively.
:::
