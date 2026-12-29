---
title: machine_vectors.h
header: machine_vectors.h
description: Some basic additions to FLINT's machine vectors.
category: Vectors and word-size arithmetic
order: 50
---

Some basic additions to FLINT's machine vectors. This header includes
`flint/machine_vectors.h`, which defines the types `vec1n`, `vec1d`, `vec2d`,
`vec4d`, `vec4n`, when `PML_HAVE_MACHINE_VECTORS` is defined, and the header of
the intrinsics when `PML_HAVE_AVX2` is defined.

Programs which include this header, or [](nmod32_vec), must be compiled with
the instruction set flags that PML was built with (`-march=...`, see `_CFLAGS`
in the Makefile). In particular, on x86 with a FLINT which has `fft_small`, it
does not compile without the flags for AVX2 and FMA. The other headers of PML
do not need this.

## Basic additions {#basic}

These functions are defined when `PML_HAVE_MACHINE_VECTORS` is, with additional
conditions for some of them.

::: function
vec1n vec1n_addmod(vec1n a, vec1n b, vec1n n)

Returns $a + b \bmod n$, assuming $a, b$ reduced modulo $n$. Defined when
`PML_HAVE_AVX2` is (already in FLINT's `machine_vectors.h` for NEON/ARM64).
:::

::: function
vec1d vec1d_addmod(vec1d a, vec1d b, vec1d n)

Returns $a + b \bmod n$, assuming $a, b$ reduced modulo $n$.
:::

::: function
vec4d vec4d_addmod(vec4d a, vec4d b, vec4d n)

Returns $a + b \bmod n$, assuming $a, b$ reduced modulo $n$. Defined when
`PML_HAVE_AVX2` is.
:::

::: function
vec4d vec4d_load_unaligned_nn_ptr(nn_ptr a)

Loads a `vec4n` from `a` and converts it to `double`; the entries must be less
than $2^{52}$.
:::

::: function
void vec4d_store_unaligned_nn_ptr(nn_ptr dest, vec4d a)

Converts a `vec4d` to `vec4n` and stores it; the entries must be integers in
$[0, 2^{52})$.
:::

## AVX-only additions {#avx}

Some AVX-only additions to FLINT's machine vectors.

::: function
ulong _mm512_hsum(__m512i a)

AVX-512 horizontal sum. Defined when `PML_HAVE_AVX512` is.
:::

## Small transposes of `ulong` blocks {#transpose}

`vec4n_unpacklo`, `vec4n_unpackhi`, `vec4n_permute2_0_2`, `vec4n_permute2_1_3`
and `VEC4N_TRANSPOSE` (and `vec2n_unpacklo`, `vec2n_unpackhi` on NEON) are
provided by `flint/machine_vectors.h` for both its AVX2 and NEON backends since
FLINT #2871 (cache-efficient and SIMD `nmod_mat` transpose).

::: macro
VEC8N_TRANSPOSE(z0, z1, z2, z3, z4, z5, z6, z7, a0, a1, a2, a3, a4, a5, a6, a7)

$8 \times 8$ transpose of `ulong` blocks, AVX-512: 24 shuffle uops for 64
words. View the 8 vectors as the rows of an $8 \times 8$ matrix; named
arguments rather than arrays, as `VEC4D_TRANSPOSE`, so that nothing has to live
in memory. Defined when `PML_HAVE_AVX512` is.
:::
