---
title: Dot products
summary: Dot products modulo word-size integers: number of limbs for unbalanced entries, splitting of the products, and other attempts.
order: 10
---

This page is about the dot products of [](nmod_vec_extra) and [](nmod32_vec).
Below, $n$ is the modulus, $\ell$ is the length, and $\beta$ is the number of
bits of a word (`FLINT_BITS`).

## Number of limbs {#limbs}

`nmod_vec_dot_product_unbalanced` does not assume that the entries are reduced
modulo $n$: it is given bounds on the number of bits of the entries. All
entries of the 1st vector have at most $b_1 \le \beta$ bits, and all entries
of the 2nd vector have at most $b_2 \le \beta$ bits. The number of limbs needed
for a dot product of length $\ell$, which is 0, 1, 2, or 3, is that of

$$ \ell \, (2^{b_1} - 1) (2^{b_2} - 1). $$

Depending on it, the function uses 1, 2, or 3 limbs to store the result before
reduction.

- With 2 limbs, the entries need not be reduced, the sum must be less than
  $2^{2\beta}$. FLINT's macro `_NMOD_VEC_DOT2` is not used: since FLINT #2942
  its final reduction assumes entries reduced modulo $n$. There are two
  accumulators: the additions with carry do not wait for each other.
- With 3 limbs, the number of products we can do before overflow, in 2 limbs,
  is $2^{2\beta - (b_1 + b_2)}$. If this is at least 8, the products are
  accumulated 8 at a time in 2 limbs, and otherwise, this number of products at
  a time; each of these partial sums is then added to the 3-limb result.

`nmod_vec_integer_dot_product` proceeds as in this last case, without the final
reduction.

## Splitting at 56 bits {#split56}

`_nmod_vec_2dot2_split`, and the functions of [](nmod32_vec) whose name
contains `split`, are for a modulus of up to about $2^{30.5}$: the product of
two reduced entries fits in a word. The dot product without modular reduction
is represented as $d_0 + 2^{56} d_1$. They repeat this: accumulate 8 terms in
$d_0$, move its higher bits to $d_1$ and keep the lower 56 bits in $d_0$. The
result is then $d_0 + (2^{56} \bmod n) \, d_1$, reduced modulo $n$, where
$2^{56} \bmod n$ is the parameter `pow2_precomp`.

Accumulating 8 terms requires $n \le 1515531528$ (`DOT2_ACC8_MAX_MODULUS`). For
the functions of [](nmod32_vec), the requirement $\ell \le 380368697$
(`DOT2_ACC8_MAX_LEN`) ensures that $d_0 + (2^{56} \bmod n) \, d_1$ fits in 64
bits. See the bottom of `flint/src/nmod_vec/dot.c` for more details.

In the vectorized versions on 32-bit entries, the products are first those of
the low 32 bit word of each 64 bit word, and then those of the high 32 bit word
of each 64 bit word. For the latter, the vectors are shuffled with `vpshufd`;
one could also have used `vpsrlq`. The AVX-512 versions handle the last
incomplete vector with mask loads.

The functions whose name contains `msolve` split at 32 bits instead of 56.

## IFMA {#ifma}

`_nmod32_vec_dot_ifma_avx2` and `_nmod32_vec_dot_ifma_avx512` accumulate
separately the low 52 bits and the high 52 bits of the products of two entries,
and combine the two sums using $2^{52} \bmod n$.

## Other attempts {#attempts}

- Vectorized dot product in at most 32 bits with `madd_epi16` (AVX2). Issue:
  due to madd we split at 15 bits instead of 16, and are limited at 30 bits
  max, and for 30 bits or less this does not bring much compared to the AVX2
  `_nmod_vec_dot2_split` already in FLINT.
- Not tried: vectorization with dp VNNI (less widely available), should bring
  the same issue of limiting to 30 bits.
