---
title: Dot products
summary: Dot products modulo word-size integers: number of limbs for unbalanced entries, splitting of the products or of the entries, and several dot products at once.
order: 10
---

This page is about the dot products of [](nmod_vec_extra) and [](nmod32_vec).
Below, $n$ is the modulus, $\ell$ is the length, and $\beta$ is the number of
bits of a word (`FLINT_BITS`).

## Number of limbs {#limbs}

`nmod_vec_dot_product_unbalanced` and `nmod_vec_dot_product_multi` do not
assume that the entries are reduced modulo $n$: they are given bounds on the
number of bits of the entries. All entries of the 1st vector have at most
$b_1 \le \beta$ bits, and all entries of the 2nd vector have at most
$b_2 \le \beta$ bits. The number of limbs needed for a dot product of length
$\ell$, which is 0, 1, 2, or 3, is that of

$$ \ell \, (2^{b_1} - 1) (2^{b_2} - 1). $$

Depending on it, the functions use 1, 2, or 3 limbs to store the result before
reduction.

- With 2 limbs, the entries need not be reduced, the sum must be less than
  $2^{2\beta}$. FLINT's macro `_NMOD_VEC_DOT2` is not used: since FLINT #2942
  its final reduction assumes entries reduced modulo $n$. For a single dot
  product, there are two accumulators: the additions with carry do not wait for
  each other.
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

## Splitting at 26 bits {#split26}

`_nmod_vec_dot_product_split26`, `_nmod_vec_dot_product_split26_avx` and
`_nmod_vec_dot_product_multi_2_split26` split each entry into its low 26 bits
and its high part. This gives three sums: $s_0$ for the products of two low
parts, $s_1$ for the products of a low part and a high part, and $s_2$ for the
products of two high parts. The result is $s_0 + 2^{26} s_1 + 2^{52} s_2$, with
the two words

$$ \lfloor s_1 / 2^{38} \rfloor + \lfloor s_2 / 2^{12} \rfloor
   \quad \text{(high)}, \qquad
   2^{26} s_1 + 2^{52} s_2 + s_0 \quad \text{(low)}. $$

If splitting at 26, each product is 52 bits, can allow at most 12 additional
bits. The number of terms that this allows depends on the size of the high
part, since the parts are not balanced. It could make sense to balance them to
allow more terms (info from the bounds on the number of bits could be useful),
but only if this really is interesting in terms of speed.

These are draft versions, not properly checked for overflow. The three sums fit
in a word for $\ell \le 4096$ if the entries have at most 51 bits, for $\ell
\le 2048$ with 52 bits, and for $\ell \le 1024$ with 53 bits. But the carry of
the addition of $2^{52} s_2$ and $s_0$ in the low word is lost, so that, within
these bounds, the result is wrong if and only if

$$ (s_2 \bmod 2^{12}) \, 2^{52} + s_0 \ge 2^{64}. $$

This cannot happen if one of the two vectors has entries of at most 26 bits,
since then $s_2 = 0$. Otherwise, the smallest length for which this can happen
is 2049 for entries of 27 bits, 410 for 28 bits, 82 for 29 bits, 19 for 30
bits, 5 for 31 bits, and 2 from 32 bits on.

## IFMA {#ifma}

`_nmod_vec_dot_product_ifma256` and `_nmod_vec_dot_product_ifma512` accumulate
separately the low 52 bits and the high 52 bits of the products of two entries
of at most 52 bits. The products of the last entries, fewer than a vector, are
added in 2 limbs.

`_nmod32_vec_dot_ifma_avx2` and `_nmod32_vec_dot_ifma_avx512` do the same on
32-bit entries; they combine the two sums using $2^{52} \bmod n$.

## Several dot products {#multi}

In `nmod_vec_dot_product_multi`, the vectors `v[i]` can be seen as the rows of
a matrix with $\ell$ rows and $k$ columns. The variants with a suffix such as
`v8_32` handle blocks of 8 rows and 32 columns of this matrix. These are
attempts at making the compiler do the vectorization for us; get some
improvements, but not gigantic.

For 1 limb, on two different machines:

- one (recent, AVX-512) is most often faster with `v8_8` (but sometimes `v8_32`
  better, e.g. $\ell = 128$, $k = 16$);
- another one (2020, no AVX-512) is most often faster with `v8_32`, and
  `v16_16` > `v8_8`.

For 2 limbs:

- 8_8, 8_32, 16_16 look similar, and on an AVX-512 machine, are faster than 1_8
  or basic;
- the version splitting at 26 bits (no blocking yet; might be attempted) with
  AVX-512 is faster than the above with a factor sometimes > 2.

For 3 limbs, there is at the moment no attempt at blocking or other things;
will depend on what happens for 1 and 2 limbs.

## Other attempts {#attempts}

- Vectorized dot product in at most 32 bits with `madd_epi16` (AVX2). Issue:
  due to madd we split at 15 bits instead of 16, and are limited at 30 bits
  max, and for 30 bits or less this does not bring much compared to the AVX2
  `_nmod_vec_dot2_split` already in FLINT.
- Not tried: vectorization with dp VNNI (less widely available), should bring
  the same issue of limiting to 30 bits.
