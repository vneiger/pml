---
title: Multimodular reduction and Chinese remaindering
summary: Reduction of integers modulo several word-size primes, and reconstruction from the residues: hard-coded primes with results modulo a word-size integer, naive algorithms, and subproduct trees.
order: 20
---

## Hard-coded primes {#hard-coded-primes}

The functions `nmod_multimod_CRT_reduce` and `nmod_multimod_CRT_CRT` handle 1
to 4 hard-coded primes $p_0 < p_1 < p_2 < p_3$, all less than $2^{50}$, and
take as extra parameter another modulus $p$. The reduction takes vectors with
entries modulo $p$, and the results of the Chinese remaindering are reduced
modulo $p$. AVX2 is used for $p < 2^{50}$, long arithmetic otherwise.

**Reduction.** If $p < p_i$ (and in particular if $p < 2^{49}$), there is
nothing to do modulo $p_i$. Otherwise, a word $t = t_0 + 2^{32} t_1$ is reduced
as $t_0 + (2^{32} t_1 \bmod p_i)$, in floating point (this trick is used in
`nmod_poly_mul`).

**Chinese remaindering, small modulus.** With 4 primes, and residues
$c_0, c_1, c_2, c_3$, find coefficients $\alpha_0$, $\alpha_1$, $\alpha_2$,
$\alpha_3$ such that

$$ c = \alpha_0 + p_0 \alpha_1 + p_0 p_1 \alpha_2 + p_0 p_1 p_2 \alpha_3: $$

$$ \begin{aligned}
\alpha_0 &= c_0, \\
\alpha_1 &= (c_1 - \alpha_0) / p_0 \bmod p_1, \\
\alpha_2 &= (c_2 - (\alpha_0 + \alpha_1 p_0)) / (p_0 p_1) \bmod p_2, \\
\alpha_3 &= (c_3 - (\alpha_0 + \alpha_1 p_0 + \alpha_2 p_0 p_1))
    / (p_0 p_1 p_2) \bmod p_3.
\end{aligned} $$

Then everything is reduced modulo $p$. All this is done in floating point; the
inverses and the reductions of the products of primes, modulo $p$ and modulo
the $p_i$, are precomputed. Since $p_0 < p_1 < p_2 < p_3$, the coefficients
found so far need no reduction before they are used modulo the next prime.

**Chinese remaindering, large modulus.** This is inspired by multimod and CRT
in FLINT's `fft_small`. It uses the products of all primes but one, and their
inverses modulo that prime: the sum of the products of the cofactors by the
residues, multiplied by these inverses, is computed in long arithmetic, then
reduced modulo the product of the primes, and then modulo $p$.

## Reduction, naive algorithm {#reduce-naive}

`fmpz_multimod_naive_reduce` first reduces $A$ modulo the product of the
primes, if $|A|$ is not less than this product. Then, for each prime, it
computes a dot product between the limbs of $A$ and precomputed powers of two
modulo this prime.

- In general, these are the powers of $2^{\beta}$ modulo the prime, where
  $\beta$ is the number of bits of a word (`FLINT_BITS`), and the dot product
  is computed by `nmod_vec_dot_product_unbalanced`.
- When all primes are less than $2^{30}$, every 64-bit word in the input is
  sliced into $3 \times 24$ bits, and the powers are those of $2^{64}$,
  multiplied by $1$, $2^{24}$ and $2^{48}$. The dot products are computed by
  FLINT's `_nmod_vec_dot2_split`. We could do better, we don't use all
  $3 \times 24 = 72$ bits: instead, could slice $3 \times 64$ bits into
  $8 \times 24$ (instead of $9 \times 24$ here).

## Chinese remaindering, naive algorithm {#crt-naive}

`fmpz_CRT_naive_combine` computes $\sum_i m_i \prod_{j \ne i} p_j$, where
$p_0, p_1, \ldots$ are the primes and $m_0, m_1, \ldots$ are the input words.
For each limb index, it computes a 3-limb dot product between the $m_i$'s and
the limbs, at this index, of the precomputed cofactors $\prod_{j \ne i} p_j$,
and it adds it to the result. `fmpz_CRT_naive_CRT` first multiplies each
residue by the inverse of the cofactor modulo $p_i$, combines them, and reduces
the result modulo the product of the primes.

## Subproduct trees {#tree}

The functions with prefix `fmpz_multimod_CRT` use the above naive algorithms at
the leaves, and FLINT's `fmpz_multi_mod` and `fmpz_multi_CRT` with the products
of the primes of each leaf as moduli.

For the reconstruction, all multiplications by the inverses of the cofactors
are done on the residues, before the leaves are combined. For this, one needs,
modulo each prime, the inverse of the cofactor with respect to all primes. Let
the partial product of a leaf be the result of the combination with leaf values
equal to 1: if e.g. the primes of the leaf are $p_0, p_1, p_2$, this is
$p_1 p_2 + p_0 p_2 + p_0 p_1$. All partial products are combined with
`fmpz_multi_CRT_combine`, the result is reduced modulo all primes, and each
such remainder is inverted.

## Matrix multiplication {#matmul}

`fmpz_mat_mul_multimod` is based on FLINT's `fmpz_mat_mul_multi_mod`
implementation. It uses as many primes of 30 bits as needed for the bound on
the bit-length of the entries of the product, with one more bit when `A` or `B`
has negative entries. In that case, with $M$ the product of the primes, a
reconstructed entry $T$ is replaced by $T - M$ when $T > M/2$, which is the
case if and only if $\lfloor M/2 \rfloor < T$.
