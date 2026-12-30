---
title: fmpz_extra.h
header: fmpz_extra.h
description: Multimodular reduction and Chinese remaindering of integers, for word-size moduli.
category: Integers
order: 10
---

Multimodular reduction and Chinese remaindering of integers, for word-size
moduli: naive algorithms, and subproduct trees combined with naive algorithms.

These functions are only used by `fmpz_mat_mul_multimod`, and not in the main
algorithms of PML (polynomial matrices). FLINT has equivalents:
`fmpz_comb_init`, `fmpz_multi_mod_ui`, `fmpz_multi_CRT_ui`, and
`fmpz_multi_mod_t`, `fmpz_multi_CRT_t` for moduli of any size.

Comparison of `fmpz_multimod_CRT_*` with `fmpz_comb_*` and `fmpz_multi_*_ui` on
30 cases, with 5 to 4000 primes of 29 to 63 bits (December 2026, FLINT
3.7.0-dev, one x86-64 machine with AVX-512). FLINT is

- up to 20 times faster for the initialization;
- 1.02 to 4.2 times faster for Chinese remaindering;
- 1.05 to 2.2 times faster for the reduction, except in 3 cases, where PML is
  1.05 to 1.2 times faster.

This was measured when the leaves of the subproduct trees could have up to 399
primes; with at most 200 primes, as now, the Chinese remaindering of PML is up
to 1.5 times faster for 201 to 599 primes.

::: summary algorithms/low-level/multimodular :::

## Multimodular reduction, naive algorithms {#multimod-naive}

::: type
fmpz_multimod_naive_struct
fmpz_multimod_naive_t

Data structure for multi-modular reduction (naive algorithms, word-size
moduli). The fields are:

- `num_primes`: number of primes;
- `primes`: the primes;
- `mod`: the primes as `nmod_t`;
- `prod`: product of all primes;
- `num_limbs`: number of limbs of `prod`;
- `powers_of_two`: `powers_of_two[i]` contains powers of two modulo
  `primes[i]`;
- `small_moduli`: whether all primes are less than $2^{30}$.
:::

::: function
void fmpz_multimod_naive_init(fmpz_multimod_naive_t mmod, nn_srcptr primes, ulong num_primes)

Copies `primes` in `mmod->primes` (length is `num_primes`), and computes the
other fields of `mmod`.
:::

::: function
void fmpz_multimod_naive_clear(fmpz_multimod_naive_t mmod)

Frees all memory in `mmod`.
:::

::: function
void fmpz_multimod_naive_reduce(ulong * out, const fmpz_t A, const fmpz_multimod_naive_t mmod)

Computes `out[i] = A mod mmod->primes[i]` for all `i`.

::: details
See [](algorithms/low-level/multimodular#reduce-naive).
:::
:::

## Chinese remaindering, naive algorithms {#crt-naive}

::: type
fmpz_CRT_naive_struct
fmpz_CRT_naive_t

Data structure for Chinese remaindering (naive algorithms, word-size moduli).
The fields are:

- `prod`: product of all primes;
- `prime_bit_length`: maximum bit-length of all primes;
- `primes`: the primes;
- `inverses`: $1 / \prod_{j \ne i}$ `primes[j]` modulo `primes[i]`;
- `coefficients`: `coefficients[i][j]` = `i`-th limb of $\prod_{k \ne j}$
  `primes[k]`;

- `mod`: `mod[i]` = $\Z/$`primes[i]`$\Z$;
- `num_primes`: number of primes;
- `num_limbs`: number of limbs of `prod`.
:::

::: function
void fmpz_CRT_naive_init(fmpz_CRT_naive_t mmod, nn_srcptr primes, ulong num_primes)

Prepares the vectors of coefficients and inverses. The moduli must be nonzero
and pairwise coprime (not necessarily prime), and there must be at least one.
An exception is raised if they are not pairwise coprime.
:::

::: function
void fmpz_CRT_naive_clear(fmpz_CRT_naive_t mCRT)

Clears all memory.
:::

::: function
void fmpz_CRT_naive_combine(fmpz_t A, nn_srcptr m, const fmpz_CRT_naive_t mCRT)

Computes `A = sum_i m[i] * prod_{j != i} primes[j]`. Each `m[i]` must have at
most `mCRT->prime_bit_length` bits. The result is not reduced modulo the
product of the primes.
:::

::: function
void fmpz_CRT_naive_CRT(fmpz_t A, nn_srcptr m, const fmpz_CRT_naive_t mCRT)

Computes `A` such that `A mod primes[j] = m[j]` for all `j`, with $0 \le A$
less than the product of the primes; `m[j]` must be reduced modulo `primes[j]`.

::: details
See [](algorithms/low-level/multimodular#crt-naive).
:::
:::

## Multimodular reduction and CRT, subproduct trees {#multimod-crt}

::: macro
MULTIMOD_CRT_LEAF_SIZE

Maximum number of primes in a leaf in `fmpz_multimod_CRT_init`, which is `200`.
With at most 200 primes, there is a single leaf: only the naive algorithms are
used.
:::

::: type
fmpz_multimod_CRT_struct
fmpz_multimod_CRT_t

Data structure for multimod and Chinese remaindering (subproduct trees and
naive algorithms, word-size moduli). The fields are:

- `num_primes`: number of primes;
- `size_leaves`, `num_leaves`: number of primes in each leaf (possibly less in
  the last one), and number of leaves;
- `inverse_cofactors`: the inverses of the cofactors, modulo each prime;
- `leaves_mod`, `leaves_CRT`: data for the naive algorithms at the leaves;
- `products_leaves`: the products of the primes of each leaf;
- `top_mod`, `top_CRT`: data for FLINT's `fmpz_multi_mod` and `fmpz_multi_CRT`,
  with the products of the leaves as moduli;
- `product_primes`: product of all primes.
:::

::: function
void fmpz_multimod_CRT_init(fmpz_multimod_CRT_t mmod, nn_srcptr primes, ulong num_primes)

Prepares the leaves and the trees for the `num_primes` moduli given in
`primes`. The moduli must be nonzero and pairwise coprime (not necessarily
prime), and there must be at least one. An exception is raised if they are not
pairwise coprime.
:::

::: function
void fmpz_multimod_CRT_clear(fmpz_multimod_CRT_t mmod)

Clears all memory used by `mmod`.
:::

::: function
void fmpz_multimod_CRT_reduce(ulong * out, const fmpz_t A, const fmpz_multimod_CRT_t mmod)

Computes `out[i] = A mod primes[i]` for all `i`, `primes` being those given to
`fmpz_multimod_CRT_init`.
:::

::: function
void fmpz_multimod_CRT_CRT(fmpz_t A, nn_srcptr m, const fmpz_multimod_CRT_t mmod)

Computes `A` such that `A mod primes[j] = m[j]` for all `j`, with $0 \le A$
less than the product of the primes; `m[j]` must be reduced modulo `primes[j]`.

::: details
See [](algorithms/low-level/multimodular#tree).
:::
:::

::: function
void _fmpz_multi_CRT_combine(fmpz * outputs, const fmpz_multi_CRT_t P, fmpz * inputs)
void fmpz_multi_CRT_combine(fmpz_t output, const fmpz_multi_CRT_t P, fmpz * inputs)

Helper function. Similar to FLINT's `fmpz_multi_CRT_precomp`, except that we do
not multiply by cofactors at the leaves. The result is still reduced modulo the
product of moduli (except by `fmpz_multi_CRT_combine` when there is a single
modulus, in which case `output` is a copy of the input). `outputs` must have
length `P->localsize`, with initialized entries.
:::
