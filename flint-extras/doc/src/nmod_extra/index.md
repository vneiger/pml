---
title: nmod_extra.h
header: nmod_extra.h
description: A few extra functionalities for $\F_p$, and multimodular reduction and Chinese remaindering with 1 to 4 hard-coded primes.
category: Vectors and word-size arithmetic
order: 30
---

A few extra functionalities for $\F_p$.

## Extra functionalities {#misc}

::: function
ulong nmod_find_root(ulong n, nmod_t mod)

Finds an element of order larger than `n`, `mod.n` being prime. Returns 0 if
there is none, that is, if `n >= mod.n - 1`.
:::

## CRT and multimod {#crt}

- We only handle 1 to 4 hard-coded primes $p_0, \ldots, p_k$.
- We take as extra parameter another modulus $p$.
- Multimod reduces vectors of `ulong` modulo all $p_i$'s.
- CRT does Chinese remainders, and reduces the result modulo $p$.
- Use AVX2 for $p < 2^{50}$, long arithmetic otherwise.

Not used in PML. FLINT has nothing public; similar functions are internal to
its `fft_small` module.

See [](algorithms/low-level/multimodular#hard-coded-primes).

::: macro
PRIME0
PRIME1
PRIME2
PRIME3

The hard-coded primes: `659706976665601`, `910395627798529`, `1086317488242689`
and `1108307720798209`. `PRIME0 < PRIME1 < PRIME2 < PRIME3` is needed for the
`double` implementation. 4 primes should be enough for all practical purposes
involving nmods.
:::

::: type
nmod_multimod_CRT_struct
nmod_multimod_CRT_t

Data for the CRT and multimod functions below. The main fields are:

- `num_primes`: the number of primes;
- `p`, `mod`: the modulus $p$;
- `primes`, `mod_primes`, `primes_inv`: the hard-coded primes, the same as
  `nmod_t`, and their inverses as `double`.

The other fields are the data precomputed for the case $p < 2^{50}$ (`pinv` and
the last `double` fields), or for the other case (`data`, `inverse_cofactors`).
:::

::: function
void nmod_multimod_CRT_init(nmod_multimod_CRT_t C, ulong p, ulong num_primes)

Initializes all data in `C`, for the modulus `p` and the first `num_primes`
hard-coded primes, `num_primes <= 4`; if it is 0, the default value 4 is used.
:::

::: function
void nmod_multimod_CRT_clear(nmod_multimod_CRT_t C)

Clears all data in `C`.
:::

::: function
void nmod_multimod_CRT_CRT(nn_ptr out, nn_ptr * residues, ulong nb, nmod_multimod_CRT_t C)

Computes `out[i] = CRT(residues[j][i], j < num_primes) mod p`, for `i < nb`.
This is only implemented with machine vectors (`PML_HAVE_MACHINE_VECTORS`).
:::

::: function
void nmod_multimod_CRT_reduce(nn_ptr * residues, nn_ptr input, ulong nb, nmod_multimod_CRT_t C)

Computes `residues[j][i] = input[i] mod prime[j]`, for `i < nb`,
`j < num_primes`. The entries of `input` must be reduced modulo `p`. This is
only implemented with AVX2 instructions (`PML_HAVE_AVX2`).
:::
