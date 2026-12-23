---
title: Multiplication with small-prime FFTs
summary: Products of polynomial matrices with FLINT's `fft_small` transforms, with the products of the transformed matrices done by a kernel on the transforms or by `nmod_mat_mul`.
order: 30
---

This page describes `nmod_poly_mat_mul_sd_fft_direct` and
`nmod_poly_mat_mul_sd_fft_matmul`: polynomial matrix multiplication $C = A B$
by evaluation-interpolation with FLINT's `fft_small` transforms. Here $A$ is $m
\times k$ with entries of length at most $\ell_A$, and $B$ is $k \times n$ with
entries of length at most $\ell_B$, over $\Z/p\Z$. The middle products by the
same routines are in [](algorithms/multiplication/middle-product#fft).

::: algorithm Product of polynomial matrices with `fft_small` {#alg-fft}
1. Plan: fix the FFT depth from $\ell_A + \ell_B - 1$, and the set of primes
   from the bound on the output coefficients ([](#primes)).
2. Transform every entry of $B$, and every entry of $A$.
3. For each prime and each evaluation point, compute the product of the
   matrices formed by the values of $A$ and of $B$ at this point.
4. Inverse transform and chinese remainder each entry of $C$.
:::

Each of the four steps is a loop over independent tasks and is run over the
FLINT thread pool. Threads are requested once for the whole product, so the
`fft_small` functions called inside a task find none left and run serially: one
transform per thread is coarser, and scales further, than their own threading
over the (at most four) primes. When the matrix is too small for this to pay,
no threads are requested and their per-prime threading applies as usual.

## Number of primes {#primes}

Before reduction modulo $p$, the output coefficients are sums of at most $k
\min(\ell_A, \ell_B)$ products of two residues. So $\mathit{np}$ primes are
used, with

$$ \prod_{i < \mathit{np}} p_i \ge k \min(\ell_A, \ell_B) \, p^2. $$

For a 64-bit $p$ and the 50-bit FFT primes this means 3 primes unless $k
\min(\ell_A, \ell_B)$ exceeds $2^{22}$, in which case 4; smaller $p$ may need
only 1 or 2. When $p$ is itself an FFT prime of at most 50 bits with enough
2-adicity, a single transform modulo $p$ is used instead (no CRT at all).

This direct transform modulo $p$ is forced whenever $p$ allows it (see
[](algorithms/multiplication/choice#kinds)): its setup cost, proportional to
the transform length, is amortized over the $m k + k n + m n$ transforms of a
matrix product, unlike in a single polynomial product.

## Naive products on the transforms {#direct}

`nmod_poly_mat_mul_sd_fft_direct` uses the naive (cubic) matrix multiplication
algorithm directly on the transforms: at step 3, it computes $\sum_l A_{i,l}
B_{l,j}$ pointwise for every $(i, j)$, with the normalization factor of the
inverse transform folded once into the transforms of $B$, and with the
reductions of the sums batched.

Step 3 is organized tile by tile, where a tile is a range of at most 256 points
of the transforms, with the transforms stored tile major, so that one pass over
the tiles of one prime reads each transform of $A$ and of $B$ exactly once, in
order, while the innermost work reuses the tiles of a block of 8 columns of $B$
out of L1 across all the rows of $A$. The pointwise stage is then close to the
arithmetic peak rather than bandwidth bound.

**Batched reductions.** The pointwise dot products modulo one prime $q <
2^{50}$ are done in double precision, with entries of $A$ in $(-4q, 4q)$ (raw
forward transforms) and entries of $B$ in $(-q, q)$ (forward transforms scaled
by the normalization factor). Each product is in $(-4q^2, 4q^2)$, hence the
modular multiplication of `fft_small` returns it in $(-3q/2, 3q/2)$. Sums are
reduced only every four products: the running total is then bounded by $q + 4
\cdot 3q/2 = 7q < 2^{53}$, so it is exact in double precision, and it is
brought back to $[-q, q]$.

Sparsity is exploited on the side of $A$: the entries of $A$ which are zero are
skipped in the dot products.

## Products of the matrices of evaluations {#matmul}

`nmod_poly_mat_mul_sd_fft_matmul` calls `nmod_mat_mul` on the evaluations: it
is the counterpart of `nmod_poly_mat_mul_sd_fft_direct`, and the `fft_small`
analogue of what `nmod_poly_mat_mul_geometric` does with a geometric
progression of evaluation points
([](algorithms/multiplication/evaluation#geometric)). The plan is exactly the
same. At step 2, the residues are stored point major: for each prime $p_i$ and
each evaluation point, the $m k$ values of $A$ form one contiguous $m \times k$
matrix over $\Z/p_i\Z$, and likewise for $B$ and $C$. At step 3, there is one
call to `nmod_mat_mul` for each prime and each point, on borrowed storage (no
copy in or out).

Sparsity is not exploited, unlike in `nmod_poly_mat_mul_sd_fft_direct`: zero
entries of $A$ and $B$ are materialised as zero residues, since `nmod_mat_mul`
reads whole matrices.

## Memory {#memory}

Both routines store $m k + k n + m n$ transforms, each of them being
$\mathit{np}$ times the transform length words, when this fits the budget,
which is the larger of $2^{28}$ bytes and twice the size of the operands and
the result. (Only the points read by the inverse transform are stored, not the
$2^{\mathit{depth}}$ of a full transform.) Otherwise, the operands are
processed by groups. The storage is retained across calls: a thread that has
performed one large product keeps a working set of the order of a small
multiple of the operands it was given.

- In `nmod_poly_mat_mul_sd_fft_direct`, the rows of $A$ and, if that is still
  not enough, the columns of $B$ are processed by groups. Grouping the rows of
  $A$ is free in transform count (each entry of $A$ and of $B$ is still
  transformed exactly once) and only trades memory for bandwidth, since every
  group of rows streams the transforms of $B$ once. Grouping the columns of
  $B$, which only happens when the $k n$ transforms of $B$ alone exceed the
  budget, does cost transforms: $A$ is then transformed once per group of
  columns.
- In `nmod_poly_mat_mul_sd_fft_matmul`, the number of rows of $A$ and the
  number of columns of $B$ in a group are balanced, rather than the rows of $A$
  alone being cut: they are the outer dimensions of the matrices handed to
  `nmod_mat_mul`, and that routine changes algorithm on the smallest of the
  three dimensions.

The bound scales with the problem since the bandwidth the grouping trades away
is not free:

- for `nmod_poly_mat_mul_sd_fft_direct`, measured at dimension 256, lengths
  256, modulo a generic 60-bit prime (three primes): 26.2 s within $2^{28}$
  bytes, against 20.9 s undivided;
- for `nmod_poly_mat_mul_sd_fft_matmul`, measured at dimension 512, lengths
  128, modulo a 50-bit FFT prime: the pointwise stage takes 25.2 s in groups of
  115 (a 256MB bound), 23.1 s in groups of 374 (1GB) and 14.5 s undivided
  (3GB).
