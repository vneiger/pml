---
title: Krylov bases
summary: Computing the row rank profile of a Krylov matrix by chunks of rows, generated only when needed: priorities, budgets, rows computed from powers of the multiplication matrix, number of rows and cost, and a variant by doubling.
complexity: $O((r + m) D^2)$ operations for a basis of $r$ rows of length $D$ and $m$ indices, plus $O(r^3 + m r^2)$ for the kernel, and $O(D^3)$ when powers of the matrix are used.
order: 10
---

This page describes how the functions of [](nmod_mat_extra#krylov) compute the
Krylov basis of $K_{s,\beta}(V, M)$, that is, the row rank profile of this
matrix, and the minimal degrees $\delta_i$. The notation is that of this
section: $V$ is $m \times D$ with rows $V_0, \ldots, V_{m-1}$, $M$ is $D \times
D$, $s$ is the shift, $\beta$ the list of degree bounds, $r$ the rank, and the
pair $(i, e)$ designates the row $V_i M^e$.

## Overview {#schedule}

The rows are processed in priority order, that is, by increasing $(s_i + e,
i)$, generated only when needed and stopped at the first dependent row of each
index, and they are eliminated by chunks of at most $c$ consecutive rows ($c
\le 128$) using `nmod_mat_ple` and matrix products.

As soon as a row $(i, e)$ is found to depend on the previous ones, all the rows
$(i, e')$ with $e' > e$ are known to depend on the rows preceding them
[@JNSV17, Lemma 7.14], so they are never considered. Thus only $r + m$ rows are
processed, up to the rows of a chunk that follow a dependent row of the same
index $i$.

::: algorithm Blocked iterative computation of the row rank profile {#alg-krylov-basis}
While there remain rows to consider and fewer than $D$ rows are in the basis:

1. Form a chunk: the next rows $(i, e)$, $e \le \beta_i$, in increasing
   priority, for the indices $i$ without a dependent row so far, within the
   size and the budgets of the chunk ([](#budgets)).
2. Compute the rows of the chunk, $(i, 0)$ being $V_i$, and the others from
   previous rows of the same index multiplied by $M$ or by a power of $M$
   ([](#powers)).
3. Reduce the chunk by the span of the rows already in the profile and
   echelonize it ([](algorithms/krylov/elimination)), which tells which of its
   rows are independent.
4. Record the independent rows, which are the next rows of the Krylov basis,
   and the first dependent row $(i, e)$ of each index $i$, which gives
   $\delta_i = e$. If $(i, \beta_i)$ is independent, the degree bounds are not
   valid.
5. Append the independent rows to the basis of the elimination.

If $D$ rows are in the basis, the next row of each index without a dependent
row is dependent; for the kernels, these rows $V_i M^{\delta_i}$ are computed
([](#full-rank)).
:::

The degree bounds may be replaced by smaller ones: $V_i M^e$ depends on the
rows $V_i M^{e'}$ with $e' < e$ as soon as $e$ is the degree $\mu$ of the
minimal polynomial of $M$. So, when $\mu$ or a bound on it is known (see
[](algorithms/krylov/operators)), the bounds $\min(\beta_i, \mu)$ give the same
profile, and are valid if the $\beta_i$ are. For a Jordan matrix which is not
cyclic, this saves the rows of an index beyond $\mu$. Measured on Ice Lake,
Cascade Lake and Apple M4 (November 2026, 30 and 60 bits, $D = 256$ to $1024$,
Hermite shift, median per machine and modulus): for 4 nilpotent blocks of size
$D/4$, 1.24 to 1.34 times faster for the kernel and 1.46 to 1.58 for the basis;
for a diagonal matrix with each value repeated 4 times, 1.20 to 1.29 and 1.38
to 1.51.

The shift is first replaced by an equivalent one: for degree bounds at most
$b$, the gaps larger than $b + 1$ between the sorted shift entries are replaced
by $b + 1$, which gives a shift with entries in $[0, (m-1)(b+1)]$ for which the
order of the pairs $(i, e)$, $0 \le e \le b$, is the same. This avoids
overflows with arbitrary `slong` shift entries.

## Chunks {#chunks}

The default maximal number $c$ of rows processed at once is $D/8$, clamped to
$[16, 128]$ (on Zen 4, Ice Lake, Cascade Lake and Apple M4, November 2026,
within 1.05 times the best size except at 60 bits for $D = 128$: 1.08 to 1.17).
Chunks of more than $m + D$ rows are not useful: at most $r + m \le D + m$ rows
are needed.

## Budgets {#budgets}

A chunk is a run of consecutive rows in the priority order, of at most $c$
rows, with a budget of rows for each index $i$: the rows of an index which
appears several times in a chunk are computed from each other before knowing
whether they are independent, and the budget bounds the number of such rows
which may be wasted.

Let $f_i$ be the number of rows of $i$ found independent before the chunk, and
$p_i$ the number of rows $(i, e)$, $e < \beta_i$, among the first $D$ rows in
priority order. For generic inputs ($M$ cyclic and $V$ random), these $D$ rows
are independent whatever the shift (their determinant is a nonzero polynomial
in the entries of $V$), so they form the profile and $p_i = \delta_i$.

- As long as no index has stopped before its $p_i$ rows, the budget of $i$ is
  $\max(1, f_i, p_i - f_i)$ (once $f_i \ge 2^\lambda$ when rows come from
  powers of $M$ up to $M^{2^\lambda}$, see [](#powers)), so that the chunks are
  full and generically no row is wasted, except those which follow the first
  $D$ rows in the last chunk.
- Afterwards, it is $\max(1, f_i)$.

Hence fewer than $r + c$ rows are wasted in total: the budget $\max(1, f_i)$
wastes fewer than $\delta_i$ rows of $i$, the rows taken beyond it have $e <
p_i$ and are not wasted as long as no index stops early, and fewer than $c$
rows are wasted in the chunk where one does.

**Other strategy measured and not kept.** One could take the first $D$ rows in
priority order as one speculative chunk, eliminated by one `nmod_mat_ple`. This
is correct, and no work is lost when the guess fails (the chunk is a prefix of
the priority order, so its independent rows and the first dependent row of each
index are final, and the iteration resumes from there), but 0.91 to 1.03 times
as fast as the chunks for the kernel: one PLE of $D$ rows is about 1.2 times
slower than the elimination by chunks (0.6 to 1.0 against 0.5 to 0.9 products
at 30 bits, $D = 256$ to $1024$), and the $D \times D$ chunk costs copies. It
only gains in corner cases, e.g. for one nilpotent block driven by one index at
60 bits (1.7 to 5 times, as Crout's PLE skips the zeros of the triangular
Krylov matrix).

## Rows from powers of the matrix {#powers}

For a dense matrix $M$, a run of $c'$ rows $(i, e_0), \ldots, (i, e_0 + c' -
1)$ of one index in a chunk is generated from the rows at distance $q =
\min(2^\lambda, \text{largest power of two} \le \min(c', e_0))$ (or 1 if $e_0 =
0$), as

$$ V_i M^e = (V_i M^{e-q}) \, M^q, $$

with the powers $M^q$ computed by squaring when first needed (as in
Keller-Gehrig's algorithm); only $M$ and the highest power computed so far are
kept, and the runs which would need a lower power use $M$. For $\lambda = 0$,
each row is the previous one times $M$. The rows generated at the same step
with the same power, for all indices, are computed by one matrix product.

Using powers pays off when the products of a few rows by $M$ are limited by the
memory bandwidth (large $D$) and few indices are active (Hermite-type shift),
which the automatic choice targets. Powers are used only for $D \ge 1200$, and
only in the chunks where one index generates rows ($m = 1$, or a Hermite-type
shift; with more indices, the rows are already computed by products with
several rows). The squarings and the products of a few rows are done by
`nmod_mat_mul`, so the gain depends on its speed for the modulus: $M^2$ and
$M^4$ ($\lambda = 2$) are used for moduli below $2^{32}$, and below $2^{52}$
with AVX-512 IFMA (FLINT's IFMA products).

Measured at $D = 1600$, dense $M$, relative to products by $M$ only (November
2026, Zen 4, Ice Lake, Cascade Lake, Apple M4): with one index, 0.66 to 0.95
below $2^{32}$ (0.88 to 1.08 on Cascade Lake), where $\lambda = 2$ is within
1.17 times the best $\lambda$; 0.68 to 0.80 at 50 bits with IFMA, against 1.04
to 1.22 without ($\lambda = 1$); with two indices, up to 1.88 times slower on
x86 ($\lambda = 5$). Above $2^{52}$ there is no gain (1.25 to 1.72 with
$\lambda = 1$) since FLINT's SIMD vector-matrix products for these moduli (pull
request #2907 of FLINT).

With powers of $M$, the budget $p_i - f_i$ only starts once $f_i \ge
2^\lambda$, so that the run can use the power (measured: otherwise 2 to 6
percent slower with one index at $D = 1600$). Powers are used only for a dense
$M$: a power of a mosaic companion matrix has fewer unit rows, and would be a
dense product.

## Number of rows and cost {#number-of-rows}

At most $r + m$ rows are needed: the $r$ rows of the basis and, for the
kernels, the first dependent row of each index. Each index first takes, chunk
after chunk, its rows among the first $D$ rows in priority order, which
generically form the basis whatever the shift; once an index stops earlier,
each index takes at most as many rows in a chunk as it has in the basis so far
(one if it has none).

A few more rows may be computed: the rows of an index computed in the same
chunk after its first dependent row are discarded, fewer than $r + c$ in total
([](#budgets)), and for generic inputs only those which follow the first $D$
rows in the last chunk. The cost is $O((r + m) D^2)$ plus $O(r^3 + m r^2)$ for
the kernel ([](algorithms/krylov/elimination#relations)), and $O(D^3)$ for the
squarings of $M$ when its powers are used ([](#powers)).

### Full rank {#full-rank}

When $r = D$, the elimination stops, since all later rows are dependent: the
basis alone may then cost about $D$ rows (for instance, generically, the first
$D$ rows of $V$ when $m \ge D$), and the kernels compute the remaining
dependent rows $V_i M^{\delta_i}$ without eliminating them. There are at most
$\min(m, D)$ such rows with $\delta_i > 0$, which are computed by one product
for the kinds of matrices whose rows are generated by batches
([](algorithms/krylov/operators#rows)); for a dense $M$, batches of $c$ rows
were measured up to 1.08 times slower at $D = 64$, $m \ge D$.

## Doubling {#doubling}

The same output can be obtained by the Keller-Gehrig-type doubling algorithm of
[@JNSV17, Algorithm KrylovRankProfile], relying on the same assumption on the
degree bounds. PML contains an implementation of it, which is a reference
algorithm: the functions of [](nmod_mat_extra#krylov) do not use it.

::: algorithm Row rank profile by doubling {#alg-doubling}
1. Compute the row rank profile of $V$, its rows being sorted by priority
   $(s_i, i)$. Let $q = 1$.
2. While $q \le \max(\beta)$:
   - for the rows $(i, e)$ of the current profile with $e + q \le \beta_i$,
     compute the new rows $(i, e + q)$, as the products of these rows by $M^q$;
     if there is none, stop;
   - merge the two lists of rows, both sorted by priority, and replace the
     current profile by the row rank profile of the merged rows;
   - compute $M^{2q}$ by squaring $M^q$, and replace $q$ by $2q$.
:::

The powers $M^q$ depend on the kind of matrix. A dense matrix is itself
squared. For a Jordan matrix, on the block $b$, of size $D_b$ and eigenvalue
$x_b$, a row $v$ is multiplied by the polynomial $h = (x_b + X)^q \bmod
X^{D_b}$, in the sense that $v$ is replaced by the coefficients of $v(X) h(X)
\bmod X^{D_b}$; $h$ is computed by repeated squaring. If all blocks have size
1, the $D$ values $x_b^q$ are stored in one vector, so that squaring them and
applying them are element-wise products. The other kinds are handled from the
dense matrix.
