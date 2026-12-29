---
title: PM-Basis
summary: Approximant bases at a uniform order, by divide and conquer on the order: residuals by middle products, M-Basis as base case, and linear algebra on Krylov matrices for few columns.
order: 20
---

This page describes how `nmod_poly_mat_pmbasis` computes a shifted ordered weak
Popov approximant basis $P$ (`appbas`) of an $m \times n$ polynomial matrix $F$
(`pmat`), in the case where the order is given by a single integer $\sigma$
(`order`). See [](nmod_poly_mat_approximant#conventions) for the definitions.
This is inspired from the algorithm *pmbasis* described in [@GJV2003] and
[@GL2014].

## Divide and conquer {#divide-and-conquer}

The function computes a first basis at order $\sigma/2$, finds the so-called
*residual matrix*, computes a second basis at order $\sigma/2$, and deduces the
sought basis by multiplying the two obtained bases.

The first recursive call returns an approximant basis $P_1$ such that
$P_1 F = 0 \bmod x^{\sigma/2}$, and the residual matrix has the same dimensions
as $F$ and is defined by the matrix middle product

$$ (x^{-\sigma/2} P_1 F) \bmod x^{\sigma/2}. $$

::: algorithm PM-Basis, for $F$ at order $\sigma$ and the shift $s$ {#alg-pmbasis}
1. If $\sigma = 0$ or $n = 0$, return the identity.
2. If $n$ and $\sigma$ are small enough compared to $m$, return the basis
   computed by linear algebra on a Krylov matrix ([](#krylov-leaves)).
3. If $\sigma$ is at most the threshold of [](#base-case), return the basis
   computed by `nmod_poly_mat_mbasis` ([](algorithms/bases/mbasis)).
4. Let $\sigma_1 = \lfloor \sigma/2 \rfloor$ and
   $\sigma_2 = \sigma - \sigma_1$. Compute recursively a basis $P_1$ of $F$ at
   order $\sigma_1$ for the shift $s$.
5. Compute the residual $G = (x^{-\sigma_1} P_1 F) \bmod x^{\sigma_2}$ by a
   middle product.
6. Compute recursively a basis $P_2$ of $G$ at order $\sigma_2$ for the shift
   $\rdeg_s(P_1)$, and return $P_2 P_1$.
:::

The recursion itself never creates a node of order zero: it splits orders
larger than the threshold, which is at least 1, into two positive orders.

## Krylov leaves {#krylov-leaves}

At each node of the recursion, with $m \times n$ the dimensions of the matrix
and $\sigma$ the order at this node, if

$$ n < m \quad \text{and} \quad n \sigma \le \frac{c\, m}{n^{1/3}} $$

for a constant $c$ depending on $m$, the basis of this node is computed
directly by `nmod_poly_mat_approximant_basis_krylov` (linear algebra on a
Krylov matrix, about $D^2 (D + m)$ operations for $D = n \sigma$), which is
faster than the recursion for inputs with few columns and an order that is not
too large compared to $m/n$. The test is made at each node of the recursion, so
that Krylov replaces the whole subtree below the first node where it holds.

This gives the shift-Popov basis of the node; when such a leaf is used at the
top of the recursion, $P$ is the shift-Popov basis, and in any case it is
shift-ordered weak Popov.

The direct Krylov function costs about $D^2 (D + m)$ operations for an $m$-row
problem with $D$ conditions (the sum of the orders), whatever the shift and
however $D$ is split into columns, whereas the cost of PM-Basis grows with $m$
and decreases with the number of columns $n$.

The value of $c$ depends on $m$; by default ([](guide/getting-started/tuning)),
it is:

| number of rows | cutoff |
|---|---|
| $m \le 4$ | no leaf |
| $4 < m < 64$ | $c = 3$ |
| $m \ge 64$ | $c = 6$ |

Measured on four machines (2026-11, 30 to 60 bits, $m = 16$ to $256$, with the
previous M-Basis and M-IntBasis), $c = 6$ was the best value. With the
rewritten M-Basis and M-IntBasis (2026-11), the leaf loses for small $m$, hence
the values above.

The same cutoff is used when the shift-Popov form is requested
(`nmod_poly_mat_approximant_basis` and `nmod_poly_mat_interpolant_basis` with
`POPOV`): a Krylov leaf at the top gives it directly, but the Popov step after
a first basis is now cheap for most inputs (one constant transformation). The
cutoff by $m$ ties with a cutoff 6 for all $m$ with the zero shift and with
shifts that leave the pivot degrees balanced, and loses with spread shifts (up
to 25x at $m = 16$ to $32$ with Hermite-like shifts), where a larger cutoff is
wanted for both forms.

## Base case {#base-case}

At orders up to a threshold, the basis is computed by `nmod_poly_mat_mbasis`;
the base cases then have orders from about half of this threshold. The base
case pays off up to about 512 conditions $n \sigma$: the threshold is

- $512$ for $n = 1$,
- $192$ for $n = 2$,
- $\max(32, \lfloor 512/n \rfloor)$ for $n \ge 3$,

then capped as follows. This was measured on one machine only (Emerald Rapids
VM), with the Krylov leaf off; the best value also grows with the modulus
($384/n$ at 31 bits, $768/n$ at 60 bits).

**Cap of the threshold.** Let $\sigma_K$ be the largest order of a Krylov leaf
for the given $m$ and $n$. A node of order between $\sigma_K$ and the threshold
otherwise runs the base case on its whole order, whereas splitting it gives
Krylov leaves. So the threshold is replaced by $\sigma_K$ (at least 1) if it is
larger, for few columns and large $m$, with conditions by target:

| target | condition for the cap |
|---|---|
| AVX-512 | $32 n \le m$, $m \ge 64$, and a modulus of at most 52 bits |
| aarch64 | $16 n \le m$, and $m \ge 64$ or ($n = 1$ and $m \ge 32$) |
| others | $16 n \le m$ and $m \ge 64$ |

With AVX-512, above $2^{52}$, the uncapped threshold is the best, and the cap
loses for $m$ smaller than $64$ even for $n = 1$. Measured on five machines
(2026-12).
