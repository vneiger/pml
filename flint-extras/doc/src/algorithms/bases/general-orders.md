---
title: Approximant bases with one order per column
summary: Divide and conquer on the sum of the orders, with PM-Basis and linear algebra on Krylov matrices at the nodes, and computation of the shifted Popov form.
order: 30
---

This page describes how `nmod_poly_mat_approximant_basis` computes a shifted
ordered weak Popov or shifted Popov approximant basis of a polynomial matrix
$F$ with $m$ rows, at order $d_b$ (`orders[b]`) for column $b$. See
[](nmod_poly_mat_approximant#conventions) for the definitions.

## The choice at each node {#nodes}

With $D$ the sum of the orders and $n$ the number of columns of positive order,
the algorithm is a divide and conquer on $D$. At each node:

- when $D = 0$, the result is the identity
  ([](nmod_poly_mat_approximant#order-zero));
- when all these columns have the same order, `nmod_poly_mat_pmbasis` is used
  (with its Krylov leaves, see [](algorithms/bases/pmbasis#krylov-leaves));
- otherwise, when $n' < m$ and $D \le c\, m / n'^{1/3}$ for
  $n' = \lceil D / \max_b d_b \rceil$ (the average number of columns per order,
  at most $n$), one call to `nmod_poly_mat_approximant_basis_krylov` (the
  shift-Popov basis);
- otherwise, when the orders are close to each other
  ($n \max_b d_b \le (1 + \varepsilon) D$), `nmod_poly_mat_pmbasis` on the
  input whose column $b$ is multiplied by $x^{\max_a d_a - d_b}$, at order
  $\max_a d_a$;
- otherwise, a first basis at the orders $\min(d_b, \tau)$, with $\tau$ such
  that they sum to about $D/2$, a second one for the residual at the remaining
  orders (middle products, columns with windows of similar lengths grouped
  together), and their product: see [](#split).

The values are, by default, $c = 8$ and $\varepsilon = 0.25$
([](guide/getting-started/tuning)).

**The direct Krylov call.** The direct Krylov function costs about
$D^2 (D + m)$ operations, whatever the shift and however $D$ is split into
columns. The cutoff $c$ is not the one of the leaves of
`nmod_poly_mat_pmbasis`: here, the alternative to a direct call is a split
whose two halves have dense $m \times m$ products, and nodes with one order go
to `nmod_poly_mat_pmbasis`. The number $n'$ is the average number of conditions
per level: it is $n$ for one order, and it is smaller than the number of
columns when few columns have the largest orders. Measured on four machines
(2026-11, 30 to 60 bits, $m = 16$ to $256$, with the previous M-Basis and
M-IntBasis): for the direct calls, $c = 8$ ($c = 4$ would be better for
$m = 256$ and worse for $m = 16$).

**Close orders.** Measured on four machines (2026-11): with two distinct
orders, the split gives two calls to `nmod_poly_mat_pmbasis` and $\varepsilon$
must be at most $0.25$, while many distinct orders prefer $\varepsilon = 1$.

## The split {#split}

At a node whose columns of positive order do not all have the same order and
which is too large for a direct Krylov call, the first half is the problem at
orders $t_b \le d_b$ and the second half the residual problem at orders
$d_b - t_b$, for the columns with $d_b > t_b$:

$$ G_{*,b} = (x^{-t_b} P_1 F_{*,b}) \bmod x^{d_b - t_b}, $$

computed by middle products, one for each value of $t_b$ and each group of
windows $d_b - t_b$ within a factor 2. The orders of the first half are
$t_b = \min(d_b, \tau)$, where $\tau$ is the smallest value with
$\sum_b \min(d_b, \tau) \ge D/2$: for this quasi-uniform cut, all $t_b$ are
equal to $\tau$ for the columns with $d_b > t_b$.

The basis is $P_2 P_1$, as in [](algorithms/bases/pmbasis): it is shift-ordered
weak Popov if $P_1$ is, and $P_2$ is for the shifted row degree of $P_1$.

## Shifted Popov form {#popov}

For `POPOV`, unless the basis found is already in shift-Popov form, it is
normalized as in `nmod_poly_mat_popov_from_weak_popov`: by a constant
transformation for all inputs of full column rank over large fields in our
tests (rank-deficient inputs often need the simple transformations), otherwise
by simple transformations when their estimated cost is small enough; beyond
that, a second basis is computed with the shift $-\delta$, where $\delta$ is
the shift-pivot degree, and normalized by a constant transformation, which
takes about the time of the first basis.

**Second basis.** Let $P$ be the first basis, with pivots on the diagonal of
degrees $\delta = \rdeg_s(P) - s$, for the shift $s$. The $s$-Popov basis $Q$
is also $(-\delta)$-Popov with $(-\delta)$-pivot degree $\delta$, so that the
second basis, computed with the shift $-\delta$, is $Q$ up to a constant
transformation.

**Bound on the simple transformations.** They are used when they are estimated
to cost at most $4 m^2 D \log_2(D/m + 2)$ coefficient operations (the constant
4 is a default value), against a second basis. This was measured on one machine
only (Sapphire Rapids VM, 31 bits).
