---
title: Division with remainder and normal forms
summary: Division of polynomial matrices by expansion at infinity (one power series solution whose precision is the length of the quotient, then one short product for the remainder) or by a schoolbook algorithm, and normal forms modulo a row space.
order: 30
---

This page describes how the functions of [](nmod_poly_mat_division) compute the
quotient and the remainder of divisions with remainder and of reductions to
normal forms. The definitions are given there: see
[](nmod_poly_mat_division#division) and
[](nmod_poly_mat_division#normal-forms).

In this page, $A$ is a $k \times m$ polynomial matrix, $B$ is an $m \times m$
polynomial matrix, and $(Q, R)$ is the pair such that $A = Q B + R$ and $R
B^{-1}$ is strictly proper, unless stated otherwise.

The values of the thresholds given here are the defaults, which `make tune` can
change ([](guide/getting-started/tuning)). Some of them depend on whether
`nmod_mat_mul` has FLINT's AVX512-IFMA kernel ("with IFMA" below, see
[](algorithms/multiplication/choice#kinds)).

## Expansion at infinity {#expansion-at-infinity}

**Shifts.** The pair $(Q, R)$ is computed by expansion at infinity: let $\rho$
(on the rows of $B$; `rshift` in the functions) and $\gamma$ (on its columns;
`cshift` in the functions) be such that $\deg(B_{i,j}) \le \rho_i + \gamma_j$
for all $i, j$, and such that the constant matrix $L$ whose entry $(i,j)$ is
the coefficient of degree $\rho_i + \gamma_j$ of $B_{i,j}$ is invertible.
Equivalently, $B$ is row reduced for the shift $-\gamma$, with $(-\gamma)$-row
degree $\rho$ and leading matrix $L$; or column reduced for the shift $-\rho$,
with $(-\rho)$-column degree $\gamma$ (each row and each column of $L$ is
nonzero).

Let $a = \rdeg_{-\gamma}(A)$ (see [](nmod_poly_mat_forms#degrees)) and $y =
1/x$. Then

$$ \tilde{B} = x^{-\rho} B x^{-\gamma} \quad \text{and} \quad
   \tilde{A} = x^{-a} A x^{-\gamma} $$

(with $x^{v}$ the diagonal matrix of the $x^{v_i}$) are polynomial matrices in
$y$, with $\tilde{B}(0) = L$ invertible, and

$$ A B^{-1} = x^{a} (\tilde{A} \tilde{B}^{-1}) x^{-\rho}. $$

Hence $Q_{i,j}$ is the reverse with respect to $a_i - \rho_j$ of $S_{i,j}$,
where

$$ S = \tilde{A} \tilde{B}^{-1} \bmod y^\sigma \quad \text{with} \quad
   \sigma = \max(a) - \min(\rho) + 1. $$

The series solution $S$ is computed by `nmod_poly_mat_solve_series`, and its
cost is driven by the degree of the quotient, not by the degrees of $A$ and
$B$. Then $R = A - Q B$ is computed modulo $x^{\cdeg(B)_j}$ on column $j$, by
wrapped or low products (see `_nmod_poly_mat_sub_mul_wrap`).

Classical cases:

- $B$ column reduced ($\rho = 0$, $\gamma = \cdeg(B)$);
- $B$ row reduced for a shift $s$ ($\rho = \rdeg_s(B)$, $\gamma = -s$);
- the pivot columns of a Popov form ($\rho = 0$, $\gamma$ is the pivot degrees,
  $L$ is the identity);
- the dual potentials of the assignment problem on the degrees of $B$, when the
  bound on the degree of its determinant is reached (see
  `_nmod_poly_mat_degree_det_bound_potentials`).

## Unbalanced degrees {#groups}

The row $i$ of $S$ only needs the precision $a_i - \min(\rho) + 1$, which is
the length of the row $i$ of the quotient, and the column $j$ of $R$ only needs
the coefficients below $\cdeg(B)_j$: the rows of $A$ are processed by groups of
close quotient lengths (one series solution per group), and the columns of $R$
by groups of close bounds (one product per group, the columns with bound zero
being zero).

Sorted by increasing length, a group starting at length $v_0$ receives the next
lengths $v$ such that $v < 2 v_0$ or $v < g$, by default with $g = 32$ for the
rows and $g = 8$ for the columns (measured on five machines, 2026-12). So all
the lengths below $g$ are in the first group, and each other group has lengths
in $[v_0, 2 v_0)$. The series solution (resp. the product) of a group is
computed at the largest length of the group.

Grouping the rows pays when part of the rows of $A$ have a short quotient, and
grouping the columns when the column degrees of $B$ are unbalanced.

## Schoolbook division {#schoolbook}

For $\rho = 0$ (or constant, by adding this constant to $\gamma$) and small
degrees, with $c = \gamma$ and $L$ the column leading matrix: level by level
from the top, for $t = \sigma - 1, \ldots, 0$, with $V$ the matrix of the
coefficients of degree $t + c_j$ of the current remainder, compute $Q_t = V
L^{-1}$, the coefficient of degree $t$ of $Q$, and $R = R - x^t Q_t B$ (one
product of constant matrices, by the column linearization of $B$, see
[](nmod_poly_mat_utils#linearization)). The rows of $A$ are sorted by
decreasing quotient length, so that only those whose quotient has degree at
least $t$ take part in level $t$.

This costs about $k m (m + \sum_j c_j) \sigma$ operations and gives $R$ with
$Q$. It is used when $D \sigma \le T$, $D = (\sum_j \cdeg(B)_j) / m$ being the
average column degree of $B$ (all its columns, including those outside the
pivots in the case of normal forms, which are part of the products) and
$\sigma$ the largest quotient length, with

- $T = 4608$ if one row of $A$ has a nonzero quotient and $m \ge 16$, for any
  modulus;
- otherwise $T = 1024$ for a modulus of at most 52 bits, where the schoolbook
  wins up to larger $D \sigma$;
- otherwise $T = 512$, or with IFMA $T = 64$ for more than 8 rows with a
  nonzero quotient: for such moduli, FLINT's `nmod_mat_mul` is vectorized up to
  8 rows with IFMA, and with more rows it is the classical product, about twice
  slower.

This was measured on five machines (2026-12), except the value 64, measured on
one machine (Intel Sapphire Rapids). With unbalanced column degrees,
$\max(\cdeg(B))$ overestimates the cost: with $m = 16$, $k = 1$, column degrees
from 0 to 64 and $\sigma = 80$, the schoolbook is 2.4 to 3.3 times faster than
the series solution, while $\max(\cdeg(B)) \, \sigma = 5120$.

If only $Q$ is wanted, the schoolbook is used when $D \sigma \le 128 / k$, with
$k$ the number of rows of $A$ with a nonzero quotient: the series solution then
has no product to add for the remainder, while the schoolbook still updates it.
Also, the basecase of `nmod_poly_mat_solve_series` is a similar schoolbook,
restricted to the coefficients that matter for $Q$; the one here only avoids
its setup (products of the coefficients of $B$ by $L^{-1}$), whose cost is
shared among the $k$ rows. This was measured on one machine (Intel Sapphire
Rapids, 2026-12).

## Divisor of dimension one {#dimension-one}

For $m = 1$, $B = [b]$ with $d = \deg(b)$,
`nmod_poly_mat_divrem_right_column_reduced` calls `nmod_poly_divrem` on each
entry of $A$, or uses the matrix code: for each row, the quotient by
`nmod_poly_div_series`, then one product for the remainder. With $\ell_q =
\max_i \deg(A_{i,0}) - d + 1$ the largest quotient length, the matrix code is
used if $d \ge 256$ and either

- the quotient is long, $\ell_q > d / 4$; or
- with IFMA, $4 \le \ell_q \le 80$, or $64 \le \ell_q \le 80$ if $A$ has
  several rows and the products take several transforms, except when the
  schoolbook division of `nmod_poly_divrem` accumulates in one word (when twice
  the number of bits of the modulus plus that of $\ell_q$ is at most 64), which
  makes it several times faster.

The second case is where `nmod_poly_divrem` is a schoolbook division, in
$\ell_q d$ operations: up to $\ell_q = 80$. For longer quotients it also
computes a series quotient and a low product, and the matrix code only gains
the transforms of $b$ shared by the rows. The cost of the matrix code depends
little on $\ell_q$ when its product goes by `fft_small` transforms, hence two
values for the smallest $\ell_q$: 4 for one row (its product goes to FLINT's
products by a short operand) or if a single transform is enough, and 64 for
several rows and several transforms. These two were measured on one machine
only (Intel Sapphire Rapids, 2026-12).

## Rectangular row reduced divisors {#row-reduced}

Let $B$ be an $m \times n$ matrix which has full row rank and is row reduced
for a shift $s$. The division `nmod_poly_mat_divrem_right_row_reduced` works on
a set $J$ of $m$ columns such that the $s$-leading matrix $L$ of $B$ restricted
to them is invertible. $J$ is the $s$-pivot index of $B$ if it has pairwise
distinct entries ($B$ is in $s$-weak Popov form; then $L_{*,J}$ is triangular
up to permutation, with a nonzero diagonal), and otherwise the column rank
profile of $L$ (its first independent columns, the pivots of its reduced row
echelon form). On the columns outside $J$, no bound is known on the degree of
the remainder, and it is computed by a full product.

## General divisors {#general}

For a square $B$, `nmod_poly_mat_divrem_right` tests successively if it is
column reduced, if it is row reduced, and if the shifts given by the dual
potentials of the assignment problem on the degrees of $B$ are suitable. The
latter holds if the bound on $\deg(\det(B))$ is reached (generic coefficients
for this degree pattern).

Otherwise, a column reduced form $B V$ of $B$, with $V$ unimodular, is computed
as the transpose of a weak Popov form $U B^T$ of $B^T$ (and $V = U^T$). If $B$
is nonsingular, the quotient at infinity of $A V$ by $B V$ is the polynomial
part of $A B^{-1} = (A V) (B V)^{-1}$.

If $B$ is rectangular or singular, the normal form of $A$ for the shift
$-\cdeg(B)$ is computed. A zero column of $B$ gets the shift $1$, and the
remainder must be zero on it.

## Fixed divisor {#fixed-divisor}

For divisions by the same column reduced matrix $B$ (see
[](nmod_poly_mat_division#precomp)), with a bound $\sigma$ on the quotient
length, two precomputations:

- series: the inverse of $\tilde{B} = x^{-\cdeg(B)} B(1/y)$ modulo $y^\sigma$
  (`_nmod_poly_mat_inv_series`), with the stored transforms of the products by
  this inverse (see `nmod_poly_mat_mulmid_precomp_right_init`) and by $B$ for
  the remainder (see `_nmod_poly_mat_sub_mul_wrap_precomp_init`, wrapped or low
  product, one product at the largest column degree of $B$, without groups of
  columns); a division is then one reversal, one product for the quotient, one
  reversal, and one product for the remainder;
- schoolbook: the inverse of the column leading matrix of $B$ and the column
  linearization of $B$ (see [](#schoolbook));
- none: each division calls `nmod_poly_mat_divrem_right_column_reduced`.

Rule: the first of these cases that applies, with $D = (\sum_j \cdeg(B)_j) / m$
the average column degree,

- none if $m = 1$ and $\sigma < T$, with IFMA only (see below);
- the schoolbook if $D \sigma \le 224$;
- none if $m \le 4$, $\sigma \le 8$ and $\max(\cdeg(B)) \ge 256$;
- the series.

The average column degree is used rather than the largest one, as for one
division: the cost of the schoolbook follows $\sum_j \cdeg(B)_j$, and that of
the series remainder, one product at $\max(\cdeg(B))$, does not. The schoolbook
threshold was measured on five machines (2026-12), the third case on one
machine only (there, with $m = 4$, $\sigma = 8$ and $\deg(B) \ge 256$, the
series was up to 1.5 times slower than no precomputation).

For $m = 1$, no precomputation means the rule of [](#dimension-one), often
`nmod_poly_divrem` on each entry, which is faster than the schoolbook here. The
stored transforms replace it early if a single transform is enough, and
otherwise only for quotients too long for FLINT's products by a short operand.
Hence $T = 12$ for a single transform, unless `nmod_poly_divrem` accumulates in
one word, and $T = 256$ otherwise. These two were measured on one machine only
(Intel Sapphire Rapids, 2026-12); without IFMA, this case is not used.

## Normal forms: direct method {#direct-method}

Let $B$ be an $m \times n$ polynomial matrix, $s$ a shift of length $n$, and
$A$ a $k \times n$ matrix. Let $J$ and $\delta$ be the $s$-pivot index and the
$s$-pivot degree of the $s$-Popov form of the row space of $B$. If $W$ (same
row space) is such that $W_{*,J}$ is column reduced with column degree
$\delta$, then $(Q', R_{*,J})$ is the division of $A_{*,J}$ by $W_{*,J}$
(shifts $0$ and $\delta$), and the other columns of $R$ are those of $A - Q'
W$. This holds for the $s$-Popov form, and for an $s$-weak Popov form whose
transformation to the $s$-Popov form is constant, which is the case for most
weak Popov forms met in practice.

For an $s$-weak Popov form $W$, the direct method applies if the
$(-\delta)$-row degree of $W_{*,J}$ is zero. If it does not apply, a copy of
$W$ is transformed to its $s$-Popov form first
(`_nmod_poly_mat_popov_from_weak_popov`).

If a weak Popov form $W = U B$ is computed first, with $U$ unimodular, the
quotient is $Q = Q' U$, restricted to the rows of $U$ which give the nonzero
rows of $W$.

## Options of the underscore variants {#options}

These options are for tests and profiles; an exception is thrown for larger
values:

- `method`: 0 for the series solution with the rows of $A$ grouped by quotient
  length, 1 for one series solution for all rows, 2 for the schoolbook (if
  `rshift` is constant; otherwise the same as 0, as well as when
  `_nmod_poly_mat_divrem_right` computes a column reduced form of `B`); a
  negative value for the
  default rule;
- `rem`, for the series solution: 0 for a full product $Q B$, 1 for one low
  product at the largest column degree of $B$, 2 for one low product per group
  of columns of close column degrees, 3 for one wrapped or low product per
  group, as chosen by the rule of `_nmod_poly_mat_sub_mul_wrap`; a negative
  value for the default (3).
