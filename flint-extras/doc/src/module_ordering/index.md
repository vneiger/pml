---
title: module_ordering.h
header: module_ordering.h
description: Module orderings on $\K[X_0, \ldots, X_{r-1}]^m$.
category: Multivariate polynomials
order: 20
---

The monomials of the free module $\K[X]^m$, $X = (X_0, \ldots, X_{r-1})$, are
the $X^e \varepsilon_i$, with $e$ in $\N^r$ and $\varepsilon_i$ the $i$-th unit
vector, $0 \le i < m$. A module ordering on them is built from a monomial order
$<$ on $\K[X]$, given by FLINT's `ordering_t` (`ORD_LEX`, `ORD_DEGLEX`,
`ORD_DEGREVLEX`; $X_0$ is the most significant variable), and one of the two
kinds below.

The base orders have FLINT's meaning. For exponents $a$ and $b$: `ORD_LEX`
compares $a_0$ and $b_0$, then $a_1$ and $b_1$, and so on; `ORD_DEGLEX`
compares the total degrees, then is as `ORD_LEX`; `ORD_DEGREVLEX` compares the
total degrees, then $X^a > X^b$ iff the last nonzero entry of $a - b$ is
negative.

- *Term over position* (`MOD_ORD_TOP`), with shifts $s_0, \ldots, s_{m-1}$ in
  $\N^r$ (all zero if none are given): $X^a \varepsilon_i < X^b \varepsilon_j$
  iff $X^{a + s_i} < X^{b + s_j}$, or these are equal and $i < j$.

- *Position over term* (`MOD_ORD_POT`), without shifts: $X^a \varepsilon_i <
  X^b \varepsilon_j$ iff $i < j$, or $i = j$ and $X^a < X^b$.

In the first case, if $s_i$ is the exponent of the leading monomial
$\operatorname{LM}(g_i)$ of $g_i$, for nonzero $g_0, \ldots, g_{m-1}$ in
$\K[X]$, this is the *Schreyer order* induced by the $g_i$: $X^a
\varepsilon_i < X^b \varepsilon_j$ iff $X^a \operatorname{LM}(g_i) < X^b
\operatorname{LM}(g_j)$, or these are equal and $i < j$.

On ties the larger position is the larger monomial, as for the `ROW_LOWER`
pivots of univariate polynomial matrices (see [](nmod_poly_mat_forms#pivots)).
For $r = 1$, TOP with shift $s$ is the order behind $s$-Popov forms, and POT
the one behind the lower triangular Hermite form.

These orders are used by the multivariate functions of
[](nmod_mat_extra#multi-krylov) and [](nmod_mpoly_extra).

## Type {#type}

::: type
module_ordering_t

Kind of module ordering (see [](module_ordering) for the definitions):

- `MOD_ORD_TOP`: term over position, possibly with shifts (Schreyer order);
- `MOD_ORD_POT`: position over term.
:::
