---
title: Verification of bases
summary: How approximant, interpolant and kernel bases are verified: form, membership and generation, and what is not checked.
order: 80
---

This page describes what `nmod_poly_mat_is_approximant_basis`,
`nmod_poly_mat_is_interpolant_basis` and `nmod_poly_mat_is_kernel` check, and
what they do not check. For each of them, there are three questions about a
given matrix $P$, for a shift $s$:

- *form*: is $P$ in the required $s$-reduced or $s$-normal form?
- *membership*: are the rows of $P$ in the module (approximants, interpolants,
  or vectors in the kernel)?
- *generation*: do the rows of $P$ generate the whole module, not just a valid
  submodule?

When a check fails, a message is printed on the standard output, and the
function returns 0.

## Dimensions {#dimensions}

::: warning
For approximant and interpolant bases, the dimensions of $P$ are checked first,
but the next checks are done even if these dimensions are wrong, which
currently leads to invalid memory accesses: for approximants when the number of
rows or of columns of $P$ is not the number of rows of the input matrix, for
interpolants when $P$ is not square. For interpolants, the number of rows of $P$ is not
compared with the one of the matrices $E_k$. These functions must be called
with $P$ of the right dimensions.
:::

## Approximant bases {#approximants}

Let $F$ be an $m \times n$ polynomial matrix and $d$ an order, the same for all
columns. `nmod_poly_mat_is_approximant_basis` checks the following properties.

1. $P$ is square, with as many rows as $F$ (see [](#dimensions)).
2. Form: $P$ is in $s$-ordered weak Popov form.
3. Membership: the product $P F$ is computed, and its truncation modulo $x^d$
   is zero.
4. Generation, which follows ideas from [@GN2018, Algorithm 1]:
   - test 1: $\deg(\det(P))$ is the sum of the diagonal degrees of $P$;
   - test 2: the constant matrix $[P(0) \mid C]$ has full rank, where
     $C = (x^{-d} P F) \bmod x$ is the coefficient of degree $d$ of $P F$.

::: warning
Test 1 does not check that $\det(P)$ is of the form $\lambda x^\Delta$, where
$\Delta$ is the sum of the diagonal degrees, as required for generation: only
the degree of $\det(P)$ is considered. Thus the function also accepts some
matrices whose rows are approximants but do not generate the module.
:::

This function is currently specialized to `ROW_LOWER` (or at least to the
row-wise orientations).

## Interpolant bases {#interpolants}

Let $E_0, \ldots, E_{d-1}$ be $m \times n$ matrices and
$\alpha_0, \ldots, \alpha_{d-1}$ be points.
`nmod_poly_mat_is_interpolant_basis` mirrors closely the structure of the
verification of approximant bases (the same checks: shape, shifted form,
membership, generation), swapping the two pieces that are genuinely
order-truncation-specific for their points-based counterparts. It checks the
following properties.

1. $P$ is square (see [](#dimensions)).
2. Form: $P$ is in $s$-ordered weak Popov form.
3. Membership: for approximants, the product $P F$ is truncated modulo $x^d$
   and one checks that it is zero. Here, $P$ is evaluated at each of the $d$
   points and multiplied by the corresponding matrix $E_k$ (not a truncation, a
   genuine pointwise product), and each of the $d$ products $P(\alpha_k) E_k$
   must be zero.
4. Generation:
   - test 1: $\deg(\det(P))$ is the sum of the diagonal degrees of $P$. This is
     valid since an ordered weak Popov basis has the pivot of its row $i$
     exactly on the diagonal. It is not a distinct minimality criterion on its
     own, but a cheap cross-check between two different code paths;
   - test 2: this sum is the degree of the determinant of any basis of the
     module, given by the formulas below.

This is currently specialized to `ROW_LOWER` (or at least to the row-wise
orientations), as for approximant bases.

### Pairwise distinct points {#distinct}

For approximants, test 2 is a full-rank test on $[P(0) \mid C]$. For
interpolants, its role is instead filled directly, by an exact formula, with no
genericity caveat. Let $\mathcal{I}$ be the interpolant module and
$M = \prod_k (x - \alpha_k)$. Since the points are pairwise distinct,
$\K[x]/(M)$ splits via the Chinese remainder theorem into

$$ \bigoplus_k \K[x]/(x - \alpha_k) = \bigoplus_k \K $$

(one field per point). The module $\mathcal{I}$ contains $M \K[x]^{1 \times m}$
unconditionally ($M$ vanishes at every point, so $M u_i$ is always an
interpolant, for the $i$-th unit vector $u_i$), and under this splitting,
$\mathcal{I} / (M \K[x]^{1 \times m})$ corresponds exactly to the direct sum
over $k$ of the left kernels of the $E_k$, of $\K$-dimension
$\sum_k (m - \rank(E_k))$. Combined with the standard facts

$$ \dim_{\K}(\K[x]^{1 \times m} / \mathcal{I})
      = \deg(\det(\text{any basis of } \mathcal{I}))
   \quad \text{and} \quad
   \dim_{\K}(\K[x]^{1 \times m} / (M \K[x]^{1 \times m})) = m d, $$

a short exact sequence gives

$$ \deg(\det(\text{any basis of } \mathcal{I})) = \sum_k \rank(E_k). $$

So $\deg(\det(P)) = \sum_k \rank(E_k)$ is an exact formula, in the role of test
2 for approximants.

### Repeated points {#repeated}

Among the checks above, only the generation depends on the points being
distinct: the shape and the form are properties of $P$ alone, and the
membership is evaluated and checked for each $k$, independently of whether some
$k$'s share a point value.

The formula above is derived from the splitting of $\K[x]/(M)$, valid only when
the $\alpha_k$ are pairwise distinct (coprime linear factors). A repeated point
$v$ makes $x - v$ appear more than once in the product; repeated linear factors
are not coprime, so that the direct-sum decomposition does not hold, and
summing $\rank(E_k)$ over every $k$ independently overcounts whenever two
$E_k$'s sharing a point $v$ have overlapping column spaces.

The generalized formula is obtained by grouping the $k$'s by their common point
value $v$: for each distinct $v$, concatenate horizontally the $E_k$'s sharing
that $v$ into one $m \times (n \mu_v)$ matrix, where $\mu_v$ is the number of
these $E_k$'s, and take the rank of this matrix, not the sum of the individual
$\rank(E_k)$'s, which can overcount when those $E_k$'s are not independent.
Then

$$ \deg(\det(P)) = \sum_{v}
   \rank([E_k \text{ for all } k \text{ such that } \alpha_k = v]), $$

where the sum is over the distinct point values $v$. This collapses to the
ordinary $\sum_k \rank(E_k)$ exactly when every point is distinct, so it is a
strict generalization of the previous one. The function uses the first formula
when the points are pairwise distinct, and this one otherwise: the two are
mathematically equivalent on distinct points, this is only a matter of
performance.

## Kernel bases {#kernels}

Let $F$ be an $m \times n$ polynomial matrix. For the left kernel (`ROW_LOWER`,
`ROW_UPPER`), `nmod_poly_mat_is_kernel` checks the following properties.

1. $P$ has $m$ columns, and its number of rows is the nullity $m - \rank(F)$,
   where the rank of $F$ is computed by `nmod_poly_mat_rank`.
2. Form: $P$ is in the form given by the parameter `form`, for the shift $s$
   and the requested orientation.
3. Membership: $P F = 0$ (computed only if the previous checks succeed).

For the right kernel (`COL_LOWER`, `COL_UPPER`), the same is done with $P$
having $n$ rows and $n - \rank(F)$ columns, and with the product $F P$.

::: warning
Currently, the generation is not checked: the function also accepts matrices
whose rows (or columns) are in the kernel but do not generate it.
:::
