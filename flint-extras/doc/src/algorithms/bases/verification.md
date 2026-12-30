---
title: Verification of bases
summary: How approximant, interpolant and kernel bases are verified: dimensions, form, membership and generation.
order: 80
---

This page describes what `nmod_poly_mat_is_approximant_basis`,
`nmod_poly_mat_is_interpolant_basis` and `nmod_poly_mat_is_kernel` check. For
each of them, there are three questions about a given matrix $P$, for a shift
$s$:

- *form*: is $P$ in the required $s$-reduced or $s$-normal form?
- *membership*: are the rows of $P$ in the module (approximants, interpolants,
  or vectors in the kernel)?
- *generation*: do the rows of $P$ generate the whole module, not just a valid
  submodule?

The functions return 1 if the answer to these three questions is yes, and 0
otherwise.

## Dimensions and orientation {#dimensions}

The dimensions of $P$ are checked first, and the functions return 0 if they are
not the right ones.

For approximant and interpolant bases, only the row-wise orientations
`ROW_LOWER` and `ROW_UPPER` are supported, for left approximants and
interpolants, and an exception is thrown for the others. For kernel bases, the
four orientations are supported.

## Approximant bases {#approximants}

Let $F$ be an $m \times n$ polynomial matrix and $d$ an order, the same for all
columns. `nmod_poly_mat_is_approximant_basis` checks the following properties.

1. $P$ is an $m \times m$ matrix.
2. Form: $P$ is in $s$-ordered weak Popov form.
3. Membership: the product $P F$ is computed, and its truncation modulo $x^d$
   is zero.
4. Generation, which follows ideas from [@GN2018, Algorithm 1]:
   - test 1: $\det(P)$ is $\lambda x^\Delta$ for some nonzero constant
     $\lambda$, where $\Delta$ is the sum of the diagonal degrees of $P$ (since
     $P$ is in ordered weak Popov form, $\Delta$ is the degree of $\det(P)$);
   - test 2: the constant matrix $[P(0) \mid C]$ has full rank, where
     $C = (x^{-d} P F) \bmod x$ is the coefficient of degree $d$ of $P F$.

## Interpolant bases {#interpolants}

Let $E_0, \ldots, E_{d-1}$ be $m \times n$ matrices and
$\alpha_0, \ldots, \alpha_{d-1}$ be points, which may be repeated.
`nmod_poly_mat_is_interpolant_basis` checks the following properties.

1. $P$ is an $m \times m$ matrix.
2. Form: $P$ is in $s$-ordered weak Popov form (hence nonsingular, and
   $s$-minimal if it is a basis).
3. Membership: the products $P(\alpha_k) E_k$ are zero, for $0 \le k < d$.
4. Generation: the sum of the diagonal degrees of $P$ is the degree of
   $\det(P)$ (since $P$ is in ordered weak Popov form, computing the
   determinant is only a safety net), and it is equal to

   $$ \sum_{v} \rank(S_v), $$

   where the sum is over the distinct points $v$, and $S_v$ is the horizontal
   concatenation of the matrices $E_k$ such that $\alpha_k = v$.

This is exact: there is no random choice.

::: proof
Let $\K$ be the field of the coefficients. The interpolants are the elements of
the $\K[x]$-module

$$ \mathcal{I} = \{ p \in \K[x]^{1 \times m} \mid
      p(\alpha_k) E_k = 0 \text{ for } 0 \le k < d \}. $$

This is the kernel of the $\K$-linear map

$$ f : \K[x]^{1 \times m} \to \prod_v \K^{1 \times c_v}, \quad
   p \mapsto (p(v) S_v)_v, $$

where $c_v$ is the number of columns of $S_v$.

(1) One has $\dim_{\K}(\K[x]^{1 \times m} / \mathcal{I}) = \sum_v \rank(S_v)$.
This dimension is that of the image of $f$. The points $v$ are distinct, hence
by Lagrange interpolation $(p(v))_v$ takes all the values in
$\prod_v \K^{1 \times m}$. So the image of $f$ is the product of the row spaces
of the matrices $S_v$.

(2) The module $\mathcal{I}$ has a basis of $m$ elements. If $B$ is the
$m \times m$ matrix whose rows are these elements, then
$\deg(\det(B)) = \dim_{\K}(\K[x]^{1 \times m} / \mathcal{I})$. Indeed, the
multiples of $\prod_v (x - v)$ are in $\mathcal{I}$, so $\mathcal{I}$ is a
submodule of rank $m$ of $\K[x]^{1 \times m}$, and the second claim follows
from the Smith form of $B$.

(3) Let $P$ be an $m \times m$ nonsingular matrix whose rows are in
$\mathcal{I}$. Then $P = U B$ for some matrix $U$ over $\K[x]$, and
$\deg(\det(P)) = \deg(\det(U)) + \deg(\det(B))$. The rows of $P$ form a basis
of $\mathcal{I}$ if and only if $U$ is unimodular, that is,
$\deg(\det(U)) = 0$. By (1) and (2), this is equivalent to

$$ \deg(\det(P)) = \sum_v \rank(S_v). $$
:::

## Kernel bases {#kernels}

Let $F$ be an $m \times n$ polynomial matrix. For the left kernel (`ROW_LOWER`,
`ROW_UPPER`), `nmod_poly_mat_is_kernel` checks the following properties.

1. $P$ has $m$ columns, and its number of rows is the nullity $m - \rank(F)$,
   where the rank of $F$ is computed by `nmod_poly_mat_rank`.
2. Form: $P$ is in the form given by the parameter `form`, for the shift $s$
   and the requested orientation.
3. Membership: $P F = 0$ (computed only if the previous checks succeed).
4. Generation (checked only if the previous checks succeed): the weak Popov
   form of the transpose of $P$ has as many nonzero rows as $P$ has rows, all
   of degree 0.

For the right kernel (`COL_LOWER`, `COL_UPPER`), the same is done with $P$
having $n$ rows and $n - \rank(F)$ columns, with the product $F P$, and with
the weak Popov form of $P$ itself, which must have as many nonzero rows as $P$
has columns, all of degree 0.

**Generation.** When the rows of $P$ are in the left kernel of $F$ and their
number is the rank $k$ of this kernel, they form a basis of it if and only if
$P$ is left prime, that is, if and only if its columns generate the whole space
$\K[x]^{k \times 1}$; similarly for right kernels, with rows and columns
exchanged. The rows of a matrix with $k$ columns generate $\K[x]^{1 \times k}$
if and only if any basis of their row space is unimodular. A weak Popov form is
reduced, and a reduced unimodular matrix is constant: so this is the case if
and only if the weak Popov form of this matrix has $k$ nonzero rows, all of
degree 0. The iterative algorithm (`nmod_poly_mat_weak_popov_iter`) is used,
which does not rely on kernel bases.
