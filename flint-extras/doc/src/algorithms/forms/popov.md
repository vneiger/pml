---
title: From weak Popov form to Popov form
summary: Normalization of a shifted weak Popov form: one product by the inverse of a constant matrix when the transformation is constant, and simple transformations otherwise.
order: 20
---

This page describes how `nmod_poly_mat_popov_from_weak_popov` and
`_nmod_poly_mat_popov_from_weak_popov` transform a matrix in shifted weak Popov
form into the shifted Popov form of its row space (see
[](nmod_poly_mat_forms#matrix-forms) for the definitions). The context is
row-wise. The column-wise orientations are reduced to it by transposition:
`COL_UPPER` corresponds to `ROW_LOWER`, and `COL_LOWER` to `ROW_UPPER`.

Let $A$ (`mat` in the code) be a $k \times m$ matrix in $s$-weak Popov form,
with no zero row, with $s$-pivot index $\pi$ and $s$-pivot degree $\delta$,
where $s$ is the shift. Let $Q$ be the $s$-Popov form of its row space: $Q$ has
the same pivot profile and $A = UQ$ for a unimodular $U$.

## Degree of the transformation {#degree}

On the pivot columns, $A_{*,\pi} = U Q_{*,\pi}$, where $Q_{*,\pi}$ has
$(-\delta)$-row degree $0$ and $(-\delta)$-leading matrix the identity, so that
by the predictable degree property

$$ \rdeg_{-\delta}(A_{*,\pi}) = \rdeg(U). $$

The *excess* of row $i$ of $A$ is the degree of row $i$ of $U$, given by this
formula; the returned value is the maximum of the excesses, that is, $\deg(U)$.

## Constant transformation {#constant}

If $A_{*,\pi}$ has $(-\delta)$-row degree $0$, $U$ is constant, equal to the
$(-\delta)$-leading matrix of $A_{*,\pi}$, and the result $Q = U^{-1} A$ is one
product by its inverse (see `nmod_poly_mat_mul_left_nmod_mat`).

## Simple transformations {#simple-transformations}

Otherwise, the rows are reduced by simple transformations [@MS03], in the order
of increasing $s$-row degree, ties by pivot index increasing (`ROW_LOWER`) or
decreasing (`ROW_UPPER`): row $i$ must only be reduced against the rows before
it, since its entries in the pivot columns of the rows after it already have
degree less than their pivot degree.

Row $i$ is reduced level by level, from its excess $e$ down to $0$: at level
$\ell$, cancelling the coefficient of degree $\delta_j + \ell$ of $A_{i,\pi_j}$
with $x^\ell$ times row $j$ (already reduced, with a monic pivot) only adds
terms of lower excess. Then the row is multiplied by a constant which makes its
pivot monic.

This takes $O(k(e+1))$ row operations for each row, with $k$ the number of rows
and $e$ the degree of the row of $U$: fast when $U$ has small degree, quadratic
in the degree in general.

In the unshifted case, see e.g. [@SS11, Section 2] for the structure of $U$,
and [@MS03, Section 7] for the iterative normalization.

## Estimate of the cost {#cost}

`_nmod_poly_mat_popov_from_weak_popov` can be asked not to perform the simple
transformations if they are too costly. The number of coefficient operations is
estimated as the sum over the rows, in the above order, of the excess plus one,
times the sum of the lengths of the entries of the rows before it.
