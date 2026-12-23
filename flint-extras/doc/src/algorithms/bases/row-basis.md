---
title: Row bases
summary: The Zhou-Labahn approach to row bases: the left factor as a kernel basis of a kernel basis, a certificate of unimodularity, and the row basis as a truncated power series.
order: 70
---

This page describes how `_nmod_poly_mat_row_basis_zl` computes a row basis $R$
of an $m \times n$ polynomial matrix $A$ of rank $r$, and the left factor $C$
such that $A = C R$ (see [](nmod_poly_mat_row_basis#conventions)). This uses
the column basis algorithm of [@ZL13], in its row-wise / transposed version.
The general interface `nmod_poly_mat_row_basis` chooses between this approach
and the computation of a weak Popov form of $A$.

## The Zhou-Labahn approach {#zhou-labahn}

The input is $A$, a shift $s$ of length $m$ (by default, the row degree of $A$,
with zero rows given degree 0), and an $s$-reduced left kernel basis $K$ of
$A$, whose number of rows is the nullity $k = m - r$. Below, $|v|$ is the sum
of the entries of a tuple $v$.

Only the differences between the entries of the shift matter: below, $s$ stands
for the input shift minus $c$, where $c$ is the minimum of its $i$-th entry
minus $\deg(A_{i,*})$ over the nonzero rows of $A$, so that $s \ge \rdeg(A)$
entrywise on nonzero rows, with equality for at least one row. The kernel basis
$K$ is $s$-reduced for this translated shift too, and its $s$-row degree is the
one for the input shift, minus $c$. This is the smallest translate of the input
shift which bounds the row degree of $A$; this is required in step 3, and
minimizes the order and degree bounds involved.

::: algorithm Row basis of $A$ {#alg-zl}
1. If $k = 0$, $A$ has full row rank: return $R = A$ and $C = I$.
2. If $r = n$ and `check_unimodular` is nonzero, test whether the row span of
   $A$ is certified to be the whole of $\K[x]^{1 \times n}$ (see
   [](#certificate) and `_nmod_poly_mat_row_basis_certify_unimodular`); if so,
   return $R = I$ and $C = A$.
3. Compute $C$, the $(-s)$-minimal right kernel basis of $K$, as the
   approximants of nonpositive $(-s)$-degree in an approximant basis of $K^T$
   at order $\rdeg_s(K) + 1$ with shift $-s$ [@ZL13, Lemma 4.3]; this
   non-uniform order (one order per column) is handled by
   `nmod_poly_mat_approximant_basis`.
4. Let $t = -\cdeg_{-s}(C) \ge 0$, which bounds $\rdeg(R)$ entrywise, and let
   $J$ be a set of $r$ rows such that $C(0)_{J,*}$ is invertible (it exists
   since $C(0)$ has full column rank); then $R = C_{J,*}^{-1} A_{J,*}$,
   computed as a power series truncated at order $\max(t) + 1$.
:::

At step 3, there is no constraint on a column of $K^T$ for which the entry of
$\rdeg_s(K)$ is negative, which may only happen for kernel vectors supported on
zero rows of $A$. The last step differs from [@ZL13], which obtains $R$ from a
kernel basis of $[A \; C]$.

## Certificate of unimodularity {#certificate}

This is about step 2. For any shift $s$ and any $s$-reduced left kernel basis
$K$ of a matrix $A$ of full column rank $n$, Plücker duality between $K$ and
the left factor $C$ gives

$$ \deg(\det(R)) = w + |s| - |\rdeg_s(K)|, $$

where $w$ is the maximum of $\deg(\det(A_{J,*})) - |s_J|$ over all $n$-subsets
of rows $J$. Since $w \le |\cdeg_{-s}(A)|$, the equality $|\rdeg_s(K)| = |s| +
|\cdeg_{-s}(A)|$ certifies that $R$ is unimodular; this always holds when $A$
is $(-s)$-column reduced and $R$ is unimodular. If it does not hold, the
sharper bound on $w$ given by a maximum weight assignment is tried, which makes
the certificate succeed for generic matrices with more rows than columns
whatever their degree pattern.
