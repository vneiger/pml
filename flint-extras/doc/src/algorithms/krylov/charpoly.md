---
title: Characteristic polynomial by block Krylov reduction
summary: Reduction of $xI - A$ to a smaller polynomial matrix of larger degree through a block Krylov matrix of unit vectors, when this matrix is invertible.
complexity: $n^2 (n-k) + (n-k)^3/3 + (n-k)^2 k + (n-k) k^2$ operations to reduce the $n \times n$ matrix $xI - A$ to a $k \times k$ polynomial matrix of degree $\lceil n/k \rceil$, whose determinant is then computed.
order: 40
---

This page describes the block Krylov reduction of $xI - A$ to a $k \times k$
polynomial matrix, for an $n \times n$ matrix $A$ and $1 \le k < n$, as used by
`_nmod_mat_charpoly_lnz_block_krylov`.

## Reduction {#block-krylov}

Write $n = qk + r$ with $0 \le r < k$, and $\delta_i = q + 1$ for $i < r$,
$\delta_i = q$ for $r \le i < k$ (so that $\sum_i \delta_i = n$ and $\max_i
\delta_i = \lceil n/k \rceil$). The Krylov matrix of the first $k$ unit vectors
$e_i$ with indices $\delta_i$ is the $n \times n$ matrix

$$ K = \begin{bmatrix} E & AE & \cdots & A^{q-1} E & A^q E_r \end{bmatrix}, $$

where $E = \begin{bmatrix} I_k \\ 0 \end{bmatrix}$ is $n \times k$ and $E_r$ is
made of the first $r$ columns of $E$; the column $A^j e_i$ is at position $jk +
i$. If $K$ is invertible, the vectors $A^{\delta_i} e_i$ are uniquely written
in the basis $K$:

$$ Z = K^{-1} \begin{bmatrix} A^{\delta_0} e_0 & \cdots & A^{\delta_{k-1}} e_{k-1} \end{bmatrix}, $$

so that $K^{-1} A K$ is block companion, and $\det(xI - A) = \det(P)$ with

$$ P_{l,i} = x^{\delta_i} [l = i] - \sum_j Z_{jk + l,\, i} \, x^j, $$

where $[l = i]$ is 1 if $l = i$ and 0 otherwise, and the sum is over the $j$
with $jk + l < n$. Indeed, $xI - K^{-1} A K$ is equivalent to $\diag(I_{n-k},
P)$ by unimodular row and column operations, and both determinants are monic
($P$ is column reduced with column degrees $\delta_i$ and leading column matrix
the identity).

## Solving for the coefficients {#solving}

Since $K = \begin{bmatrix} I_k & X \\ 0 & Y \end{bmatrix}$ with $Y$ of
dimension $n - k$, $K$ is invertible if and only if $Y$ is, and then

$$ Z = \begin{bmatrix} G_t - X Y^{-1} G_b \\ Y^{-1} G_b \end{bmatrix}, $$

where $G = \begin{bmatrix} G_t \\ G_b \end{bmatrix}$ gathers the vectors
$A^{\delta_i} e_i$.

The matrices $X$, $Y$ and $G$ are read in

$$ V = \begin{bmatrix} AE & A^2 E & \cdots & A^q E & A^{q+1} E_r \end{bmatrix}, $$

which is $n \times n$ (blocks of width $k$, except the last one of width $r$).
Its first $n - k$ columns are the columns $k$ to $n - 1$ of $K$, and its last
$k$ columns are $G$, with the vectors $A^{\delta_i} e_i$ ordered as $i = r,
\ldots, k-1, 0, \ldots, r-1$.

If $K$ has at least two nontrivial blocks of columns ($n - k > k$), the first
one (rows $k$ to $n-1$ of $AE$) must have full column rank $k$; checking it
before computing the next blocks quickly discards e.g. upper triangular,
diagonal or companion matrices.

## Cost {#cost}

$AE$ is free, the next blocks cost $n^2 (n-k)$ operations in total; then
solving costs $(n-k)^3/3 + (n-k)^2 k + (n-k) k^2$ operations.

## No reduction {#no-reduction}

When $k = n$, the determinant of $xI - A$ is computed by the Labahn-Neiger-Zhou
triangularization (`_nmod_poly_mat_det_lnz`), and not through
`nmod_poly_mat_determinant`, whose degree-1 case would compute the
characteristic polynomial of $A$ by `nmod_mat_charpoly`.
