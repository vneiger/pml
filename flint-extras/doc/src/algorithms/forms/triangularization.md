---
title: Triangularization of Labahn-Neiger-Zhou
summary: Block triangularization through a kernel basis and a row basis, with a certificate which avoids row basis computations in the generic case, and its use for the diagonal of the Hermite form.
order: 35
---

This page describes the triangularization of [@LNZ17], in a row-wise version
suited to the lower row-wise Hermite form (`ROW_LOWER`), with a deterministic
certificate which avoids row basis computations in the generic case. This
triangularization yields:

- the diagonal entries of the Hermite form [@LNZ17, Algorithm 1], see
  `nmod_poly_mat_hnf_diagonal_lnz` and [](#hermite-diagonal);
- the determinant [@LNZ17, Algorithm 2], see `nmod_poly_mat_det_lnz` and
  [](algorithms/forms/determinant).

## One step of the triangularization {#step}

Let $F$ be a square $n \times n$ matrix, with $n \ge 2$. Write $F = [F_L \mid
F_R]$, with $F_L$ having $k = \lceil n/2 \rceil$ columns, and $F_R$ having $m =
n - k = \lfloor n/2 \rfloor$ columns. Let $s = \rdeg(F)$, let $K$ be an
$s$-minimal left kernel basis of $F_R$, and let $R$ be a row basis of $F_R$.

::: algorithm One step of the triangularization {#alg-step}
1. Compute $s = \rdeg(F)$; if $F$ has a zero row, it is singular.
2. Compute an $s$-minimal left kernel basis $K$ of $F_R$, and its $s$-row
   degree $t = \rdeg_s(K)$ ([](algorithms/bases/kernel)). If $K$ does not have
   $k$ rows, then $F_R$ does not have full column rank and $F$ is singular.
3. Compute the product $G_1 = K F_L$, a $k \times k$ matrix.
4. From $s$, $t$ and the degrees in $F_R$, test whether the row bases of $F_R$
   are certified to be unimodular ([](#certificate)). If not, compute a row
   basis $R$ of $F_R$ ([](#row-basis)), an $m \times m$ matrix.
:::

**Correctness.** For any row basis $R$ of $F_R$,

$$ \begin{bmatrix} K \\ W \end{bmatrix} F
   = \begin{bmatrix} G_1 & 0 \\ * & R \end{bmatrix} $$

for some $W$ such that $\begin{bmatrix} K \\ W \end{bmatrix}$ is unimodular
[@LNZ17, Lemma 3.1, transposed]; hence the lower row-wise Hermite form of $F$
has the Hermite forms of $G_1$ and $R$ as diagonal blocks.

## Unimodularity certificate {#certificate}

The row basis $R$ is computed only when it may be non-unimodular: from the
shifted row degree of $K$ and the degrees in $F_R$, the function
`_nmod_poly_mat_row_basis_certify_unimodular` may certify that $R$ is
unimodular, and then the corresponding diagonal entries of the Hermite form are
all $1$.

At the top level of the recursion, this certificate succeeds for generic
matrices with any given degree pattern, whenever the row basis is unimodular
(which may not be the case if there are zero entries). At deeper levels, the
matrix $K F_L$ is not generic; the certificate was observed to succeed at all
levels for generic matrices with uniform, row-wise or column-wise degrees, in
which case the whole computation consists of a kernel basis computation and a
product at each level of the recursion, and the computed diagonal is $(\det(F),
1, \ldots, 1)$ up to normalization.

The certificate may fail at deeper levels of the recursion while $R$ is
unimodular (observed for generic matrices with some non-uniform degree
patterns, in 1-7% of the steps), which costs a row basis computation and a
recursive call returning $(1, \ldots, 1)$.

## Computing the row basis {#row-basis}

When $R$ must be computed, this is done by the iterative weak Popov form
algorithm ([](algorithms/forms/weak-popov)) if $m \deg(F_R)$ is at most the
threshold of `nmod_poly_mat_row_basis`, and otherwise by the Zhou-Labahn
approach reusing the kernel basis $K$ (see `_nmod_poly_mat_row_basis_zl` and
[](algorithms/bases/row-basis)). For the determinant, which also involves the
left factor of $F_R$, the latter is always used.

## Diagonal of the Hermite form {#hermite-diagonal}

The diagonal of the lower row-wise Hermite form of $F$ is formed by the
diagonal of the Hermite form of $K F_L$ followed by the diagonal of the Hermite
form of $R$, and both are computed recursively.

### Base cases {#base-cases}

For $n = 1$, the diagonal is the entry of $F$, made monic. For $n = 2$ and $F =
\begin{bmatrix} a & b \\ c & d \end{bmatrix}$, it is

$$ \left( \frac{ad-bc}{g},\; g \right) \text{ up to normalization, where }
   g = \gcd(b, d). $$

Besides, for small matrices (by default, dimension $n \le 24$ and $n \deg(F)
\le 480$), the recursion stops: the Mulders-Storjohann triangularization (see
`_nmod_poly_mat_upper_triangularize_iter` and
[](algorithms/forms/hermite#mulders-storjohann)) yields an upper triangular
matrix through unimodular row operations, so that its diagonal is that of the
upper Hermite form up to normalization; applied to the matrix $J F J$ with
reversed rows and columns, where $J$ is the reversal permutation, it gives the
lower Hermite diagonal of $F$ in reverse order.

The default bounds are rough values from timings on an Intel Xeon (AVX-512)
with a 60-bit prime: this base case is 1.6-2.2x faster than the recursion for
$n \le 16$, and 1.1-1.4x for $n = 24$.

### Other orientations {#orientations}

`nmod_poly_mat_hnf_diagonal` transposes the matrix and/or reverses its rows and
columns. The diagonal of the Hermite form of $F$ is:

- for `ROW_UPPER`, the reversed diagonal of the `ROW_LOWER` Hermite form of $J
  F J$;
- for `COL_UPPER`, the diagonal of the `ROW_LOWER` Hermite form of $F^T$;
- for `COL_LOWER`, the diagonal of the `ROW_UPPER` Hermite form of $F^T$, that
  is, the reversed diagonal of the `ROW_LOWER` Hermite form of $J F^T J$.

## Unbalanced degrees {#unbalanced-degrees}

The kernel basis computation and the product $K F_L$ do not fully exploit
unbalanced degrees (see `nmod_poly_mat_kernel_zls_approx` for the former; and
$K$ may have unbalanced degrees); the cost bound of [@LNZ17] for inputs with
unbalanced degrees requires partial linearization techniques, which are not
available yet.
