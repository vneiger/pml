---
title: Determinants
summary: The determinant of a square polynomial matrix, by expansion by minors, by evaluation and interpolation, by the Mulders-Storjohann iterative triangularization, via characteristic polynomials in degree 1, and via the Labahn-Neiger-Zhou triangularization; choice between them.
order: 50
---

This page describes the algorithms of
[nmod_poly_mat_determinant.h](nmod_poly_mat_determinant#algorithms). The input
matrix (`pmat`) is denoted by $F$; it is square of dimension $n$ and degree
$d$, over a field $\K = \Z/p\Z$. We write $D = \min(|\rdeg(F)|, |\cdeg(F)|)$,
which is an upper bound on $\deg(\det(F))$ when $F$ has no zero row and no zero
column.

## Choice of the algorithm {#choice}

The rule is given in the documentation of `nmod_poly_mat_determinant`. After
the cases which are settled first (small dimension, constant matrix, zero row
or column, [degree 1](#degree-one)), it is based on the following:

- the algorithms below work on rows (the Labahn-Neiger-Zhou algorithm uses
  $\rdeg(F)$ as a shift): the transpose is used if it has a smaller sum of row
  degrees;
- strongly unbalanced degrees (e.g. a few rows of much larger degree): the cost
  of the Mulders-Storjohann algorithm follows $D$, whereas that of the
  Labahn-Neiger-Zhou algorithm follows $n d$; the ratio 3 between $n d$ and $D$
  is the crossover observed between the two for $n \le 256$;
- evaluation / interpolation: small dimension, large degree, balanced degrees;
- Mulders-Storjohann: unbalanced degrees, or small dimension and degree.

The thresholds come from timings on an Intel Xeon with AVX-512 with a 60-bit
prime, before a speed-up of the weak Popov iteration.

## Expansion by minors {#minors}

This is `nmod_poly_mat_det_minors`. In dimension 3, this is the expansion along
the last row, with the $2 \times 2$ minors of the first two rows. In dimension
4, the six $2 \times 2$ minors of the first two rows are computed once, the
four $3 \times 3$ minors of the first three rows are deduced, and then the
determinant is expanded along the last row.

For a general dimension $n$, let $\mu_S$ be the determinant of the submatrix of
$F$ formed by its rows $0, \ldots, k-1$ and its columns in $S$, for all subsets
$S$ of the columns with $|S| = k$. These minors are computed for $k = 1,
\ldots, n$ by expansion along row $k - 1$:

$$ \mu_S = \sum_{j \in S} (-1)^{k - 1 + \operatorname{pos}(j, S)} F_{k-1, j}\,
   \mu_{S \setminus \{j\}}, $$

where $\operatorname{pos}(j, S)$ is the number of elements of $S$ smaller than
$j$. The minors of size $k - 1$ are cleared once those of size $k$ are known.

## Evaluation and interpolation {#geometric}

This is `nmod_poly_mat_det_geometric`. The matrix is evaluated at $D + 1$
points in geometric progression; each entry has length at most $D + 1$, since
its degree is at most the row degree and column degree it belongs to. The
evaluations are done by chunks of points: the $n^2$ evaluations of a chunk
share a stored transform. The single interpolation does not need a stored
transform.

The determinants of the evaluated matrices are computed by an LU factorization
in place for $n > 8$; for $n \le 8$, by `nmod_mat_det`, which uses explicit
formulas or the division-free Berkowitz algorithm, which are faster.

## Mulders-Storjohann triangularization {#mulders-storjohann}

This is `_nmod_poly_mat_upper_triangularize_iter`, used by
`nmod_poly_mat_det_iter`. The matrix is triangularized from its last column to
its first one. For $i = n - 1, \ldots, 1$, the current matrix is

$$ \begin{bmatrix} V & * \\ 0 & T \end{bmatrix}, $$

with $V$ of size $(i+1) \times (i+1)$ and $T$ upper triangular. It is
transformed into

$$ \begin{bmatrix} V' & * & * \\ 0 & \delta & * \\ 0 & 0 & T \end{bmatrix} $$

via the weak Popov form of the first $i$ columns of $V$, with the
transformations applied to the whole rows of $V$, followed by a permutation of
the rows which gives an ordered weak Popov form. The matrix is singular, and
the computation stops, if these $i$ columns have rank less than $i$, or if
$\delta = 0$; in the end, the matrix is singular if the last $V'$, of size $1
\times 1$, is zero. The determinant ($+1$ or $-1$) of the unimodular
transformation is updated along the way, with the parity of the permutations.
The determinant of $F$ is this one times the product of the diagonal entries.

## Matrices of degree 1 {#degree-one}

Write $F = x A + B$. If $A$ is invertible, $\det(F) = \det(A) \chi(x)$ with
$\chi$ the characteristic polynomial of $-A^{-1} B$; otherwise, if $B$ is
invertible, $\det(F) = \det(B)\, x^n \chi(1/x)$ with $\chi$ the characteristic
polynomial of $-B^{-1} A$. If both $A$ and $B$ are singular, the other
algorithms are used. There is deliberately no shortcut for $A = I$: callers who
know that $F$ is a characteristic matrix call a characteristic polynomial
function directly.

## Labahn-Neiger-Zhou algorithm {#lnz}

This is `nmod_poly_mat_det_lnz` [@LNZ17, Algorithm 2]. The triangularization is
described in [](algorithms/forms/triangularization). With $n \ge 2$ and $k =
\lceil n/2 \rceil$, write $F = [F_L \mid F_R]$ with $F_L$ of dimensions $n
\times k$ and $F_R$ of dimensions $n \times (n - k)$; let $K$ be an $s$-minimal
left kernel basis of $F_R$ for $s = \rdeg(F)$, and $G_1 = K F_L$. If $F$ has a
zero row or if $F_R$ does not have full column rank, the determinant is zero.
Let $R$ be a row basis of $F_R$ and $C$ the left factor such that $F_R = C R$.
Then

$$ \det(F) = \kappa \det(G_1) \det(R) $$

for a nonzero constant $\kappa$, see below. The determinant of $G_1$ is
computed first, since $F$ is singular if it is zero; then $R$, $C$ and
$\det(R)$ are computed. In the generic case, where the row bases of $F_R$ are
certified to be unimodular, one takes $R = I$ and $C = F_R$: the constant only
needs $K(0)$ and $F_R(0)$, and there is no second recursive call.

The recursion uses expansion by minors in dimension at most 4. In the hybrid
variant, used by `nmod_poly_mat_determinant` (see `_nmod_poly_mat_det_lnz`),
the recursive calls go to `nmod_poly_mat_determinant`, which may itself call
back this algorithm.

### Constant factor {#lnz-constant}

The constant is [@LNZ17, Lemma 4.4, transposed]

$$ \kappa = \det(C(0)_{\bar J, *}) \,\Big/ \det \begin{bmatrix} K(0) \\ E_{\bar J}
   \end{bmatrix} $$

for $J$ any set of $k$ columns such that $K(0)_{*, J}$ is invertible, $\bar J$
its complement (increasing order), and $E_{\bar J}$ the $(n - k) \times n$
matrix whose rows are the unit vectors indexed by $\bar J$. Indeed

$$ \begin{bmatrix} K \\ W \end{bmatrix} F = \begin{bmatrix} G_1 & 0 \\ * & R \end{bmatrix} $$

with $W$ such that $W C = I$; then $\begin{bmatrix} K \\ W \end{bmatrix}$ is
unimodular and $\det \begin{bmatrix} K \\ W \end{bmatrix} \det [Y \mid C] = 1$
for any $Y$ such that $K Y = I$, so that $\det(F) = \det(G_1) \det(R) \det [Y
\mid C]$, the latter being a constant which can be evaluated at 0, and any
$Y_0$ such that $K(0) Y_0 = I$ gives $\det [Y_0 \mid C(0)]$ equal to the
quotient above. Both $K(0)$ and $C(0)$ have full rank since $K$ and $C$ are
kernel bases.
