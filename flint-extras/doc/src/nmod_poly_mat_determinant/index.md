---
title: nmod_poly_mat_determinant.h
header: nmod_poly_mat_determinant.h
extra-headers: nmod_poly_mat_extra
description: Determinant algorithms for square univariate polynomial matrices, for a prime modulus.
category: Linear systems, determinants and division
order: 30
---

Determinant algorithms for square polynomial matrices over `nmod`, for a prime
modulus.

In all functions, `det` is the output determinant and `pmat` is the input
square matrix; `det` cannot alias an entry of `pmat`. An exception is raised if
`pmat` is not square, except by `nmod_poly_mat_det_iter` and
`_nmod_poly_mat_upper_triangularize_iter`, which do not test it.

::: summary algorithms/forms/determinant :::

## Algorithms {#algorithms}

::: function
slong _nmod_poly_mat_upper_triangularize_iter(nmod_poly_struct * diag, nmod_poly_mat_t mat)

Mulders-Storjohann triangularization [@MS03] of the square matrix `mat`, in
place, by
unimodular row operations (iterative triangularization via weak Popov forms of
leading submatrices). If `mat` is nonsingular, this returns the determinant (+1
or -1) of the transformation and swaps into `diag[i]` the `i`-th diagonal entry
of the obtained upper triangular matrix (`diag` must have `mat->r` initialized
entries, which are not entries of `mat`; the entries of `mat` are meaningless
afterwards); otherwise, it returns 0 and `diag` is not modified. A $0 \times 0$
matrix is nonsingular (return value 1).

::: details
See [](algorithms/forms/determinant#mulders-storjohann).
:::
:::

::: function
void nmod_poly_mat_det_iter(nmod_poly_t det, nmod_poly_mat_t mat)

Mulders-Storjohann determinant algorithm: the determinant is the product of the
diagonal entries given by `_nmod_poly_mat_upper_triangularize_iter`, times the
determinant of the transformation. The input matrix is modified (see
`_nmod_poly_mat_upper_triangularize_iter`) and must be square (this is not
tested).
:::

::: function
void nmod_poly_mat_det_minors(nmod_poly_t det, const nmod_poly_mat_t pmat)

Determinant by expansion by minors. This is meant for small dimensions only (an
exception is raised beyond dimension 16).

::: details
For dimension at most 4, this uses explicit formulas which share $2 \times 2$
minors (as in the NTL-based part of PML). For larger dimensions, this expands
along successive rows and stores all the $k \times k$ minors of the first $k$
rows, which costs $n 2^{n-1}$ polynomial multiplications and stores up to
$\binom{n+1}{\lfloor (n+1)/2 \rfloor}$ polynomials. See
[](algorithms/forms/determinant#minors).
:::
:::

::: function
int nmod_poly_mat_det_geometric(nmod_poly_t det, const nmod_poly_mat_t pmat)

Determinant by evaluation at the points $1, r^2, r^4, \ldots$ of a geometric
progression, computation of the determinants of the evaluated constant
matrices, and interpolation. The number of points is $D + 1$, where $D =
\min(|\rdeg(F)|, |\cdeg(F)|)$, with $F$ being `pmat` ($|\rdeg(F)|$ and
$|\cdeg(F)|$ being the sums of the row degrees and of the column degrees), is
an upper bound on $\deg(\det(F))$. This requires a prime modulus $p$ with $p
\ge 10 (D+1)$ (see `NMOD_POLY_CAN_USE_GEOMETRIC`): if this is not satisfied,
the function returns 0 and `det` is left unchanged; otherwise, the function
returns 1. Exception: if `pmat` has a zero row or a zero column, `det` is set
to zero and 1 is returned, whatever the modulus.

::: details
The evaluations are computed by chunks of points, as in
`nmod_poly_mat_linsolve_geometric`: they take at most $\max(n^2 (d + 1),
2^{22})$ words, where $d = \deg(F)$ (by default a chunk holds all $D + 1$
points if $n^2 (D + 1) \le 2^{22}$), plus $D + 1$ words for the determinants at
the points. See [](algorithms/forms/determinant#geometric).
:::
:::

::: function
void nmod_poly_mat_det_lnz(nmod_poly_t det, const nmod_poly_mat_t pmat)

Determinant via the triangularization of Labahn, Neiger, Zhou [@LNZ17,
Algorithm 2], in a row-wise version (see `nmod_poly_mat_hnf_diagonal_lnz`).
This is deterministic and works for any prime modulus.

::: details
Let $F$ be `pmat`. Write $F = [F_L \mid F_R]$ with $F_L$ having $\lceil n/2
\rceil$ columns, $s = \rdeg(F)$, $K$ an $s$-minimal left kernel basis of $F_R$,
and $F_R = C R$ with $R$ a row basis of $F_R$; then

$$ \det(F) = \kappa \det(K F_L) \det(R), $$

where $\kappa$ is a nonzero constant obtained from $K(0)$ and $C(0)$ only
[@LNZ17, Lemma 4.4, transposed], and the two determinants are computed
recursively. As for the Hermite diagonal, the row basis $R$ is not computed
when it is certified to be unimodular (then $R = I$ and $C = F_R$), which is
the generic case; otherwise, $R$ and $C$ are computed by the Zhou-Labahn
approach reusing $K$ (see `_nmod_poly_mat_row_basis_zl`). See
[](algorithms/forms/determinant#lnz).

As for the Hermite diagonal, inputs with unbalanced degrees (e.g. one row of
much higher degree) are slow, since the kernel basis computation then treats
the long rows through many recursive calls.

**Size of the integers** (see [](guide/conventions/integer-sizes)): as for
`nmod_poly_mat_hnf_diagonal_lnz`, the conditions only involve degrees and
dimensions, and hold in practice.
:::
:::

::: function
void _nmod_poly_mat_det_lnz(nmod_poly_t det, const nmod_poly_mat_t pmat, int hybrid)

Same as `nmod_poly_mat_det_lnz` if `hybrid` is zero. Otherwise, the
determinants of the two matrices obtained at the first step of the
triangularization are computed by the general interface
`nmod_poly_mat_determinant` (which may itself use this function).
:::

## General interface {#general-interface}

::: function
void nmod_poly_mat_determinant(nmod_poly_t det, const nmod_poly_mat_t pmat)

General interface for the determinant: chooses among the above algorithms
depending on the dimension, the degree, and the modulus.

::: details
Let $n$ be the dimension and $d$ the degree of $F$, where $F$ is `pmat`. The
choice is as follows:

- expansion by minors for $n \le 5$;
- determinant of a constant matrix if $d = 0$;
- zero if $F$ has a zero row or column;
- for $d = 1$, writing $F = x A + B$: $\det(A)$ times the characteristic
  polynomial of $-A^{-1} B$ if $A$ is invertible, otherwise $\det(B)$ times the
  reversed characteristic polynomial of $-B^{-1} A$ if $B$ is invertible, and
  the algorithms below if both are singular (for a characteristic matrix $x I -
  M$, calling a characteristic polynomial function directly avoids the
  factorization of $A = I$);
- otherwise, the transpose is used if it has smaller sum of row degrees, and
  then, with $D = \min(|\rdeg(F)|, |\cdeg(F)|)$:
  - evaluation / interpolation at a geometric progression for $n \le 24$ and
    large $d$ ($d \ge 100$, or $d \ge 30$ for $n \le 12$, or $d \ge 20$ for $n
    \le 8$) if $n d \le 3 D$ and the modulus allows it;
  - Mulders-Storjohann's iterative algorithm if $n d > 3 D$ (strongly
    unbalanced degrees, e.g. a few rows of much larger degree), or $n \le 16$
    and $n d \le 320$, or $d \le 1$ and $n \le 32$;
  - and otherwise, one step of the Labahn-Neiger-Zhou triangularization with
    the two resulting determinants computed by this same interface.

See [](algorithms/forms/determinant#choice).
:::
:::
