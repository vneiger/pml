---
title: nmod_poly_mat_relation_basis.h
header: nmod_poly_mat_relation_basis.h
extra-headers: nmod_poly_mat_extra
description: Bases of modules of relations, via Krylov matrices, and congruence bases (relations modulo polynomials).
category: Approximant, interpolant, kernel and relation bases
order: 40
---

Relation bases of vectors with respect to a matrix, and congruence bases, that
is, bases of relations modulo polynomials.

::: summary algorithms/bases/relations :::

## Relation bases {#definition}

Given an $m \times D$ matrix $V$ with rows $V_0, \ldots, V_{m-1}$ and a
$D \times D$ matrix $M$, the vectors $p$ of $m$ polynomials such that

$$ V_0 p_0(M) + \cdots + V_{m-1} p_{m-1}(M) = 0 $$

form a module of rank $m$, the *module of relations* of $V$ with respect to
$M$. Its bases are the kernel bases of the Krylov matrix of $V$ and $M$ (see
[](nmod_mat_extra#krylov)).

Approximant, M-Padé and interpolant bases are relation bases with respect to
Jordan matrices (nilpotent blocks for approximants, a diagonal matrix for
interpolants): see `nmod_poly_mat_approximant_basis_krylov` and
`nmod_poly_mat_mpade_basis_krylov` in [](nmod_poly_mat_approximant), and
`nmod_poly_mat_interpolant_basis_krylov` in [](nmod_poly_mat_interpolant).
Relations modulo polynomials, $p F_{*,b} = 0 \bmod f_b$ for each column $b$ of
a polynomial matrix $F$, are relation bases with respect to the block diagonal
matrix of the companion matrices of the $f_b$: see
`nmod_poly_mat_krylov_kernel_basis_diag_companion`, and the congruence bases
([](#congruence), `nmod_poly_mat_congruence_basis`).

## Relation bases via Krylov matrices {#krylov}

::: function
int nmod_poly_mat_krylov_kernel_basis(nmod_poly_mat_t P, const nmod_mat_t V, const nmod_mat_t M, const slong * shift, const slong * degrees)

Sets `P` to the basis in `shift`-Popov form (row-wise, with `ROW_LOWER` pivots,
see [](nmod_poly_mat_forms#matrix-forms)), which is unique, of the module of
vectors $p$ of $m$ polynomials such that
$V_0 p_0(M) + \cdots + V_{m-1} p_{m-1}(M) = 0$, where $V$ is $m \times D$ and
$M$ is $D \times D$ (see [](nmod_mat_extra#krylov)). The output `P` must be
initialized with dimensions $m \times m$ (an exception is thrown otherwise).
Returns 1, or 0 if the degree bounds
`degrees` are found not to be valid (`P` is then undefined). The other
arguments and the conditions on them are as in `nmod_mat_krylov_kernel`, which
gives the same basis in compact form.
:::

::: function
int nmod_poly_mat_krylov_kernel_basis_jordan(nmod_poly_mat_t P, const nmod_mat_t V, nn_srcptr eig, const slong * sizes, slong nblocks, const slong * shift, const slong * degrees)

Same as `nmod_poly_mat_krylov_kernel_basis`, for a Jordan matrix $M$ given by
`eig`, `sizes` and `nblocks` (as in `nmod_mat_krylov_kernel_jordan`).
:::

::: function
int nmod_poly_mat_krylov_kernel_basis_mosaic_companion(nmod_poly_mat_t P, const nmod_mat_t V, const nmod_mat_t Mtop, const slong * sizes, slong nchains, const slong * perm, const slong * shift, const slong * degrees)

Same as `nmod_poly_mat_krylov_kernel_basis`, for a mosaic companion matrix $M$
given by `Mtop`, `sizes`, `nchains` and `perm` (as in
`nmod_mat_krylov_kernel_mosaic_companion`).
:::

::: function
int nmod_poly_mat_krylov_kernel_basis_diag_companion(nmod_poly_mat_t P, const nmod_mat_t V, nn_srcptr top, const slong * sizes, slong nblocks, const slong * shift, const slong * degrees)

Same as `nmod_poly_mat_krylov_kernel_basis`, for the block diagonal matrix $M$
of the companion matrices of monic polynomials
$f_0, \ldots, f_{\mathrm{nblocks}-1}$, given by `top`, `sizes` and `nblocks`
(as in `nmod_mat_krylov_kernel_diag_companion`). With $F$ the
$m \times \mathrm{nblocks}$ polynomial matrix whose entry $(i, b)$ has the
coefficients of the block $b$ of row $i$ of $V$ (see
[](nmod_mat_extra#krylov)), `P` is the basis of the module of vectors $p$ such
that $p F_{*,b} = 0 \bmod f_b$ for all $b$.
:::

## Congruence bases {#congruence}

Given an $m \times n$ matrix $F$ and nonzero polynomials
`moduli[0], ..., moduli[n-1]`, denoted here by $f_0, \ldots, f_{n-1}$, the
vectors $p$ of $m$ polynomials which satisfy the congruences
$p F_{*,j} = 0 \bmod f_j$ for all $j$ form a module of rank $m$; its bases are
called *congruence bases* here. These are the relation bases of the rows of $F$
modulo $\diag(f_0, \ldots, f_{n-1})$, that is, with respect to the block
diagonal matrix of the companion matrices of the moduli. With $f_j = x^{d_j}$
they are approximant bases, with $f_j = (x - a_j)^{d_j}$ M-Padé bases. A
constant modulus gives no condition. The entries of $F$ need not be reduced
modulo the moduli.

::: function
void nmod_poly_mat_congruence_basis(nmod_poly_mat_t P, slong * rdeg, const nmod_poly_mat_t F, const nmod_poly_struct * moduli, const slong * shift, poly_mat_form_t form)

Computes a `shift`-ordered weak Popov basis `P` of this module, or the
`shift`-Popov one if `form` is `POPOV`; with `form` among `NONE`, `REDUCED`,
`WEAK_POPOV`, `ORD_WEAK_POPOV`, the basis is `shift`-ordered weak Popov, which
implies these forms. Rows, `ROW_LOWER` pivots.

- `P` (output): basis, initialized with dimensions $m \times m$ (an exception
  is thrown otherwise); it cannot alias `F`.
- `rdeg` (output): the `shift`-row degree of `P` (length $m$), or `NULL`; it
  may alias `shift`.
- `F` (input): input polynomial matrix, $m \times n$.
- `moduli` (input): $n$ nonzero polynomials (an exception is thrown if one is
  zero).
- `shift` (input): input shift (length $m$), or `NULL` for the zero shift.
- `form` (input): required form for the output basis (see `poly_mat_form_t`),
  at most `POPOV` (an exception is thrown otherwise).

The modulus of the coefficients must be prime.

::: details
Algorithm (see [](algorithms/bases/relations#congruence)), with $d_j$ the
degree of $f_j$ and $D$ their sum:

- $m = 1$: gcds; all moduli of the form $c x^d$:
  `nmod_poly_mat_approximant_basis`;
- otherwise a divide and conquer on the columns [@Nei2016, Algorithm 3]: basis
  $P_1$ for the first columns, residual $P_1 F$ modulo the moduli on the other
  columns, basis $P_2$ for this residual and the shift $\rdeg(P_1)$, product
  $P_2 P_1$. The columns are taken by increasing degree of the modulus, except
  for moduli forming a divisibility chain: with a shift of amplitude at least
  the sum of the degrees of the $\min(m, n)$ largest moduli (Hermite type), by
  decreasing degree; and if $n > m$, the $m$ largest moduli first: if the pivot
  degrees of their basis add up to the sum of their degrees, which holds for
  generic $F$, this is the basis for all the columns;
- a node with $n < m$ columns, moduli of total degree $D'$ and $m_z$ nonzero
  rows of $F$, the shift having amplitude $a$ on these rows, is solved by
  `nmod_poly_mat_congruence_basis_krylov` if $D' \le c m_z$, with $c = 32$ if
  $a \ge D'$ (Hermite type), $c = 10$ if $2 D' \le a m_z < m_z D'$ (spread
  shift, such as $(0, 1, \ldots, m-1)$ for large $m$) and the modulus has at
  most 52 bits with AVX-512 IFMA, 32 bits otherwise (the sizes where FLINT's
  `nmod_mat_mul` has its fast kernel), $c = 6$ otherwise (these are the default
  values);
- a node with one column is solved through an approximant basis of
  $\begin{bmatrix} F \\ f \end{bmatrix}$ ($(m+1) \times 1$) at order $d + e$
  for the shift `(shift, min(shift))`, the shift being first replaced by an
  equivalent one for the pivot degree bound $d$; $e$ is the largest pivot
  degree expected for generic $F$, plus one: $e = \lceil d / m \rceil + 1$ for
  the uniform shift. The rows of this basis which are proved to be relations by
  their degrees are kept; for generic $F$ these are all the rows needed,
  otherwise the missing ones are obtained from a kernel basis of the residual
  of the other rows (`nmod_poly_mat_kernel`).

For `POPOV`, the basis is normalized as in `nmod_poly_mat_approximant_basis`.

**Size of the integers** (see [](guide/conventions/integer-sizes)): the shift
is replaced internally by an equivalent one with entries in `[0, (m-1)(D+1)]`;
it is assumed that `max(shift) - min(shift) <= WORD_MAX`, that
`(m + 1)(D + 1) <= WORD_MAX / 8` and, if `rdeg` is not `NULL`, that
`max(shift) + D <= WORD_MAX`.
:::
:::

::: function
void nmod_poly_mat_congruence_basis_krylov(nmod_poly_mat_t P, const nmod_poly_mat_t F, const nmod_poly_struct * moduli, const slong * shift)

Computes the `shift`-Popov basis of the same module by linear algebra: kernel
of the Krylov matrix of the coefficient vectors of $F$ modulo the moduli
($m \times D$) with respect to the block diagonal matrix of the companion
matrices of the moduli (see `nmod_poly_mat_krylov_kernel_basis`). About
$D^2 (D + m)$ operations. Same assumptions on the size of the integers as for
`nmod_poly_mat_congruence_basis`.
:::
