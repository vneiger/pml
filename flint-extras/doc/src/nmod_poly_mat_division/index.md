---
title: nmod_poly_mat_division.h
header: nmod_poly_mat_division.h
extra-headers: nmod_poly_mat_extra
description: Division with remainder of univariate polynomial matrices, and normal forms modulo the row space (or the column space) of a polynomial matrix.
category: Linear systems, determinants and division
order: 40
---

Division with remainder of univariate polynomial matrices, and normal forms
modulo the row space (or the column space) of a polynomial matrix.

::: summary algorithms/systems/division :::

## Conventions {#conventions}

Orientation: as elsewhere in PML, the functions are row-wise, with the quotient
on the left: $A = Q B + R$, where $R$ is reduced with respect to the columns of
$B$. This is `right_quo_rem` and `reduce` (row-wise) in SageMath. The left
division $A = B Q + R$ (`left_quo_rem` in SageMath) and the column-wise normal
forms are obtained by transposition.

Conventions for all functions of this module:

- the outputs `Q` and `R` must be initialized with the dimensions given in the
  documentation of each function (they are not resized), and with the same
  modulus as the inputs;
- either of `Q` and `R` may be `NULL`, in which case it is not returned (and
  the remainder is not computed if it is not needed);
- `Q` and `R` may alias `A` (when the dimensions allow it), but not `B`, and
  they must not alias each other;
- when a function fails (returns 0), `Q` and `R` are not modified
  (`nmod_poly_mat_reduce` returns the rank of `B` and does not fail).

The modulus is assumed to be prime.

## Division with remainder {#division}

Let $A$ be a $k \times n$ polynomial matrix and $B$ an $m \times n$ polynomial
matrix. A (right) *division with remainder* of $A$ by $B$ is a pair $(Q, R)$ of
polynomial matrices, of sizes $k \times m$ and $k \times n$, such that $A = Q
B + R$, $\deg(R_{i,j}) < \cdeg(B)_j$ for all $i$ and all $j$ such that
$B_{*,j}$ is nonzero, and $R_{*,j}$ is zero if $B_{*,j}$ is zero, where
$\cdeg(B)$ is the column degree of $B$.

**Quotient at infinity.** If $B$ is square and nonsingular, there is a unique
pair $(Q, R)$ such that $A = Q B + R$ and $R B^{-1}$ is *strictly proper* (each
entry is a rational fraction whose numerator has degree less than its
denominator): $Q$ is the polynomial part of $A B^{-1}$. It is a division with
remainder: writing $R = F B$ with $F = R B^{-1}$ strictly proper, each $R_{i,j}
= \sum_l F_{i,l} B_{l,j}$ has degree less than $\cdeg(B)_j$. If $B$ is column
reduced, it is the only division with remainder (predictable degree property);
otherwise, there may be others.

**Other cases.** If $B$ is rectangular, or square and singular, a division with
remainder may not exist. With the shift $s = -\cdeg(B)$, it exists if and only
if the normal form $R$ of $A$ modulo the row space of $B$ for $s$ (see
[](#normal-forms)) satisfies $\deg(R_{*,j}) < \cdeg(B)_j$ for all $j$ (the
normal form does not increase the $s$-row degree, and this degree condition is
$\rdeg_s(R) < 0$). This is SageMath's approach.

The computation of $Q$ and $R$ and the choices between methods are described in
[](algorithms/systems/division), as well as the options `method` and `rem` of
the underscore variants ([](algorithms/systems/division#options)).

::: function
int nmod_poly_mat_divrem_right_shifts(nmod_poly_mat_t Q, nmod_poly_mat_t R, const nmod_poly_mat_t A, const nmod_poly_mat_t B, const slong * rshift, const slong * cshift)

Division with given shifts (see
[](algorithms/systems/division#expansion-at-infinity)): `B` is $m \times m$,
`rshift` and `cshift` have length $m$ (`NULL` meaning zero), with `deg(B[i,j])
<= rshift[i] + cshift[j]` and an invertible matrix of the coefficients of
degree `rshift[i] + cshift[j]`, that is, `B` is `(-cshift)`-row reduced with
`(-cshift)`-row degree `rshift`. For `A` of size $k \times m$, computes `Q` and
`R` (both $k \times m$) with `A = Q B + R` and `R B^{-1}` strictly proper; then
`deg(R[:,j]) < cdeg(B)[j]`. Returns 1, or 0 if the condition on `B` does not
hold.

::: details
**Size of the integers** (see [](guide/conventions/integer-sizes)):
`|rshift[i]|`, `|cshift[j]|`, `deg(A)` and `deg(B)` are assumed to be at most
`WORD_MAX / 8`, so that the shifted degrees, the reversal bounds and the
precision of the series solution (at most `WORD_MAX / 2`) do not overflow.
:::
:::

::: function
int _nmod_poly_mat_divrem_right_shifts(nmod_poly_mat_t Q, nmod_poly_mat_t R, const nmod_poly_mat_t A, const nmod_poly_mat_t B, const slong * rshift, const slong * cshift, int method, int rem)

Same as `nmod_poly_mat_divrem_right_shifts`, with the options `method` and
`rem` (see [](algorithms/systems/division#options)).
:::

::: function
int nmod_poly_mat_divrem_right_column_reduced(nmod_poly_mat_t Q, nmod_poly_mat_t R, const nmod_poly_mat_t A, const nmod_poly_mat_t B)

Division by a column reduced matrix: `B` is $m \times m$ column reduced, `A` is
$k \times m$; computes the unique `Q` and `R` (both $k \times m$) such that `A
= Q B + R` and `cdeg(R) < cdeg(B)` entrywise. Returns 1, or 0 if `B` is not
column reduced (zero column, or singular column leading matrix).

::: details
This is `nmod_poly_mat_divrem_right_shifts` with `rshift = 0` and `cshift =
cdeg(B)` (schoolbook for small degrees, see
[](algorithms/systems/division#schoolbook)).

For $m = 1$, with `lq = deg(A) - deg(B) + 1` (`deg(A)` the largest degree of an
entry of `A`), the entries of `A` are divided by `nmod_poly_divrem` if `deg(B)
< 256` or `lq <= deg(B) / 4`, and the matrix code is used otherwise (default
thresholds). When FLINT multiplies matrices with AVX-512 IFMA, the matrix code
is also used when `deg(B) >= 256`, `lq <= 80`, and `lq >= 4` (`lq >= 64` if `A`
has several rows and the products take several transforms), unless
`nmod_poly_divrem` accumulates in one word. See
[](algorithms/systems/division#dimension-one).

**Size of the integers**: as in `nmod_poly_mat_divrem_right_shifts`.
:::
:::

::: function
int _nmod_poly_mat_divrem_right_column_reduced(nmod_poly_mat_t Q, nmod_poly_mat_t R, const nmod_poly_mat_t A, const nmod_poly_mat_t B, int method, int rem)

Same as `nmod_poly_mat_divrem_right_column_reduced`, with the options `method`
and `rem` (see [](algorithms/systems/division#options)); for $m = 1$, the
entrywise division is only used with the default `method`.
:::

::: function
int nmod_poly_mat_divrem_right_row_reduced(nmod_poly_mat_t Q, nmod_poly_mat_t R, const nmod_poly_mat_t A, const nmod_poly_mat_t B, const slong * shift)

Division by a row reduced matrix: `B` is $m \times n$ of full row rank and row
reduced for `shift` (length $n$, `NULL` meaning zero; weak Popov form is not
required), `A` is $k \times n$. With `J` the set of $m$ columns defined below,
computes `Q` ($k \times m$) and `R` ($k \times n$) such that `A = Q B + R`,
`R[:,J] B[:,J]^{-1}` is strictly proper, and the other columns of `R` are those
of `A - Q B`. `J` is the `shift`-pivot index of `B` (`ROW_LOWER`) if it has
pairwise distinct entries (`B` in `shift`-weak Popov form), and otherwise the
first $m$ independent columns of the `shift`-leading matrix of `B`. For square
`B`, `J` is all columns and `(Q, R)` is that of `nmod_poly_mat_divrem_right`.
Returns 1, or 0 if `B` is not `shift`-row reduced of full row rank.

::: details
Algorithm: `nmod_poly_mat_divrem_right_shifts` on the columns `J` with `rshift
= rdeg_shift(B)` and `cshift = -shift[J]`.

**Size of the integers**: as in `nmod_poly_mat_divrem_right_shifts` for these
shifts.
:::
:::

::: function
int _nmod_poly_mat_divrem_right_row_reduced(nmod_poly_mat_t Q, nmod_poly_mat_t R, slong * pivind, const nmod_poly_mat_t A, const nmod_poly_mat_t B, const slong * shift, int method, int rem)

Same as `nmod_poly_mat_divrem_right_row_reduced`, with the options `method` and
`rem` (see [](algorithms/systems/division#options)), and `J` written in
`pivind` ($m$ entries) if it is not `NULL` and the function succeeds.
:::

::: function
int nmod_poly_mat_divrem_right(nmod_poly_mat_t Q, nmod_poly_mat_t R, const nmod_poly_mat_t A, const nmod_poly_mat_t B)

Right division with remainder (see [](#division)): for `A` of size $k \times n$
and `B` of size $m \times n$, computes `Q` ($k \times m$) and `R` ($k \times
n$) such that `A = Q B + R` and `deg(R[:,j]) < cdeg(B)[j]` for all `j`
(`R[:,j]` zero if `B[:,j]` is zero), if such a pair exists. Returns 1 if it
exists, 0 otherwise. This is SageMath's `right_quo_rem`.

::: details
- `B` square nonsingular: `Q` is the polynomial part of `A B^{-1}`, by
  `nmod_poly_mat_divrem_right_column_reduced` if `B` is column reduced,
  `nmod_poly_mat_divrem_right_row_reduced` if it is row reduced,
  `nmod_poly_mat_divrem_right_shifts` with the dual potentials of the
  assignment problem on its degrees if they give an invertible leading matrix
  (generic coefficients), and otherwise as the quotient of `A V` by a column
  reduced form `B V` (`V` unimodular, from a weak Popov form of `B^T`, see
  `nmod_poly_mat_weak_popov_iter`).
- otherwise: the normal form of `A` for the shift `-cdeg(B)`, see
  `nmod_poly_mat_reduce`. If `B` does not have full row rank, the quotient is
  not unique; the one returned comes from the transformation to a weak Popov
  form of `B`, and may have a large degree.

Differences with SageMath: if `B` is not square and column reduced, SageMath
first takes the polynomial part of a rational solution of `X B = A`, if there
is one, which may differ from the result here if `B` is rectangular or
singular; if there is no such solution, SageMath computes a normal form as
here, but rejects every `B` with a zero column (its test uses the degree `-1`
for zero polynomials).

**Size of the integers**: the conditions of the functions called, for shifts
bounded by `deg(B) + 1` (or `4 m (deg(B) + 1)` for the potentials); they only
involve degrees and dimensions.
:::
:::

::: macro
NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCED
NMOD_POLY_MAT_DIVREM_PATH_ROW_REDUCED
NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCTION
NMOD_POLY_MAT_DIVREM_PATH_NORMAL_FORM
NMOD_POLY_MAT_DIVREM_PATH_POTENTIALS

The cases of `nmod_poly_mat_divrem_right`, as reported by
`_nmod_poly_mat_divrem_right`:

- `NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCED` (0): column reduced (or $m = n =
  0$);
- `NMOD_POLY_MAT_DIVREM_PATH_ROW_REDUCED` (1): row reduced;
- `NMOD_POLY_MAT_DIVREM_PATH_COLUMN_REDUCTION` (2): column reduced form;
- `NMOD_POLY_MAT_DIVREM_PATH_NORMAL_FORM` (3): normal form;
- `NMOD_POLY_MAT_DIVREM_PATH_POTENTIALS` (4): shifts from the potentials.
:::

::: function
int _nmod_poly_mat_divrem_right(nmod_poly_mat_t Q, nmod_poly_mat_t R, const nmod_poly_mat_t A, const nmod_poly_mat_t B, int method, int rem, int potentials, int * path)

Same as `nmod_poly_mat_divrem_right`, with the options `method` and `rem` (see
[](algorithms/systems/division#options)), the shifts from the potentials tried
only if `potentials` is nonzero, and the case which gave the result written in
`path` if it is not `NULL` (one of the `NMOD_POLY_MAT_DIVREM_PATH_` values).
For tests and profiles.
:::

::: function
int nmod_poly_mat_divrem_left(nmod_poly_mat_t Q, nmod_poly_mat_t R, const nmod_poly_mat_t A, const nmod_poly_mat_t B)

Left division with remainder: for `A` of size $n \times k$ and `B` of size $n
\times m$, computes `Q` ($m \times k$) and `R` ($n \times k$) such that `A = B
Q + R` and `deg(R[i,:]) < rdeg(B)[i]` for all `i`, if such a pair exists
(SageMath's `left_quo_rem`). This is `nmod_poly_mat_divrem_right` on the
transposes: same return value, conventions and integer sizes.
:::

## Division by a fixed divisor {#precomp}

Divisions of several matrices $A$ (any number $k$ of rows) by the same $m
\times m$ column reduced matrix $B$, with a quotient length bound $\sigma$: the
supported dividends are those with $\deg(A_{i,j}) < \cdeg(B)_j + \sigma$ for
all $i, j$ (that is, $\deg(Q) < \sigma$). There are two precomputations,
"series" and "schoolbook", or none; they are described with the rule to choose
between them in [](algorithms/systems/division#fixed-divisor).

As in `nmod_poly_mat_mulmid_precomp_right_init`, $B$ is not copied: it must not
be modified or cleared while the precomputation is in use.

::: type
nmod_poly_mat_divrem_precomp_struct
nmod_poly_mat_divrem_precomp_t

An `nmod_poly_mat_divrem_precomp_struct` has the fields:

- `B`: the divisor (not copied);
- `sigma`: bound on the quotient length;
- `method`: 0 for series, 1 for none, 2 for schoolbook;
- `data`: precomputed data.

An `nmod_poly_mat_divrem_precomp_t` is an array of one
`nmod_poly_mat_divrem_precomp_struct`.
:::

::: function
int nmod_poly_mat_divrem_precomp_init(nmod_poly_mat_divrem_precomp_t pre, const nmod_poly_mat_t B, slong sigma)

Initializes the precomputation for the divisor `B` ($m \times m$, column
reduced) and quotients of length at most `sigma` (`sigma` less than 1 is taken
as 1). Returns 1, or 0 if `B` is not column reduced (then `pre` must not be
used, and needs no clear).
:::

::: function
int _nmod_poly_mat_divrem_precomp_init(nmod_poly_mat_divrem_precomp_t pre, const nmod_poly_mat_t B, slong sigma, int method)

Same as `nmod_poly_mat_divrem_precomp_init`, with the precomputation given by
`method`: 0 for the series, 1 for none, 2 for the schoolbook, negative for the
rule; an exception is thrown for other values. For tests and profiles.
:::

::: function
void nmod_poly_mat_divrem_precomp(nmod_poly_mat_t Q, nmod_poly_mat_t R, const nmod_poly_mat_t A, const nmod_poly_mat_divrem_precomp_t pre)

Same output as `nmod_poly_mat_divrem_right_column_reduced` for the divisor of
`pre` (`A` is $k \times m$, `Q` and `R` are $k \times m$). If the quotient has
length more than the bound given at initialization, the precomputation is not
used (`nmod_poly_mat_divrem_right_column_reduced` is called). Same conventions
for `NULL` outputs and aliasing.
:::

::: function
void nmod_poly_mat_divrem_precomp_clear(nmod_poly_mat_divrem_precomp_t pre)

Clears `pre`, freeing its precomputed data.
:::

## Normal forms {#normal-forms}

Consider a row-wise orientation (`ROW_LOWER` or `ROW_UPPER`, see
`orientation_t`), an $m \times n$ polynomial matrix $B$ of rank $r$, and a
shift $s$ of length $n$. Let $P$ be the $s$-Popov form of the row space of $B$
($r \times n$, see [](nmod_poly_mat_forms#matrix-forms)), with $s$-pivot index
$J = (j_1, \ldots, j_r)$ and $s$-pivot degree $\delta$. The *normal form* of a
row vector $a$ modulo the row space of $B$ for the shift $s$ is the unique row
vector $\bar{a}$ such that $a - \bar{a}$ is in the row space of $B$ and
$\deg(\bar{a}_{j_l}) < \delta_l$ for all $l$. For a $k \times n$ matrix $A$,
the normal form $R$ is formed by the normal forms of its rows, and a quotient
is a $k \times m$ matrix $Q$ such that $A = Q B + R$; it is unique if and only
if $B$ has full row rank. The normal form does not increase the $s$-degree.

Column-wise (`COL_UPPER`, `COL_LOWER`): transposition, $A = B Q + R$ for $A$ of
size $n \times k$ and $B$ of size $n \times m$, $Q$ of size $m \times k$;
`ROW_LOWER` corresponds to `COL_UPPER` and `ROW_UPPER` to `COL_LOWER`.
SageMath's `reduce` uses `ROW_LOWER` and `COL_UPPER`.

Dimensions (row-wise): `A` is $k \times n$, `B` is $m \times n$, `R` is $k
\times n$, `Q` is $k \times m$, and the shift has length $n$ (`NULL` meaning
zero).

**Size of the integers** (see [](guide/conventions/integer-sizes)): `deg(A)`,
`deg(B)` and the `|shift[j]|` are assumed to be at most `WORD_MAX / 16` (weak
Popov form algorithms, and the direct method with pivot degrees at most `deg(B)
+ max(shift) - min(shift)`).

The normal form is computed by a direct method, see
[](algorithms/systems/division#direct-method).

::: function
int nmod_poly_mat_reduce_popov(nmod_poly_mat_t R, nmod_poly_mat_t Q, const nmod_poly_mat_t A, const nmod_poly_mat_t P, const slong * shift, orientation_t orient)

Normal form `R` of `A` modulo the row space of `P` (column space, for
column-wise orientations) for `shift` and `orient`, where `P` is in
`shift`-Popov form (no zero row); if `Q` is not `NULL`, `A = Q P + R` (`A = P Q
+ R` column-wise). Only cheap checks: returns 0 if `P` has a zero row, or
pivots which are not pairwise distinct, or pivot columns which are not column
reduced with the pivot degrees as column degrees; otherwise 1.
:::

::: function
int nmod_poly_mat_reduce_weak_popov(nmod_poly_mat_t R, nmod_poly_mat_t Q, const nmod_poly_mat_t A, const nmod_poly_mat_t W, const slong * shift, orientation_t orient)

Same as `nmod_poly_mat_reduce_popov`, for `W` in `shift`-weak Popov form (no
zero row). Returns 0 if `W` has a zero row or pivots which are not pairwise
distinct, 1 otherwise.

::: details
Direct method if the pivot columns of `W` are column reduced with the pivot
degrees as column degrees, and otherwise after normalization of a copy of `W`
by `_nmod_poly_mat_popov_from_weak_popov` (with the transformation only if `Q`
is wanted).
:::
:::

::: function
slong nmod_poly_mat_reduce(nmod_poly_mat_t R, nmod_poly_mat_t Q, const nmod_poly_mat_t A, const nmod_poly_mat_t B, const slong * shift, orientation_t orient)

Normal form `R` of `A` modulo the row space (column space) of any `B`, and if
`Q` is not `NULL` a quotient with `A = Q B + R` (`A = B Q + R` column-wise);
returns the rank of `B`.

::: details
If the nonzero rows of `B` are in `shift`-weak Popov form, this is
`nmod_poly_mat_reduce_weak_popov` on them; otherwise, a `shift`-ordered weak
Popov form of `B` is computed first (`nmod_poly_mat_ordered_weak_popov_iter`,
with the transformation `U` if `Q` is wanted), and `Q = Q' U`, where `Q'` is
the quotient by this form. If `B` does not have full row rank, the quotient is
not unique, and the one returned may have a large degree (it comes from `U`).
:::
:::

::: function
slong _nmod_poly_mat_reduce(nmod_poly_mat_t R, nmod_poly_mat_t Q, const nmod_poly_mat_t A, const nmod_poly_mat_t B, const slong * shift, orientation_t orient, int method, int rem)

Same as `nmod_poly_mat_reduce`, with the options `method` and `rem` (see
[](algorithms/systems/division#options)) of the direct method. For tests and
profiles.
:::

::: function
int nmod_poly_mat_reduce_with_pivots(nmod_poly_mat_t R, nmod_poly_mat_t Q, const nmod_poly_mat_t A, const nmod_poly_mat_t B, const slong * pivind, const slong * pivdeg)

Direct method (see [](algorithms/systems/division#direct-method)): `B` is $m
\times n$, `pivind` holds $m$ pairwise distinct column indices and `pivdeg` $m$
nonnegative integers, and `B[:,pivind]` is assumed to be column reduced with
column degree `pivdeg` (0 is returned if some `deg(B[i, pivind[l]]) >
pivdeg[l]` or the leading matrix is singular). Computes `R` ($k \times n$) with
`A - R` in the row space of `B` and `deg(R[:, pivind[l]]) < pivdeg[l]`, and `Q`
($k \times m$) with `A = Q B + R`. For `B` in $s$-Popov form with its pivot
profile, `R` is the normal form.

::: details
Algorithm: `nmod_poly_mat_divrem_right_shifts` on the pivot columns with the
shifts `0` and `pivdeg` (with the schoolbook, the other columns are updated by
the same products; with the series, they are computed by a full product).

**Size of the integers**: as in `nmod_poly_mat_divrem_right_shifts`.
:::
:::

::: function
int _nmod_poly_mat_reduce_with_pivots(nmod_poly_mat_t R, nmod_poly_mat_t Q, const nmod_poly_mat_t A, const nmod_poly_mat_t B, const slong * pivind, const slong * pivdeg, int method, int rem)

Same as `nmod_poly_mat_reduce_with_pivots`, with the options `method` and `rem`
(see [](algorithms/systems/division#options)), the average column degree $D$ of
[](algorithms/systems/division#schoolbook) being that of all columns of `B` in
the rule. For tests and profiles.
:::
