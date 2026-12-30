---
title: nmod_poly_mat_forms.h
header: nmod_poly_mat_forms.h
extra-headers: nmod_poly_mat_extra
description: Shifted reduced forms and shifted normal forms of univariate polynomial matrices with coefficients in nmod.
category: Univariate polynomial matrices
order: 20
---

Shifted reduced forms and shifted normal forms of univariate polynomial
matrices with coefficients in `nmod`:

- Basic functions to deal with shifted reduced and shifted normal forms of
  polynomial matrices: test if a matrix is in some given form, compute shifted
  row/column degrees and shifted pivot degrees, compute shifted leading
  matrix.
- Functions for computing shifted reduced and shifted normal forms of
  polynomial matrices.

## Forms and orientation {#forms-and-orientation}

::: type
poly_mat_form_t

Shifted reduced forms of polynomial matrices, an enumeration with the values
below. See [](nmod_poly_mat_forms#matrix-forms) for the definitions of these
forms.

- `NONE` (0): arbitrary matrix, no specific form;
- `REDUCED` (1): matrix in (shifted) reduced form;
- `WEAK_POPOV` (2): matrix in (shifted) weak Popov form;
- `ORD_WEAK_POPOV` (3): matrix in (shifted) ordered weak Popov form;
- `POPOV` (4): matrix in (shifted) Popov form;
- `ECHELON` (5): matrix in echelon form;
- `HERMITE` (6): matrix in Hermite form.

Note that the assigned numbers follow the "strength" of these forms:

- $0<1<2<3<4$: Popov implies ordered weak Popov, which implies weak Popov,
  which implies reduced.
- $0<5<6$: Hermite implies echelon.
:::

::: type
orientation_t

Whether to focus on row space or on column space of a polynomial matrix, and
whether to consider upper or lower forms: an enumeration with the values
`COL_UPPER` (0), `COL_LOWER` (1), `ROW_UPPER` (2), `ROW_LOWER` (3).

- Row-wise: focus on row space, work with left unimodular transformation.
- Column-wise: focus on column space, work with right unimodular
  transformation.

`ROW_LOWER` and `COL_UPPER` are related by means of matrix transposition.
`ROW_LOWER` and `ROW_UPPER` are related by means of inverting both rows and
columns (i.e. pre- and post-multiplying by the antidiagonal identity matrix),
and the entries of the shift.

More details regarding shifted forms (see
[](nmod_poly_mat_forms#matrix-forms)):

- Upper: shifted ordered weak Popov form means leading matrix in upper echelon
  form; for row-wise this means pivot is the leftmost entry of largest shifted
  degree in a row (or, for Hermite form, leftmost nonzero entry), and for
  column-wise this means pivot is the bottommost entry of largest shifted
  degree in a column (or, for Hermite form, bottommost nonzero entry).
- Lower: shifted ordered weak Popov form means leading matrix in lower echelon
  form; for row-wise this means pivot is the rightmost entry of largest
  shifted degree in a row (or, for Hermite form, rightmost nonzero entry) and
  for column-wise this means pivot is the topmost entry of largest shifted
  degree in a column (or, for Hermite form, topmost nonzero entry).
:::

## (Shifted) row and column degree {#degrees}

The degree of a (row or column) vector is the maximum of the degrees of the
entries of this vector; by convention, it is $-1$ if the vector is zero. The
*row degree* of a matrix is the tuple of the degrees of its rows, and
similarly the *column degree* of a matrix is the tuple of the degrees of its
columns.

In this context, a shift is a tuple of signed integers. For a given `shift` of
length $m$, the *`shift`-degree* of a (row or column) vector `pvec` of length
$m$ is the maximum of the degrees of the entries of that vector to which we
add the corresponding shift entry, that is, the maximum of
`deg(pvec[i]) + shift[i]` for $0 \le i < m$. By convention, this is
`min(shift)-1` if the vector is zero, thus ensuring that the `shift`-degree of
a nonzero vector is always strictly larger than the `shift`-degree of the zero
vector.

Then, the *`shift`-row degree* of a polynomial matrix is the tuple of
`shift`-degrees of its rows, and similarly the *`shift`-column degree* is the
tuple of `shift`-degrees of its columns.

In particular, for the zero shift `shift = [0,...,0]`, these notions of
shifted degree of a vector and of shifted row/column degree of a matrix
coincide with the usual non-shifted notions defined above.

The functions below which involve a `shift` among their parameters do not check
whether `shift` has the right length. They all accept that `NULL` is provided
as input for the shift, this is understood as the uniform shift `[0,...,0]` of
the right length.

**Size of the integers** (see [](guide/conventions/integer-sizes)): for the
functions of this group, the condition is
`|shift[j]| + deg(pmat) < WORD_MAX` for all `j`: it ensures that
`deg(pmat[i,j]) + shift[j]`, `shift[j] - 1` (for zero entries) and
`min(shift) - 1` (for zero vectors) are computed without overflow. Note that
the `shift`-degree of a vector is smaller than `min(shift)` if and only if
this vector is zero; the number of nonzero rows or columns is also given by
the return value of the functions.

::: function
ulong nmod_poly_mat_row_degree(slong * rdeg, const nmod_poly_mat_t mat, const slong * shift)

Computes the `shift`-row degree `rdeg` of a polynomial matrix `mat` (see
[](nmod_poly_mat_forms#degrees)). The result `rdeg` must be already
initialized with length (at least) the number of rows of `mat`. The shift
`shift` must be `NULL` or have (at least) as many elements as the number of
columns of `mat`. Returns the number of nonzero rows of `mat`.
:::

::: function
ulong nmod_poly_mat_row_degree_zero(slong * rdeg, const nmod_poly_mat_t mat, const slong * shift)

Same as `nmod_poly_mat_row_degree`, except that zero rows are given degree 0
(or `min(shift)`) instead of -1 (or `min(shift)-1`).
:::

::: function
ulong nmod_poly_mat_column_degree(slong * cdeg, const nmod_poly_mat_t mat, const slong * shift)

Computes the `shift`-column degree `cdeg` of a polynomial matrix `mat` (see
[](nmod_poly_mat_forms#degrees)). The result `cdeg` must be already
initialized with length (at least) the number of columns of `mat`. The shift
`shift` must be `NULL` or have (at least) as many elements as the number of
rows of `mat`. Returns the number of nonzero columns of `mat`.
:::

::: function
ulong nmod_poly_mat_column_degree_zero(slong * cdeg, const nmod_poly_mat_t mat, const slong * shift)

Same as `nmod_poly_mat_column_degree`, except that zero columns are given
degree 0 (or `min(shift)`) instead of -1 (or `min(shift)-1`).
:::

::: function
ulong nmod_poly_mat_row_degree_sum(slong * sum, const nmod_poly_mat_t mat, const slong * shift)

Computes the sum `sum` of the entries of the `shift`-row degree of `mat`, as
given by `nmod_poly_mat_row_degree_zero` (in particular, a zero row
contributes `0`, or `min(shift)`). The shift `shift` must be `NULL` or have
(at least) as many elements as the number of columns of `mat`. Returns the
number of nonzero rows of `mat`.

::: details
**Size of the integers** (see [](guide/conventions/integer-sizes)): in
addition to the condition of this group (see [](nmod_poly_mat_forms#degrees)),
it is assumed that `mat->r * (max(|shift|) + deg(mat) + 1) < WORD_MAX`, so that
the sum does not overflow.
:::
:::

::: function
ulong nmod_poly_mat_column_degree_sum(slong * sum, const nmod_poly_mat_t mat, const slong * shift)

Computes the sum `sum` of the entries of the `shift`-column degree of `mat`,
as given by `nmod_poly_mat_column_degree_zero` (in particular, a zero column
contributes `0`, or `min(shift)`). The shift `shift` must be `NULL` or have
(at least) as many elements as the number of rows of `mat`. Returns the number
of nonzero columns of `mat`.

::: details
**Size of the integers** (see [](guide/conventions/integer-sizes)): in
addition to the condition of this group (see [](nmod_poly_mat_forms#degrees)),
it is assumed that `mat->c * (max(|shift|) + deg(mat) + 1) < WORD_MAX`, so that
the sum does not overflow.
:::
:::

## (Shifted) pivot index and pivot degree {#pivots}

Four orientations are possible, see `orientation_t`. Here we describe shifted
pivot index, degree, and pivot profile assuming orientation row-wise and lower
(`ROW_LOWER`). The definitions for the other cases are similar: the pivot index
is the largest index for `ROW_LOWER` and `COL_UPPER`, and the smallest one for
`ROW_UPPER` and `COL_LOWER`.

For a given shift and a given polynomial row vector, its *shifted pivot index*
is the largest index corresponding to an entry which reaches the shifted
degree of the vector, and its *shifted pivot degree* is the degree of that
entry (without adding the shift entry). By convention, both the shifted pivot
index and the shifted pivot degree of a zero vector are $-1$.

Then, the shifted pivot index (resp. degree) of a polynomial matrix is the
tuple of the shifted pivot indices (resp. degrees) of the rows of this matrix.

The shifted pivot profile consists of both the shifted pivot index and the
shifted pivot degree.

The functions below which involve a `shift` among their parameters do not check
whether `shift` has the right length. They all accept that `NULL` is provided
as input for the shift, this is understood as the uniform shift `[0,...,0]` of
the right length.

Note: for `ROW_UPPER`/`COL_LOWER`, the zero vector has pivot index equal to
the length of this vector.

**Size of the integers** (see [](guide/conventions/integer-sizes)): these
functions compute shifted degrees `deg(pmat[i,j]) + shift[j]`, and assume the
same condition as in [](nmod_poly_mat_forms#degrees), that is,
`|shift[j]| + deg(pmat) < WORD_MAX` for all `j`.

::: function
ulong _nmod_poly_vec_pivot_profile(slong * pivind, slong * pivdeg, const nmod_poly_struct * vec, const slong * shift, slong len, orientation_t orient)

Computes the `shift`-pivot index (stored in integer `pivind`) and
`shift`-pivot degree (stored in integer `pivdeg`) of a given vector `vec` (see
[](nmod_poly_mat_forms#pivots)). In the unshifted case, `pivdeg` coincides
with the degree of this vector. Returns 0 if the vector is zero, 1 otherwise.
:::

::: function
ulong nmod_poly_mat_pivot_index(slong * pivind, const nmod_poly_mat_t mat, const slong * shift, orientation_t orient)

Computes the `shift`-pivot index `pivind` of a polynomial matrix `mat` (see
[](nmod_poly_mat_forms#pivots)). `pivind` must be already initialized with
length (at least) the number of rows of `mat` for row-wise orientations, of
columns for column-wise ones. Returns the number of nonzero rows or columns
(depending on orientation).
:::

::: function
ulong nmod_poly_mat_pivot_profile(slong * pivind, slong * pivdeg, const nmod_poly_mat_t mat, const slong * shift, orientation_t orient)

Computes the `shift`-pivot index `pivind` and `shift`-pivot degree `pivdeg` of
a polynomial matrix `mat` (see [](nmod_poly_mat_forms#pivots)). `pivind` and
`pivdeg` must be already initialized with length (at least) the number of rows
of `mat` for row-wise orientations, of columns for column-wise ones. In the
unshifted case, `pivdeg` coincides with the row or column degree of `mat`
(depending on row-wise/column-wise orientation). Returns the number of nonzero
rows or columns (depending on orientation).
:::

## Echelon pivot index and pivot degree {#echelon-pivots}

For a given polynomial row vector, its *lower (resp. upper) echelon pivot
index* is the index of its rightmost (resp. leftmost) nonzero entry, and its
*lower (resp. upper) echelon pivot degree* is the degree of that nonzero
entry. By convention, for a zero row vector of length $n$, the lower (resp.
upper) echelon pivot index is $-1$ (resp. $n$), and the lower (resp. upper)
echelon pivot degree is $-1$.

For a given polynomial column vector, its *lower (resp. upper) echelon pivot
index* is the index of its topmost (resp. bottommost) nonzero entry, and its
*lower (resp. upper) echelon pivot degree* is the degree of that nonzero
entry. By convention, for a zero column vector of length $n$, the lower (resp.
upper) echelon pivot index is $n$ (resp. $-1$), and the lower (resp. upper)
echelon pivot degree is $-1$.

Then, the row-wise lower echelon pivot index (resp. degree) of a polynomial
matrix is the tuple of the lower echelon pivot indices (resp. degrees) of the
rows of this matrix. The three other variants (column-wise / upper) are
defined similarly.

For a given orientation, the echelon pivot profile consists of both the
echelon pivot index and the echelon pivot degree.

::: function
void nmod_poly_mat_echelon_pivot_index(slong * pivind, const nmod_poly_mat_t mat, orientation_t orient)

Computes the echelon pivot index `pivind` of a polynomial matrix `mat` (see
[](nmod_poly_mat_forms#echelon-pivots)). `pivind` must be already initialized
with length (at least) the number of rows of `mat` for row-wise orientations,
of columns for column-wise ones.
:::

::: function
void nmod_poly_mat_echelon_pivot_profile(slong * pivind, slong * pivdeg, const nmod_poly_mat_t mat, orientation_t orient)

Computes the echelon pivot profile `pivind`, `pivdeg` of a polynomial matrix
`mat` (see [](nmod_poly_mat_forms#echelon-pivots)). `pivind` and `pivdeg` must
be already initialized with length (at least) the number of rows of `mat` for
row-wise orientations, of columns for column-wise ones.
:::

## (Shifted) degree matrix {#degree-matrix}

The *degree matrix* of an $m \times n$ polynomial matrix `pmat` is the integer
matrix of dimensions $m \times n$ whose entry $(i,j)$ is the degree of the
entry $(i,j)$ of `pmat`. We recall that by convention, the zero polynomial has
degree $-1$.

For a given shift `shift` of length $n$, the row-wise `shift`-degree matrix of
`pmat` is the $m \times n$ integer matrix whose entry $(i,j)$ is
`deg(pmat[i][j]) + shift[j]` if `pmat[i][j]` is nonzero, and `shift[j]-1`
otherwise. For a given shift `shift` of length $m$, the column-wise
`shift`-degree matrix of `pmat` is the $m \times n$ integer matrix whose entry
$(i,j)$ is `deg(pmat[i][j]) + shift[i]` if `pmat[i][j]` is nonzero, and
`shift[i]-1` otherwise.

**Size of the integers** (see [](guide/conventions/integer-sizes)): these
entries are computed in `slong` arithmetic before being stored as `fmpz`; this
assumes the same condition as in [](nmod_poly_mat_forms#degrees), that is,
`|shift[k]| + deg(pmat) < WORD_MAX` for all `k`.

::: function
void nmod_poly_mat_degree_matrix(fmpz_mat_t dmat, const nmod_poly_mat_t mat)

Computes the degree matrix `dmat` of a polynomial matrix `mat` (see
[](nmod_poly_mat_forms#degree-matrix)). `dmat` must be already initialized with
the same dimensions as `mat`.
:::

::: function
void nmod_poly_mat_degree_matrix_shifted(fmpz_mat_t dmat, const nmod_poly_mat_t mat, const slong * shift, orientation_t orient)

Computes the `shift`-degree matrix `dmat` of a polynomial matrix `mat` (see
[](nmod_poly_mat_forms#degree-matrix)). `dmat` must be already initialized with
the same dimensions as `mat`.
:::

## Degree bound on the determinant and maximal minors {#degree-det-bound}

For a square $n \times n$ polynomial matrix $A$ (`pmat` below),
$\deg(\det(A))$ is at most the maximum over all permutations $\sigma$ of
$\sum_i \deg(A_{i,\sigma(i)})$ (with zero entries excluded, that is, with
degree minus infinity for them). This is the "tropical determinant" of the
degree matrix of $A$; it is reached for generic coefficients (indeed the
coefficient of this degree in the determinant is a nonzero polynomial in the
leading coefficients of the entries). For a rectangular $m \times n$ matrix,
the same bound, maximized over the choice of $\min(m,n)$ rows (if $m \ge n$)
or columns (if $m < n$), bounds the degree of all maximal minors.

Shifted versions bound the shifted degree of the maximal minors, that is, the
degree of the maximal minors of $A x^s$ (row-wise orientation, $s$ of length
$n$) or of $x^s A$ (column-wise orientation, $s$ of length $m$), where $s$ is
the shift (`shift` below) and $x^s$ is the diagonal matrix with entries
$x^{s_k}$. For the minor on rows $I$ and columns $J$, this shifted degree is
$\deg(\det(A_{I,J})) + \sum_{j \in J} s_j$ (row-wise), or
$\deg(\det(A_{I,J})) + \sum_{i \in I} s_i$ (column-wise). The shift only
matters when it acts on the larger dimension: on the smaller one, all its
indices are in every maximal minor, so it just adds the sum of the entries of
$s$. For example, if $A$ has full row rank, is $s$-row reduced and $m \le n$,
the largest shifted degree of its maximal minors (row-wise orientation) is the
sum of its $s$-row degree.

This is a maximum weight assignment problem, solved by the Hungarian method in
$O(k^2 N)$ integer operations where $k = \min(m,n)$ and $N = \max(m,n)$. See
the following page for this method and its use for this quantity, and for the
link with the partial linearization techniques of [@GSSV12].

::: summary algorithms/forms/degree-bound :::

::: function
slong nmod_poly_mat_degree_det_bound(slong * assign, const nmod_poly_mat_t pmat, const slong * shift, orientation_t orient)

Upper bound on the shifted degree of the maximal minors of `pmat` (see
[](nmod_poly_mat_forms#degree-det-bound)). With `pmat` of dimensions
$m \times n$, and writing $k = \min(m,n)$, this returns the maximum, over all
injective maps $\sigma$ from the $k$ columns to the rows (if $m \ge n$), or
from the $k$ rows to the columns (if $m < n$), of the sum of the shifted
degrees of the entries selected by $\sigma$, where the shifted degree of entry
$(i,j)$ is `deg(pmat[i,j]) + shift[j]` if `orient` is row-wise and
`deg(pmat[i,j]) + shift[i]` if it is column-wise (`shift` may be `NULL`,
meaning zero), and where zero entries cannot be selected.

Returns `0` if $k = 0$. If there is no such map avoiding zero entries (which
happens if and only if all maximal minors of `pmat` are structurally zero, and
implies that `pmat` does not have full rank), returns `k * min(shift) - 1`,
where `min(shift)` is the minimum of all entries of `shift` (this is `-1` if
`shift` is `NULL`): this is smaller than the value of any map, and for a
square matrix with `shift` `NULL`, it is the degree `-1` of the zero
determinant.

If `assign` is not `NULL`, it must have room for $k$ entries, and receives an
optimal map if there is one (otherwise, it is not modified): `assign[j]` is
the row of column `j` (if $m \ge n$), or `assign[i]` is the column of row `i`
(if $m < n$).

::: details
For example, if $m \ge n$ and the orientation is column-wise, this bounds
$\deg(\det(A_{J,*})) + \sum_{i \in J} s_i$ for all $n$-subsets of rows $J$,
where $A$ is `pmat` and $s$ is `shift`, with equality for some $J$ for generic
coefficients.

**Size of the integers** (see [](guide/conventions/integer-sizes)): the degree
of `pmat` and the absolute values of the entries of `shift` are assumed to be
at most `WORD_MAX / (16 k)`; this is not checked. This ensures that no
overflow occurs: all integers computed by the algorithm are at most $6 k B$ in
absolute value, where `B <= WORD_MAX / (8 k)` is the largest absolute value of
the shifted degrees; see
[](algorithms/forms/degree-bound#size-of-the-integers).
:::
:::

::: function
slong _nmod_poly_mat_degree_det_bound_potentials(slong * rpot, slong * cpot, slong * assign, const nmod_poly_mat_t pmat, const slong * shift, orientation_t orient)

Same as `nmod_poly_mat_degree_det_bound`, with the dual potentials of the
assignment problem as additional outputs: if `rpot` (length $m$) and `cpot`
(length $n$) are not `NULL` and there is an assignment avoiding zero entries,
they receive integers such that the shifted degree of each nonzero entry
$(i,j)$ (as defined in `nmod_poly_mat_degree_det_bound`) is at most `rpot[i] +
cpot[j]`, with equality on the returned assignment, and such that the sum of
`rpot[i] + cpot[j]` over the pairs of the assignment is the returned bound; the
potentials of the rows (if $m > n$) or of the columns (if $m < n$) which are
not in the assignment are zero. In particular, for a square matrix,
`sum(rpot) + sum(cpot)` is the bound. If there is no assignment avoiding zero
entries, `rpot` and `cpot` are not modified. Each of them may be `NULL`,
independently of the other one.

::: details
Use (square case, `shift` `NULL`): `deg(pmat[i,j]) <= rpot[i] + cpot[j]`, and
the matrix $L$ of the coefficients of degree `rpot[i] + cpot[j]` of the
entries is invertible if and only if `deg(det(pmat))` reaches the bound, which
holds for generic coefficients; then `pmat` can be divided by with the shifts
`rpot` and `cpot` (see `nmod_poly_mat_divrem_right_shifts`). See also
[](algorithms/forms/degree-bound#dual-potentials).

**Size of the integers** (see [](guide/conventions/integer-sizes)): same
condition on the integers as `nmod_poly_mat_degree_det_bound`; the potentials
are at most $4 k B$ in absolute value, where $k = \min(m,n)$ and $B$ bounds
the absolute values of the shifted degrees (see
[](algorithms/forms/degree-bound#size-of-the-integers)).
:::
:::

## (Shifted) leading matrix {#leading-matrix}

Consider a polynomial matrix `pmat` of dimension $m \times n$, with row degree
`rdeg` (see [](nmod_poly_mat_forms#degrees)). Then, the row-wise *leading
matrix* of `pmat` is the $m \times n$ matrix over the base field whose entry
$(i,j)$ is the coefficient of degree `rdeg[i]` of the entry `pmat[i][j]` (this
is zero if `pmat[i][j]` does not reach `rdeg[i]`, or if the row `pmat[i]` is
zero). Similarly, writing `cdeg` for the column degree of `pmat`, the
column-wise leading matrix of `pmat` is the $m \times n$ matrix over the base
field whose entry $(i,j)$ is the coefficient of degree `cdeg[j]` of the entry
`pmat[i][j]` (this is zero if `pmat[i][j]` does not reach `cdeg[j]`, or if the
column `pmat[:][j]` is zero).

More generally, given a shift `shift` of length $n$, the row-wise
`shift`-leading matrix of `pmat` is the $m \times n$ matrix over the base
field whose entry $(i,j)$ is the coefficient of degree `rdeg[i]-shift[j]` of
the entry `pmat[i][j]`, where `rdeg` is now the `shift`-row degree of `pmat`.
For a shift `shift` of length $m$, the column-wise `shift`-leading matrix of
`pmat` is the $m \times n$ matrix over the base field whose entry $(i,j)$ is
the coefficient of degree `cdeg[j]-shift[i]` of the entry `pmat[i][j]`, where
`cdeg` is now the `shift`-column degree of `pmat`.

The functions below which involve a `shift` among their parameters do not check
whether `shift` has the right length. They all accept that `NULL` is provided
as input for the shift, this is understood as the uniform shift `[0,...,0]` of
the right length.

**Size of the integers** (see [](guide/conventions/integer-sizes)): besides
the shifted row (resp. column) degree, which requires
`|shift[k]| + deg(pmat) < WORD_MAX` for all `k` (see
[](nmod_poly_mat_forms#degrees)), the computation involves the differences
`rdeg[i] - shift[j]` (resp. `cdeg[j] - shift[i]`), which are at most
`deg(pmat) + max(shift) - min(shift)`; this is also assumed to be less than
`WORD_MAX`. For example, both conditions hold if `|shift[k]| <= WORD_MAX / 4`
for all `k`.

::: function
void nmod_poly_mat_leading_matrix(nmod_mat_t lmat, const nmod_poly_mat_t mat, const slong * shift, orientation_t orient)

Computes the `shift`-leading matrix `lmat` of a polynomial matrix `mat` (see
[](nmod_poly_mat_forms#leading-matrix)).
:::

## Testing polynomial matrix forms {#matrix-forms}

A polynomial matrix is said to be in *(shifted) row reduced form* if its
row-wise (shifted) leading matrix (see [](nmod_poly_mat_forms#leading-matrix))
has full row rank; note that zero rows are not allowed in this definition. The
definition of (shifted) column reduced forms is analogous.

A polynomial matrix is said to be in row-wise *(shifted) weak Popov form* if
it has no zero rows and there is no repetition in its row-wise (shifted) pivot
index (that is, its entries are pairwise distinct; see
[](nmod_poly_mat_forms#pivots)). Such a form is furthermore said to be
*ordered* if this (shifted) pivot index is strictly increasing. The definition
of column-wise (shifted, ordered) weak Popov forms is analogous.

A polynomial matrix is said to be in row-wise *(shifted) Popov form* if:

- it is in row-wise (shifted) ordered weak Popov form,
- its (shifted) pivot entries are monic,
- its entries below and above a (shifted) pivot entry have degree less than
  this pivot entry.

In particular, such a matrix cannot have a zero row.

A polynomial matrix is said to be in column-wise *(shifted) Popov form* if:

- it is in column-wise (shifted) ordered weak Popov form,
- its (shifted) pivot entries are monic,
- its entries to the left and to the right of a (shifted) pivot entry have
  degree less than this pivot entry.

In particular, such a matrix cannot have a zero column.

An $m \times n$ polynomial matrix is said to be in *lower row echelon form*
(`ROW_LOWER`) if:

- there is no zero row below a nonzero row (possible zero rows are grouped at
  the top),
- let $r$ be the number of nonzero rows (thus at indices $m-r,\ldots,m-1$) and
  $j_i$ be the index of the rightmost nonzero entry in row $m-r+i$ for
  $0 \le i < r$, then $j_0 < \cdots < j_{r-1}$.

Equivalently: the row-wise lower echelon pivot index of the matrix (see
[](nmod_poly_mat_forms#echelon-pivots)) is increasing, apart from possible zero
rows, which are all at the top.

An $m \times n$ polynomial matrix is said to be in *upper row echelon form*
(`ROW_UPPER`) if:

- there is no zero row above a nonzero row (possible zero rows are grouped at
  the bottom),
- let $r$ be the number of nonzero rows (thus at indices $0,\ldots,r-1$) and
  let $j_i$ be the index of the leftmost nonzero entry in row $i$ for
  $0 \le i < r$, then $j_0 < \cdots < j_{r-1}$.

Equivalently: the row-wise upper echelon pivot index of the matrix is
increasing, apart from possible zero rows, which are all at the bottom.

Definitions for `COL_LOWER` and `COL_UPPER` echelon forms are analogous.

A polynomial matrix is said to be in `ROW_LOWER` *Hermite normal form* if:

- it is in `ROW_LOWER` echelon form,
- it has no zero row,
- its pivot entries are monic,
- all entries below a pivot entry have degree strictly less than the degree of
  that pivot entry.

Definitions are similar for other orientations.

The functions below which involve a `shift` among their parameters do not check
whether `shift` has the right length. They all accept that `NULL` is provided
as input for the shift, this is understood as the uniform shift `[0,...,0]` of
the right length.

**Size of the integers** (see [](guide/conventions/integer-sizes)): the
functions with a `shift` parameter rely on shifted degrees and pivots, and
assume `|shift[k]| + deg(mat) < WORD_MAX` for all `k` (see
[](nmod_poly_mat_forms#pivots)); `nmod_poly_mat_is_reduced` relies on the
shifted leading matrix and assumes in addition
`deg(mat) + max(shift) - min(shift) < WORD_MAX` (see
[](nmod_poly_mat_forms#leading-matrix)).

::: function
int nmod_poly_mat_is_reduced(const nmod_poly_mat_t mat, const slong * shift, orientation_t orient)

Tests whether `mat` is in `shift`-reduced form (see
[](nmod_poly_mat_forms#matrix-forms)).
:::

::: function
int nmod_poly_mat_is_ordered_weak_popov(const nmod_poly_mat_t mat, const slong * shift, orientation_t orient)

Tests whether `mat` is in `shift`-ordered weak Popov form (see
[](nmod_poly_mat_forms#matrix-forms)).
:::

::: function
int nmod_poly_mat_is_weak_popov(const nmod_poly_mat_t mat, const slong * shift, orientation_t orient)

Tests whether `mat` is in `shift`-weak Popov form (see
[](nmod_poly_mat_forms#matrix-forms)).
:::

::: function
int nmod_poly_mat_is_popov(const nmod_poly_mat_t mat, const slong * shift, orientation_t orient)

Tests whether `mat` is in `shift`-Popov form (see
[](nmod_poly_mat_forms#matrix-forms)).
:::

::: function
int nmod_poly_mat_is_echelon(const nmod_poly_mat_t mat, orientation_t orient)

Tests whether `mat` is in echelon form (see
[](nmod_poly_mat_forms#matrix-forms)).
:::

::: function
int nmod_poly_mat_is_hermite(const nmod_poly_mat_t mat, orientation_t orient)

Tests whether `mat` is in Hermite form (see
[](nmod_poly_mat_forms#matrix-forms)).
:::

::: function
int nmod_poly_mat_is_form(const nmod_poly_mat_t mat, poly_mat_form_t form, const slong * shift, orientation_t orient)

Tests whether `mat` has the requested form (see
[](nmod_poly_mat_forms#matrix-forms)).
:::

## Computing echelon forms {#echelon-forms}

See [](nmod_poly_mat_forms#matrix-forms) for definitions.

These functions transform `mat` in place to a row-wise, upper row echelon
form, and return the rank of `mat`. Exception:
`nmod_poly_mat_uref_matrixgcd_iter` requires a generic column rank profile and
returns a negative value if the input does not have one.

- `tsf`: if `tsf` is not `NULL`, the same unimodular left-operations applied
  to `mat` are performed on `tsf` (which must therefore have as many rows as
  `mat`, and can have an arbitrary number of columns). Setting `tsf` to the
  identity beforehand allows one to recover the unimodular transformation
  between `mat` and the computed echelon form. `mat` cannot alias `tsf`.
- `pivind`: it is filled with the (upper echelon, row-wise) pivot indices of
  the output echelon form, which also correspond to the column rank profile of
  `mat`. As input, `pivind` must have allocated space for at least
  `rank(mat)` entries (take `min(mat->r,mat->c)` if no better bound is known).
  No need to fill it with values. Its allocated space is left unchanged, and
  so are its entries beyond the `rank(mat)`-th one. Exception:
  `nmod_poly_mat_uref_matrixgcd_iter` and `nmod_poly_mat_hnf_ur_matrixgcd_iter`
  require `rank(mat)+1` entries, except if `rank(mat)` is
  `min(mat->r,mat->c)`, and may modify all of them.

Some algorithms may also provide:

- `mrp`: it is filled with the matrix rank profile of the input matrix (called
  rank profile matrix in [@DPS17]). It is represented here as an array of
  `mat->r` entries, the `i`-th entry is either some `j` in `0:mat->c` giving
  the position `(i,j)` of `1` in the matrix rank profile, or it is `-1` to
  indicate that row `i` does not contribute to the matrix rank profile. As
  input, `mrp` must have allocated space for at least `mat->r` entries; no need
  to fill them with values. Its allocated space is left unchanged, and so are
  its entries beyond the `mat->r`-th one.
- `rrp`: it is filled with the row rank profile of the input matrix. As input,
  `rrp` must have allocated space for at least `rank(mat)` entries (take
  `min(mat->r,mat->c)` if no better bound is known). No need to fill it with
  values. Its allocated space is left unchanged, and so are its entries beyond
  the `rank(mat)`-th one.

::: summary algorithms/forms/hermite :::

::: function
slong nmod_poly_mat_uref_maxdeg_atomic(nmod_poly_mat_t mat, nmod_poly_mat_t tsf, slong * pivind)

Upper row echelon form inspired by Rosser's HNF algorithm. The parameters and
the return value are described in [](nmod_poly_mat_forms#echelon-forms).

::: details
See [](algorithms/forms/hermite#rosser).
:::
:::

::: function
slong nmod_poly_mat_uref_revlex_xgcd(nmod_poly_mat_t mat, nmod_poly_mat_t tsf, slong * pivind, slong * mrp)

Upper row echelon form inspired by Bradley's HNF algorithm. The parameters and
the return value are described in [](nmod_poly_mat_forms#echelon-forms).

::: details
See [](algorithms/forms/hermite#bradley).
:::
:::

::: function
slong nmod_poly_mat_uref_lex_xgcd(nmod_poly_mat_t mat, nmod_poly_mat_t tsf, slong * pivind, slong * mrp)

Upper row echelon form using lexicographic pivot search. The parameters and
the return value are described in [](nmod_poly_mat_forms#echelon-forms).

::: details
See [](algorithms/forms/hermite#lex).
:::
:::

::: function
slong nmod_poly_mat_uref_matrixgcd_iter(nmod_poly_mat_t mat, nmod_poly_mat_t tsf, slong * pivind, slong * rrp, slong * udet)

Upper row echelon form inspired by Mulders and Storjohann's HNF algorithm. The
parameters `mat`, `tsf`, `pivind` and `rrp` are described in
[](nmod_poly_mat_forms#echelon-forms).

If not `NULL`, `udet` is either left the same or negated, according to the
determinant of the applied unimodular transformation (which transforms the
input into the output). The latter determinant is $+1$ or $-1$.

If the column rank profile of `mat` is the generic one, that is,
$(0, 1, \ldots, r-1)$ where $r$ is the rank of `mat`, the function computes
the upper row echelon form as described above and returns $r$. Otherwise, it
stops as soon as it detects this and returns $-k$ for some $1 \le k \le r$;
then `mat` is not in echelon form, and the contents of `pivind` and `rrp` are
unspecified.

If not `NULL`, `rrp` is filled with the row rank profile of the input matrix,
as described in [](nmod_poly_mat_forms#echelon-forms), when the returned value
is nonnegative.

::: details
See [](algorithms/forms/hermite#mulders-storjohann).
:::
:::

## Computing Hermite normal form {#hermite-form}

See [](nmod_poly_mat_forms#matrix-forms) for definitions.

These functions transform `mat` in place to its row-wise, upper Hermite normal
form, and return the rank of `mat`. Exception:
`nmod_poly_mat_hnf_ur_matrixgcd_iter` requires a generic column rank profile
and returns a negative value if the input does not have one. If `rank(mat) <
mat->r`, the last `mat->r - rank(mat)` rows of the output are zero, and its
first `rank(mat)` rows are in Hermite normal form.

Input parameters are the same as for echelon forms, see
[](nmod_poly_mat_forms#echelon-forms). The algorithms are described in
[](algorithms/forms/hermite).

::: function
void _normalize_uref(nmod_poly_mat_t mat, nmod_poly_mat_t other, slong * pivind, slong rk)

Upper row echelon form normalization into upper row-wise HNF: normalizes a
matrix `mat` already in upper row echelon form, with rank `rk` and pivot
indices `pivind`, and applies the corresponding unimodular transformation to
`other` (ignored if `NULL` is given for `other`).

::: details
See [](algorithms/forms/hermite#normalization).
:::
:::

::: function
slong nmod_poly_mat_hnf_ur_revlex_xgcd_delayed_zero(nmod_poly_mat_t mat, nmod_poly_mat_t tsf, slong * pivind, slong * mrp)

Hermite normal form in the style of Kannan-Bachem's algorithm (upper row
echelon form with reverse lexicographic pivot search, with modified scheduling
for cancellation of non-pivot entries, and continuous normalization into HNF).

::: details
See [](algorithms/forms/hermite#kannan-bachem).
:::
:::

::: function
slong nmod_poly_mat_hnf_ur_maxdeg_atomic(nmod_poly_mat_t mat, nmod_poly_mat_t tsf, slong * pivind)

Hermite normal form in the style of Rosser's algorithm.

::: details
This is `nmod_poly_mat_uref_maxdeg_atomic` (upper row echelon form) followed
by `_normalize_uref` (normalization). See [](algorithms/forms/hermite#rosser).
:::
:::

::: function
slong nmod_poly_mat_hnf_ur_revlex_xgcd(nmod_poly_mat_t mat, nmod_poly_mat_t tsf, slong * pivind, slong * mrp)

Hermite normal form in the style of Bradley's algorithm.

::: details
This is `nmod_poly_mat_uref_revlex_xgcd` (upper row echelon form) followed by
`_normalize_uref` (normalization). See [](algorithms/forms/hermite#bradley).
:::
:::

::: function
slong nmod_poly_mat_hnf_ur_lex_xgcd(nmod_poly_mat_t mat, nmod_poly_mat_t tsf, slong * pivind, slong * mrp)

Hermite normal form using lexicographic pivot search.

::: details
This is `nmod_poly_mat_uref_lex_xgcd` (upper row echelon form) followed by
`_normalize_uref` (normalization). See [](algorithms/forms/hermite#lex).
:::
:::

::: function
slong nmod_poly_mat_hnf_ur_matrixgcd_iter(nmod_poly_mat_t mat, nmod_poly_mat_t tsf, slong * pivind, slong * rrp, slong * udet)

Hermite normal form in the style of Mulders and Storjohann's algorithm.

If not `NULL`, `udet` is either left the same or negated, according to the
determinant of the unimodular transformation applied by
`nmod_poly_mat_uref_matrixgcd_iter`, that is, the one which transforms the
input into an upper row echelon form: currently, `udet` is not updated during
the normalization of this echelon form into the output.

The returned value is as for `nmod_poly_mat_uref_matrixgcd_iter`. When it is
negative, the input does not have a generic column rank profile and `mat` is
not in Hermite normal form.

::: details
This is `nmod_poly_mat_uref_matrixgcd_iter` (upper row echelon form) followed
by `_normalize_uref` (normalization). See
[](algorithms/forms/hermite#mulders-storjohann).
:::
:::

## Diagonal entries of the Hermite normal form {#hermite-diagonal}

See [](nmod_poly_mat_forms#matrix-forms) for definitions.

For a square, nonsingular matrix `pmat`, these functions compute the diagonal
entries of its Hermite normal form, without computing the Hermite form itself.
The output `diag` must be an array of `pmat->r` polynomials initialized with
modulus `pmat->modulus`, which are not entries of `pmat`. The return value is
1 if `pmat` is nonsingular, in which case `diag[i]` is the `i`-th diagonal
entry of the Hermite form; and it is 0 if `pmat` is singular, in which case
the entries of `diag` are undefined. An exception is raised if `pmat` is not
square.

**Size of the integers** (see [](guide/conventions/integer-sizes)): no shift
is given as input; the conditions are those of
`nmod_poly_mat_kernel_zls_approx` (with the row degree of the current matrix
as shift), of `_nmod_poly_mat_row_basis_zl` and of
`_nmod_poly_mat_row_basis_certify_unimodular`, for the matrices encountered in
the recursion; they only involve degrees and dimensions, and hold in practice.

::: summary algorithms/forms/triangularization :::

::: function
int nmod_poly_mat_hnf_diagonal_lnz(nmod_poly_struct * diag, const nmod_poly_mat_t pmat)

Diagonal entries of the lower row-wise Hermite normal form (`ROW_LOWER`),
using a row-wise version of the triangularization algorithm of
Labahn-Neiger-Zhou [@LNZ17].

::: details
The algorithm is described in [](algorithms/forms/triangularization). It
relies on a kernel basis computation (`nmod_poly_mat_kernel_zls_approx`) and
on a product at each level of the recursion, and also on a row basis
computation when the function `_nmod_poly_mat_row_basis_certify_unimodular`
does not certify that the row basis is unimodular; for small matrices (by
default, dimension `n <= 24` and `n * deg <= 480`), the recursion stops, and
the Mulders-Storjohann triangularization is used (see
`_nmod_poly_mat_upper_triangularize_iter`).
:::
:::

::: function
int _nmod_poly_mat_hnf_diagonal_lnz(nmod_poly_struct * diag, const nmod_poly_mat_t pmat, slong wp_thres, slong iter_dim, slong iter_thres)

Same as `nmod_poly_mat_hnf_diagonal_lnz`, with the threshold of the row bases
replaced by `wp_thres` (a negative value means that the Zhou-Labahn approach is
always used for row bases), and the thresholds on `n` and on `n * deg` for the
Mulders-Storjohann base case replaced by `iter_dim` and `iter_thres` (a
negative value of `iter_thres` means that this base case is never used).

::: details
Meant for testing and tuning; for example, `iter_dim = min(n - 1, 24)` performs
one step of the recursion at the top level and uses the default thresholds
below.
:::
:::

::: function
int nmod_poly_mat_hnf_diagonal(nmod_poly_struct * diag, const nmod_poly_mat_t pmat, orientation_t orient)

Diagonal entries of the Hermite normal form for the orientation `orient` (see
`orientation_t`).

::: details
This is obtained from `nmod_poly_mat_hnf_diagonal_lnz` by transposition and/or
by reversing the order of rows and columns; see
[](algorithms/forms/triangularization#orientations).
:::
:::

## Computing weak Popov form {#weak-popov-form}

See [](nmod_poly_mat_forms#matrix-forms) for definitions.

**Size of the integers** (see [](guide/conventions/integer-sizes)): these
functions compute shifted pivots, and assume
`|shift[k]| + deg(mat) < WORD_MAX` for all `k`, where `mat` is the input
matrix (see [](nmod_poly_mat_forms#pivots)). This is enough for the whole
computation, since the shifted degree of a row never increases. However, note
that the degrees of the entries may increase, up to
`deg(mat) + max(shift) - min(shift)` (in the transformed matrix, the entry
$(i,j)$ has degree at most the `shift`-degree of row `i` minus `shift[j]`).

::: summary algorithms/forms/weak-popov :::

::: function
slong _nmod_poly_mat_weak_popov_iter_submat_rowbyrow(nmod_poly_mat_t mat, const slong * shift, nmod_poly_mat_t tsf, slong * det, slong * pivind, slong * rrp, slong rstart, slong cstart, slong rdim, slong cdim, slong early_exit_zr, orientation_t orient)

Mulders and Storjohann's weak Popov form algorithm, working row-by-row, applied
to the submatrix `mat[rstart:rstart+rdim,cstart:cstart+cdim]`, called `submat`
below.

The orientation `orient` must be among `ROW_UPPER` and `ROW_LOWER`; there is
no check that this is the case. Computes a non-ordered weak Popov form, with
zero rows not removed; possible zero rows are all grouped at the bottom of the
output matrix. Returns the rank of the submatrix `submat`, unless the
computation stopped early (see `early_exit_zr`).

- `shift`: shift for the shifted weak Popov form. The fact that the length is
  valid is not tested.
- `tsf`: if `tsf` is not `NULL`, the same unimodular left-operations applied
  to `mat` are performed on `tsf` (which must therefore have as many rows as
  `mat`, and can have an arbitrary number of columns). Setting `tsf` to the
  identity beforehand allows one to recover the unimodular transformation
  between `mat` and the computed shifted weak Popov form. `mat` cannot alias
  `tsf`.
- `det`: it can be `NULL` in which case it is ignored. Otherwise, it will be
  multiplied with the determinant of the unimodular transformation used during
  this call, which is $+1$ or $-1$.
- `pivind`: integer array, must be allocated with at least `mat->r` entries;
  its first `rank(submat)` entries will be populated with the shifted pivot
  index of the nonzero rows of the output weak Popov form (the contents of the
  other entries are unspecified).
- `rrp`: it is filled with the row rank profile of the input matrix. As input,
  `rrp` must have allocated space for at least `rank(mat)` entries (take
  `min(mat->r,mat->c)` if no better bound is known). No need to fill it with
  values. Its allocated space is left unchanged, and so are its entries beyond
  the `rank(mat)`-th one.
- `early_exit_zr`: stop the computation as soon as `early_exit_zr` zero rows
  have been found; in that case returns `-rk` (negative or zero and with `rk`
  not necessarily related to the actual rank). If not interested in early
  exit, put `mat->r` (or more). After an early exit, the first `|rk|` rows of
  `submat` are in weak Popov form, its last `early_exit_zr` rows are zero, and
  the rows between them have not been processed. The value 0 may also come from
  an early exit.
- `rstart`, `cstart`, `rdim`, `cdim`: apply the algorithm to the submatrix
  `submat` above. The left unimodular transformations are applied to the whole
  of `mat[rstart:rstart+rdim,:]`, i.e. not restricting the columns to those of
  `submat`.
- `orient`: the orientation, among `ROW_LOWER` and `ROW_UPPER`. Note that for
  `ROW_LOWER`, zero rows are put at the bottom even though they have the
  smallest possible pivot index.

Some more details concerning the submatrix:

- `mat` must have `>= rstart+rdim` rows, `>= cstart+cdim` columns;
- `shift` must have length `>= cdim`, its first `cdim` entries will be used as
  the shift;
- `tsf` must be `NULL` or a matrix with at least `rstart+rdim` rows, the
  transformation will be applied to its rows `rstart:rstart+rdim`;
- `pivind` must be allocated with at least `rdim` entries; its first
  `rank(submat)` entries will be populated with the shifted pivot index of the
  nonzero rows of the output weak Popov form, as column indices of `submat`,
  i.e. in `0..cdim-1` (pivot index `cstart + pivind[i]` in `mat`);
- `rrp` must be `NULL` or allocated with `>= rank(submat)` entries, it will
  eventually contain the row rank profile of `submat` as its first
  `rank(submat)` entries.

::: details
This implements the iterative weak Popov form algorithm by Mulders and
Storjohann ([@MS03], as in Figure 3, algorithm "RankProfile"). There presented
for the uniform shift, here straightforwardly adapted to the shifted case. See
[](algorithms/forms/weak-popov#row-by-row).
:::
:::

::: function
slong nmod_poly_mat_weak_popov_iter(nmod_poly_mat_t mat, const slong * shift, nmod_poly_mat_t tsf, slong * pivind, slong * rrp, orientation_t orient)

Transforms `mat` in place to a row-wise `shift`-weak Popov form, lower or upper
depending on `orient` (non-necessarily ordered, zero rows at the bottom), and
returns the rank of `mat`.

- `tsf`: if `tsf` is not `NULL`, the same unimodular left-operations applied
  to `mat` are performed on `tsf` (which must therefore have as many rows as
  `mat`, and can have an arbitrary number of columns). `mat` cannot alias
  `tsf`. Setting `tsf` to the identity beforehand allows one to recover the
  unimodular transformation between `mat` and the computed weak Popov form.
- `shift`: if `shift` is `NULL`, the uniform shift is used.
- `pivind`: it will eventually contain the `shift`-pivot index of the output
  `mat`. As input it must have allocated space for at least `rank(mat)+1`
  entries, except if `mat` has full row rank in which case `mat->r` entries
  suffice (so, allocating `mat->r` entries is always ok, but
  `min(mat->r,mat->c)` may not be when `mat->r > mat->c`). No need to fill it
  with values. Its allocated space is left unchanged, and so are its entries
  beyond the `(rank(mat)+1)`-th one.
- `rrp`: it must be either `NULL` or allocated with at least `rank(mat)`
  entries (no need to fill it with values). If not `NULL`, `rrp` will
  eventually contain the row rank profile of the input `mat` as its first
  `rank(mat)` entries. Its allocated space is left unchanged, and so are its
  entries beyond the `rank(mat)`-th one.
- `orient`: the orientation, among `ROW_LOWER` and `ROW_UPPER`. See
  `orientation_t`.

::: details
This is `_nmod_poly_mat_weak_popov_iter_submat_rowbyrow` applied to the whole
matrix, without early exit. See [](algorithms/forms/weak-popov).
:::
:::

::: function
slong nmod_poly_mat_ordered_weak_popov_iter(nmod_poly_mat_t mat, const slong * shift, nmod_poly_mat_t tsf, slong * pivind, slong * rrp, orientation_t orient)

Transforms `mat` in place to a row-wise, ordered `shift`-weak Popov form,
lower or upper depending on `orient` (zero rows at the bottom), and returns
the rank of `mat`. See the documentation of `nmod_poly_mat_weak_popov_iter`
for more details.
:::

## Computing Popov form from a weak Popov form {#popov-form}

See [](nmod_poly_mat_forms#matrix-forms) for definitions.

::: summary algorithms/forms/popov :::

::: function
slong nmod_poly_mat_popov_from_weak_popov(nmod_poly_mat_t mat, const slong * shift, nmod_poly_mat_t tsf, slong * pivind, orientation_t orient)

Transforms `mat`, which must be in `shift`-weak Popov form for the orientation
`orient` (no zero row for row-wise orientations, no zero column for
column-wise ones), into the `shift`-Popov form of its row space (column space,
for column-wise orientations), in place. Writing `mat = U Q` (or
`mat = Q U`), with `Q` the `shift`-Popov form and `U` unimodular, `mat`
becomes `Q = U^(-1) mat` (or `mat U^(-1)`), with the same shifted pivot
profile, and its rows (columns) are sorted by increasing pivot index. Returns
the degree of `U` (0 for a constant transformation).

- `tsf`: if not `NULL`, the same unimodular operations are applied to the rows
  (columns) of `tsf`, which must have as many rows (columns) as `mat` and
  cannot alias it.
- `shift`: may be `NULL`, for the zero shift.
- `pivind`: if not `NULL`, receives the `shift`-pivot index of the output,
  which is increasing; it must have room for $k$ entries, $k$ the number of
  rows of `mat` (of columns, for column-wise orientations).

A zero row (column), or two rows (columns) with the same pivot index, is not
detected: the input is then not in weak Popov form and the behaviour is
undefined.

::: details
When the returned value is zero, the result is one product by the inverse of a
constant matrix (see `nmod_poly_mat_mul_left_nmod_mat`). Otherwise, the rows
are reduced by simple transformations: fast when `U` has small degree,
quadratic in the degree in general. See [](algorithms/forms/popov).

**Size of the integers** (see [](guide/conventions/integer-sizes)): same as in
`nmod_poly_mat_weak_popov_iter`, see
[](nmod_poly_mat_forms#weak-popov-form).
:::
:::

::: function
slong _nmod_poly_mat_popov_from_weak_popov(nmod_poly_mat_t mat, const slong * shift, nmod_poly_mat_t tsf, const slong * pivind, const slong * pivdeg, slong max_ops, orientation_t orient)

Row-wise core of `nmod_poly_mat_popov_from_weak_popov` (`orient` is
`ROW_LOWER` or `ROW_UPPER`), with the `shift`-pivot index `pivind` and degree
`pivdeg` of `mat` given (`pivind` `NULL`: the pivot of row `i` is `mat[i,i]`,
for `k <= m` rows and `m` columns), and without sorting the rows: row `i` of
the output has pivot `pivind[i]`. If `max_ops` is nonnegative and the simple
transformations are estimated to cost more than `max_ops` coefficient
operations, returns -1 and leaves `mat` and `tsf` unchanged (when `U` is
constant, it is applied whatever `max_ops`).

::: details
See [](algorithms/forms/popov#cost) for the estimate of the cost.
:::
:::
