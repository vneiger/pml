---
title: nmod_poly_mat_utils.h
header: nmod_poly_mat_utils.h
extra-headers: nmod_poly_mat_extra
description: Basic routines for univariate polynomial matrices over nmod.
category: Univariate polynomial matrices
order: 30
---

Basic routines for univariate polynomial matrices over `nmod`.

## Windows {#windows}

::: function
void _nmod_poly_mat_window_resize_columns(nmod_poly_mat_t window, slong c)

The input `window` is some window `(r1,c1,r2,c2)` of some polynomial matrix
`mat`. This function changes it into the window `(r1,c1,r2,c2+c)` of the same
`mat`. The provided `c` can be positive or negative and must be such that the
latter window is a valid window of `mat`: `c1 <= c2+c <= mat->c`.
:::

## Unimodular matrices {#unimodular}

::: function
int nmod_poly_mat_is_unimodular(const nmod_poly_mat_t pmat)

Tests whether `pmat` is a unimodular matrix, that is, a square matrix with
determinant being a nonzero constant. Rectangular matrices are accepted as
input (and are not unimodular). The modulus must be prime. This is a
deterministic test, slow.

::: details
From dimension 15 on, the determinant is computed by
`nmod_poly_mat_determinant`. Below dimension 15, it is computed by FLINT's
`nmod_poly_mat_det` (fraction-free elimination), which is much faster on
unimodular matrices of large degree.
:::
:::

::: function
int nmod_poly_mat_is_unimodular_randomized(const nmod_poly_mat_t pmat, flint_rand_t state)

Same as `nmod_poly_mat_is_unimodular`, with a randomized test via evaluation
(not reliable for small fields).

The randomized test returns 0 only if `pmat` is not unimodular. If `pmat` is
not unimodular, it returns 1 with probability at most $(d-1)/(p-1)$, where $p$
is the modulus and $d \ge 1$ the degree of the determinant (never if the
determinant is zero).

::: details
Two random distinct points are picked, and the determinants of the evaluations
of `pmat` at these points are computed. The function returns 1 if they are
equal and nonzero, and 0 otherwise.
:::
:::

## Rank at a point {#rank-at-point}

For an $m \times n$ polynomial matrix `pmat` and an element $a$ of the base
field, the rank of the constant matrix $\mathtt{pmat}(a)$ is at most the rank
$r$ of `pmat`. It is equal to $r$ unless $a$ is a common root of all the
$r \times r$ minors of `pmat`; since a nonzero such minor has degree at most
$r \deg(\mathtt{pmat})$, this excludes at most $r \deg(\mathtt{pmat})$ points.
In particular, if the rank at some point is $\min(m, n)$, then `pmat` has full
rank.

These functions return this rank at a point, which is a cheap lower bound on
the rank of `pmat` (and is equal to it with high probability for a random point
in a large field). The evaluation at $0$ only reads the constant coefficients,
and the evaluation at an arbitrary point costs one polynomial evaluation per
entry;
then the rank of the $m \times n$ constant matrix is computed. The point $0$ is
frequently special, e.g. approximant bases are rank deficient at $0$ (note that
similarly, $1$ is frequently special: interpolant bases at geometric
progressions $1, q, q^2, q^3, \ldots$ are rank deficient at $1$), hence there
is an additional variant at the fixed point `NMOD_POLY_MAT_SOME_POINT`, which
is hopefully "more random" (its result is deterministic; no randomness is
involved).

::: macro
NMOD_POLY_MAT_SOME_POINT

Fixed evaluation point used by `nmod_poly_mat_rank_at_some_point`, reduced
modulo the modulus. This is `UWORD(0x9e3779b97f4a7943)`, the largest prime $c$
below the 64-bit golden ratio constant (the integer part of $2^{64} / \phi$)
such that $(c-1)/2$ is also prime. Thus, for a prime modulus, it is $0$ only
modulo $c$, and $1$ only modulo $2$ and $(c-1)/2$; otherwise it is only meant
to be an arbitrary-looking point.
:::

::: function
slong nmod_poly_mat_rank_at_point(const nmod_poly_mat_t pmat, ulong pt)

Returns the rank of `pmat` evaluated at `pt`, which must be reduced modulo
`pmat->modulus`.
:::

::: function
slong nmod_poly_mat_rank_at_zero(const nmod_poly_mat_t pmat)

Returns the rank of `pmat` evaluated at $0$, i.e. the rank of its constant
coefficient.
:::

::: function
slong nmod_poly_mat_rank_at_some_point(const nmod_poly_mat_t pmat)

Returns the rank of `pmat` evaluated at `NMOD_POLY_MAT_SOME_POINT` (reduced
modulo `pmat->modulus`).
:::

## Rotate, permute by sorting {#rotate-sort}

::: function
void _nmod_poly_mat_rotate_rows_downward(nmod_poly_mat_t mat, slong * vec, slong i, slong j)

Rotates rows of `mat` from `i` to `j` (requirement: `0 <= i <= j < mat->r`) and
applies the corresponding transformation to `vec` (requirement: `j <
len(vec)`). If `i == j`, then nothing happens. `vec` can be `NULL`, in case it
is omitted. More precisely, this performs simultaneously:

```
mat[i,:]     <--    mat[j,:]
mat[i+1,:]   <--    mat[i,:]
mat[i+2,:]   <--    mat[i+1,:]
   ...       <--       ...
mat[j-1,:]   <--    mat[j-2,:]
mat[j,:]     <--    mat[j-1,:]
```

as well as

```
vec[i]     <--    vec[j]
vec[i+1]   <--    vec[i]
vec[i+2]   <--    vec[i+1]
  ...      <--      ...
vec[j-1]   <--    vec[j-2]
vec[j]     <--    vec[j-1]
```
:::

::: function
void _nmod_poly_mat_rotate_rows_upward(nmod_poly_mat_t mat, slong * vec, slong i, slong j)

Rotates rows of `mat` from `i` to `j` (requirement: `0 <= i <= j < mat->r`) and
applies the corresponding transformation to `vec` (requirement: `j <
len(vec)`). If `i == j`, then nothing happens. `vec` can be `NULL`, in case it
is omitted. More precisely, this performs simultaneously:

```
mat[i,:]     <--    mat[i+1,:]
mat[i+1,:]   <--    mat[i+2,:]
mat[i+2,:]   <--       ...
   ...       <--    mat[j-1,:]
mat[j-1,:]   <--    mat[j,:]
mat[j,:]     <--    mat[i,:]
```

as well as

```
vec[i]     <--    vec[i+1]
vec[i+1]   <--    vec[i+2]
vec[i+2]   <--      ...
  ...      <--    vec[j-1]
vec[j-1]   <--    vec[j]
vec[j]     <--    vec[i]
```
:::

::: function
void _nmod_poly_mat_permute_rows_by_sorting_vec(nmod_poly_mat_t mat, slong r, slong * vec, slong * perm)

Permutes the first `r` rows of `mat` according to the sorting of `vec`:

- `mat` is the input matrix;
- `r` is an integer between `0` and `mat->r`;
- `vec` has at least `r` entries (signed integers);
- `perm` must be allocated with at least `mat->r` entries (no need to fill it
  with values).

This finds the unique permutation which stable-sorts `vec[0:r]` into
non-decreasing order, records this permutation in `perm[0:r]`, and applies it
both to `vec` and to the first `r` rows of `mat` (the out-`vec[i]` is the
in-`vec[perm[i]]`, the out-`mat[i,:]` is the in-`mat[perm[i],:]`). The entries
`perm[r:mat->r]` are filled with iota (`perm[i] = i`), to ensure that `perm`
actually represents the used row permutation on the whole set of rows.

::: details
Example uses:

- weak Popov to ordered weak Popov: `vec` is the $s$-pivot index of `mat` in
  $s$-weak Popov form with `r` nonzero rows; then this puts `mat` in
  $s$-ordered weak Popov form and ensures that `vec` is updated accordingly;
  also, the output `perm` can be used to apply the corresponding row
  permutation to another matrix with as many rows as `mat` (e.g. some
  unimodular transformation);
- step in weak Popov to Popov: `vec` is the $s$-pivot degree of `mat` in
  $s$-weak Popov form with `r` nonzero rows; then this arranges the $s$-pivot
  degree in nondecreasing order, and the relative position of rows with
  identical $s$-pivot degree is preserved.
:::
:::

::: function
void _nmod_poly_mat_permute_columns_by_sorting_vec(nmod_poly_mat_t mat, slong r, slong * vec, slong * perm)

Same as `_nmod_poly_mat_permute_rows_by_sorting_vec`, for the first `r` columns
of `mat`; here `r` is an integer between `0` and `mat->c`, and `perm` must be
allocated with at least `mat->c` entries.
:::

## Swap, permute {#swap-permute}

These functions allow one to swap or permute the rows or the columns of a given
polynomial matrix.

::: function
void nmod_poly_mat_swap_rows(nmod_poly_mat_t mat, slong * perm, slong r, slong s)

Swap two rows of a polynomial matrix. It is assumed that `r` and `s` are valid
row indices for `mat` (this is not checked). The case of equality `r==s` is
allowed. This swaps the polynomial entries of these rows, without copying their
coefficients. If `perm` is not `NULL`, it should be an array for which `r` and
`s` are valid indices; then the corresponding elements of this array will be
swapped.
:::

::: function
void nmod_poly_mat_invert_rows(nmod_poly_mat_t mat, slong * perm)

Invert rows of a polynomial matrix. If `mat` has $m$ rows, then its row $0$ is
swapped with its row $m-1$, its row $1$ is swapped with its row $m-2$, etc. If
`perm` is not `NULL`, it should be an array of length $m$; the elements of this
array will be inverted accordingly.
:::

::: function
void nmod_poly_mat_swap_columns(nmod_poly_mat_t mat, slong * perm, slong r, slong s)

Swap two columns of a polynomial matrix. It is assumed that `r` and `s` are
valid column indices for `mat` (this is not checked). The case of equality
`r==s` is allowed. This swaps the polynomial entries of these columns, without
copying their coefficients. If `perm` is not `NULL`, it should be an array for
which `r` and `s` are valid indices; then the corresponding elements of this
array will be swapped.
:::

::: function
void nmod_poly_mat_invert_columns(nmod_poly_mat_t mat, slong * perm)

Invert columns of a polynomial matrix. If `mat` has $n$ columns, then its
column $0$ is swapped with its column $n-1$, its column $1$ is swapped with its
column $n-2$, etc. If `perm` is not `NULL`, it should be an array of length
$n$; the elements of this array will be inverted accordingly.
:::

::: function
void nmod_poly_mat_permute_rows(nmod_poly_mat_t mat, const slong * perm_act, slong * perm_store)

Permute rows of a polynomial matrix `mat` according to `perm_act`, and
propagate the action on `perm_store`. Namely, performs for each appropriate
index `i`, the operations `perm_store[i] <- perm_store[perm_act[i]]` and
`rows[i] <- rows[perm_act[i]]`.

`perm_act` must be a permutation of `0,...,mat->r-1`. `perm_store` can be
`NULL`, in which case it is ignored; otherwise it must have length `mat->r` and
cannot alias `perm_act`.
:::

::: function
void nmod_poly_mat_permute_columns(nmod_poly_mat_t mat, const slong * perm_act, slong * perm_store)

Permute columns of a polynomial matrix `mat` according to `perm_act`, and
propagate the action on `perm_store`. Namely, performs for each appropriate
index `i` and `j`, the operations `perm_store[j] <- perm_store[perm_act[j]]`
and `rows[i][j] <- rows[i][perm_act[j]]`.

`perm_act` must be a permutation of `0,...,mat->c-1`. `perm_store` can be
`NULL`, in which case it is ignored; otherwise it must have length `mat->c` and
cannot alias `perm_act`.
:::

## Shifts (multiplication by powers of the variable) {#shifts}

Left and right shift operations ($X$ is the variable):

- left shift by $n$ means multiplication by $X^n$;
- right shift by $n$ means division by $X^n$;
- the shift $n$ has to be nonnegative in both cases.

In all the following functions, the output parameter (`c` or `res`) may alias
the corresponding input parameters (`a` and `b`, or `pmat`).

::: function
void nmod_poly_mat_add_shift_left(nmod_poly_mat_t c, const nmod_poly_mat_t a, const nmod_poly_mat_t b, slong k)

Computes `c = a + x^k b`, for polynomial matrices `a`, `b`, `c` with the same
dimensions and modulus, and `k` nonnegative (assumed, not checked). The output
parameter `c` may alias `a` and/or `b`.

::: details
For entries such that `length(a) <= k`, there is no addition: the coefficients
of `b` are copied into the coefficients of degree `k` and more of `c` (this is
the typical use, for building a polynomial matrix chunk by chunk as in $x$-adic
lifting or Newton iteration, with `c` aliasing `a`). In that case, when `c`
aliases `a`, the cost per entry is linear in `k - length(a) + length(b)`,
instead of `k + length(b)` for a left shift followed by an addition.
:::
:::

::: function
void nmod_poly_mat_sub_shift_left(nmod_poly_mat_t c, const nmod_poly_mat_t a, const nmod_poly_mat_t b, slong k)

Computes `c = a - x^k b`; same as `nmod_poly_mat_add_shift_left` otherwise (for
entries such that `length(a) <= k`, the opposites of the coefficients of `b`
are copied).
:::

::: function
void nmod_poly_mat_shift_right_trunc(nmod_poly_mat_t res, const nmod_poly_mat_t pmat, slong k, slong len)

Computes `res = (pmat div x^k) mod x^len`. The output parameter `res` must have
the same dimensions as `pmat`, and may alias it. The integer `k` is assumed
nonnegative (not checked); if `len` is nonpositive, `res` is zero.
:::

## Reverse {#reverse}

The reverse, sometimes called mirror, of a polynomial is the operation of
reversing the order of its coefficients. This is usually either done with
respect to the degree of that polynomial, or more generally with respect to
some specified bound. The reverse of a polynomial matrix is defined
analogously, with either the degree of the matrix or a specified bound. We also
consider row-wise and column-wise variants, in which such a bound is specified
for each row, or for each column.

Explicitly, for a polynomial `f` of degree `d` with coefficients `f[i]`, and
for a given nonnegative integer bound `hi`, the reverse of `f` with respect to
`hi` is the polynomial of degree at most `hi` whose coefficients are `f[hi]`,
`f[hi-1]`, ..., `f[0]`. This definition can be extended for negative `hi` by
considering that this reverse polynomial is zero.

In the functions below, when there is an output parameter `rmat`, it must have
the same dimensions as the input parameter `pmat`, and it may alias it.

**Size of the integers** (see [](guide/conventions/integer-sizes)): the bounds
`hi` are assumed to be less than `WORD_MAX` (the computation uses `hi + 1`).
Note also that the output entries have length up to `hi + 1` (or up to `order`,
for the truncated version), and memory is allocated accordingly.

::: function
void nmod_poly_mat_reverse(nmod_poly_mat_t rmat, const nmod_poly_mat_t pmat, slong hi)

Computes the matrix reverse `rmat` of a polynomial matrix `pmat`, with respect
to a bound `hi` (see [](nmod_poly_mat_utils#reverse) for more details).
:::

::: function
void nmod_poly_mat_reverse_degree(nmod_poly_mat_t rmat, const nmod_poly_mat_t pmat)

Computes the matrix reverse `rmat` of a polynomial matrix `pmat`, with respect
to the degree of `pmat` (see [](nmod_poly_mat_utils#reverse) for more details).
:::

::: function
void nmod_poly_mat_reverse_rowwise(nmod_poly_mat_t rmat, const nmod_poly_mat_t pmat, const slong * hi)

Computes the matrix reverse `rmat` of a polynomial matrix `pmat`, with respect
to a list of bounds `hi` for each row (see [](nmod_poly_mat_utils#reverse) for
more details). The length of `hi` must be the number of rows of `pmat`.
:::

::: function
void nmod_poly_mat_reverse_columnwise(nmod_poly_mat_t rmat, const nmod_poly_mat_t pmat, const slong * hi)

Computes the matrix reverse `rmat` of a polynomial matrix `pmat`, with respect
to a list of bounds `hi` for each column (see [](nmod_poly_mat_utils#reverse)
for more details). The length of `hi` must be the number of columns of `pmat`.
:::

::: function
void nmod_poly_mat_reverse_trunc(nmod_poly_mat_t rmat, const nmod_poly_mat_t pmat, const slong * rhi, const slong * chi, slong order)

General version: the entry `(i,j)` of `rmat` is the reverse of the entry
`(i,j)` of `pmat` with respect to the bound `rhi[i] + chi[j]`, truncated at
order `order`, that is, its coefficient of degree `k` is the coefficient of
degree `rhi[i] + chi[j] - k` of the entry `(i,j)` of `pmat`, for `0 <= k <=
rhi[i] + chi[j]` and `k < order` (no truncation if `order` is negative; the
entry is zero if the bound is negative or if `order` is zero). Either of `rhi`
and `chi` may be `NULL`, meaning all zero. The sums `rhi[i] + chi[j]` are
assumed to be computed without overflow and to be less than `WORD_MAX` (see
[](nmod_poly_mat_utils#reverse)).

::: details
**Shifted reversal.** For a shift $s$ (on the columns) and $d = \rdeg_s(P)$,
where $P$ is the matrix `pmat`, taking $d$ for `rhi` and $-s$ for `chi` gives
$x^d P(1/x) x^{-s}$ (with $x^d$ and $x^{-s}$ the diagonal matrices of the
corresponding powers of $x$), a polynomial matrix whose constant coefficient is
the $s$-leading matrix of $P$. Truncating it at some order gives the expansion
of $P$ "at infinity" up to that order.
:::
:::

## Generation of random matrices with degree bounds {#random-degree}

Functions for generating a random polynomial matrix of given dimensions and
degree; the degree bound can either be a list of bounds for the degree of each
row (respectively, of each column), or a matrix of bounds. These bounds are
given as lengths, i.e. strict bounds on the degrees; they must be nonnegative.

::: function
void nmod_poly_mat_rand_row_degree(nmod_poly_mat_t mat, flint_rand_t state, const slong * rlen)

Fills polynomial matrix `mat` with random dense polynomial entries such that
`mat[i,j]` has length up to `rlen[i]` for all `i`. Assumes `rlen` has the right
length, i.e. the number of rows of `mat`.
:::

::: function
void nmod_poly_mat_rand_column_degree(nmod_poly_mat_t mat, flint_rand_t state, const slong * clen)

Fills polynomial matrix `mat` with random dense polynomial entries such that
`mat[i,j]` has length up to `clen[j]` for all `j`. Assumes `clen` has the right
length, i.e. the number of columns of `mat`.
:::

::: function
void nmod_poly_mat_rand_degree_matrix(nmod_poly_mat_t mat, flint_rand_t state, const fmpz_mat_t lenmat)

Fills polynomial matrix `mat` with random dense polynomial entries such that
`mat[i,j]` has length up to `lenmat[i,j]` for all `i,j`. Assumes `lenmat` has
the right number of rows and columns (i.e. the same as those of `mat`).
:::

## Generation of random matrices with specific forms {#random-form}

Functions for generating a random polynomial matrix in Popov form, with shifted
variants and with choice of row/column orientation (for the moment, `ROW_LOWER`
and `COL_UPPER` only).

For definitions of pivot profiles, pivot indices and pivot degrees, see
[](nmod_poly_mat_forms#pivots) and [](nmod_poly_mat_forms#matrix-forms).

**Size of the integers** (see [](guide/conventions/integer-sizes)): the random
Popov form functions compute degree constraints `pivdeg[i] + shift[pivind[i]] -
shift[j]` (minus one, for some entries), and assume `max(pivdeg) + max(shift)
<= WORD_MAX` and `max(pivdeg) + max(shift) - min(shift) < WORD_MAX`; for
example, both hold if all entries of `pivdeg` and all `|shift[j]|` are at most
`WORD_MAX / 4`. Note that the output entries may have degree up to
`max(pivdeg) + max(shift) - min(shift)`, and memory is allocated accordingly.

::: function
void _nmod_poly_mat_rand_popov_row_lower(nmod_poly_mat_t mat, flint_rand_t state, const slong * pivind, const slong * pivdeg, const slong * shift)

Fills polynomial matrix `mat` with random dense polynomial entries such that
`mat` is in `shift`-Popov form row-wise, with `shift`-pivot profile specified
by `pivind` and `pivdeg`. If $m$ and $n$ are the number of rows and columns of
`mat`, the input must satisfy $m \le n$, the length of `pivind` and `pivdeg`
must be $m$, `pivind` must consist of increasing integers between $0$ and
$n-1$, `pivdeg` must be nonnegative, `shift` must have length $n$.
:::

::: function
void _nmod_poly_mat_rand_popov_col_upper(nmod_poly_mat_t mat, flint_rand_t state, const slong * pivind, const slong * pivdeg, const slong * shift)

Fills polynomial matrix `mat` with random dense polynomial entries such that
`mat` is in `shift`-Popov form column-wise, with `shift`-pivot profile
specified by `pivind` and `pivdeg`. If $m$ and $n$ are the number of rows and
columns of `mat`, the input must satisfy $n \le m$, the length of `pivind` and
`pivdeg` must be $n$, `pivind` must consist of increasing integers between $0$
and $m-1$, `pivdeg` must be nonnegative, `shift` must have length $m$.
:::

::: function
void nmod_poly_mat_rand_popov(nmod_poly_mat_t mat, flint_rand_t state, const slong * pivind, const slong * pivdeg, const slong * shift, orientation_t orient)

Fills polynomial matrix `mat` with random dense polynomial entries such that
`mat` is in `shift`-Popov form, with `shift`-pivot profile specified by
`pivind` and `pivdeg`; the orientation is specified by the input `orient`. The
input requirements depend on the orientation, see the documentation of
`_nmod_poly_mat_rand_popov_row_lower` or `_nmod_poly_mat_rand_popov_col_upper`.
Here `shift` can be `NULL` (equivalent to `[0,...,0]`), and `pivind` can be
`NULL`, which means the pivot indices of a generic matrix for this shift. For
an $m \times n$ matrix, row-wise, these are the indices of the $m$ columns with
the largest shifts, the rightmost ones among columns with equal shifts (thus
the last $m$ columns if `shift` is `NULL`); column-wise, the same with rows,
the bottommost ones among rows with equal shifts. If `mat` is square, these are
$0, 1, 2, \ldots$, the only possible pivot indices.

The orientations `ROW_UPPER` and `COL_LOWER` are not implemented: an exception
is raised.
:::

## Set from matrix polynomial {#set-from-mat-poly}

Provides `set` from a `nmod_mat_poly_t`.

Two main representations are used for polynomial matrices:

- a polynomial matrix stored as a matrix with polynomial entries, that is, of
  type `nmod_poly_mat_t`;
- a polynomial matrix stored as a polynomial with matrix coefficients, that is,
  of type `nmod_mat_poly_t`.

In the latter representation, the array of matrices has length `degree(mat)+1`;
in particular, the zero matrix may be represented by an array of length 0.

The following functions perform conversions from the second type to the first
one, with two variants: either the degree is deduced from the input, or a
user-provided truncation order is used.

::: function
void nmod_poly_mat_set_trunc_from_mat_poly(nmod_poly_mat_t pmat, const nmod_mat_poly_t matp, slong order)

Set from polynomial with matrix coefficients `matp`, truncated at the specified
`order` (a nonnegative integer). `pmat` must be already initialized with the
dimensions and modulus of `matp`.

::: details
This is the transposition of the conversion in the other direction
(`nmod_mat_poly_set_trunc_from_poly_mat`), so it runs on the same blocked
kernels. The two sides are exchanged, and with them their alignments: here the
source rows (the coefficients of `matp`) are the 64-byte aligned ones and the
destination rows (the coefficient arrays of the entries of `pmat`) are whatever
`flint_realloc` returned, which is why this direction does not pick the same
default kernel as the other one. Below 512 words (rows times columns times
order), a naive loop is used.

**Default kernel.** The widest one available while the data is small, the
4-wide one above that. The destination rows here are the coefficient arrays of
`nmod_poly` entries, 16-byte aligned at best, so a 64-byte store straddles two
cache lines every single time whereas a 32-byte one does so only half the time.
While the working set is in cache both halves of such a store are there too and
the split costs next to nothing, so the wider kernel wins on its lower
instruction count; once the data no longer fits, those split stores compete for
the same store buffers and line fills as the misses, and the narrower kernel
wins. The threshold is `PML_SETFROM_MAT_POLY_WIDE_BYTES`, 1 MB by default; it
is flat between about 256 KB and 4 MB.

**Default schedule.** Always sweep the destination rows, that is, write each
output polynomial from its constant coefficient upwards. This direction does
not need the target test that is made for the other one, and for the same
reason: what one wants is the *aligned* side of the transposition to be the
scattered one. Here that side is the source, so scattering the loads and
sweeping the stores is right everywhere, and on Apple silicon it is what the
128-byte cache line asks for anyway. Measured on Zen 4 the other schedule is
20% to 80% slower over the same grid.
:::
:::

::: function
void nmod_poly_mat_set_from_mat_poly(nmod_poly_mat_t pmat, const nmod_mat_poly_t matp)

Set from polynomial with matrix coefficients `matp`. `pmat` must be already
initialized with the dimensions and modulus of `matp`.
:::

## Linearization by blocks of columns or rows {#linearization}

Let `pmat` be an $m \times n$ polynomial matrix.

**Columns.** Let `orders` be an array of $n$ nonnegative integers $d_b$
(`orders[b]`), and let $D = d_0 + \cdots + d_{n-1}$ and $D_b = d_0 + \cdots +
d_{b-1}$. The *column linearization* of `pmat` with respect to `orders` is the
$m \times D$ constant matrix `cmat` whose block of columns $D_b, \ldots, D_b +
d_b - 1$ holds the coefficients of degree $0, \ldots, d_b - 1$ of column $b$ of
`pmat`: $\mathtt{cmat}[i, D_b + k]$ is the coefficient of degree $k$ of
$\mathtt{pmat}[i, b]$, for $0 \le i < m$ and $0 \le k < d_b$.

**Rows.** Likewise, with `orders` an array of $m$ nonnegative integers $d_a$
(`orders[a]`), $D = d_0 + \cdots + d_{m-1}$ and $D_a = d_0 + \cdots + d_{a-1}$,
the *row linearization* of `pmat` is the $D \times n$ constant matrix `cmat`
such that $\mathtt{cmat}[D_a + k, j]$ is the coefficient of degree $k$ of
$\mathtt{pmat}[a, j]$, for $0 \le k < d_a$ and $0 \le j < n$.

In both cases, coefficients of degree $d_b$ (resp. $d_a$) or more are ignored,
missing ones are zero, and a zero order gives an empty block. The
`polynomialize` functions are the inverses: column $b$ (resp. row $a$) of the
polynomial matrix they compute has degree less than $d_b$ (resp. $d_a$).

**Products by a constant matrix.** For a constant matrix $A$ with $m$ columns,
the column linearization of $A \cdot \mathtt{pmat}$ is $A \cdot \mathtt{cmat}$;
for a constant matrix $B$ with $n$ rows, the row linearization of
$\mathtt{pmat} \cdot B$ is $\mathtt{cmat} \cdot B$ (see
`nmod_poly_mat_mul_left_nmod_mat` and `nmod_poly_mat_mul_right_nmod_mat`).

The orders are assumed to be nonnegative, and `cmat` to have the dimensions
above (not checked). Either matrix may be a window.

::: function
void nmod_poly_mat_linearize_columns(nmod_mat_t cmat, const nmod_poly_mat_t pmat, const slong * orders)

Sets `cmat` to the column linearization of `pmat` with respect to `orders`, of
length `pmat->c` (see [](nmod_poly_mat_utils#linearization)). All entries of
`cmat` are written: it needs no zero initialization.

::: details
There is one contiguous copy per entry of `pmat`.
:::
:::

::: function
void nmod_poly_mat_polynomialize_columns(nmod_poly_mat_t pmat, const nmod_mat_t cmat, const slong * orders)

Inverse of `nmod_poly_mat_linearize_columns`: sets `pmat` to the polynomial
matrix whose entry $(i, b)$ is the sum of $\mathtt{cmat}[i, D_b + k] \, x^k$
for $0 \le k < d_b$ (see [](nmod_poly_mat_utils#linearization)).
:::

::: function
void nmod_poly_mat_linearize_rows(nmod_mat_t cmat, const nmod_poly_mat_t pmat, const slong * orders)

Sets `cmat` to the row linearization of `pmat` with respect to `orders`, of
length `pmat->r` (see [](nmod_poly_mat_utils#linearization)). All entries of
`cmat` are written: it needs no zero initialization.

::: details
For each row $a$ of `pmat`, there is one transposition between the $d_a \times
n$ block of `cmat` and the coefficient arrays of the $n$ entries of that row.
This uses the same kernels as the conversions between `nmod_poly_mat_t` and
`nmod_mat_poly_t`, which do the same transpositions.
:::
:::

::: function
void nmod_poly_mat_polynomialize_rows(nmod_poly_mat_t pmat, const nmod_mat_t cmat, const slong * orders)

Inverse of `nmod_poly_mat_linearize_rows`: sets `pmat` to the polynomial matrix
whose entry $(a, j)$ is the sum of $\mathtt{cmat}[D_a + k, j] \, x^k$ for $0
\le k < d_a$ (see [](nmod_poly_mat_utils#linearization)).

::: details
This uses transpositions, as `nmod_poly_mat_linearize_rows`.
:::
:::

## Expansion in $x^d$-adic form by blocks of columns or rows {#expansion}

This is the analogue of the linearization (see
[](nmod_poly_mat_utils#linearization)) where the pieces are polynomials of
degree less than $d$ instead of constants; $d = 1$ gives the linearization,
with constant polynomials as entries.

Let `pmat` be an $m \times n$ polynomial matrix and $d$ a positive integer.

**Columns.** Let `orders` be an array of $n$ nonnegative integers, and let $e_b
= \lceil \mathtt{orders}[b] / d \rceil$, $E = e_0 + \cdots + e_{n-1}$ and $E_b
= e_0 + \cdots + e_{b-1}$. The *$x^d$-adic expansion* of `pmat` by blocks of
columns with respect to `orders` is the $m \times E$ polynomial matrix `epmat`
such that

$$ \mathtt{epmat}[i, E_b + k]
   = (\mathtt{pmat}[i, b] \operatorname{div} x^{kd})
     \bmod x^{\min(d,\, \mathtt{orders}[b] - kd)}, $$

for $0 \le i < m$ and $0 \le k < e_b$; thus $\mathtt{pmat}[i, b] \bmod
x^{\mathtt{orders}[b]}$ is the sum of the $\mathtt{epmat}[i, E_b + k] \,
x^{kd}$ for $0 \le k < e_b$.

**Rows.** Likewise, with `orders` an array of $m$ nonnegative integers, $e_a =
\lceil \mathtt{orders}[a] / d \rceil$, $E = e_0 + \cdots + e_{m-1}$ and $E_a =
e_0 + \cdots + e_{a-1}$, the expansion by blocks of rows is the $E \times n$
polynomial matrix `epmat` such that

$$ \mathtt{epmat}[E_a + k, j]
   = (\mathtt{pmat}[a, j] \operatorname{div} x^{kd})
     \bmod x^{\min(d,\, \mathtt{orders}[a] - kd)}, $$

for $0 \le k < e_a$ and $0 \le j < n$.

The `compress` functions go back: they set $\mathtt{pmat}[i, b]$ to the sum of
the $\mathtt{epmat}[i, E_b + k] \, x^{kd}$ for $0 \le k < e_b$ (resp.
$\mathtt{pmat}[a, j]$ to the sum of the $\mathtt{epmat}[E_a + k, j] \,
x^{kd}$), without truncation. The entries of `epmat` may have degree $d$ or
more, the overlapping parts being added. For example, if column $b$ of `pmat`
has degree less than $\mathtt{orders}[b]$ for each $b$ and `epmat` is its
expansion by blocks of columns, then compressing $A \cdot \mathtt{epmat}$ gives
$A \cdot \mathtt{pmat}$, for any polynomial matrix $A$ with $m$ columns
(likewise, by blocks of rows, compressing $\mathtt{epmat} \cdot B$ gives
$\mathtt{pmat} \cdot B$).

The orders are assumed to be nonnegative, $d$ positive, and `epmat` to have the
dimensions above (not checked). `epmat` must not alias `pmat`; either may be a
window.

::: function
void nmod_poly_mat_expand_columns(nmod_poly_mat_t epmat, const nmod_poly_mat_t pmat, const slong * orders, slong d)

Sets `epmat` to the $x^d$-adic expansion of `pmat` by blocks of columns, with
respect to `orders`, of length `pmat->c` (see
[](nmod_poly_mat_utils#expansion)).
:::

::: function
void nmod_poly_mat_compress_columns(nmod_poly_mat_t pmat, const nmod_poly_mat_t epmat, const slong * orders, slong d)

Sets $\mathtt{pmat}[i, b]$ to the sum of the $\mathtt{epmat}[i, E_b + k] \,
x^{kd}$ for $0 \le k < e_b$ (see [](nmod_poly_mat_utils#expansion)): the
inverse of `nmod_poly_mat_expand_columns` on its outputs.
:::

::: function
void nmod_poly_mat_expand_rows(nmod_poly_mat_t epmat, const nmod_poly_mat_t pmat, const slong * orders, slong d)

Sets `epmat` to the $x^d$-adic expansion of `pmat` by blocks of rows, with
respect to `orders`, of length `pmat->r` (see
[](nmod_poly_mat_utils#expansion)).
:::

::: function
void nmod_poly_mat_compress_rows(nmod_poly_mat_t pmat, const nmod_poly_mat_t epmat, const slong * orders, slong d)

Sets $\mathtt{pmat}[a, j]$ to the sum of the $\mathtt{epmat}[E_a + k, j] \,
x^{kd}$ for $0 \le k < e_a$ (see [](nmod_poly_mat_utils#expansion)): the
inverse of `nmod_poly_mat_expand_rows` on its outputs.
:::
