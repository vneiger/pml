---
title: Echelon and Hermite forms
summary: Pivoting strategies and transformations for echelon forms and Hermite normal forms, in the style of Rosser, Bradley, Kannan-Bachem, and Mulders-Storjohann, with their degree growth and the rank profiles they provide.
order: 30
---

This page describes the algorithms behind the functions of
[](nmod_poly_mat_forms#echelon-forms) and of
[](nmod_poly_mat_forms#hermite-form). For all of them:

- they are named after, and inspired by, algorithms of Rosser [@Ros1952],
  Bradley [@Bra1971], Kannan and Bachem [@KB1979] for integer matrices, and of
  Mulders and Storjohann [@MS03] for polynomial matrices;
- they compute upper forms, row-wise;
- the computation is in place;
- concerning the transformation: if `tsf` is `NULL`, the transformation is not
  computed at all (which saves computation time); otherwise, the transformation
  is accumulated into `tsf`.

The matrix is denoted by $A$ (`mat` in the code), it is $m \times n$, and
$A_{i:m,j}$ stands for the entries $A_{i,j}, \ldots, A_{m-1,j}$ of column $j$.
For the diagonal of the Hermite form of a square matrix, without computing the
Hermite form itself, see [](algorithms/forms/triangularization).

## Transformations {#transformations}

Two potential new pivots have been found in the same column, i.e. entries
$A_{i_1,j}$ and $A_{i_2,j}$ which are both nonzero, and all entries
$A_{i_1,j'}$ and $A_{i_2,j'}$ for $j' < j$ are zero (pivots in the previous
columns have been found and none of them is in row $i_1$ or $i_2$). Two kinds
of transformations are used to solve this collision.

### Atomic transformation {#atomic}

Suppose $\deg(A_{i_1,j}) \ge \deg(A_{i_2,j})$. Then, $A_{i_2,j}$ is used to
kill the leading term of $A_{i_1,j}$, and the corresponding transformation is
applied to the whole row $i_1$: this is a "simple transformation of the first
kind" (terminology from [@MS03])

$$ A_{i_1,*} \leftarrow A_{i_1,*} + c\, x^e A_{i_2,*}, $$

where $c$ is the opposite of the quotient of the leading coefficient of
$A_{i_1,j}$ by that of $A_{i_2,j}$, and $e = \deg(A_{i_1,j}) -
\deg(A_{i_2,j})$.

Complexity (field operations): $\sum_{j \le j' < n} (\deg(A_{i_2,j'}) + 1) \le
(n-j) (\rdeg(A_{i_2,*}) + 1)$; and for `tsf`, the same sum over the entries of
its whole row $i_2$.

### Complete xgcd transformation {#xgcd}

Let $g = u A_{i_1,j} + v A_{i_2,j}$ be the gcd of the two entries. The complete
xgcd transformation between them is the following unimodular transformation on
rows $i_1$ and $i_2$:

$$ \begin{bmatrix} A_{i_1,*} \\ A_{i_2,*} \end{bmatrix} \leftarrow
   \begin{bmatrix} u & v \\ -A_{i_2,j}/g & A_{i_1,j}/g \end{bmatrix}
   \begin{bmatrix} A_{i_1,*} \\ A_{i_2,*} \end{bmatrix}, $$

which puts $g$ at $(i_1,j)$ and a zero at $(i_2,j)$.

Complexity, with $d$ the maximum of the degrees of the two entries and
$\mathsf{M}(\cdot)$ standing for the cost of polynomial multiplication in a
given degree:

- the xgcd: about $\mathsf{M}(d) \log(d)$; dividing these entries by the gcd:
  bounded by $\mathsf{M}(d)$;
- the products: $\sum_{j < j' < n} (\mathsf{M}(d + \deg(A_{i_1,j'})) +
  \mathsf{M}(d + \deg(A_{i_2,j'}))) \le (n-j-1) \mathsf{M}(\rdeg(A_{i_1,*}) +
  \rdeg(A_{i_2,*}))$; and for `tsf`, the same sum over the entries of its whole
  rows $i_1$ and $i_2$.

## Normalization {#normalization}

The function `_normalize_uref` normalizes an upper row echelon form into the
Hermite normal form. For each pivot $(i,j)$, from the first row to the last
one, row $i$ is multiplied by a constant to make the pivot monic, and the
entries above the pivot are reduced: for $i' < i$, with the division with
remainder $A_{i',j} = q A_{i,j} + r$,

$$ A_{i',*} \leftarrow A_{i',*} - q A_{i,*}. $$

Complexity of making the pivot monic: zero if it is already monic, otherwise
$\sum_{j \le j' < n} \deg(A_{i,j'}) \le (n-j) \rdeg(A_{i,*})$; and for `tsf`,
the same sum over the entries of its whole row $i$.

Complexity of the reduction of one entry: zero if $\deg(A_{i',j}) <
\deg(A_{i,j})$; otherwise, with $\delta = \deg(A_{i',j}) - \deg(A_{i,j})$:
$\mathsf{M}(\deg(A_{i,j}))$ for the division, and

$$ \sum_{j < j' < n} \mathsf{M}(\delta + \deg(A_{i,j'}))
   \le (n-j-1) \mathsf{M}(\delta + \rdeg(A_{i,*})); $$

and for `tsf`, the same sum over the entries of its whole row $i$.

## Rosser's algorithm {#rosser}

Functions: `nmod_poly_mat_uref_maxdeg_atomic` (echelon form),
`nmod_poly_mat_hnf_ur_maxdeg_atomic` (Hermite form).

**Idea.** Proceed column by column. When looking for the $i$-th pivot (in
column $j \ge i$), look at the entries $A_{i:m,j}$, and kill the leading term
of largest degree by using the second largest degree (using the [atomic
transformation](#atomic)); continue in the same column until all entries in
$A_{i:m,j}$ except one are zero; swap rows to put the nonzero one at $(i,j)$.
This yields an upper echelon form of the matrix, it remains to reduce the
off-"diagonal" entries.

In short:

- pivoting strategy: maximum degree. A collision is formed by the first two
  entries of largest degrees in the column, and the smaller one is used to
  reduce the larger one;
- transformations for handling pivot collisions: atomic transformations;
- guarantee: the unimodular transformation has determinant $+1$ or $-1$ (before
  the normalization). One could easily say which one, following the number of
  row swaps, so this can be directly used for computing determinants of square
  matrices.

Typically offers good control of the degree growth, both in the matrix and the
transformation.

Provides the column rank profile. Does not provide the row rank profile (or the
matrix rank profile). Notice that e.g. the largest degree row, be it in the row
rank profile or not, may be killed if it is a $c x^e$ multiple of the second
largest one. Explicit example of algorithm steps, in columns $j = 0$, $0$, and
$1$:

$$ \begin{bmatrix} 1 & 1 & 1 \\ x^2 & x & 0 \\ x & 1 & 0 \end{bmatrix} \to
   \begin{bmatrix} 1 & 1 & 1 \\ 0 & 0 & 0 \\ x & 1 & 0 \end{bmatrix} \to
   \begin{bmatrix} 1 & 1 & 1 \\ 0 & 0 & 0 \\ 0 & 1-x & -x \end{bmatrix} \to
   \begin{bmatrix} 1 & 1 & 1 \\ 0 & 1-x & -x \\ 0 & 0 & 0 \end{bmatrix}. $$

When putting zero on the second row, the algorithm has only looked at the first
column, it does not even know yet the row has become zero (or dependent on the
first); the information that this row was originally independent from the first
has been lost.

There is no advantage in reducing off-diagonal entries during echelonization:
in any case, once a pivot has been found in a certain row, this row is not used
anymore to find other pivots. Thus, we can totally separate the "row echelon
form" step and the "normalization" step.

For a generic $m \times m$ degree $d$ (hence nonsingular) matrix, degree growth
is rather good, since after $i$ steps the $i \times i$ leading principal
submatrix has $1$ on the diagonal and the trailing principal $(m-i) \times
(m-i)$ submatrix is row reduced, or very close to it (meaning it has degrees
very close to those obtained if one used a minimal kernel basis in the suitable
part of the unimodular transformation: degrees are all around $md / (m-i)$).

## Bradley's algorithm {#bradley}

Functions: `nmod_poly_mat_uref_revlex_xgcd` (echelon form),
`nmod_poly_mat_hnf_ur_revlex_xgcd` (Hermite form).

**Idea.** Proceed column by column. When looking for the $i$-th pivot (in
column $j \ge i$), look at the entries $A_{i:m,j}$, and repeatedly use gcd's
between the two first nonzero entries in $A_{i:m,j}$, say at $(i_1,j)$ and
$(i_2,j)$, to zero out $A_{i_2,j}$ and reduce $A_{i_1,j}$ as much as possible.
This means applying the [complete xgcd transformation](#xgcd) to rows $i_1$ and
$i_2$. This goes on in the same column until all entries in $A_{i:m,j}$ except
one are zero; this nonzero entry gives the new pivot, we permute rows to put
the nonzero one at $(i,j)$.

In short:

- pivoting strategy "revlex" (reverse lexicographic): a collision is formed by
  the first two nonzero entries in the column;
- transformations for handling pivot collisions: complete xgcd transformation;
- guarantee: the unimodular transformation has determinant $+1$ or $-1$ (before
  the normalization), as for Rosser's algorithm.

Benefits from fast polynomial arithmetic, but typically offers bad control of
the degree growth, both in the matrix and the transformation.

Provides the column rank profile. Since we take the first nonzero entries (and
not those two of largest degree like in Rosser's algorithm), this also provides
the row rank profile. It also provides the matrix rank profile, by using only
rotations for the row permutations.

As for Rosser's algorithm, there is no advantage in reducing off-diagonal
entries during echelonization.

For a generic $m \times m$ degree $d$ (hence nonsingular) matrix, degree growth
is rather bad, since the degrees seem to almost double at each of the first
steps; this slows down at some point but remains a big issue for performance
except when $m \ll d$.

## Lexicographic pivot search {#lex}

Functions: `nmod_poly_mat_uref_lex_xgcd` (echelon form),
`nmod_poly_mat_hnf_ur_lex_xgcd` (Hermite form).

In short: proceed row by row, take the leftmost nonzero entry in the topmost
nonzero row as next pivot (lex pivoting). After having done $i$ steps, we have
processed the first $i$ rows of the matrix and not touched the others; we have
computed an upper row echelon form of these $i$ rows. For reducing the entries
which are in the columns of existing pivots, the [complete xgcd
transformation](#xgcd) is used.

Row permutations place the zero rows at the bottom and ensure that the pivot
indices are increasing. Rotations are used to preserve the matrix rank profile.

Guarantee: the unimodular transformation has determinant $+1$ or $-1$ (before
the normalization), as for Rosser's algorithm.

Benefits from fast polynomial arithmetic, but typically offers bad control of
the degree growth, both in the matrix and the transformation.

In generic cases, the degrees in the matrix along the computation are thus
split into two parts: the first $i$ rows have the expected degrees for an upper
row echelon form of an $i \times n$ matrix, and the remaining rows haven't been
touched. This does not yield very good behaviour when applied to a generic $m
\times m$ matrix of degree $d$ (compared to Rosser's strategy, for example).
These expected degrees are: pivots are all $1$ except the last; row $j < i-1$
has degree $d_0 + \cdots + d_{j+1} - 1$ and the last one $d_0 + \cdots +
d_{i-1}$, where $d_j$ is the degree of the input's row $j$.

## Kannan and Bachem's algorithm {#kannan-bachem}

Function: `nmod_poly_mat_hnf_ur_revlex_xgcd_delayed_zero` (Hermite form).

This is an adaptation of Kannan-Bachem's Hermite normal form algorithm,
removing the assumptions (rank properties) from the original. The choice of
pivots is eventually the same as in the direct revlex pivoting strategy of
[](#bradley). However, the scheduling of when to apply transformations differs.

This proceeds by leading submatrices. When looking for the $i$-th pivot, in
column $j \ge i$ (indices starting at $0$), the $i \times j$ leading submatrix
is already in Hermite form.

Then, ensure entries $A_{i,j'}$ for $0 \le j' < j$ are zero. Look for the first
row $i_2$ in $i, \ldots, m-1$ such that the entries $0, \ldots, j$ of this row
are not all zero:

- if there is none, increment $j$ and process the next submatrix;
- otherwise, use [xgcd transformations](#xgcd) between existing pivots and the
  entries $0, \ldots, j-1$ of this row. This will possibly update the existing
  pivots, and this will surely make these entries zero. Then check if the entry
  $A_{i_2,j}$ is nonzero: if yes, this is a new pivot, use row rotations to
  place it at $(i,j)$, increment both $i$ and $j$ and proceed to the next
  leading submatrix; if no, repeat with the remaining rows below the $i_2$-th
  one.

In the last column, once a pivot is found, only $i$ is incremented: the
remaining rows must still be reduced to zero. In these rows, the entry in the
last column is made zero as well, with the same transformations.

To ensure the Hermite form, each time a pivot is found or updated, reduce the
suitable entries of the current leading submatrix. Experiments seem to suggest
that, even for obtaining just the row echelon form, doing this is faster than
removing all normalization steps.

Provides the column rank profile, the row rank profile, and the matrix rank
profile, as in Bradley's algorithm.

No guarantee concerning the determinant of the unimodular transformation.

Benefits from fast polynomial arithmetic. Typically offers worse control of the
degree growth than Rosser's algorithm, but better than the revlex strategy.

## Mulders and Storjohann's algorithm {#mulders-storjohann}

Functions: `nmod_poly_mat_uref_matrixgcd_iter` (echelon form),
`nmod_poly_mat_hnf_ur_matrixgcd_iter` (Hermite form).

This is the algorithm of [@MS03, Figure 7], with a slight modification: it
performs upper row echelon form; no reduction of above-pivot entries for
already found pivots. If wanting the Hermite normal form, one should perform an
additional [normalization](#normalization) step at the end; there should be
some rare cases where this is bad in terms of complexity and where continuously
reducing off-diagonal entries is preferable.

In the original presentation, the algorithm is only guaranteed to work for a
full column rank matrix. Here, the implementation supports any rectangular
matrix of dimension $m \times n$ whose column rank profile is generic, that is,
$(0, 1, \ldots, r-1)$ where $r$ is the rank:

- it first uses a weak Popov form computation ([](algorithms/forms/weak-popov))
  on the first $\min(m,n) - 1$ columns, with the transformation applied to the
  whole rows; if this misses a pivot, which is then in the next column, it is
  found by solving the collisions in this column with [xgcd
  transformations](#xgcd); this reduces to the case of $r$ nonzero rows;
- if the $r \times r$ leftmost submatrix of these rows is nonsingular, i.e. the
  column rank profile is generic, then the algorithm succeeds;
- otherwise, the algorithm will exit as soon as it detects this singularity,
  returning a strictly negative value.

For the first item, it would be easier for most aspects to compute the weak
Popov form of the first $\min(m,n)$ columns, but this would slow down the
(frequent) nonsingular case, for which it would mean starting with an extra
computation of a weak Popov form.

Then, for $i = r, r-1, \ldots, 1$, the matrix is

$$ \begin{bmatrix} M & * \\ 0 & E \end{bmatrix} $$

with $E$ in upper echelon form (including possible zero rows), and $M$ of size
$i \times i$, a priori nonsingular. It is transformed to

$$ \begin{bmatrix} N & * & * \\ 0 & p & * \\ 0 & 0 & E \end{bmatrix} $$

via the weak Popov form of the first $i-1$ columns of $M$. If $p$ is nonzero,
continue with $i-1$; if $p$ is zero, the column rank profile is not generic.

This is using the upper weak Popov form (unlike in the original presentation),
since this has better properties with respect to the target upper echelon form
or Hermite normal form. In the generic $m \times m$ nonsingular case, the first
weak Popov computation transforms the first $m-1$ columns into an invertible
upper triangular matrix with a row of zeroes below it; the subsequent weak
Popov form computations just do nothing (whereas they would perform some atomic
transformations if we used the lower weak Popov form).
