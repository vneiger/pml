---
title: Weak Popov forms
summary: The iterative algorithm of Mulders and Storjohann: simple transformations solving pivot collisions, and the row-by-row strategy which also gives the rank and the row rank profile.
order: 10
---

This page describes how `nmod_poly_mat_weak_popov_iter`,
`nmod_poly_mat_ordered_weak_popov_iter` and
`_nmod_poly_mat_weak_popov_iter_submat_rowbyrow` compute shifted weak Popov
forms (see [](nmod_poly_mat_forms#matrix-forms) for the definitions). They
implement the iterative weak Popov form algorithm by Mulders and Storjohann
[@MS03], as in Figure 3 of this article, algorithm "RankProfile". It is
presented there for the uniform shift, and is here straightforwardly adapted to
the shifted case. The context is row-wise; the pivot of a row is its rightmost
(`ROW_LOWER`) or leftmost (`ROW_UPPER`) entry of largest shifted degree, see
[](nmod_poly_mat_forms#pivots). The matrix is denoted by $A$ (`mat` in the
code), it is $m \times n$.

## Solving a pivot collision {#simple-transformation}

Two shifted pivots have been found in the same column $j$, i.e. $j$ is the
shifted pivot index of two distinct rows $i_1$ and $i_2$ (or, for echelon
forms, $j$ is the index of the first nonzero entry of both rows). Without loss
of generality we assume $\deg(A_{i_1,j}) \ge \deg(A_{i_2,j})$. Then,
$A_{i_2,j}$ is used to kill the leading term of $A_{i_1,j}$, and the
corresponding transformation is applied to the whole row $i_1$:

$$ A_{i_1,*} \leftarrow A_{i_1,*} + c\, x^e A_{i_2,*}, $$

where $c$ is the opposite of the quotient of the leading coefficient of
$A_{i_1,j}$ by that of $A_{i_2,j}$, and $e = \deg(A_{i_1,j}) -
\deg(A_{i_2,j})$. This is a *simple transformation of the first kind*
(terminology from [@MS03]).

Its complexity, in field operations, is

$$ \sum_{0 \le j' < n} (\deg(A_{i_2,j'}) + 1)
   \;\le\; n\, (\rdeg(A_{i_2,*}) + 1), $$

and similarly for the other matrix to which the transformation is applied, if
any (`tsf` in the code), with its own number of columns and the degrees of its
own row $i_2$.

## Row-by-row algorithm {#row-by-row}

The rows are introduced one after another, only adding the next one when the
current matrix is already in shifted weak Popov form. The algorithm tracks the
number $r$ of added rows, and the number $z$ of encountered zero rows.
Consequence: at any moment, we have encountered $r+z$ rows, the $z$ zero ones
have been put at the bottom of the matrix, and the $r$ ones are at the top,
with the $r-1$ first ones having full rank and being in weak Popov form, and
the $r$-th one being the one we are currently working on.

Therefore in the currently considered submatrix there can be at most one pivot
collision, and up to swapping the two involved rows (among which is the $r$-th
one), we ensure that the collision transformation is modifying the $r$-th row.
This transformation will either keep a collision at the same column, or move a
pivot resulting in another single collision, or move a pivot but not resulting
in a collision. After sufficiently many steps, we must end up in the last
situation (see [@MS03] for proofs and bounds), which splits in two cases:
either the $r$-th row is zero (we put it at the bottom and increment $z$) or
the $r$-th row provides a new pivot (we leave it here and increment $r$).

In this row-by-row framework, the strategy for pivot collision selection is
imposed, there is actually no choice.

The zero rows are put at the bottom by rotations, and swapping the two rows
involved in a collision does not disturb the row rank profile: when the $r$-th
row provides a new pivot, the row of index $r+z-1$ of the input matrix is the
next one in its row rank profile (indices starting at $0$).

The determinant of the unimodular transformation is $+1$ or $-1$.

## Submatrices and early exit {#submatrix}

The algorithm can be applied to a submatrix, consisting of consecutive rows and
consecutive columns of $A$. The left unimodular transformations are then
applied to the whole rows of $A$, i.e. not restricting the columns to those of
the submatrix. The computation can be stopped as soon as some given number of
zero rows have been found.

## Ordered weak Popov form {#ordered}

From the weak Popov form, the ordered one is obtained by a permutation of the
nonzero rows which sorts the shifted pivot index increasingly.
