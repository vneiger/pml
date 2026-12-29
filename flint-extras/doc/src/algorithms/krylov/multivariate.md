---
title: Multivariate Krylov bases and kernels
summary: The blocked iterative algorithm for several commuting matrices: monomials processed in increasing order by chunks, speculative rows, relations read in the elimination, and what happens when the matrices do not commute.
order: 50
---

This page describes the algorithm of the functions of
[](nmod_mat_extra#multi-krylov) and of
[](nmod_mat_extra#multi-krylov-structured). The notation is that of these
sections: $M_0, \ldots, M_{r-1}$ are commuting $D \times D$ matrices, $F$ is $m
\times D$ with rows $f_0, \ldots, f_{m-1}$, the row of the monomial $X^e
\varepsilon_i$ is $f_i M_0^{e_0} \cdots M_{r-1}^{e_{r-1}}$, and the monomials
are compared by a module order. The outputs are the monomial basis (of size
$\delta \le D$), the minimal monomials which are not in it, and the relations.
The notation and terminology is close to [@NS20].

The base monomial orders have FLINT's meaning: for exponents $a$ and $b$,
`ORD_LEX` compares $a_0$ and $b_0$, then $a_1$ and $b_1$, and so on;
`ORD_DEGLEX` compares the total degrees, then is as `ORD_LEX`; `ORD_DEGREVLEX`
compares the total degrees, then $X^a > X^b$ if and only if the last nonzero
entry of $a - b$ is negative.

## The blocked iterative algorithm {#blocked}

The monomials are processed in increasing order, by chunks of consecutive
monomials, a monomial being processed once all its divisors $\nu / X_k$ are in
the basis (and a few more speculatively); the rows of a chunk are computed from
those of their divisors, one product per variable and generation, and
eliminated as for the univariate functions ([](algorithms/krylov/elimination));
the relations come from this elimination. This generalizes the algorithm of
[](algorithms/krylov/krylov-bases).

### Forming a chunk {#chunks}

A monomial is *ready* once all its divisors $\nu / X_k$ are in the basis; the
ready monomials are in a heap. A chunk is a run of at most $c$ monomials which
is a prefix of the remaining ones in increasing order: the smallest ready
monomial, or the smallest candidate child (a multiple $\nu X_k$ of a monomial
$\nu$ of the chunk whose divisors are all in the basis or in the chunk),
whichever comes first. The maximal number $c$ of rows of a chunk is the one of
the univariate functions ([](algorithms/krylov/krylov-bases#chunks)), and it is
at most $m + D$.

A candidate child is taken *speculatively* only if its depth $d$ (number of
generations from the basis inside the chunk) satisfies $2 d + 1 \le |\nu X_k|$,
the total degree; otherwise, the chunk stops there, so that it stays a prefix.
This budget was measured in a prototype on seven families: no row was wasted in
about half the configurations, at most 20% of the rows; there is no proven
bound, and it is untuned.

### Rows of a chunk {#rows}

The rows of a chunk are computed from a divisor: in the basis if possible
(level 0), else in the chunk, of minimal level. The variables available to a
row (the $X_k$ such that $\nu / X_k$ is such a divisor of the monomial $\nu$ of
this row) are given by a bitmask, of as many words as needed for the $r$
variables. At each level the variable of each row is chosen greedily, the one
available to the most rows of this level, and the rows of a level and a
variable are computed by one batch product (see
[](algorithms/krylov/operators) for the products by the different kinds of
matrices).

### Elimination {#elimination}

The chunk is reduced and echelonized ([](algorithms/krylov/elimination)): an
independent row whose divisors are all in the basis enters the basis, a
dependent one is a minimal monomial; a row of the chunk with a divisor found
dependent in the same chunk is discarded (it is dependent). When the rank
reaches $D$, the ready monomials are all minimal monomials, and their rows are
computed without elimination (one product per variable).

## Relations {#relations}

By default, the elimination is done in LU mode
([](algorithms/krylov/elimination#lu-mode)). Then, the coefficients on the
echelon basis $W$ of a minimal monomial found in a chunk are read in the
multipliers of the reduction of its chunk
([](algorithms/krylov/elimination#dependent-rows)), those of the full-rank step
are obtained by one solve with $U$, and all of them are mapped to the basis
rows by one solve with $L$. In the reduced mode with the transformation $G$
([](algorithms/krylov/elimination#reduced-mode)), the rows of the minimal
monomials are kept and their relations are $T_{*,\mathit{piv}} G$, for $T$ the
matrix of these rows and $\mathit{piv}$ the pivot columns. The choice of the LU
mode is untuned.

Without the relations (`nmod_mat_multi_krylov_basis`), the rows of the
full-rank step are not computed.

## Cost {#cost}

The cost is $O(((r + 1) \delta + m) D^2)$ operations for dense matrices $M_k$:
the rows of the $\delta + \mathtt{nlm} \le (r + 1) \delta + m$ monomials, and a
few more which are discarded, are computed by the product of a row by one of
the $M_k$, then eliminated.

## Memory {#memory}

One block of $(2 D + 4 c) D$ words, where $c \le m + D$ is the chunk size,
holds $B$ ($D \times D$ during the computation), the echelon basis of the
elimination ($D \times D$, which also holds the triangular factor of the
relations) and four $c \times D$ matrices for the rows of a chunk and the
products by the $M_k$. For the relations, the rows of the minimal monomials (or
their coefficients on the echelon basis, also $D$ words each) are kept until
the end, in an array which grows by doubling (the number of minimal monomials
is not known in advance): up to about $2 (r \delta + m) D \le 2 (r D + m) D$
words. The output ($B$ and $R$) is allocated in addition.

## Matrices which do not commute {#non-commuting}

If the matrices do not commute, the row of a monomial is the product along the
divisors from which it is computed, which depends on the path. The scheduling
only reads which rows are independent, and the sizes do not depend on the
values:

- the basis has at most $D$ monomials (their rows are independent rows of the
  elimination, of rank at most $D$);
- at most $m + r \delta$ monomials are ever ready ($\varepsilon_i$, or $X_k b$
  for $b$ in the basis, each made ready once), which bounds the number of rows
  of the full-rank step and the number of chunks (each one takes at least one
  ready monomial, the candidate children not taken being dropped at the end of
  each chunk).

So the iteration terminates and stays within its memory, but for one invariant
which relies on the commutation: the independent rows of the elimination are
those of the basis.

That invariant fails exactly when, after the reduction of a chunk:

1. a monomial $\nu X_k$ of the chunk was taken speculatively, its divisor $\nu$
   being in the same chunk (not yet known to be in the basis);
2. the row of $\nu$ was found dependent ($\nu$ is a minimal monomial, or was
   itself speculative and discarded);
3. the row of $\nu X_k$, computed as the row of $\nu$ times $M_k$ (or from
   another divisor in the chunk), was found independent of the rows of the
   basis and of the rows before it in the chunk.

For commuting matrices, item 3 cannot follow from item 2: the row of $\nu$ is a
combination of rows of smaller monomials, whose multiples by $X_k$ are smaller
than $\nu X_k$, so that the row of $\nu X_k$ is in the span of the rows before
it. So when the three conditions are met, the iteration stops before writing
anything in the output; the functions on matrices then raise the exception "the
matrices do not commute", and the change of order
(`nmod_mpoly_module_groebner_change_order`) returns $-2$. This is a proof that
the matrices do not commute.

It is not a test of commutation. The row of a ready monomial is computed from a
divisor in the basis, along one path, and a row which differs from the one
commuting matrices would give only changes the basis and the relations: nothing
can detect it. Whether the three conditions are met thus depends on the
scheduling: the chunk size (which depends on $D$), the budget of speculation
($2 d + 1 \le |\nu X_k|$), the order on the monomials and the shift. On random
matrices which do not commute, about 5% of the inputs meet them over GF(2), 1%
over GF(3), and almost none when the field is not very small; the others return
an output which is not specified. The matrices given by points
and staircases, with or without multiplicities
([](algorithms/krylov/structured)), always commute.

## The algorithm of Neiger and Schost {#doubling}

The algorithm of [@NS20] is used as a reference in the tests, with the same
output. Its first part, *MonomialBasis*, doubles the exponents in $X_k$, for
each variable $X_k$: from the basis rows $B$ of the current monomial set $S$
(sorted), the rows $B P$ of $S X_k^q$ (where $P = M_k^q$) are merged with $B$
in increasing order, the row rank profile of the merged $2 |S| \times D$ matrix
gives the new $S$, and $P$ is squared, until $S$ does not change.

Then *SyzygyModuleBasis*: the minimal monomials are the $\varepsilon_i$ not in
$S$ and the $X_k b$, $b$ in $S$, not in $S$ whose divisors are all in $S$,
their rows are obtained by one product per variable, and the relations by a
solve.

See [](algorithms/krylov/krylov-bases#doubling) for the univariate case.
