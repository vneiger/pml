---
title: Incremental elimination by chunks
summary: The elimination engine of the Krylov functions, an incremental basis of the span of rows received by chunks, kept in reduced row echelon form or as an LU factorization, and the relations it gives.
order: 20
---

The Krylov functions, in one variable ([](algorithms/krylov/krylov-bases)) or
several, rely on one elimination engine: an incremental basis of the span of
rows of length $D$ (prime modulus), fed by chunks of at most $c$ rows. A chunk
is reduced by the basis and echelonized, which tells which of its rows are
independent (not in the span of the basis and of the rows before them in the
chunk); then these rows can be appended to the basis, in their order in the
chunk.

The basis rows $B$ ($r \times D$; the appended rows, in this order) are not
stored: the engine keeps an echelon form $W$ of their span, with permuted
columns: the first $r$ columns of the permutation are the pivot columns, and
the $D - r$ other ones are the *free* columns. Let `piv` be the list of the
pivot columns, and

$$ C = B_{*,\mathtt{piv}}, $$

which is $r \times r$ and invertible. Optionally, the engine also maintains
what gives the coefficients on $B$ of a vector of this span ([](#relations)).
There are two modes:

- reduced ([](#reduced-mode)): $W = \begin{bmatrix} I_r & W_f \end{bmatrix}$,
  and, with the relations, a matrix $G = C^{-1}$;
- LU ([](#lu-mode)): $W = \begin{bmatrix} U & W_f \end{bmatrix}$ with $U$ upper
  triangular, and, with the relations, a unit lower triangular $L$ and a
  permutation $\pi$ such that row $t$ of $LU$ is row $\pi_t$ of $C$.

In both cases, let $X = \begin{bmatrix} X_p & X_f \end{bmatrix}$ be a chunk of
rows, in the permuted column order, $X_p$ being its pivot columns and $X_f$ its
free columns.

## Reduced mode {#reduced-mode}

The span of the rows appended so far is kept as a basis $W$ in reduced row
echelon form, stored with permuted columns, so that $W = \begin{bmatrix} I_r &
W_f \end{bmatrix}$. A chunk is reduced as $X_f - X_p W_f$, then echelonized
([](#rref)), which gives which rows are independent and the reduced row echelon
form $Y$ of the new rows, with pivots $Q$ among the free columns; then $W_f$ is
updated as $W_f - (W_f)_{*,Q} Y$, $Y$ is appended, and the columns $Q$ are
moved to the front of the free columns.

If $G$ is requested, the transformation $W = G B$ is maintained: the chunk is
echelonized with the identity matrix appended to it, which gives

$$ Y = H X - H X_p W = H X - H X_p G B $$

for some $H$, supported on the independent rows of the chunk.

## LU mode {#lu-mode}

In the LU mode, or row echelon mode, the basis is $W = \begin{bmatrix} U & W_f
\end{bmatrix}$ with $U$ upper triangular, and its rows are never updated: a
chunk is reduced as $X_f - (X_p U^{-1}) W_f$, by a triangular solve with the
matrix on the right and one product, then decomposed by `nmod_mat_ple`, whose
echelon rows are appended to $W$. The multipliers $X_p U^{-1}$ of the
independent rows, followed by the unit lower triangular factor of the chunk,
form the new rows of $L$, so that

$$ C = B_{*,\mathtt{piv}} = \Pi^T L U $$

for a row permutation $\Pi$ (given by $\pi$). $L$ is stored strictly below the
diagonal of the leading $r \times r$ block of $W$, where $U$ is zero (the rows
of $W$ are zero before their pivot, in the column order of $W$), as the packed
factorizations of `nmod_mat_lu`.

Compared with the reduced mode, there is no update of the previous rows, and a
factorization of the pivot block instead of $G$.

## Relations {#relations}

Let $T$ be an $n \times D$ matrix whose rows are in the row space of $B$. Since
$T = T_{*,\mathtt{piv}} C^{-1} B$, the coefficients of the rows of $T$ on the
rows of $B$, that is, the $n \times r$ matrix $R$ such that $T = R B$, are

$$ R = T_{*,\mathtt{piv}} C^{-1}. $$

For the kernel of a Krylov matrix, $B$ is the Krylov basis, $T$ is formed by
the target rows $V_i M^{\delta_i}$, and $R$ is the matrix of relations
[@JNSV17, Lemma 7.22]. The coefficients are obtained in two steps:

1. the coefficients of the rows of $T$ on the rows of $W$: these are
   $T_{*,\mathtt{piv}}$ in the reduced mode, since $W = \begin{bmatrix} I_r &
   W_f \end{bmatrix}$, and $T_{*,\mathtt{piv}} U^{-1}$ in the LU mode, since $W
   = \begin{bmatrix} U & W_f \end{bmatrix}$;
2. from the coefficients $y$ of a row on the rows of $W$, its coefficients on
   the rows of $B$: these are $y G$ in the reduced mode, since $W = G B$; in
   the LU mode, row $t$ of $L W$ is row $\pi_t$ of $B$, so that they form the
   vector $z$ with $z_{\pi_t} = (y L^{-1})_t$.

This amounts to one product in the reduced mode, and to two triangular solves
with the matrix on the right in the LU mode.

### Dependent rows of a chunk {#dependent-rows}

In the LU mode, after the reduction of a chunk, the coefficients on the rows of
$W$ of a dependent row of the chunk can be read in the multipliers of the
reduction, the rows of $W$ being completed by those appended for this chunk:
$X_p U^{-1}$, computed for all the rows of the chunk, gives the coefficients on
the rows of $W$ before this chunk, and the PLE of the chunk gives the
multipliers of the dependent row on the echelon rows of the chunk, which become
the next rows of $W$. This gives the relations of the row at the cost of one
triangular solve instead of two.

## Choice of the mode {#choice-of-mode}

**Basis alone.** The basis alone is computed in row echelon form (LU mode,
without $L$) rather than in reduced form: measured with uniform and Hermite
shifts, Hermite-Padé and dense $M$, $D = 64$ to $1024$ (November 2026, Zen 4,
Ice Lake, Cascade Lake, Apple M4), it takes 0.54 to 1.03 times the time, except
at $D = 128$ on x86 below $2^{52}$ (0.78 to 1.19 at 30 bits, 1.01 to 1.06 at 50
bits).

**Kernel.** The relations of the kernel are obtained by one of two methods (the
output is the same):

- $C^{-1}$ is maintained along the elimination (reduced mode with $G$), then
  $R$ is given by one product $T_{*,\mathtt{piv}} C^{-1}$; the extra cost is
  about $r^3$ whatever $m$ is;
- the basis is kept in row echelon form (LU mode), which gives $C = \Pi^T L U$
  along the elimination, then $R$ is given by two triangular solves with $m$
  right-hand sides (`nmod_mat_solve_triu_right`, `nmod_mat_solve_tril_right`).

The row echelon basis saves the transformation $G$, but its final step is two
triangular solves with $m$ right-hand sides instead of one product: it pays off
unless $m$ is large compared with $D$. The LU mode is chosen if $2m \le D$, and
otherwise depending on the modulus $p$:

| modulus | LU mode chosen if |
|---|---|
| $p < 2^{32}$ | $m \le D$ |
| $2^{32} < p < 2^{52}$, aarch64 | $m \le 2D$ |
| $2^{32} < p < 2^{52}$, other processors | $m \le D$ and $D \ge 512$ |
| $p > 2^{52}$ | $m \le 2D$ |

This was measured on four machines (November 2026: Zen 4, Ice Lake, Cascade
Lake, Apple M4), $D = 64$ to $1024$; the aarch64 rule between $2^{32}$ and
$2^{52}$ comes from the M4 alone.

## Reduced row echelon form of a chunk {#rref}

In the reduced mode, the reduced chunk is a $k \times n$ matrix $X$, whose
pivots are searched in its first $n'$ columns only; the other columns are only
carried along, to record the row operations. Row $a$ is independent if its
first $n'$ entries are not in the span of those of rows $0, \ldots, a-1$.

With $A = X_{*,0:n'}$ and its PLE decomposition (`nmod_mat_ple`, which reveals
the rank profile matrix of $A$), let $\rho$ be the rank of $A$: the rows of $A$
in its row rank profile are the rows $P_0, \ldots, P_{\rho-1}$, and the pivot
of row $P_t$ is column $Q_t$, with $Q_0 < \cdots < Q_{\rho-1}$; that is, $Q_t$
is the first nonzero entry of row $P_t$ once reduced by the rows above it, as
in a row by row elimination. With $L_1$ ($\rho \times \rho$, unit lower
triangular) and $E$ ($\rho \times n'$, echelon) from $A_{P,*} = L_1 E$, and
$U_1 = E_{*,Q}$ (upper triangular, invertible), the reduced echelon form of
these rows is

$$ Y = U_1^{-1} L_1^{-1} X_{P,*}: $$

on the first $n'$ columns, the identity on the pivot columns and $U_1^{-1} E$
on the others; on the carried columns, $U_1^{-1} L_1^{-1}$ applied to the
carried part of these rows (one triangular solve with each factor). The rows of
$Y$ are in the order of their pivot columns.
