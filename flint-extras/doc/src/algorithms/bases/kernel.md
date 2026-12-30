---
title: Kernel bases
summary: Kernel bases via one approximant basis at large order, and the Zhou-Labahn-Storjohann algorithm: choice of the approximation order, detection of the kernel rows, early exit.
order: 60
---

This page describes how `nmod_poly_mat_kernel_via_approx` and
`nmod_poly_mat_kernel_zls_approx` compute a shifted ordered weak Popov left
kernel basis of an $m \times n$ polynomial matrix, here denoted by $F$ (`pmat`
in the code). Both rely on approximant bases ([](nmod_poly_mat_approximant)):
an approximant $p$ of $F$ at order $\sigma$ such that $pF$ has degree less than
$\sigma$ satisfies $pF = 0$.

## Degree bounds for kernel bases {#degree-bounds}

Assume $F$ has rank $r$. Let $P$ be some shifted ordered weak Popov kernel
basis of $F$ (for a given, arbitrary shift). From [@LNVZ22, Theorem 3.3] we get
non-strict upper bounds on the sum of pivot degrees of $P$:

- it is at most the sum of degrees of the $r$ largest-degree rows of $F$;
- in particular, it is at most $r \deg(F) \le \min(m, n) \deg(F)$;
- it is at most the sum of degrees of the $r$ largest-degree columns of $F$;
- in particular, it is at most the sum of the column degrees of $F$.

The third item above is not found directly in the mentioned theorem, but is
deduced from its second item (part with $\deg(\det(S))$).

The maximum of pivot degrees can be equal to their sum (although this is not
expected generically). This gives bounds on the non-pivot part of $P$: pick one
of the bounds above, and add the amplitude $\max(s) - \min(s)$ of the shift
$s$. Note that this might be pessimistic for shifts of large amplitude, since
we also have bounds coming from formulas with the adjugate of some submatrix of
$F$. For example, one can prove that the non-pivot part of the kernel basis in
shifted Popov form has degree at most $n \deg(F)$ (cf. Lemma 12 of a research
internship report by Vu Thi Xuan).

The maximum pivot degree also gives a bound on $\max(\rdeg_s(P))$: pick one of
the bounds above for the sum of pivot degrees, and add $\max(s)$. This gives
the approximation order of `nmod_poly_mat_kernel_via_approx`: the bound
$\min(m, n) \deg(F) + \max(s) - \min(s)$ on $\max(\rdeg_s(P)) - \min(s)$, plus
$\deg(F) + 1$.

If $F$ has full row rank, the kernel is empty. In
`nmod_poly_mat_kernel_via_approx`, this is detected when $F$ is one nonzero
row, or when $m \le n$ and the constant coefficient of $F$ has full rank.

## The Zhou-Labahn-Storjohann algorithm {#zls}

`nmod_poly_mat_kernel_zls_approx` follows the description of the
Zhou-Labahn-Storjohann algorithm [@ZLS12] in [@LNVZ22, Algorithm 1].

::: algorithm Kernel basis of $F$ for the shift $s$ {#alg-zls}
1. If $m = 0$ or $n = 0$, or if $F$ is a single row or column which is zero,
   return the identity. If $F$ is one nonzero row, return the empty basis.
2. If $m < 2n$, split the columns of $F$ as $[F_1 \mid F_2]$, with
   $\lceil n/2 \rceil$ columns in $F_1$ (we want more columns in the left part,
   for the computation of the residual). Compute recursively a kernel basis
   $P_1$ of $F_1$; if it is empty, stop. Compute recursively a kernel basis
   $P_2$ of the residual $P_1 F_2$, for the shift $\rdeg_s(P_1)$, and return
   $P_2 P_1$.
3. Now $1 \le n \le m/2$. If $F = 0$, return the identity. If $F$ has zero
   rows, compute the kernel basis of its nonzero rows and complete it with unit
   vectors ([](#zero-rows)).
4. Reduce the very large gaps between the entries of $s$, which does not change
   the kernel basis ([](#shift-gaps)). Compute an $s$-ordered weak Popov
   approximant basis of $F$ at a well chosen order $\sigma$
   ([](#choice-of-order)), and gather its rows which are detected to be in the
   kernel ([](#row-in-kernel)). If they are known to form the whole kernel
   basis ([](#early-exit)), stop.
5. Let $P$ be formed by the other rows of the approximant basis. Compute
   recursively a kernel basis $P_2$ of the residual $x^{-\sigma} P F$, for the
   shift $\rdeg_s(P)$, and return the rows found at step 4 and those of
   $P_2 P$, sorted by increasing pivot index.
:::

At step 5, a zero row of the residual comes from a row of $P$ which is already
in the kernel; the recursive call handles it as a unit vector
([](#zero-rows)). [@LNVZ22, Algorithm 1, line 24] moves such rows to the kernel
directly.

### Large gaps in the shift {#shift-gaps}

Let $\beta$ be the sum of the $\min(m, n)$ largest row degrees of $F$ (zero
rows counting as $0$). For any shift $s$, the $s$-pivot degrees $\delta$ of a
kernel basis of $F$ satisfy $|\delta| \le \beta$, where $|\delta|$ is the sum
of the entries of $\delta$: with $\pi$ the pivot index of the $s$-Popov kernel
basis $P$ and $\pi'$ its complement, $\deg(\det(P_{*,\pi})) = |\delta|$
($P_{*,\pi}$ is column reduced, with column degree $\delta$), and this degree
is at most that of a nonzero minor $F_{\pi',J}$ (complementary minors of a
unimodular completion of $P$), hence at most the sum of the row degrees of
$F_{\pi',*}$.

Let $t$ be the shift obtained from $s$ by replacing the gaps larger than
$\beta + 1$ between its sorted entries by $\beta + 1$: the order of the
entries, and their differences up to $\beta + 1$, are kept. Let $P$ be a kernel
basis in $t$-ordered weak Popov form, with pivot index $\pi_i$ and pivot degree
$\delta_i \le \beta$ for row $i$. For each $j$,

- if $t_j \le t_{\pi_i}$, then $t_{\pi_i} - t_j \le s_{\pi_i} - s_j$, and the
  degree bound on $P_{i,j}$ for $t$ implies the one for $s$;
- if $t_j > t_{\pi_i} + \delta_i$, then $P_{i,j} = 0$;
- otherwise $0 < t_j - t_{\pi_i} \le \delta_i < \beta + 1$, so no gap was
  reduced between these two entries, and $s_j - s_{\pi_i} = t_j - t_{\pi_i}$.

So $P$ is in $s$-ordered weak Popov form with the same pivots (and $s$-Popov if
it is $t$-Popov). Only its shifted row degree differs: $s_{\pi_i} + \delta_i$
instead of $t_{\pi_i} + \delta_i$.

The cost depends on the sum of the entries of the shift
([](#choice-of-order)), so working with $t$ makes it independent of how large
the gaps of $s$ are.

### Minimizing the shift {#diff-shift}

Let $s$ be the shift at step 4, once its large gaps are reduced, where $F$ has
no zero row, and let $t$ now be the same shift but to which we subtract
$\delta = \min_i(s_i - \rdeg(F_{i,*}))$ to all entries (`diff_shift` in the
code). The choice of $\delta$ is such that the entries of $t$ are at least the
row degree of $F$, indeed,

$$ t_i = s_i - \delta \ge s_i - (s_i - \rdeg(F_{i,*})) = \rdeg(F_{i,*}), $$

and in fact, $\delta$ is the largest value such that this is true, or in other
words, it minimizes $t$ while ensuring $t \ge \rdeg(F)$ (i.e., any larger
$\delta$ would lead to some entry of $t$ being strictly less than the
corresponding entry of $\rdeg(F)$).

The approximant basis $A$ computed at step 4 is in $s$-ordered weak Popov form.
Since $s$ is $t$ translated by $\delta$, $A$ is also in $t$-ordered weak Popov
form, and $\rdeg_s(A) = \rdeg_t(A) + \delta$, from which we can deduce that
$\rdeg_s(A_{i,*}) \ge \rdeg(A_{i,*} F) + \delta$ for all $i$.

### Detecting the rows in the kernel {#row-in-kernel}

Since $t \ge \rdeg(F)$, we have $\rdeg(pF) \le \rdeg_t(p)$ for any row vector
$p$. So, an approximant $p$ of $F$ at order $\sigma$ with $\rdeg_t(p) < \sigma$
(that is, $\rdeg_t(p) \le D$ for the order chosen in [](#choice-of-order)) is
an actual kernel row: $pF$ has degree less than $\sigma$ and is zero modulo
$x^\sigma$, hence $pF = 0$. In terms of the $s$-row degree, which is the one
computed with the approximant basis, the condition is $\rdeg_s(p) < \sigma +
\delta$.

Every such row of $A$ is actually minimal, in the sense that there is no vector
in the kernel of $F$ which would have $s$-pivot at the same index $i$ and whose
$s$-pivot degree would be strictly less than the $s$-pivot degree
$\deg(A_{i,i})$ of the $i$-th row of $A$.

### Choice of the approximation order {#choice-of-order}

The approximant basis is computed at order

$$ \sigma = 1 + D, \quad \text{with} \quad
   D = \left\lceil \frac{\sum_i t_i}{m - n} \right\rceil, $$

where $t$ satisfies $t \ge \rdeg(F)$ entry-wise, with equality for at least one
entry ([](#diff-shift)).

The choice of order only matters for efficiency. Any $\sigma > 0$ gives a
correct result: the rows of the approximant basis of $t$-degree less than
$\sigma$ are kernel rows ([](#row-in-kernel)), and the missing kernel rows are
obtained from the recursive call on the residual. The aim is that, in the
generic case, the approximant basis already contains the whole kernel, so that
the recursive call is skipped ([](#early-exit)).

**Why $D$.** Let $P$ be a $t$-ordered weak Popov kernel basis of $F$. It has at
least $m - n$ rows (the rank of $F$ is at most $n$), and the sum of the entries
of $\rdeg_t(P)$ is at most $\sum_i t_i$ since $t \ge \rdeg(F)$ ([@ZLS12];
[@LNVZ22, Theorem 3.3 (iii)]). Generically, the entries of $\rdeg_t(P)$ are
balanced: with $D'$ the largest of them, each is $D'$ or $D' - 1$. Then, with
$\nu$ the nullity, $D' + (\nu - 1)(D' - 1) \le \sum_i t_i$, hence

$$ D' \le \left\lceil \frac{\sum_i t_i}{\nu} \right\rceil
      \le \left\lceil \frac{\sum_i t_i}{m - n} \right\rceil = D < \sigma, $$

so that the rows of the approximant basis of $t$-degree less than $\sigma$ form
a kernel basis.

**Why not $\deg(F)$.** The order can be at most $\deg(F)$. A kernel row $p$
with a nonzero entry at index $i$ has $\rdeg_t(p) \ge t_i \ge \rdeg(F_{i,*})$:
if $t_i \ge \sigma$, $p$ cannot be detected at this step, and it is obtained
from the recursive call on the residual, as in the Zhou-Labahn-Storjohann
algorithm. For balanced row degrees this does not happen: if all rows of $F$
have degree $d$, then $\sum_i t_i \ge m d$, so $D \ge d$ and $\sigma >
\deg(F)$. It does happen when a few rows have much larger degree, e.g.
$\begin{bmatrix} A \\ b \end{bmatrix}$ in linear system solving with $\deg(b)$
about $\dim(A) \deg(A)$: then, requiring $\sigma > \deg(F)$ would mean an
approximant basis at order about $\dim(A) \deg(A)$, whereas $D$ is a small
multiple of $\deg(A)$. The products of the residual stage then have operands
with a few long rows ([](#long-rows)).

**Difference with [@LNVZ22, Algorithm 1].** The paper uses the order $\lceil 2
\sum_i t_i / (m - n) \rceil$, about twice the one used here: with it, at most
$(m + n)/2$ rows of the approximant basis are not kernel rows [@LNVZ22, Lemma
4.3 and Corollary 4.4], which bounds the size of the residual in the cost
analysis. Here the target is the generic case above. The order $1 + D$ still
ensures that at least one kernel row is detected: if $k$ rows of the
approximant basis have $t$-degree at least $\sigma$, then, since all
$t$-degrees are nonnegative, $k \sigma \le \sum_i t_i + n \sigma$ (the sum of
the $t$-degrees of the approximant basis), so $k \le \sum_i t_i / \sigma + n <
(m - n) + n = m$.

### Zero rows {#zero-rows}

Let $Z$ and $N$ be the indices of the zero rows and of the nonzero rows of $F$.
A row vector $p$ is in the kernel of $F$ if and only if $p_N$ is in the kernel
of $F_{N,*}$, whatever $p_Z$. Hence a kernel basis of $F$ is formed by the unit
vectors $e_i$ for $i \in Z$ (whose $s$-degree is $s_i$ and $s$-pivot is $i$),
together with a kernel basis of $F_{N,*}$ extended by zeros at the indices in
$Z$ (which keeps its $s$-degrees and its $s$-pivots, renumbered).

Removing the zero rows only matters for efficiency. The order of
[](#choice-of-order) assumes that the $t$-degrees of the $m - n$ kernel rows
are balanced, which the $e_i$ break:

- if $t$ is small on $Z$ (typically $t_i = 0$ when $s = \rdeg(F)$), the $e_i$
  use almost none of $\sum_i t_i$, and the other kernel rows, about $|N| - n$
  of them, have $t$-degree about $\sum_i t_i / (|N| - n)$, which can exceed
  $D$: they are only found through the residual;
- if $t$ is large on $Z$, $t_Z$ increases $\sum_i t_i$ and thus the order,
  although it only concerns the $e_i$; if $t_i \ge \sigma$, $e_i$ itself is not
  detected, and is recovered through the residual (typically from a zero row of
  it).

When there is no zero row, this costs nothing, since the number of nonzero rows
is computed anyway.

Zero rows are only removed in the case $n \le m/2$ (the column split passes
them to its recursive calls). If $|N| < 2n$, the kernel of $F_{N,*}$ is
computed by the column split, which at small degrees can be slower than a
single approximant basis. Measured, for a 60-bit prime and a $60 \times 32$
matrix with row degrees uniform in $[0, 9]$, the shift being the row degrees:
9.5 ms with the split, 4.7 ms when splitting only if $n > 2m/3$ ($56 \times
32$: 9.1 ms and 3.4 ms); with row degrees up to 99, no difference.

### Early exit {#early-exit}

Consider the sum of the degrees of the rows of $F$ that are not indexed by some
$i$ already known to be an $s$-pivot index of some kernel row (based on the
above detection of kernel rows). So this subset of rows includes all rows of
$F$ that are not indexed by the $s$-pivot index of some row in the kernel, and
this means that this sum is a (non-strict) upper bound on the sum of $s$-pivot
degrees of an $s$-weak Popov kernel basis. In particular, if the sum of
$s$-pivot degrees of already found kernel rows is equal to it, then the only
possibly missing kernel rows must have $s$-pivot degree equal to zero.

Expanding upon this, we can say a bit more: the corresponding row of $F$ must
be constant as well.

Suppose that the rows of the approximant basis detected to be in the kernel
have indices $i_0 < \cdots < i_{k-1}$. Because they are extracted from an
$s$-ordered weak Popov basis, their $s$-pivots are on the diagonal, so at the
column positions $i_0 < \cdots < i_{k-1}$. Let $\delta_0, \ldots, \delta_{k-1}$
be their $s$-pivot degrees. Let $j_0 < \cdots < j_{m-k-1}$ be the $m - k$
indices that form the complement, so that the union of the $i$'s and the $j$'s
gives all row indices $\{0, \ldots, m-1\}$ of the input (or column indices of
the kernel). Finally, let $r_0, \ldots, r_{m-k-1}$ be the degrees of the $m -
k$ rows of $F$ indexed by these $j$'s (at this point, $F$ has no zero row).

What we know is that $\delta_0 + \cdots + \delta_{k-1} \le r_0 + \cdots +
r_{m-k-1}$. This is possibly a strict inequality, even when we have found the
whole kernel. Now suppose this is an equality. If we are missing any row from
the kernel, say a row with $s$-pivot index $\pi$, adding this row to the
collection of already known kernel rows makes both the left-hand side increase
(or stay the same) and the right-hand side decrease (or stay the same). But the
inequality must remain valid, so, since we already had equality, both sides
must stay the same. What this means is that this kernel row must have $s$-pivot
degree $0$, and also, the corresponding row $\pi$ of $F$ must have degree $0$.

So the algorithm stops at step 4 if the three following conditions hold:

1. $k \ge m - n$ (otherwise, we are missing at least $m - n - k > 0$ kernel
   rows);
2. $\delta_0 + \cdots + \delta_{k-1} = r_0 + \cdots + r_{m-k-1}$;
3. among the rows of the approximant basis which are not detected to be in the
   kernel, none has pivot degree $0$ with also the corresponding row of $F$
   having degree $0$.

### Products with a few long rows {#long-rows}

The products of this algorithm may have operands with a few rows of much larger
degree than the others, when the input has unbalanced row degrees (e.g.
$\begin{bmatrix} A \\ b \end{bmatrix}$ with $\deg(b)$ much larger than
$\deg(A)$, in linear system solving). The product routines work at the largest
length of the entries of their operands, so that a single long row would make
the whole product as expensive as if all entries were long.

Here, for a product $PF$, the long rows of $P$ are multiplied by $F$ apart from
the short ones, and the short rows of $P$ are multiplied by $F$ with the rows
of $F$ split in the same way: this is a sum of two products, for the short and
the long rows of $F$ and the corresponding columns of $P$. Without long rows,
this is a single product. With $\mu$ the median of the row degrees of a matrix
(zero rows counting as degree $0$), a row of this matrix is long if its degree
exceeds $4 \mu + 4$.
