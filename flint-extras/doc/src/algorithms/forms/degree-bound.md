---
title: Degree bound on the determinant
summary: Bound on the degree of the determinant and of the maximal minors as a maximum weight assignment problem, solved by the Hungarian method: history, algorithm, dual potentials, and link with partial linearization.
complexity: For an $m \times n$ matrix, $O(k^2 N)$ integer operations, where $k = \min(m,n)$ and $N = \max(m,n)$.
order: 40
---

This page is about the bound computed by `nmod_poly_mat_degree_det_bound` and
`_nmod_poly_mat_degree_det_bound_potentials`, which is defined in
[](nmod_poly_mat_forms#degree-det-bound). The matrix is denoted by $A$ (`pmat`
in the code), it is $m \times n$, and $k = \min(m,n)$ and $N = \max(m,n)$. The
bound is the maximum, over all choices of $k$ nonzero entries of $A$ in
pairwise distinct rows and pairwise distinct columns, of the sum of the degrees
of these entries, or of their shifted degrees if a shift is given.

## Assignment problem {#assignment}

This is a maximum weight assignment problem, solved by the Hungarian method
[@Kuh55; @Mun57], in its version with successive shortest augmenting paths and
node potentials [@Tom71; @EK72], in $O(k^2 N)$ integer operations.

Using this method for this quantity is classical in several contexts:

- The bound and an algorithm for it essentially equivalent to the Hungarian
  method already appear in Jacobi's work on the order of systems of ordinary
  differential equations ("Jacobi's bound") [@Jac1865], published posthumously
  in 1865. See [@Oll09] (translation and commentary), and [@Kuh12]. See also
  [@Oll22].
- In max-plus algebra, this is the tropical determinant (or permanent),
  computed as an assignment problem (e.g. [@But10; @RST05]).
- For polynomial matrices, it is the first step of Murota's combinatorial
  relaxation for the degree of the determinant, which uses the dual potentials
  to check whether the bound is reached [@Mur95].

The bound is also called GenericDetBnd in [@GSSV12, Fact 11] (there, zero
entries must be counted with degree $0$ for its Corollary 3 to hold, whereas
they are excluded here), where it is not computed but approximated from below
by a greedy choice. This is commented in more details in
[](#partial-linearization).

## Algorithm {#algorithm}

The problem is to assign $k$ "workers" to pairwise distinct "jobs" among $N$,
with weights $w(a,b)$ (worker $a$, job $b$), where some pairs are forbidden.
Here, the workers are the columns of $A$ if $m \ge n$ and its rows otherwise,
the weights are the shifted degrees of the entries, and the forbidden pairs are
the zero entries.

The algorithm computes successive shortest augmenting paths with node
potentials, on the costs $c = -w$. The potentials are denoted by $u$ for the
workers and $v$ for the jobs. Initially $u(a) = \min_b c(a,b)$ and $v = 0$, so
that all reduced costs $c(a,b) - u(a) - v(b)$ are nonnegative. Workers are
inserted one at a time. For each of them, a Dijkstra-like search on the reduced
costs (nonnegative, zero on matched pairs) finds a shortest alternating path to
a free job; then the potentials are updated so that reduced costs stay
nonnegative, and the matching is augmented along the path. If there is no such
path, there is no complete assignment avoiding the forbidden pairs.

Each search costs $O(k N)$, hence $O(k^2 N)$ in total.

## Size of the integers {#size-of-the-integers}

Let $B$ be the maximum of $|w(a,b)|$ over allowed pairs. At all times, $v(b) =
0$ if job $b$ is free and $v(b) \le 0$ otherwise, and a worker $a$ matched to
job $b$ has $u(a) = c(a,b) - v(b)$; a worker not inserted yet has its initial
potential, in $[-B, B]$.

In the search from worker $a_0$, the final distance of a job $b$ is $L(b) -
u(a_0) - v(b)$, where $L(b)$ is the minimum, over alternating paths from $a_0$
to $b$, of the cost of their unmatched pairs minus the cost of their matched
pairs; such a path has at most $2k-1$ pairs, so $|L(b)| \le (2k-1) B$. Let
$b_1$ be the free job at which the search ends. The update sets $v(b)$ to
$L(b) - L(b_1)$ for the jobs $b$ whose distance is final, hence $-(4k-2) B \le
v(b) \le 0$ at all times, and $-B \le u(a) \le (4k-1) B$. The final distances
are in $[0, D]$, where $D = L(b_1) - u(a_0) \le 2k B$ is the distance of
$b_1$.

As a result, all quantities computed by the algorithm, including the partial
sums in the tentative distances, are at most $6k B$ in absolute value. Thus, if
`B <= WORD_MAX / (8 k)`, there is no overflow. This holds when the degree of
$A$ and the absolute values of the entries of the shift are at most `WORD_MAX /
(16 k)`, which is assumed by the functions.

## Dual potentials and exactness of the bound {#dual-potentials}

The algorithm also computes an optimal solution of the dual problem: integers
$p_i$ for the rows and $q_j$ for the columns, such that the shifted degree of
each nonzero entry $(i,j)$ is at most $p_i + q_j$, with equality on the
returned map, and whose sum is the returned bound $b$. They are the opposites
of the above potentials $u$ and $v$. In the rectangular case, they satisfy $p_i
\ge 0$, and $p_i = 0$ on the rows not used by the map (if $m > n$;
symmetrically for the columns if $m < n$).

Let $A^\#$ be the constant $m \times n$ matrix whose entry $(i,j)$ is the
coefficient of $A_{i,j}$ of degree $p_i + q_j$ minus the shift (nonzero only
where the inequality is an equality). Then:

- if $m = n$, the shifted degree of $\det(A)$ is $b$ if and only if $\det(A^\#)
  \neq 0$ (otherwise, it is at most $b - 1$). For the row-wise orientation,
  with shift $s$, $A^\#$ is the $(s - q)$-row leading matrix of $A$, so that
  this holds if and only if $A$ is $(s - q)$-row reduced (with $(s - q)$-row
  degree $p$), and also if and only if $A$ is row reduced for some shift;
  similarly, for the column-wise orientation, with $(s - p)$-column reduced;
- if $m > n$, some maximal minor reaches the bound if and only if $A^\#$ has
  rank $n$ and its rows $i$ such that $p_i > 0$ are linearly independent
  (symmetrically if $m < n$, with the columns such that $q_j > 0$).

This costs two constant rank computations once the potentials are known. The
bound is reached for generic coefficients, but not always for structured
inputs, such as $\begin{bmatrix} x & x \\ x & x+1 \end{bmatrix}$ (bound $2$,
determinant $x$); this is the first step of Murota's combinatorial relaxation.
When the check succeeds, the degree of the determinant, or the largest degree
of maximal minors, is known exactly without reducing $A$.

Besides, for a square matrix and no shift, the bound is at most
$\min(|\rdeg(A)|, |\cdeg(A)|)$, where $|\cdot|$ denotes the sum of the entries,
and can be much smaller (e.g. $\begin{bmatrix} x^5 & 1 \\ 1 & 0 \end{bmatrix}$:
bound $0$, while $|\rdeg(A)| = |\cdeg(A)| = 5$).

## Link with partial linearization {#partial-linearization}

The reference is [@GSSV12, Section 6]. Here, $A$ is square of dimension $n$,
and there is no shift. These are notes, which are not used by the current
functions: partial linearization techniques are not available yet.

**The bound in this reference.** [@GSSV12, Fact 11] defines
$\mathrm{GenericDetBnd}(A)$ as the maximum over permutations $\sigma$ of
$\sum_i \deg(A_{i,\sigma(i)})$, that is, the quantity computed by
`nmod_poly_mat_degree_det_bound`.

[@GSSV12, Corollary 3] (partial linearization of both rows and columns) does
not compute it. It permutes $A$ greedily (sorting the entries by degree) so
that $d_i = \deg(A_{i,i})$ bounds the degrees in the trailing submatrix formed
by the rows and columns $i, \ldots, n-1$, hence $\deg(A_{i,j}) \le \max(d_i,
d_j)$; it sets $E = \sum_i d_i$, $d = \lceil E/n \rceil$, takes $e_i$ minimal
with $d_i \le (e_i + 1) d$, and applies column linearization then row
linearization with the same $e_i$, adding $2 \sum_i e_i < 2n$ rows and columns,
with degree at most $d$. The stated bound $\deg(D) \le \lceil
\mathrm{GenericDetBnd}(A) / n \rceil$ on the degree of the obtained matrix $D$
relies on $E \le \mathrm{GenericDetBnd}(A)$, which holds if zero entries are
counted with degree $0$, but not if they are excluded (degree $-\infty$), as in
`nmod_poly_mat_degree_det_bound`. Example: $A = \begin{bmatrix} x^5 & 1 \\ 1 &
0 \end{bmatrix}$, $\det(A) = -1$: $\mathrm{GenericDetBnd}(A) = 0$ (zero entries
excluded) while $E = 5$; and no constant $D$ can have the nonconstant $A^{-1}$
as a principal submatrix of $D^{-1}$.

**The quantity relevant for partial linearization.** Splitting row $i$ into
$e_i + 1$ rows and column $j$ into $f_j + 1$ columns ([@GSSV12, Theorem 10],
applied to columns and then to rows) gives degree at most $d$ if and only if
$\deg(A_{i,j}) \le d (1 + e_i + f_j)$ for all nonzero entries. This is a
*nonnegative* cover $p_i + q_j \ge \deg(A_{i,j})$, $p, q \ge 0$, whose minimal
value $\sum_i p_i + \sum_j q_j$ is, by the König-Egerváry theorem, the maximum
weight of a (not necessarily perfect) matching, denoted $\mathrm{MWM}$; for
degrees $\ge 0$, it equals $\mathrm{GenericDetBnd}$ with zero entries counted
with degree $0$. The dual potentials of [](#dual-potentials) form a cover with
entries of any sign, of value $\mathrm{GDB} \le \mathrm{MWM}$, where
$\mathrm{GDB}$ is the bound computed by `nmod_poly_mat_degree_det_bound`;
negative potentials cannot be realized by splitting, but they can by shifts
(see the interpretation in terms of reducedness in [](#dual-potentials)).

In summary:

$$ \mathrm{GDB} \le \mathrm{MWM} \le \min(|\rdeg(A)|, |\cdeg(A)|, 2E)
   \quad\text{and}\quad E \le \mathrm{MWM} \le 2E $$

(the greedy choice is a $1/2$-approximation; it depends on tie-breaking).
Column linearization [@GSSV12, Corollary 2] is the cover $(0, \cdeg(A))$, row
linearization [@GSSV12, Example 3] is $(\rdeg(A), 0)$, and [@GSSV12, Corollary
3] uses a "hook" cover of value $2E$. So $E$, within a factor $2$ of
$\mathrm{MWM}$, has the right order of magnitude; $\mathrm{GDB}$ can be much
smaller (e.g. unimodular matrices) but this cannot be exploited by
linearization.

**Optimal split counts.** For a target degree $d$, the minimum of $\sum_i e_i +
\sum_j f_j$ under $e_i + f_j \ge \lceil \deg(A_{i,j}) / d \rceil - 1$ (nonzero
entries, $e, f \ge 0$ integers) is, again by König-Egerváry, the maximum weight
of a matching with weights $\max(0, \lceil \deg(A_{i,j}) / d \rceil - 1)$. It
can be computed by the [assignment algorithm](#algorithm) used here (zero
entries with weight $0$, and a nonnegative optimal dual, obtained e.g. by
adding $k$ dummy jobs of weight $0$), and the dual gives the $e_i$ and $f_j$.

Guarantees: this is at most the $2 \sum_i e_i$ of [@GSSV12, Corollary 3], and
less than $\mathrm{MWM} / d$; hence fewer than $n$ extra rows and columns at
degree $\lceil \mathrm{MWM} / n \rceil \le \lceil 2E / n \rceil$, and never
worse than [@GSSV12] at its degree $\lceil E / n \rceil$.

Quick experiment, for $n = 40$ and $d = \lceil E/n \rceil$, showing the extra
dimension:

| Matrix | [@GSSV12, Corollary 3] | Optimal |
|---|---|---|
| random dense | 50 | 30 |
| random with density 0.1 | 54 | 29 |
| $\deg(A_{i,j}) = r_i + c_j$ | 40 | 35 |
| one heavy row and column | 76 | 38 |
| diagonal | 40 | 20 |
| $\begin{bmatrix} x^{50} I & I \\ I & 0 \end{bmatrix}$ | 40 | 20 |

Equivalently, the extra dimension of [@GSSV12] is reached at about 0.55 to 0.8
times their degree; the gain mainly comes from not splitting both row $i$ and
column $i$.
