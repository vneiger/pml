---
title: Interpolant bases
summary: M-IntBasis and PM-IntBasis, the variant for geometric points, and the divide and conquer for points with different numbers of conditions.
order: 40
---

This page describes how the functions of [](nmod_poly_mat_interpolant), and
those of [](nmod_mat_poly#mintbasis) for matrix polynomials, compute shifted
ordered weak Popov interpolant bases. The input is formed by $d$ matrices
$E_0, \ldots, E_{d-1}$ of size $m \times n$ and $d$ points
$\alpha_0, \ldots, \alpha_{d-1}$ (`pts[k]` in the code), with a shift $s$; the
sought basis $P$ is an $m \times m$ matrix whose rows generate the module of
the vectors $p$ such that $p(\alpha_k) E_k = 0$ for all $k$
([](nmod_poly_mat_interpolant#definition)). The points may be repeated.

The algorithms are inspired from [@BL2000] and [@JNSV17], and can be found in
[@HNS19]. The same iterative and divide and conquer schemes apply to
approximant bases: see [](algorithms/bases/mbasis) and
[](algorithms/bases/pmbasis).

The bounds of 52 bits on the modulus for the residuals, the cutoffs of the
Krylov leaves and calls, and the parameters of the residual by blocks of points
are default values ([](guide/getting-started/tuning)).

## Iterative algorithm: M-IntBasis {#mintbasis}

`nmod_poly_mat_mintbasis` and `nmod_mat_poly_mintbasis` process the points one
after the other. They have the same core, the only difference being the type of
the output.

::: algorithm M-IntBasis {#alg-mintbasis}
Start with $P$ the $m \times m$ identity matrix and $t = s$. For
$k = 0, \ldots, d-1$ (at this stage, $P$ is an $s$-ordered weak Popov
interpolant basis for the points $\alpha_0, \ldots, \alpha_{k-1}$, and
$t = \rdeg_s(P)$):

1. Compute the residual $P(\alpha_k) E_k$, with its rows sorted by $t$ (stable
   sort, giving priority to the smaller shifts).
2. Compute the left nullspace of the residual, in compact form: the pivot rows,
   which form the row rank profile of the residual, and the matrix $X$ of the
   coefficients on the pivot rows, for the other rows. If the residual is zero,
   there is nothing to do for this point.
3. Update the other rows of $P$, by adding to them $X$ times the pivot rows.
4. Multiply the pivot rows by $x - \alpha_k$; the entries of $t$ for these rows
   increase by 1.
:::

There is no row permutation of $P$ (or of the residuals).

The rows of the interpolant basis are stored as vectors of coefficients, the
row $i$ being formed by the coefficient of degree 0 of row $i$ of $P$, then by
its coefficient of degree 1, etc., with $m$ entries per coefficient. The update
of the basis by the left nullspace of the residual (step 3) is then a single
product of $X$ by the pivot rows, over all the coefficients at once, instead of
one product per coefficient of $P$, plus a matrix addition each time. When
there are few pivot rows, it is done by scalar times row operations instead: up
to 4 of them for moduli of at most 52 bits and 8 above (3 and 4 on aarch64),
see [](algorithms/bases/mbasis#low-rank).

There are two variants for the residuals, which give the same output:

- in the variant `nmod_mat_poly_mintbasis_rescomp`, the residual
  $P(\alpha_k) E_k$ is computed from the evaluation of $P$ at $\alpha_k$, one
  vector-matrix product per row (the powers of $\alpha_k$ times the
  coefficients of the row), and one product by $E_k$; for $n = 1$, it is
  directly one matrix-vector product, of the coefficients of $P$ by the powers
  of $\alpha_k$ times $E_k$;
- in the variant `nmod_mat_poly_mintbasis_resupdate`, the residuals
  $P(\alpha_j) E_j$ at the points not processed yet are stored in an
  $m \times nd$ matrix. The update of step 3 is the same single product,
  applied also to the residuals at the points $j > k$, and at step 4 the
  residuals of the pivot rows at these points are multiplied by
  $\alpha_j - \alpha_k$, entrywise.

`nmod_poly_mat_mintbasis` and `nmod_mat_poly_mintbasis` use the second variant
when $n d \le 6 m$, or for $n = 1$ and $m \le 4$, and the first one otherwise.

## Divide and conquer: PM-IntBasis {#pmintbasis}

`nmod_poly_mat_pmintbasis` splits the list of points in half, with
$d_1 = \lceil d/2 \rceil$ and $d_2 = d - d_1$. It computes recursively a basis
$P_1$ for the first $d_1$ points, then the residual matrices

$$ R_i = P_1(\alpha_{d_1+i}) E_{d_1+i}, \quad 0 \le i < d_2, $$

then recursively a basis $P_2$ for these matrices, the last $d_2$ points, and
the shift $\rdeg_s(P_1)$, and it returns $P_2 P_1$.

### Residual {#residual}

Unlike the residual of `pmbasis`, which is a middle product, these are $d_2$
evaluate-then-multiply operations. With few columns ($n^2 \le m$ and
$16 n \le m$ up to 52 bits, fewer above: $n = 1$ with $m \ge 32$, or
$n^2 \le m$ and $64 n \le m$), they are computed from the coefficients of
$P_1$: the columns of $[R_0 | \cdots | R_{d_2-1}]$ are obtained from
$\deg(P_1) + 1$ products of the constant matrices, coefficients of $P_1$, by
$[E_{d_1} | \cdots | E_{d-1}]$, combined by Horner's rule at the points.
Otherwise, there is one evaluation of $P_1$ per point.

These rules come from measurements of the residual step alone (November 2026,
Ice Lake, Cascade Lake, Apple M4; $m = 16$ to $256$, $n$ up to $m/8$,
$\deg(P_1) = n d_2 / m$ and 4 times smaller or larger):

- up to 52 bits, with $n^2 \le m$ and $16 n \le m$, the coefficients are faster
  on 156 to 194 of 194 shapes (one evaluation per point takes 1.8 to 4.8 times
  their time on average); at $8 n = m$ it depends on $\deg(P_1)$ (0.24 to 6.9
  times), and on the whole of `nmod_poly_mat_pmintbasis` the coefficients lose
  at large $d$ (30 bits, $32 \times 4$ at $d = 4096$: 0.84x);
- at 60 bits, they are faster for $n = 1$ with $m \ge 32$ (49 of 49 shapes) and
  for $64 n \le m$ (23 to 25 of 25), slower on average for $16 n \le m < 64 n$
  (0.84 to 0.91), and faster on 14 to 17 of 23 shapes for $16 \times 1$. For
  such moduli, `nmod_mat_mul` is slower (FLINT only vectorizes it for few rows).

### Krylov leaves {#krylov-leaves}

The direct Krylov function `nmod_poly_mat_interpolant_basis_krylov` costs about
$D^2 (D + m)$ operations for an $m$-row problem with $D$ conditions, whatever
the shift, whereas the cost of `nmod_poly_mat_pmintbasis` grows with $m$ and
decreases with the number of columns $n$. Krylov is chosen when

$$ n < m \quad \text{and} \quad D \le c \, m / n^{1/3}. $$

The test is made at each node of the recursion, with $D = nd$ for the $d$
points of this node, so that Krylov replaces the whole subtree below the first
node where it holds. The cutoff $c$ is the same as in `nmod_poly_mat_pmbasis`:
no leaf for $m \le 4$, $c = 3$ for $4 < m < 64$, and $c = 6$ from $m = 64$ on
(see [PM-Basis](algorithms/bases/pmbasis#krylov-leaves) for the measurements).

For the direct calls to the Krylov function made by the general interface
([](#general)), the cutoff is $c = 8$. There, the alternative is a split whose
two halves have dense $m \times m$ products, and $n$ is replaced by the average
number of columns per point, $\lceil D / \text{number of points} \rceil$.

A Krylov leaf gives the $s$-Popov basis of the node, whose pivots are on the
diagonal, so that its $s$-row degree is obtained by adding to $s$ the degrees
of the diagonal entries.

### Base case {#base-case}

The recursion stops and M-IntBasis is called when the number of points is at
most a threshold which depends on the dimensions: $1024 / n$, at least 32 and
at most 512, except 128 for $m \le 2$ and 256 for $m = 3$. For few columns and
large $m$, this threshold is then capped at the largest number of points for
which a node is a Krylov leaf: a node with a number of points between this one
and the threshold would otherwise run the base case on all its points, whereas
splitting it gives Krylov leaves. The conditions for this cap depend on the
machine (see [PM-Basis](algorithms/bases/pmbasis#base-case) for the
measurements):

- with AVX-512, $32 n \le m$ and $m \ge 64$, and only for moduli of at most 52
  bits (above, the uncapped threshold is the best);
- on aarch64, $16 n \le m$ and $m \ge 64$, or $n = 1$ and $m \ge 32$;
- otherwise, $16 n \le m$ and $m \ge 64$.

For geometric points, the recursion costs less, and the threshold is the one of
`nmod_poly_mat_pmbasis` (capped as above): $512 / n$, at least 32, except 192
for $n = 2$; and at most 128 for $m \le 4$.

## Geometric points {#geometric}

`nmod_poly_mat_pmintbasis_geometric` has the same divide and conquer shape, for
the points $\alpha_k = \rho^k$ with $\rho = r^2$. The points of a node are
$\alpha \rho^k$ for some field element $\alpha$, and those of its second half
are $\zeta \rho^i$ for $0 \le i < d_2$, with $\zeta = \alpha \rho^{d_1}$: the
residual matrices are $R_i = P_1(\zeta \rho^i) E_{d_1+i}$.

Evaluating the entries of $P_1$ at $\zeta \rho^i$ is done by rescaling the
coefficient of degree $k$ of each entry by $\zeta^k$, that is, by considering
$Q(x) = f(\zeta x)$ for each entry $f$, and then evaluating the rescaled
polynomial at the first $d_2$ points $1, \rho, \ldots, \rho^{d_2-1}$. Thus a
single precomputation, done once for $d$ points at the top of the recursion
with FLINT's `nmod_geometric_progression_t`, is used at all nodes. It requires
that the entries of $P_1$ have length at most $d$. This holds since $P_1$ has
degree at most $d_1$: each point increases the degree by at most 1.

### Residual by blocks of points {#blocks}

With few columns, the residual is computed without evaluating the $m^2$ entries
of $P_1$. The $d_2$ points are cut into blocks of $s$ consecutive points (the
last block may be shorter), the block $b$ being formed by the points
$z_b \rho^t$ for $0 \le t < s$, with $z_b = \zeta \rho^{bs}$. For each entry of
the matrices $E_{d_1+i}$, the $s$ values of the block $b$ are interpolated at
$1, \rho, \ldots, \rho^{s-1}$, and the variable is scaled by $1/z_b$: if $f$ is
the interpolant, then $f(x/z_b)$ takes these values at the points of the block.
This gives an $m \times n$ polynomial matrix $F_b$ of degree less than $s$, and
the product $T_b = P_1 F_b$ takes the values $P_1(z_b \rho^t) E_{d_1+bs+t}$ at
the points of the block, which are obtained by evaluation. The blocks are
processed by groups of about $2m/n$ blocks, each group with one product
$P_1 [F_b | F_{b+1} | \cdots]$.

Per block, this interpolates $mn$ entries at $s$ points and evaluates $mn$
entries of length at most $\deg(P_1) + s$. The interpolation requires that
$1, \rho, \ldots, \rho^{s-1}$ are pairwise distinct: this method is not used if
$s$ is larger than the order of $\rho$.

### Choice of the method {#geometric-choice}

The residual is computed by the first of the following methods that applies.

1. By blocks of $s = 2 (\deg(P_1) + 1)$ consecutive points, if $s$ is at most
   the order of $\rho$ and the three following conditions hold:
   - $16 n \le m$: with few columns, the blocks multiply $P_1$ by about $m/2$
     columns, instead of evaluating its $m^2$ entries at the $d_2$ points;
   - $\deg(P_1) + 1 \ge 12$ (6 for moduli of more than 52 bits): for smaller
     degrees, the next method is faster;
   - the $d_2$ points hold at least 2 blocks (3 for moduli of more than 52
     bits), that is, $2s \le d_2$ (resp. $3s \le d_2$).
2. From the coefficients of $P_1$, as in [](#residual), if its degree is small:
   when $n^{3/2} (\deg(P_1) + 1) \le 2m$ for a modulus of at most 52 bits, and
   $\le m$ above. Here the alternative is the evaluation of all the entries of
   $P_1$ at the geometric points, whose cost does not depend on $\deg(P_1)$.
3. By evaluating all the entries of $P_1$ at the $d_2$ points.

These rules were measured on three to four machines (November and December
2026). At 50 bits on x86, where the geometric evaluation takes twice its 30-bit
time and the products of coefficients the same, the geometric version is up to
1.8 times slower than `nmod_poly_mat_pmintbasis` at the largest orders with few
columns.

## General interface {#general}

The input of `nmod_poly_mat_interpolant_basis` is an $m \times D$ matrix $V$
with one point per column. The module does not depend on the order of the
columns, which are sorted by point. The algorithm is a divide and conquer on
$D$:

- a node where every point has the same number $n$ of columns goes to
  `nmod_poly_mat_pmintbasis`, on the $m \times n$ blocks of $V$;
- a node with few columns goes to the direct Krylov function, with $n$ the
  average number of columns at one point ([](#krylov-leaves));
- otherwise the first half is the first $c = \lfloor D/2 \rfloor$ columns (the
  columns of a point may fall in both halves) and the second half is the
  residual of the other columns,

  $$ (V_2)_{*,b} = P_1(\alpha_b) V_{*,b}, \quad c \le b < D, $$

  where $\alpha_b$ is the point of the column $b$. It is computed from the
  coefficients of $P_1$ when there are few columns per point (the rule of
  [](#residual), for the average number of columns per point in this half), and
  with one evaluation of $P_1$ for each point otherwise. The basis is
  $P_2 P_1$, as in [](#pmintbasis).

For the $s$-Popov form, the basis obtained in this way is then normalized as
for approximant bases: see [](algorithms/bases/general-orders#popov).
