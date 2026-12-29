---
title: nmod_poly_mat_linsolve.h
header: nmod_poly_mat_linsolve.h
extra-headers: nmod_poly_mat_extra
description: Solving linear systems with univariate polynomial matrices: power series solution (truncated at some order), and solution over the polynomials (with a denominator).
category: Linear systems, determinants and division
order: 10
---

Solving linear systems with univariate polynomial matrices: power series
solution (truncated at some order), and solution over the polynomials (with a
denominator).

Orientation: the systems below are row-wise, that is, $X A = B$ or $u A =
\mathit{den}\, b$ with the unknown on the left of $A$, as for the left kernel
and approximant bases elsewhere in PML. This differs from FLINT's solving
functions (`nmod_mat_solve`, `nmod_poly_mat_solve`, ...), which solve $A X =
B$.



::: summary algorithms/systems/series-solution :::

::: summary algorithms/systems/linear-systems :::

## Power series solution {#series-solution}

For an $m \times m$ polynomial matrix $A$ whose constant coefficient $A(0)$ is
invertible, an $n \times m$ polynomial matrix $B$, and a nonnegative integer
`prec`, the power series solution of $X A = B$ at precision `prec` is the
unique $n \times m$ polynomial matrix $X$ of degree less than `prec` such that
$X A = B \bmod x^{\mathit{prec}}$; in other words, $X = B A^{-1} \bmod
x^{\mathit{prec}}$, where $A^{-1}$ is the inverse of $A$ in the ring of
matrices over the power series.

In the functions below:

- `X` must be initialized with the same dimensions as `B`; it may alias `A` or
  `B`;
- the return value is 1 if $A(0)$ is invertible (or if `prec` is zero, or if
  $m$ is zero), and 0 otherwise, in which case `X` is not modified;
- only the coefficients of `A` and `B` of degree less than `prec` are used;
- nonpositive values of `prec` are considered as 0.

::: function
int nmod_poly_mat_solve_series(nmod_poly_mat_t X, const nmod_poly_mat_t A, const nmod_poly_mat_t B, slong prec)

Computes the power series solution $X = B A^{-1} \bmod x^{\mathit{prec}}$ (see
[](nmod_poly_mat_linsolve#series-solution)), choosing among the algorithms
below depending on the dimensions, on `prec`, on the degree of $A$ (modulo
$x^{\mathit{prec}}$), and on the number of primes of the `fft_small` transforms
for this modulus.



::: details
With $d$ the degree of $A$ (modulo $x^{\mathit{prec}}$), the rule is as follows
(see [](algorithms/systems/series-solution#choice) for its precise
description):

- for $m = 1$, each row of $X$ is computed by `nmod_poly_div_series`;
- for small degrees ($d$ up to 12 to 96, depending on $m$, the modulus, and
  whether FLINT multiplies matrices with AVX-512 IFMA), if $\mathit{prec}\, n$
  is not small compared with $m d$ (at least $m d / 32$, or $m d / 64$ with
  IFMA, or $m d / 4$ for the moduli above 52 bits, 50 bits without IFMA),
  `nmod_poly_mat_solve_series_basecase`;
- otherwise, `nmod_poly_mat_solve_series_divconquer` if $\mathit{prec}\, n$ is
  at most 3 times $m d$ (that is, when the precision is not much larger than
  the degree, or for few rows; when FLINT does not multiply matrices with
  AVX-512 IFMA, 2.5 times if $\mathit{prec} > 8 (d + 1)$), and
  `nmod_poly_mat_solve_series_dixon` with its default order beyond;
- instead of these two, the truncated inverse at order `prec`
  (`nmod_poly_mat_inv_series`) followed by one product, for many rows and
  `prec` not much larger than $d$: when $n \ge 2 m$ and $\mathit{prec} / (d +
  1)$ is at most a few times $n / m$ (at most $n / (2 m)$ when FLINT does not
  multiply matrices with AVX-512 IFMA); also when $n \ge m$, $\mathit{prec} \le
  2 (d + 1)$ and $d$ is a few hundreds or more, for $m \le 4$, moduli above 52
  bits (50 bits if FLINT does not multiply matrices with AVX-512 IFMA), or
  moduli needing a single transform (thresholds measured on one machine only,
  to be retuned);
- for `prec` at most a few times $d$ (e.g. the quotient of a division with
  remainder), the rule is adapted: a larger bound for the basecase with moduli
  above the same 52 or 50 bits, and for $n \le m$ with moduli of 33 to 52 bits
  when FLINT multiplies matrices with AVX-512 IFMA; the divide and conquer for
  $m \ge 32$, $d \le 8$ and $n \ge m/4$ (above the same 52 or 50 bits).

A first version of the rule, without the truncated inverse, was measured on
five machines (Intel Xeon with and without AVX-512
IFMA, Intel Core Ultra with AVX2, Apple M4), for primes of 17 to 60 bits: on
average 4% to 5% slower than the best of the three methods for each input, at
most 3.3 times slower.

**Size of the integers** (see [](guide/conventions/integer-sizes)): the
conditions of the function that is called are assumed.
:::
:::

::: function
int _nmod_poly_mat_solve_series(nmod_poly_mat_t X, const nmod_poly_mat_t A, const nmod_poly_mat_t B, slong prec, int method)

Same as `nmod_poly_mat_solve_series`, with the algorithm given by `method`
instead of the rule: 0 for `nmod_poly_mat_solve_series_basecase`, 1 for
`nmod_poly_mat_solve_series_divconquer`, 2 for
`nmod_poly_mat_solve_series_dixon` with its default order, 3 for the truncated
inverse of `A` at order `prec` (`nmod_poly_mat_inv_series`) followed by one
product (`nmod_poly_mat_mulmid`), and a negative value for the rule. The cases
settled before the rule ($m = 1$, $A$ constant modulo $x^{\mathit{prec}}$, no
row in `B`) do not depend on `method`. An exception is thrown if `method` is
larger than 3. For tests and profiles.
:::

::: function
int nmod_poly_mat_solve_series_basecase(nmod_poly_mat_t X, const nmod_poly_mat_t A, const nmod_poly_mat_t B, slong prec)

Computes the power series solution $X = B A^{-1} \bmod x^{\mathit{prec}}$ (see
[](nmod_poly_mat_linsolve#series-solution)) coefficient by coefficient. This is
the fastest method for small degrees of $A$ (see `nmod_poly_mat_solve_series`).



::: details
With $d = \min(\deg(A), \mathit{prec} - 1)$, $\hat A_i = - A_i A_0^{-1}$ for $1
\le i \le d$ (where $A = \sum_i A_i x^i$, and similarly for $B$ and $X$), and
$\bar B_t = B_t A_0^{-1}$,

$$ X_t = \bar B_t + \sum_{1 \le i \le \min(t, d)} X_{t-i} \hat A_i, $$

the sum being one product of an $n \times (k m)$ matrix by a $(k m) \times m$
matrix (with $k = \min(t, d)$). The matrices $\hat A_i$ cost one product of a
$(d m) \times m$ matrix by $A_0^{-1}$, and the $\bar B_t$ are computed by
products of several coefficients of $B$ at once by $A_0^{-1}$.

This is Dixon's lifting with order 1 (see `nmod_poly_mat_solve_series_dixon`),
applied to the equivalent system $X \bar A = \bar B$, where $\bar A = A
A_0^{-1}$: since $\bar A(0)$ is the identity, the truncated inverse at order 1
is the identity, and one step is a single product instead of two (multiplying
by $A_0^{-1}$, then updating the residue). Besides, instead of keeping a
residue and pushing the contribution of each new coefficient of $X$ onto the
next ones, each $X_t$ is computed from $B_t$ and from the last $d$ coefficients
of $X$, kept in a buffer. Dixon's lifting with a larger order works on chunks
of coefficients with products of polynomial matrices: its cost per coefficient
of $X$ hardly grows with $d$, but it first computes a truncated inverse of $A$,
and its products have overheads that the products of constant matrices above
avoid when $d$ is small.

For small dimensions ($n \le 8$ and $m$ up to 2 to 6, depending on $n$, the
modulus and the machine; see
[](algorithms/systems/series-solution#dot-products)), these products are
computed as $n m$ dot products, which avoids the overhead of `nmod_mat_mul` on
such small matrices.

Cost: about $n m^2\, \mathit{prec}\, d$ operations, at the speed of products of
matrices with $n$ rows, plus $d m^3$ for the $\hat A_i$.

Memory: besides the output, about $n m (d + \max(4 d, 64))$ words for a buffer
of the last coefficients of $X$, up to twice this for coefficients of $B$, and
$d m^2$ for the $\hat A_i$.

**Size of the integers** (see [](guide/conventions/integer-sizes)): `prec` is
assumed to be at most `WORD_MAX / 2`.
:::
:::

::: function
int _nmod_poly_mat_solve_series_basecase(nmod_poly_mat_t X, const nmod_poly_mat_t A, const nmod_poly_mat_t B, slong prec, int dots)

Same as `nmod_poly_mat_solve_series_basecase`, with the products computed as
dot products if `dots` is 1, by `nmod_mat_mul` if `dots` is 0, and the
automatic choice described there if `dots` is -1. For tests and profiles (in
particular, to measure the dimensions where dot products pay off).
:::

::: function
int nmod_poly_mat_solve_series_divconquer(nmod_poly_mat_t X, const nmod_poly_mat_t A, const nmod_poly_mat_t B, slong prec)

Computes the power series solution $X = B A^{-1} \bmod x^{\mathit{prec}}$ (see
[](nmod_poly_mat_linsolve#series-solution)) by divide and conquer on the
precision. This is the fastest method when the precision is at most a few times
the degree of $A$ (Dixon's lifting is then a full Newton inversion), and for
moderate degrees (see `nmod_poly_mat_solve_series`).



::: details
The coefficients of $X$ of degree less than $h$ are computed recursively, where
$h$ is the largest power of two less than `prec`; then the contribution of this
part of $X$ to the next coefficients of the residue $B - X A$ is subtracted by
one middle product, and the remaining coefficients are computed recursively.
Below 8 to 64 coefficients, depending on $m$, the modulus and the machine (see
`base` in `_nmod_poly_mat_solve_series_divconquer`), the coefficients of $X$
are computed one by one as in `nmod_poly_mat_solve_series_basecase`, but
without forming the $\hat A_i$ (one product by the coefficients of $A$, then
one by $A_0^{-1}$).

With $d = \deg(A)$, only the last $\min(h, d)$ coefficients of the first part
contribute, and only to the next $\min(\mathit{prec} - h, d)$ coefficients of
the residue: the middle products have size about $\min(h, d)$. Those that have
the same size have the same right operand ($A \operatorname{div} x$,
truncated): its `fft_small` transforms are computed once and stored (see
`nmod_poly_mat_mulmid_precomp_right_init`), except for small sizes and
dimensions. See [](algorithms/systems/series-solution#divide-and-conquer).

Cost: $O(n m^2 M(d) \log(d)\, \mathit{prec} / d)$ operations for $d \le
\mathit{prec}$, where $M(d)$ is the cost of multiplying polynomials of degree
$d$; that is, $\tilde O(n m^2\, \mathit{prec})$, without the inversion of $A$
at order $d$ that Dixon's lifting needs.

Memory: besides the output, which holds the residue during the computation, $A
\operatorname{div} x$ is copied, and the stored transforms take about
$\mathit{np}\, m^2 \min(4d, \mathit{prec})$ words (up to twice this when $d$ is
just above a power of two), `np` being the number of primes of the transforms
(1 to 4).

**Size of the integers** (see [](guide/conventions/integer-sizes)): `prec` is
assumed to be at most `WORD_MAX / 2`.
:::
:::

::: function
int _nmod_poly_mat_solve_series_divconquer(nmod_poly_mat_t X, const nmod_poly_mat_t A, const nmod_poly_mat_t B, slong prec, slong base, int precomp)

Same as `nmod_poly_mat_solve_series_divconquer`, with the width of the leaves
of the recursion given by `base` (nonpositive: the default), and the use of
stored transforms by `precomp`: 1 to use them whenever the same right operand
is used at least twice (and they are available, see
`nmod_poly_mat_mulmid_precomp_right_init`), 0 not to, -1 for the automatic
choice. For tests and profiles.
:::

::: function
int nmod_poly_mat_solve_series_dixon(nmod_poly_mat_t X, const nmod_poly_mat_t A, const nmod_poly_mat_t B, slong order, slong prec)

Computes the power series solution $X = B A^{-1} \bmod x^{\mathit{prec}}$ (see
[](nmod_poly_mat_linsolve#series-solution)) by $x$-adic lifting à la Dixon
[@Dix1982]: the truncated inverse of $A$ at order `order` is computed by
`nmod_poly_mat_inv_series`, and then each iteration finds `order` new
coefficients of $X$, by a low product with this truncated inverse and a middle
product with $A$ (to update the residue).

If `order` is nonpositive, a default order is used; in any case, `order` is
reduced to `prec` if it is larger.

::: details
The residue is kept of length less than $\operatorname{length}(A)$, and each
iteration reads only the `order` coefficients of $B$ it needs, so that the data
movements are linear in `prec` even if $B$ has large length.

The truncated inverse and $A$ are the right operands of all the products:
except for small degrees and dimensions (see
[](algorithms/systems/series-solution#dixon-transforms) for the rule), their
`fft_small` transforms are computed once and stored (see
`nmod_poly_mat_mulmid_precomp_right_init`), so that an iteration only
transforms the left operands and the results. The default order is then short,
between $\deg(A)$ and $3 \deg(A)$ for one row in $B$ (for one row, the stored
transforms make each iteration cost about $m^2$ pointwise products per
coefficient of $X$, and a longer order only makes the truncated inverse more
expensive), longer for more rows. Without stored transforms, the default order
is $8 \operatorname{length}(A)$. When the order is at least `prec` (a single
iteration: the truncated inverse at order `prec` and one low product), no
transforms are stored.

More precisely, the default order is:

- with stored transforms, $N - w + 1$, where $N$ is the smallest power of two
  at least $\max(16, 2 f \deg(A))$ ($f = 1$ for one row in $B$, 2 up to 4 rows,
  4 up to 16 rows, 8 beyond) and $w = \max(\deg(A),
  \min(\operatorname{length}(B), N/2))$, so that the transforms of the low
  product have length $N$;
- otherwise, $8 \operatorname{length}(A)$ (or 1 if $A$ is zero).

Memory: the stored transforms take about `np` times the size of the truncated
inverse and of $A$ at the transform length (`np` = 1 to 4 primes), that is, a
few times the size of $A$ with the default order.

**Size of the integers** (see [](guide/conventions/integer-sizes)): `min(order,
prec)` is assumed to be at most `WORD_MAX / 2` (see
`nmod_poly_mat_inv_series`).
:::
:::

::: function
int _nmod_poly_mat_solve_series_dixon(nmod_poly_mat_t X, const nmod_poly_mat_t A, const nmod_poly_mat_t B, slong order, slong prec, int precomp)

Same as `nmod_poly_mat_solve_series_dixon`, with the use of stored transforms
given by `precomp`: 1 to use them (when available, see
`nmod_poly_mat_mulmid_precomp_right_init`), 0 not to, -1 for the automatic
choice; the default order (nonpositive `order`) follows this choice. For tests
and profiles (with `precomp = 0`, this is the version without stored
transforms).
:::

::: function
int nmod_poly_mat_solve_series_high_order_lifting(nmod_poly_mat_t X, const nmod_poly_mat_t A, const nmod_poly_mat_t B, slong prec)

Computes the power series solution $X = B A^{-1} \bmod x^{\mathit{prec}}$ (see
[](nmod_poly_mat_linsolve#series-solution)) by high-order lifting [@Sto2003].



Note: for $B$ with at most $m$ rows, Dixon's lifting
(`nmod_poly_mat_solve_series_dixon`) is faster in practice.

::: details
With a block size $e \ge \deg(A)$ and $B$ of degree less than $e$, the solution
is $X = \sum_k x^{k e} (R_k A^{-1} \bmod x^e)$, where $R_k$ (of degree less
than $e$) is the residue of Dixon's lifting at order $e$ after $k$ steps, with
$R_0 = B$. These residues are computed by doubling:

$$ R_{k+s} = ((((R_k S_s) \operatorname{div} x^{e-1}) \bmod x^e)\, A) \bmod x^e, $$

where $S_s$ is the slice of the coefficients of degree $s e - e + 1$ to $s e +
e - 1$ of $A^{-1}$. From $R_0, \ldots, R_{s-1}$ (stacked in one matrix) and
$S_s$, two products give $R_s, \ldots, R_{2s-1}$, and four products of $m
\times m$ matrices of degree less than $2 e$ give $S_{2s}$ from $S_s$. With
$n_b = \lceil \mathit{prec}/e \rceil$ residues, there are about $\log_2(n_b)$
such steps; the last ones multiply matrices with about $n_b n / 2$ rows (times
the number of chunks of $B$, see below). If $B$ has degree at least $e$, its
rows are split into chunks of $e$ coefficients, $B = \sum_t x^{t e} B_t$, and
the solutions for all chunks are computed at once (all at precision `prec`).
See [](algorithms/systems/series-solution#high-order-lifting) for the
justification of these formulas.

The block size is $e = \max(\deg(A), \operatorname{length}(B))$ if
$\operatorname{length}(B) \le 2 \deg(A)$ (then $B$ is not split), and otherwise
about $\sqrt{\mathit{prec} \operatorname{length}(B)\, n / m}$, at least
$\deg(A)$ and at most $\operatorname{length}(B)$, which balances the cost of
the residues with that of the truncated inverse and of the slices ($A$ and $B$
are first truncated at precision `prec`). For constant $A$, this calls
`nmod_poly_mat_solve_series_dixon`.

Memory: the residues take about $n_b n m e$ words times the number of chunks of
$B$, that is, about $m \sqrt{\mathit{prec} \operatorname{length}(B)\, n m}$
words for $B$ longer than $2 \deg(A)$, and at most about $m \max(m, n)\,
\mathit{prec}$.

The cost of high-order lifting, $\tilde O(m^\omega e \log(n_b))$ for the slices
and the residues when $n_b n$ is about $m$, is asymptotically smaller than the
$\tilde O(m^2\, \mathit{prec})$ of Dixon's lifting for one row in $B$, although
the latter is faster in practice, as noted above.

**Size of the integers** (see [](guide/conventions/integer-sizes)): `prec` is
assumed to be at most `WORD_MAX / 4` (see `nmod_poly_mat_inv_series`).
:::
:::

## Solution over the polynomials {#polynomial-solution}

For an $m \times n$ polynomial matrix $A$ and a $1 \times n$ polynomial vector
$b$, the functions below compute a $1 \times m$ polynomial vector $u$ and a
nonzero polynomial `den` such that $u A = \mathit{den}\, b$, that is, a
solution $u / \mathit{den}$ of $y A = b$ over the rational fractions, if such a
solution exists (that is, if $b$ is in the row space of $A$ over the rational
fractions).

::: function
int nmod_poly_mat_linsolve_via_kernel(nmod_poly_mat_t u, nmod_poly_t den, const nmod_poly_mat_t A, const nmod_poly_mat_t b)

Computes `u` and `den` such that $u A = \mathit{den}\, b$ (see
[](nmod_poly_mat_linsolve#polynomial-solution)), via a kernel basis. Returns 1
if a solution exists, and 0 otherwise, in which case `u` and `den` are not
modified.

The polynomial vector `u` must be initialized with 1 row and $m$ columns; it
may alias `A` or `b`. The vector `b` must have 1 row (not checked).

The output `den` is monic, and `den` and the entries of `u` have no nontrivial
common divisor. If $A$ has full row rank (for example, if $A$ is square and
nonsingular), this specifies a unique solution: $u / \mathit{den}$ is the
solution of $y A = b$ written in lowest terms, with a common denominator.

::: details
Algorithm: a vector $[-u \mid \mathit{den}]$ with $\mathit{den}$ nonzero is
sought in the left kernel of the $(m+1) \times n$ matrix $\begin{bmatrix} A \\
b \end{bmatrix}$ ($A$ with $b$ appended as last row). A kernel basis is
computed by `nmod_poly_mat_kernel_zls_approx`, with the shift $s$ being the row
degree of this matrix, that is, the row degrees of $A$ and the degree of $b$
(zero rows counting as degree 0). A solution exists if and only if some row of
this basis has a nonzero last entry, and the returned solution is the
normalization of such a row with minimal $s$-row degree. Since this basis is
$s$-reduced, the predictable degree property shows that this solution has
minimal $s$-row degree among all solutions: it minimizes $\max(\max_i
(\deg(u_i) + s_i), \deg(\mathit{den}) + s_m)$. This is relevant only when $A$
does not have full row rank, and in general, several solutions reach this
minimal degree. See also [](algorithms/systems/linear-systems#via-kernel).

**Size of the integers** (see [](guide/conventions/integer-sizes)): the
condition of `nmod_poly_mat_kernel_zls_approx` is assumed, for the matrix
$\begin{bmatrix} A \\ b \end{bmatrix}$ and the shift $s$ described above.
:::
:::

::: type
linsolve_den_t

Computation of the denominator in `nmod_poly_mat_linsolve_via_series`:

- `NMOD_POLY_MAT_LINSOLVE_RECONSTRUCTION`: by rational reconstruction;
- `NMOD_POLY_MAT_LINSOLVE_DETERMINANT`: as the determinant, then reduced.
:::

::: function
int nmod_poly_mat_linsolve_via_series(nmod_poly_mat_t u, nmod_poly_t den, const nmod_poly_mat_t A, const nmod_poly_mat_t b, linsolve_den_t den_method)

Computes `u` and `den` such that $u A = \mathit{den}\, b$ (see
[](nmod_poly_mat_linsolve#polynomial-solution)), for a square matrix $A$, from
a power series solution. Same specification as
`nmod_poly_mat_linsolve_via_kernel` (return value, normalization of the output,
aliasing), except that `A` must be square: an exception is thrown otherwise. If
$A$ is nonsingular, $u / \mathit{den}$ is the solution of $y A = b$ in lowest
terms, with `den` monic. The modulus must be prime. An exception is thrown if
`den_method` is not one of `NMOD_POLY_MAT_LINSOLVE_RECONSTRUCTION` and
`NMOD_POLY_MAT_LINSOLVE_DETERMINANT`.

If $b$ is zero (or the dimension of $A$ is 0), then `u` is 0 and `den` is 1. If
$A$ has a zero row or a zero column, `nmod_poly_mat_linsolve_via_kernel` is
called.

::: details
The algorithm is described in [](algorithms/systems/linear-systems#via-series).
The output is always correct; only the running time depends on the random
choices. The random choices use a local state with a fixed seed, so that the
results and the running times are reproducible.

**Size of the integers** (see [](guide/conventions/integer-sizes)): the
conditions of `nmod_poly_mat_solve_series` at precision $N' + D + 1$, where
$N'$ and $D$ are the degree bounds of the algorithm, of
`nmod_poly_mat_determinant`, and of `nmod_poly_mat_linsolve_via_kernel` (in
case it is called) are assumed.
:::
:::

::: function
int _nmod_poly_mat_linsolve_via_series(nmod_poly_mat_t u, nmod_poly_t den, const nmod_poly_mat_t A, const nmod_poly_mat_t b, linsolve_den_t den_method, int (*series)(nmod_poly_mat_t X, const nmod_poly_mat_t A, const nmod_poly_mat_t B, slong prec))

Same as `nmod_poly_mat_linsolve_via_series`, with the power series solution
computed by `series` instead of `nmod_poly_mat_solve_series`: for instance
`nmod_poly_mat_solve_series_basecase` or
`nmod_poly_mat_solve_series_divconquer`, or a function calling
`nmod_poly_mat_solve_series_dixon` with a given order (nonpositive for the
default order), to compare these methods within the whole solver. `series` must
follow the specification of `nmod_poly_mat_solve_series`; it is called with a
square `A` such that $A(0)$ is invertible, a `B` with one row, and an `X` that
aliases neither, and its return value is not used. For tests and profiles.
:::

::: function
int nmod_poly_mat_linsolve_via_high_order_lifting(nmod_poly_mat_t u, nmod_poly_t den, const nmod_poly_mat_t A, const nmod_poly_mat_t b, linsolve_den_t den_method)

Same as `nmod_poly_mat_linsolve_via_series`, with the power series solution
computed by `nmod_poly_mat_solve_series_high_order_lifting` instead of
`nmod_poly_mat_solve_series`.
:::

::: function
int nmod_poly_mat_linsolve_geometric(nmod_poly_mat_t u, nmod_poly_t den, const nmod_poly_mat_t A, const nmod_poly_mat_t b)

Computes `u` and `den` such that $u A = \mathit{den}\, b$ (see
[](nmod_poly_mat_linsolve#polynomial-solution)), for a square matrix $A$, by
evaluation and interpolation. Same specification as
`nmod_poly_mat_linsolve_via_series` (there is no random choice here), including
for zero $b$, and for $A$ of dimension 0 or with a zero row or column.

::: details
The algorithm is described in [](algorithms/systems/linear-systems#geometric).
For $A$ of size $n \times n$, it uses $L = \max(N, D) + 1$ points in geometric
progression, with the degree bounds $N$ and $D$ of
[](algorithms/systems/linear-systems#degree-bounds). If the interpolated
determinant is zero ($A$ is singular), or if the modulus does not allow $L$
points in geometric progression (it must be a prime at least $10 L$, see
`NMOD_POLY_CAN_USE_GEOMETRIC`), the solution is computed by
`nmod_poly_mat_linsolve_via_kernel`.

Cost: for $A$ of degree $d$ (and $b$ of degree at most $d$), $L$ is about $n
d$, and the $L$ LU decompositions cost $O(n^3 L) = O(n^4 d)$, which is the
dominant part except for small $n$; the evaluations cost $\tilde O(n^2 L)$ and
the interpolations $\tilde O(n L)$. Memory: about $(2 n + 1) L$ words for the
values at the points, and at most $\max(n^2 (d + 1), 2^{22})$ words for the
evaluations of $A$ at a chunk of points.
:::
:::

::: function
int _nmod_poly_mat_linsolve_geometric(nmod_poly_mat_t u, nmod_poly_t den, const nmod_poly_mat_t A, const nmod_poly_mat_t b, slong chunk)

Same as `nmod_poly_mat_linsolve_geometric`, with `chunk` points per chunk for
the evaluation of `A` (increased to `deg(A) + 1` if it is smaller, and reduced
to the number of points if it is larger; for `chunk <= 0`, the default choice).
For tests and profiles.
:::
