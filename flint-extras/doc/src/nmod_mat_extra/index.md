---
title: nmod_mat_extra.h
header: nmod_mat_extra.h
description: Random matrices, characteristic polynomial, Krylov bases and kernels for one or several multiplication matrices, multiplication matrices in monomial bases.
category: Constant matrices and Krylov bases
order: 10
---

Additional functions for matrices over $\Z/n\Z$: random matrices of prescribed
rank or echelon form, characteristic polynomial, Krylov matrices, bases and
kernels for one multiplication matrix or for several commuting ones, and
multiplication matrices in monomial bases.

## Random {#random}

These functions are for creating random matrices. They take as input `mat`,
already allocated with some row and column dimensions, and fill them with
random entries with some constraints: prescribed rank, row echelon form, ...

For a row echelon form, the first `rank` rows are nonzero, with increasing
pivot indices, and the other rows are zero. The column echelon forms are the
transposes of row echelon forms. The pivot indices are chosen at random: they
are the first `rank` entries of a random permutation of the column indices (of
the row indices for the column echelon forms), sorted. An exception is raised
if the specified rank is not possible.

::: function
void nmod_mat_randrank_dense(nmod_mat_t mat, flint_rand_t state, slong rank)

Combines Flint's `randrank` and `randops` functions to obtain a random dense
matrix `mat` having specified rank.

::: details
The number of random operations is $(m+n)^2$ for an $m \times n$ matrix, a
heuristic number taken through a few experiments to make the matrix look rather
dense.
:::
:::

::: function
void nmod_mat_rand_fullrank(nmod_mat_t mat, flint_rand_t state)

Combines Flint's `randrank` and `randops` functions to obtain a random dense
matrix having full rank.
:::

::: function
void nmod_mat_rand_lref(nmod_mat_t mat, flint_rand_t state, slong rank, int unit)

Sets `mat` to a random "lower" row echelon form of specified rank. Lower means
it has a lower triangular shape, that is, pivots are defined as the indices of
rightmost nonzero entries. If `unit` is `1`, pivot entries are ones, otherwise
they are random nonzero entries.
:::

::: function
void nmod_mat_rand_fullrank_lref(nmod_mat_t mat, flint_rand_t state, int unit)

Sets `mat` to a random full rank "lower" row echelon form. This is the same as
calling `nmod_mat_rand_lref` with rank the minimum of row and column
dimensions.
:::

::: function
void nmod_mat_rand_lrref(nmod_mat_t mat, flint_rand_t state, slong rank)

Sets `mat` to a random "lower" reduced row echelon form of specified rank.
Lower means it has a lower triangular shape, that is, pivots are defined as the
indices of rightmost nonzero entries.
:::

::: function
void nmod_mat_rand_fullrank_lrref(nmod_mat_t mat, flint_rand_t state)

Sets `mat` to a random full rank "lower" reduced row echelon form. This is the
same as calling `nmod_mat_rand_lrref` with rank the minimum of row and column
dimensions.
:::

::: function
void nmod_mat_rand_uref(nmod_mat_t mat, flint_rand_t state, slong rank, int unit)

Sets `mat` to a random "upper" row echelon form of specified rank. Upper means
it has an upper triangular shape, that is, pivots are defined as the indices of
leftmost nonzero entries. If `unit` is `1`, pivots are ones, otherwise they are
random nonzero entries.
:::

::: function
void nmod_mat_rand_fullrank_uref(nmod_mat_t mat, flint_rand_t state, int unit)

Sets `mat` to a random full rank "upper" row echelon form. This is the same as
calling `nmod_mat_rand_uref` with rank the minimum of row and column
dimensions.
:::

::: function
void nmod_mat_rand_urref(nmod_mat_t mat, flint_rand_t state, slong rank)

Sets `mat` to a random "upper" reduced row echelon form of specified rank.
Upper means it has an upper triangular shape, that is, pivots are defined as
the indices of leftmost nonzero entries.
:::

::: function
void nmod_mat_rand_fullrank_urref(nmod_mat_t mat, flint_rand_t state)

Sets `mat` to a random full rank "upper" reduced row echelon form. This is the
same as calling `nmod_mat_rand_urref` with rank the minimum of row and column
dimensions.
:::

::: function
void nmod_mat_rand_lcef(nmod_mat_t mat, flint_rand_t state, slong rank, int unit)

Sets `mat` to a random "lower" column echelon form of specified rank. Lower
means it has a lower triangular shape, that is, pivots are defined as the
indices of uppermost nonzero entries. If `unit` is `1`, pivots are ones,
otherwise they are random nonzero entries.
:::

::: function
void nmod_mat_rand_fullrank_lcef(nmod_mat_t mat, flint_rand_t state, int unit)

Sets `mat` to a random full rank "lower" column echelon form. This is the same
as calling `nmod_mat_rand_lcef` with rank the minimum of row and column
dimensions.
:::

::: function
void nmod_mat_rand_lrcef(nmod_mat_t mat, flint_rand_t state, slong rank)

Sets `mat` to a random "lower" reduced column echelon form of specified rank.
Lower means it has a lower triangular shape, that is, pivots are defined as the
indices of uppermost nonzero entries.
:::

::: function
void nmod_mat_rand_fullrank_lrcef(nmod_mat_t mat, flint_rand_t state)

Sets `mat` to a random full rank "lower" reduced column echelon form. This is
the same as calling `nmod_mat_rand_lrcef` with rank the minimum of row and
column dimensions.
:::

::: function
void nmod_mat_rand_ucef(nmod_mat_t mat, flint_rand_t state, slong rank, int unit)

Sets `mat` to a random "upper" column echelon form of specified rank. Upper
means it has an upper triangular shape, that is, pivots are defined as the
indices of bottommost nonzero entries. If `unit` is `1`, pivots are ones,
otherwise they are random nonzero entries.
:::

::: function
void nmod_mat_rand_fullrank_ucef(nmod_mat_t mat, flint_rand_t state, int unit)

Sets `mat` to a random full rank "upper" column echelon form. This is the same
as calling `nmod_mat_rand_ucef` with rank the minimum of row and column
dimensions.
:::

::: function
void nmod_mat_rand_urcef(nmod_mat_t mat, flint_rand_t state, slong rank)

Sets `mat` to a random "upper" reduced column echelon form of specified rank.
Upper means it has an upper triangular shape, that is, pivots are defined as
the indices of bottommost nonzero entries.
:::

::: function
void nmod_mat_rand_fullrank_urcef(nmod_mat_t mat, flint_rand_t state)

Sets `mat` to a random full rank "upper" reduced column echelon form. This is
the same as calling `nmod_mat_rand_urcef` with rank the minimum of row and
column dimensions.
:::

## Characteristic polynomial {#characteristic-polynomial}

Characteristic polynomial $\det(xI - A)$ of a square matrix $A$, for a prime
modulus. The function below reduces the problem, by linear algebra, to the
determinant of a smaller polynomial matrix of larger degree, computed by
`nmod_poly_mat_determinant`. It may fail on non-generic matrices, and choosing
another method then is left to the caller.

::: summary algorithms/krylov/charpoly :::

::: function
int _nmod_mat_charpoly_lnz_block_krylov(nmod_poly_t cp, const nmod_mat_t A, slong nlevels)

Sets `cp` to the characteristic polynomial $\det(xI - A)$ of the $n \times n$
matrix `A`, for a prime modulus, through a block Krylov reduction followed by a
polynomial matrix determinant. Let $k = \lceil n / \ell \rceil$, where $\ell$
is `nlevels` first clamped to $[1, n]$. An exception is raised if `A` is not
square. For $n = 0$, `cp` is 1.

If $k = n$ (in particular if `nlevels <= 1`), there is no reduction, and the
function returns 1. Otherwise, the Krylov matrix $K$ of the first $k$ unit
vectors is formed. If $K$ is invertible, `cp` is the determinant of a $k \times
k$ polynomial matrix, and the function returns 1. If $K$ is singular, which is
not the case for a generic `A`, the function returns 0 and `cp` is unchanged.

::: details
If $k = n$, `cp` is the determinant of $xI - A$ computed by
`_nmod_poly_mat_det_lnz` (first step of the Labahn-Neiger-Zhou
triangularization, then the general interface).

Otherwise, write $n = qk + r$ with $0 \le r < k$. The Krylov matrix is

$$ K = \begin{bmatrix} E & AE & \cdots & A^{q-1} E & A^q E_r \end{bmatrix}, $$

where $E$ is made of the first $k$ columns of the identity and $E_r$ of its
first $r$ columns, so that the column $A^j e_i$ is at position $jk + i$. If $K$
is invertible, then $K^{-1} A K$ is a block companion matrix, and `cp` is the
determinant of the $k \times k$ polynomial matrix $P$ with column degrees $q+1$
($r$ times) and $q$, whose column $i$ is $x^{\delta_i} e_i - \sum_j x^j
z_{j,i}$, where $\delta_i$ is the column degree and $z_{j,i}$ is the block of
$k$ coefficients of $A^{\delta_i} e_i$ on the vectors $A^j e_0, \ldots, A^j
e_{k-1}$ in the basis $K$. This determinant is computed by
`nmod_poly_mat_determinant`. For `nlevels = 2` (resp. 4), $P$ is about $n/2
\times n/2$ of degree 2 (resp. $n/4 \times n/4$ of degree 4). See
[](algorithms/krylov/charpoly) for more details.

Writing $K = \begin{bmatrix} I_k & X \\ 0 & Y \end{bmatrix}$, $K$ is singular
if and only if $Y$ (dimension $n - k$) is singular, which is not the case for a
generic `A`, but is the case for example for upper triangular, diagonal, block
diagonal (with blocks larger than $k$), or companion matrices (when $k \ge 2$),
and for any matrix with more than $k$ invariant factors. When $K$ has at least
two nontrivial blocks of columns ($n - k > k$), the rank of the first one is
checked before computing the next ones, which detects most structured cases at
little cost. Over a small field, $K$ is often singular also for random
matrices: measured for $n = 100$, about 70% of them for $p = 2$, 17% for $p =
7$, 1% for $p = 101$.

Cost: $n^2 (n - k)$ operations for the Krylov matrix (at most $q - 1$ products
by `A` of $n \times k$ matrices, and one of an $n \times r$ matrix),
$(n-k)^3/3 + (n-k)^2 k + (n-k) k^2$ for the coefficients $z_{j,i}$ by linear
system solving, and then the determinant of $P$. On random matrices, the latter
dominates for small `nlevels` (e.g. 2 or 4) while it is negligible for
`nlevels` around 64, which is the fastest choice in practice: for $n \ge 20$
and `nlevels = 64`, this is 1.1 to 4 times faster than FLINT's
`nmod_mat_charpoly` for a 60-bit prime, and 3 to 11 times faster for a 20-bit
prime (Intel Xeon with AVX-512, dimension up to 1024).
:::
:::

## Krylov matrices, bases and kernels {#krylov}

The definitions and conventions below are shared by the functions of this
section. The algorithms are described on separate pages.

::: summary algorithms/krylov/krylov-bases :::

::: summary algorithms/krylov/operators :::

### Krylov matrix {#krylov-matrix}

Let $V$ be an $m \times D$ matrix with rows $V_0, \ldots, V_{m-1}$, $M$ a $D
\times D$ matrix, $s$ (`shift`) a tuple of $m$ integers (the shift) and $\beta$
(`degrees`) a tuple of $m$ nonnegative degree bounds. The row $V_i M^e$ is
designated by the pair $(i, e)$, and the pairs are sorted by increasing
priority $(s_i + e, i)$, lexicographically: a smaller $s_i + e$ comes first,
and ties are broken by the row index. The *Krylov matrix* $K_{s,\beta}(V, M)$
is formed by the rows $(i, e)$ for $0 \le e \le \beta_i$, in this order. For
the zero shift and all $\beta_i$ equal to some $u$, it is

$$ \begin{bmatrix} V \\ V M \\ \vdots \\ V M^u \end{bmatrix}; $$

for $s = (0, h, 2h, \ldots)$ with $h > \max(\beta)$, the iterates of $V_0$ come
first, then those of $V_1$, and so on. Only the differences between the entries
of $s$ matter.

### Krylov basis {#krylov-basis}

Consider all the pairs $(i, e)$ with $0 \le i < m$ and $e \ge 0$. If $V_i M^e$
is a linear combination of the rows of the pairs which precede $(i, e)$, then
the same holds for $V_i M^{e+1}$ and $(i, e+1)$ (staircase property, [@JNSV17,
Lemma 7.14]). Let $\delta_i$ be the smallest $e$ such that $V_i M^e$ is a
linear combination of the rows which precede it; these integers are called the
*minimal degrees*. The rows $(i, e)$ with $e < \delta_i$ form the *Krylov
basis*: they are a basis of the span of all the rows, and $\delta_0 + \cdots +
\delta_{m-1} = r \le D$, $r$ being the dimension of this span.

The degree bounds are *valid* if $\delta_i \le \beta_i$ for all $i$. Then the
Krylov matrix has rank $r$, and the Krylov basis is its row rank profile (its
first $r$ linearly independent rows). The bounds $\beta_i = D$ are always valid
(Cayley-Hamilton), and so is the degree of the minimal polynomial of $M$.

### Kernel {#krylov-kernel}

The vectors $p = (p_0, \ldots, p_{m-1})$ of polynomials such that $V_0 p_0(M) +
\cdots + V_{m-1} p_{m-1}(M) = 0$ form a free module of rank $m$ (the
coefficients of such a $p$ form a vector in the left kernel of a Krylov
matrix). Its basis in $s$-Popov form (see [](nmod_poly_mat_forms#matrix-forms);
row-wise, with `ROW_LOWER` pivots) is unique: its pivots are on the diagonal,
of degrees $\delta_0, \ldots, \delta_{m-1}$, and its row $i$ is

$$ x^{\delta_i} u_i - \sum_k R_{i,k} \, x^{e_k} u_{i_k}, $$

where $u_i$ is the $i$-th unit vector, $(i_k, e_k)$ (`rows[k]`, `exps[k]`) runs
over the Krylov basis and $V_i M^{\delta_i} = \sum_k R_{i,k} V_{i_k} M^{e_k}$
[@JNSV17, Lemma 7.22]. The functions of this section give this basis in compact
form (`R`, `rows`, `exps`, `deltas`); `nmod_poly_mat_krylov_kernel_basis` gives
it as a polynomial matrix.

### Jordan matrices {#krylov-jordan}

The functions with suffix `_jordan` take for $M$ a Jordan matrix, block
diagonal with `nblocks` blocks $x_b I_{D_b} + Z_{D_b}$ for $0 \le b <$
`nblocks`, where $Z_{D_b}$ is the $D_b \times D_b$ matrix with ones on its
superdiagonal (so that the row vector $v Z_{D_b}$ is $v$ shifted by one
position to the right), given by `eig[b]` $= x_b$ (`eig == NULL`: all zero) and
`sizes[b]` $= D_b > 0$ (`sizes == NULL`: all one), with $D = D_0 + D_1 +
\cdots$ the sum of the block sizes. A row is then multiplied by $M$ in $O(D)$
operations.

Identifying the block $b$ of columns of $V_i$ with the coefficients of a
polynomial $f_{i,b}$ of degree less than $D_b$, the row $V_i p(M)$ corresponds
to the polynomials $p(x + x_b) f_{i,b} \bmod x^{D_b}$ [@JNSV17, Section 1.2]:
all eigenvalues zero gives approximants (Hermite-Padé approximation), all sizes
one gives interpolants, and the general case M-Padé approximants; see
`nmod_poly_mat_approximant_basis_krylov`,
`nmod_poly_mat_interpolant_basis_krylov` and
`nmod_poly_mat_mpade_basis_krylov`.

### Mosaic companion matrices {#krylov-mosaic-companion}

The functions with suffix `_mosaic_companion` take for $M$ a matrix whose rows
are unit vectors except `nchains` of them: the positions $0, \ldots, D-1$ are
split into `nchains` chains, chain $b$ having `sizes[b]` $= d_b > 0$ positions
(`sizes == NULL`: all one), which are, from its bottom to its top, `perm[k]`
for $k = o_b, \ldots, o_b + d_b - 1$ with $o_b = d_0 + \cdots + d_{b-1}$
(`perm` is a permutation of $0, \ldots, D-1$; `perm == NULL`: the identity),
and $D$ is the sum of the $d_b$. The row of $M$ at a position which is not a
top is the unit vector of the next position of its chain; the row at the top of
chain $b$ is row $b$ of `Mtop` (`nchains` $\times\, D$).

With contiguous chains, $M$ is a block companion matrix whose blocks have
unequal sizes, hence the name, as for mosaic Hankel matrices; up to
transposition and a permutation of the basis, it is a shifted Hessenberg matrix
[@PS07]. This is the matrix of the multiplication by a variable $x$ in a
monomial basis closed under division, with one chain $c, xc, \ldots, x^{d-1} c$
per monomial $c$ of the basis not divisible by $x$; for example, with one chain
per block, the block diagonal matrix of companion matrices (for which the
functions with suffix `_diag_companion` are faster). A row is multiplied by $M$
in $O(tD)$ operations, where $t$ is `nchains`.

Identifying the chain $b$ of columns of $V_i$ with the coefficients of a
polynomial of degree less than $d_b$, the matrix $\diag(x^{d_b}) -
M_{\mathrm{top}}(x)$ (column $a$ of row $b$ of $M_{\mathrm{top}}(x)$ being the
polynomial of the entries of row $b$ of `Mtop` on chain $a$) is the kernel
basis of the unit vectors at the bottoms of the chains, for the shift $-d$.

### Diagonal of companion matrices {#krylov-diag-companion}

The functions with suffix `_diag_companion` take for $M$ the block diagonal
matrix $\diag(C_0, C_1, \ldots)$ with `nblocks` blocks, where $C_b$ is the
companion matrix of a monic polynomial $f_b$ of degree $d_b =$ `sizes[b]` $> 0$
(`sizes == NULL`: all one), and $D$ is the sum of the $d_b$. Block $b$ has the
positions $o_b, \ldots, o_b + d_b - 1$, with $o_b = d_0 + \cdots + d_{b-1}$,
which hold the coefficients of a polynomial of degree less than $d_b$, low
degree first, and the product of a row by $M$ multiplies the polynomial of each
block $b$ by $x$ modulo $f_b$.

The polynomials are given by the vector `top` of $D$ entries, denoted here by
$\tau$: $\tau_{o_b + k}$ is the opposite of the coefficient of $x^k$ in $f_b$,
for $0 \le k < d_b$, so that $x^{d_b} = \sum_k \tau_{o_b + k} x^k \bmod f_b$
(`top == NULL`: all zero, that is, $f_b = x^{d_b}$; the entries are reduced
modulo the modulus of `V`). Thus the row of $M$ at the top $o_b + d_b - 1$ of
block $b$ is $\tau$ on this block and zero elsewhere, and the other rows of the
block are the unit vectors of the next position: $M$ is the mosaic companion
matrix with contiguous chains of sizes $d_b$ and `Mtop` the $t \times D$
matrix, with $t$ the number of blocks, whose row $b$ is $\tau$ on chain $b$ and
zero elsewhere, but a row is multiplied by $M$ in $O(D)$ operations instead of
$O(tD)$.

Let $F$ be the $m \times t$ polynomial matrix whose entry $(i, b)$ is the
polynomial of block $b$ of $V_i$: the row $V_i p(M)$ corresponds to the
polynomials $p F_{i,b} \bmod f_b$, so that the kernel is the module of the
vectors $p$ of $m$ polynomials such that $p F_{*,b} = 0 \bmod f_b$ for $0 \le b
< t$. For $t = 1$, these are the Hermite-Padé approximants of $F$ modulo $f_0$.

### Conventions {#krylov-conventions}

- The modulus must be prime.
- The outputs cannot alias the inputs.
- All the matrices must have the same modulus (not checked). An exception is
  raised if the dimensions of the inputs and outputs are not compatible, if the
  number of blocks or chains is negative, or if a size is not positive. The
  entries of `eig` are reduced modulo the modulus of `V`.
- `shift == NULL` means the zero shift; `degrees == NULL` means $\beta_i = D$
  for all $i$. Except for the Krylov matrix functions, degree bounds larger
  than $D$ are replaced by $D$, and the bounds must be valid; the kernel
  functions detect when they are not.
- Valid bounds smaller than $D$ save work: for instance the degree of a known
  polynomial $p$ such that $p(M) = 0$, or $V_i p(M) = 0$ for the bound
  $\beta_i$. For a Jordan matrix, bounds larger than the degree of its minimal
  polynomial (the sum, over its distinct eigenvalues, of their largest block
  size) are replaced by this degree. For a block diagonal matrix of companion
  matrices, whose minimal polynomial is $\operatorname{lcm}(f_0, f_1, \ldots)$,
  bounds larger than $\max(d_b)$ are replaced by it if `top` is zero (all $f_b$
  are powers of $x$), and bounds larger than $d$ if all blocks have the same
  size $d$ and the same polynomial. In other cases where the degree of the
  minimal polynomial is known, it can be given in `degrees`: for instance
  $\max(d_b)$ if some $f_c$ of this degree is divisible by all the $f_b$, as
  for the invariant factors $f_0 \mid f_1 \mid \cdots$ of a Frobenius form.
- Size of the integers (see [](guide/conventions/integer-sizes)): there is no
  condition on the shift, whose entries may be arbitrary `slong` values (they
  are only compared, after an internal normalization); degree bounds must be
  nonnegative (an exception is raised otherwise).

The interface follows the methods `krylov_matrix`, `krylov_basis` and
`krylov_kernel_basis` of SageMath matrices. The reference is [@JNSV17, Section
7].

### Functions {#krylov-functions}

::: function
void nmod_mat_krylov_matrix(nmod_mat_t K, const nmod_mat_t V, const nmod_mat_t M, const slong * shift, const slong * degrees)

Sets `K` to the Krylov matrix $K_{s,\beta}(V, M)$ (see
[](nmod_mat_extra#krylov-matrix)), where $s$ is `shift` and $\beta$ is
`degrees`. The matrix `K` must have $N$ rows and $D$ columns, where $N$ is the
sum of the $\beta_i + 1$ for $0 \le i < m$. The degree bounds need not be
valid, and they are not replaced by $D$ when larger.
:::

::: function
void nmod_mat_krylov_matrix_jordan(nmod_mat_t K, const nmod_mat_t V, nn_srcptr eig, const slong * sizes, slong nblocks, const slong * shift, const slong * degrees)

Same as `nmod_mat_krylov_matrix`, for a Jordan matrix $M$ given by `eig`,
`sizes` and `nblocks` (see [](nmod_mat_extra#krylov-jordan)).
:::

::: function
slong nmod_mat_krylov_basis(nmod_mat_t B, slong * rows, slong * exps, const nmod_mat_t V, const nmod_mat_t M, const slong * shift, const slong * degrees)

Computes the Krylov basis of $K_{s,\beta}(V, M)$ (see
[](nmod_mat_extra#krylov-basis)), where $s$ is `shift` and $\beta$ is
`degrees`, and returns its rank $r$. The first $r$ rows of `B` are set to the
Krylov basis, in priority order, and `(rows[k], exps[k])` to the pair $(i, e)$
of its row $k$, for $0 \le k < r$. The matrix `B` must have $D$ columns and at
least $\min(D, N)$ rows, where $N$ is the sum of the $\beta_i + 1$ ($D$ rows
always suffice); `rows` and `exps` must have room for $r$ entries ($D$ always
suffices).

The validity of the degree bounds is not checked. If they are not valid, the
output is the row rank profile of a matrix which may differ from
$K_{s,\beta}(V, M)$, and some pair $(i, \beta_i)$ appears in it (this can be
checked in $O(r)$).

::: details
The rows are eliminated by chunks, the basis being kept in row echelon form
rather than in reduced form; see [](algorithms/krylov/krylov-bases) and
[](algorithms/krylov/elimination#lu-mode).
:::
:::

::: function
slong nmod_mat_krylov_basis_jordan(nmod_mat_t B, slong * rows, slong * exps, const nmod_mat_t V, nn_srcptr eig, const slong * sizes, slong nblocks, const slong * shift, const slong * degrees)

Same as `nmod_mat_krylov_basis`, for a Jordan matrix $M$ given by `eig`,
`sizes` and `nblocks` (see [](nmod_mat_extra#krylov-jordan)).
:::

::: function
slong nmod_mat_krylov_kernel(nmod_mat_t R, slong * rows, slong * exps, slong * deltas, const nmod_mat_t V, const nmod_mat_t M, const slong * shift, const slong * degrees)

Computes the kernel of the Krylov matrix $K_{s,\beta}(V, M)$ in compact form
(see [](nmod_mat_extra#krylov-kernel)), where $s$ is `shift` and $\beta$ is
`degrees`: on success, returns the rank $r$ of the Krylov matrix, sets
`(rows[k], exps[k])` to the Krylov basis as in `nmod_mat_krylov_basis`,
`deltas[i]` to the minimal degree $\delta_i$ for $0 \le i < m$, and the first
$r$ columns of `R` to the relations $V_i M^{\delta_i} = \sum_k R_{i,k} V_{i_k}
M^{e_k}$, where $(i_k, e_k)$ is `(rows[k], exps[k])`. The matrix `R` must have
$m$ rows and at least $r$ columns ($D$ columns always suffice); `rows` and
`exps` must have room for $r$ entries and `deltas` for $m$ entries.

Returns $-1$ if the degree bounds are found not to be valid (some row $(i,
\beta_i)$ is in the row rank profile); the outputs are then undefined. This
detection is exact.

::: details
See [](algorithms/krylov/krylov-bases) for the computation of the basis, and
[](algorithms/krylov/elimination#relations) for that of the relations.
:::
:::

::: function
slong nmod_mat_krylov_kernel_jordan(nmod_mat_t R, slong * rows, slong * exps, slong * deltas, const nmod_mat_t V, nn_srcptr eig, const slong * sizes, slong nblocks, const slong * shift, const slong * degrees)

Same as `nmod_mat_krylov_kernel`, for a Jordan matrix $M$ given by `eig`,
`sizes` and `nblocks` (see [](nmod_mat_extra#krylov-jordan)).
:::

::: function
void nmod_mat_krylov_matrix_mosaic_companion(nmod_mat_t K, const nmod_mat_t V, const nmod_mat_t Mtop, const slong * sizes, slong nchains, const slong * perm, const slong * shift, const slong * degrees)

Same as `nmod_mat_krylov_matrix`, for a mosaic companion matrix $M$ given by
`Mtop`, `sizes`, `nchains` and `perm` (see
[](nmod_mat_extra#krylov-mosaic-companion)). An exception is raised if a size
is not positive, if `Mtop` is not `nchains` $\times\, D$ or if `perm` is not a
permutation.
:::

::: function
slong nmod_mat_krylov_basis_mosaic_companion(nmod_mat_t B, slong * rows, slong * exps, const nmod_mat_t V, const nmod_mat_t Mtop, const slong * sizes, slong nchains, const slong * perm, const slong * shift, const slong * degrees)

Same as `nmod_mat_krylov_basis`, for a mosaic companion matrix $M$ (see
`nmod_mat_krylov_matrix_mosaic_companion`).
:::

::: function
slong nmod_mat_krylov_kernel_mosaic_companion(nmod_mat_t R, slong * rows, slong * exps, slong * deltas, const nmod_mat_t V, const nmod_mat_t Mtop, const slong * sizes, slong nchains, const slong * perm, const slong * shift, const slong * degrees)

Same as `nmod_mat_krylov_kernel`, for a mosaic companion matrix $M$ (see
`nmod_mat_krylov_matrix_mosaic_companion`).
:::

::: function
void nmod_mat_krylov_matrix_diag_companion(nmod_mat_t K, const nmod_mat_t V, nn_srcptr top, const slong * sizes, slong nblocks, const slong * shift, const slong * degrees)

Same as `nmod_mat_krylov_matrix`, for the block diagonal matrix of companion
matrices $M$ given by `top`, `sizes` and `nblocks` (see
[](nmod_mat_extra#krylov-diag-companion)). An exception is raised if `nblocks`
is negative or if a size is not positive.
:::

::: function
slong nmod_mat_krylov_basis_diag_companion(nmod_mat_t B, slong * rows, slong * exps, const nmod_mat_t V, nn_srcptr top, const slong * sizes, slong nblocks, const slong * shift, const slong * degrees)

Same as `nmod_mat_krylov_basis`, for a block diagonal matrix of companion
matrices $M$ (see `nmod_mat_krylov_matrix_diag_companion`).
:::

::: function
slong nmod_mat_krylov_kernel_diag_companion(nmod_mat_t R, slong * rows, slong * exps, slong * deltas, const nmod_mat_t V, nn_srcptr top, const slong * sizes, slong nblocks, const slong * shift, const slong * degrees)

Same as `nmod_mat_krylov_kernel`, for a block diagonal matrix of companion
matrices $M$ (see `nmod_mat_krylov_matrix_diag_companion`).
:::

## Multivariate Krylov bases and kernels {#multi-krylov}

Let $M_0, \ldots, M_{r-1}$ be $D \times D$ matrices over $\K = \Z/p\Z$ which
commute pairwise, and $F$ an $m \times D$ matrix, with rows $f_0, \ldots,
f_{m-1}$. The row of the monomial $X^e \varepsilon_i$ of $\K[X_0, \ldots,
X_{r-1}]^m$ is

$$ f_i M_0^{e_0} \cdots M_{r-1}^{e_{r-1}}, $$

and the *syzygies* are the vectors $p = (p_0, \ldots, p_{m-1})$ of polynomials
such that $\sum_i f_i p_i(M) = 0$; they form a submodule of $\K[X]^m$ of finite
codimension.

**Orders.** The monomials are compared by a module order built on a monomial
order `ord` of $\K[X]$: `ORD_LEX`, `ORD_DEGLEX` or `ORD_DEGREVLEX` (FLINT's
`ordering_t`, with FLINT's meaning: $X_0$ is the most significant variable),
and a module ordering `mord` (see [](module_ordering), which also says how the
shifts give the Schreyer orders):

- With `mord == MOD_ORD_TOP` (term over position, with shifts $s_i$ in $\N^r$):
  $X^a \varepsilon_i < X^b \varepsilon_j$ iff $X^{a + s_i} < X^{b + s_j}$, or
  these are equal and $i < j$; `shift` is the $m \times r$ array (row-major,
  row $i$ is $s_i$) or `NULL` for the zero shift.
- With `mord == MOD_ORD_POT` (position over term, no shift): $X^a
  \varepsilon_i < X^b \varepsilon_j$ iff $i < j$, or $i = j$ and $X^a < X^b$.

On ties, the larger position is the larger monomial (as the `ROW_LOWER` pivots
of [](nmod_poly_mat_forms#matrix-forms)). For $r = 1$, TOP with shift $s$ gives
the priority $(s_i + e, i)$ of [](nmod_mat_extra#krylov), and POT the
Hermite-type shift.

An exception is raised if `ord` or `mord` is not one of these values. The
modulus $p$ must be prime (not checked).

Size of the integers: an exception is raised if the sum of the entries of some
$s_i$ exceeds `WORD_MAX / 2`, and the total degrees of the input polynomials,
if any, are assumed to be at most `WORD_MAX / 2`; then no overflow occurs.

**Output.** The *monomial basis* is the set of monomials whose row is not a
linear combination of the rows of the smaller monomials; it is closed under
division, has $\delta \le D$ elements, and their rows $B$ are a basis of the
row space of all the rows. The minimal monomials $\nu_j$ not in the basis
(`nlm` $\le r \delta + m$ of them) are the leading monomials of the reduced
Gröbner basis of the syzygy module, which is formed by the vectors

$$ \nu_j - \sum_t R_{j,t} b_t, \quad \text{where} \quad
   \operatorname{row}(\nu_j) = \sum_t R_{j,t} \operatorname{row}(b_t). $$

The result is stored in a `nmod_mat_multi_krylov_t`: basis monomials in
increasing order (`bexp`, `bpos`: exponents and positions), their rows `B`
($\delta \times D$), minimal monomials in increasing order (`lexp`, `lpos`),
and `R` (`nlm` $\times\, \delta$).

**Commutation.** The commutation of the $M_k$ is not checked beforehand. If
they do not commute, the row of a monomial depends on the order of the products
which form it, and the functions still terminate and stay within their memory:
either the computation meets a state which is impossible for commuting matrices
(a row found independent while the row of one of its divisors $X^e / X_k$ was
found dependent), and then raises an exception (`FLINT_ERROR`, "the matrices do
not commute") after freeing its memory, `res` (and `Q` for the functions which
set one) being unchanged; or it returns an output which is not specified. Which
of the two happens is not specified either (the state can only be met on the
rows computed speculatively, see
[](algorithms/krylov/multivariate#non-commuting), and on random matrices it is
rare unless the field is very small): the exception proves that
the matrices do not commute, while a normal return does not prove that they
commute. For multiplication matrices, see `nmod_mat_mulmat_probably_commute`
for a randomized check.

For one variable ($r = 1$), use the univariate functions of
[](nmod_mat_extra#krylov) instead: they compute powers of $M$ and have their
own scheduling, and the functions here do not dispatch to them.

The notation and terminology above is close to [@NS20].

::: summary algorithms/krylov/multivariate :::

::: type
nmod_mat_multi_krylov_struct
nmod_mat_multi_krylov_t

Result of the multivariate Krylov functions (see
[](nmod_mat_extra#multi-krylov)). The fields are:

- `nvars`: number of variables $r$;
- `m`: number of positions;
- `D`: dimension;
- `rank`: size $\delta$ of the monomial basis;
- `bexp`: exponents of the basis monomials, `rank` $\times$ `nvars`, row-major:
  the exponent of $X_k$ in $b_t$ is `bexp[t * nvars + k]`;
- `bpos`: positions of the basis monomials, `rank` entries;
- `B`: their rows, `rank` $\times$ `D`;
- `nlm`: number of minimal monomials not in the basis;
- `lexp`: their exponents, `nlm` $\times$ `nvars`, row-major (as `bexp`);
- `lpos`: their positions, `nlm` entries;
- `R`: relations, `nlm` $\times$ `rank` ($0 \times 0$ for the function
  `nmod_mat_multi_krylov_basis`).

A `nmod_mat_multi_krylov_t` is an array of one `nmod_mat_multi_krylov_struct`.
:::

::: function
void nmod_mat_multi_krylov_init(nmod_mat_multi_krylov_t res)

Initializes `res` (empty result). The functions set the modulus of `B` and `R`
to that of `F`: `res` can be used again with any modulus.
:::

::: function
void nmod_mat_multi_krylov_clear(nmod_mat_multi_krylov_t res)

Clears `res`.
:::

::: function
void nmod_mat_multi_krylov_basis(nmod_mat_multi_krylov_t res, const nmod_mat_t F, const nmod_mat_struct * M, slong nvars, ordering_t ord, module_ordering_t mord, const slong * shift)

Computes the monomial basis and the minimal monomials not in it (see
[](nmod_mat_extra#multi-krylov)) for the `nvars` commuting $D \times D$
matrices `M[0], ..., M[nvars-1]` and the $m \times D$ matrix `F`, for the order
given by `ord`, `mord` and `shift`, and stores them in `res` (`R` is set to $0
\times 0$), with the modulus of `F`. The `M[k]` must have the modulus of `F`
(not checked).
An exception is raised if `nvars < 1`, if a matrix `M[k]` is not $D \times D$,
if a shift entry is negative, if a shift is given with `mord == MOD_ORD_POT`,
or if the matrices are found not to commute (see
[](nmod_mat_extra#multi-krylov)).
:::

::: function
void nmod_mat_multi_krylov_kernel(nmod_mat_multi_krylov_t res, const nmod_mat_t F, const nmod_mat_struct * M, slong nvars, ordering_t ord, module_ordering_t mord, const slong * shift)

Same as `nmod_mat_multi_krylov_basis`, with also the relations `R`: the reduced
Gröbner basis of the syzygy module in compact form.
:::

## Multiplication matrices in a monomial basis {#mulmat}

Let $N$ be a submodule of $\K[X]^m$, $X = (X_0, \ldots, X_{r-1})$, such that
$\K[X]^m / N$ has finite dimension $D$, and $<$ a module order (see
[](nmod_mat_extra#multi-krylov)). The monomials which are not leading monomials
of elements of $N$ (the *standard monomials*) form a basis $s_0 < \cdots <
s_{D-1}$ of $\K[X]^m / N$, closed under division.

The matrix $M_k$ of the multiplication by $X_k$ in this basis, acting on row
vectors (row $t$ is the coordinate vector of $X_k s_t$), is a mosaic companion
matrix (see [](nmod_mat_extra#krylov)): the positions are split into the chains
$s, X_k s, \ldots, X_k^{d-1} s$, one for each standard monomial $s$ not
divisible by $X_k$ ($X_k^d s$ not standard); the row of a monomial which is not
the top of its chain is a unit vector, and the row of the top $t$ is the
coordinate vector of the normal form of the monomial $X_k t$, which is in the
*border* of the basis. With $F$ the $m \times D$ matrix of the coordinate
vectors of $\varepsilon_0, \ldots, \varepsilon_{m-1}$, the syzygy module of $F$
and $M_0, \ldots, M_{r-1}$ (see [](nmod_mat_extra#multi-krylov)) is $N$.

A `nmod_mat_mulmat_t` stores the basis, `F`, and the matrices $M_k$ by their
chains and top rows, in the following *canonical form*: the basis monomials in
increasing order; for each $k$, the chains of $X_k$ in increasing order of
their bottom monomial, each given from its bottom to its top by the indices of
its monomials in the basis (`perm`, as for
`nmod_mat_krylov_kernel_mosaic_companion`) and its size, and row $b$ of
`Mtop[k]` is the row of $M_k$ at the top of the chain $b$. This form only
matters for the outputs (the functions which set a `nmod_mat_mulmat_t` give it)
and for `nmod_mat_mulmat_equal`, which compares the fields: the other functions
which take a `nmod_mat_mulmat_t` as input read only the matrices (`nvars`, `D`,
the chains and the top rows) and `F`, never the basis (`exp`, `pos`), and
accept chains in any order with any permutation of the positions (see
`nmod_mat_multi_krylov_kernel_mosaic_companion`).

It is computed from a reduced Gröbner basis of $N$ by the recurrence of the
first step of the FGLM algorithm [@FGLM93], called the *border recurrence*
below: see [](algorithms/krylov/multiplication-matrices#border-recurrence). The
multivariate Krylov functions below give it for their output, for which the
cost of this recurrence is negligible compared with the kernel. The change of
order of [](nmod_mpoly_extra) runs it only for the top rows that the kernel
uses.

**Commutation.** The recurrence can be run on any family $G$ of vectors with
the shape of a reduced Gröbner basis: leading monomials which are the minimal
generators of a monomial module of finite codimension, the other monomials
standard. Its matrices $M_k$ commute if and only if $G$ is a Gröbner basis (of
the module it generates), see
[](algorithms/krylov/multiplication-matrices#commutation). This is not checked
by the functions which take these matrices as input: if the matrices do not
commute, they raise an exception or return an output which is not specified
(see [](nmod_mat_extra#multi-krylov)); see also
`nmod_mat_mulmat_probably_commute`.

The matrices are an input of the multivariate Krylov kernel, given by their
chains and top rows (`nmod_mat_multi_krylov_kernel_mosaic_companion`) or by a
`nmod_mat_mulmat_t` (`nmod_mat_multi_krylov_kernel_mulmat`), the products by
the $M_k$ costing $O(c_k D)$ operations per row, for $c_k$ chains, instead of
$O(D^2)$: with another order, this is a *change of order*, the problem solved
by the FGLM algorithm, here by the blocked elimination of the multivariate
Krylov kernel, with output in the same form, which can be the input of the next
change.

::: summary algorithms/krylov/multiplication-matrices :::

::: type
nmod_mat_mulmat_struct
nmod_mat_mulmat_t

Multiplication matrices in a monomial basis (see [](nmod_mat_extra#mulmat)).
The fields are:

- `nvars`: number of variables $r$;
- `m`: number of positions;
- `D`: dimension: number of basis monomials;
- `exp`: exponents of the basis monomials, `D` $\times$ `nvars`, row-major: the
  exponent of $X_k$ in $s_t$ is `exp[t * nvars + k]`;
- `pos`: positions of the basis monomials, `D` entries;
- `nchains`: number of chains of each variable, `nvars` entries;
- `sizes`: sizes of the chains of $X_k$ at `k * D` (`nchains[k]` of them);
- `perm`: basis indices of the chains of $X_k$ at `k * D` (`D` of them);
- `Mtop`: top rows: `Mtop[k]` is `nchains[k]` $\times$ `D`;
- `F`: coordinates of $\varepsilon_0, \ldots, \varepsilon_{m-1}$, `m` $\times$
  `D`.

A `nmod_mat_mulmat_t` is an array of one `nmod_mat_mulmat_struct`.
:::

::: function
void nmod_mat_mulmat_init(nmod_mat_mulmat_t Q)

Initializes `Q` (empty, `nvars = 0`). As for `nmod_mat_multi_krylov_t`, the
functions which set `Q` set its modulus.
:::

::: function
void nmod_mat_mulmat_clear(nmod_mat_mulmat_t Q)

Clears `Q`.
:::

::: function
int nmod_mat_mulmat_equal(const nmod_mat_mulmat_t Q1, const nmod_mat_mulmat_t Q2)

Returns 1 if `Q1` and `Q2` are equal (same basis, chains, top rows and `F`,
with the same modulus), 0 otherwise.
:::

::: function
void nmod_mat_mulmat_get_dense(nmod_mat_struct * M, const nmod_mat_mulmat_t Q)

Sets `M[k]`, for `0 <= k < Q->nvars`, to the $D \times D$ matrix of the
multiplication by $X_k$ (already initialized with these dimensions and the
modulus of `Q`).
:::

::: function
int nmod_mat_mulmat_probably_commute(const nmod_mat_mulmat_t Q, flint_rand_t state)

Randomized test of the commutation of the matrices $M_k$ of `Q` (see
[](nmod_mat_extra#mulmat)): for one row vector $v$ with uniformly random
entries (drawn from `state`), compares $v M_k M_l$ and $v M_l M_k$ for all $k <
l$, and returns 0 at the first difference, 1 otherwise. The modulus $p$ must be
prime.

What is proven: if 0 is returned, the matrices do not commute ($v$ is a
certificate); if the matrices commute, 1 is returned. If they do not commute, 1
is returned with probability at most $1 / p$ over the choice of $v$, so that
over a small field a return value 1 is weak evidence: $t$ calls (with
independent vectors) all return 1 with probability at most $p^{-t}$ for
matrices which do not commute.

::: details
The comparisons are done by $r^2$ products of a row by an $M_k$ ($O(c_k D)$
operations each, for $c_k$ chains).

The bound $1 / p$ comes from the fact that $v C = 0$ for a fraction
$p^{-\rank(C)}$ of the vectors $v$, with $C = M_k M_l - M_l M_k$ nonzero.

For `Q` obtained by the border recurrence from a family $G$ with the shape of a
reduced Gröbner basis (see
[](algorithms/krylov/multiplication-matrices#commutation)), 0 proves that $G$
is not a Gröbner basis, and 1 means that it is one, with this probability of
error.
:::
:::

::: function
void nmod_mat_multi_krylov_kernel_border(nmod_mat_multi_krylov_t res, nmod_mat_mulmat_t Q, const nmod_mat_t F, const nmod_mat_struct * M, slong nvars, ordering_t ord, module_ordering_t mord, const slong * shift)

Same as `nmod_mat_multi_krylov_kernel`, and if `Q` is not `NULL`, sets `Q` to
the multiplication matrices of $\K[X]^m / N$, $N$ being the syzygy module, in
the basis of its standard monomials for the order of the call (the basis of
`res`).

::: details
The matrices of `Q` are the rows of `F` and of the $M_k$ restricted to the row
space of the Krylov matrix, in the basis `res->B` of this space. That is, `Q->F
res->B = F` and `N_k res->B = res->B M_k`, `N_k` being the matrices of `Q`.
They are obtained from the output by the border recurrence (see
[](algorithms/krylov/multiplication-matrices#border-recurrence)): their top
rows are the normal forms of the monomials of the border of the basis.
:::
:::

::: function
void nmod_mat_multi_krylov_kernel_mosaic_companion(nmod_mat_multi_krylov_t res, nmod_mat_mulmat_t Q, const nmod_mat_t F, const nmod_mat_struct * Mtop, const slong * sizes, const slong * nchains, const slong * perm, slong nvars, ordering_t ord, module_ordering_t mord, const slong * shift)

Same as `nmod_mat_multi_krylov_kernel_border`, for the `r = nvars` mosaic
companion matrices $M_0, \ldots, M_{r-1}$ given by their chains and top rows,
each as `M` for `nmod_mat_krylov_kernel_mosaic_companion` (see
[](nmod_mat_extra#krylov)), in the layout of the fields of a
`nmod_mat_mulmat_t`, `D` being the number of columns of `F`: $M_k$ has
`nchains[k]` chains, of sizes `sizes[k D], ..., sizes[k D + nchains[k] - 1]`,
whose positions, chain after chain and each from its bottom to its top, are
`perm[k D], ..., perm[k D + D - 1]`, and row $b$ of `Mtop[k]` (`nchains[k]`
$\times$ `D`) is the row of $M_k$ at the top of the chain $b$. `sizes == NULL`
means that all the chains have size one (then `nchains[k] = D` for all `k`),
and `perm == NULL` that all the permutations are the identity.

Only `F`, the chains and the top rows are read: the chains can be in any order,
with any permutation of the positions (the canonical form of
[](nmod_mat_extra#mulmat) is not required), and they can be the fields of `Q`,
which is written once they have been read. If `Q` is not `NULL`, it is set as
by `nmod_mat_multi_krylov_kernel_border`, in canonical form.

The $M_k$ must commute (if they do not, an exception is raised or the output is
not specified, see [](nmod_mat_extra#multi-krylov) and
`nmod_mat_mulmat_probably_commute`), and have the modulus of `F`, which must be
prime.

::: details
A row is multiplied by $M_k$ in `O(nchains[k] D)` operations.

An exception is raised as by `nmod_mat_multi_krylov_basis` for `nvars`, `mord`,
`shift` and the commutation, if for some `k`, `nchains[k] > D` or `Mtop[k]` is
not `nchains[k]` $\times$ `D`, and as by
`nmod_mat_krylov_kernel_mosaic_companion` if a size is not positive, if the
sizes of the chains of some $M_k$ do not sum to `D`, or if some `perm + k D` is
not a permutation of `0, ..., D-1`.
:::
:::

::: function
void nmod_mat_multi_krylov_kernel_mulmat(nmod_mat_multi_krylov_t res, nmod_mat_mulmat_t Qout, const nmod_mat_mulmat_t Qin, ordering_t ord, module_ordering_t mord, const slong * shift)

Same as `nmod_mat_multi_krylov_kernel_mosaic_companion`, for the matrices and
the rows `F` given by `Qin`, with `Qout` (which can be `NULL`, or `Qin`)
instead of `Q`: the arguments are `Qin->F`, `Qin->Mtop`, `Qin->sizes`,
`Qin->nchains`, `Qin->perm` and `nvars = Qin->nvars`, and the basis of `Qin`
(`exp`, `pos`) is not read.

With a monomial order `ord` and `mord`, `shift` different from those of `Qin`,
`res` is the reduced Gröbner basis of $N$ for this order in compact form, and
`Qout` the multiplication matrices in the basis of the standard monomials for
this order, which can be the input of the next change of order.
:::

## Multivariate Krylov kernels for structured matrices {#multi-krylov-structured}

The kernel of [](nmod_mat_extra#multi-krylov) for commuting matrices $M_0,
\ldots, M_{r-1}$ given by their structure: the matrices $M_k$ are not formed,
and a row is multiplied by $M_k$ in $O(D)$ operations ($O(D^{3/2})$ for the
Kronecker products). The output is that of `nmod_mat_multi_krylov_kernel` for
the matrices $M_k$ described below, with the same orders (`ord`, `mord`,
`shift`), the same exceptions, and the modulus of `F`, which must be prime (not
checked); an exception is also raised if the dimensions or the moduli of the
inputs do not match, or if `exps == NULL` and a block has size larger than
one.

The functions with `ideal` in their name take $m = 1$ and the row `F` given
below: the syzygies then form an ideal of $\K[X_0, \ldots, X_{r-1}]$, whose
reduced Gröbner basis for `ord` is given by `res`: its elements are $\nu_j -
\sum_t R_{j,t} b_t$, with leading monomials $\nu_j$ (`lexp`) and the monomial
basis $b_t$ (`bexp`) as normal set.

**Points.** `pts` is an $r \times D$ matrix whose column $j$ is a point
$\alpha_j$ of $\K^r$ (points may be repeated), and $M_k$ is diagonal, with the
$k$-th coordinates of the points. The syzygies are the vectors $p$ such that
$\sum_i F_{i,j} p_i(\alpha_j) = 0$ for all $j$. With $F = (1, \ldots, 1)$, this
is the vanishing ideal of the points; the rows `B` are then the values of the
monomials of the basis at the points.

**Staircases.** A *staircase* $S$ is a finite set of exponent vectors of $\N^r$
closed under division ($s$ in $S$ and $s_k > 0$ imply $s - e_k$ in $S$), given
by its $D$ elements as the rows of a $D \times r$ array `exps` (row-major, any
order; the $j$-th one is $s_j$). It is the set of exponents of the monomials
outside a monomial ideal $J$ of finite codimension, and $X^{s_0}, \ldots,
X^{s_{D-1}}$ is a basis of $\K[X] / J$; $M_k$ is the matrix of the
multiplication by $X_k$ in this basis: its row $j$ is the unit vector of the
position of $s_j + e_k$ if this exponent is in $S$, and zero otherwise.
Identifying the row $i$ of $F$ with the polynomial $f_i = \sum_j F_{i,j}
X^{s_j}$, the syzygies are the $p$ such that $\sum_i p_i f_i = 0 \bmod J$
(multivariate Hermite-Padé approximation; for $r = 1$ and $S = \{0, \ldots,
D-1\}$, the approximants at order $D$).

The helpers `nmod_mat_multi_krylov_staircase_box`,
`nmod_mat_multi_krylov_staircase_degree` and
`nmod_mat_multi_krylov_staircase_gens` give the staircases of the ideals
$(X_0^{d_0}, \ldots, X_{r-1}^{d_{r-1}})$ (a box), $(X_0, \ldots,
X_{r-1})^{\mathit{deg} + 1}$ (the total degree at most `deg`) and of a monomial
ideal given by generators, in increasing order for `ORD_LEX` ($X_0$ most
significant).

**Points with multiplicities.** There are $t$ blocks: block $b$ has a point
$\alpha_b$, column $b$ of the $r \times t$ matrix `pts` (points may be
repeated), and a staircase $S_b$ of $D_b =$ `sizes[b]` $> 0$ exponents
(`sizes == NULL`: all one), the rows of `exps` for the blocks being given one
after the other (`exps == NULL`: all zero, for blocks of size one), with $D =
D_0 + \cdots + D_{t-1}$. The position of the exponent $s$ of block $b$
corresponds to the functional $L_{b,s}$: $p$ maps to the coefficient of $(X -
\alpha_b)^s$ in $p$, and $M_k$ is block diagonal, its block $b$ being
$\alpha_{b,k} I$ plus the matrix of $X_k$ for the staircase $S_b$ (see above).
Identifying the block $b$ of row $i$ of $F$ with the polynomial $f_{i,b}(Y) =
\sum_s F_{i,(b,s)} Y^s$, the syzygies are the $p$ such that

$$ \sum_i p_i(\alpha_b + Y) f_{i,b}(Y) = 0 \bmod J_b \quad \text{for all } b, $$

$J_b$ being the monomial ideal of $S_b$. With $F$ having a one at the position
of the exponent $0$ of each block, and zeros elsewhere, this is the ideal of
the polynomials $p$ such that $L_{b,s}(p) = 0$ for all $b$ and $s$ in $S_b$,
the intersection of the ideals generated by the $(X - \alpha_b)^e$ for $e$
outside $S_b$ (vanishing ideal with multiplicities); the rows `B` then hold the
values of the functionals at the monomials of the basis.

**Kronecker products.** `N[0], ..., N[r-1]` are $d \times d$ matrices $N_0,
\ldots, N_{r-1}$ which commute pairwise (if they do not, neither do the $M_k$:
see [](nmod_mat_extra#multi-krylov) for what happens then), $D = d^2$, and
$M_k = I_d \otimes N_k$: a row of length $D$ is a $d \times d$ matrix $A$
stored row by row, and its product by $M_k$ is $A N_k$, also stored row by row.
Identifying the row $i$ of $F$ with the $d \times d$ matrix $F_i$, the syzygies
are the $p$ such that $\sum_i F_i p_i(N_0, \ldots, N_{r-1}) = 0$. With $F$ the
identity matrix $I_d$ stored row by row ($m = 1$), they form the ideal of the
polynomials $p$ such that $p(N_0, \ldots, N_{r-1}) = 0$, and the rows `B` are
the matrices $N^e$ for the monomials $X^e$ of the basis.

::: warning
Memory for the Kronecker products: about $2 D^2 = 2 d^4$ words are allocated at
once, even if the rank (the number of monomials of the basis) is much smaller
than $D$; without enough memory, this stops the program (FLINT's "Unable to
allocate memory"). For 64-bit words, this is about 1.6 GB for $d = 100$ and 10
GB for $d = 160$, although on most systems only the part needed for the actual
rank is then really used.
:::

::: summary algorithms/krylov/structured :::

::: function
void nmod_mat_multi_krylov_kernel_points(nmod_mat_multi_krylov_t res, const nmod_mat_t F, const nmod_mat_t pts, ordering_t ord, module_ordering_t mord, const slong * shift)

Computes the kernel (see [](nmod_mat_extra#multi-krylov-structured)) for `F`
($m \times D$) and the matrices $M_k$ of the `nvars = pts->r` coordinates of
the points given by the columns of `pts` (`nvars` $\times\, D$, with the
modulus of `F`).
:::

::: function
void nmod_mat_multi_krylov_ideal_points(nmod_mat_multi_krylov_t res, const nmod_mat_t pts, ordering_t ord)

Reduced Gröbner basis for `ord` of the vanishing ideal of the points given by
the columns of `pts` ($F = (1, \ldots, 1)$, see
[](nmod_mat_extra#multi-krylov-structured)).
:::

::: function
void nmod_mat_multi_krylov_kernel_staircase(nmod_mat_multi_krylov_t res, const nmod_mat_t F, const slong * exps, slong nvars, ordering_t ord, module_ordering_t mord, const slong * shift)

Computes the kernel (see [](nmod_mat_extra#multi-krylov-structured)) for `F`
($m \times D$) and the matrices $M_k$ of the multiplications by the `nvars`
variables modulo the monomial ideal of the staircase given by the $D$ exponent
vectors of `exps` ($D \times$ `nvars`, row-major). An exception is raised if an
exponent is negative, or if `exps` has a repeated exponent or is not closed
under division.
:::

::: function
slong nmod_mat_multi_krylov_staircase_box(slong * exps, const slong * dims, slong nvars)

Writes in `exps` (unless it is `NULL`) the exponent vectors of the staircase of
the box `0 <= e_k < dims[k]` (`nvars` entries in `dims`), in increasing order
for `ORD_LEX`, and returns their number, the product of the `dims[k]` (zero if
some `dims[k] <= 0`). `exps` must have room for this number of rows of `nvars`
entries. An exception is raised if `nvars < 1`.
:::

::: function
slong nmod_mat_multi_krylov_staircase_degree(slong * exps, slong deg, slong nvars)

Same as `nmod_mat_multi_krylov_staircase_box` for the exponents of total degree
at most `deg`: `binomial(deg + nvars, nvars)` of them (zero if `deg < 0`).
:::

::: function
slong nmod_mat_multi_krylov_staircase_gens(slong * exps, const slong * gens, slong ngens, slong nvars)

Same as `nmod_mat_multi_krylov_staircase_box` for the exponents of the
monomials outside the ideal generated by the `ngens` monomials whose exponent
vectors are the rows of `gens` (`ngens` $\times$ `nvars`, row-major,
nonnegative entries). Returns `-1` (and writes nothing) if this set is
infinite, that is, if the generators do not include a power of each variable.
An exception is raised if `nvars < 1`, if `ngens < 0` or if an exponent is
negative.

::: details
Cost `O(D ngens nvars^2)` operations on integers, where `D` is the number of
exponents found.
:::
:::

::: function
void nmod_mat_multi_krylov_kernel_jordan(nmod_mat_multi_krylov_t res, const nmod_mat_t F, const nmod_mat_t pts, const slong * exps, const slong * sizes, ordering_t ord, module_ordering_t mord, const slong * shift)

Computes the kernel (see [](nmod_mat_extra#multi-krylov-structured)) for `F`
($m \times D$) and the matrices $M_k$ of the `nvars = pts->r` variables for the
points with multiplicities given by `pts` (`nvars` $\times\, t$, `t = pts->c`
blocks, with the modulus of `F`), `sizes` and `exps`. An exception is raised if
$D$ is not the sum of the sizes, if a size is not positive, or if a staircase
is not valid (see `nmod_mat_multi_krylov_kernel_staircase`).
:::

::: function
void nmod_mat_multi_krylov_ideal_jordan(nmod_mat_multi_krylov_t res, const nmod_mat_t pts, const slong * exps, const slong * sizes, ordering_t ord)

Reduced Gröbner basis for `ord` of the vanishing ideal with multiplicities
given by `pts`, `exps` and `sizes` (`F` has a one at the exponent $0$ of each
block, see [](nmod_mat_extra#multi-krylov-structured)).
:::

::: function
void nmod_mat_multi_krylov_kernel_kronecker(nmod_mat_multi_krylov_t res, const nmod_mat_t F, const nmod_mat_struct * N, slong nvars, ordering_t ord, module_ordering_t mord, const slong * shift)

Computes the kernel (see [](nmod_mat_extra#multi-krylov-structured)) for `F`
($m \times d^2$) and the matrices $M_k = I_d \otimes N_k$ for the `nvars`
commuting $d \times d$ matrices `N[0], ..., N[nvars-1]`, with the modulus of
`F`. An exception is raised if the `N[k]` are not all $d \times d$, if `F` does
not have $d^2$ columns, or if the matrices are found not to commute (see
[](nmod_mat_extra#multi-krylov)).
:::

::: function
void nmod_mat_multi_krylov_ideal_kronecker(nmod_mat_multi_krylov_t res, const nmod_mat_struct * N, slong nvars, ordering_t ord)

Reduced Gröbner basis for `ord` of the ideal of the polynomials $p$ such that
$p(N_0, \ldots, N_{r-1}) = 0$, for `nvars` commuting $d \times d$ matrices
`N[0], ..., N[nvars-1]` (`F` is $I_d$ stored row by row, see
[](nmod_mat_extra#multi-krylov-structured)).
:::
