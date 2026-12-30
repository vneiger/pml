---
title: nmod_poly_mat_approximant.h
header: nmod_poly_mat_approximant.h
extra-headers: nmod_poly_mat_extra
description: Approximant bases and M-Padé bases of polynomial matrices, in shifted ordered weak Popov or Popov form.
category: Approximant, interpolant, kernel and relation bases
order: 10
---

Computation and verification of minimal approximant bases of univariate
polynomial matrices, and computation of M-Padé bases.

::: summary algorithms/bases/mbasis :::
::: summary algorithms/bases/pmbasis :::
::: summary algorithms/bases/general-orders :::

## Definitions and conventions {#conventions}

### Approximant basis {#approximant-basis}

Consider:

- an $m \times n$ matrix of univariate polynomials $F$,
- an approximation order $d$ (list of $n$ nonnegative integers).

Then an *approximant basis* for $(F,d)$ is a matrix over the univariate
polynomials whose rows form a basis for the following module:

$$ \{ p \in \K[X]^{1 \times m} \mid
      \text{the column } j \text{ of } p F \text{ is } 0
      \text{ modulo } X^{d_j} \}. $$

Note that such a matrix is square, $m \times m$, and nonsingular. Its
determinant has the form $\lambda X^k$ for some nonzero constant $\lambda$ and
some $0 \le k \le d_0 + d_1 + \cdots + d_{n-1}$.

An order $d_j = 0$ means no condition on the column $j$. With no condition at
all (all orders zero, or $n = 0$), every vector is an approximant and the
approximant basis is the identity matrix.

### Shifted minimal approximant basis {#shifted-minimal}

Starting from the definition of an approximant basis, consider further:

- a degree shift $s$ (a list of $m$ integers).

Then an approximant basis for $(F,d)$ is said to be *a shift-minimal* (resp. *a
shift-ordered weak Popov*, resp. *the shift-Popov*) approximant basis if it is
in shift-reduced form (resp. in shift-ordered weak Popov form, resp. in
shift-Popov form). See [](nmod_poly_mat_forms#matrix-forms) for definitions of
these forms.

### Parameters {#parameters}

All functions compute left approximant bases (approximants operate on the left
of the matrix $F$; the basis elements are the rows of the matrix).

Most functions below use the following parameters.

- `appbas` (output): the output approximant basis, initialized with dimensions
  $m \times m$ for `pmat` of size $m \times n$ (cannot alias `pmat`);
- `pmat` (input): the input polynomial matrix (no restriction);
- `order` (input): the input order (list of nonnegative integers, length must
  be the number of columns of `pmat`; a single nonnegative integer for the
  functions with a uniform order);
- `shift` (input and output): in input, the input shift; in output, the output
  shifted row degree of `appbas` (list of integers, length must be the number
  of rows of `pmat`; it cannot be `NULL`).

### Order zero {#order-zero}

When there is no condition (uniform order 0, all orders 0, or no column), all
functions return the identity matrix, which is the `shift`-Popov approximant
basis for every `shift`, and leave `shift` unchanged (it is the `shift`-row
degree of the identity); they do not read the coefficients of `pmat`. This is
for the convenience of callers whose order may be zero.

Negative orders are invalid: `nmod_poly_mat_approximant_basis` and the Krylov
functions below throw an exception, the other functions only check this with
`FLINT_ASSERT`.

## General interfaces for approximant basis computation and verification {#general-interfaces}

::: function
void nmod_poly_mat_approximant_basis(nmod_poly_mat_t P, slong * rdeg, const nmod_poly_mat_t F, const slong * orders, const slong * shift, poly_mat_form_t form)

General interface for approximant basis computation.

Computes a `shift`-ordered weak Popov approximant basis `P` of `F` at order
`orders[b]` for column `b`, or the `shift`-Popov one if `form` is `POPOV`; with
`form` among `NONE`, `REDUCED`, `WEAK_POPOV`, `ORD_WEAK_POPOV`, the basis is
`shift`-ordered weak Popov, which implies these forms. Left approximants
(rows), `ROW_LOWER` pivots.

- `P` (output): approximant basis, initialized with dimensions $m \times m$ (an
  exception is thrown otherwise);
- `rdeg` (output): the `shift`-row degree of `P` (length $m$), or `NULL`; it
  may alias `shift`;
- `F` (input): input polynomial matrix, $m \times n$;
- `orders` (input): list of $n$ nonnegative integers (0: no condition on that
  column; an exception is thrown if one is negative);
- `shift` (input): input shift (length $m$), or `NULL` for the zero shift;
- `form` (input): required form for the output basis (see `poly_mat_form_t`),
  at most `POPOV` (an exception is thrown otherwise).

::: details
The algorithm is a divide and conquer on the sum $D$ of the orders, whose nodes
call `nmod_poly_mat_pmbasis` or `nmod_poly_mat_approximant_basis_krylov`: see
[](algorithms/bases/general-orders). For `POPOV`, unless the basis found is
already in `shift`-Popov form, it is normalized as in
`nmod_poly_mat_popov_from_weak_popov`, or via a second basis: see
[](algorithms/bases/general-orders#popov).

**Size of the integers** (see [](guide/conventions/integer-sizes)): each entry
of the shift increases by at most `D` during the computation; it is assumed
that `max(shift) + D <= WORD_MAX` for the input `shift`.
:::
:::

::: function
int nmod_poly_mat_is_approximant_basis(const nmod_poly_mat_t appbas, const nmod_poly_mat_t pmat, slong order, const slong * shift, orientation_t orient)

Verifies if a matrix is a minimal approximant basis. This checks whether the
matrix `appbas` is a `shift`-minimal approximant basis for `(pmat,order)`, in
ordered weak Popov form, where `order` is a single integer. For the moment,
only left approximants are supported, that is, `orient` must be `ROW_LOWER` or
`ROW_UPPER` (an exception is thrown otherwise).

- `appbas` (input): approximant basis;
- `pmat` (input): polynomial matrix;
- `order` (input): order;
- `shift` (input): shift, or `NULL` for the zero shift;
- `orient` (input): indicates the orientation and the definition of pivots.

Returns 1 if this is the case, and 0 otherwise, in particular if the dimensions
of `appbas` are not the right ones.

::: details
This follows ideas from [@GN2018, Algorithm 1]; see
[](algorithms/bases/verification#approximants). The function checks that:

- `appbas` has as many rows and columns as `pmat` has rows;
- `appbas` is in `shift`-ordered weak Popov form;
- the rows of `appbas` are approximants;
- the determinant of `appbas` has the form $\lambda X^k$ for a nonzero constant
  $\lambda$, where $k$ is the sum of its diagonal degrees;
- $[P(0) \;\; C]$ has full rank, where $P$ is `appbas` and $C$ is the
  coefficient of degree `order` of `appbas * pmat`.
:::
:::

## M-Basis algorithm (uniform approximant order) {#mbasis}

The core of these functions is implemented with `nmod_mat_poly_t` type, for
efficiency reasons. The bulk of the documentation can be found in
[](nmod_mat_poly#mbasis) and [](algorithms/bases/mbasis).

::: function
void nmod_poly_mat_mbasis(nmod_poly_mat_t appbas, slong * shift, const nmod_poly_mat_t pmat, slong order)

Computes a `shift`-ordered weak Popov approximant basis for `(pmat,order)`, as
`nmod_mat_poly_mbasis` (see [](nmod_mat_poly#mbasis)), reading `pmat` and
writing `appbas` directly. `appbas` must be initialized with dimensions
$m \times m$, for `pmat` of size $m \times n$; `order` is nonnegative (order 0:
the identity, see [](#order-zero)).

::: details
**Size of the integers** (see [](guide/conventions/integer-sizes)): as for
`nmod_mat_poly_mbasis`, it is assumed that `max(shift) + order <= WORD_MAX` for
the input `shift`.
:::
:::

## PM-Basis algorithm (uniform approximant order) {#pmbasis}

These functions compute a `shift`-minimal ordered weak Popov approximant basis
for `(pmat,orders)` in the case where `orders` is given by a single integer
`orders = (order,...,order)`. They use a divide and conquer approach, computing
a first basis at order `order/2`, finding the so-called *residual matrix*,
computing a second basis at order `order/2`, and deducing the sought basis by
multiplying the two obtained bases: see [](algorithms/bases/pmbasis).

At the end of the computation, the vector `shift` contains the shifted row
degree of `appbas`, for the input shift.

For some inputs with few columns, linear algebra on a Krylov matrix is used at
the nodes of the recursion ([](algorithms/bases/pmbasis#krylov-leaves)); when
this happens at the top of the recursion, `appbas` is the `shift`-Popov basis,
and in any case it is `shift`-ordered weak Popov.

Order zero, or $n = 0$: the identity, `shift` unchanged (see [](#order-zero)).

**Size of the integers** (see [](guide/conventions/integer-sizes)): as in
`mbasis`, each entry of `shift` increases by at most `order` during the
computation; it is assumed that `max(shift) + order <= WORD_MAX` for the input
`shift`.

This is inspired from the algorithm *pmbasis* described in [@GJV2003] and
[@GL2014].

::: function
void nmod_poly_mat_pmbasis(nmod_poly_mat_t appbas, slong * shift, const nmod_poly_mat_t pmat, slong order)

Computes a `shift`-ordered weak Popov approximant basis for `(pmat,order)`
using the algorithm PM-Basis (see [](nmod_poly_mat_approximant#pmbasis)); for
the `shift`-Popov basis, see `nmod_poly_mat_approximant_basis` with `POPOV`.
:::

## Approximant and M-Padé bases via Krylov matrices {#linear-algebra}

These functions compute the basis in `shift`-Popov form (row-wise, with
`ROW_LOWER` pivots, see [](nmod_poly_mat_forms#matrix-forms)), which is unique,
of the module of vectors $p$ of $m$ polynomials such that, for each column $b$
of the $m \times n$ matrix $F$, with $d_b$ = `orders[b]`:

- for `nmod_poly_mat_approximant_basis_krylov`, the product $p F_{*,b}$ is zero
  modulo $x^{d_b}$;
- for `nmod_poly_mat_mpade_basis_krylov`, the product $p F_{*,b}$ is zero
  modulo $(x - \mathtt{pts}[b])^{d_b}$ (points may be repeated).

With $D = d_0 + \cdots + d_{n-1}$, they form the $m \times D$ matrix $V$ whose
block $b$ of $d_b$ columns holds the first $d_b$ coefficients of the expansion
of $F_{*,b}$ at `pts[b]` (at 0 for approximants), and compute the kernel of its
Krylov matrix with respect to the $D \times D$ Jordan matrix with $n$ blocks,
the block $b$ having eigenvalue `pts[b]` and size $d_b$ (see
[](nmod_mat_extra#krylov), where $D$ and the block sizes $D_b = d_b$ have the
same meaning, and `nmod_poly_mat_krylov_kernel_basis_jordan`, which computes
general relation bases, in [](nmod_poly_mat_relation_basis)).

M-Padé approximation covers the two other problems: approximants are the case
of all points zero, and interpolants (`nmod_poly_mat_interpolant_basis_krylov`)
the case of a constant matrix $F = V$ with all orders 1. The order $d_b$ at
`pts[b]` involves the derivatives of $p F_{*,b}$ at `pts[b]`, whereas in the
interpolant function a point repeated in several columns gives several
conditions of order 1 at that point, with different vectors of values.

The output `P` must be initialized with dimensions $m \times m$ (an exception
is thrown otherwise); `shift == NULL` means the zero shift; the orders must be
nonnegative (an exception is thrown otherwise; $D = 0$ gives the identity), and
the modulus prime. The entries of $F$ need not be reduced: approximants only
use the first $d_b$ coefficients of the entries of $F_{*,b}$, and M-Padé
approximants first reduce these entries modulo $(x - \mathtt{pts}[b])^{d_b}$.

**Size of the integers** (see [](guide/conventions/integer-sizes)): there is no
condition on the shift, whose entries may be arbitrary `slong` values; $D$ is
the number of columns of $V$, so it is bounded by the available memory.

The cost is about $D^2 (D + m)$ operations, whatever the shift, plus one
division by a polynomial of degree $d_b$ for each entry of $F_{*,b}$ of degree
at least $d_b$ (M-Padé with `pts[b]` nonzero): this is suited to $D$ not much
larger than $m$, with few columns. For example, for one column,
`nmod_poly_mat_pmbasis` calls this function when $D \le 3 m$ for $4 < m < 64$
and when $D \le 6 m$ for $m \ge 64$, whereas for many columns of small order
($n = m/2$ columns at order 8 or more) `nmod_poly_mat_mbasis` and
`nmod_poly_mat_pmbasis` are faster.

::: function
void nmod_poly_mat_approximant_basis_krylov(nmod_poly_mat_t P, const nmod_poly_mat_t F, const slong * orders, const slong * shift)

Approximant basis in `shift`-Popov form of `F` at order `orders`, by linear
algebra on Krylov matrices.
:::

::: function
void nmod_poly_mat_mpade_basis_krylov(nmod_poly_mat_t P, const nmod_poly_mat_t F, nn_srcptr pts, const slong * orders, const slong * shift)

M-Padé basis in `shift`-Popov form of `F` at the points `pts` and orders
`orders`, by linear algebra on Krylov matrices.
:::
