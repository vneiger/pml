---
title: nmod_poly_mat_interpolant.h
header: nmod_poly_mat_interpolant.h
extra-headers: nmod_poly_mat_extra
description: Interpolant bases of polynomial matrices given by their values at points, in shifted ordered weak Popov or Popov form.
category: Approximant, interpolant, kernel and relation bases
order: 20
---

Computation and verification of minimal interpolant bases of univariate
polynomial matrices.

This header is not included by `nmod_poly_mat_extra.h`: programs which use the
functions below must include `pml/nmod_poly_mat_interpolant.h`.

::: summary algorithms/bases/interpolant :::

## Definition {#definition}

Consider $d$ matrices $E = (E_0,\ldots,E_{d-1})$ in $\K^{m \times n}$ and $d$
points $\mathrm{pts} = (\mathrm{pts}_0,\ldots,\mathrm{pts}_{d-1})$ in $\K$;
typically, $E_k = F(\mathrm{pts}_k)$ for some $m \times n$ polynomial matrix
$F$. No assumption is made on the points: they may be repeated, possibly with
different matrices.

Then an *interpolant basis* for $(E,\mathrm{pts})$ is a matrix over the
univariate polynomials whose rows form a basis for the following module:

$$ \{ p \in \K[X]^{1 \times m} \mid p(\mathrm{pts}_k) E_k = 0
      \text{ for } 0 \le k < d \}. $$

Note that such a matrix is square, $m \times m$, and nonsingular.

This is the point-evaluation analogue of an approximant basis (see
[](nmod_poly_mat_approximant)): replacing "coefficient of $PF$" (order
truncation) with "evaluation $P(\mathrm{pts}_k) E_k$" (interpolation) in the
same definition recovers interpolant bases from approximant bases, and the same
iterative/divide-and-conquer algorithmic scheme applies to both
[@HNS19, Section 3.2]. When the points are pairwise distinct and $E_k =
F(\mathrm{pts}_k)$ for a polynomial matrix $F$, this module is the set of the
vectors $p$ such that $p F = 0 \bmod M$, for $M = \prod_k (X -
\mathrm{pts}_k)$.

**Shifted minimal interpolant basis.** Starting from the definition of an
interpolant basis, consider further a degree shift $s$ (a list of $m$
integers). Then an interpolant basis for $(E,\mathrm{pts})$ is said to be *a
shift-minimal* (resp. *a shift-ordered weak Popov*, resp. *the shift-Popov*)
interpolant basis if it is in shift-reduced form (resp. in shift-ordered weak
Popov form, resp. in shift-Popov form). See
[](nmod_poly_mat_forms#matrix-forms) for definitions of these forms.

## Conventions {#conventions}

As in [](nmod_poly_mat_approximant), all functions below compute left
interpolant bases (the basis elements are the rows of the output matrix).

Most functions below use the following parameters:

- `intbas` (output): the output interpolant basis (cannot alias `E`),
  initialized with dimensions $m \times m$ where the matrices $E_k$ are all $m
  \times n$, and with the same modulus;
- `pts` (input): the `d` interpolation points, reduced modulo the modulus; the
  length of `pts` is at least `d`;
- `E` (input): a plain, flat array of `nmod_mat_struct` (`nmod_mat_struct *`),
  a container for a sequence of constant matrices (the coefficients of $E$ at
  the points `pts`, not in the monomial basis); its length is also at least
  `d`;
- `d` (input): the number of points to use; it is a separate explicit
  parameter, with `d <= (actual length of pts)` and
  `d <= (actual length of E)`;
- `shift` (input and output): in input, the shift; in output, the shifted row
  degree of `intbas` (list of integers, length must be the number of rows of
  the matrices $E_k$; it cannot be `NULL`).

`pts` and `E` may be longer than `d`, extra data is ignored by convention.

**No point.** `d` is nonnegative (checked with `FLINT_ASSERT`). For `d = 0`, as
for matrices $E_k$ with no column, there is no condition: all functions return
the identity matrix, which is the `shift`-Popov interpolant basis for every
`shift`, and leave `shift` unchanged; with `d = 0` they do not read `pts` and
`E`, which may be `NULL`. The same holds for `nmod_poly_mat_interpolant_basis`
and `nmod_poly_mat_interpolant_basis_krylov` when `V` has no column. As for
approximant bases (see [](nmod_poly_mat_approximant#order-zero)), this is for
the convenience of callers.

**Sources.** The algorithms are inspired from [@BL2000] and [@JNSV17], and can
be found in the part of PML based on NTL (`ntl-extras`) and in [@HNS19].

## Verification {#verification}

::: function
int nmod_poly_mat_is_interpolant_basis(const nmod_poly_mat_t intbas, const ulong * pts, const nmod_mat_struct * E, slong d, const slong * shift, orientation_t orient)

Verifies if a matrix is a minimal interpolant basis. This checks whether the
matrix `intbas` is a `shift`-minimal interpolant basis for (`E`,`pts`), in
ordered weak Popov form. This is the counterpart for points of
`nmod_poly_mat_is_approximant_basis`. Returns 1 if this is the case, and 0
otherwise, in particular if the dimensions of `intbas` are not the right ones.

- `intbas`: interpolant basis.
- `pts`: the `d` interpolation points, reduced modulo the modulus.
- `E`: the input sequence, representing `d` constant matrices (see
  [](#conventions)).
- `d`: number of points to actually consider, such that
  `d <= (actual length of pts)` and `d <= (actual length of E)`.
- `shift`: shift, or `NULL` for the zero shift.
- `orient`: indicates the definition of pivots; it must be `ROW_LOWER` or
  `ROW_UPPER` (an exception is thrown otherwise).

::: details
The result is exact, no random choice is involved (see the proof in
[](algorithms/bases/verification#interpolants)).

The points may be repeated: this can be used to check the output of a function
which requires distinct points, even if they are not distinct.
:::
:::

## M-IntBasis algorithm (uniform number of interpolation points) {#mintbasis}

The function of this section shares its core and its choice of variant with the
M-IntBasis at the level of `nmod_mat_poly_t` (see [](nmod_mat_poly#mintbasis)
for the variants and their documentation), and writes `intbas` directly,
without conversion from `nmod_mat_poly_t`, as `nmod_poly_mat_mbasis` does for
`mbasis`.

**Size of the integers** (see [](guide/conventions/integer-sizes)): each entry
of `shift` increases by at most `d` (the number of points) during the
computation; it is assumed that `max(shift) + d <= WORD_MAX` for the input
`shift`. The same holds for the functions in [](#pmintbasis) and
[](#pmintbasis-geometric).

::: function
void nmod_poly_mat_mintbasis(nmod_poly_mat_t intbas, slong * shift, const ulong * pts, const nmod_mat_struct * E, slong d)

Computes a `shift`-ordered weak Popov interpolant basis for `(E,pts)`, `E`
given as a flat array of `nmod_mat_struct`, with `E_k` stored as the entry
`E[k]` of this array.

::: details
The algorithm is described in [](algorithms/bases/interpolant#mintbasis).
:::
:::

## PM-IntBasis algorithm (uniform number of interpolation points) {#pmintbasis}

The function of this section computes a `shift`-minimal ordered weak Popov
interpolant basis for `(E,pts)`, `d` being the number of points, using a divide
and conquer approach mirroring `pmbasis` (see
[](nmod_poly_mat_approximant#pmbasis)): split the point list in half (rather
than the order), compute a first basis for the first half of the points, find
the residual matrix for the second half, compute a second basis for it, and
deduce the sought basis by multiplying the two.

At the end of the computation, the vector `shift` contains the shifted row
degree of `intbas`, for the input shift.

**Size of the integers** (see [](guide/conventions/integer-sizes)): it is
assumed that `max(shift) + d <= WORD_MAX` for the input `shift`, where `d` is
the number of points (each entry of `shift` increases by at most `d`).

::: function
void nmod_poly_mat_pmintbasis(nmod_poly_mat_t intbas, slong * shift, const ulong * pts, const nmod_mat_struct * E, slong d)

Computes a `shift`-ordered weak Popov interpolant basis for `(E,pts)` using the
algorithm PM-IntBasis (see [](#pmintbasis)).

::: details
Falls back to `nmod_poly_mat_mintbasis` for few points: a threshold depending
on the dimensions, the modulus and the machine, see
[](algorithms/bases/interpolant#base-case).

**Residual.** With `P1` the first basis, for the first `d1` points, and
`d2 = d - d1`, the residual here is `d2` evaluate-then-multiply operations,
`R_i = P1(pts[d1+i])*E_{d1+i}`, `i=0..d2-1`. When $n^2 \le m$ and $16 n \le m$
for a modulus of at most 52 bits (above: $n = 1$ and $m \ge 32$, or $n^2 \le m$
and $64 n \le m$), they are computed from the coefficients of `P1`, as
`deg(P1)+1` products of constant matrices by `[E_{d1} | ... | E_{d-1}]`
combined by Horner's rule at the points, otherwise by one evaluation of `P1`
per point.

**Krylov leaves.** As in `pmbasis` (see [](nmod_poly_mat_approximant#pmbasis)),
at each node of the recursion, with `E_k` of size $m \times n$ and $d$ points
at this node, if $n < m$ and $n d \le c m / n^{1/3}$ (for the same constant $c$
depending on $m$ as in `pmbasis`), the basis of this node is computed directly
by `nmod_poly_mat_interpolant_basis_krylov`, on the $m \times nd$ matrix `[E_0
| ... | E_{d-1}]` with each point repeated $n$ times. The output is then
`shift`-Popov if such a leaf is used at the top of the recursion, and
`shift`-ordered weak Popov (with the same `shift`-row degree) in any case. This
also holds for the functions in [](#pmintbasis-geometric). The value of $c$ is
given in [](algorithms/bases/interpolant#krylov-leaves).
:::
:::

## PM-IntBasis algorithm, geometric points {#pmintbasis-geometric}

These functions have the same divide-and-conquer shape as in [](#pmintbasis),
specialized to geometric points $\mathrm{pts}_k = r^{2k}$ ($r$ is a field
element; its order governs whether the points are distinct, see the functions
below) via FLINT's Bostan-Schost fast geometric-progression
evaluate/interpolate machinery (`nmod_geometric_progression_t`, in
`nmod_poly.h`). To evaluate the first basis at the points of the second half,
one such structure is built once, at the top of the whole recursion, and reused
(at varying, always-shorter requested lengths). Two other
ways to compute the residual of a node are preferred when they are faster (the
rules are in [](algorithms/bases/interpolant#geometric-choice)):

- with few columns, by blocks of consecutive points: interpolate the values on
  each block, multiply the interpolants by the first basis (one product for
  each group of about $2m/n$ blocks), evaluate on each block;
- when the first basis has a small degree, from its coefficients, as in
  `nmod_poly_mat_pmintbasis`.

**Size of the integers** (see [](guide/conventions/integer-sizes)): as in
[](#pmintbasis), it is assumed that `max(shift) + d <= WORD_MAX` for the input
`shift`.

::: function
void nmod_poly_mat_pmintbasis_geometric(nmod_poly_mat_t intbas, slong * shift, ulong * pts, const nmod_mat_struct * E, ulong r, slong d)

Computes a `shift`-ordered weak Popov interpolant basis for `(E,r,d)`, where
`E` is given at the $d$ geometric points $1, r^2, r^4, \ldots, r^{2(d-1)}$
(`E_k` stored as the entry `E[k]`, see [](#conventions)), using the algorithm
PM-IntBasis specialized to geometric points (see [](#pmintbasis-geometric)).

Any nonzero `r` (reduced modulo the modulus) is accepted, even over a small
field. An exception is thrown for `r = 0`, unless `d = 0` or the matrices `E_k`
have no column. If `pts` is non-null it
is filled with the `d` points actually used ($r^{2k}$ in `pts[k]`).

::: details
If $r$ has too low an order, the points repeat (interpolation is then only done
on blocks of pairwise distinct points), and the result is a correct basis for
the interpolant module that these repeated points define. For the usual $d$
pairwise distinct points, and with them the classical degree property
$\deg(\det(\mathrm{intbas})) = \sum_k \rank(E_k)$, the caller must supply $r$
with $\rho = r^2$ of order at least $d$;
`nmod_poly_mat_pmintbasis_geometric_auto` picks such an $r$ itself.

The output `pts` matches the point-array convention of
`nmod_poly_mat_pmintbasis`: this is useful for cross-checking against the
general-points algorithm on the same instance.
:::
:::

::: function
void nmod_poly_mat_pmintbasis_geometric_auto(nmod_poly_mat_t intbas, slong * shift, ulong * pts, const nmod_mat_struct * E, slong d)

Same as `nmod_poly_mat_pmintbasis_geometric`, except that `r` is found
internally instead of being supplied by the caller, targeting the pairwise
distinct points case.

Requires a modulus $p > 2d+1$, and throws otherwise. The cases `d = 0` and
matrices `E_k` with no column need no `r`, and so never throw, however small
the modulus (in the second case, the points in `pts` may then be repeated).

::: details
What is needed is $\rho = r^2$ of order at least $d$, giving $d$ distinct
points; since $\operatorname{ord}(r^2)$ is $\operatorname{ord}(r)$ divided by
$\gcd(2,\operatorname{ord}(r))$, i.e. at worst halved, an $r$ of order at least
$2d-1$ suffices. Such an $r$ is obtained from `nmod_find_root`, called with
$2d$ and documented to return an element of order larger than $2d$. This is
cheaper than a genuine primitive root, since unlike `n_primitive_root_prime` it
needs no factoring of $p-1$.

Passing $2d-1$ would already suffice; $2d$ is used both for one unit of margin
and because `nmod_find_root` then returns 0 exactly when $p \le 2d+1$, that is,
exactly when the precondition $p > 2d+1$ fails. $2d$ also matches the
convention (twice the length) used by the products based on geometric
progressions, such as `nmod_poly_mat_mul_geometric`.

That this is a condition on $p$ at all (`nmod_poly_mat_pmintbasis_geometric`,
with $r$ explicit, has none) is precisely because $r$ must be found here: the
best possible $r$ is a primitive root, giving
$\operatorname{ord}(r^2) = (p-1)/2$, so $d$ distinct points exist only when
$(p-1)/2 \ge d$. One unit of margin is kept here too: $p = 2d+1$ does work
($\operatorname{ord}(r^2) = d$ exactly, $d$ points and none to spare) but is
excluded, both for that room and so that the precondition is the exact
complement of the failure condition $p \le 2d+1$ of `nmod_find_root` called
with $2d$.

The macro `NMOD_POLY_CAN_USE_GEOMETRIC` (`modn >= 10*len`) is deliberately not
used here: this is a heuristic for the choice of products in
`nmod_poly_mat_multiply` and `nmod_poly_mat_mulmid`, not a tight bound.
:::
:::

## General interface for interpolant basis computation {#general}

::: function
void nmod_poly_mat_interpolant_basis(nmod_poly_mat_t P, slong * rdeg, const nmod_mat_t V, nn_srcptr pts, const slong * shift, poly_mat_form_t form)

Computes a `shift`-ordered weak Popov basis `P`, or the `shift`-Popov one if
`form` is `POPOV`, of the module of vectors $p$ of $m$ polynomials such that

$$ p_0(\mathrm{pts}_b) V_{0,b} + \cdots
   + p_{m-1}(\mathrm{pts}_b) V_{m-1,b} = 0 $$

for each column $b$ of the $m \times D$ matrix $V$ (one point per column,
points may be repeated: as in `nmod_poly_mat_interpolant_basis_krylov`, a point
repeated in several columns gives several conditions of order 1 at that point).
With `form` among `NONE`, `REDUCED`, `WEAK_POPOV`, `ORD_WEAK_POPOV`, the basis
is `shift`-ordered weak Popov, which implies these forms. Left interpolants
(rows), `ROW_LOWER` pivots.

The input of `nmod_poly_mat_pmintbasis`, `d` matrices `E_k` of size
$m \times n$ at the points `pts_k`, is the matrix `V = [E_0 | ... | E_{d-1}]`
with each point repeated $n$ times.

- `P` (output): interpolant basis, initialized with dimensions $m \times m$ (an
  exception is thrown otherwise).
- `rdeg` (output): the `shift`-row degree of `P` (length $m$), or `NULL`; it
  may alias `shift`.
- `V` (input): the $m \times D$ matrix of values.
- `pts` (input): the $D$ points, one per column of `V`, reduced modulo the
  modulus.
- `shift` (input): input shift (length $m$), or `NULL` for the zero shift.
- `form` (input): required form for the output basis (see `poly_mat_form_t`),
  at most `POPOV` (an exception is thrown otherwise).

::: details
The columns of $V$ are sorted by point, and the algorithm is a divide and
conquer on $D$ (see [](algorithms/bases/interpolant#general)), with $d$ the
number of distinct points:

- when every point has the same number of columns, `nmod_poly_mat_pmintbasis`
  (with its Krylov leaves, see [](algorithms/bases/interpolant#krylov-leaves));
- otherwise, when $n' < m$ and $D \le c m / n'^{1/3}$ for
  $n' = \lceil D / d \rceil$ (the average number of columns per point), one
  call to `nmod_poly_mat_interpolant_basis_krylov` (the `shift`-Popov basis);
- otherwise, a first basis for the first $\lfloor D/2 \rfloor$ columns, a
  second one for the other columns multiplied by the first basis evaluated at
  their points, and their product.

The value of $c$ is `NMOD_POLY_MAT_APPROXIMANT_BASIS_KRYLOV_CUTOFF`, as for
approximants ($c = 8$ by default, see
[](algorithms/bases/interpolant#krylov-leaves)).

For `POPOV`, unless the basis found is already in `shift`-Popov form, it is
normalized as for approximants: by a constant transformation for all inputs of
full column rank over large fields in our tests (rank-deficient inputs often
need the simple transformations), otherwise by simple transformations when
their estimated cost is small enough, otherwise from a second basis computed
with the shift $-\delta$, where $\delta$ is the `shift`-pivot degree.

**Size of the integers** (see [](guide/conventions/integer-sizes)): each entry
of the shift increases by at most `D` during the computation; it is assumed
that `max(shift) + D <= WORD_MAX` for the input `shift`.
:::
:::

## Interpolant bases via Krylov matrices {#krylov}

::: function
void nmod_poly_mat_interpolant_basis_krylov(nmod_poly_mat_t P, const nmod_mat_t V, nn_srcptr pts, const slong * shift)

Computes the basis `P` in `shift`-Popov form (row-wise, with `ROW_LOWER`
pivots, see [](nmod_poly_mat_forms#matrix-forms)), which is unique, of the
module of vectors $p$ of $m$ polynomials such that

$$ p_0(\mathrm{pts}_b) V_{0,b} + \cdots
   + p_{m-1}(\mathrm{pts}_b) V_{m-1,b} = 0 $$

for each column $b$ of the $m \times D$ matrix $V$, by linear algebra on the
Krylov matrix of $V$ with respect to the $D \times D$ diagonal matrix
$\diag(\mathrm{pts})$.

The output `P` must be initialized with dimensions $m \times m$ (an exception
is thrown otherwise); `shift == NULL` means the zero shift; the modulus must be
prime.

::: details
See [](nmod_mat_extra#krylov) for Krylov matrices, and
`nmod_poly_mat_krylov_kernel_basis_jordan` for general relation bases, in
[](nmod_poly_mat_relation_basis).

Each column of $V$ is one condition of order 1. Points may be repeated: a point
repeated in several columns gives several such conditions with different
vectors of values (as with `nmod_poly_mat_mintbasis`), not a multiplicity; for
conditions modulo $(x - \mathrm{pt})^d$, which involve derivatives, see
`nmod_poly_mat_mpade_basis_krylov`, of which this is the case of a constant
matrix with all orders 1.

The cost is about $D^2 (D + m)$ operations, suited to $D$ not much larger than
$m$.

**Size of the integers** (see [](guide/conventions/integer-sizes)): there is no
condition on the shift, whose entries may be arbitrary `slong` values.
:::
:::
