---
title: nmod_poly_mat_inverse.h
header: nmod_poly_mat_inverse.h
extra-headers: nmod_poly_mat_extra
description: Truncated inverse of a univariate polynomial matrix (expansion of the inverse as a power series).
category: Linear systems, determinants and division
order: 20
---

Truncated inverse of a univariate polynomial matrix (expansion of the inverse
as a power series). For the inverse, see FLINT's `nmod_poly_mat_inv`. The
algorithms
are described in [](algorithms/systems/series-solution#truncated-inverse).

## Truncated inverse expansion {#truncated-inverse}

For a square polynomial matrix $A$ (`pmat`) and a nonnegative integer $\sigma$
(`order`), the truncated inverse of $A$ at order $\sigma$ is the unique
polynomial matrix $X$ (`imat`) of degree less than $\sigma$ such that $X A$ and
$A X$ are both the identity matrix modulo $x^\sigma$; in other words, $X$ is
the inverse of $A$ in the ring of matrices over the power series, truncated at
order $\sigma$. It exists if and only if the constant coefficient $A(0)$ is
invertible (or $\sigma$ is zero, in which case it is zero).

In the functions below:

- `pmat` must be square, and `imat` must be initialized with the same
  dimensions and modulus as `pmat`;
- the functions which take as input the inverse `inv0` of the constant
  coefficient of `pmat` (constant matrix of the same dimensions) have no
  failure case, and `imat` cannot alias `pmat` in these functions; for the
  other functions, `imat` may alias `pmat`, and the return value is 1 if
  `pmat(0)` is invertible (or if `order` is zero, or if `pmat` is the empty
  matrix), and 0 otherwise, in which case `imat` is not modified;
- only the coefficients of `pmat` of degree less than `order` are used;
- nonpositive values of `order` are considered as 0.

**Size of the integers** (see [](guide/conventions/integer-sizes)): `order` is
assumed to be at most `WORD_MAX / 2`.

::: function
slong _nmod_poly_mat_inv_series_cutoff(slong m)

Threshold on truncation order (switching from basecase to Newton), for matrices
of dimension `m`: 64 for $m \le 8$, 48 for $m \le 16$, 32 for $m \le 32$, 24
above; see
[](algorithms/systems/series-solution#inverse-thresholds).
:::

::: function
slong _nmod_poly_mat_inv_series_short_length(slong m)

Threshold on the length of the input, for matrices of dimension `m` (9 for $m
\le 32$, 5 above): if `pmat`
has length at most this, the general interface uses the basecase algorithm,
whatever the order; see
[](algorithms/systems/series-solution#inverse-thresholds).
:::

::: function
int nmod_poly_mat_inv_series(nmod_poly_mat_t imat, const nmod_poly_mat_t pmat, slong order)

Computes the truncated inverse `imat` of `pmat` at order `order` (see
[](nmod_poly_mat_inverse#truncated-inverse)). This is the main interface, which
chooses between basecase and Newton, depending on `order` and on the degree of
`pmat` (see `_nmod_poly_mat_inv_series_cutoff` and
`_nmod_poly_mat_inv_series_short_length`).
:::

::: function
void _nmod_poly_mat_inv_series(nmod_poly_mat_t imat, const nmod_poly_mat_t pmat, const nmod_mat_t inv0, slong order)

Same as `nmod_poly_mat_inv_series`, with `inv0` the inverse of `pmat(0)` given
as input (see [](nmod_poly_mat_inverse#truncated-inverse)).
:::

::: function
int nmod_poly_mat_inv_series_basecase(nmod_poly_mat_t imat, const nmod_poly_mat_t pmat, slong order)

Computes the truncated inverse `imat` of `pmat` at order `order` (see
[](nmod_poly_mat_inverse#truncated-inverse)) by the basecase algorithm, that
is, `nmod_poly_mat_solve_series_basecase` for the system `imat * pmat = I`: the
coefficients are computed one by one, each one by a product of constant
matrices. The cost is quadratic in `order` if `deg(pmat) >= order`, and linear
in `order` for a fixed degree of `pmat`.

::: details
See [](algorithms/systems/series-solution#inverse-basecase) for a description
of the algorithm.
:::
:::

::: function
void _nmod_poly_mat_inv_series_basecase(nmod_poly_mat_t imat, const nmod_poly_mat_t pmat, const nmod_mat_t inv0, slong order)

Same as `nmod_poly_mat_inv_series_basecase`, with `inv0` the inverse of
`pmat(0)` given as input (see [](nmod_poly_mat_inverse#truncated-inverse)).
:::

::: function
int nmod_poly_mat_inv_series_newton(nmod_poly_mat_t imat, const nmod_poly_mat_t pmat, slong order, slong cutoff)

Computes the truncated inverse `imat` of `pmat` at order `order` (see
[](nmod_poly_mat_inverse#truncated-inverse)) by Newton iteration, whose cost is
quasi-linear in `order`. If `cutoff` is nonpositive, the default
`_nmod_poly_mat_inv_series_cutoff` is used; values 1 and 2 are equivalent
(Newton iteration starting from $A(0)^{-1}$, where $A$ is `pmat`).

::: details
See [](algorithms/systems/series-solution#newton) for a description of the
algorithm.
:::
:::

::: function
void _nmod_poly_mat_inv_series_newton(nmod_poly_mat_t imat, const nmod_poly_mat_t pmat, const nmod_mat_t inv0, slong order, slong cutoff)

Same as `nmod_poly_mat_inv_series_newton`, with `inv0` the inverse of `pmat(0)`
given as input (see [](nmod_poly_mat_inverse#truncated-inverse)), and `cutoff`
used as given (values less than 2 are considered as 2).
:::
