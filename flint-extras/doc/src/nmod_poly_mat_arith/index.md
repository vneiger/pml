---
title: nmod_poly_mat_arith.h
header: nmod_poly_mat_arith.h
extra-headers: nmod_poly_mat_extra
description: Basic arithmetic for univariate polynomial matrices over nmod.
category: Univariate polynomial matrices
order: 40
---

This module is for functions performing basic arithmetic with univariate
polynomial matrices. For the moment, it contains the multiplication by a
constant matrix.

## Multiplication by a constant matrix {#mul-nmod-mat}

The following functions implement the multiplication of a polynomial matrix by
a constant matrix. The dimensions are not checked to be compatible.

Both use one of two methods, chosen from the dimensions, the mean length of the
entries and the modulus:

- linearize the polynomial matrix (see [](nmod_poly_mat_utils#linearization))
  with orders its column degree plus one (constant matrix on the left) or its
  row degree plus one (constant matrix on the right), so that the product is
  one constant matrix product: $k \times m$ by $m \times D$ on the left, $D
  \times n$ by $n \times k$ on the right, where $D$ is the sum of these orders;
- compute the product entry by entry with scalar times polynomial operations,
  which is faster for very small products, and for long entries when $k$ and
  the inner dimension are small, or when $k = 1$, or, for moduli above
  $2^{52}$, for all dimensions if the entries are very long.

::: function
void nmod_poly_mat_mul_right_nmod_mat(nmod_poly_mat_t c, const nmod_poly_mat_t a, const nmod_mat_t b)

Computes `c = a*b` for a polynomial matrix `a` and a constant matrix `b`; `c`
may be `a`, and must be already initialized with the dimensions of the product.

::: details
The rule that chooses between the two methods of
[](nmod_poly_mat_arith#mul-nmod-mat) is the one of
`nmod_poly_mat_mul_left_nmod_mat`, applied here unmeasured.
:::
:::

::: function
void nmod_poly_mat_mul_left_nmod_mat(nmod_poly_mat_t c, const nmod_mat_t a, const nmod_poly_mat_t b)

Computes `c = a*b` for a constant matrix `a` and a polynomial matrix `b`; `c`
may be `b`, and must be already initialized with the dimensions of the product.

::: details
Two methods (see [](nmod_poly_mat_arith#mul-nmod-mat)): one product of constant
matrices on the linearization, or the naive product, entry by entry, by scalar
times polynomial updates (vectorized in FLINT). The latter wins for long
entries when each output entry combines few inputs, for very small products,
and more often above 52 bits, where `nmod_mat_mul` is slower.

**Provisional rule.** The product is $k \times m$ times $m \times n$ (left) or
$n \times m$ times $m \times k$ (right), and $\ell$ is the mean length of the
entries of the polynomial matrix (from its column or row degrees). The product
is computed entry by entry in the following cases:

- for any modulus, if $k m n \le 16$, or if $k = 1$ and $\ell \ge 32$;
- for a modulus of at most 52 bits, if $k m \le 64$ and $\ell \ge 2 k m$;
- for a modulus of more than 52 bits, if $k m \le 64$ and $\ell \ge \max(16,
  \lfloor k m / 2 \rfloor)$, or $k m \le 256$ and $\ell \ge 64$, or $k m \le
  1024$ and $\ell \ge 128$, or $\ell \ge 256$.

This was measured on left products of dense random matrices on a Sapphire
Rapids VM (31 and 60 bits; 1.43 and 1.47 times faster than the linearization
alone, geometric mean over 1104 shapes). It is also applied, unmeasured, to
right products and to the triangular constant matrices of the Popov step.
:::
:::
