---
title: Evaluation at a geometric progression or at small points
summary: Products of polynomial matrices by evaluation and interpolation at a geometric progression, and at small points with every step a product by a Vandermonde matrix or its inverse.
order: 20
---

This page describes `nmod_poly_mat_mul_geometric`, and
`nmod_poly_mat_mul_vandermonde1` and `nmod_poly_mat_mul_vandermonde2`. All of
them compute $C = A B$, for polynomial matrices $A$ and $B$ whose entries have
length at most $\ell_A$ and $\ell_B$, by evaluating every entry of $A$ and of
$B$ at sufficiently many points, multiplying the resulting constant matrices
pointwise, and interpolating every entry of $C$. The corresponding middle
products are in [](algorithms/multiplication/middle-product).

## Geometric progression {#geometric}

`nmod_poly_mat_mul_geometric` evaluates every entry of $A$ and of $B$ at
$\ell = \ell_A + \ell_B - 1$ points $1, q, q^2, \ldots$, multiplies the
resulting constant matrices pointwise by `nmod_mat_mul`, and interpolates every
entry of $C$. An element of the base field of large enough order is found by
`nmod_find_root`; its existence is not checked, see
`NMOD_POLY_CAN_USE_GEOMETRIC`.

An entry of $C$ with no nonzero product contributing to it is not interpolated
at all, and the others are interpolated from as many points as their true
length rather than from all $\ell$ of them. The length of $C_{i,j}$ is bounded
by $\rdeg(A)_i + \cdeg(B)_j + 1$. Note that evaluating the more precise $\max_t
(\operatorname{len}(A_{i,t}) + \operatorname{len}(B_{t,j}) - 1)$, for matrices
of dimensions $m \times k$ and $k \times n$, costs $O(m k n)$ and has been
observed too costly for large dimensions and small lengths (for example,
slowdown by a factor of 2 for $1024 \times 1024 \times 1024$ in input length
10).

The four phases (evaluate $B$, evaluate a group of rows of $A$, the products at
each point, interpolate $C$) are loops over independent tasks run over the
FLINT thread pool. The memory is bounded, with the rows of $A$ and the columns
of $B$ processed by groups when it does not fit: the bound on the memory used
for the constant matrices is the larger of $2^{28}$ bytes and twice the size of
the operands and the result. This memory is thread local and is not given back
between products; `flint_cleanup` releases it.

## Vandermonde matrices {#vandermonde}

These are products by evaluation and interpolation at small points, with every
step a product by a Vandermonde matrix or its inverse. This is a polynomial
variant of the algorithm of [@DGLS18], see [@HNS19, Section 2.3]:

- `nmod_poly_mat_mul_vandermonde1` uses the points $0, 1, \ldots, P-1$, with
  $P = \ell_A + \ell_B - 1$;
- `nmod_poly_mat_mul_vandermonde2` uses the pairs of points $\pm 1, \pm 2,
  \ldots, \pm P$, now with $P = \lceil (\ell_A + \ell_B - 1) / 2 \rceil$,
  through the even and odd parts $f(x) = f_e(x^2) + x f_o(x^2)$, so that its
  Vandermonde matrices are on the points $1, 4, \ldots, P^2$ and have half the
  size.

The coefficients of the entries of a polynomial matrix are laid out as the
columns of a constant matrix ("packing"): for a polynomial matrix with $c$
columns, column $uc + v$ holds the coefficients of entry $(u, v)$, so that a
Vandermonde matrix times it gives, in its row $i$, the evaluation of the whole
polynomial matrix at the $i$-th point, as a matrix stored row major. The
products at the points are then `nmod_mat_mul` calls on those rows, borrowed in
place.

**Even and odd parts.** For `nmod_poly_mat_mul_vandermonde2`, the values of
$f_e$ and $f_o$ at the squares $x_i^2$, for $x_i = 1, \ldots, P$, give $f(\pm
x_i) = f_e(x_i^2) \pm x_i f_o(x_i^2)$. After the products at the points $\pm
x_i$, the values of the even part $(C(x) + C(-x)) / 2$ and of the odd part
$(C(x) - C(-x)) / (2x)$ at $x_i^2$ are obtained in the same way, and each part
is interpolated from its $P$ values.

### Inverse of a Vandermonde matrix {#lagrange}

For points $x_0, \ldots, x_{P-1}$, consider the matrix whose row $i$ holds the
coefficients of the Lagrange polynomial $L_i = \prod_{k \ne i} (x - x_k) /
(x_i - x_k)$: this is the transpose of the inverse of the square Vandermonde
matrix on these points. With $M = \prod_k (x - x_k)$, we have

$$ L_i = \frac{M / (x - x_i)}{M'(x_i)}. $$

The master polynomial $M$ is computed by a product tree, its derivative at the
points by multipoint evaluation, then there is one synthetic division of $M$
per row: the only quadratic part. The points must be distinct with invertible
differences (e.g. distinct modulo a prime).
