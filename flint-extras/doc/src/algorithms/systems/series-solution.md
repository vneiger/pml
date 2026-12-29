---
title: Power series solutions
summary: Solving $X A = B$ over the power series: lifting coefficient by coefficient, divide and conquer on the precision, Dixon's lifting with stored transforms, high-order lifting, and the choice between them; truncated inverses by a basecase and by Newton iteration.
order: 10
---

This page describes the algorithms of
[](nmod_poly_mat_linsolve#series-solution) and
[](nmod_poly_mat_inverse#truncated-inverse). As there, $A$ is an $m \times m$
polynomial matrix whose constant coefficient $A_0 = A(0)$ is invertible, $B$ is
an $n \times m$ polynomial matrix, and $X$ is the solution of $X A = B \bmod
x^{\mathit{prec}}$ of degree less than `prec`. We write $A = \sum_i A_i x^i$,
$B = \sum_t B_t x^t$ and $X = \sum_t X_t x^t$, and $F \operatorname{div} x^k$
for the quotient of $F$ by $x^k$, that is, $F$ without its coefficients of
degree less than $k$, divided by $x^k$. The degree of $A$ modulo
$x^{\mathit{prec}}$ is denoted by $d = \min(\deg(A), \mathit{prec} - 1)$, and
$M(d)$ is the cost of multiplying polynomials of degree $d$.

The transforms mentioned below are those of FLINT's `fft_small`. Their number
$n_p$ is the number of primes used for the modulus $p$ (a direct transform
modulo $p$ is possible for some $p$, and counts for one). In the thresholds
below, it is taken as 1 for $p$ of at most about 20 bits or for $p$ supporting
a direct transform, and otherwise as 2 for $p$ of at most 44 bits, and 3 above.

## Choice of the algorithm {#choice}

This is the rule of `nmod_poly_mat_solve_series`. The values of the thresholds
are the defaults, which `make tune` can change
([](guide/getting-started/tuning)).

The choices below compare products of constant matrices (`nmod_mat_mul`, in the
basecase and in the leaves of the divide and conquer) with products of
polynomial matrices (`fft_small`), so they depend on the kernels of
`nmod_mat_mul`. With AVX-512 IFMA, FLINT has kernels for moduli up to $2^{52}$
(PML is assumed to be compiled for the same instruction set as FLINT), with
which the basecase is 2 to 5 times faster relative to the other methods than on
the machines measured without IFMA: the thresholds below are about twice as
large then. Otherwise, the fastest kernels of `nmod_mat_mul` are in double
precision, for moduli below $2^{50}$ (AVX2, AVX-512, NEON). Larger moduli, that
is, of more than 52 bits with IFMA and of more than 50 bits without IFMA, are
called *big* below.

For $m = 1$, each row of $X$ is computed by `nmod_poly_div_series`. For $A$
constant modulo $x^{\mathit{prec}}$, or $B$ with no row, the basecase is used.
Suppose now that $m \ge 2$, $d \ge 1$ and $n \ge 1$.

- **Basecase.** It costs about $d$ blocks of $n m^2$ operations per coefficient
  of $X$, while the other two cost a number of pointwise products per
  coefficient that does not grow with $d$ (Dixon), or only like $\log(d)$ (the
  divide and conquer), times the number $n_p$ of primes of the transforms. So
  it is chosen up to a degree $d_B$, larger for several transforms and for
  small $m$ (where the transforms are short and their overheads dominate), and
  twice as large when `nmod_mat_mul` has its IFMA kernels, smaller for big
  moduli where `nmod_mat_mul` is slower. It also costs $d m^3$ for the matrices
  $\hat A_i$ ([](#basecase)), which is not worth it when $\mathit{prec}\, n$ is
  small compared with $m d$ (for instance `prec` close to $d$ and $n$ much
  smaller than $m$).
- **Divide and conquer against Dixon.** Dixon's lifting first computes the
  truncated inverse of $A$ at order about $\deg(A)$ (several times $\deg(A)$
  for several rows), about $m^\omega M(d)$ operations, and then costs fewer
  pointwise products per coefficient than the divide and conquer (which pays
  for $\log(d / \mathit{base})$ levels and for its leaves): the inverse pays
  off when $\mathit{prec}\, n$ is large compared with $m d$.
- **Truncated inverse at order `prec`, then one product**: instead of the
  previous two, for $n \ge 2 m$ and $\mathit{prec} / (d + 1) \le c' n / m$,
  with $c' = 6$ with IFMA (measured on one machine only, Sapphire Rapids,
  2026-12, where the values from 4 to 8 are within 1 percent of each other) and
  $c' = 1/2$ otherwise (not measured). For $n \ge 2$, Dixon's lifting inverts
  at an order of about $2 d$ to $16 d$, depending on $n$. Up to this order it
  does the same products, with more copies. Beyond, it does two products by
  $m \times m$ matrices for each coefficient of $X$ instead of one, but the
  inverse at order `prec` costs more, about $m^3 M(\mathit{prec})$: the more
  rows, the longer the precision up to which this is worth it. With fewer rows,
  the divide and conquer or Dixon's lifting is as fast, except for large
  degrees, where the $\log(d)$ of the divide and conquer matters
  ([](#choice-near)). For $n \ge 2 m$, the inverse takes at most half of the
  memory of $X$.

This gives the following rule, for $\mathit{prec} > 8 (d + 1)$:

1. the basecase if $d \le d_B$ and $c\, \mathit{prec}\, n \ge m d$;
2. otherwise, the truncated inverse at order `prec` followed by one product if
   $n \ge 2 m$ and $\mathit{prec}\, m \le c' n (d + 1)$;
3. otherwise, the divide and conquer if $\mathit{prec}\, n \le c'' m d$;
4. otherwise, Dixon's lifting with its default order.

Here $c = 32$, or $c = 4$ for big moduli, and $d_B$ is given by the next table;
with IFMA and a modulus which is not big, both are doubled. Moreover, $d_B$ is
at most 24 for a single transform and $n > 4$. The constant $c'$ is given
above, and $c'' = 3$ with IFMA, $c'' = 2.5$ otherwise.

| Dimension | Several transforms | Single transform |
|---|---|---|
| $m \le 4$ ($m \le 8$ with IFMA and a modulus which is not big) | 48 | 24 |
| larger $m$, modulus which is not big | 24 | 12 |
| larger $m$, big modulus | 12 | 12 |

These thresholds are from a 2026-12-04 run, on six machines, and $c''$ from the
`make tune` runs of Dec 2026, which chose 3 on every run with IFMA and 2.5 on
every other run (Apple M4, Meteor Lake, Cascade Lake), 1 to 1.5 percent better
than 3 there.

### Precision close to the degree {#choice-near}

For $\mathit{prec} \le 8 (d + 1)$ (precision close to the degree, as for the
quotient of a division with remainder computed on reversed matrices), there are
several changes, measured on one machine only (Sapphire Rapids, 2026-12). They
are considered in this order.

- **Truncated inverse, large degrees**, for $n \ge m$ and $\mathit{prec} \le 2
  (d + 1)$: the truncated inverse at order `prec` followed by one product is
  used from $d = 512$, for $m \le 4$, big moduli, or a single transform (for
  the latter, on average 5% faster than the best of the divide and conquer and
  Dixon's lifting for $m = 2$ to 64, on Sapphire Rapids).
- **Divide and conquer, big moduli**, $m \ge 32$ and $d \le 8$ with $n \ge
  m/4$: the divide and conquer is faster than the basecase, whose $d m^3$
  dominates (at 30 bits, the basecase stays faster there).
- **Basecase, big moduli**: for `prec` up to $4 (d + 1)$, the basecase is the
  fastest up to $d$ of about 256 ($m = 2$), 128 ($m \le 4$), 64 ($m \le 8$), 32
  ($m \le 32$), 16 ($m > 32$), and its $d m^3$ for the $\hat A_i$ matters only
  when $n\, \mathit{prec} < 4 m$; for longer `prec`, half these bounds, $n \le
  m$ (or $m d \le 128$) and $n\, \mathit{prec}$ at least $m d / 4$ (the stored
  transforms of the divide and conquer and Dixon's lifting are reused more);
  all bounds are halved for $n \ge 2 m$ and $\mathit{prec} / (d + 1) \le c' n /
  m$, where the truncated inverse is faster than the other two.
- **Basecase, IFMA kernels** of `nmod_mat_mul`, moduli of 33 to 52 bits needing
  several transforms, and $n \le m$: the basecase is the fastest up to $d$ of
  about 128 (no gain up to 32 bits, and a loss for a single transform); this
  replaces $d_B$ in the rule above.

When none of these applies, the rule above is used for moduli which are not
big; for big moduli, only its steps 2 to 4 are. In both cases, $c'' = 3$ on all
machines.

## Basecase: coefficient by coefficient {#basecase}

This is `nmod_poly_mat_solve_series_basecase`. The identity $X A = B \bmod
x^{\mathit{prec}}$ gives

$$ X_t = \bar B_t + \sum_{1 \le i \le \min(t, d)} X_{t-i} \hat A_i, $$

where $\bar B_t = B_t A_0^{-1}$ (zero for $t \ge \operatorname{length}(B)$) and
$\hat A_i = - A_i A_0^{-1}$. This sum is one product of two matrices, with $k =
\min(t, d)$:

$$ \begin{bmatrix} X_{t-k} & \cdots & X_{t-1} \end{bmatrix}
   \begin{bmatrix} \hat A_k \\ \vdots \\ \hat A_1 \end{bmatrix}, $$

of dimensions $n \times (k m)$ and $(k m) \times m$; the right one is formed by
the last $k m$ rows of the matrix made of $\hat A_d, \ldots, \hat A_1$.

This is Dixon's lifting with order 1 on $X (A A_0^{-1}) = B A_0^{-1}$, whose
constant coefficient is the identity: no truncated inverse, and one product per
coefficient. There is no residue: each $X_t$ is "pulled" from the last $d$
coefficients of $X$, instead of being "pushed" onto the next coefficients of a
residue as in `nmod_poly_mat_solve_series_dixon`.

### Dot products {#dot-products}

For small dimensions, the products of the basecase are computed as $n m$ dot
products: this avoids the overhead of `nmod_mat_mul`, which dominates for a few
dozen operations. The rule is $n \le 8$ and

- without IFMA, $m \le 6$ for moduli of at most 50 bits, and $m \le 4$ above;
- with IFMA, for moduli of at most 52 bits, $m \le 2$, or $m \le 4$ and $n m
  \le 8$, or $m \le 6$ and $n = 1$; and $m \le 4$ above.

This was measured in 2026-12 on five machines (Xeon Ice Lake SP and Sapphire
Rapids with AVX-512 IFMA, Xeon Cascade Lake with AVX-512 without IFMA, Core
Ultra 7 165H with AVX2, Apple M4 Max), $m = 2$ to 12, $n = 1$ to 8, $d = 1$ to
32, $\mathit{prec} = 32 d$ to $1024 d$, primes of 17, 30, 50 and 60 bits and
the FFT prime 1108307720798209 (geometric means per $(m, n)$ over the degrees
and moduli). Without IFMA, dot products are 1.06 to 2.4 times faster for $m \le
6$ below $2^{50}$ (they still win up to $m = 12$ on some of these machines, not
on all), and 1.03 to 1.8 times for $m \le 4$ above; with IFMA, below $2^{52}$,
they are 1.07 to 2.3 times faster in the region given above, and up to 3.2
times slower outside of it (for $m = 8$ and $n = 8$). With this rule, the
basecase is on average 2% to 10% slower than with the better of the two for
each input of that grid, depending on the machine (3% to 32% with dot products
for $m \le 4$ and $n m \le 8$ only).

## Divide and conquer {#divide-and-conquer}

This is `nmod_poly_mat_solve_series_divconquer`. The recursion works on
intervals $[\mathit{lo}, \mathit{hi})$ of coefficients, starting from $[0,
\mathit{prec})$. The residue of $[\mathit{lo}, \mathit{hi})$ is $B -
X_{<\mathit{lo}} A$ restricted to these coefficients, where $X_{<\mathit{lo}} =
X \bmod x^{\mathit{lo}}$. The solution is computed in place: the coefficients
$[\mathit{lo}, \mathit{hi})$ of the residue are replaced by those of $X$ when
the node $[\mathit{lo}, \mathit{hi})$ of the recursion is solved.

A node $[\mathit{lo}, \mathit{hi})$ of width $w = \mathit{hi} - \mathit{lo}$ is
split at $\mathit{mid} = \mathit{lo} + h$, with $h$ the largest power of two
less than $w$: the left half is solved, then the residue of the right half is
updated with the contribution of the left half, and the right half is solved.
The contribution of $X_i$ to the residue only reaches the coefficients $i + 1$
to $i + d$: so only the last $h' = \min(h, d)$ coefficients of the left half
contribute, and only to the first $L = \min(\mathit{hi} - \mathit{mid}, d)$
coefficients of the right half. The update of the coefficients $[\mathit{mid},
\mathit{mid} + L)$ consists in subtracting the middle product

$$ ((S\, (A \operatorname{div} x)) \operatorname{div} x^{h'-1}) \bmod x^L, $$

where $S$ is formed by the $h'$ coefficients $[\mathit{mid} - h',
\mathit{mid})$ of $X$ (the constant coefficient of $A$ does not contribute).
All the nodes whose left half has the same $h$ have the same $h'$, and the same
window up to its length: the transforms of $A \operatorname{div} x$ for these
middle products are computed once (see
`nmod_poly_mat_mulmid_precomp_right_init`); in particular, all nodes with $h
\ge d$ share them.

**Leaves.** For $w$ at most the width `base`, the lifting is done coefficient
by coefficient, on the residue $R$ and the solution $W$ of the leaf:

$$ R_t \gets R_t - \begin{bmatrix} W_{t-k} & \cdots & W_{t-1} \end{bmatrix}
   \begin{bmatrix} A_k \\ \vdots \\ A_1 \end{bmatrix}, \qquad
   W_t = R_t A_0^{-1}, $$

with $k = \min(t, d)$: one product with the stacked coefficients of $A$, and
one by $A_0^{-1}$.

### Default width of the leaves {#leaves}

A leaf of width $w$ costs about $w \min(w, d) / 2$ products of $n \times m$ by
$m \times m$ matrices, and each level of the recursion costs about
$\mathit{prec}\, n m^2 n_p$ pointwise products plus the transforms of the left
operands and of the results: the levels are cheaper relative to the leaves for
a single transform and large $m$, and the leaves are cheaper when
`nmod_mat_mul` is faster (with IFMA, below $2^{52}$), more expensive above
$2^{50}$ without IFMA. The default width is

- for a single transform or a big modulus, 16 if $m \le 16$, and 8 beyond;
- otherwise, 32 if $m < 128$ (16 on aarch64), and 16 beyond;

and twice these values with IFMA for moduli which are not big. These are the
default values, which `make tune` can change. They are from a 2026-12-04 run,
on five machines, and from the `make tune` runs of Dec 2026: with a single
transform, the width 16 is best at $m = 16$, and 8 at $m = 32$ and 64.

### Stored transforms {#divide-and-conquer-transforms}

The middle products for a given $h'$ have a left operand of length $h'$, the
right operand $(A \operatorname{div} x) \bmod x^{2h'-1}$, and the window $[h' -
1, 2h' - 1)$: this is about the shape of the products of Dixon's lifting with
order $h'$ and $\deg(A) = h'$, and the thresholds started from those of
[](#dixon-transforms), with $h'$ for $\deg(A)$; a single product does not reuse
the transforms. The transforms are stored if there are at least two such
products, $h' > 4$, and

- for $n_p = 1$: $h'^2 m \ge 64$ and $h' m \ge 12$;
- for $n_p = 2$: $h'^2 m \ge 256$ and $h' m \ge 64$;
- for $n_p = 3$: $h'^2 m \ge 256$ and $h' m \ge 32$

(thresholds from a 2026-12-04 run, on five machines).

## Dixon's lifting {#dixon}

This is `nmod_poly_mat_solve_series_dixon`. Let $\sigma$ be the order (`order`)
and $C = A^{-1} \bmod x^\sigma$. The chunks $X^{(k)}$ of $X$ (coefficients of
degree $k$ to $k + \sigma - 1$, for $k = 0, \sigma, 2\sigma, \ldots$) are
obtained from the residues $R^{(k)} = (B - X_{<k} A) \operatorname{div} x^k$,
where $X_{<k}$ is the sum of the chunks before $k$, that is, $X_{<k} = X \bmod
x^k$:

- low product: $X^{(k)} = R^{(k)} C \bmod x^\sigma$;
- middle product: $R^{(k + \sigma)} = (R^{(k)} - X^{(k)} A) \operatorname{div}
  x^\sigma$ (note that $X^{(k)} A = R^{(k)} \bmod x^\sigma$).

The residue is not stored as such, since it would have the length of $B$;
instead, $R^{(k)} = (B \operatorname{div} x^k) + E^{(k)}$ with $E^{(k)} =
-(X_{<k} A) \operatorname{div} x^k$, which has length less than
$\operatorname{length}(A)$ since $X_{<k}$ has length at most $k$:

- $X^{(k)} = (W + E^{(k)}) C \bmod x^\sigma$, with $W$ the window of $B$ formed
  by its coefficients $[k, k + \sigma)$;
- $E^{(k + \sigma)} = (E^{(k)} \operatorname{div} x^\sigma) - (X^{(k)} A)
  \operatorname{div} x^\sigma$.

Then $X A = B \bmod x^{\mathit{prec}}$ for $X = \sum_k x^k X^{(k)}$. At each
iteration, only the coefficients needed for the remaining precision
$\mathit{prec} - k$ are computed, and the last iteration computes no residue.

### Stored transforms and default order {#dixon-transforms}

The products can use stored transforms of the truncated inverse $C$ and of $A$
(see `nmod_poly_mat_mulmid_precomp_right_init`). Let $N$ be the length of the
transforms of the low product, which fixes the default order (about $N - d$,
see `nmod_poly_mat_solve_series_dixon`), where here $d = \deg(A) \ge 1$.

With stored transforms, an iteration costs about $n m^2 n_p N$ pointwise
products, plus the transforms of the $n m$ entries of the left operands, for
$N - d$ new coefficients; the truncated inverse costs about $m^\omega M(N -
d)$, once. For one row, the best $N$ is the smallest power of two $N \ge
\max(16, 2 d)$, so that the order is between $d$ and $3 d$; with more rows the
transforms of $C$ are reused more and longer orders pay: $N \ge 2 d f$ with $f
= 2$ up to 4 rows, 4 up to 16, 8 above. Without stored transforms, each product
transforms $C$ again (or multiplies short polynomials), and the default order
is $8 \operatorname{length}(A)$.

Products of short polynomials (as the middle products use for short operands)
are faster for small degrees and dimensions. The thresholds depend on the
number of transforms $n_p$:

- $n_p = 1$: $d^2 m \ge 64$ and $d m \ge 32$;
- $n_p = 2$: $d^2 m \ge 256$ and $d m \ge 64$;
- $n_p = 3$: $d^2 m \ge 256$ and $d m \ge 32$;

and stored transforms are not used for more than 4 rows if $d < 4$. With this
automatic choice, a lifting with a single iteration (order at least `prec`)
does not store transforms: they would be used only once.

This was measured in 2026-11 on an Intel Xeon (AVX-512), against a version with
no stored transforms and with order $8 \operatorname{length}(A)$, for one row
and $\mathit{prec} = 2 m d + 1$, $m = 2$ to 256, $d = 1$ to 4096, primes of 20
to 60 bits. With the rule above, the stored transforms are 1.5 to 7 times
faster from $d^2 m$ of a few thousands on (e.g. $m = 64$, $d = 32$: 0.18 s
against 1.24 s for a 60-bit prime; geometric mean of the ratios over the grid
1.6 to 2.0), and lose at most 10% to 20% near the thresholds; for 2 to 64 rows,
they are 1.2 to 2.2 times faster with the factor $f$ above, except for degrees
below 4, where the products of several rows by $C$ and $A$ without stored
transforms use the constant matrix products of the Vandermonde routines and are
up to 2.6 times faster (e.g. 128 rows, $m = 128$, $d = 2$, 30-bit prime); for
$B$ of length `prec`, they are 2 to 6 times faster. The thresholds and the
factor $f$ were measured on this machine only.

## High-order lifting {#high-order-lifting}

This is `nmod_poly_mat_solve_series_high_order_lifting`, see [@Sto2003]. Let $e
\ge \deg(A)$, $e \ge 1$, and suppose that $B$ has degree less than $e$.

**Residues.** Dixon's lifting at order $e$ defines $R_0 = B$ and

$$ Y_k = R_k A^{-1} \bmod x^e, \qquad
   R_{k+1} = (R_k - Y_k A) \operatorname{div} x^e, $$

so that $X = \sum_k x^{k e} Y_k \bmod x^{\mathit{prec}}$; each $R_k$ has degree
less than $e$.

**Jumping $s$ steps.** Write $R_k A^{-1} = P + x^{s e} Q$ with $\deg(P) < s e$.
Then $x^{s e} R_{k+s} = R_k - P A$, hence $R_{k+s} = Q A$, and since $R_{k+s}$
has degree less than $e$:

$$ R_{k+s} = ((Q \bmod x^e)\, A) \bmod x^e. $$

**Slices.** As $R_k$ has degree less than $e$, $Q \bmod x^e = ((R_k A^{-1})
\operatorname{div} x^{s e}) \bmod x^e$ only involves the coefficients of
$A^{-1}$ of degree $s e - e + 1$ to $s e + e - 1$, that is, the slice $S_s$ of
$A^{-1}$:

$$ Q \bmod x^e = ((R_k S_s) \operatorname{div} x^{e-1}) \bmod x^e. $$

**Doubling.** The residues $R_0, \ldots, R_{s-1}$ are stacked in one matrix.
One step computes $R_s, \ldots, R_{2s-1}$ from them and $S_s$ (two products),
and $S_{2s}$ from $S_s$ ([](#lifting-slices)). Starting from $R_0$ and $S_1$,
about $\log_2(n_b)$ steps give the $n_b = \lceil \mathit{prec}/e \rceil$
residues, then all $Y_k$ come from one product.

### Lifting the slices of the inverse {#lifting-slices}

::: algorithm From $S_s$ to $S_{2s}$ {#alg-lift-slice}
**Input:** $A$ of degree at most $e \ge 1$ with $A(0)$ invertible, the slice
$S_s$ of $A^{-1}$ (its coefficients of degree $s e - e + 1$ to $s e + e - 1$)
for some $s \ge 1$, and $C = A^{-1} \bmod x^e$.

**Output:** the slice $S_{2s}$.

1. $T = (S_s \bmod x^e)\, A \bmod x^e$
2. $N = ((T S_s) \operatorname{div} x^{e-1}) \bmod x^e$
3. $M = ((N A) \operatorname{div} x^e) \bmod x^{e-1}$
4. Return $S_{2s} = N - x^e (M C \bmod x^{e-1})$.
:::

Here $T$ is the residue of Dixon's lifting for $B = I$ at offset $s e - e + 1$,
so that the coefficients of $A^{-1}$ from degree $2 s e - e + 1$ on are those
of $T A^{-1}$ from degree $s e$ on; the first $e$ of them are $N$, as for the
residues. For the other $e - 1$: $W = A^{-1} \operatorname{div} x^{2 s e - e +
1} = N + x^e W'$ is such that $W A$ has degree less than $e$, hence $W' A = -(N
A) \operatorname{div} x^e$, and $W' \bmod x^{e-1} = -(M C) \bmod x^{e-1}$.

## Truncated inverse {#truncated-inverse}

These are the algorithms of [](nmod_poly_mat_inverse). Here $X = A^{-1} \bmod
x^\sigma$ is the truncated inverse of $A$ (`pmat`) at order $\sigma$ (`order`).

### Basecase {#inverse-basecase}

$X$ is the power series solution of $X A = I$, computed by the basecase of
`nmod_poly_mat_solve_series` ([](#basecase)), where $\bar B_0 = A_0^{-1}$ and
the other $\bar B_t$ are zero: each coefficient of $X$ is obtained from the
previous $\deg(A)$ ones by one product of constant matrices.

### Newton iteration {#newton}

The Newton iteration $X \gets X - X (A X - I)$ doubles the precision. The
truncation order used is half of the requested one, rounding up (until arriving
below the basecase cutoff). Going from precision $\sigma'$ to precision
$\sigma'' \le 2 \sigma'$, with $X = A^{-1} \bmod x^{\sigma'}$ of length at most
$\sigma'$:

1. $E$ is formed by the coefficients of degree $\sigma'$ to $\sigma'' - 1$ of
   $A X$, so that $A X = I + x^{\sigma'} E \bmod x^{\sigma''}$ (one middle
   product);
2. $F = X E \bmod x^{\sigma'' - \sigma'}$ (one low product);
3. $X \gets X - x^{\sigma'} F$, that is, the coefficients of degree $\sigma'$
   to $\sigma'' - 1$ of $X$ are set to those of $-F$ ($X$ has length at most
   $\sigma'$ before this update).

### Thresholds {#inverse-thresholds}

The general interface `nmod_poly_mat_inv_series` uses the basecase if the order
is less than a cutoff, or if the length of $A$ is at most some bound, and
Newton iteration otherwise. The two values are provisional; they depend on the
dimension $m$:

| Dimension $m$ | up to 8 | 9 to 16 | 17 to 32 | above 32 |
|---|---|---|---|---|
| order (`_nmod_poly_mat_inv_series_cutoff`) | 64 | 48 | 32 | 24 |
| length of $A$ (`_nmod_poly_mat_inv_series_short_length`) | 9 | 9 | 9 | 5 |

First data points for the second one (order 8000, 60-bit prime, Intel Xeon
AVX-512), basecase vs Newton: for $m = 4$, the basecase is faster up to length
about 14 to 16 (4.1 vs 6.3 ms at length 10, 6.0 vs 6.2 ms at length 16, 8.6 vs
6.8 ms at length 24), so that 9 is too small there; for $m = 16$, the crossover
is close to 9 (185 vs 172 ms at length 10); for $m = 48$, both are within 6% at
length 10 (3.41 vs 3.23 s), so that 5 may be slightly small.
