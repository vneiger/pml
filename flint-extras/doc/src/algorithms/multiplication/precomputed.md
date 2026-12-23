---
title: Precomputed and wrapped products
summary: Repeated middle products by a fixed right operand with stored transforms, remainders $A - QB$ by wrapped (cyclic) products, and the rules that choose when to use them.
order: 50
---

This page is about two ways to save transforms in the products by `fft_small`
([](algorithms/multiplication/fft)): storing the transforms of an operand which
is used several times, and computing $A - QB$ when it is known to be short.

## Fixed right operand {#fixed-right}

For repeated products by a fixed right operand $B$ ($k \times n$), the plan,
for left operands $A$ with entries of length at most $\ell_A$ and the window
$[\mathit{nlo}, \mathit{nhi})$, and the transforms of the entries of $B$
(scaled by the normalization factors) are computed once by
`nmod_poly_mat_mulmid_precomp_right_init`, and kept in the layout of the
pointwise stage. A product then costs the transforms of the entries of $A$, the
pointwise products and the inverse transforms of the entries of the result, as
in `_nmod_poly_mat_mulmid_sd_fft_direct`; the $k n$ transforms of $B$ are not
redone. For a single row of $A$, as in Dixon's lifting, those were most of the
cost.

The window may be shortened at each product, to $[\mathit{nlo}, \mathit{nhi}')$
with $\mathit{nhi}' \le \mathit{nhi}$, and the entries of $A$ may be shorter
than $\ell_A$: the plan stays valid. For a cyclic window plan
([](algorithms/multiplication/middle-product#window)), the coefficients the
cyclic convolution folds back still land below $\mathit{nlo}$; for the
transposed product
([](algorithms/multiplication/middle-product#fft-transposed)), the entries of
the reversed side are reversed to the bound $s_n = \min(\ell_A, \ell_B)$, where
$\ell_B$ bounds the length of the entries of $B$, and those of the other side
are read on the coefficients of the shift, whatever their length.

As in `nmod_poly_mat_mulmid`
([](algorithms/multiplication/middle-product#reductions)), $B$ is truncated at
$\mathit{nhi}$, and when the entries of $A$ are not longer than those of $B$
nor than $\mathit{nlo}$, its coefficients below $\mathit{nlo} - \ell_A + 1$ are
dropped. $A$ is not known at initialization: it keeps its low coefficients.

### Choice between stored transforms and plain products {#choice-fixed-right}

**At initialization** (`nmod_poly_mat_mulmid_precomp_right_init`), the
transforms of $B$ are stored unless one of these conditions holds:

- FLINT was built without `fft_small`, or there is no plan;
- $\min(\ell_A, \mathit{nhi})$ is less than 4 for moduli above 32 bits, less
  than 8 up to 32 bits: the plain middle products use other routines than the
  transforms, or products of short polynomials, and are faster;
- they would take more than the larger of 1 GiB and 16 times the coefficients
  of $B$.

**At each product** (`nmod_poly_mat_mulmid_precomp_right`), for $A$ of size $m
\times k$ and length $\ell_1$, with this automatic choice,
`nmod_poly_mat_mulmid` is called even if transforms are stored when the plain
middle product is expected to be faster:

- For $\mathit{nlo} = 0$ and one row ($m = 1$), when $\ell_1 < \beta$ (the
  plain products of one row use products of polynomials up to longer operands,
  see [](algorithms/multiplication/choice#thin)). The bound $\beta$ is 16 for
  moduli above 32 bits and 32 up to 32 bits, times 4 for an inner dimension $k
  \le 2$, times 2 for $k = 3, 4$, times $1/2$ for $k \ge 32$, provided $k \le
  4$ or the right operand has length at least 128 (for shorter ones and larger
  $k$, the stored transforms are faster).
- For $m, k \ge 2$, when `nmod_poly_mat_mulmid` would use FLINT's product for a
  very short left operand
  ([](algorithms/multiplication/choice#short-left-flint)) and moreover $\ell_1
  \min(k, n) \le c$, with $c = 32, 32, 128, 512, 128$ for the kinds 0 to 4 of
  [](algorithms/multiplication/choice#kinds). FLINT's product costs about $m k
  n$ products of a polynomial of length $\ell_1$ by one of length
  $\mathit{nhi}$, the stored transforms the transforms of the $m k$ entries of
  $A$ and of the $m n$ entries of the result plus $m k n$ pointwise products,
  so FLINT's product loses as $\ell_1$ and $\min(k, n)$ grow.
- For $m, k \ge 2$, when `nmod_poly_mat_mulmid` would not use FLINT's product,
  and would use the products of coefficient matrices for a very short left
  operand ([](algorithms/multiplication/choice#short-left)) with the bound
  $\ell_1 \le a + b / (2 s)$ instead of $\ell_1 \le a + b / s$, since the
  stored transforms are cheaper than the plain transformed products. The
  exception for larger dimensions and short windows is ignored here:
  `nmod_poly_mat_mulmid` stays faster than the stored transforms.

The bounds at initialization, the bound $\beta$ and the bound $c$ were measured
on one machine only (Sapphire Rapids, 2026-12), with $c$ extrapolated to the
machines without IFMA; they are to be retuned per machine.

## Wrapped products {#wrapped}

Let $L = 2^{\max(4, \lceil \log_2 N \rceil)}$ for $N \ge 1$: the smallest power
of two at least $\max(N, 16)$. The wrapped product of $Q$ and $B$ at $N$ is the
polynomial matrix $((Q B) \bmod (x^L - 1)) \bmod x^N$, both reductions being
entrywise.

If $A$ is a matrix such that every entry of $R = A - Q B$ has length at most
$N$ (degree less than $N$), then

$$ R = \big( (A \bmod (x^L - 1)) \bmod x^N \big) - \big( ((Q B) \bmod (x^L - 1)) \bmod x^N
\big). $$

This computes $R$ (e.g. the remainder of a division by a column reduced $B$,
with $N$ its largest column degree) with transforms of length $L$, about $N$,
instead of about $N + \operatorname{length}(Q)$ for the low product $(Q B)
\bmod x^N$. This is `_nmod_poly_mat_sub_mul_wrap`; see
[](algorithms/systems/division) for its use in divisions.

The wrapped product (`_nmod_poly_mat_mul_wrap_sd_fft_direct`) is computed as in
[](algorithms/multiplication/fft#direct), with operands reduced modulo $x^L -
1$, so that at most $m \min(\ell_Q, \ell_B, L)$ products of two residues
accumulate onto one output coefficient, with $m$ the inner dimension, and
$\ell_Q$ and $\ell_B$ bounds on the lengths of the entries of $Q$ and of $B$.
The window $[0, N)$ of a convolution of length $L$, a power of two at least 16,
gives such a plan.

### Choice between the wrapped and the low product {#choice-wrapped}

This is the rule of `_nmod_poly_mat_sub_mul_wrap` with `method` -1, for $Q$ of
size $k \times m$ with entries of length at most $\ell_Q$ and $B$ of size $m
\times n$ with entries of length at most $\ell_B$. The low product truncates
its operands at $N$, so its transforms have length about $q + b - 1$, with
$q = \min(\ell_Q, N)$ and $b = \min(\ell_B, N)$, against $L$ for the wrapped
product, which is never chosen when $q + b - 1 \le L$. Otherwise, the wrapped
product is chosen when all of these hold:

- $N \ge 16$ (below, the low product uses other routines than the `fft_small`
  transforms);
- the low product does not go to FLINT's product for a very short left operand
  ([](algorithms/multiplication/choice#short-left-flint));
- for thin shapes (one row, $k = 1$, one column, $n = 1$, or $m = 1$): $r q \ge
  N$, with $r = 4$, except with IFMA and the kind 3 where $r = 2$ for several
  rows and $r = 1$ for one row: there the low product uses products of
  polynomials, of coefficient matrices or the Vandermonde routines, whose cost
  grows with $q$, and beats the wrapped product for $Q$ short against $N$;
- for one row ($k = 1$): $q > 64$, or $q = 64$ and $m$ is at least 8 (4 for
  moduli above 32 bits): below, the low product of one row goes to products of
  polynomials (see [](algorithms/multiplication/choice#thin));
- for several rows: $q \ge T$, with $T$ depending on $s = \min(k, m)$ and on
  the kind of the low product (kinds 0 to 4 of
  [](algorithms/multiplication/choice#kinds)), as given below;
- for several rows and $N < 32$: the modulus is above 32 bits or $m \le 4$, and
  $m \ge 2$.

| Kind | $T$ with IFMA | $T$ without IFMA |
|---|---|---|
| 0, 2 | $\max(12, 2 s)$ | $\max(12, 2 s)$ |
| 1, 4 | 6, or 4 for $s \ge 16$ | 6 |
| 3 | $\max(24, 8 s)$ | 6 |

For the kind 3 with IFMA, the low products by `sd_fft_matmul` or the
Vandermonde routines, on `nmod_mat_mul` with IFMA, are faster than the wrapped
product up to $Q$ about as long as $N$ for $s = 16$ to 32.

The thin shapes and the families of machines were measured on five machines
(2026-12), the rest on one machine only (Sapphire Rapids, 2026-12), including
the moduli with a direct (single-prime) transform and the rule below for a
fixed $B$; to be retuned per machine.

### Wrapped products by a fixed right operand {#fixed-wrapped}

`_nmod_poly_mat_sub_mul_wrap_precomp_init` stores the transforms of $B$ either
at the wrapped length $L$, or for the low product, i.e. the middle product with
the window $[0, N)$ as in [](#fixed-right). The number of rows $k$ of $Q$ is
unknown. For the automatic choice, the wrapped product is chosen when $q + b -
1 > L$, $q \ge 4$ and $8 m q \ge N$ (for shorter $Q$ and few rows of $B$, the
products without stored transforms are faster), within the same memory bound as
in [](#choice-fixed-right).
