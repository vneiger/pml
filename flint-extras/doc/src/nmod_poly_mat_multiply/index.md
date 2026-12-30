---
title: nmod_poly_mat_multiply.h
header: nmod_poly_mat_multiply.h
extra-headers: nmod_poly_mat_extra
description: Products and middle products of polynomial matrices, by evaluation and interpolation, FFT, or products of constant matrices.
category: Univariate polynomial matrices
order: 50
---

Products, middle products and wrapped products of univariate polynomial
matrices. The general interfaces, which pick an algorithm depending on
parameters, are `nmod_poly_mat_multiply` and `nmod_poly_mat_mulmid`.

::: summary algorithms/multiplication/choice :::

## Conditions on the modulus {#conditions}

::: macro
NMOD_POLY_CAN_USE_VANDERMONDE1(modn, len)

For `nmod_poly_mat_mul_vandermonde1`, we need $0, \ldots, \mathit{len}-1$ to be
distinct points in $\Z/\mathit{modn}\Z$ with invertible differences; for
`modn` prime, this is `modn >= len`, which is the test (for a composite `modn`,
this test is not sufficient).
:::

::: macro
NMOD_POLY_CAN_USE_VANDERMONDE2(modn, len)

For `nmod_poly_mat_mul_vandermonde2`, which uses the points $\pm 1, \ldots,
\pm P$ with $P = \lceil \mathit{len} / 2 \rceil$, we need $1^2, 2^2, \ldots,
P^2$ to be distinct points in $\Z/\mathit{modn}\Z$ with invertible differences,
and 2 to be invertible; for `modn` prime, this is `modn` odd and `modn > len`,
which is the test (for a composite `modn`, this test is not sufficient).
:::

::: macro
NMOD_POLY_MAT_CAN_USE_WAKSMAN(modn)

For `nmod_poly_mat_mul_waksman`, we need 2 to be invertible in
$\Z/\mathit{modn}\Z$, i.e. `modn` odd.
:::

## Products {#products}

::: function
void nmod_poly_mat_mul_vandermonde1(nmod_poly_mat_t C, const nmod_poly_mat_t A, const nmod_poly_mat_t B)
void nmod_poly_mat_mul_vandermonde2(nmod_poly_mat_t C, const nmod_poly_mat_t A, const nmod_poly_mat_t B)

Multiplication for polynomial matrices: sets `C = A * B`, using evaluation and
interpolation at arithmetic points, done by matrix products
([](algorithms/multiplication/evaluation#vandermonde)). Output can alias input.

With `len == max_length(A) + max_length(B) - 1`:

- `nmod_poly_mat_mul_vandermonde1` requires that the field contains distinct
  points $0, 1, 2, \ldots, \mathit{len}-1$ (for $\Z/p\Z$, equivalent to
  cardinality `>= len`, see `NMOD_POLY_CAN_USE_VANDERMONDE1`);
- `nmod_poly_mat_mul_vandermonde2` requires that the field contains distinct
  points $1^2, 2^2, \ldots, P^2$, with $P = \lceil \mathit{len} / 2 \rceil$,
  and has characteristic $\ne 2$ (for $\Z/p\Z$, equivalent to `p` odd and `p >
  len`, see `NMOD_POLY_CAN_USE_VANDERMONDE2`).
:::

::: function
void nmod_poly_mat_mul_waksman(nmod_poly_mat_t C, const nmod_poly_mat_t A, const nmod_poly_mat_t B)

Multiplication for polynomial matrices: sets `C = A * B`, using Waksman's
algorithm [@Wak1970], which does about half of the polynomial products of the
cubic algorithm. Output can alias input. Requires an odd modulus, see
`NMOD_POLY_MAT_CAN_USE_WAKSMAN`.
:::

::: function
void nmod_poly_mat_mul_geometric(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, const nmod_poly_mat_t pmat2)
void _nmod_poly_mat_mul_geometric_precomp(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, slong len1, const nmod_poly_mat_t pmat2, slong len2, nmod_geometric_progression_t G)

Multiplication for polynomial matrices, using evaluation-interpolation at
geometric progression ([](algorithms/multiplication/evaluation#geometric)).
Output can alias input; the modulus must be prime; multithreaded (FLINT thread
pool).

In `_nmod_poly_mat_mul_geometric_precomp`, `G` is precomputed to support
evaluation and interpolation with `G->len >= len1+len2-1`. The other variant
computes `G`, assuming this is feasible (not checked: an exception is raised
otherwise), see `NMOD_POLY_CAN_USE_GEOMETRIC`.
:::

::: function
void nmod_poly_mat_mul_sd_fft_direct(nmod_poly_mat_t C, const nmod_poly_mat_t A, const nmod_poly_mat_t B)

Multiplication for polynomial matrices, using FLINT's `fft_small`
evaluation-interpolation with the naive matrix multiplication algorithm
performed directly on the transforms ([](algorithms/multiplication/fft)): sets
`C = A * B`. Output can alias input; multithreaded (FLINT thread pool). Works
for any modulus via a multi-modular strategy.

This falls back on `nmod_poly_mat_mul` if FLINT was built without `fft_small`.

::: details
The main computation is done modulo 1 to 4 50-bit FFT primes, the number of
which depends on the modulus, on the inner dimension and on the lengths of the
operands; this is followed by CRT (or a single transform modulo $p$ itself,
without CRT, when $p$ is a prime of 20 to 50 bits with $p - 1$ divisible by a
large enough power of two). In terms of memory, it takes about `(rdim*idim +
idim*cdim + rdim*cdim) * nprimes * 2^depth` doubles, where `2^depth` is the
transform length, up to a soft budget beyond which the rows of `A`, and if
needed the columns of `B`, are processed by groups; that budget is the larger
of a fixed floor and twice the size of the operands and the result, and the
storage is retained across calls.
:::
:::

::: function
void nmod_poly_mat_mul_sd_fft_matmul(nmod_poly_mat_t C, const nmod_poly_mat_t A, const nmod_poly_mat_t B)

Multiplication for polynomial matrices, using FLINT's `fft_small`
evaluation-interpolation and calling `nmod_mat_mul` on the evaluations
([](algorithms/multiplication/fft)): sets `C = A * B`. Output can alias input;
multithreaded (FLINT thread pool).

This falls back on `nmod_poly_mat_mul` if FLINT was built without `fft_small`.

::: details
Same evaluation-interpolation scheme as `nmod_poly_mat_mul_sd_fft_direct`, and
the same multi-modular strategy (1 to 4 50-bit FFT primes, then CRT), but the
products in the transformed domain are performed by `nmod_mat_mul` on the
matrix of evaluations at each point, rather than by a cubic kernel running
along the transforms.

In terms of memory, this takes about `(rdim*idim + idim*cdim + rdim*cdim) *
nprimes * 2^depth` words, where `2^depth` is the transform length, up to a soft
budget beyond which the rows of `A` and the columns of `B` are processed by
groups; that budget is the larger of a fixed floor and twice the size of the
operands and the result, and the storage is retained across calls.
:::
:::

::: function
void nmod_poly_mat_multiply(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, const nmod_poly_mat_t pmat2)

General interface: sets `res = pmat1 * pmat2`, picks an algorithm depending on
parameters ([](algorithms/multiplication/choice#products)). Output can alias
input. Works for any modulus.

A short operand times a long one with few columns (or rows) is computed by
slices of the long operand, so that the transforms are shorter than without
slices, and often only a few times longer than the short operand (see
[](algorithms/multiplication/choice#slices)).
:::

## Middle products {#middle-products}

All functions for middle products below compute `res <- (pmat1 * pmat2 mod
x^nhi) div x^nlo`, i.e., they set `res` to the `nhi - nlo` middle coefficients
`[nlo, nhi)` of the product `pmat1 * pmat2`; this requires `nlo >= 0` and `nhi
>= 0` (not checked), and `res` is zero if `nlo >= nhi`. Input `len1` and `len2`
is such that `pmat1` has length `<= len1` and `pmat2` has length `<= len2`.
Output can alias input.

::: function
void nmod_poly_mat_mulmid(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, const nmod_poly_mat_t pmat2, slong nlo, slong nhi)

General interface: middle product of `pmat1` and `pmat2` (see
[](nmod_poly_mat_multiply#middle-products)).

::: details
This truncates the operands at `nhi`, drops the useless low coefficients of one
of them (see [](algorithms/multiplication/middle-product#reductions) for the
rule), and calls `_nmod_poly_mat_mulmid`; the reduced operands are views of the
entries, no coefficient is copied (when `res` aliases `pmat1` or `pmat2` and an
operand is reduced, the result is computed in a temporary).

These reductions (e.g., if `pmat1` has length much less than `nlo`) are done in
this general interface, and so will not be done in case one directly calls
another function, such as the geometric variant.
:::
:::

::: function
void _nmod_poly_mat_mulmid(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, slong len1, const nmod_poly_mat_t pmat2, slong len2, slong nlo, slong nhi)

Main interface: picks the fastest variant depending on parameters
([](algorithms/multiplication/choice#middle-products)), including slices of the
long operand as in `nmod_poly_mat_multiply`.
:::

## Middle products by a fixed right operand {#precomp-right}

Precomputation for repeated middle products `res <- (pmat1 * pmat2 mod x^nhi')
div x^nlo` with `pmat2` fixed, `pmat1` varying with entries of length at most
`len1`, `nlo` fixed, and `nhi'` at most the `nhi` given at initialization (e.g.
the low products by a truncated inverse in Dixon's lifting, where `pmat1` is a
row vector). When the product goes through the `fft_small` transforms
(`_nmod_poly_mat_mulmid_sd_fft_direct`), the plan and the transforms of the
entries of `pmat2` are computed once and stored, and each product only
transforms `pmat1`, multiplies pointwise and transforms back the result.
Otherwise nothing is precomputed and each product calls `nmod_poly_mat_mulmid`.
See [](algorithms/multiplication/precomputed#fixed-right).

(The suffix `_right` leaves room for the same with a fixed left operand.)

::: type
nmod_poly_mat_mulmid_precomp_right_struct
nmod_poly_mat_mulmid_precomp_right_t

The precomputation, for a fixed right operand `pmat2`. The fields are:

- `pmat2`: a pointer to the right operand, which must not be modified or
  cleared while the precomputation is in use (it is read again by the products
  that do not use stored transforms);
- `len1`: bound on the lengths of the entries of `pmat1`, truncated at `nhi`;
- `nlo` and `nhi`: the window;
- `shift`: coefficients of `pmat2` dropped below `shift`;
- `len2`: length of `pmat2`, without the coefficients dropped;
- `kind`: kind of modulus, for the automatic choice (see
  [](algorithms/multiplication/choice#kinds));
- `automatic`: automatic choice (`method` -1 at initialization);
- `fft`: stored transforms, or `NULL`.

::: details
Memory: the stored transforms take about $\mathit{np} \cdot N$ doubles per
entry of `pmat2`, where $N$ is the transform length (about `len1 +
length(pmat2)`, or less for a window, see
`_nmod_poly_mat_mulmid_sd_fft_direct`) and $\mathit{np}$ the number of primes
(1 to 4); see `nmod_poly_mat_mulmid_precomp_right_init` for the bound it uses.
:::
:::

::: function
void nmod_poly_mat_mulmid_precomp_right_init(nmod_poly_mat_mulmid_precomp_right_t pre, const nmod_poly_mat_t pmat2, slong len1, slong nlo, slong nhi)

Initializes the precomputation; stores transforms whenever they are available
(`fft_small` transforms, and a plan exists), unless they would take more than
the larger of 1 GiB and 16 times the coefficients of `pmat2`, or the operands
are too small or too short for a product by one row to gain from them.

::: details
The operands are too small or too short when, roughly, `(min(len1,
length(pmat2)) - 1) min(pmat2->r, pmat2->c)` is below 8 to 128 depending on the
modulus and the machine: then nothing is stored and each product calls
`nmod_poly_mat_mulmid`. The products with several rows, or with an operand
shorter than `len1`, for which `nmod_poly_mat_mulmid` is expected to be faster
also call it, even if transforms are stored.

These rules are given in
[](algorithms/multiplication/precomputed#choice-fixed-right).
:::
:::

::: function
void _nmod_poly_mat_mulmid_precomp_right_init(nmod_poly_mat_mulmid_precomp_right_t pre, const nmod_poly_mat_t pmat2, slong len1, slong nlo, slong nhi, int method)

Same as `nmod_poly_mat_mulmid_precomp_right_init`, with the choice given by
`method`: 0 for no precomputation, 1 for stored transforms when available
(without memory bound nor condition on the operands), -1 for the automatic
choice.
:::

::: function
void nmod_poly_mat_mulmid_precomp_right(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, const nmod_poly_mat_mulmid_precomp_right_t pre, slong nhi)

Middle product `res = (pmat1 * pmat2 mod x^nhi) div x^nlo`, with `pmat2` and
`nlo` those of the precomputation.

`res` may alias `pmat1` but not `pmat2`. The coefficients of `pmat1` from `nhi`
on are ignored, since they do not contribute to the result; if `pmat1`, thus
truncated, has an entry longer than `len1`, the result is still correct
(`nmod_poly_mat_mulmid` is called). `nhi` must be at most the one given at
initialization (a larger value is replaced by it).
:::

::: function
int nmod_poly_mat_mulmid_precomp_right_is_fft(const nmod_poly_mat_mulmid_precomp_right_t pre)

Whether the precomputation stores transforms: returns 1 if this is the case,
and 0 otherwise.
:::

::: function
void nmod_poly_mat_mulmid_precomp_right_clear(nmod_poly_mat_mulmid_precomp_right_t pre)

Frees the memory used by the precomputation.
:::

## Middle products: specific algorithms {#mulmid-algorithms}

The functions below are the actual workers for middle products, with the
conventions of [](#middle-products).

::: function
void _nmod_poly_mat_mulmid_naive(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, slong len1, const nmod_poly_mat_t pmat2, slong len2, slong nlo, slong nhi)

Naive method: multiply, then shift and truncate.
:::

::: function
void _nmod_poly_mat_mulmid_coeffs(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, slong len1, const nmod_poly_mat_t pmat2, slong len2, slong nlo, slong nhi)

Products of coefficient matrices, for a short `pmat1`. Output may alias input.

::: details
This computes

$$ \mathit{res} = \sum_{l < \mathit{len1}} A_l \, B_{[\mathit{nlo}-l, \mathit{nhi}-l)}, $$

with $A_l$ the coefficient of degree $l$ of `pmat1` and $B_{[a, b)}$ the
coefficients $a$ to $b-1$ of the entries of `pmat2`: `len1` products $m \times
k \times (n (\mathit{nhi} - \mathit{nlo}))$ of constant matrices, for `pmat1`
$m \times k$ and `pmat2` $k \times n$.

This is suited to a short `pmat1` and few columns (the residual of an
approximant basis with few columns), where the other routines transform the $m
k$ entries of `pmat1` at the length of the window. See
[](algorithms/multiplication/middle-product#coeffs).
:::
:::

::: function
void _nmod_poly_mat_mulmid_sd_fft_direct(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, slong len1, const nmod_poly_mat_t pmat2, slong len2, slong nlo, slong nhi)
void _nmod_poly_mat_mulmid_sd_fft_matmul(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, slong len1, const nmod_poly_mat_t pmat2, slong len2, slong nlo, slong nhi)

Middle product via the `fft_small` transforms, as the multiplications
`nmod_poly_mat_mul_sd_fft_direct` and `nmod_poly_mat_mul_sd_fft_matmul` but
with the plan built for the window `[nlo, nhi)` of the convolution and only
that window reconstructed. Without `fft_small`, these functions call
`_nmod_poly_mat_mulmid_naive`.

No constraint on `len1`, `len2` (entries of `pmat1`, `pmat2` have length at
most `len1`, `len2`). Output may alias input; multithreaded.

::: details
The transforms have the cyclic length $N$, a power of two, when `max(len1,
len2, nhi) <= N` and `len1 + len2 - 1 - N <= nlo`, e.g. `N = 2^ceil(log2(nhi))`
when `len1 <= nlo + 1` and `len2 <= nhi`, and the length of the full product
otherwise. When it has a strictly shorter transform, the transposed product is
used instead: its transforms have length about `nhi - nlo + min(len1, len2)`.
See [](algorithms/multiplication/middle-product#fft).

Memory is bounded as in the multiplications, the result counted as its `nhi -
nlo` coefficients.
:::
:::

## Wrapped products {#wrapped}

These functions compute `A - Q B` with a short result, by wrapped (cyclic)
products.

Let `L = 2^max(4, ceil(log2(N)))` for `N >= 1` (the smallest power of two at
least `max(N, 16)`). The *wrapped product* of `pmat1` and `pmat2` at `N` is the
polynomial matrix whose entry `(i,j)` is `(pmat1 * pmat2)[i,j] mod (x^L - 1)`,
truncated at `x^N`. If `A` is a matrix such that every entry of `A - pmat1 *
pmat2` has length at most `N` (degree less than `N`), then `A - pmat1 * pmat2`
is `(A mod (x^L - 1)) mod x^N` minus the wrapped product: this computes `R =
A - Q B` when all entries of `R` have length at most `N` (e.g. the remainder of
a division by a column reduced `B`, with `N` its largest column degree) with
transforms of length `L`, about `N`, instead of about `N + length(Q)` for the
low product `(Q B) mod x^N`.

::: function
void _nmod_poly_mat_mul_wrap_sd_fft_direct(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, slong len1, const nmod_poly_mat_t pmat2, slong len2, slong N)

Actual worker: the wrapped product at `N` (see
[](nmod_poly_mat_multiply#wrapped)), via the `fft_small` transforms of length
`L` as in `_nmod_poly_mat_mulmid_sd_fft_direct`, with the operands reduced
modulo `x^L - 1` (entries of `pmat1`, `pmat2` of length at most `len1`, `len2`,
which may exceed `L`). Output may alias input.

Only with `PML_HAVE_MACHINE_VECTORS` (without it, `_nmod_poly_mat_sub_mul_wrap`
uses the low product).
:::

::: function
void _nmod_poly_mat_sub_mul_wrap(nmod_poly_mat_t R, const nmod_poly_mat_t A, const nmod_poly_mat_t Q, const nmod_poly_mat_t B, slong N, int method)

Computes `R = A - Q B`, assuming that every entry of `A - Q B` has length at
most `N` (not checked: otherwise `R` is not specified), for `A` and `R` of size
$k \times n$, `Q` of size $k \times m$, `B` of size $m \times n$. `R` may alias
`A`, `Q` or `B`. If `N` is nonpositive, `R` is zero.

The parameter `method` is:

- 1 for the wrapped product (see [](nmod_poly_mat_multiply#wrapped);
  `_nmod_poly_mat_mul_wrap_sd_fft_direct`, then `R = (A mod (x^L - 1)) mod x^N`
  minus it);
- 0 for the low product (`R = (A mod x^N) - (Q B mod x^N)`, by
  `nmod_poly_mat_mulmid`);
- -1 for the rule in [](algorithms/multiplication/precomputed#choice-wrapped).

Without `PML_HAVE_MACHINE_VECTORS`, the low product is always used.
:::

::: type
_nmod_poly_mat_sub_mul_wrap_precomp_struct
_nmod_poly_mat_sub_mul_wrap_precomp_t

Same as `_nmod_poly_mat_sub_mul_wrap`, with `B` and `N` fixed and `Q` varying
with entries of length at most `lenQ`: the transforms of `B` are computed once,
either at the wrapped length `L` or for the low product
(`nmod_poly_mat_mulmid_precomp_right_init` on `B` with the window `[0, N)`),
the choice being made by `method` as in `_nmod_poly_mat_sub_mul_wrap`.

- `B` must not be modified or cleared while the precomputation is in use;
- if `Q` has an entry longer than `lenQ`, the product is still correct
  (`_nmod_poly_mat_sub_mul_wrap` is called);
- in the product, `R` may alias `A` or `Q`, not `B`.

The fields are:

- `B`: a pointer to the right operand;
- `lenQ`, `N`: as above;
- `method`: the method of `_nmod_poly_mat_sub_mul_wrap`;
- `L`: the wrapped length, 0 for the low product;
- `wrap`: stored transforms at length `L`, or `NULL`;
- `low`: the precomputation for the low product, if `L == 0`.
:::

::: function
void _nmod_poly_mat_sub_mul_wrap_precomp_init(_nmod_poly_mat_sub_mul_wrap_precomp_t pre, const nmod_poly_mat_t B, slong lenQ, slong N, int method)

Initializes the precomputation for the right operand `B`.
:::

::: function
void _nmod_poly_mat_sub_mul_wrap_precomp(nmod_poly_mat_t R, const nmod_poly_mat_t A, const nmod_poly_mat_t Q, const _nmod_poly_mat_sub_mul_wrap_precomp_t pre)

Computes `R = A - Q B`, with `B` and `N` those of the precomputation, assuming
that every entry of `A - Q B` has length at most `N` as in
`_nmod_poly_mat_sub_mul_wrap`.
:::

::: function
void _nmod_poly_mat_sub_mul_wrap_precomp_clear(_nmod_poly_mat_sub_mul_wrap_precomp_t pre)

Frees the memory used by the precomputation.
:::

## Middle products: evaluation and interpolation {#mulmid-evaluation}

The functions below are the actual workers for middle products by transposed
multiplication, with the conventions of [](#middle-products).

::: function
void _nmod_poly_mat_mulmid_geometric(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, slong len1, const nmod_poly_mat_t pmat2, slong len2, slong nlo, slong nhi)

Transposed multiplication, via evaluation-interpolation at geometric
progression ([](algorithms/multiplication/middle-product#geometric)).

- Requires `len1 <= nlo+1` or `len2 <= nlo+1`.
- Requires the existence of a geometric progression of order (at least) `nhi`.
- Output may alias input; multithreaded (FLINT thread pool).

::: details
This finds such a progression, builds temporary precomputation data, and calls
`_nmod_poly_mat_mulmid_geometric_precomp`.

The memory used for the constant matrices is bounded by the larger of a fixed
floor and twice the size of the operands and the result, the rows of `pmat1`
and the columns of `pmat2` being processed by groups beyond it.
:::
:::

::: function
void _nmod_poly_mat_mulmid_geometric_precomp(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, slong len1, const nmod_poly_mat_t pmat2, slong len2, slong nlo, slong nhi, nmod_geometric_progression_t G)

Same as `_nmod_poly_mat_mulmid_geometric`, with additional `G`, precomputed
data for evaluation and interpolation at a geometric progression of order at
least `nhi`. Requires `len1 <= nlo+1` or `len2 <= nlo+1`.
:::

::: function
void _nmod_poly_mat_mulmid_vandermonde1(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, slong len1, const nmod_poly_mat_t pmat2, slong len2, slong nlo, slong nhi)
void _nmod_poly_mat_mulmid_vandermonde2(nmod_poly_mat_t res, const nmod_poly_mat_t pmat1, slong len1, const nmod_poly_mat_t pmat2, slong len2, slong nlo, slong nhi)

Transposed multiplication, via evaluation-interpolation at small points with
the evaluations and interpolations done by products of constant matrices (the
transposes of `nmod_poly_mat_mul_vandermonde1` and
`nmod_poly_mat_mul_vandermonde2`, see
[](algorithms/multiplication/middle-product#vandermonde)).

No constraint on `len1`, `len2`, `nlo`, `nhi` (entries of `pmat1`, `pmat2` have
length at most `len1`, `len2`). Output may alias input. With `P = ls + nhi -
nlo - 1` points, where `ls = min(len1, len2)` and `nhi` is clamped to `len1 +
len2 - 1`:

- `_nmod_poly_mat_mulmid_vandermonde1` requires that $0, 1, \ldots, P-1$ be
  distinct with invertible differences (prime modulus,
  `NMOD_POLY_CAN_USE_VANDERMONDE1(modn, P)`);
- `_nmod_poly_mat_mulmid_vandermonde2` requires that $1^2, 2^2, \ldots, \lceil
  P / 2 \rceil^2$ be distinct with invertible differences, and 2 be invertible
  (odd prime modulus, `NMOD_POLY_CAN_USE_VANDERMONDE2(modn, P)`).

::: details
The cost is that of the product of the shorter operand, of length `ls`, by a
matrix of length `nhi - nlo`, i.e. `P` points, against `len1 + len2 - 1` for
the naive approach.
:::
:::
