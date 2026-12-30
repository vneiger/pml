---
title: Choice of the multiplication algorithm
summary: The rules by which products and middle products of polynomial matrices choose between FFT, Vandermonde, geometric progressions, Waksman's algorithm, products of coefficient matrices, and slices of a long operand.
kind: topic
order: 10
---

This page gives the rules by which `nmod_poly_mat_multiply` and
`_nmod_poly_mat_mulmid` choose between the available routines, for the product
$AB$ of an $m \times k$ matrix $A$ with entries of length at most $\ell_1$ by a
$k \times n$ matrix $B$ with entries of length at most $\ell_2$, modulo $p$.
The length of the product is $\ell = \ell_1 + \ell_2 - 1$, and its *dimension*
is $\delta = \lfloor (m k n)^{1/3} \rfloor$. The rules for a fixed right
operand and for wrapped products are in
[](algorithms/multiplication/precomputed).

The thresholds were fitted on measurements ([](#measurements)). Those given on
this page are the defaults; `make tune` can change most of them, see
[](guide/getting-started/tuning).

## The routines {#routines}

Seven routines compete for products:

- evaluation-interpolation at the roots of unity of `fft_small`, with the
  pointwise stage either a kernel on the transforms
  (`nmod_poly_mat_mul_sd_fft_direct`) or `nmod_mat_mul` at each point
  (`nmod_poly_mat_mul_sd_fft_matmul`), see [](algorithms/multiplication/fft);
- evaluation-interpolation at small points with the evaluations themselves done
  by `nmod_mat_mul` against a Vandermonde matrix
  (`nmod_poly_mat_mul_vandermonde1`, and `nmod_poly_mat_mul_vandermonde2` which
  uses the points in pairs $\pm x$), see
  [](algorithms/multiplication/evaluation#vandermonde);
- products of polynomials for each entry (FLINT's `nmod_poly_mat_mul`);
- Waksman's algorithm (`nmod_poly_mat_mul_waksman`);
- evaluation-interpolation at a geometric progression
  (`nmod_poly_mat_mul_geometric`), see
  [](algorithms/multiplication/evaluation#geometric).

The last two are not used if FLINT was built with `fft_small`, being slower
than the others.

The routines by evaluation-interpolation have a counterpart for middle
products, for which there is also a routine by products of coefficient matrices
(`_nmod_poly_mat_mulmid_coeffs`); see
[](algorithms/multiplication/middle-product). FLINT's product followed by a
truncation is used as well.

## The modulus and the families of machines {#kinds}

The modulus enters through two properties: whether `fft_small` uses a single
transform, and the size of $p$: `nmod_mat_mul` modulo $p$ itself, which the
Vandermonde routines (and `sd_fft_matmul` for a single transform) spend their
time in, is fastest up to 32 or 40 bits and within the fast kernels up to 52
bits. This gives five *kinds* of moduli:

| Kind | Transforms | Size of the modulus |
|---:|---|---|
| 0 | a single one | at most 32 bits |
| 1 | a single one | more than 32 bits |
| 2 | several | at most 40 bits with IFMA, at most 32 bits without |
| 3 | several | at most 52 bits |
| 4 | several | more than 52 bits |

**Families of machines.** There are three families of defaults for the
thresholds:

- *with IFMA*: `nmod_mat_mul` has FLINT's AVX512-IFMA kernel (PML is assumed to
  be compiled for the same instruction set as FLINT);
- *aarch64*;
- *other machines*: x86 without that kernel, AVX-512 or not.

The cost of `nmod_mat_mul`, what the Vandermonde routines and `sd_fft_matmul`
spend their time in, relative to the `fft_small` transforms differs by up to 2x
with and without the IFMA kernel. With several transforms, the moduli of kind 2
form a class of their own, for which `nmod_mat_mul` is fastest: up to 40 bits
with the IFMA kernel, up to 32 bits otherwise (on the M4, a 40-bit prime is
closer to a 50-bit one).

**Single transform.** For transforms of depth $e$ (length $2^e$) and a bound
$b$ on the number of products accumulated onto one coefficient ($b = k
\min(\ell_1, \ell_2)$), the `fft_small` plans use a single transform rather
than several CRT primes in two cases:

- the direct transform modulo $p$, which these plans force whenever $p$ allows
  it: $p$ of at least 20 bits and at most 50 bits, satisfying the bounds of its
  modular multiplication, with $2^{\max(e, 4)}$ dividing $p - 1$; primality is
  not checked for the choice, it is left to the plan;
- otherwise, a single CRT prime when it is large enough, at least $b \, 2^{2
  \beta}$ with $\beta$ the number of bits of $p$: typically for $p$ below 20
  bits and products that are not too long, where the direct transform has
  nothing to gain (a single transform is used anyway).

## Slices of a long operand {#slices}

For $A$ ($m \times k$, length $\ell_1$) times $B$ ($k \times n$, length
$\ell_2$) with $B$ much longer than $A$ and few columns, the evaluation-based
routines transform the $m k$ entries of $A$ at the length of the product, about
$\ell_1 + \ell_2$, although $A$ is short. Cutting each column of $B$ into $e$
slices of length $d$, put side by side, gives one product of $A$ by a $k \times
(n e)$ matrix of length $d$, at transform length about $\ell_1 + d$; the pieces
are then added back with their overlaps. The slices are views of $B$, not
copies. By rows, symmetrically, for $A$ much longer than $B$ with few rows: an
$(m e) \times k$ matrix of slices times $B$.

This is correct for any operands, but efficient only with the long operand on
the side which is cut. For a long vector, it uses several times the memory of
FLINT's `nmod_poly_mat_mul`, which is called otherwise.

The long operand is the right one (slices of columns) if $\ell_1 \le \ell_2$,
the left one (slices of rows) otherwise. In the rules below:

- $\ell_s$ and $\ell_l$ are the lengths of the short and of the long operand;
- $t$ is the number of columns (resp. rows) of the long operand;
- $h$ is the smaller dimension of the short operand;
- a *large* modulus has more than 52 bits, where `nmod_mat_mul` is slower
  (FLINT only vectorizes it for few rows).

### Products by slices {#slices-product}

The slice length is $d = \max(c \, \ell_s, \lceil t \ell_l / k \rceil)$, the
second term keeping the matrix of slices at most about $k \times k$, with $c =
2$, or $c = 1$ for a large modulus or for a vector ($t = 1$). The number of
slices is $e = \lceil \ell_l / d \rceil$. The product is done by slices if all
of these hold:

- $\ell_1 \ge 2$, $\ell_2 \ge 2$ and $\ell_l \ge 2 \ell_s$;
- $h \ge 8$;
- $k \ge 2 t$;
- $\ell_s \ge 4$, or $k \ge 16 t$;
- $e \ge 2$;
- if $e \le 4$, the transforms of the slices are shallower by at least $\lceil
  \log_2 e \rceil$ than without slices: $e \, 2^{\lceil \log_2(\ell_s + d - 1)
  \rceil} \le 2^{\lceil \log_2(\ell_s + \ell_l - 1) \rceil}$;
- for a vector: $h \ge 16$, $e \ge 4$, and $\ell_s \ge 4$, or $\ell_s \ge 16$
  for a large modulus (4 on aarch64).

### Middle products by slices {#slices-mulmid}

The slice length is $d = 2 \ell_s$. The middle product is done by slices if all
of these hold, with $\mathit{nhi}$ reduced to $\ell_1 + \ell_2 - 1$:

- the window holds at least 2 slices and 128 coefficients: $\mathit{nhi} -
  \mathit{nlo} \ge \max(2 d, 128)$;
- $h \ge 8$;
- $k \ge 2 t$;
- $\ell_s \ge 8$ (4 for a large modulus) by columns, $\ell_s \ge 4$ (2 for a
  large modulus) by rows. The bound is lower by rows because the products of
  coefficient matrices, which win for the shortest operands, only exist for a
  short left operand.

There are two forms of middle products by slices, described in
[](algorithms/multiplication/middle-product#slices): form (b) is used for the
low windows ($\mathit{nlo} < \ell_s - 1$), and form (a) otherwise.

These rules were fitted on four machines (2026-12), one thread; threads are not
taken into account, and the gain of the slices drops with them.

## Products {#products}

`nmod_poly_mat_multiply` applies the first of these rules which holds:

1. products by slices, under the conditions of [](#slices-product); this is
   tested before sending vectors to FLINT, since long vectors are a main case
   for slices; the product by the matrix of slices then follows the rules below
   (a sliced operand is never sliced again);
2. if $m = 1$ or $n = 1$ (vector-matrix or matrix-vector products), $k = 1$
   (independent products), or $\ell_1 = 1$ or $\ell_2 = 1$ (constant operand):
   FLINT's `nmod_poly_mat_mul`;
3. if FLINT was built with `fft_small`, FLINT's `nmod_poly_mat_mul` again for
   small dimensions, under the conditions of [](#products-small), and otherwise
   the rule in [](#products-fft);
4. without `fft_small`, the rule in [](#products-nofft).

The thresholds of the last two steps were tuned on square shapes only.

### FLINT's product for small dimensions {#products-small}

If FLINT was built with `fft_small`, its product `nmod_poly_mat_mul` is used
rather than the routines of [](#products-fft) when all of these hold, with
$\ell_s$ the length of the shorter operand:

- $m, k, n \ge 2$ and $\delta \le 6$;
- $4 \ell \ge 2 \delta^2$: for shorter results, the Vandermonde routines and
  the products of coefficient matrices are faster, since they do $m k n$
  operations per point, and evaluating and interpolating costs less;
- $\ell_s$ is less than the bound given in the following table, or than twice
  this bound if one of $m$, $k$, $n$ is 2: beyond, FLINT's product goes to
  transforms as well.

| Kind | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| With IFMA | 64 | 32 | 64 | 32 | 32 |
| Without IFMA | 64 | 8 | 64 | 32 | 16 |

These bounds are the lengths from which FLINT's product goes to transforms,
except without IFMA for a single transform and $p$ of more than 32 bits, or for
$p$ of more than 52 bits: there the transforms are faster earlier (measured
with AVX2 only; on aarch64, not measured). Below them, FLINT's product computes
each entry by products of polynomials. Measured on Sapphire Rapids (Dec 2026),
for square matrices: up to 18 times faster than the routines otherwise chosen.

### Products with `fft_small` {#products-fft}

**Dimension at most 4.** For $\ell \le 30$, `vandermonde1` up to the length
$\ell$ given in the column "V1" of the tables below, under the conditions given
below, and otherwise FLINT's `nmod_poly_mat_mul` (Waksman's algorithm is slower
than it there). For $\ell \ge 31$, `sd_fft_direct`.

**Dimension above 4.** `vandermonde1` up to some length $\ell$; `vandermonde2`
for the tiers of lengths $\ell$ up to 31, 63, 127, 255, 511, 1023 from some
dimensions; otherwise `sd_fft_matmul` from some dimension, except for long
products below some larger dimension; otherwise `sd_fft_direct`. The
Vandermonde routines require $p$ prime and the conditions
`NMOD_POLY_CAN_USE_VANDERMONDE1` and `NMOD_POLY_CAN_USE_VANDERMONDE2` for the
length $\ell$; when these do not hold, the `fft_small` routines are used.

In the tables, the column "V1" gives the largest length $\ell$ for
`vandermonde1`; the columns "V2" give, for each tier of lengths $\ell$, the
smallest dimension $\delta$ for `vandermonde2` (a dash means never), which is
used as soon as this holds for one of the tiers that cover $\ell$; and the last
column gives the smallest dimension $\delta$ for `sd_fft_matmul`. The tier up
to 31 lets `vandermonde2` take only short lengths, as it does at 60 bits on Zen
4 and Ice Lake, from length 11 to 19. There is also a tier up to 2047, never
used by default. With IFMA:

| Kind | V1 | V2, up to 31 | up to 63 | up to 127 | up to 255 | up to 511 | up to 1023 | Matmul |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0 | 39 | - | 512 | - | - | - | - | 16 |
| 1 | 23 | - | - | - | - | - | - | 24 |
| 2 | 31 | 6 | 6 | 8 | 12 | 24 | 65 | 17 for $\ell \le 2047$, 128 above |
| 3 | 22 | 6 | 6 | 6 | 8 | 12 | 24 | 32 for $\ell \le 3071$, 64 above |
| 4 | 8 | 6 | - | - | - | - | - | 24 for $\ell \le 2047$, 48 above |

On aarch64:

| Kind | V1 | V2, up to 31 | up to 63 | up to 127 | up to 255 | up to 511 | up to 1023 | Matmul |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0 | 23 | - | 512 | - | - | - | - | 12 |
| 1 | 7 | - | - | - | - | - | - | 48 |
| 2 | 22 | 6 | 6 | 8 | 12 | 24 | 65 | 48 for $\ell \le 1279$, 128 above |
| 3 | 6 | 6 | 12 | 24 | 32 | 65 | 65 | 32 for $\ell \le 639$, 64 above |
| 4 | 7 | 6 | 8 | 24 | 128 | 256 | - | 48 for $\ell \le 767$, 128 above |

On other machines:

| Kind | V1 | V2, up to 31 | up to 63 | up to 127 | up to 255 | up to 511 | up to 1023 | Matmul |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0 | 23 | - | 512 | - | - | - | - | 17 |
| 1 | 13 | 32 | - | - | - | - | - | 48 |
| 2 | 22 | 6 | 8 | 9 | 17 | 33 | 65 | 49 for $\ell \le 1023$, 128 above |
| 3 | 15 | 6 | 6 | 8 | 24 | 65 | - | 64 |
| 4 | 15 | 8 | 32 | - | - | - | - | 49 |

### Composite moduli {#composite}

The Vandermonde routines invert differences of their points, which the
cardinality tests of the `CAN_USE` macros do not ensure for a composite
modulus. The `fft_small` routines work modulo their own primes and are correct
for any modulus, so they take those cases. The evaluation points of the
geometric progression need inverses of their differences as well, and Waksman's
algorithm, which divides by 2, needs an odd modulus.

### Products without `fft_small` {#products-nofft}

| Dimension | Rule |
|---|---|
| $\delta > 12$ | `nmod_poly_mat_mul_geometric` if $p$ is prime, `NMOD_POLY_CAN_USE_GEOMETRIC` holds for $\ell$, and $\ell > 300$; otherwise `nmod_poly_mat_mul_vandermonde2` if $p$ is prime and `NMOD_POLY_CAN_USE_VANDERMONDE2` holds for $\ell$; otherwise `nmod_poly_mat_mul` |
| $\delta = 11, 12$ | `nmod_poly_mat_mul_vandermonde2` if $p$ is prime, `NMOD_POLY_CAN_USE_VANDERMONDE2` holds for $\ell$, and $\ell < 200$; otherwise `nmod_poly_mat_mul_waksman` if $p$ is odd; otherwise `nmod_poly_mat_mul` |
| $\delta = 9, 10$ | the same with $\ell < 120$ |
| $\delta \le 8$ | `nmod_poly_mat_mul_waksman` if $p$ is odd; otherwise `nmod_poly_mat_mul` |

## Middle products {#middle-products}

`nmod_poly_mat_mulmid` first reduces the operands
([](algorithms/multiplication/middle-product#reductions)); below, $\ell_1$,
$\ell_2$ and the window $[\mathit{nlo}, \mathit{nhi})$ are those after this
reduction, so that $\mathit{nhi} \le \ell_1 + \ell_2 - 1$. Then
`_nmod_poly_mat_mulmid` applies the first of these rules which holds; those
marked with (F) are only considered if FLINT was built with `fft_small`:

1. middle products by slices, under the conditions of [](#slices-mulmid); here
   again, a sliced operand is never sliced again;
2. (F) FLINT's product for a very short left operand, see
   [](#short-left-flint);
3. (F) FLINT's product for small dimensions, see [](#small-flint);
4. products of coefficient matrices for a short left operand and few columns,
   see [](#few-columns);
5. (F) if $m = 1$ or $k = 1$, the rule for thin shapes, see [](#thin);
6. (F) products of coefficient matrices for a very short left operand, see
   [](#short-left);
7. (F) the Vandermonde and `fft_small` routines, see [](#mulmid-fft);
8. without `fft_small`: `_nmod_poly_mat_mulmid_geometric` if $p$ is prime,
   `NMOD_POLY_CAN_USE_GEOMETRIC` holds for $\mathit{nhi}$, one of $m \ge 8, n
   \ge 2$ or $m \ge 2, n \ge 8$ holds, and one of $\ell_1 \le \mathit{nlo} + 1$
   or $\ell_2 \le \mathit{nlo} + 1$ holds; otherwise
   `_nmod_poly_mat_mulmid_naive` (rough thresholds, not finely tuned).

### FLINT's product for a very short left operand {#short-left-flint}

For $m, k, n \ge 2$ and a very short left operand ($\ell_1 \le \ell_2$ and $4
\ell_1 \le \mathit{nhi}$): FLINT's `nmod_poly_mat_mul` followed by a truncation
(not PML's `nmod_poly_mat_multiply`, slower for these shapes). This comes
before the products of coefficient matrices, which it beats on some machines
even for a constant left operand.

This is only for $\ell_1 \le 16$ and $\mathit{nhi} \ge 256$ (FLINT's product
was 1.6 to 3.7x slower for windows of 64 and 128 in the computation of series
solutions), and never for $s > 60$, where $s = \min(m, k, n)$: from about
there, `nmod_poly_mat_mul` goes to `nmod_poly_mat_mul_interpolate`, whose cost
is about $\mathit{nhi}$ products of matrices whatever $\ell_1$. The conditions
on $s$, $\ell_1$ and $\mathit{nhi}$ depend on the family of machines and on the
kind of the modulus (only the bound 60 on $s$ can be changed by `make tune`):

| Kind | With IFMA | aarch64 | Other machines |
|---:|---|---|---|
| 0, 1 | $s \le 4$, $\ell_1 \le 8$, and $\ell_1 \ge 2$ or $\mathit{nhi} \ge 512$ | $m \ge 2k$, $s \le 8$, $\ell_1 \le 2$ | never |
| 2 | $s \le 8$ and $\ell_1 \ge 8$; or $s \le 4$, and $\ell_1 \ge 3$ or $\mathit{nhi} \ge 512$ | $\ell_1 \ge 8$ and $s \le 8$; or $\ell_1 \ge 16$ and $s \le 16$ | $s \le 8$ and $\ell_1 \ge 8$; or $s \le 4$ and $\ell_1 \ge 4$ |
| 3 | $s \le 4$, and $\ell_1 \ge 2$ or $\mathit{nhi} \ge 512$; or $s \le 8$, and $\ell_1 \ge 8$ or ($\ell_1 \ge 4$ and $\mathit{nhi} \ge 512$); or $\ell_1 \ge 8$ and $\mathit{nhi} \ge 512$ | $m \ge 2k$, $s \le 8$, $\ell_1 \le 8$ | never |
| 4 | $\ell_1 \le 16$ if $s < 16$, $\ell_1 \le 8$ if $16 \le s < 32$, $\ell_1 \le 6$ if $s \ge 32$ | $\ell_1 \le 8$ if $s \le 8$, $\ell_1 \le 4$ if $8 < s \le 16$; except if $k \le 8$, $m \ge 2k$ and $\ell_1 \le 4$ | never |

### FLINT's product for small dimensions {#small-flint}

The rule is that of [](#products-small), with $\mathit{nhi}$ instead of the
length $\ell$ of the product, and with the condition
$3 \, \mathit{nhi} \ge 2 \delta^2$ instead of $4 \ell \ge 2 \delta^2$: FLINT's
`nmod_poly_mat_mul` followed by a truncation, for $m, k, n \ge 2$,
$\delta \le 6$, and $\min(\ell_1, \ell_2)$ less than the bound of the table
there (twice this bound if one of $m$, $k$, $n$ is 2).

### Coefficient matrices: few columns {#few-columns}

A short left operand and few columns: products of coefficient matrices
(`_nmod_poly_mat_mulmid_coeffs`), whose cost is about $\ell_1$ constant matrix
products $k \times k \times (n (\mathit{nhi} - \mathit{nlo}))$ for $A$ of size
$k \times k$ and $B$ with $n$ columns. They are used, with $r = \min(m, k) \ge
2$, when

- $(\ell_1 n)^2 \le 64 r$, for a modulus of at most 52 bits;
- $(\ell_1 n)^2 \le 16 r$ and $\ell_1 n \le 32$, for larger moduli, where
  `nmod_mat_mul` is slower (FLINT only vectorizes it for few rows) and the
  products of constant matrices lose sooner against the FFT routines.

This was measured on Zen 4, Ice Lake, Cascade Lake and Apple M4 ($r = 2$ to
256, $n = 1$ to 16, $\ell_1 = 2$ to 64, windows of $\ell_1$ to $64 \ell_1$
coefficients): time of the rule over the best routine 1.01 to 1.06 on average
at 30 and 50 bits, and 1.01 to 1.02 at 60 bits (with the constant 64 there:
1.07 to 1.11); the switch at 52 bits is where FLINT's SIMD kernels for
`nmod_mat_mul` stop, except for few rows.

### Thin shapes {#thin}

Thin shapes are a row vector times a matrix ($m = 1$) or an inner dimension
$k = 1$: the thresholds of [](#mulmid-fft) were fitted on square shapes, and
the Vandermonde routines have little to amortize their evaluations on, except
for very few points. A matrix times a column vector ($n = 1$) keeps the rule
for square shapes: there, the Vandermonde routines are faster than naive modulo
a 30-bit prime.

Let $\ell_s \le \ell_l$ be the lengths of the shorter and of the longer
operand, and $P = \ell_s + \mathit{nhi} - \mathit{nlo} - 1$ the number of
points of the Vandermonde routines. The first of these rules which holds is
applied:

1. `vandermonde1` for short products of not too small matrices (dimension
   $\delta \ge 6$, e.g. $1 \times 16$ times $16 \times 16$), where the plain
   product is dominated by the overhead of its many short polynomial products:
   with IFMA, for $P \le 7$, or $P \le 31$ for the kind 3; without IFMA, for $P
   \le 7$ for the kinds 0 and 2, and $P \le 3$ otherwise. This requires $p$
   prime and `NMOD_POLY_CAN_USE_VANDERMONDE1` for $P$ points.
2. Without IFMA, `sd_fft_direct` for a single transform (kinds 0 and 1), one
   row ($m = 1$), and unbalanced operands, the shorter of length at least 16:
   $\ell_s \ge 16$ and $4 \ell_s \le \ell_l$. It is faster than naive there
   without IFMA (measured on Meteor Lake and the M4, 2026-12).
3. The product followed by a truncation (`_nmod_poly_mat_mulmid_naive`) when
   the shorter operand is short: its cost is about $\ell_1 \ell_2$ per entry,
   against about the transform length of the longer one for `sd_fft_direct`.
   This is when $\ell_s \le 16$ (only $\ell_s \le 8$ with IFMA for the kinds 3
   and 4); and, for one row ($m = 1$), when $\ell_s \le 32$, or for a low
   window ($\mathit{nlo} = 0$) when $\ell_s \le 64$, or $\ell_s \le 128$ and
   $2 \ell_s \le \ell_l$ (`sd_fft_direct` transforms the $k n$ entries of $B$
   for only $n$ outputs).
4. `sd_fft_direct` otherwise.

Measured on Zen 4 and Ice Lake (with IFMA) and Apple M4, for 30-, 50- and
60-bit primes, $1 \times k$ times $k \times k$ for $k = 2$ to 128, operands of
length 4 to 64, low and balanced windows, against the rule for square shapes:

- with IFMA, `vandermonde1` is the fastest up to about 7 points, and for the
  50-bit prime (several transforms, kind 3) up to about 31 points; beyond, it
  is up to 2-3x slower than naive or `sd_fft_direct`; without IFMA (M4), it
  only helps for very few points (3 for $p$ above 32 bits);
- naive is the fastest for balanced operands up to length 16, except with IFMA
  for $p$ above 40 bits, where `sd_fft_direct` is faster from length 16 (by
  1.2-1.7x for $k \ge 16$); for unbalanced operands (e.g. lengths 4 and 32 or
  64, as in the low product of Dixon's lifting), naive was 2-4x faster than all
  the others on a Xeon with IFMA;
- for inner dimension 1 and a direct transform, $p$ above 32 bits (kind 1),
  naive is 1.1-10x faster than `sd_fft_direct` when the shorter operand has
  length 9 to 16 (Sapphire Rapids, 2026-12);
- gains against the rule for square shapes: up to 5-20x for $k \le 4$,
  typically 1.5-2.7x elsewhere.

### Coefficient matrices: very short left operand {#short-left}

For $m, k \ge 2$ and a very short left operand ($\ell_1 \le \ell_2$ and $4
\ell_1 \le \mathit{nhi}$, which excludes the shapes the tables below were
fitted on): products of coefficient matrices when

$$ \ell_1 \le a + b / s, $$

with $s$ the smallest of the three dimensions and $(a, b)$ depending on the
family of machines and on the kind of the modulus (the defaults are the same
for the two families without IFMA):

| Kind | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| $a$, with IFMA | 3 | 3 | 8 | 7 | 3 |
| $b$, with IFMA | 4 | 16 | 12 | 32 | 16 |
| $a$, without IFMA | 3 | 3 | 8 | 8 | 4 |
| $b$, without IFMA | 4 | 4 | 12 | 16 | 12 |

Their cost is about $\ell_1$ products of constant matrices with $s$ rows or
columns, against transforms of length about $\mathit{nhi}$ of operands with $s$
rows or columns for the routines below, whose cost per useful product is the
larger the smaller $s$ is.

For larger dimensions and short windows, the routines below are faster unless
$\ell_1$ is very small: for several transforms and $p$ of at most 52 bits
(kinds 2 and 3), when $\delta \ge 40$ and $\mathit{nhi} \le 128$, the products
of coefficient matrices are used only for $\ell_1 \le 4$.

### Vandermonde and `fft_small` routines {#mulmid-fft}

**Vandermonde.** The Vandermonde routines are used up to $\mathit{nhi} = 16$ at
dimension at most 4, and above up to

$$ \mathit{nhi} \le \min(\max(u, \lfloor v \delta / 2 \rfloor), w), $$

`vandermonde1` up to some value of $\mathit{nhi}$, `vandermonde2` above. They
need a prime modulus, and the conditions `NMOD_POLY_CAN_USE_VANDERMONDE1` and
`NMOD_POLY_CAN_USE_VANDERMONDE2` for the number of points $P = \min(\ell_1,
\ell_2) + \mathit{nhi} - \mathit{nlo} - 1$; naive takes their place otherwise
up to $\mathit{nhi} = 16$.

**FFT.** Everything else goes to the windowed `fft_small` routines,
`sd_fft_matmul` from some dimension, except for long windows below some larger
dimension, where its grouping under the memory bound costs more than it saves,
and `sd_fft_direct` otherwise. They transform at length about $\mathit{nhi}$ (a
power of two fitting the window, or the transposed product when it is shorter,
see [](algorithms/multiplication/middle-product#fft)).

In the tables, the column "V1" gives the largest $\mathit{nhi}$ for
`vandermonde1`, and the last column gives the smallest dimension $\delta$ for
`sd_fft_matmul`. With IFMA:

| Kind | $u$ | $v$ | $w$ | V1 | Matmul |
|---:|---:|---:|---:|---:|---|
| 0 | 0 | 8 | 48 | 12 | 16 |
| 1 | 14 | 4 | 28 | 9 | 24 |
| 2 | 111 | 32 | 384 | 20 | 24 |
| 3 | 223 | 64 | 640 | 9 | 32 for $\mathit{nhi} \le 3072$, 64 above |
| 4 | 24 | 4 | 24 | 9 | 24 for $\mathit{nhi} \le 768$, 32 above |

On aarch64:

| Kind | $u$ | $v$ | $w$ | V1 | Matmul |
|---:|---:|---:|---:|---:|---|
| 0 | 24 | 8 | 40 | 14 | 12 |
| 1 | 8 | 1 | 10 | 7 | 48 |
| 2 | 111 | 32 | 767 | 15 | 48 for $\mathit{nhi} \le 1280$, 128 above |
| 3 | 40 | 16 | 224 | 7 | 33 for $\mathit{nhi} \le 1024$, 64 above |
| 4 | 48 | 8 | 192 | 7 | 48 for $\mathit{nhi} \le 1024$, 64 above |

On other machines:

| Kind | $u$ | $v$ | $w$ | V1 | Matmul |
|---:|---:|---:|---:|---:|---|
| 0 | 0 | 4 | 24 | 20 | 17 |
| 1 | 10 | 2 | 24 | 7 | 48 |
| 2 | 0 | 16 | 448 | 16 | 49 for $\mathit{nhi} \le 1024$, 128 above |
| 3 | 0 | 16 | 384 | 7 | 96 |
| 4 | 24 | 4 | 48 | 7 | 48 for $\mathit{nhi} \le 512$, 128 above |

## Measurements {#measurements}

**Tables.** The defaults in the tables of [](#products-fft) and [](#mulmid-fft)
were fitted on `make tune` runs (Dec 2026): with IFMA on a Sapphire Rapids
virtual machine, Zen 4 and Ice Lake, aarch64 on an Apple M4 Max, other machines
on Meteor Lake (AVX2). They are within 1.03 of the best routine on the grid of
each of these machines (square shapes, dimensions 6 to 64, lengths up to 2047),
where the rows measured by hand before (on Zen 4, Ice Lake and M4) were up to
1.09 off, and 1.27 on x86 without IFMA.

**Products.** Earlier measurements were focused on "small" matrices (but
products already taking up to about 60s), with dimension at most 512, on square
shapes only.

**Middle products.** Earlier measurements were done on Zen 4, on an Ice Lake
server (Xeon Gold 6354, with AVX512-IFMA) and on an Apple M4 Max, with one
thread, for seven moduli (21- and 50-bit FFT primes, 30-, 40-, 50-, 52- and
60-bit primes) and the shapes $\ell_1 = \mathit{nlo} + 1$, $\ell_2 =
\mathit{nhi}$ of the approximant basis algorithms, with $\mathit{nlo}$ and
$\mathit{nhi}$ being 8 and 16, 6 and 12, 4 and 12, or 12 and 16 eighths of a
base length (the third one is the residual of a generic `pmbasis` after the
shift of `nmod_poly_mat_mulmid`).

- Without the IFMA kernel of `nmod_mat_mul`, the Vandermonde routines and
  `sd_fft_matmul` are slower relative to `sd_fft_direct` (on the M4,
  `sd_fft_direct` wins up to dimension 32-48 except for small single-transform
  moduli, and `vandermonde2` covers much longer windows with several
  transforms), and the table of one family loses 7-9% on average on the other.
- On short windows, the transposed Vandermonde routines are faster than naive
  and geometric everywhere except at dimension 2, where all are within a few
  microseconds (measured on Zen 4). The geometric progression is the fastest at
  4 points out of about 4400 on the M4, by at most 8%, and not elsewhere.

The rules for a very short left operand ([](#short-left-flint),
[](#short-left)) were measured on five machines (2026-12); the bound on
$\mathit{nhi}$ in the first one, the exception for larger dimensions in the
second one, and the rule for one row in [](#thin) on one machine only (Sapphire
Rapids, 2026-12). They are to be retuned per machine.
