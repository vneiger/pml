---
title: Middle products
summary: Middle products of polynomial matrices, by products of coefficient matrices, by slices of a long operand, and by transposition of the evaluation-interpolation algorithms.
order: 40
---

This page describes the computation of the coefficients $\mathit{nlo}, \ldots,
\mathit{nhi}-1$ of the entries of a product $A B$, for an $m \times k$ matrix
$A$ with entries of length at most $\ell_1$ and a $k \times n$ matrix $B$ with
entries of length at most $\ell_2$. The choice between these methods is in
[](algorithms/multiplication/choice#middle-products).

## Reduction of the operands {#reductions}

Assume $\mathit{nlo} < \mathit{nhi} \le \ell_1 + \ell_2 - 1$. Only the
coefficients $[k_1, h_1)$ of $A$ and $[k_2, h_2)$ of $B$ contribute to the
coefficients $[\mathit{nlo}, \mathit{nhi})$ of $A B$, where

$$ \begin{aligned}
h_1 &= \min(\ell_1, \mathit{nhi}), & 0 \le k_1 &\le \max(0, \mathit{nlo} - h_2 + 1), \\
h_2 &= \min(\ell_2, \mathit{nhi}), & 0 \le k_2 &\le \max(0, \mathit{nlo} - h_1 + 1);
\end{aligned} $$

then $k_1 < h_1$, $k_2 < h_2$, and these coefficients give the window
$[\mathit{nlo} - k_1 - k_2, \mathit{nhi} - k_1 - k_2)$ of the product of the
reduced operands.

`nmod_poly_mat_mulmid` proceeds as follows:

- an operand longer than $\mathit{nhi}$ is truncated at $\mathit{nhi}$;
- then, as in the shapes for which the routines were tuned, at most one operand
  drops its useless low coefficients: if $h_1 \le h_2$ and $h_1 \le
  \mathit{nlo}$, the coefficients of $B$ below $k_2 = \mathit{nlo} - h_1 + 1$
  do not contribute to $[\mathit{nlo}, \mathit{nhi})$; otherwise, if $h_2 \le
  \mathit{nlo}$, those of $A$ below $k_1 = \mathit{nlo} - h_2 + 1$ do not
  contribute.

Dropping the useless coefficients of both operands would be valid as well, but
it shortens the window without changing the number of points of the
evaluation-based routines, and the choice of the algorithm, which uses
$\mathit{nhi}$, then makes worse choices: e.g. 2x slower on Zen 4 for $64
\times 64$ matrices of length 32 and the window $[48, 63)$, modulo a 30-bit
prime.

## Products of coefficient matrices {#coeffs}

`_nmod_poly_mat_mulmid_coeffs` computes

$$ \sum_{l < \ell_1} A_l \, B_{[\mathit{nlo} - l, \mathit{nhi} - l)}, $$

where $A_l$ is the coefficient of degree $l$ of $A$ and $B_{[a, b)}$ the matrix
of coefficients $a, \ldots, b-1$ of each entry of $B$: for each $l$, one
product of the $m \times k$ coefficient $A_l$ by a $k \times (n (\mathit{nhi} -
\mathit{nlo}))$ constant matrix (the window of coefficients of each column of
$B$, side by side). This is good when e.g. $A$ has low degree compared to $B$
and $B$ has few columns.

## Slices of a long operand {#slices}

When $A$ is short, $B$ is long and has few columns, the middle product can be
computed by slices of length $d \ge 1$ of $B$ (see
[](algorithms/multiplication/choice#slices)). Below, $\mathit{nhi}$ is reduced
to $\ell_1 + \ell_2 - 1$ and $L = \mathit{nhi} - \mathit{nlo}$. For a long $A$
with few rows, the roles of the operands are exchanged. There are two forms:

- **(a)** The window is cut into $e = \lceil L / d \rceil$ pieces of length
  $d$. Piece $j$ is a middle product of $A$ by the slice of $B$ of length $d +
  \ell_1 - 1$ starting at $\mathit{nlo} + j d - (\ell_1 - 1)$, at the window
  $[\ell_1 - 1, \ell_1 - 1 + d)$. All pieces come from one middle product of
  $A$ by these overlapping slices side by side. The slices are views of $B$,
  except if $\mathit{nlo} < \ell_1 - 1$: the first slices then start at
  negative indices, and all slices are taken from a shifted copy of $B \bmod
  x^{\mathit{nhi}}$.
- **(b)** Drop the coefficients of $B$ below $\mathit{nlo} - (\ell_1 - 1)$ and
  from $\mathit{nhi}$ (a view), multiply by slices, and keep the window.

Both transform at length about $d + \ell_1$. (a) has fewer slices; (b) avoids
the copy of (a) for low windows.

## Middle products with `fft_small` {#fft}

`_nmod_poly_mat_mulmid_sd_fft_direct` and `_nmod_poly_mat_mulmid_sd_fft_matmul`
follow the products of [](algorithms/multiplication/fft). Only the coefficients
$\mathit{nlo}, \ldots, \mathit{nhi}-1$ of each entry of $A B$ are wanted.

### Window of a cyclic convolution {#window}

The wanted coefficients are the window $[\mathit{nlo}, \mathit{nhi})$ of a
convolution of length $\ell_1 + \ell_2 - 1$. The plan is built for that window,
so that when a power of two $N$ with

$$ \max(\ell_1, \ell_2, \mathit{nhi}) \le N \quad \text{and} \quad
\ell_1 + \ell_2 - 1 - N \le \mathit{nlo} $$

exists, the transforms have length $N$ and the coefficients the cyclic
convolution folds back land below $\mathit{nlo}$, where nothing is read (for
the balanced middle product of the approximant basis algorithms, $\ell_1 =
\mathit{nlo} + 1$ and $\ell_2 = \mathit{nhi}$, such an $N$ always exists: the
next power of two above $\mathit{nhi}$). Otherwise the full product is
transformed, as for a multiplication. Either way only the window is
reconstructed.

### Transposed product {#fft-transposed}

When it has a strictly shorter transform, the transposed product is used
instead. The window $[\mathit{nlo}, \mathit{nhi})$ of the product of $s$, of
length $s_n$, and $l$ is the transposed product

$$ z_j = \sum_{i < s_n} \operatorname{rev}(s)_i \; g_{i+j}, \qquad
0 \le j < \mathit{nhi} - \mathit{nlo}, $$

where $\operatorname{rev}(s) = x^{s_n - 1} s(1/x)$, and where $g = x^{s_n - 1 -
\mathit{nlo}} \, l$, the negative powers dropped, is read on its first $g_n =
\mathit{nhi} - \mathit{nlo} + s_n - 1$ coefficients. Indeed
$\operatorname{rev}(s)_i = s_{s_n - 1 - i}$ and $g_{i+j} = l_{\mathit{nlo} +
j - (s_n - 1 - i)}$, so that $z_j$ is the coefficient $\mathit{nlo} + j$ of $s
l$. The transposed product costs a product of lengths $s_n$ and $\mathit{nhi} -
\mathit{nlo}$: its transforms have length about $g_n$, against about $\ell_1 +
\ell_2 - 1$ (or a power of two $N$ fitting the window) for the window of the
full product.

For matrices, with $s$ the side of the shorter entries ($s_n = \min(\ell_1,
\ell_2)$), only the two ends of the pipeline change:

- the entries of the $s$ side are reversed to length $s_n$ and transformed
  forward, as in a product;
- the entries of the other side are shifted into $g$ and sent through the
  transpose of the inverse transform;
- the pointwise matrix products, and the normalization factor folded into the
  transforms of $B$, are unchanged: by linearity the transposed products
  accumulate over the inner dimension exactly as the products do;
- each entry of the result is sent through the transpose of the forward
  transform, and its coefficients are read from $[0, \mathit{nhi} -
  \mathit{nlo})$.

The number of primes is unchanged too: each coefficient of the result is still
a sum of at most $k s_n$ products of two residues.

The transforms of the transposed product have length about $\mathit{nhi} -
\mathit{nlo} + \min(\ell_1, \ell_2)$, rounded up to a multiple of the block
size (256) rather than to the cyclic length $N$ above, and whatever the window.
For the balanced middle product $\ell_1 = \mathit{nlo} + 1$, $\ell_2 =
\mathit{nhi}$, this is about $\mathit{nhi}$ against $N$, which is up to twice
as much when $\mathit{nhi}$ is a little above a power of two; for windows that
no $N$ fits, it is about $\mathit{nhi} - \mathit{nlo} + \min(\ell_1, \ell_2)$
against $\ell_1 + \ell_2 - 1$.

At equal length the window is kept, since it spares the reversals and the
shifts. The transposed product is never shorter for a full product (then $g_n
\ge \ell_1 + \ell_2 - 1$).

## Transposed Vandermonde products {#vandermonde}

`_nmod_poly_mat_mulmid_vandermonde1` and `_nmod_poly_mat_mulmid_vandermonde2`
are the transposes of the products of
[](algorithms/multiplication/evaluation#vandermonde) (transposition principle).
With $S$ the operand of smaller length $\ell_s$, $L$ the other one and $N =
\mathit{nhi} - \mathit{nlo}$, the coefficients $\mathit{nlo}, \ldots,
\mathit{nhi}-1$ of $S L$ are

$$ \mathit{mid}_t = \sum_j \operatorname{rev}(S)_j \, z_{t+j}, \qquad
z_i = L_{i + \mathit{nlo} - \ell_s + 1}, $$

i.e. the transpose of the multiplication $y \mapsto \operatorname{rev}(S) \, y$
on vectors $y$ of length $N$, applied to a window $z$ of length $\ell_s + N -
1$ of $L$. The product algorithm for that multiplication is

$$ y \mapsto V^{-1} \cdot \diag(V_{\ell_s} \operatorname{rev}(S)) \cdot V_N \, y
\qquad (P = \ell_s + N - 1 \text{ points}), $$

where $V$ is the $P \times P$ Vandermonde matrix on the points and $V_c$ is
formed by its first $c$ columns, and its transpose is

$$ z \mapsto V_N^T \cdot \diag(V_{\ell_s} \operatorname{rev}(S)) \cdot V^{-T} z, $$

with the same products of constant matrices, transposed, and the same pointwise
products.

Compared with the full product followed by a truncation, the number of points
goes from $\ell_1 + \ell_2 - 1$ down to $\ell_s + \mathit{nhi} - \mathit{nlo} -
1$: for the balanced middle product of the approximant basis algorithms
($\ell_1 = \mathit{nlo} + 1$, $\ell_2 = \mathit{nhi} = 2 \, \mathit{nlo}$),
from $3 \, \mathit{nlo}$ down to $2 \, \mathit{nlo}$. No constraint on
$\ell_1$, $\ell_2$, $\mathit{nlo}$, $\mathit{nhi}$ is needed for correctness:
coefficients of $L$ outside its length are taken as zero.

For `_nmod_poly_mat_mulmid_vandermonde2`, with the points in pairs $\pm x_i$,
the operations on even and odd parts are transposed as well. The transpose of
$(C(x), C(-x)) \mapsto ((C(x) + C(-x)) / 2, (C(x) - C(-x)) / (2x))$ is

$$ (Z_e, Z_o) \mapsto \left( \frac{Z_e}{2} + \frac{Z_o}{2x}, \; \frac{Z_e}{2} - \frac{Z_o}{2x} \right), $$

and the transpose of the evaluation of $y$ at $\pm x_i$ from its even and odd
parts is

$$ (D_+, D_-) \mapsto (D_+ + D_-, \; x (D_+ - D_-)). $$

## Transposed products at a geometric progression {#geometric}

`_nmod_poly_mat_mulmid_geometric` also uses the transposition principle, at a
geometric progression $1, q, q^2, \ldots$ of $\mathit{nhi}$ points. One of the
two operands, call it $X$, the other $Y$, has entries of length at most
$\mathit{nlo} + 1$.

::: algorithm Middle product at a geometric progression {#alg-geometric}
1. Every entry of $X$ is reversed as a polynomial of length $\mathit{nlo} + 1$
   and evaluated at the $\mathit{nhi}$ points.
2. Every entry of $Y$, padded to $\mathit{nhi}$ coefficients, is read as a
   vector of values and interpolated (the transpose of interpolation).
3. The constant matrices are multiplied pointwise, in the order of $A$ and $B$.
4. The $\mathit{nhi}$ values of every entry of the product are read as the
   coefficients of a polynomial and evaluated at the first $\mathit{nhi} -
   \mathit{nlo}$ points: those are the wanted coefficients, in order.
:::

An entry of the result is evaluated at only as many points as it has nonzero
coefficients, none at all when no product contributes to the wanted range. The
organisation (tasks run over the thread pool, bounded memory) is that of the
product ([](algorithms/multiplication/evaluation#geometric)).
