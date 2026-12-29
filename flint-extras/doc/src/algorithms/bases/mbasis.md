---
title: M-Basis
summary: Approximant bases at a uniform order, by iteration on the order: the residual matrix, its recomputation or its update, and the update of the basis by the left nullspace of the residual.
order: 10
---

This page describes how `nmod_mat_poly_mbasis`, its two variants
`nmod_mat_poly_mbasis_rescomp` and `nmod_mat_poly_mbasis_resupdate`, and
`nmod_poly_mat_mbasis` compute a shifted ordered weak Popov approximant basis
$P$ (`appbas`) of an $m \times n$ polynomial matrix $F$ (`matp`, `pmat`), in
the case where the order is given by a single integer $\sigma$ (`order`). See
[](nmod_poly_mat_approximant#conventions) for the definitions. This is inspired
from the algorithm *mbasis* described in [@GJV2003] and [@GL2014].

## Iteration on the order {#iteration}

The functions iterate from $1$ to $\sigma$, computing at each step a basis at
order $1$ and using it to update the output $P$, the so-called *residual
matrix*, and the considered shift. At step $d$, we have
$P F = 0 \bmod x^{d-1}$, and we want to update $P$ so that this becomes zero
modulo $x^d$.

In this context, the residual matrix is a constant matrix with the same
dimensions as $F$ which, at the iteration $d$, is equal to the coefficient of
degree $d-1$ of $P F$ (the coefficients of lower degree being already zero).

::: algorithm Iteration $d$ of M-Basis, for the input shift $s$ {#alg-mbasis}
At the beginning of the iteration, $P$ is an $s$-ordered weak Popov approximant
basis at order $d-1$, and the current shift is $\rdeg_s(P)$.

1. Take the residual, with its rows sorted by shift (stable sort, giving
   priority to the smaller shifts).
2. Compute the rank $r$ and the left nullspace of the residual. If the residual
   is zero ($r = 0$), there is nothing to do at this order.
3. If the residual has full rank ($r = m$), the basis at order $\sigma$ is
   $x^{\sigma - d + 1}$ times the current one: all the entries of the shift
   increase by $\sigma - d + 1$, and the computation stops.
4. Otherwise, the left nullspace gives $r$ pivot rows and a constant matrix
   $X \in \K^{(m-r) \times r}$: the products
   $X \cdot (\text{pivot rows of } P)$ are added to the $m-r$ other rows of
   $P$, then the pivot rows are multiplied by $x$. The shifts of the pivot rows
   increase by $1$.
:::

The length of $P$ increases, at step 4, if one of the pivot rows has the
largest degree in $P$. For generic input with $n \le m$ and uniform shift, the
degree of the output is $\lceil n \sigma / m \rceil$.

**Left nullspace.** The left nullspace of the residual is computed in compact
form by FLINT's `nmod_mat_ple_left_nullspace_compact` (directly from the first
nonzero entry for $n = 1$). The matrix $X$ is the basis of the nullspace
without its identity part. The pivot rows are given by the row rank profile
$\rho_0 < \cdots < \rho_{r-1}$ of the residual (with its rows sorted as above),
and the other rows have indices $\rho_r < \cdots < \rho_{m-1}$: row $k$ of the
basis has a $1$ in position $\rho_{r+k}$, zeros at the other $\rho_{r+j}$, and
$X_{k,j}$ in position $\rho_j$.

## Recomputing or updating the residual {#variants}

There are two variants:

- `nmod_mat_poly_mbasis_rescomp`, where the residual matrix is computed from
  $P$ and $F$ at each iteration;
- `nmod_mat_poly_mbasis_resupdate`, where we store a vector of residual
  matrices, initially the coefficients of $F$, and update all of them at each
  iteration.

The complexity of each of them is given in the documentation of these
functions. Both variants apply the same row operations, with the same pivots,
in the same order, so they give the same output (basis and shift).

### Choice between the two variants {#choice}

The update of the residual series (`resupdate`) costs about
$(m-n) n^2 \sigma^2 / 2$ operations in total, its recomputation (`rescomp`)
about $m n^2 \sigma^2 / 2$; but the products of `rescomp` have a larger inner
dimension ($m \ell$, where $\ell$ is the length of $P$, instead of the rank,
generically $n$), hence fewer reductions per operation. The functions
`nmod_mat_poly_mbasis` and `nmod_poly_mat_mbasis` choose `rescomp` from order
64 on for $n \le m/2$ and $m \ge 3$, `resupdate` otherwise.

Measured in 2026-11 (grid, $m = 2$ to $64$, orders 8, 32, 128, 31 and 60 bits;
Zen 4, Comet Lake, Apple M4), this is 0.9% to 2.6% slower than the better
variant on average on each machine (at most 1.42x). For $m = 2$ the machines
disagree, and `resupdate` is up to 1.15x faster at order 64 to 128 on Zen 4 and
an Emerald Rapids VM.

## Storage of the basis and of the residual {#storage}

The rows of the approximant basis are stored as vectors of coefficients: row
$i$ of a constant matrix $W$ is

$$ [\text{coefficient } 0 \text{ of row } i \text{ of } P \mid
    \text{coefficient } 1 \mid \cdots], $$

with $m$ entries per coefficient. In the `resupdate` variant, row $i$ of a
matrix $R$ is the row $i$ of the residual series, that is, at iteration $d$, of
the coefficients $d-1, d, \ldots, \sigma-1$ of $P F$, with $n$ entries per
coefficient. With this storage:

- in the `rescomp` variant, the residual (coefficient $d-1$ of $P F$) is a
  single matrix product, with inner dimension $m \ell$ ($\ell$ the length of
  $P$): the rows of $P$ times the coefficients $d-1, d-2, \ldots$ of $F$
  stacked vertically;
- the update of the basis (and of the residual series) by the left nullspace of
  the residual is a single product $X \cdot (\text{pivot rows})$, over all the
  coefficients at once (or, for a residual of small rank, scalar times row
  operations), instead of one product per coefficient of $P$, plus a matrix
  addition each time;
- there is no row permutation of $P$ (or of the residual series): the pivot
  rows are gathered into a contiguous matrix, which is also what their
  multiplication by $x$ copies back.

The function `nmod_poly_mat_mbasis` does the same computation, reading `pmat`
and writing `appbas` directly, without conversions to `nmod_mat_poly_t`.

### Residuals of small rank {#low-rank}

At each iteration, in M-Basis as well as in M-IntBasis
([](nmod_mat_poly#mintbasis)), the other rows receive a combination of the
pivot rows of the residual: up to some rank, by scalar times row operations,
and otherwise by one matrix product, whose inner dimension is this rank.

First crossovers from measurements in 2026-11 (balanced uniform random input,
$m = 2$ to $64$, orders 8, 32, 128; Zen 4, Comet Lake, Apple M4, Emerald Rapids
VM): for moduli up to $2^{52}$, the row operations win up to rank 3 (Zen 4, M4)
to 6 (Comet Lake, VM); above $2^{52}$, where `nmod_mat_mul` is slower (FLINT
only vectorizes it for few rows), up to rank 4 (M4) to 8 (Zen 4, VM). Hence the
limits:

| modulus | aarch64 (measured on the M4 only) | elsewhere |
|---|---|---|
| at most 52 bits | 3 | 4 |
| more than 52 bits | 4 | 8 |
