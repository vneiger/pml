---
title: mapml.h
header: mapml.h
extra-headers: mapml_conversion mapml_matpoly_export mapml_matpoly_dummy_export
description: Interface to Maple: conversions between Maple objects and polynomials or polynomial matrices, and functions called from Maple.
category: Interfaces
order: 20
---

General include for the Maple interface: it includes `mapml_conversion.h` and
`mapml_matpoly_export.h`.

These headers, in `src/mapml`, are installed only when PML is configured with
Maple (options `--with-maplec=DIR` and `--with-maplelib=DIR` of `configure`,
for the include and library directories of Maple). They rely on Maple's header
`maplec.h`, where the types `ALGEB` and `MKernelVector` are defined.

## Conversions {#conversions}

These functions are declared in `mapml_conversion.h`. The parameter `kv` is the
kernel vector given by Maple.

::: function
ALGEB nmod_poly_to_algeb(MKernelVector kv, const nmod_poly_t p)

Converts an `nmod_poly_t` to a Maple list of coefficients. No modulus is
transmitted.
:::

::: function
ALGEB nmod_mat_poly_to_algeb(MKernelVector kv, const nmod_mat_poly_t Ain)

Converts an `nmod_mat_poly` to a Maple matrix of lists. No modulus is
transmitted.

::: details
For the moment: simply goes via a polynomial matrix `nmod_poly_mat_t`.
:::
:::

::: function
ALGEB nmod_poly_mat_to_algeb(MKernelVector kv, const nmod_poly_mat_t A)

Converts an `nmod_poly_mat` to a Maple matrix of lists. No modulus is
transmitted.
:::

::: function
void get_nmod_poly(nmod_poly_t p, const ulong modulus, MKernelVector kv, ALGEB vect)

Converts a Maple coefficient vector to an `nmod_poly_t`. Initialization of `p`
included.

- `vect`: a Maple vector.
:::

::: function
void get_nmod_mat_poly(nmod_mat_poly_t Aout, const ulong modulus, MKernelVector kv, ALGEB vect_A)

Converts a Maple matrix of coefficient vectors to an `nmod_mat_poly_t`.
Initialization of `Aout` included.

- `vect_A`: a Maple matrix of vectors.
:::

::: function
void get_nmod_poly_mat(nmod_poly_mat_t A, const ulong modulus, MKernelVector kv, ALGEB vect_A)

Converts a Maple matrix of coefficient vectors to an `nmod_poly_mat_t`.
Initialization of `A` included.

- `vect_A`: a Maple matrix of vectors.
:::

::: function
void get_fmpq_poly(fmpq_poly_t p, MKernelVector kv, ALGEB vect)

Converts a Maple vector of strings, which represent the rational coefficients,
to an `fmpq_poly_t`. Initialization of `p` included.
:::

::: function
void get_fmpq_poly_array(fmpq_poly_t * vp, MKernelVector kv, ALGEB maple)

Converts a Maple vector of vectors of strings to an array of `fmpq_poly_t`,
each of them as with `get_fmpq_poly`. The array `vp` is allocated outside, with
as many entries as the vector `maple`.
:::

## Functions called from Maple {#export}

These functions are declared in `mapml_matpoly_export.h`. Their arguments are
in `args[1]`, `args[2]`, etc. A polynomial matrix in input is a Maple matrix of
coefficient vectors ("vector entries"), and in output it is a Maple matrix of
lists of coefficients ("list entries").

::: function
ALGEB pm_coeffs(MKernelVector kv, ALGEB * args)

Recurrence of order $m$ ($m + 1$ coefficients): from polynomials
$p_0, \ldots, p_m$ over the rationals and initial conditions
$u_0, \ldots, u_{m-1}$, computes the terms $u_0, \ldots, u_N$ such that
$\sum_{i=0}^{m} p_i(k) u_{k+i} = 0$ for $0 \le k \le N - m$.

- `args[1]`: order $m$ of the recurrence;
- `args[2]`: polynomial coefficients of the recurrence $p_0, \ldots, p_m$,
  vector of vectors of strings (as for `get_fmpq_poly_array`);
- `args[3]`: index $N$ of the last term requested;
- `args[4]`, ..., `args[m+3]`: initial conditions, as strings.

Returns the list of the $N + 1$ terms, as strings.
:::

::: function
ALGEB pm_determinant(MKernelVector kv, ALGEB * args)

Determinant of a polynomial matrix, modulo `args[2]`.

- `args[1]`: matrix polynomial, vector entries;
- `args[2]`: modulus.

Returns the determinant as a list of coefficients.
:::

::: function
ALGEB pm_diff_mbasis(MKernelVector kv, ALGEB * args)

Approximant row basis for a vector ($m \times 1$ matrix) of derivatives.

- `args[1]`: shift;
- `args[2]`: polynomial (vector of coefficients);
- `args[3]`: order of approximation;
- `args[4]`: modulus;
- `args[5]`: method, `"MBasis"` or `"PMBasis"`.

Returns `[M,dct]`, where:

- `M`: a polynomial matrix, list entries, $m \times m$;
- `dct`: list of out defects.

Eventually, be careful with the sign between either the defect (e.g. in gfun)
or `shifts = -dct` in PML.
:::

::: function
ALGEB pm_matrix_mbasis(MKernelVector kv, ALGEB * args)
ALGEB pm_matrix_pmbasis(MKernelVector kv, ALGEB * args)

Approximant row basis of a polynomial matrix modulo `args[4]`, via
`nmod_poly_mat_mbasis` and `nmod_poly_mat_pmbasis`, respectively.

- `args[1]`: shift;
- `args[2]`: matrix polynomial, vector entries;
- `args[3]`: order;
- `args[4]`: modulus.

Returns `[M,dct]`, where:

- `M`: a polynomial matrix, list entries;
- `dct`: the out defects.

Be careful with the sign: either defect (e.g. in gfun) or `shifts = -dct` in
PML.
:::

::: function
ALGEB pm_weakpopov(MKernelVector kv, ALGEB * args)

Weak Popov form of a polynomial matrix, modulo `args[3]`: this computes a
shifted ordered weak Popov form with orientation `ROW_LOWER`, via
`nmod_poly_mat_ordered_weak_popov_iter`.

- `args[1]`: matrix polynomial, vector entries;
- `args[2]`: shift, list of length the number of columns of the matrix;
- `args[3]`: modulus.

Returns `[P]`, a list with a single element, where `P` is the form (polynomial
matrix, list entries).
:::

::: function
ALGEB pm_kernel(MKernelVector kv, ALGEB * args)
ALGEB pm_row_kernel(MKernelVector kv, ALGEB * args)

Kernel basis of a polynomial matrix, modulo `args[3]`, in shifted ordered weak
Popov form, via `nmod_poly_mat_kernel`: right kernel for `pm_kernel`
(orientation `COL_UPPER`), left kernel for `pm_row_kernel` (orientation
`ROW_UPPER`).

- `args[1]`: matrix polynomial, vector entries;
- `args[2]`: shift, list of length the number of columns of the matrix for
  `pm_kernel`, and its number of rows for `pm_row_kernel`;
- `args[3]`: modulus.

Returns `[nz,K]`, where `nz` is the nullity and `K` is the kernel basis
(polynomial matrix, list entries), with `nz` columns for `pm_kernel` and `nz`
rows for `pm_row_kernel`.
:::

::: function
ALGEB pm_nullspace(MKernelVector kv, ALGEB * args)

Right nullspace of a polynomial matrix, modulo `args[2]`, via FLINT's procedure
`nmod_poly_mat_nullspace`.

- `args[1]`: matrix polynomial, vector entries;
- `args[2]`: modulus.

Returns `[nz,N]`, where `nz` is the nullity and `N` is the nullspace basis
(polynomial matrix, list entries), with `nz` columns.
:::

## Round trips {#round-trips}

These functions, for checks, are declared in `mapml_matpoly_dummy_export.h`,
which is not included by `mapml.h`.

::: function
ALGEB polynomial_rt(MKernelVector kv, ALGEB * args)

Maple polynomial round trip (for checks). Converts a Maple vector to a Maple
list polynomial.

- `args[1]`: polynomial, vector of coefficients;
- `args[2]`: modulus.
:::

::: function
ALGEB matpoly_rt(MKernelVector kv, ALGEB * args)

Maple matrix polynomial round trip (for checks). Converts a Maple vector
polynomial matrix to a Maple list polynomial matrix. Internal:
`nmod_mat_poly_t`.

- `args[1]`: polynomial matrix: matrix of vectors;
- `args[2]`: modulus.
:::

::: function
ALGEB polymat_rt(MKernelVector kv, ALGEB * args)

Same as `matpoly_rt`. Internal: `nmod_poly_mat_t`.
:::
