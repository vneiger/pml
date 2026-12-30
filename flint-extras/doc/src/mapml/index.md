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

These functions are declared in `mapml_conversion.h`.

::: function
ALGEB nmod_poly_to_algeb(MKernelVector kv, const nmod_poly_t p)

Converts an `nmod_poly_t` to a maple list of coefficients (no modulus is
transmitted).
:::

::: function
ALGEB nmod_mat_poly_to_algeb(MKernelVector kv, const nmod_mat_poly_t Ain)

Converts an `nmod_mat_poly` to a maple matrix of lists (no modulus is
transmitted).

For the moment: simply goes via a `poly_mat`.
:::

::: function
ALGEB nmod_poly_mat_to_algeb(MKernelVector kv, const nmod_poly_mat_t A)

Converts an `nmod_poly_mat` to a maple matrix of lists (no modulus is
transmitted).
:::

::: function
void get_nmod_poly(nmod_poly_t p, const ulong modulus, MKernelVector kv, ALGEB vect)

Converts a maple coefficient vector to an `nmod_poly_t`.

- `ALGEB vect_A`: a maple vector.

Initialization included.
:::

::: function
void get_nmod_mat_poly(nmod_mat_poly_t Aout, const ulong modulus, MKernelVector kv, ALGEB vect_A)

Converts a maple matrix of coefficient vectors to an `nmod_mat_poly_t`.

- `ALGEB vect_A`: a maple matrix of vectors.

Initialization included.
:::

::: function
void get_nmod_poly_mat(nmod_poly_mat_t A, const ulong modulus, MKernelVector kv, ALGEB vect_A)

Converts a maple matrix of coefficient vectors to an `nmod_poly_mat_t`.

- `ALGEB vect_A`: a maple matrix of vectors.

Initialization included.
:::

::: function
void get_fmpq_poly(fmpq_poly_t p, MKernelVector kv, ALGEB vect)
void get_fmpq_poly_array(fmpq_poly_t * vp, MKernelVector kv, ALGEB maple)
:::

## Functions called from Maple {#export}

These functions are declared in `mapml_matpoly_export.h`.

::: function
ALGEB pm_coeffs(MKernelVector kv, ALGEB * args)
:::

::: function
ALGEB pm_determinant(MKernelVector kv, ALGEB * args)

Modulo matrix polynomial determinant.

- `ALGEB args[1]`: matrix polynomial, vector entries;
- `args[2]`: modulus.

Returns the determinant as a list of coefficients.
:::

::: function
ALGEB pm_diff_mbasis(MKernelVector kv, ALGEB * args)

Approximant row basis for a vector ($m \times 1$ matrix) of derivatives.

- `ALGEB args[1]`: shift;
- `args[2]`: polynomial (vector of coefficients);
- `args[3]`: order of approximation;
- `args[4]`: modulus;
- `args[5]`: method, `"MBasis"` or `"PMBasis"`.

Returns `ALGEB res:=[M,dct]`:

- `M`: a polynomial matrix, list entries, $m \times m$;
- `dct`: list of out defects.

Eventually, be careful with the sign between either the defect (e.g. in gfun)
or `shifts = -dct` in PML.
:::

::: function
ALGEB pm_matrix_mbasis(MKernelVector kv, ALGEB * args)

Modulo matrix polynomial mbasis.

- `ALGEB args[1]`: shift;
- `args[2]`: matrix polynomial, vector entries;
- `args[3]`: order;
- `args[4]`: modulus.

Returns `M,dct`:

- `M`: a polynomial matrix, list entries;
- `dct`: the out defects.

Be careful with the sign either defect (e.g. in gfun) or `shifts = -dct` in
PML.
:::

::: function
ALGEB pm_matrix_pmbasis(MKernelVector kv, ALGEB * args)

Modulo matrix polynomial pmbasis.

- `ALGEB args[1]`: shift;
- `args[2]`: matrix polynomial, vector entries;
- `args[3]`: order;
- `args[4]`: modulus.

Returns `M,dct`:

- `M`: a polynomial matrix, list entries;
- `dct`: the out defects.

Be careful with the sign either defect (e.g. in gfun) or `shifts = -dct` in
PML.
:::

::: function
ALGEB pm_weakpopov(MKernelVector kv, ALGEB * args)

Modulo polynomial matrix weak Popov form.
:::

::: function
ALGEB pm_kernel(MKernelVector kv, ALGEB * args)
ALGEB pm_row_kernel(MKernelVector kv, ALGEB * args)

Modulo polynomial left kernel.

- `ALGEB args[1]`: matrix polynomial, vector entries;
- `args[2]`: shift;
- `args[3]`: modulus.

Returns `M,dct`:

- `M`: a polynomial matrix, list entries;
- `dct`: the out defects.

Be careful with the sign either defect (e.g. in gfun) or `shifts = -dct` in
PML.
:::

::: function
ALGEB pm_nullspace(MKernelVector kv, ALGEB * args)

FLINT procedure.
:::

## Round trips {#round-trips}

These functions are declared in `mapml_matpoly_dummy_export.h`, which is not
included by `mapml.h`.

::: function
ALGEB polynomial_rt(MKernelVector kv, ALGEB * args)

Maple polynomial round trip (for checks). Converts a maple vector to a maple
list polynomial.

- `ALGEB args[1]`: polynomial string;
- `args[2]`: modulus.
:::

::: function
ALGEB matpoly_rt(MKernelVector kv, ALGEB * args)

Maple matrix polynomial round trip (for checks). Converts a maple vector
polynomial matrix to a maple list polynomial matrix. Internal: `mat_poly`.

- `ALGEB args[1]`: polynomial matrix: matrix of vectors;
- `args[2]`: modulus.
:::

::: function
ALGEB polymat_rt(MKernelVector kv, ALGEB * args)

Maple matrix polynomial round trip (for checks). Converts a maple vector
polynomial matrix to a maple list polynomial matrix. Internal: `poly_mat`.

- `ALGEB args[1]`: polynomial matrix: matrix of vectors;
- `args[2]`: modulus.
:::
