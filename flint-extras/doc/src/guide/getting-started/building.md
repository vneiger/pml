---
title: Building and using PML
summary: How to build, test and install the FLINT-based version of PML, and how to compile a program against it.
order: 2
---

## Installation {#installation}

The FLINT-based version is work in progress, and currently compiles with the
current development version (FLINT 3.7.0-dev).

The build system is similar to (and directly derived from) FLINT's one. In
short, for a standard configuration, the following steps should work, from the
folder `flint-extras`:

```
./bootstrap.sh
./configure
make
```

It is also recommended to run `make check` to verify that all functionalities
work as expected. If not, please submit a bug report.

PML chooses between algorithms with thresholds measured on a few machines; see
[](guide/getting-started/tuning) to measure them on yours.

If FLINT is not installed in a standard location, give its installation
directory to `configure`, with `--with-flint=DIR`; `./configure --help` lists
the other options. PML must be compiled for the same instruction set as FLINT:
`configure` chooses the compiler flags as FLINT's one does.

`make install` installs the library `libpml` and its headers, in the directory
`pml` of the include directory of the installation.

## Compiling a program {#compiling}

The following program computes a left kernel basis of a $3 \times 1$ polynomial
matrix.

```c example name=first_program
#include <flint/flint.h>
#include <flint/nmod_poly_mat.h>
#include <pml/nmod_poly_mat_extra.h>

int main(void)
{
    nmod_poly_mat_t F, K, P;
    slong nullity, shift[3] = {0, 0, 0}, pivind[3];

    /* F = [x^2 + 1, x, 3]^T over Z/7Z */
    nmod_poly_mat_init(F, 3, 1, 7);
    nmod_poly_set_coeff_ui(nmod_poly_mat_entry(F, 0, 0), 2, 1);
    nmod_poly_set_coeff_ui(nmod_poly_mat_entry(F, 0, 0), 0, 1);
    nmod_poly_set_coeff_ui(nmod_poly_mat_entry(F, 1, 0), 1, 1);
    nmod_poly_set_coeff_ui(nmod_poly_mat_entry(F, 2, 0), 0, 3);

    nmod_poly_mat_init(K, 3, 3, 7);
    nullity = nmod_poly_mat_kernel(K, pivind, shift, F, POPOV, ROW_LOWER);

    /* the first `nullity` rows of K form the basis */
    flint_printf("nullity: %wd\n", nullity);
    nmod_poly_mat_window_init(P, K, 0, 0, nullity, 3);
    nmod_poly_mat_print_pretty(P, "x");
    nmod_poly_mat_window_clear(P);

    nmod_poly_mat_clear(K);
    nmod_poly_mat_clear(F);
    return 0;
}
```
```output
nullity: 2
<2 x 3 matrix over Z/nZ[x]>
[[6, x, 5],
[0, 4, x]]
```

With PML and FLINT installed in standard locations, it is compiled with

```
cc -o first_program first_program.c -lpml -lflint
```

The header `nmod_poly_mat_extra.h` includes most of the headers about
polynomial matrices, see [](nmod_poly_mat_extra).
