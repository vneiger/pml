---
title: nmod_poly_mat_kernel.h
header: nmod_poly_mat_kernel.h
extra-headers: nmod_poly_mat_extra
description: Kernel bases of polynomial matrices, in shifted ordered weak Popov or Popov form.
category: Approximant, interpolant, kernel and relation bases
order: 30
---

Computation and verification of minimal kernel bases of univariate polynomial
matrices.

::: summary algorithms/bases/kernel :::

## Definition and conventions {#conventions}

Consider an $m \times n$ matrix $F$ of univariate polynomials, and a degree
shift $s$ (a list of $m$ integers). A (left) *kernel basis* for $F$ is a matrix
over the univariate polynomials whose rows form a basis for the module

$$ \{ p \in \K[X]^{1 \times m} \mid p F = 0 \}, $$

whose rank is $m - \rank(F)$, called the *nullity* of $F$. Such a basis matrix
has $m - \rank(F)$ rows and $m$ columns, and has full row rank.

A kernel basis for $F$ is said to be *a shift-minimal* (resp. *a shift-ordered
weak Popov*, resp. *the shift-Popov*) kernel basis if it is in shift-reduced
form (resp. in shift-ordered weak Popov form, resp. in shift-Popov form). See
[](nmod_poly_mat_forms#matrix-forms) for definitions of these forms.

Apart from the general interfaces which offer several choices of orientation,
all other functions compute left kernel bases. They return the nullity of
`pmat`, and use the following parameters:

- `ker` (output): the output kernel basis; it cannot alias `pmat`, and must be
  initialized with dimensions $m \times m$ for `pmat` of size $m \times n$ (an
  exception is raised otherwise);
- `pivind` (output): the pivot index of `ker` (list of integers, length must be
  the number of rows of `pmat`);
- `shift` (input and output): in input, the shift; in output, the shifted row
  degree of `ker` (list of integers, length must be the number of rows of
  `pmat`);
- `pmat` (input): the input polynomial matrix (no restriction).

For the functions other than the general interface, `pivind` and `shift` cannot
be `NULL`.

The computed `ker` is in shifted ordered weak Popov form, or in the canonical
shifted Popov form when the name of the function indicates so.

Some functions may overwrite data in `pmat` (check the presence of `const`).

`ker` is not resized or reallocated: only its first rows, as many as the
nullity, contain useful entries (the other rows are also used as working
space). Similarly, for `pivind` and `shift` only as many first entries matter
in output.

## Computing kernel bases {#computing}

::: function
slong nmod_poly_mat_kernel(nmod_poly_mat_t ker, slong * pivind, slong * shift, const nmod_poly_mat_t pmat, poly_mat_form_t form, orientation_t orient)

General interface. All four orientations are supported: `ROW_LOWER` and
`ROW_UPPER` yield a left kernel basis, while `COL_LOWER` and `COL_UPPER` yield
a right kernel basis.

- `ker`: for `pmat` of size $m \times n$, it must be initialized with
  dimensions $m \times m$ for a left kernel, and $n \times n$ for a right
  kernel (the basis is then formed by its first columns, as many as the
  nullity); an exception is raised otherwise.
- `pivind` may be `NULL` if that information is not wanted.
- `shift` may be `NULL` in input, in which case it is left `NULL` in output,
  and the shift used is the row degree of `pmat` (if left kernel) or its column
  degree (if right kernel), with zero rows or columns given degree 0; the basis
  is in the form requested by `form` with respect to that shift.
- `form`: at most `ORD_WEAK_POPOV` gives a shift-ordered weak Popov kernel
  basis, `POPOV` gives the shift-Popov kernel basis; an exception is raised for
  the other forms.
- Returns the nullity (for a right kernel, the number of columns of `pmat`
  minus its rank).
- For a right kernel, `pivind` and `shift` have length $n$, the number of
  columns of `pmat`, and `shift` contains in output the shifted column degree
  of `ker`.

::: details
The shift-Popov kernel basis is obtained via
`nmod_poly_mat_popov_from_weak_popov`: a constant transformation for most
inputs, simple transformations otherwise, which may cost more than the kernel
basis itself for inputs with very unbalanced degrees.

**Size of the integers** (see [](guide/conventions/integer-sizes)): this relies
on `nmod_poly_mat_kernel_zls_approx`, whose condition is assumed, with $m$
being the number of rows of `pmat` for a left kernel, and its number of columns
for a right kernel. When `shift` is `NULL`, the shift used is the row or column
degree of `pmat`, and this condition only involves degrees.
:::
:::

::: function
slong nmod_poly_mat_kernel_via_approx(nmod_poly_mat_t ker, slong * pivind, slong * shift, const nmod_poly_mat_t pmat)

Computes a `shift`-ordered weak Popov left kernel basis `ker` for `pmat`,
through a minimal approximant basis at sufficiently large order.

::: details
The approximation order is `min(m,n) * deg(pmat) + max(shift) - min(shift) +
deg(pmat) + 1`, where `pmat` is $m \times n$: the cost grows with the amplitude
`max(shift) - min(shift)` of the shift. See
[](algorithms/bases/kernel#degree-bounds).

**Size of the integers** (see [](guide/conventions/integer-sizes)): the shift
entries then increase by at most this order in the approximant basis
computation. It is assumed that `|shift[i]| <= WORD_MAX / 8` for all `i` and
that `(min(m,n) + 1) * deg(pmat) + 1 <= WORD_MAX / 8`; this ensures that no
overflow occurs.
:::
:::

::: function
slong nmod_poly_mat_kernel_zls_approx(nmod_poly_mat_t ker, slong * pivind, slong * shift, nmod_poly_mat_t pmat)

Computes a `shift`-ordered weak Popov left kernel basis `ker` for `pmat`, using
the Zhou-Labahn-Storjohann algorithm [@ZLS12]; see
[](algorithms/bases/kernel#zls). The entries of `pmat` may be overwritten; use
`nmod_poly_mat_kernel` to keep it unchanged.

::: details
Very large gaps between the entries of the shift (e.g. to put some rows apart)
do not make the computation slower: the gaps larger than a bound on the pivot
degrees of the kernel basis are reduced to this bound, which does not change
the kernel basis (see [](algorithms/bases/kernel#shift-gaps)).

Unbalanced row degrees (e.g. a few rows of large degree) are partly handled (in
particular with linear system solving instances in mind, one row of very large
degree). Unbalanced column degrees (e.g. a few columns of large degree) are not
handled specifically.

**Size of the integers** (see [](guide/conventions/integer-sizes)): at each
step, the approximation order is computed from the sum of the shift entries,
once their large gaps are reduced (and $m$ times their minimum, up to degrees),
where $m$ is the number of rows of `pmat`; then the shift entries increase by
the degrees of the computed approximant bases, and are used as shifts in the
subsequent recursive calls. It is assumed that `|shift[i]| <= WORD_MAX / (8 m)`
for all `i`, and that $m$ times the degrees of the polynomial matrices computed
along the way (`pmat`, intermediate approximant bases, the output kernel basis)
is at most `WORD_MAX / 8`; this ensures that no overflow occurs.
:::
:::

## Verification {#verification}

::: function
int nmod_poly_mat_is_kernel(const nmod_poly_mat_t ker, const slong * shift, const nmod_poly_mat_t pmat, poly_mat_form_t form, orientation_t orient)

Verifying if a matrix is a minimal kernel basis. This checks whether the matrix
`ker` is a `shift`-minimal kernel basis for `pmat` for the required form `form`
(see `poly_mat_form_t`), with orientation described by `orient`, which
indicates the orientation (left or right kernel) and the definition of pivots.
Returns 1 if this is the case, and 0 otherwise.

`ker` must have exactly as many rows (columns, for a right kernel) as the rank
of the kernel: for the output of the functions above, use a window.

::: details
That `ker` generates the whole kernel is checked via a weak Popov form of its
transpose (of `ker`, for a right kernel), computed by the iterative algorithm.
See [](algorithms/bases/verification#kernels).
:::
:::
