---
title: Polynomial matrices
summary: Conventions shared by the modules on univariate polynomial matrices, about the base field, shifts, orientations and forms.
order: 1
---

The modules `nmod_poly_mat_*` are about matrices over the univariate
polynomials with coefficients in a finite field $\Z/p\Z$ for "small" $p$
(word-size, so that FLINT's `nmod` representation is used). They work on
FLINT's type `nmod_poly_mat_t`.

- **Modulus.** Unless stated otherwise, the modulus is assumed to be prime.
- **Initialization.** All parameters are supposed to be initialized; outputs
  are not resized, and must have the dimensions stated in the documentation of
  the function.
- **Shifts.** A shift is a tuple of signed integers, given as an array of
  `slong`. Shifted degrees are defined in [](nmod_poly_mat_forms#degrees). The
  length of the array is not checked. Most functions which only read the shift
  accept `NULL`, meaning the uniform shift $(0,\ldots,0)$; the functions which
  compute bases usually overwrite it with the shifted degree of the basis.
- **Orientation.** The enumeration `orientation_t` says whether one works with
  the row space or with the column space, and which entry is the pivot of a row
  or column. Without the choice of an orientation, functions are row-wise, with
  the pivot of a row being its rightmost entry of largest shifted degree
  (`ROW_LOWER`).
- **Forms.** Bases are requested in one of the forms listed by the enumeration
  `poly_mat_form_t`: reduced, weak Popov, ordered weak Popov, Popov (all of
  them possibly shifted), echelon, Hermite. They are defined in
  [](nmod_poly_mat_forms#matrix-forms).
- **Size of the integers.** See [](guide/conventions/integer-sizes).
