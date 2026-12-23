---
title: Size of the integers
summary: Degrees, shifts, orders and degree bounds are `slong` values, and PML computes with them without checking for overflow.
order: 2
---

Degrees, shifts, orders and degree bounds are `slong` values, and PML computes
with them in `slong` arithmetic, without checking for overflow. Degrees of
polynomials which are actually stored are bounded by their lengths, hence by
the available memory: they are always far below `WORD_MAX` in practice, and
this is assumed throughout PML. On the other hand, shift entries, as well as
orders and degree bounds given as input, may be arbitrary `slong` values.
Functions document a condition on these values which ensures that no overflow
occurs (often a simple sufficient condition, with some margin). These
conditions are assumed to hold and are not checked: if they do not hold, the
behaviour is undefined (signed integer overflow).
