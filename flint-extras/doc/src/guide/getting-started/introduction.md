---
title: Introduction
summary: What PML contains, who maintains it, its license, and how to cite it.
order: 1
---

PML (Polynomial Matrix Library) provides additions to the NTL and FLINT
libraries, with a focus on univariate polynomial matrices, structured matrices,
and their applications. It has two independent parts: the folder
`ntl-extras`, based on [NTL](https://libntl.org/), and the folder
`flint-extras`, based on [FLINT](https://flintlib.org/). This documentation is
about the latter.

::: warning
The FLINT-based part of PML is work in progress. Currently, it requires the
current development version of FLINT.
:::

## Authors {#authors}

Current maintainers:

- Vincent Neiger
- Eric Schost
- Gilles Villard

Contributors:

- Seung Gyu Hyun
- Kevin Tran

## Licensing {#license}

PML v0.5 is distributed under the GNU General Public License version 2.0
(GPL-2.0-or-later). This applies to all files in the directory of the main
README as well as in all subdirectories. The exception is
`flint-extras/doc/fdoc`, which has its own licenses: see the file
`flint-extras/doc/fdoc/LICENSE`. See the file `COPYING` for a copy of the
license.

PML v0.5 is heavily based on NTL and FLINT. See the file
`ntl-extras/COPYING_NTL` for NTL's copyright notice. FLINT is distributed under
LGPL 3.0 (GNU Lesser General Public License), see
`flint-extras/COPYING.LESSER_FLINT` and `flint-extras/COPYING_FLINT` for the
license.

## Citing PML {#cite}

```
@inproceedings{HyunNeigerSchost2019,
  author = {Hyun, S. G. and Neiger, V. and Schost, {\'E}.},
  title = {Implementations of Efficient Univariate Polynomial Matrix Algorithms and Application to Bivariate Resultants},
  year = {2019},
  isbn = {9781450360845},
  publisher = {ACM},
  doi = {10.1145/3326229.3326272},
  booktitle = {Proceedings ISSAC 2019},
  pages = {235--242},
  numpages = {8},
  keywords = {algorithms, implementation, resultant, polynomial matrices},
  note = {\url{https://github.com/vneiger/pml}},
}

@manual{pml,
    key = {PML},
    author = {The {PML} team},
    title = {{PML}: {P}olynomial {M}atrix {L}ibrary},
    year = {2025},
    note = {Version 0.5, \url{https://github.com/vneiger/pml}}
}
```
