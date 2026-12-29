---
title: Contributing to PML
summary: Code style, and how the documentation is written and checked.
order: 1
---

PML is developed on GitHub at https://github.com/vneiger/pml.

## Code style {#style}

- No hard tabulation.
- Soft tabulations, 4 spaces.
- Scope delimiters `{` `}` on their own line.
- Scope delimiters are not required here when they are not required by C/C++
  (e.g. for one-line `if` or `for`).

## Tests and profiles {#tests}

As in FLINT, the tests of a module are in `src/module/test` (files `t-*.c`),
and its profiling programs in `src/module/profile` (files `p-*.c`).
`make check` runs all tests, `make check MOD=module` those of one module, and
`make profile` compiles the profiling programs.
`make check-tune` runs the tests with the thresholds of `make tune` at extreme
and random values, see `src/tune/README.md`.

## Documentation {#documentation}

The documentation is written in the Markdown dialect of the `fdoc` tool, taken
from FLINT and described in `doc/fdoc/README.md`. Each header has an overview
page `doc/src/module/index.md`, which lists its functions with their prototypes
in `::: function` blocks and a description. Algorithms are described in
`doc/src/algorithms`. The public headers in `src` only have the prototypes,
with a few words on types and macros: a function which is added or changed must
be described in its page. The comments of the C files and of the internal
headers (such as `impl.h`) are about the implementation. After building PML,
run

```
make checkdoc          # check all of the documentation and run its examples
make doc               # build the HTML pages in build/doc/html
```

or, in `doc`, for one module,

```
python3 -m fdoc check --only module
python3 -m fdoc examples --only module
```

to compare the documented prototypes with the header (and list undocumented
functions) and to compile and run the examples in the documentation.

## Parts shared with FLINT {#flint}

The build system and the documentation tool are adapted from FLINT's. The file
`dev/SYNC_WITH_FLINT.md` says which parts are verbatim copies, and how to check
and update them.
