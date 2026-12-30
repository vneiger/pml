# Parts of the build system and of the documentation tool shared with FLINT

PML's build system (`configure.ac`, `acinclude.m4`, `Makefile.in`, `config/`)
is adapted from FLINT's. Some parts are kept as **verbatim copies** of FLINT's,
so that PML detects the host and chooses its compiler flags (in particular
`-march`) exactly as FLINT does: PML must be compiled for the same instruction
set as FLINT (see the section "instruction set consistency with FLINT" of
`configure.ac`).

Last synced with FLINT commit `c85a9c80b`.

## Verbatim copies

| PML file | part | FLINT counterpart |
|---|---|---|
| `config/config.guess`, `config.sub`, `configfsf.guess`, `configfsf.sub` | whole files | same paths |
| `acinclude.m4` | the host patterns `define(..._PATTERN, ...)` | same |
| `configure.ac` | body of the section "architecture specifics" (apart from the issue URL) | same section |
| `configure.ac` | body of the section "CFLAGS" | same section |

In the section "architecture specifics", the variables `asm_path` and
`param_path` are unused by PML; they are kept so that the copy stays verbatim.

(`config/install-sh` and `config/ltmain.sh` are not tracked, neither in PML nor
in FLINT: `bootstrap.sh` generates them.)

## Documentation tool

`doc/fdoc` is FLINT's documentation builder. Last synced with FLINT commit
`9f820876b`.

The text fonts of the pages (`vendor/fonts/`, and a few lines in `html.py` and
`README.md`) are from FLINT's pull request 3055 (commit ace805e29), which is
not in this commit: until it is merged, the script below reports a drift for
`doc/fdoc/vendor/`.

| PML files (in `doc/fdoc/`) | |
|---|---|
| `markup.py`, `outputs.py`, `parallel.py`, `progress.py`, `__init__.py`, `static/`, `stubs/`, `vendor/` | verbatim copies |
| `__main__.py`, `model.py`, `csyntax.py`, `html.py`, `latex.py`, `README.md` | adapted: they read the project's settings in `project.py`, and the include and link flags in the configured `Makefile` |
| `project.py` | specific to PML |

FLINT's `redirects.py` (URLs of its former documentation) is not used.

## Checking and updating

From `flint-extras/`, with a FLINT checkout in `FLINT_DIR`:

    dev/check_flint_sync.sh FLINT_DIR       # one line per part: ok / DRIFT
    dev/check_flint_sync.sh -v FLINT_DIR    # also show the diffs

Run it before a release, and after changes to FLINT's configure. To update:

- copy the drifted files of `config/` from FLINT;
- replace the drifted pattern definitions of `acinclude.m4`, or the body of
  the drifted section of `configure.ac`, by FLINT's (in "architecture
  specifics", keep PML's issue URL);
- check whether the change needs something on PML's side, for example a new
  `have_avx2` / `have_avx512` setting or a new configure option;
- update the FLINT commit above, and run `./bootstrap.sh && ./configure`.

For the adapted files of `doc/fdoc`, the script says whether FLINT's versions
have changed since the commit written above. To follow them, apply FLINT's
changes to PML's copies, and update that commit:

    git -C FLINT_DIR diff OLD_COMMIT HEAD -- doc/fdoc ':!doc/fdoc/redirects.py' | git apply --directory=flint-extras --3way

(from the root of the repository), then run `make checkdoc`.

## Parts adapted from FLINT, not tracked

The rest of `configure.ac` and `acinclude.m4` (options, checks of GMP, MPFR,
FLINT, shared library names, substitutions) and `Makefile.in` are adapted to
PML and differ from FLINT's on purpose. FLINT options without effect on PML
(GC, NTL, BLAS, assembly, reentrant, thread-safe, GMP internals) were removed.
