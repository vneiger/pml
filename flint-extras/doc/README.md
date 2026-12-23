# PML documentation (FLINT-based version)

The documentation sources are in `src/`, written in the Markdown dialect
described in `fdoc/README.md`; `fdoc/` is the program that builds them, taken
from FLINT with small changes (see `dev/SYNC_WITH_FLINT.md`).

From `flint-extras/`, after `./configure`:

    make doc          # HTML in build/doc/html (needs Python 3)
    make docpdf       # PDF in build/doc/latex/pml.pdf (also needs pdflatex)
    make checkdoc     # check against the headers; compile and run all examples

## Following the main branch

This documentation lives in the branch `fdoc`, while the comments of the
headers in `src/` remain the reference in the branch `main`. The headers are
the same in both branches, so that merging `main` into `fdoc` gives no
conflict; what a merge brings must then be carried over to `doc/src/` by hand.

The commit of `main` whose comments are reflected here is recorded in the file
`doc/SYNCED_WITH_MAIN`. After merging a more recent `main`:

    git diff $(cat doc/SYNCED_WITH_MAIN) main -- 'src/*.h' 'src/*.c' ':!src/*/test' ':!src/*/profile'

shows what changed in the headers and sources, and

    make checkdoc

lists the public functions without documentation and the prototypes that
differ from the headers. Once `doc/src/` is up to date, write the new commit to
`doc/SYNCED_WITH_MAIN`.
