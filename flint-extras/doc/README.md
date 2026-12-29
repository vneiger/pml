# PML documentation (FLINT-based version)

The documentation sources are in `src/`, written in the Markdown dialect
described in `fdoc/README.md`; `fdoc/` is the program that builds them, taken
from FLINT with small changes (see `dev/SYNC_WITH_FLINT.md`).

From `flint-extras/`, after `./configure`:

    make doc          # HTML in build/doc/html (needs Python 3)
    make docpdf       # PDF in build/doc/latex/pml.pdf (also needs pdflatex)
    make checkdoc     # check against the headers; compile and run all examples

The public headers in `src/` only have the prototypes: the pages in `doc/src/`
are the documentation of the functions, and `make checkdoc` lists the public
functions without documentation and the prototypes that differ from the
headers.
