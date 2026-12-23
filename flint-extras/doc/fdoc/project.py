"""
The settings of the documented project. This file is specific to PML; the
rest of doc/fdoc is FLINT's documentation builder with the few changes needed
to read these settings (see dev/SYNC_WITH_FLINT.md).
"""

CONFIG = {
    "project": "PML",
    "team": "The PML team",
    "series": "PML: Polynomial Matrix Library, documentation",
    # prefix of the BibTeX keys, and name of the LaTeX and PDF files
    "slug": "pml",
    "github": "https://github.com/vneiger/pml",
    # the branch that the "Edit this page" links point to
    "branch": "fdoc",
    # the directory of the source tree (with src/ and doc/) in the repository
    "subdir": "flint-extras",
    # the headers are included as <pml/...>
    "include": "pml",
    # where the HTML pages are published, with a final slash. While this is
    # empty, the "Cite this page" boxes give the URL of the repository and
    # there is no link to the PDF.
    "baseurl": "",
}

# headers that ./configure generates and that the header checks need
CONFIGURED_HEADERS = ("pml.h", "pml-config.h", "config.h")
