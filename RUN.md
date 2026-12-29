# Reproducing the pre-Lean release

Read [the manuscript](release/Transverse_Isotropy.pdf) and [Part VII calculations](research/One_Similarity.pdf) without installing anything. For a local run, use a fresh copy of the repository. All commands below start at its root in a POSIX shell.

## Start with the distributed files

Use CPython 3.12, GNU Make, and UTF-8. Leave Python assertions enabled. The integrity check needs only the Python standard library. The other targets use the five packages pinned in [requirements.txt](requirements.txt). A virtual environment keeps them separate from other projects.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
make manifest
python -m pip install -r requirements.txt
make review
make replay
```

Use `make PYTHON=python review` to select a different Python executable. The equivalent commands for the main checks without Make are `python -B scripts/manifest.py`, `python -B scripts/review.py`, `python -B scripts/index.py`, and `python -B verification/verify.py`.

- **manifest** checks each entry in SHA256SUMS. Check the fresh copy before making changes.
- **review** checks the manifest, PDF navigation, local links, and the item and page citations in the manuscript.
- **replay** runs the 24 algebraic groups and the six paired-view checks. The [register](verification/README.md) explains their scope.
- **numeric** adds the grid refinement, crossing, rim, cylinder, and path comparisons. The grid study uses four worker processes. Expect small floating-point differences across platforms.
- **viewers** runs four local JavaScript tests with Node.js 20 or newer. No npm packages are needed.

## Build the papers

Install TeX Live with pdfLaTeX, Latin Modern, AMS packages, TikZ, and the packages imported by [the preamble](paper/preamble.tex). A full MacTeX installation also supplies these. No separate bibliography processor, internet connection, or shell escape is needed to typeset the sources.

```sh
make paper
make supplement
```

The first target copies the sources into `build/paper/`, runs three passes, and checks the title, navigation, author’s text, and the physical positions of the 74 figures and 11 tables. The output is `build/paper/Transverse_Isotropy.pdf`. The end of Appendix L on printed page 206 intentionally leaves space so the concluding remarks start on their own page. The checking scripts use the pagination of the supplied edition. TeX versions can cause different line breaks, page breaks, or PDF metadata. The typesetting logs remain in the build directory.

For a TeX-only rebuild run pdfLaTeX three times on [Transverse_Isotropy.tex](paper/Transverse_Isotropy.tex) from the paper directory. All plates are supplied. The second Make target compiles C1–C4 and assembles the numbered facsimiles, index, and bookmarks into `build/One_Similarity.pdf`. See [the citation guide](research/README.md) for what is included.

## Regenerate illustrations or prepare a new version

`make figures` draws the stand-alone figure PDFs into `build/artwork/figures/` and exports the gallery samples under `build/artwork/checks/gallery-data/`. The TikZ inputs are typeset by the paper build. `make preview` refreshes the four tracked PNG images from the supplied PDF plates. Review changed illustrations before replacing any distributed files.

For maintainers, after editing and reviewing the new PDF, copy it from the build directory into release. Copy a new supplement into research if it changed. Run `make index` to regenerate both publication indexes using the new PDF and LaTeX labels. Check page-specific README links and release metadata. Stage the intended paths before `make refresh`, which rebuilds SHA256SUMS from the working copies of files known to Git. Stage SHA256SUMS, then run `make review`. Do not refresh the manifest to repair a failing integrity check on a freshly downloaded copy.

The [workflow](.github/workflows/review.yml) runs the integrity, document, and replay checks with CPython 3.12. The TeX build, numerical study, figure generation, and offline controls can be run separately. There is no Lean toolchain in this edition.
