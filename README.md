# StarSearch

<img align="right" width="150" height="150" src="docs/_static/logo_starsearch.png" alt="StarSearch logo">

[![PyPI](https://img.shields.io/pypi/v/starsearch)](https://pypi.org/project/starsearch/)
[![GitHub Actions](https://github.com/jdavidrcamacho/StarSearch/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/jdavidrcamacho/StarSearch/actions/workflows/ci.yml)
[![license](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

StarSearch is a small Python interface for finding, summarizing, and retrieving
reduced (Phase 3) spectra and raw observations from the ESO Science Archive.
It builds on Astroquery's maintained ESO client, so archive protocol changes do
not have to be duplicated inside this project.

---
## Installation

StarSearch requires Python 3.11 or newer:

```bash
pip install starsearch
```

For development:

```bash
git clone git@github.com:jdavidrcamacho/StarSearch.git
cd StarSearch
poetry install
make check-all
```

---
## Quick start

Public ESO data can be searched without logging in:

```python
from starsearch import Phase3Archive, RawArchive

phase3 = Phase3Archive()
spectra = phase3.search_star("HD 41248", instrument="HARPS", snr=20)
print(spectra)
print(phase3.summary("HD 41248", instrument="HARPS"))

raw = RawArchive()
observations = raw.search("HD 41248", instrument="HARPS")
print(observations)
```

Pass `user="your-eso-username"` to either archive class only when proprietary
data is needed. Downloads are explicit and can be directed to a chosen folder:

```python
paths = phase3.retrieve(
    "HD 41248", instrument="HARPS", destination="downloads/HD_41248"
)
```

Archive queries require a network connection. ESO may change the available
collections or table contents over time, so applications should also handle an
empty result table.

The full documentation is published on the
[GitHub Pages site](https://jdavidrcamacho.github.io/StarSearch/).
See [`examples/search_spectra.py`](examples/search_spectra.py) for a runnable
online search example. The separate
[`examples/download_phase3_spectra.py`](examples/download_phase3_spectra.py)
example previews the number of matching products before downloading them into
the ignored `downloads/` directory.

---
## Development

The Makefile follows the same conventions as the related astronomy projects:

```bash
make fix-static       # apply safe lint and formatting fixes
make check-static     # format, lint, type, and docstring checks
make run-tests        # offline test suite with coverage
make check-docs       # build documentation with warnings as errors
make check-package    # build and validate distributions
```

GitHub Actions runs these checks on Python 3.11 through 3.14, validates the
package, and deploys the documentation to GitHub Pages from the default branch.

---
## AI disclaimer

This project uses AI-assisted development tools. AI agents have operated
autonomously on multi-step tasks, while a human reviewed their output and
diffs, resolved conflicts, and approved merges. Final decisions and
responsibility remain with the human maintainers.

For a release predating AI-assisted development, use StarSearch 1.4.0 or earlier.
