# Releasing Golfy

## Prepare the PR

Branch from `main`. Bump `__version__` in `golfy/__init__.py`, including for a
documentation-only PR. Setuptools reads `golfy.__version__` dynamically. Compare
with the latest `main` and PyPI before merging so two PRs do not reuse a version.

In a fresh checkout with Python 3.11 or newer, match the CI setup and check both
distributions before merge.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e . pytest pytest-cov ruff 'ty>=1.1,<2' build twine
./lint.sh
./test.sh
python -m build
python -m twine check dist/*
```

## Publish after merge

Wait for green CI and merge the PR. From a clean checkout of the merged `main`,
activate the release environment, refresh the editable install and check the
version against the PR. Run `./deploy.sh` without arguments. It runs lint and
tests, updates build and Twine in the active environment, recreates `dist/`,
builds the source distribution and wheel and uploads them to PyPI.

Confirm the release with `python -m pip index versions golfy` and check that the
[PyPI release](https://pypi.org/project/golfy/#files) lists both files. If an upload
is interrupted, check which files reached PyPI before attempting another upload.
