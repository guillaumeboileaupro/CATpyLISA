# CAT-18 — Qualify the distribution

Date: 2026-12-24. Branch: `test/cat-18-distribution`.

Acceptance: install and run outside the source tree.

## Result

| Check | Python 3.11, wheel | Python 3.10, sdist built locally |
|-------|--------------------|-----------------------------------|
| Fresh venv: hashed lock, then `ldc`/`acor` from source, then CATpyLISA with `--no-deps` | OK | OK |
| `catpylisa` resolves to `site-packages`, not `src/` | OK | OK |
| From an empty directory: `config init`, `synthetic`, `workflow` | OK, and only the requested files are created | |
| Every module of the package imports (`pkgutil.walk_packages`) | 34/34 | |
| Full test suite from the unpacked sdist, `CATPYLISA_TEST_INSTALLED=1 pytest -o pythonpath=` | **71 passed, 4 skipped** | **71 passed, 4 skipped** |

The 4 skips need a git checkout: the guard on tracked files and the notebook
checks. They run in the repository and in CI's `test` job. The suite includes
the six scientific baselines, here computed by the **installed** code, and
`tests/test_installed_package.py`, which proves the import location and checks
the version and metadata.

## Changes

- `MANIFEST.in`: the sdist now carries the full test suite (it lacked `tests/scientific/`, so its suite was incomplete), the locks, `tools/clean_notebooks.py` and the logo. The wheel is unchanged: it contains no tests or requirements.
- Test harness (`tests/scientific/cases.py`):
  - `CATPYLISA_TEST_INSTALLED=1` stops it from putting `src/` on the path;
  - the temporary configuration is now passed through `CATPYLISA_CONFIG` instead of being written as `config.yaml` at the repository root. Nothing is written in the tree any more.
- `tests/test_installed_package.py` (3 tests, run only in installed mode):
  - the import location;
  - the version equals `pyproject.toml`;
  - `License-Expression`, `Requires-Python` and the `catpylisa` entry point.
- Two test bugs found on the first sdist run and fixed:
  - the branding test assumed `docs/` exists;
  - the metadata test compared `Requires-Python` as a string, but setuptools reorders it to `<3.12,>=3.10`.
- CI: the `build` job uploads `dist/`. A new `installed` job installs that wheel with the locked stack, runs the CLI and the synthetic workflow from an empty directory, and runs the suite from the unpacked sdist in installed mode.

## Distribution contents

- Wheel: `catpylisa` (34 modules) and the two compatibility packages `GalacticBinaries` and `MassiveBinariesBlackHoles` (CAT-08). Note for the owner: these two install as top-level names in `site-packages`. Removing them later is a breaking change for old scripts.
- sdist: sources, tests with baselines, `requirements/`, `tools/clean_notebooks.py`, `assets/logo.svg`, LICENSE, README.
- Both carry LICENSE. gitleaks on both unpacked distributions: no leaks. No personal path or credential URL.

## Evidence

Repository: `.venv-baseline` 71 passed, 4 skipped (3 installed-mode tests plus
the sympy-dependent import test); `.venv-py311` 72 passed, 3 skipped (the
installed-mode tests). `ruff`:
passed. `actionlint`: passed.
