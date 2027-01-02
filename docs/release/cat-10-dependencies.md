# CAT-10 — Dependency audit and locks

Date: 2026-12-23. Branch: `build/cat-10-dependency-lock`.

## Deliverables

| File | Content |
|------|---------|
| `requirements/lock-py310.txt` | Hashed lock of `.[science,dev]` for Python 3.10, Linux x86_64 (uv 0.11) |
| `requirements/lock-py311.txt` | Same for Python 3.11 |
| `requirements/build-from-source.txt` | `lisa-data-challenge` 1.2.5 pinned by URL + sha256, `acor==1.1.1` with hash, `gw-constants` 0.1.1 pinned by commit and sha256 (CAT-22) |
| `pyproject.toml` | `requires-python = ">=3.10,<3.12"`, Python 3.11 classifier |

Installation from a lock:

```bash
pip install --require-hashes -r requirements/lock-py311.txt
pip install cython "setuptools<70" wheel
pip install --no-deps --no-build-isolation --require-hashes -r requirements/build-from-source.txt
pip install --no-deps .
```

`ldc` is pinned by URL because its PyPI source archives declare version `0.0.0`
(so `==1.2.5` is rejected by pip); `acor` needs numpy at build time.

## Supported Python matrix

Each environment was synchronised from its lock, then `ldc` and `acor` were built
from source, then `pytest -q` was run on the 51 tests (unit, compatibility and the
CAT-06 scientific baselines).

| Python | numpy | scipy | pandas | astropy | Result |
|--------|-------|-------|--------|---------|--------|
| 3.10.12 | 1.26.4 | 1.11.4 | 1.5.2 | 5.2.1 | 51 passed |
| 3.11.15 | 1.26.4 | 1.11.4 | 1.5.2 | 5.2.1 | 51 passed |
| 3.12 | — | — | — | — | not installable: pandas 1.5.2 (pinned by lisacattools) has no 3.12 wheel and its source build fails |

Python 3.12 is therefore excluded by `requires-python`. **Python 3.11 is the
recommended version**: on 3.10 several security fixes cannot be installed (see below).

## Vulnerability report (pip-audit, 2026-12-23)

| Lock | Vulnerabilities | Packages |
|------|-----------------|----------|
| py310 | 51 | pillow 12.3.0 (45), tornado 6.5.10 (4), numcodecs 0.13.1, astropy, bokeh, tables — the fixed releases require Python ≥ 3.11 |
| py311 | 4 | detailed below |

Remaining findings on Python 3.11 and their exposure in CATpyLISA:

| Package | Advisory | Affected feature | Exposure | Fix |
|---------|----------|------------------|----------|-----|
| astropy 5.2.1 | PYSEC-2026-1199 | `to_dot_graph` | Not called | Blocked by lisacattools pin |
| bokeh 2.4.3 | PYSEC-2026-1223 | Bokeh server | Not used: only static HTML is written | Blocked by `bokeh<3` |
| pillow 13.0.0 | GHSA-rr9w-vmjp-9cg9 | `ImageMath` | Not used | None published |
| tables 3.8.0 | GHSA-3r7g-mq96-7hhc | Unpickling objects stored in a malicious HDF5 file | **Real**: `pd.read_hdf` / `HDFStore` in `gb/gbeval.py` (lines 593, 869) and `mbhb/mbhbeval.py` (587, 829, 845) | None published; blocked by lisacattools pin |

**Mitigation (documented, not code):** only open HDF5 files from trusted
sources (LDC releases, your own outputs). Never run the evaluation on `.h5`
submissions of unknown origin.

## Root cause of the old pins

`lisacattools` 1.1.1 (latest release) pins `astropy==5.2.1`, `tables==3.8.0`,
`matplotlib==3.6.3` and `pandas==1.5.2`. CATpyLISA uses it in a single place
(`gb/gbeval.py`, `GWCatalogs.create` for `UCB.h5`).

## Decisions left to the owner

1. Make `lisacattools` an optional extra. This would unlock astropy, tables,
   pandas and matplotlib upgrades and Python 3.12. Needs a new baseline run.
2. Allow `scipy>=1.12`: only `normality.shapiro_stat` moves (relative difference
   8.2e-7, see CAT-09). Accept by regenerating that baseline with a justification,
   or keep the bound.
3. Drop Python 3.10 support (security fixes unavailable there).

None of these changes were made: each alters dependencies or scientific references.

## Evidence

- Test runs: `51 passed, 20 warnings` on 3.10 and on 3.11 (rerun 2026-12-23).
- Python 3.12 sync log: pandas 1.5.2 build fails (`pkg_resources` missing in the
  isolated build environment).
- pip-audit JSON outputs were kept outside the repository (scratch directory).
