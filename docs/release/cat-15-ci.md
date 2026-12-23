# CAT-15 — GitHub CI and security checks

Date: 2026-12-23. Branch: `ci/cat-15-github-ci`.

Acceptance: green tests, lint, dependency and secret scans.

**Status: every job was replayed locally with the workflow's own commands and
passes. The workflow has not yet run on GitHub**: that needs `main` to be
pushed, which awaits the owner's approval.

## Workflow `.github/workflows/ci.yml`

Triggers: push to `main`, pull requests, weekly schedule (Monday 04:17 UTC), manual.

Hardening:

- `permissions: contents: read` for the whole workflow;
- every action pinned to a full commit SHA, with the tag in a comment;
- `persist-credentials: false` on checkout;
- every `pip install` in hash-checking mode;
- a timeout on every job;
- concurrency cancels superseded runs.

| Job | What it checks | Local replay |
|-----|----------------|--------------|
| `lint` | `ruff check .` with the error-level rules from `pyproject.toml`; `tools/clean_notebooks.py --check` | ruff: all checks passed; 20 notebooks, 0 not clean |
| `test` (3.10, 3.11) | Locked install; `ldc` and `acor` built from source with hashed build tools; `pytest -q -rs` | 3.10 with plain pip: **68 passed**. 3.11 (`.venv-py311`, same locks): **68 passed** |
| `build` | `python -m build --no-isolation` with hashed setuptools; wheel installed in a clean venv with only `requirements/runtime.txt`; `catpylisa --help`, `config init`, `workflow` from an empty directory | sdist and wheel built; CLI ran |
| `docs` | Sphinx HTML build from `requirements/docs.txt` | built; 84 pre-existing warnings, so not run with `-W` |
| `dependency-audit` | `pip-audit` on the 3.11 lock: fails on any advisory not in the accepted list. The 3.10 lock is reported only | rc 0 with the accepted list; rc 1 when the `tables` advisory is removed from the list, so the gate works |
| `secrets` | gitleaks 8.30.1, a checksum-verified binary: working tree, the push or PR commit range, and the full history weekly or on demand | tree: no leaks; the 11 unpushed merge commits: no leaks |

### Accepted advisories (3.11 lock)

These are the same four assessed in CAT-10; their IDs have changed since.

| Package | ID (aliases) | Why accepted |
|---------|--------------|--------------|
| astropy 5.2.1 | PYSEC-2026-1199 (CVE-2023-41334, GHSA-h2x6-5jx5-46hf) | `to_dot_graph` is not called anywhere (re-checked) |
| bokeh 2.4.3 | PYSEC-2026-1223 (CVE-2026-21883, GHSA-793v-589g-574v) | No Bokeh server is run. `curdoc().clear()` in `Visualization.py` only resets the in-memory document |
| pillow 13.0.0 | CVE-2026-137940 (GHSA-rr9w-vmjp-9cg9) | `ImageMath` is not used; no fix released |
| tables 3.8.0 | CVE-2026-134019 (GHSA-3r7g-mq96-7hhc) | Real exposure through `pd.read_hdf`/`HDFStore` (5 call sites): only trusted HDF5 files may be opened. No fix released |

All four are blocked by the pins of `lisacattools` 1.1.1 (CAT-10, owner decision 1).

### Why not the official gitleaks action

`gitleaks-action` v2+ is not MIT-licensed and needs a licence key for
organisation-owned repositories, which is likely if the public release moves to
an organisation. The MIT-licensed binary is downloaded from the release and
checked against its published SHA-256 instead.

Gitleaks does not detect the legacy-format GitLab token found in CAT-11. The
CAT-11 guard test (`test_no_personal_paths_or_credentials_in_tracked_files`),
which runs in the `test` job, catches any credential embedded in a URL.

## Lint baseline

The gate is limited to errors (`E9`, `F63`, `F7`, `F82`). The legacy code has 333
pyflakes findings, mostly unused variables and imports. Enforcing style on it
would be a large change with no scientific benefit.

`F821` (undefined name) is excepted in seven legacy files. Each name is a
latent `NameError` on some code path. They are listed for the owner and were
**not fixed**, because fixing them changes legacy behaviour:

| File | Undefined names |
|------|-----------------|
| `src/catpylisa/mbhb/Run_fusion_MBHB.py` (57) | `mbhb_apc`, `mbhb_aei`, `mbhb_usa`, `catalogue_{APC,USA,AEI,INJ}`, and module-level calls to the methods `make_plot_12_3`, `delatedmultiple`, `compare_catalogs_overlap_Combine`, `compare_catalogs_overlap_Day_Combine` |
| `GalacticBinaries/main_visualization.py` (15) | `gb_apc`, `gb_usa`, `gb_eth`, `gb_aei`, `gb_gee` |
| `src/catpylisa/gb/gbeval.py` (8) | `representations`, `get_dgb_samples` |
| `src/catpylisa/mbhb/mbhbeval.py` (6) | `A_data`, `E_data`, `T_data` |
| `src/catpylisa/gb/Check_VGB.py` (5) | `hist1`, `hist2`, `edgeself` |
| `src/catpylisa/gb/Sangria_Analysis.py` (3) | `Normalize`, `interpn`, `cm` (missing imports) |
| `src/catpylisa/gb/Prior.py` (1) | `pi` (missing import) |

New code gets no exception. `tests/scientific/cases.py` had two `F821` (`pd` in
string annotations); they were fixed with a `TYPE_CHECKING` import.

Notebooks are excluded from ruff. Their syntax is checked by
`tests/test_notebooks.py`, and their cells use names defined in cells that are
commented out or were run out of order.

## Supporting files

| File | Purpose |
|------|---------|
| `requirements/ci-tools.txt` | Hashed: ruff 0.15.0, pip-audit 2.10.0, build 1.3.0, setuptools 84.2.1, wheel |
| `requirements/build-tools.txt` | Hashed: cython 3.3.2, setuptools 69.5.1, wheel 0.48.0. These are the versions that built `ldc` and `acor` |
| `requirements/docs.txt` | Hashed: Sphinx 8.1.3, sphinx-rtd-theme 3.1.1 |
| `requirements/runtime.txt` | Hashed: PyYAML only, for the wheel-install test |
| `requirements/*.in` | Inputs; regenerate with `uv pip compile <file>.in --generate-hashes ...` (see each lock's command in CAT-10) |
| `.github/dependabot.yml` | Monthly updates of the SHA-pinned actions. The Python locks stay uv-managed |
| `.pre-commit-config.yaml` | The same checks locally: ruff, notebooks, gitleaks |

`.gitlab-ci.yml` was removed: it targeted the old GitLab and the pre-`src/` layout.

The pre-commit config pins `gitleaks-system` by commit SHA and overrides
`pass_filenames: false`, which is missing upstream for that hook id. Without it
the hook fails with "accepts at most 1 arg".

## Evidence

- `actionlint` 1.7.12: no findings on `ci.yml`. `pre-commit validate-config`: OK.
- `pre-commit run --all-files`: ruff passed; notebooks passed; gitleaks passed.
- Replay of the jobs with the workflow commands, as in the table above.
- `.venv-baseline`: tests unchanged.

## Left for the owner

1. Push `main`, or the release repository, so the workflow runs on GitHub. "Green tests" is accepted only after that run.
2. Fix or accept the `F821` legacy names listed above.
3. After a docstring clean-up, build the docs with `-W`.
