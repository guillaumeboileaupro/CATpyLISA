# CATpyLISA — Release qualification report (CAT-19)

Date: 2026-12-24. Assessed revision: local `main` after the CAT-18 merge
(`49bc1c2`), 29 commits ahead of `origin/main` (not pushed).

## Verdict: not ready to publish

The engineering work is complete and verified: CAT-05 to CAT-18 are done with
evidence. **Two blockers remain (B1, B5).** B4 was closed by the first green CI run on GitHub; B2 and B3 were closed on 2026-12-24 (review and exclusion delegated by the owner). Until they are closed, the repository stays private and CAT-20
(visibility) must not start.

| # | Blocker | Item | Who | How to close |
|---|---------|------|-----|--------------|
| B1 | A probable GitLab personal access token, in a commented line of the old `install_catpylisa.sh`, is in 11 commits already on the private GitHub remote | CAT-02 | Owner | Revoke it on gitlab.in2p3.fr, or confirm it has expired, and record the date here |
| B2 | ~~Secret-scan findings not reviewed~~ **Closed 2026-12-24** (review delegated by the owner to the agent): the findings concern the *history* only, which the fresh repository (B5) leaves behind, as decided by the owner on 2026-12-23. Scan of the exported tree (`tools/export_public_tree.py`, values never printed): gitleaks tree and history 0 findings; no e-mail address, no `gitlab.in2p3.fr` URL, no TREX/CNES reference outside `docs/release/` and the TODO; the 11 `/home/...` paths are the placeholders `user` and `someone`; `/data/...` appears only in generic doc examples; `/work/LISA` only as a pattern in the guard test | CAT-02 | — | Done. Re-run the exporter checks on the final release commit |
| B3 | ~~Redistribution rights unknown~~ **Closed 2026-12-24 by exclusion** (decision delegated by the owner): every file with unknown rights is left out of the public repository through `docs/release/public-exclude.txt`: `docs/LISAOCAtpy_description.pdf`, `GalacticBinaries/results/**`, `Toymodel_prior/**` (including its scripts), `MassiveBinariesBlackHoles/df_sources_index_4_APC_AEI.npy`. Notebook sources are kept: they are project code covered by the contributor agreements (CAT-01); their outputs are already removed (CAT-13). Consequence: one cell of `FusionMBHB_analysis_notebook.ipynb` needs the excluded index and fails in the public repository. A file can be added back later once its rights are confirmed | CAT-03 | — | Done. Reversible before B5 by editing the exclude file |
| B4 | ~~CI has never run on GitHub~~ **Closed 2026-12-24**: first all-green run on `8fd8d0b`, https://github.com/guillaumeboileaupro/CATpyLISA/actions/runs/51566135507: lint, tests 3.10 and 3.11, build and installed distribution, strict docs, dependency audit, secret scan. A first run failed only at the artifact upload (account storage quota full); the installed checks now run in the build job | CAT-15 | — | Done. Re-run on the fresh public repository (B5) |
| B5 | The public repository does not exist yet. Decision recorded on 2026-12-23: publish a **fresh, clean repository** | CAT-20 input | Owner | Follow the procedure below, then CAT-20 |

## Status of every item

| ID | Item | Status | Evidence |
|----|------|--------|----------|
| CAT-01 | Ownership and contributor rights | **Closed** | Written agreements held by the owner outside git (`audit-cat-01-04.md`) |
| CAT-02 | Secrets in refs, history, LFS, artefacts | **Open: B1** (B2 closed) | gitleaks 8.30.1: 0 findings in the history, tree, unpushed commits and both distributions. A regex scan found 1 probable token, missed by gitleaks; the CAT-11 guard test now blocks credential URLs |
| CAT-03 | Data and notebook outputs | **Closed** (B3, by exclusion) | Inventory done. Notebook outputs removed (CAT-13). Rights unknown for the files listed in B3 |
| CAT-04 | Licence consistency | **Closed** | GPL-3.0-only in LICENSE, README, `pyproject.toml` and wheel metadata (tested). Dependency licences are compatible |
| CAT-05 | Optional `lisabeta` | **Done** | Works without `lisabeta`; bit-identical with it. The install script no longer asks for a token (CAT-11) |
| CAT-06 | Scientific baselines | **Done** | 6 seeded cases with tolerances and manifest. Their outputs stayed bit-identical through CAT-08/12. Recorded defects are tested as-is |
| CAT-07 | Generated copies | **Done** | `build/`, `docs/build/` removed after blob comparison |
| CAT-08 | `src/` layout | **Done** | Legacy imports kept through aliases; import tests |
| CAT-09 | Packaging | **Done** | pyproject only, SPDX licence, no side effects on install |
| CAT-10 | Dependency locks and audit | **Done** | Hashed locks for 3.10/3.11. 3.12 unsupported: pandas 1.5.2 does not build there. 4 accepted advisories, assessed |
| CAT-11 | HPC paths and credentials | **Done** | `--config`/`CATPYLISA_CONFIG` reach every module; institutional references removed; guard test |
| CAT-12 | Synthetic catalogues | **Done** | `catpylisa.synthetic` and `catpylisa synthetic`; units and seeds; 7 tests |
| CAT-13 | Notebooks | **Done, partly** | 248 MB of outputs removed, sources unchanged, cleaner in CI. Running the notebooks end to end needs the real data (B3) |
| CAT-14 | Methods documentation | **Done** | `methods.rst`: formulas from code, units, assumptions, 9 references |
| CAT-15 | CI and security checks | **Done** (green on GitHub, B4) | Workflow: lint, tests 3.10/3.11, build, installed distribution, strict docs, pip-audit, gitleaks. SHA-pinned actions, read-only token. Replayed locally green |
| CAT-16 | Branding | **Done, partly** | Approved logo in README and docs; badges tested against `pyproject.toml`. Banner and icon are proposals awaiting approval (not blocking) |
| CAT-17 | Sphinx | **Done** | `-W` build: 0 warnings on Sphinx 8.1.3 and 9.0.4, down from 155 |
| CAT-18 | Distribution | **Done** | Wheel (3.11) and sdist (3.10) in fresh venvs; full suite against the installed package: 71 passed |
| CAT-19 | This report | **Done** | |
| CAT-20 | Visibility | **Not started** | Waits for B1, B5 and explicit owner approval |

## Current evidence on the assessed revision

- Tests:
  - repository, Python 3.11 lock environment: 72 passed, 3 skipped (installed-mode tests);
  - repository, `.venv-baseline` (Python 3.10): 71 passed, 4 skipped;
  - installed wheel or sdist, run from the unpacked sdist: 71 passed, 4 skipped (git-only checks).
- Lint: `ruff check .` passes (error rules). 163 legacy `F821` names are excepted file by file and listed in `cat-15-ci.md`.
- Docs: `sphinx-build -W` passes.
- Dependencies: `pip-audit` on the 3.11 lock finds only the 4 accepted advisories, and fails on any other.
- Secrets: gitleaks finds no leaks in the `main` tree on 2026-12-24.

## Known scientific defects (not blocking publication, must be disclosed)

These are recorded in `tests/scientific/cases.py` (`KNOWN_DEFECTS`) and in
`docs/source/methods.rst`. None is fixed, because each fix changes results.

1. `gb_dedup_skips_large_index`: GB fusion de-duplication misses duplicated catalogue-2 indices ≥ the number of fused rows. It affects the usual real-data case.
2. `vfastgb_overlap_typeerror`: the overlap raises `TypeError` for teams `eth`, `Gee-moo` and `apc-l2it` (new).
3. `gb_limits_naming`: GB limit names are swapped, and GB and MBHB limits differ.
4. Two unused functions are wrong (`compare_catalogs`, `make_match_stefan`).
5. Documented assumptions:
   - the overlap uses the first signal's noise;
   - the absolute value makes anti-correlated pairs count as overlap 1;
   - Kolmogorov–Smirnov is run on unstandardised samples;
   - angles are compared without wrap-around;
   - the sky-map error ellipses are a display heuristic.

Recommendation: list these in the README or the first release notes.

## Owner decisions (not blocking)

| Decision | Reference |
|----------|-----------|
| Fix or keep each scientific defect above | `methods.rst`, `cat-14-methods.md` |
| Make `lisacattools` optional, which unlocks astropy/tables/pandas upgrades, Python 3.12 and three advisory fixes | `cat-10-dependencies.md` |
| Allow `scipy>=1.12` (one baseline value moves by 8e-7 relative) | `cat-09-packaging.md` |
| Drop Python 3.10 (its lock has 51 advisories, 45 of them in pillow, with no fix available on 3.10) | `cat-10-dependencies.md` |
| Fix the 163 legacy undefined names | `cat-15-ci.md` |
| Approve, modify or reject the banner and icon proposals | `docs/branding/` |
| The LDC / Sangria publication to cite | `methods.rst` |
| Version number of the first public release (currently 0.2.0) | `pyproject.toml` |
| Top-level compatibility packages `GalacticBinaries` and `MassiveBinariesBlackHoles` in `site-packages` | `cat-18-distribution.md` |

## Proposed procedure for the fresh public repository (input to CAT-20)

1. Close B1–B3 and decide which B3 files are excluded.
2. Create an empty **private** repository under the chosen owner or organisation.
3. Export the tree, not the history: `git archive <release commit>`, minus the files excluded in B3, as one initial commit authored by the owner.
4. Before pushing, on the export:
   - run gitleaks on the tree and the new history;
   - run the CAT-11 guard test;
   - run `tools/clean_notebooks.py --check`.

   Steps 3 and 4 are scripted by `tools/export_public_tree.py` (tests in
   `tests/test_export_public_tree.py`). The excluded paths are listed in
   `docs/release/public-exclude.txt`; by default it excludes every B3 file and
   keeps the notebook sources. The tool adds no remote and never pushes:

   ```bash
   python tools/export_public_tree.py /path/to/new-dir --gitleaks /path/to/gitleaks
   ```

   Dry run on 2026-12-24 (commit of the exporter, 3.11 lock environment):
   228 files exported, 167 excluded, one commit, no remote; notebook cleaner,
   guard and notebook tests, gitleaks tree and gitleaks history all passed.
   Warnings for the owner:
   - `FusionMBHB_analysis_notebook.ipynb` loads the excluded
     `df_sources_index_4_APC_AEI.npy`; that cell fails in the public repository
     unless the file is kept or the cell changed;
   - `Toymodel_prior/` holds Python scripts (`main_submission.py`,
     `submission_merger.py`, `archiv/*.py`) as well as results; excluding the
     whole directory also drops them.
5. Push. Wait for a green CI run on GitHub, which closes B4, and record its URL here.
6. Add the CI badge pointing to the new repository (CAT-16).
7. Only then, with explicit owner approval: change the visibility to public (CAT-20).

The current private repository, and the archive bundle of the old GitLab
history, stay private.
