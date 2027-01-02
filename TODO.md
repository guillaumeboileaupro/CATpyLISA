# CATpyLISA - Public release checklist

## Remaining work estimate - 2026-12-24

Estimated remaining active work: **5-8 h** (see [development plan](dev_plan.md#remaining-work-estimate---2026-12-24)). Existing CAT-01 to CAT-20 acceptance criteria remain authoritative; document evidence and resolve the outstanding rights, data and scientific-baseline questions before publication. No task is marked complete by this estimate.

All items remain open until evidence is recorded. Keep repository private until release gate passes.

| ID | Task | Acceptance evidence | Status |
|---|---|---|---|
| CAT-01 | Verify ownership, institutional and contributor rights | Written authorization or documented rights | Closed 2026-12-23: written agreements obtained, kept by the owner outside the repository (not in git, not accessible to agents); see docs/release/audit-cat-01-04.md |
| CAT-02 | Scan all refs, history, LFS, artifacts for secrets | Reviewed scan; revoke exposed credentials | Correction (CAT-11): one probable GitLab token in a commented line of install_catpylisa.sh, owner must revoke. Scanned 2026-12-23 (regex + gitleaks, all refs): no live secret; personal paths and e-mails in history only. Review closed 2026-12-24 (B2): exported tree clean, history not published. Token revocation (B1) still open |
| CAT-03 | Inventory data and notebook outputs | Redistribution rights or synthetic replacement | Closed 2026-12-24 (B3): every unknown-rights file excluded from the public tree (docs/release/public-exclude.txt); notebook sources kept, outputs removed |
| CAT-04 | Resolve MIT README vs GPLv3 LICENSE | Consistent authorized license | Decided GPLv3 (owner, 2026-12-23); README and pyproject.toml (GPL-3.0-only) aligned. Dependency licences checked 2026-12-23: all GPLv3-compatible, lisabeta optional and not redistributed |
| CAT-05 | Isolate lisabeta_release behind optional adapter | Core works without private access | Done 2026-12-23 (code): MBHB waveforms behind MassiveBinariesBlackHoles/mbhb_waveforms.py; works without lisabeta, bit-identical with it; install script made optional in CAT-11 (LISABETA_PIP_SPEC, no token) |
| CAT-06 | Capture scientific regression baselines | Reference fixtures, tolerances, provenance | Synthetic baselines captured 2026-12-23 (6 cases, seeds, tolerances, manifest; 33 tests pass on main after merges): docs/release/cat-06-baselines.md. Real-data baselines pending LDC data; 5 existing defects recorded, not fixed |
| CAT-07 | Remove tracked generated build copies after comparison | No unique source lost | Done 2026-12-23: build/ and docs/build/ removed (253 files) after blob comparison with both histories; nothing unique lost; see docs/release/cat-07-generated-copies.md |
| CAT-08 | Refactor into src/catpylisa | Import compatibility and regression tests | Done 2026-12-23: src/catpylisa/{gb,mbhb}, legacy import aliases, 51 tests pass incl. unchanged CAT-06 baselines; see docs/release/cat-08-src-layout.md |
| CAT-09 | Modernize pyproject packaging | Clean wheel and sdist installation, no install side effects | Done 2026-12-23: pyproject-only (setup.py removed), SPDX licence, science extra with tested bounds (scipy<1.12); wheel and sdist install outside the tree without side effects; baselines pass on installed package; see docs/release/cat-09-packaging.md |
| CAT-10 | Audit and lock dependencies | Supported Python matrix and vulnerability report | Done: hashed locks for 3.10/3.11 (51 passed each), 3.12 unsupported, pip-audit 4 findings on 3.11 (tables HDF5 = real, trusted files only); owner decisions listed in docs/release/cat-10-dependencies.md |
| CAT-11 | Externalize HPC paths and credentials | Local synthetic workflow without institutional access | Done: --config/CATPYLISA_CONFIG reach all modules, token flow/HPC/TREX/personal paths removed, guard test; notebooks left to CAT-13. Owner: revoke the GitLab token found in old install script (docs/release/cat-11-local-config.md) |
| CAT-12 | Generate synthetic catalogues | Seeded fixtures and documented units | Done: catpylisa.synthetic + `main.py synthetic` (GB/MBHB, LDC layouts, units, manifest); CAT-06 baselines bit-identical; 7 tests; team posterior files deliberately not faked (docs/release/cat-12-synthetic-catalogues.md) |
| CAT-13 | Clean notebooks | No restricted outputs; reproducible execution | Outputs stripped (20 notebooks, 248 MB → 0.45 MB, sources identical), tools/clean_notebooks.py --check, config via CATPYLISA_CONFIG, 1 SyntaxError fixed, 4 tests. Execution end to end not shown: needs LDC/team data (CAT-03) |
| CAT-14 | Document mathematics and methods | Equations, units, assumptions, citations | Done: docs/source/methods.rst (formulas from code, units, assumptions, 9 references, builds without warning). Withdrew wrong CAT-06 GMM defect; new defect gb_dedup_skips_large_index recorded with test (not fixed, owner decision) |
| CAT-15 | Add GitHub CI and security checks | Green tests, lint, dependency and secret scans | Done 2026-12-24: all 7 jobs green on GitHub (https://github.com/guillaumeboileaupro/CATpyLISA/actions/runs/51566135507, commit 8fd8d0b); SHA-pinned actions, read-only token, hashed installs |
| CAT-16 | Create branding | Approved logo, banner, accurate badges | Logo (owner-approved) in README and Sphinx; license/Python badges tested against pyproject; banner A and icon B proposals await owner approval (docs/branding/) |
| CAT-17 | Build Sphinx documentation | Clean build | Done: strict build (-W) 0 warnings on Sphinx 8.1.3 and 9.0.4 (was 155 problems); API pages render via autodoc mocks; CI docs job strict; no rendered word lost (docs/release/cat-17-sphinx.md) |
| CAT-18 | Qualify distribution | Install and run outside source tree | Done: wheel (3.11) and sdist (3.10) installed in fresh venvs; CLI + synthetic from empty dir; 34/34 modules import from site-packages; full suite from unpacked sdist against installed package 71 passed; CI job `installed` added (docs/release/cat-18-distribution.md) |
| CAT-19 | Produce release qualification report | All blockers closed with evidence | Report written 2026-12-24 (docs/release/release-qualification.md): NOT READY. B4 closed (green CI run 51566135507). B2 (scan review of the export) and B3 (exclusion of every unknown-rights file) closed 2026-12-24 on owner delegation. Remaining: B1 token revocation, B5 fresh public repository. Export for B5 scripted and dry-run green: tools/export_public_tree.py, docs/release/public-exclude.txt |
| CAT-20 | Change visibility and update portfolio | Owner approval after release gate | Done 2026-12-24: repository made public by the owner; portfolio updated (guillaumeboileaupro/guillaumeboileaupro, commit 68921c3, English and French); repository description set |

## Execution order
- [ ] CAT-01 through CAT-04: audit before exposure.
- [ ] CAT-06: establish baseline before refactoring.
- [ ] CAT-05, CAT-07 through CAT-13: implement and validate.
- [ ] CAT-14 through CAT-18: documentation and delivery.
- [ ] CAT-19 and CAT-20: final review and publication.

No forced pushes, worktrees, fabricated test results or AI attribution. One agent per PR. Preserve scientific behavior and existing history unless an explicitly approved remediation requires otherwise.

## Native and constants follow-up

- [x] **CAT-21**: Audit physical constants in active `src/catpylisa` and legacy aliases. Found local c, G, 1.98847e30 kg solar-mass reference and 3.086e16 m rounded parsec in GB Prior; nominal LISA arm in GB/MBHB analysis and noise defaults; Astropy/lisaconstants also supply physical values. The rounded/historical values must not silently become modern IAU/CODATA conversions. Keep Tobs and noise parameters configurable. Evidence: [audit](docs/release/cat-21-constants.md), `tests/test_constants_audit.py`. No value was changed.
- [x] **CAT-22**: Take physical constants from GW-Constants 0.1.1 through `catpylisa.constants`, with owner approval of the two numerical changes, and keep the earlier values as `HISTORICAL`. Evidence: [changes and checks](docs/release/cat-22-shared-constants.md), `tests/test_constants_audit.py`. Release v0.2.0 is unchanged. Not done: a signed GW-Constants release and a Conda package.
- [ ] **CAT-23**: Profile catalogue matching/fusion/overlap/residual kernels, implement Rust-first native hot paths and independent PyO3 adapters. Use C++/GPU where measurements and validated algorithms justify it. Require independent synthetic and available authorized real-data baselines, Linux packaging, measured CPU scaling and optional GW-Compute distributed jobs.
- [x] **CAT-24**: Provide a synthetic GB/MBHB recovery fixture with known pairs, metrics and checks for notebooks (issue #3). Evidence: `tools/notebook_evidence.py`, `tests/test_notebook_evidence.py`, [notebook interface](docs/NOTEBOOK_INTERFACE.md). Package code is unchanged; MBHB waveforms and real challenge data are not covered.
- [x] **CAT-25**: Fix the chirp mass shown by `gb/Visualization.py` (wrong exponents in three lines), with owner approval. Evidence: `tests/test_constants_audit.py`. Matching, fusion, overlap and the scientific baselines are unchanged.
- [x] **CAT-26**: Add synthetic notebooks that GitHub shows with their figures. Evidence: [eight notebooks](notebooks/synthetic/README.md), `tools/synthetic_notebooks.py`, `tests/test_synthetic_notebooks.py`; CI executes them. Package code is unchanged. The 20 analysis notebooks stay without outputs (CAT-03).
- [x] **CAT-27**: Correct the amplitude limits and the analytic noise of `gb/Prior.py`, with owner approval. Evidence: [changes and checks](docs/release/cat-27-average-snr.md), `tests/test_average_snr.py`. Matching, fusion, overlap and the scientific baselines are unchanged. `SangriaAnalysis.SNR_Amp` is corrected too.
