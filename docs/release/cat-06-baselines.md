# CAT-06 Scientific regression baselines

Date: 2026-12-23. Code under test: branch `Dev_Boileau` at `f7f091e`, unchanged (`code_dirty: false` in the manifest).
Status: **baselines captured on synthetic data; real-data baselines not possible on this machine** (see Gaps).

## What is captured

Seeded synthetic inputs go through the existing analysis code without modification. The outputs are stored in `tests/scientific/baselines/*.npz`. `manifest.json` records the code commit, the Python and package versions, the FastGB configuration, units, tolerances, known defects and SHA-256 hashes.

| Case | Code exercised | Seed | rtol / atol |
|---|---|---|---|
| `gb_fusion` | `FusionProcessor.compare_catalogs_overlap` (path of `main_fusion.py`) at 1σ and 3σ, then `delatedmultiple`; `check_overlap`, `STD12`, `find_duplicates` | 20261223 | 1e-12 / 0 |
| `gb_overlap` | `GBEval.compute_overlap` and `compute_scaled_error` (FastGB) for 6 sources × {self, Δf = 2 nHz, A×1.1, Δλ = 0.05 rad, Δφ0 = 0.3 rad}; sangria noise PSD | 20261224 | 1e-9 / 1e-14 |
| `gb_match` | `GBEval.make_match` and `make_match_stefan` on 4 injections × 2 candidates | 20261225 | 1e-9 / 1e-14 |
| `mbhb_fusion` | `MBHBCatalogProcessor` `chirp_mass`, `combine_errors`, `upper_limit`, `lower_limit`, `check_overlap`, `process_mean_std_catalog` | 20261226 | 1e-12 / 0 |
| `gmm` | `GMManalyse.gmm_data` (BIC selection, 1 to 5 components) on a bimodal sample; `transform_data` | 20261227, `np.random.seed(12345)` | 1e-6 / 1e-10 |
| `normality` | `NormalTestProcessor` Shapiro-Wilk, D'Agostino-Pearson, Kolmogorov-Smirnov on 8 posteriors (4 normal, 4 gamma) | 20261228 | 1e-10 / 1e-14 |

Tolerances are justified in `tests/scientific/cases.py` (`TOLERANCES`). In short, they are tight for closed-form arithmetic and statistics, 1e-9 for compiled waveform code, and 1e-6 for the iterative EM fit.

Units: GB frequency in Hz, fdot in Hz/s, amplitude dimensionless strain, angles in rad (ecliptic coordinates); MBHB masses in solar masses. FastGB uses `delta_t` = 15 s and `T` = 365.25 d. These are synthetic choices, not the Sangria values. The noise is the ldc analytic "sangria" PSD (`GBEval.load_noise(submitted_noise=False)`).

Physical checks that do not depend on stored values: self-overlap = 1, self scaled error = 0, overlaps lie in [0, 1]. The stored values are also consistent: the phase shift of 0.3 rad gives an overlap of cos 0.3 = 0.9553, and the amplitude ×1.1 gives a scaled error of 0.1²/1.1 = 0.0091.

## Evidence

```
.venv-baseline/bin/python tests/scientific/generate_baselines.py
.venv-baseline/bin/python -m pytest -q -p no:cacheprovider tests
32 passed, 20 warnings in 4.70s   (run 1)
32 passed, 20 warnings in 4.25s   (run 2)
```

- Regeneration with `--force` produced arrays identical to the first generation (all 6 files, `np.array_equal`).
- Mutation check: multiplying `STD12` by (1 + 1e-9) is detected in 5 fusion arrays; multiplying `compute_overlap` by (1 + 1e-7) is detected.
- The 32 tests are the 22 pre-existing ones (`tests/test_cli.py`, `test_config.py`, `test_ui.py`) plus 10 scientific ones (6 parametrised reference comparisons, manifest check, physical sanity check, 2 known-defect checks); all pass in the same run.

## Environment

`tests/scientific/requirements-baseline.txt` (Python 3.10.18). Two points:

- The conda environment `CATpyLISA` on the author's machine contains no scientific packages: they come from `~/.local` (user site), where astropy 5.2.1 cannot be imported with matplotlib 3.10.3 (`AnchoredEllipse` removed). The baseline venv `.venv-baseline/` (git-ignored) uses matplotlib 3.6.3, the version pinned by lisacattools 1.1.1.
- `lisa-data-challenge` 1.2.4 (`ldc`) fails to build from its PyPI sdist (`common.cc` missing). The compiled 1.2.4 from the user site was copied into the venv. CI (CAT-15) needs a buildable source for `ldc`.

The legacy modules read `<repo>/config.yaml` at import time. The harness writes a temporary one only if none exists and removes it afterwards (CAT-11 will remove this coupling).

## Known defects recorded as-is

The remaining defects are listed in `KNOWN_DEFECTS` and in the manifest. Two of them have tests that assert the current failure. They were **not fixed**: each fix changes scientific behaviour and needs an owner decision and a deliberate baseline update.

1. **VFastGB path broken.** `GBEval.compute_overlap` raises `TypeError` for teams `eth`, `Gee-moo` and `apc-l2it` (new). The cause: `patch_fd_tdixyz_for_fastgb` takes a positional `_src` argument, while callers pass `template=`. `make_match` is affected the same way.
2. ~~**GMM quartiles.**~~ *Withdrawn on 2026-12-23 (CAT-14).* `show_results` does sort its input (`lst.sort()` on the flattened copy). The stored q1/q2/q3 equal the medians of the lower half, the whole sample and the upper half of the sorted data (Tukey's hinges), which was checked against the baseline. This was a misreading during CAT-06; nothing needs fixing.
3. **GB/MBHB limit naming.** `Fusion.upperlimit` returns max(mean−σ) and `lowerlimit` returns max(mean+σ). The MBHB `upper_limit` and `lower_limit` return max(mean+σ) and min(mean−σ). The same names have different meanings.
4. **`Fusion.compare_catalogs`** has no caller and raises `KeyError 'Error_Error_<param>'` on any match.
5. **`GBEval.make_match_stefan`** has no caller and keeps pairs whose scaled error is *above* the threshold, so it selects the poor matches.

## Gaps

- **No real-data baseline.** The LDC inputs (`LDC2_sangria_training_v2.h5`, team catalogues `DATA_error_from_posterior/*_full.csv`, chains) are not on this machine. The `linked_data/` symlinks point to a folder that does not exist. To cover the full workflows, run the same harness on the real files once they are available, recording their checksums.
- **Not covered yet**: MBHB waveforms and overlaps (need `lisabeta`, see CAT-05), the VFastGB path (defect 1), submission loading (`load_submission`, `get_pdf`), injection SNR from Sangria, convergence, prior/posterior reweighting, sky maps, residuals, Sangria analysis, Check_VGB. Each requires either real files or a synthetic file format reproduced from them.
- `pyproject.toml` on this branch still declares `license = { text = "MIT" }`; to align with the GPLv3 decision (CAT-04).
