# CAT-14 — Document mathematics and methods

Date: 2026-12-23. Branch: `docs/cat-14-methods`.

Acceptance: equations, units, assumptions, citations.

## Deliverable

`docs/source/methods.rst`, added to the Sphinx table of contents after
*Workflow*. It covers:

- catalogue columns and units (GB, MBHB);
- GB waveforms (FastGB, TDI A/E/T, the "sangria" analytic noise) and the constant-noise assumption;
- SNR;
- the normalised overlap and the scaled error;
- injection matching;
- GB fusion: interval test at N σ, overlap selection, combination, de-duplication, three-catalogue fusion;
- MBHB fusion and chirp mass;
- normality tests;
- GMM/BIC model selection and quartiles;
- sky maps;
- known defects;
- 9 references.

Every formula was read from the code and names its implementing function. The
page describes what the code computes, including where that differs from
the names or docstrings.

## Corrections and findings made while writing

1. **CAT-06 record withdrawn: `gmm_quartiles_unsorted` was wrong.**
   `show_results` sorts its input before taking medians of the halves. The
   stored baseline quartiles equal Tukey's hinges of the sorted sample: checked
   numerically against the baseline, with identical values. The entry was removed
   from `KNOWN_DEFECTS`, from the manifest (a `corrections` entry records it) and
   from `cat-06-baselines.md`. No baseline array changed.

2. **New known defect: `gb_dedup_skips_large_index`.** `Fusion.delatedmultiple`
   loops over row positions and looks each position up as a catalogue-2 index
   value. A catalogue-2 index that is duplicated but ≥ the number of fused rows
   is never de-duplicated. Reproduced with the unchanged code: indices
   `[1, 1, 7, 7]` give `[1, 7, 7]`. It affects every `compare_catalogs_overlap`
   output in which catalogue 2 has more entries than the fused table, which is
   the usual case with real submissions. Recorded in `KNOWN_DEFECTS` and the
   manifest, with `test_known_defect_dedup_skips_large_index` asserting the
   current behaviour. **Not fixed**: fusion results would change, so the owner
   decides.

3. Documented without a test (assumptions or questionable choices, for the owner):
   - the overlap normalises with the mean noise over the first signal's bins only, so it is not exactly symmetric;
   - the absolute value in the overlap makes an anti-correlated pair count as overlap 1;
   - the fused error is `sqrt((σ1² + σ2²)/2)`, the root mean square of the two errors, not the error of the mean. This is defensible because both teams analyse the same data, but it should be stated in publications;
   - Kolmogorov–Smirnov is run against N(0, 1) on samples that are not standardised, so its p-value does not measure Gaussianity;
   - angles are compared without wrap-around at 2π;
   - `GaussianMixture` has no `random_state`: results depend on the global numpy seed;
   - the variable `aic` holds BIC values;
   - the sky map named `generate_healpy_map_with_zones` uses no HEALPix (`healpy` is imported but unused). Its error ellipses scale the ecliptic errors by the galactic/ecliptic coordinate ratio, a display heuristic that diverges near 0;
   - the MBHB plot labels give the spins in "rad"; spins are dimensionless.

## References used

Cornish & Littenberg 2007 (FastGB); Prince et al. 2002 (A/E/T); Shapiro & Wilk
1965; D'Agostino & Pearson 1973; Kolmogorov 1933; Dempster, Laird & Rubin 1977
(EM); Schwarz 1978 (BIC); Tukey 1977 (hinges); Pedregosa et al. 2011
(scikit-learn). Only references whose bibliographic details I am sure of are
cited. The owner should add the LDC / Sangria reference they want cited for the
dataset; the page currently gives the LDC website.

## Evidence

- Sphinx 9.0.4 build, in a scratch environment with the `docs` extra: `methods.rst` produces 0 warnings and the page renders 10 citation blocks and the equations. The other 154 warnings are pre-existing, mostly docstring formatting in the API pages; the same count appears without this change.
- Python 3.11 lock environment: `68 passed`.
- `.venv-baseline`: `67 passed, 1 skipped` (the CAT-11 import test needs sympy).
- Scientific suite: `11 passed`. The manifest's `known_defects` equals `cases.KNOWN_DEFECTS`.
