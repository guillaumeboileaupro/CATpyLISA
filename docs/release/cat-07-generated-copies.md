# CAT-07 Removal of tracked generated copies

Date: 2026-12-23. Status: **done**. 253 generated files were removed from the tree and are now ignored. No source content was lost: everything removed is still in the git history of this repository.

## What was removed

| Path | Files | Nature |
|---|---|---|
| `build/lib/` | 37 | setuptools build copies of `GalacticBinaries/` and `MassiveBinariesBlackHoles/` |
| `docs/build/` | 216 | Sphinx HTML output: pages, doctrees, `environment.pickle`, theme fonts/CSS/JS, copies of the RST sources |

`.gitignore` now ignores `/build/`, `/dist/`, `/docs/build/` and `*.egg-info/`. The docs are rebuilt from `docs/source` (`make -C docs html`, or `sphinx-build` as in `.gitlab-ci.yml`).

## Comparison before removal

Every file was compared by content (git blob hash) with the current sources and with every commit of every branch of this repository and of the original repository `lisa_l3_tools`.

**`build/lib` (37 files).** None is identical to the current source; all are older snapshots. Each one matches, byte for byte, a source file in the history of `lisa_l3_tools`. Four have no counterpart in the current tree: `Main_Check_VGB.py`, `Main_Sangria_Analysis.py`, `Sandria_Analysis.py` and `draw_overlap_distrib.py`. In this repository, 35 of the 37 versions exist only under `build/lib`. They stay retrievable from the history of this repository (for example `git show 4d7288a:build/lib/GalacticBinaries/gbeval.py`) and from the archive of `lisa_l3_tools`.

**`docs/build` (216 files).** 166 files are pure Sphinx output. Of the 50 copied RST sources, 39 are identical to `docs/source`. Six older versions match earlier `docs/source` files in history, and `Main_Sangria_Analysis` is an empty file. The four without any original are two copies each of `GalacticBinaries/PosteriorFusion.rst`, which contains only "(TBD)", and of an empty `GalacticBinaries/__init__.rst`. They have no content to keep.

## Functions that exist only in old versions (for owner review)

These functions are defined in the removed `build/lib` copies but in no current module. They were removed or renamed during development. That is not a loss caused by this change, but it should be checked before release in case any was removed by mistake:

| Old file | Functions not in current code |
|---|---|
| `GalacticBinaries/Check_VGB.py` | `compare_snr_distributions`, `generate_catalog`, `plot_scalar_errors`, `plot_sky_position_errors` |
| `GalacticBinaries/Normal_Test.py` | `_load_aei_posteriors` |
| `GalacticBinaries/Sangria_Analysis.py`, `Sandria_Analysis.py` | `fit_power_law_sources`, `fit_power_law_vgb`, `plot_frequencies_amplitudes` (and class `SandriaAnalysis`) |
| `GalacticBinaries/Visualization.py` | `load_vgb_catalog` |
| `GalacticBinaries/gbeval.py` | `get_dgb_samples` |
| `MassiveBinariesBlackHoles/visualization_mbhb.py` | `generate_ellipses`, `plot_chirp_mass`, `plot_cross_submissions`, `plot_mass_distributions`, `plot_mass_ratio_vs_spin`, `plot_sky_position`, `plot_spin_projection` |

## Evidence

- Branch `cleanup/cat-07-generated-copies`: `git rm -r build docs/build` (253 deletions) and the `.gitignore` update.
- `pytest tests` in `.venv-baseline`: 33 passed, which includes the CAT-06 scientific baselines. The scientific code is unchanged.
