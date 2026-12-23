# CAT-09 Packaging

Date: 2026-12-23. Status: **done**. The wheel and the sdist build cleanly and install outside the source tree, and installation has no side effects.

## Changes

- **`pyproject.toml`** is the only build configuration; `setup.py` is removed. It declares:
  - the licence as an SPDX expression (`GPL-3.0-only`, `license-files = ["LICENSE"]`, with `setuptools>=77`), keywords, classifiers and the repository URL;
  - dependencies split by need. The package itself (configuration, CLI, workflow catalogue) only needs `PyYAML`; the scientific modules need the `science` extra; `dev` and `docs` extras complete the list.
- **Bounds of the `science` extra.** They come from the tested environment and from what the CAT-06 baselines accept:
  - `scipy>=1.10,<1.12`: scipy 1.12 changes the Shapiro-Wilk statistic by up to 8.2e-7 relative, which the `normality` baseline (rtol 1e-10) detects. Scipy 1.14 also removes `scipy.integrate.trapz`, which healpy 1.16 imports.
  - `numpy<2`, `pandas<2`, `matplotlib<3.8`, `astropy<5.3` and `bokeh<3`: these major or minor versions were not tested.
- **Two dependencies are installed by explicit commands**, documented in the README, because pip cannot resolve them:
  - `lisa-data-challenge` (`ldc`): every PyPI release is a source archive, and their metadata say version `0.0.0`, so a requirement such as `lisa-data-challenge==1.2.5` never matches. The 1.2.4 archive does not even build (`common.cc` missing). Version 1.2.5 builds from its archive URL.
  - `acor` 1.1.1: needs numpy at build time (`--no-build-isolation`).
- The README has a new "With pip" installation section. The legacy conda script is kept as a second option and is rewritten under CAT-11 and CAT-14.

## Evidence

| Check | Result |
|---|---|
| `python -m build` in a clean venv | `catpylisa-0.2.0.tar.gz` and `catpylisa-0.2.0-py3-none-any.whl`, no warnings |
| Wheel metadata | `License-Expression: GPL-3.0-only`, `Requires-Dist: PyYAML>=6.0`, `science`/`dev`/`docs` extras |
| Install of the wheel, then of the sdist, each in a fresh venv, from an empty directory | `catpylisa --help` works; `import catpylisa, catpylisa.gb, catpylisa.mbhb` resolves to site-packages; no file created in the working directory or in `$HOME` |
| README commands replayed in a fresh venv (wheel `[science,dev]`, then ldc 1.2.5 and acor) | pip chose scipy 1.11.4, scikit-learn 1.7.2, h5py 3.16.0, fastgb 0.0.2, numpy 1.26.4, pandas 1.5.2, matplotlib 3.6.3, astropy 5.2.1 |
| CAT-06 baselines and MBHB adapter tests run against that installed package from a directory outside the repository | **17 passed** |
| Same with scipy 1.10.1 / 1.11.4 / 1.12.0 / 1.13.1 | pass / pass / `normality` fails / `normality` fails |
| Without an upper bound on scipy (scipy 1.15.3) | healpy import error |
| Repository test suite (`.venv-baseline`) | 51 passed |

ldc 1.2.5, built from PyPI, reproduces every baseline, including the FastGB overlaps at rtol 1e-9. The baselines were generated with a locally compiled 1.2.4. CI (CAT-15) can therefore use only public sources.

## Left for later items

- Adopting scipy ≥ 1.12 is a scientific decision: either accept the new Shapiro-Wilk values and update the baseline deliberately, or keep the bound. To be decided under CAT-10.
- The root scripts `install_catpylisa.sh`, `initialize_project.sh`, `setup_links_lfs.sh`, `setup_env.py`, `generate_requirements.py`, `read_config.py` and `requirements.txt` are not part of the package and no longer run at installation. They still contain the private GitLab URL and institutional paths, and are handled under CAT-11.
