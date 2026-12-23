# CAT-12 — Synthetic catalogues

Date: 2026-12-23. Branch: `test/cat-12-synthetic-catalogues`.

Acceptance: seeded fixtures and documented units.

## What was added

- `src/catpylisa/synthetic.py` (public module, numpy and pandas only). The module docstring holds the unit and distribution tables.

| Function | Output |
|----------|--------|
| `gb_catalogue(rng, n)` | Galactic binaries with 1-sigma errors (CAT-06 generator, moved unchanged) |
| `perturbed_gb_catalogue(rng, cat, n_keep, scale)` | A second pipeline's view of the first `n_keep` sources: each parameter shifted by `scale` × its error × N(0, 1) |
| `gb_injection_table(cat)` | The `Full_SNR_reduce.csv` layout: same 17 columns in the same order as the LDC file, errors set to 0 as in the LDC file |
| `gb_sources(rng, n)` | LDC/FastGB parameter dictionaries |
| `mbhb_catalogue(rng, n)` | MBHBs in the `INJ_MBHB.csv` layout (23 columns, as defined in `mbhb_catalog_handler`) |
| `write_synthetic_workdir(root, seed, ...)` | Workdir with the files below, plus `synthetic/MANIFEST.json` (seed, generator version, bit generator, sizes, units) |

- CLI: `python main.py synthetic DIR [--seed N] [--n-gb N] [--n-mbhb N]`.

Files written (default seed 20261229):

```
DATA_error_from_posterior/Full_SNR_reduce.csv   200 GB injections
DATA_error_from_posterior/INJ_MBHB.csv           15 MBHB injections
synthetic/gb_team_A.csv                          160 recovered GBs
synthetic/gb_team_B.csv                          140 recovered GBs
synthetic/MANIFEST.json
```

## Units

| GB column | Unit | MBHB column | Unit |
|-----------|------|-------------|------|
| `Frequency` | Hz | `Deltat` | s (coalescence time offset) |
| `Amplitude` | strain (1) | `dist` | Mpc (luminosity distance) |
| `fdot` | Hz/s | `beta`, `lambda` | rad (ecliptic) |
| `lat`, `lon` | rad (ecliptic) | `inc`, `phi`, `psi` | rad |
| `iota`, `phi`, `Pol` | rad | `m1`, `m2` | solar masses, detector frame |
| `Error_<p>` | unit of `<p>`, 1-sigma | `chi1`, `chi2` | dimensionless aligned spins |
| `SNR` | 1 | `SNR` | 1 |

Notes:

- `Pol` is drawn in [0, π]; the LDC table uses [0, 2π]. The GB waveform is π-periodic in polarisation.
- The MBHB plot labels in `mbhbCatalogFusion` say spins are "in rad". They are dimensionless. The labels were not changed (CAT-14, documentation of methods).
- The ranges of the GB injection table were checked against the real `Full_SNR_reduce.csv`, using only aggregate minimum, median and maximum values; none were copied. The real catalogue has negative `fdot` values; the synthetic one does not.

## What is deliberately not generated

The team files `APC_full.csv`, `USA_full.csv`… hold per-source posterior
statistics (Shapiro, Kolmogorov-Smirnov, D'Agostino) computed from the teams'
MCMC chains by `Normal_Test.process_submission`. A synthetic generator cannot
produce them honestly. Synthetic team catalogues are therefore written under
neutral names (`synthetic/gb_team_*.csv`) and never under a real submission
name. Workflows that need `GBEval` (team directories, Sangria HDF5) still need
real data. Synthetic chains or HDF5 inputs would be a separate item.

## Baselines unchanged

The three generators of `tests/scientific/cases.py` now call
`catpylisa.synthetic`. Recomputing the six CAT-06 cases gives arrays
**bit-identical** to the stored baselines (`np.array_equal` on every key, all
six cases). The tolerance-based test also passes.

## Tests

`tests/test_synthetic_catalogues.py` (7 tests):

- same seed gives byte-identical files; another seed gives different files;
- the `Full_SNR_reduce.csv` header equals the LDC header and injection errors are 0;
- GB and MBHB values lie in their documented ranges and units, and the unit tables cover every parameter;
- isotropic sky: the mean of sin(lat) is within 4σ of 0;
- the perturbed catalogue has standard-normal pulls;
- the unchanged `MBHBCatalogProcessor(workdir)` loads the synthetic `INJ_MBHB.csv` and `S2forINJ` and `chirp_mass` agree with the file;
- the CLI writes the manifest with seed, sizes and units.

## Evidence

- Python 3.11 lock environment: `63 passed`.
- `.venv-baseline`: `62 passed, 1 skipped` (the CAT-11 import test needs sympy).
- CAT-12 tests alone, in both environments: `7 passed`. A first run in isolation exposed a dependency on test order: the import-time configuration was found only because an earlier test had loaded the module. Fixed by giving the test its own `CATPYLISA_CONFIG`.
