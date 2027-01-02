# CAT-21: physical constants in the package

**Superseded by [CAT-22](cat-22-shared-constants.md)**, which applied decisions 1 to 4 with owner approval. This page describes the package before that change.

Audit of `src/catpylisa` at commit 987719b. The modules in `GalacticBinaries/` and `MassiveBinariesBlackHoles/` are aliases of the same code and hold no values of their own. `tests/test_constants_audit.py` contains the full inventory and fails if it changes. **No value was changed.**

## Values in use

| Quantity | Local value | Source elsewhere in the package | Difference |
| --- | --- | --- | --- |
| Speed of light | 299792458 m/s (`gb/Prior.py`) | Astropy, SciPy: same exact value | None |
| Gravitational constant | 6.67430e-11 (`gb/Prior.py`) | Astropy: same value (CODATA 2018) | None |
| Solar mass | 1.98847e30 kg (`gb/Prior.py`) | Astropy: 1.98841e30 kg (IAU nominal GM divided by G) | 3.0e-5 |
| Parsec | 3.086e16 m (five modules) | Astropy units in `gb/Sky_map.py`: 3.0856776e16 m (IAU) | 1.05e-4 |
| Year | 365.25 x 86400 s | Julian year, exact by definition | None |
| LISA arm | 2.5e9 m | Nominal parameter, not a constant | None |

`lisaconstants` is imported in `mbhb/visualization_mbhb.py` but none of its values is used there. Its solar mass (1.98848e30 kg) and G (6.67408e-11) belong to another set; do not combine them with the values above.

## Effect on results

- **Chirp mass:** `Prior` and the modules with the Astropy solar mass differ by 3.0e-5.
- **Distance:** distances converted with the rounded parsec are 1.05e-4 too small when given in pc, kpc, Mpc or Gpc.
- **Signal-to-noise ratio, overlap and matching:** no solar mass or parsec enters. They depend on the speed of light, the arm length and the observation time.

Both differences are far below catalogue uncertainties, but they matter in exact comparisons.

## Decisions for CAT-22

1. Keep the present values as a named historical set, and test results against the present baselines.
2. Keep observation time, arm length and noise levels as parameters, outside any constants catalogue.
3. Use one solar mass in the whole package. This changes `Prior` by 3.0e-5 and needs owner approval.
4. Replace the parsec by the IAU value. This changes distances by 1.05e-4 and needs owner approval.

## Defect found during the audit

`gb_visualization_chirp_mass`: three lines of `gb/Visualization.py` (`MChirp`, `construct_individual_sources` and `create_injection_source`) write `pi**-8/3` and `freq**-11/3`. Python reads these as `(pi**-8)/3` and `(freq**-11)/3`. The displayed chirp mass was wrong by a factor of about 9e8 for a 0.3 solar-mass binary at 3 mHz, and the factor depends on frequency. `Prior` and `Sky_map` use the correct exponents. The distance formula beside it is correct.

The defect affected the chirp mass shown in the plots, not matching, fusion or overlap. It was fixed in CAT-25 with owner approval. Chirp masses read from earlier interactive plots or histograms are wrong and must be recomputed.
