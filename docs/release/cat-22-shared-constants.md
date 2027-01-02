# CAT-22: shared physical constants

The analysis modules take the speed of light, G, the solar mass and the parsec from GW-Constants 0.1.1, through `catpylisa.constants`. The owner approved the two numerical changes on 2027-01-02. Release v0.2.0 is unchanged.

## What changes

| Quantity | Before | Now | Effect |
| --- | --- | --- | --- |
| Solar mass in `gb/Prior.py` | 1.98847e30 kg | 1.98841e30 kg (IAU nominal GM over G) | Chirp masses of `Prior` rise by 3.0e-5 |
| Parsec in `gb/Sangria_Analysis.py`, `gb/Visualization.py`, `mbhb/mbhbeval.py`, `mbhb/visualization_mbhb.py` | 3.086e16 m | 3.0856776e16 m (IAU 2015) | Distances in metres from parsecs fall by 1.05e-4; distances in kpc, Mpc or Gpc from metres rise by 1.05e-4 |
| Speed of light, G, solar mass of the other modules | Astropy or SciPy | GW-Constants | None: identical binary values |

- **Verification binaries:** the amplitude uncertainty propagated from distances in `Sangria_Analysis` rises by about 1.05e-4.
- **MBHB, AEI catalogue:** its distances are read in metres, so they change in Mpc by 1.05e-4. Waveforms computed from them with the optional `lisabeta` change by about the same factor in amplitude. This was not run, because `lisabeta` is not public.
- **Galactic binary overlap, matching and fusion:** no solar mass or parsec enters, so nothing changes.

Arm length, observation time and noise levels remain parameters of the analysis.

## Reproducing older numbers

`catpylisa.constants.HISTORICAL` keeps the values of `Prior` in v0.2.0:

```python
from catpylisa.constants import HISTORICAL

prior.update_constants(HISTORICAL)
```

For other modules, use release v0.2.0.

## Checks

- The values equal those of Astropy, an independent implementation of the same definitions.
- The six scientific baselines pass without being regenerated, and their arrays are byte-identical before and after the change.
- `Prior` and `Sky_map` now give the same chirp mass. With `HISTORICAL`, `Prior` gives its earlier value.
- The inventory in `tests/test_constants_audit.py` fails if a physical constant is written again in a module.
- Without GW-Constants, `catpylisa.gb` and `catpylisa.mbhb` raise an `ImportError` that says what to install. There is no fallback to other values. The command line and the synthetic catalogues do not need it.

## Limits

GW-Constants is not on PyPI. It is pinned by commit and archive hash in `requirements/build-from-source.txt`. No Conda package exists. Real challenge catalogues were not rerun.
