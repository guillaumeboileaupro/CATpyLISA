# CAT-27: amplitude limits and analytic noise of `Prior`

The owner approved both corrections on 2027-01-02. Release v0.2.0 is unchanged.

## Amplitude limits

`Prior.Amp_SNR`, `Prior.SNR_Amp` and `Visualizer.Amp_SNR` link the amplitude of a binary to its average signal-to-noise ratio. The earlier formula did not match the unit of `GBEval.noise`, which is a density in fractional frequency, and its overall scale was also wrong.

| | Formula, with x = f/f* |
| --- | --- |
| Before | ρ = (A/2) sin x √(T/S_A) |
| Now | ρ = 4.8 A x sin x √(T/(S_A (1 + 0.6 x²))) |

The derivation is in [methods](../source/methods.rst), under "Average signal-to-noise ratio".

Effect on the limits, for the same ratio and noise:

| Frequency | New limit / earlier limit |
| --- | --- |
| 1 mHz | 1.99 |
| 2 mHz | 1.00 |
| 10 mHz | 0.215 |
| 23 mHz | 0.118 |

- **Plots:** the limits for ratios of 7 and 1000 move, and so do the ratios recomputed from amplitudes in the prior histograms.
- **Flagged sources:** `check_amplitude_and_parameter_bounds` compares amplitudes with these limits, so the sources it flags near a limit can change. Only plots use these flags.
- **Unchanged:** `GBEval.compute_snr`, matching, overlap and fusion.

Plots made with v0.2.0 from real submissions must be drawn again before their limits are quoted.

## Analytic noise

`Prior.Sa`, `SX`, `SXY`, `NA` and `SA` raised `NameError`, because `pi` was not imported. They now give the same values as the methods of the same name in `SangriaAnalysis`.

## `SangriaAnalysis.SNR_Amp`

Corrected in a second change, also approved by the owner. No code of the package calls this method.

| | Formula |
| --- | --- |
| Before | ρ = (A/2) √(T sin x / SA) |
| Now | ρ = A √(6.4 T) / SA |

`SA` is an amplitude density that already contains the average response. The earlier formula took its square root and applied sin x again. Its results were too small by many orders of magnitude: 7e-10 for an amplitude of 1e-22 at 3 mHz, instead of 60. The noise is instrumental only, without the galactic foreground.

## Checks

- `tests/test_average_snr.py` compares the formula with the root mean square of 600 FastGB waveforms at 0.5, 3, 10 and 23 mHz. The limit is 8 %; the largest difference measured up to 30 mHz is 6 %.
- The same test file checks `SangriaAnalysis.SNR_Amp` against waveforms at the same frequencies and with the same limit, and against `Prior.SNR_Amp` within 2 %.
- The [prior notebook](../../notebooks/synthetic/gb_prior.ipynb) shows the comparison source by source.
- The scientific baselines pass without being regenerated.

## Limits

The formula is an average. A single source differs from it, mainly through its inclination: by a factor of about 0.56 edge-on and 1.58 face-on.
