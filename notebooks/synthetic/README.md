# Synthetic notebooks

Each notebook runs functions of CATpyLISA on synthetic data and checks the result against a known answer. No LDC dataset or team submission is used, so the figures show how the methods behave. They do not measure a real analysis.

| Notebook | Question | Functions |
| --- | --- | --- |
| [Overlap](gb_overlap.ipynb) | How fast does the overlap fall when a parameter is wrong? | `GBEval.compute_overlap`, `compute_scaled_error` |
| [Matching](gb_matching.ipynb) | Which submitted binaries match the injected ones? | `GBEval.make_match` |
| [Fusion of binaries](gb_fusion.ipynb) | Which pairs are kept, and what do the fused errors mean? | `FusionProcessor.compare_catalogs_overlap` |
| [Sky position and distance](gb_sky_and_distance.ipynb) | Where are the binaries in the Galaxy? | `SkyMap`, `MapSky`, `Prior` |
| [Amplitude and prior](gb_prior.ipynb) | Which amplitude gives a signal-to-noise ratio? | `Prior`, `GBEval.compute_snr` |
| [Gaussian mixtures](gb_gaussian_mixture.ipynb) | How many components does a posterior need? | `GMManalyse.gmm_data` |
| [Normality tests](gb_normality.ipynb) | When is a posterior normal? | `NormalTestProcessor` |
| [Fusion of black holes](mbhb_fusion.ipynb) | Which parameters identify a merger? | `MBHBCatalogProcessor` |

## Run them again

Python 3.11, with the [locked installation](../../docs/NOTEBOOK_INTERFACE.md#installation), then from the root of the repository:

```bash
pip install --require-hashes -r requirements/notebooks.txt
python tools/synthetic_notebooks.py run     # about three minutes, updates the stored outputs
python tools/synthetic_notebooks.py check
```

After a change to a notebook or to `common.py`, run it again and look at every figure before you commit. CI also executes all notebooks and refuses outputs that are older than the notebook. It does not detect outputs made old by a change in the package: run the notebooks again after such a change.
