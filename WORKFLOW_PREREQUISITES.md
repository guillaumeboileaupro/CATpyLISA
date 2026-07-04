# Workflow Prerequisites

This file documents the workflow prerequisite rules currently enforced by `python main.py run ... --preflight-only` and `python main.py doctor`.

Legend:

- `required`: missing items block execution
- `optional`: missing items are reported but do not block execution
- output directories created by the scripts themselves are not treated as blocking inputs

## Galactic Binaries

| Workflow | Required | Optional | Justification |
| --- | --- | --- | --- |
| `gb-fusion` | `DATA_error_from_posterior/APC_full.csv`, `USA_full.csv`, `ETH_full.csv`, `AEI_full.csv`, `GEE_full.csv`, `Full_SNR_reduce.csv` | none | [main_fusion.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/GalacticBinaries/main_fusion.py) loads all team catalogs and the injection reduction catalog |
| `gb-fusion-vgb` | `DATA_error_from_posterior/APC_full.csv`, `USA_full.csv`, `ETH_full.csv`, `AEI_full.csv`, `GEE_full.csv`, `VGB_full.csv` | `Figures/FusionVGB/` | [main_fusion_vgb.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/GalacticBinaries/main_fusion_vgb.py) loads every team submission plus the VGB catalog; output folders are created on demand |
| `gb-visualization` | `DATA_error_from_posterior/APC_full.csv`, `USA_full.csv`, `ETH_full.csv`, `AEI_full.csv`, `GEE_full.csv` | `DATA_error_from_posterior/VGB_full.csv` | [main_visualization.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/GalacticBinaries/main_visualization.py) instantiates all team evaluators and uses the posterior CSV inputs directly |
| `gb-check-vgb` | `DATA_error_from_posterior/APC_full.csv`, `USA_full.csv`, `ETH_full.csv`, `AEI_full.csv`, `GEE_full.csv`, `LDC2_sangria_training_v2.h5` | `Figures/FusionVGB/` | [main_Check_VGB.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/GalacticBinaries/main_Check_VGB.py) reads all team CSVs and the Sangria HDF5 file; fusion outputs are reused when present |
| `gb-convergence` | `DATA_error_from_posterior/APC_full.csv`, `USA_full.csv`, `ETH_full.csv`, `AEI_full.csv`, `GEE_full.csv` | none | [main_convergence.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/GalacticBinaries/main_convergence.py) loads each team dataset explicitly |
| `gb-gmm` | `DATA_error_from_posterior/APC_full.csv` | none | [main_gmm.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/GalacticBinaries/main_gmm.py) currently only activates the APC branch; the other teams are commented out |
| `gb-map-sky` | `DATA_error_from_posterior/APC_full.csv`, `USA_full.csv`, `ETH_full.csv`, `AEI_full.csv`, `GEE_full.csv` | none | [main_map_sky.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/GalacticBinaries/main_map_sky.py) builds a `csv_data` mapping from all five team files |
| `gb-normal-test` | `DATA_error_from_posterior/APC_full.csv`, `USA_full.csv`, `ETH_full.csv`, `AEI_full.csv`, `INJ_full.csv` | `DATA_error_from_posterior/GEE_full.csv` | [main_normal_test.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/GalacticBinaries/main_normal_test.py) uses APC/USA/ETH/AEI tables in downstream plots and reads `INJ_full.csv`; GEE is initialized but not consumed in the dataframe loop |
| `gb-posterior` | `DATA_error_from_posterior/APC_full.csv`, `USA_full.csv`, `ETH_full.csv`, `AEI_full.csv`, `GEE_full.csv`, `IGB_SNR_7.csv`, `DGB_SNR_7.csv`, `Injection/snrmin.npz` | none | [main_posterior.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/GalacticBinaries/main_posterior.py) reads all submission CSVs plus reduced injection products |
| `gb-residual` | `LDC2_sangria_training_v2.h5` | none | [main_residual.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/GalacticBinaries/main_residual.py) reads the Sangria HDF5 file directly |
| `gb-sangria-analysis` | `LDC2_sangria_training_v2.h5`, `DATA_error_from_posterior/VGB_full.csv`, `IGB_SNR_reduce.csv`, `DGB_SNR_reduce.csv` | none | [main_Sangria_Analysis.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/GalacticBinaries/main_Sangria_Analysis.py) uses the HDF5 dataset and all three reduced catalogs |

## Massive Black Hole Binaries

| Workflow | Required | Optional | Justification |
| --- | --- | --- | --- |
| `mbhb-catalog` | `DATA_error_from_posterior/` | none | [main_mbhb_catalog.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/MassiveBinariesBlackHoles/main_mbhb_catalog.py) writes generated catalog products into that directory |
| `mbhb-fusion` | `Figures/` | none | [main_mbhb_fusion.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/MassiveBinariesBlackHoles/main_mbhb_fusion.py) creates its own `Figures/FusionMBHB/...` tree and does not read `LDC2_sangria_training_v2.h5` directly |
| `mbhb-visualization` | `Figures/`, `LDC2_sangria_training_v2.h5` | none | [main_visualization_mbhb.py](/home/gboileau/Documents/Postdoc/lisa_l3_tools/MassiveBinariesBlackHoles/main_visualization_mbhb.py) instantiates `VisualizationMBHB` with the Sangria file and a figures directory |

## Notes

- The rules are intentionally conservative when a script uses `pd.read_csv(...)` or `np.load(...)` directly.
- Some historical scripts still rely on downstream workspace content loaded by `GBEval` or `MBHBEval`; those implicit dependencies are not fully introspected yet.
- The current rules match the explicit file accesses observed in the entrypoint scripts, not every transitive dependency hidden deeper in the analysis classes.
