Workflow Prerequisites
======================

This page documents the workflow prerequisite rules enforced by ``python main.py run ... --preflight-only`` and ``python main.py doctor``.

Legend
------

- ``required``: missing items block execution
- ``optional``: missing items are reported but do not block execution
- output directories created by the scripts themselves are not treated as blocking inputs

Galactic Binaries
-----------------

+--------------------+-----------------------------------------------------------------------+-----------------------------+--------------------------------------------------------------+
| Workflow           | Required                                                              | Optional                    | Justification                                                |
+====================+=======================================================================+=============================+==============================================================+
| ``gb-fusion``      | ``APC_full.csv``, ``USA_full.csv``, ``ETH_full.csv``,                 | none                        | ``main_fusion.py`` loads all team catalogs and the injection |
|                    | ``AEI_full.csv``, ``GEE_full.csv``, ``Full_SNR_reduce.csv``           |                             | reduction catalog                                            |
+--------------------+-----------------------------------------------------------------------+-----------------------------+--------------------------------------------------------------+
| ``gb-fusion-vgb``  | ``APC_full.csv``, ``USA_full.csv``, ``ETH_full.csv``,                 | ``Figures/FusionVGB/``      | ``main_fusion_vgb.py`` loads every team submission plus the  |
|                    | ``AEI_full.csv``, ``GEE_full.csv``, ``VGB_full.csv``                  |                             | VGB catalog                                                  |
+--------------------+-----------------------------------------------------------------------+-----------------------------+--------------------------------------------------------------+
| ``gb-visualization``| ``APC_full.csv``, ``USA_full.csv``, ``ETH_full.csv``,                | ``VGB_full.csv``            | ``main_visualization.py`` instantiates all team evaluators   |
|                    | ``AEI_full.csv``, ``GEE_full.csv``                                    |                             | and uses posterior CSV inputs directly                       |
+--------------------+-----------------------------------------------------------------------+-----------------------------+--------------------------------------------------------------+
| ``gb-check-vgb``   | ``APC_full.csv``, ``USA_full.csv``, ``ETH_full.csv``,                 | ``Figures/FusionVGB/``      | ``main_Check_VGB.py`` reads all team CSVs and the Sangria    |
|                    | ``AEI_full.csv``, ``GEE_full.csv``, ``LDC2_sangria_training_v2.h5``   |                             | HDF5 file                                                    |
+--------------------+-----------------------------------------------------------------------+-----------------------------+--------------------------------------------------------------+
| ``gb-convergence`` | ``APC_full.csv``, ``USA_full.csv``, ``ETH_full.csv``,                 | none                        | ``main_convergence.py`` loads each team dataset explicitly   |
|                    | ``AEI_full.csv``, ``GEE_full.csv``                                    |                             |                                                              |
+--------------------+-----------------------------------------------------------------------+-----------------------------+--------------------------------------------------------------+
| ``gb-gmm``         | ``APC_full.csv``                                                      | none                        | ``main_gmm.py`` currently only activates the APC branch      |
+--------------------+-----------------------------------------------------------------------+-----------------------------+--------------------------------------------------------------+
| ``gb-map-sky``     | ``APC_full.csv``, ``USA_full.csv``, ``ETH_full.csv``,                 | none                        | ``main_map_sky.py`` builds a ``csv_data`` mapping from all   |
|                    | ``AEI_full.csv``, ``GEE_full.csv``                                    |                             | five team files                                              |
+--------------------+-----------------------------------------------------------------------+-----------------------------+--------------------------------------------------------------+
| ``gb-normal-test`` | ``APC_full.csv``, ``USA_full.csv``, ``ETH_full.csv``,                 | ``GEE_full.csv``            | ``main_normal_test.py`` uses APC/USA/ETH/AEI tables in       |
|                    | ``AEI_full.csv``, ``INJ_full.csv``                                    |                             | downstream plots and reads ``INJ_full.csv``                  |
+--------------------+-----------------------------------------------------------------------+-----------------------------+--------------------------------------------------------------+
| ``gb-posterior``   | ``APC_full.csv``, ``USA_full.csv``, ``ETH_full.csv``,                 | none                        | ``main_posterior.py`` reads all submission CSVs plus reduced |
|                    | ``AEI_full.csv``, ``GEE_full.csv``, ``IGB_SNR_7.csv``,                |                             | injection products                                           |
|                    | ``DGB_SNR_7.csv``, ``Injection/snrmin.npz``                           |                             |                                                              |
+--------------------+-----------------------------------------------------------------------+-----------------------------+--------------------------------------------------------------+
| ``gb-residual``    | ``LDC2_sangria_training_v2.h5``                                       | none                        | ``main_residual.py`` reads the Sangria HDF5 file directly    |
+--------------------+-----------------------------------------------------------------------+-----------------------------+--------------------------------------------------------------+
| ``gb-sangria-analysis`` | ``LDC2_sangria_training_v2.h5``, ``VGB_full.csv``,               | none                        | ``main_Sangria_Analysis.py`` uses the HDF5 dataset and all   |
|                    | ``IGB_SNR_reduce.csv``, ``DGB_SNR_reduce.csv``                        |                             | three reduced catalogs                                       |
+--------------------+-----------------------------------------------------------------------+-----------------------------+--------------------------------------------------------------+

Massive Black Hole Binaries
---------------------------

+------------------------+-----------------------------------------------+----------+-------------------------------------------------------------------+
| Workflow               | Required                                      | Optional | Justification                                                     |
+========================+===============================================+==========+===================================================================+
| ``mbhb-catalog``       | ``DATA_error_from_posterior/``                | none     | ``main_mbhb_catalog.py`` writes generated catalog products there  |
+------------------------+-----------------------------------------------+----------+-------------------------------------------------------------------+
| ``mbhb-fusion``        | ``Figures/``                                  | none     | ``main_mbhb_fusion.py`` creates its own ``FusionMBHB`` tree and   |
|                        |                                               |          | does not read ``LDC2_sangria_training_v2.h5`` directly            |
+------------------------+-----------------------------------------------+----------+-------------------------------------------------------------------+
| ``mbhb-visualization`` | ``Figures/``, ``LDC2_sangria_training_v2.h5`` | none     | ``main_visualization_mbhb.py`` instantiates ``VisualizationMBHB`` |
|                        |                                               |          | with the Sangria file and a figures directory                     |
+------------------------+-----------------------------------------------+----------+-------------------------------------------------------------------+

Notes
-----

- The rules are intentionally conservative when a script uses ``pd.read_csv(...)`` or ``np.load(...)`` directly.
- Some historical scripts still rely on downstream workspace content loaded by ``GBEval`` or ``MBHBEval``; those implicit dependencies are not fully introspected yet.
- The current rules match the explicit file accesses observed in the entrypoint scripts, not every transitive dependency hidden deeper in the analysis classes.
