Compute Overlap Statistics
==========================

Overview
--------
The `compute_overlap_statistics` module provides functionalities for calculating overlaps, scalar errors,
and generating detailed plots for Galactic Binaries datasets. It also supports team-wise comparisons.

Classes
-------

OverlapEvaluator
~~~~~~~~~~~~~~~~
The `OverlapEvaluator` class evaluates overlaps and scalar errors for Galactic Binaries. It supports:
- Calculations for individual sources.
- Plotting overlaps, scalar errors, and posterior distributions.
- Comparisons between teams.

**Initialization**:

.. code-block:: python

    evaluator = OverlapEvaluator(team_name="APC", workdir="/path/to/workdir", submitted_noise=True)

**Parameters**:
- `team_name` *(str)*: Name of the team (e.g., "Gee-moo", "APC", "ETH").
- `workdir` *(str)*: Path to the working directory containing all required data.
- `submitted_noise` *(bool, optional)*: If True, uses the submitted noise model. Defaults to True.

Methods
-------

compute_statistics
~~~~~~~~~~~~~~~~~~
Calculates overlaps, scalar errors, and their statistics for selected sources.

**Usage**:

.. code-block:: python

    stats, indices = evaluator.compute_statistics(sub=sub_catalog, mode="worst", num_sources=20)

**Parameters**:
- `sub` *(np.ndarray)*: Submission catalog containing detected sources.
- `mode` *(str, optional)*: Specifies whether to analyze "worst" (lowest SNR) or "best" (highest SNR) sources.
  Defaults to "worst".
- `num_sources` *(int, optional)*: Number of sources to analyze. Defaults to 20.

**Returns**:
- `dict`: Dictionary containing overlap and scalar error statistics for the selected sources.
- `np.ndarray`: Indices of the selected sources in the submission catalog.

plot_detailed_statistics_single_team
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates detailed plots for overlaps and scalar errors for a specific source.

**Usage**:

.. code-block:: python

    evaluator.plot_detailed_statistics_single_team(
        stats=stats,
        index=0,
        sub=sub_catalog,
        inj=inj_catalog,
        snr=30.5,
        output_dir="output/path"
    )

**Parameters**:
- `stats` *(dict)*: Dictionary containing overlap and scalar error statistics.
- `index` *(int)*: Index of the source being analyzed.
- `sub` *(np.ndarray)*: Submission catalog.
- `inj` *(np.ndarray)*: Injection catalog.
- `snr` *(float)*: Signal-to-noise ratio of the source.
- `output_dir` *(str)*: Directory to save the plots.

plot_posteriors
~~~~~~~~~~~~~~~
Generates corner plots for posterior distributions for a specific source.

**Usage**:

.. code-block:: python

    evaluator.plot_posteriors(
        inj=inj_catalog,
        sub=sub_catalog,
        i_sub=0,
        i_match=0,
        output_dir="output/path"
    )

**Parameters**:
- `inj` *(np.ndarray)*: Injection catalog.
- `sub` *(np.ndarray)*: Submission catalog.
- `i_sub` *(int)*: Index of the source in the submission catalog.
- `i_match` *(int)*: Index of the source in the injection catalog.
- `output_dir` *(str)*: Directory to save the plots.

plot_detailed_statistics_team_comparison
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates comparison plots for overlaps and scalar errors between two teams.

**Usage**:

.. code-block:: python

    evaluator.plot_detailed_statistics_team_comparison(
        stats=stats,
        index=0,
        output_dir="output/path",
        snr=None,
        team1="APC",
        team2="ETH"
    )

**Parameters**:
- `stats` *(dict)*: Dictionary containing overlap and scalar error statistics.
- `index` *(int)*: Index of the source being analyzed.
- `output_dir` *(str)*: Directory to save the comparison plots.
- `snr` *(float)*: Signal-to-noise ratio of the analyzed source.
- `team1` *(str)*: Name of the first team.
- `team2` *(str)*: Name of the second team.

_convert_to_dict
~~~~~~~~~~~~~~~~~
**Description**:
Converts source parameters into a standardized dictionary format for Galactic Binaries.

**Usage**:

.. code-block:: python

    standardized_dict = evaluator._convert_to_dict(source)

**Parameters**:
- `source` *(dict)*: Dictionary containing the source parameters.

**Returns**:
- `dict`: Standardized dictionary format required for Galactic Binary evaluations.

**Example**:
.. code-block:: python

    source_dict = {
        "Amplitude": 1e-23,
        "Frequency": 1.0,
        "Inclination": 0.5,
    }

    standardized = evaluator._convert_to_dict(source_dict)

get_ess
~~~~~~~~
**Description**:
Calculates the effective sample size (ESS) for each parameter in the posterior distribution.

**Usage**:

.. code-block:: python

    ess = evaluator.get_ess(pdf)

**Parameters**:
- `pdf` *(np.ndarray)*: Posterior distribution of the source.

**Returns**:
- `dict`: Dictionary containing the ESS for each parameter.

**Example**:
.. code-block:: python

    pdf = evaluator.gb_eval.get_pdf(i_sub=0, full_chain=True)
    ess = evaluator.get_ess(pdf)
    print(ess)

load_data
~~~~~~~~~~
**Description**:
Loads the data for injection and submission catalogs for the specified team.

**Usage**:

.. code-block:: python

    inj, sub = evaluator.load_data()

**Returns**:
- `np.ndarray`: Injection catalog.
- `np.ndarray`: Submission catalog.

**Example**:
.. code-block:: python

    inj_catalog, sub_catalog = evaluator.load_data()

get_sorted_indices
~~~~~~~~~~~~~~~~~~~
**Description**:
Sorts source indices based on their SNR values for "best" or "worst" sources.

**Usage**:

.. code-block:: python

    indices = evaluator.get_sorted_indices(sub=sub_catalog, mode="worst", num_sources=10)

**Parameters**:
- `sub` *(np.ndarray)*: Submission catalog containing detected sources.
- `mode` *(str, optional)*: Specifies whether to analyze "worst" (lowest SNR) or "best" (highest SNR) sources.
  Defaults to "worst".
- `num_sources` *(int, optional)*: Number of sources to analyze. Defaults to 20.

**Returns**:
- `np.ndarray`: Sorted indices of the selected sources.

**Example**:
.. code-block:: python

    indices = evaluator.get_sorted_indices(sub=sub_catalog, mode="best", num_sources=5)
    print(indices)

S2forINJ
~~~~~~~~~
Converts data from the injection catalog to a standardized dictionary format.

**Parameters**:
    - `index` (*int*): Index of the source in the injection catalog.

**Returns**:
    - *dict*: A dictionary containing the source parameters in a standardized format.

**Example**:
    .. code-block:: python

        inj_dict = evaluator.S2forINJ(5)
        print(inj_dict)
        # Output: {'Amplitude': ..., 'EclipticLatitude': ..., 'Frequency': ..., 'type': 'inj', 'snr': ...}

S2forCat
~~~~~~~~~
Converts data from the submission catalog to a standardized dictionary format.

**Parameters**:
    - `Cat` (*pd.DataFrame*): DataFrame containing the catalog of submission sources.
    - `index` (*int*): Index of the source in the catalog.

**Returns**:
    - *dict*: A dictionary containing the source parameters in a standardized format.

**Example**:
    .. code-block:: python

        cat_dict = evaluator.S2forCat(submission_catalog, 10)
        print(cat_dict)
        # Output: {'Amplitude': ..., 'EclipticLatitude': ..., 'Frequency': ..., 'type': 'Cat', 'snr': ...}

Scripts
-------

Main Script
-----------
The script `main` processes multiple teams to calculate overlaps, scalar errors, and generate detailed plots
for both "best" and "worst" sources. It also generates team-wise comparison plots.

**Workflow**:
1. Load data for injection and submission catalogs for each team.
2. Calculate overlaps and scalar errors for best and worst sources.
3. Generate:
   - Detailed overlap and scalar error plots.
   - Corner plots for posterior distributions.
   - Comparison plots for overlaps between all team configurations.
4. Save results in organized directories under `../Figures`.

**Example Script**:
.. code-block:: python

    import os
    import numpy as np
    from tqdm import tqdm
    from GalacticBinaries.compute_overlap_statistics import OverlapEvaluator
    from draw_overlap_distrib import plot_posteriors

    def main():
        workdir = "/home/gboileau/Documents/Postdoc/Data"
        base_output_dir = "../Figures"
        teams = ["Gee-moo", "APC", "ETH", "AEI", "USA"]
        modes = ["best", "worst"]

        for team in teams:
            for mode in modes:
                team_output_dir = os.path.join(base_output_dir, team, mode.capitalize())
                if not os.path.exists(team_output_dir):
                    os.makedirs(team_output_dir)

                evaluator = OverlapEvaluator(team_name=team, workdir=workdir, submitted_noise=True)
                inj, sub = evaluator.gb_eval.get_single_detection(thresh=0.0)

                stats, indices_original = evaluator.compute_statistics(sub=sub, mode=mode, num_sources=20)

                for i in tqdm(indices_original):
                    snr = sub[i]["snr"]

                    evaluator.plot_detailed_statistics_single_team(
                        stats=stats,
                        index=i,
                        sub=sub,
                        inj=inj,
                        snr=snr,
                        output_dir=team_output_dir,
                    )

                    evaluator.plot_posteriors(
                        inj=inj,
                        sub=sub,
                        i_sub=sub[i]["index"],
                        i_match=i,
                        output_dir=team_output_dir,
                    )

                    plot_posteriors(
                        i_sub=sub[i]["index"],
                        i_match=i,
                    )

        for team1 in teams:
            for team2 in teams:
                if team1 != team2:
                    comparison_dir = os.path.join(base_output_dir, f"Comparison_{team1}_vs_{team2}")
                    if not os.path.exists(comparison_dir):
                        os.makedirs(comparison_dir)

                    evaluator_team1 = OverlapEvaluator(team_name=team1, workdir=workdir, submitted_noise=True)
                    evaluator_team2 = OverlapEvaluator(team_name=team2, workdir=workdir, submitted_noise=True)

                    evaluator_team1.plot_detailed_statistics_team_comparison(
                        stats=None,
                        index=None,
                        output_dir=comparison_dir,
                        snr=None,
                        team1=team1,
                        team2=team2,
                    )

        print("Processing complete. Results saved in ../Figures.")

**Execution**:
To run the script, execute:
.. code-block:: bash

    python main.py

