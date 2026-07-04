Fusion_VGB
==========

Introduction and Context
+++++++++++++++++++++++

Purpose and Scope
+++++++++++++++++
The **Fusion_VGB** framework is designed to validate, compare, and visualize **Verification Galactic Binary (VGB)** data. These binaries represent compact stellar remnants emitting gravitational waves within the detection range of instruments like LISA (Laser Interferometer Space Antenna). 

The main goal of this framework is to compare astrophysical catalogs submitted by different research teams to a ground truth or injected catalog. The process involves detecting overlaps, cleaning redundant data, and generating visualizations for a detailed understanding of recovery rates and parameter discrepancies.

Key Concepts
++++++++++++
- **Catalog**: A collection of astrophysical data containing parameters like frequency, amplitude, inclination, and others.
- **Overlap**: The similarity between entries in two catalogs based on specified parameters (e.g., frequency, amplitude).
- **Verification Galactic Binaries (VGB)**: A subset of binaries with known physical properties used as benchmarks.
- **Fusion Process**: The method of merging, validating, and analyzing catalogs.

Workflow Overview
+++++++++++++++++
The framework follows a structured workflow:

- **Input Data**:
  - Catalogs submitted by various teams (e.g., APC, USA, ETH).
  - Injected VGB catalog (ground truth).
  
- **Processing Steps**:
  - Load raw catalog data into structured formats.
  - Detect overlaps between team catalogs and the injected VGB catalog.
  - Remove redundant or duplicate entries.
  - Generate visualizations to analyze overlaps and recovery rates.

- **Output Data**:
  - Cleaned and merged catalogs saved as CSV files.
  - Visual plots illustrating parameter distributions, recovery rates, and overlaps.


Input Data Structure
++++++++++++++++++++

The input catalogs are structured as CSV or NPZ files containing the following fields:

- **Frequency**: The gravitational wave frequency (Hz).
- **Amplitude**: Signal strength in dimensionless units.
- **Frequency Derivative**: Change in frequency over time.
- **Ecliptic Latitude**: Source location in radians.
- **Ecliptic Longitude**: Source location in radians.
- **Inclination**: Angle of the binary's orbital plane relative to the observer.
- **Polarization**: Orientation of the gravitational wave polarization.
- **Signal-to-Noise Ratio (SNR)**: Measure of signal strength relative to noise.

For example, a typical row in the CSV might look like this:


.. code-block:: text

    Frequency,Amplitude,fdot,lat,lon,iota,phi,Pol,SNR
    1e-3,1e-21,1e-18,0.5,1.0,0.7,3.14,1.57,25

Output Data Structure
+++++++++++++++++++++

The results of the fusion process are saved in organized folders. Each folder contains subdirectories for different types of output:

- **Data**: Cleaned and merged catalog CSV files.
- **Figures**: Visual plots of parameter comparisons and recovery rates.
- **Overlap**: Results of overlap calculations between catalogs.

The folder structure is as follows:

.. code-block::

    FusionVGB_Results/
    ├── Only/
    │   ├── APC_VGB/
    │   │   ├── Data/
    │   │   ├── Figures/
    │   ├── USA_VGB/
    │   └── ...
    └── Compile_plots/
        ├── Compile_vgb_Nb_candidate.png
        └── Compile_vgb_Relatif.png

Fusion Process
++++++++++++++

The fusion process includes the following steps:

Catalog Loading
---------------
- Raw data is loaded from CSV or NPZ files.
- Data is formatted into Pandas DataFrames for efficient processing.

Overlap Detection
-----------------
- The framework compares entries in two catalogs based on predefined parameters.
- Overlaps are quantified using similarity metrics.

Data Cleaning
-------------
- Duplicate entries are identified and removed.
- Cleaned data is saved to ensure consistent results.

Visualization
-------------
- Scatter plots and histograms are generated to visualize overlaps and recovery rates.
- Relative errors are plotted to assess discrepancies between catalogs.

FusionVGBProcessor
++++++++++++++++++

__init__
--------
Initializes the `FusionVGBProcessor` class with working directories and configuration parameters.

- **Parameters**:
  - `workdir` (str): Path to the working directory for data storage.
  - `src_folder` (str): Path to the directory containing source data.
  - `fusion_folder` (str): Path for saving fusion results.

- **Purpose**:
  Sets up the environment for catalog processing, overlap detection, and result visualization.

- **Returns**:
  - None.

- **Example**:
  .. code-block:: python

      fusion_vgb = FusionVGBProcessor("/data/workdir", "/data/src", "/data/fusion")


load_catalog
------------
Loads an existing catalog from a CSV file or generates a new one from `GBEval` data.

- **Parameters**:
  - `team_name` (str): Name of the team (e.g., "APC", "USA").
  - `gbeval` (GBEval): GBEval object for accessing the team’s data.
  - `filename` (str): Path to the catalog file.

- **Purpose**:
  Ensures the availability of the team's catalog for further analysis.

- **Returns**:
  - `DataFrame`: Loaded or newly generated catalog.

- **Example**:
  .. code-block:: python

      df_apc = fusion_vgb.load_catalog("APC", gbeval_apc, "APC_full.csv")
      print(f"Loaded catalog with {len(df_apc)} entries.")


process_submission
------------------
Processes a single submission and generates its catalog.

**Parameters**:
- ``gbeval`` (*GBEval*): The GBEval object corresponding to the submission.
- ``submission_name`` (*str*): The name of the submission to process (e.g., "Gee-moo").

**Returns**:
- ``pd.DataFrame``: A DataFrame containing the processed catalog for the submission.

**Description**:
This method handles the processing of a single submission. If a precomputed catalog file for the submission exists, it is loaded from disk. Otherwise, the method extracts data from the `GBEval` object, generates a catalog with relevant parameters (e.g., frequency, amplitude, SNR), and saves it as a CSV file for future use.

The processed catalog includes the following fields:
- Frequency
- Amplitude
- Frequency Derivative (fdot)
- Ecliptic Latitude (lat)
- Ecliptic Longitude (lon)
- Inclination (iota)
- Initial Phase (phi)
- Polarization (Pol)
- Signal-to-Noise Ratio (SNR)
- Associated errors for each parameter

**Example**:
.. code-block:: python

    gbeval = GBEval('Gee-moo', workdir, submitted_noise=True)
    gbeval.load_from_workspace()

    fusion_vgb = FusionVGBProcessor(workdir, src_folder, fusion_folder)
    catalog_gee = fusion_vgb.process_submission(gbeval, "Gee-moo")
    print(f"Processed catalog with {len(catalog_gee)} entries.")


_generate_catalog
-----------------
Creates a catalog from raw `GBEval` data with relevant parameters and errors.

- **Parameters**:
  - `gbeval` (GBEval): Object containing raw data for a specific team.
  - `team_name` (str): Name of the team.

- **Returns**:
  - `list`: List of dictionaries, each representing a catalog entry.

- **Example**:
  .. code-block:: python

      catalog = fusion_vgb._generate_catalog(gbeval_apc, "APC")


_format_catalog_vgb
-------------------
Formats raw VGB data into a structured DataFrame.

- **Parameters**:
  - `npz_file_vgb` (DataFrame): Raw VGB data.

- **Purpose**:
  Converts raw data into a standardized format for analysis.

- **Returns**:
  - `DataFrame`: Formatted VGB catalog.

- **Example**:
  .. code-block:: python

      formatted_vgb = fusion_vgb._format_catalog_vgb(raw_data)
      print(f"Formatted VGB catalog with {len(formatted_vgb)} entries.")


S2forVGB
--------
Retrieves specific parameters for a given entry in the VGB catalog.

- **Parameters**:
  - `index` (int): Index of the desired entry.

- **Purpose**:
  Allows quick access to a specific catalog entry.

- **Returns**:
  - `dict`: Dictionary of parameters for the specified entry.

- **Example**:
  .. code-block:: python

      vgb_entry = fusion_vgb.S2forVGB(10)
      print(vgb_entry)


latex_from_parameter_name
-------------------------
Converts a parameter name into its LaTeX representation for plots.

- **Parameters**:
  - `params_string` (str): Parameter name.

- **Returns**:
  - `str`: LaTeX representation of the parameter.

- **Example**:
  .. code-block:: python

      latex_label = fusion_vgb.latex_from_parameter_name("Frequency")
      print(f"LaTeX label: {latex_label}")



scale_params_error_rel
----------------------
Adjusts plot scales for relative error visualizations.

- **Parameters**:
  - `params` (str): Parameter name.

- **Purpose**:
  Standardizes the visualization of relative errors across parameters.


scale_params
------------
Adjusts plot scales for parameter comparisons.

- **Parameters**:
  - `params` (str): Parameter name.

- **Purpose**:
  Normalizes parameter scales for clear comparisons.

---

find_duplicates
---------------
Identifies duplicate entries in a list.

- **Parameters**:
  - `lst` (list): List of values to check.

- **Returns**:
  - `dict`: Duplicate values with their indices.

- **Example**:
  .. code-block:: python

      duplicates = fusion_vgb.find_duplicates([1, 2, 2, 3])
      print(duplicates)

---

delated_multiple
----------------
Removes duplicate entries from a merged catalog.

- **Parameters**:
  - `srcload` (str): Path to the catalog file.
  - `levelFusion` (str): Fusion level ("1_2" or "12_3").

- **Purpose**:
  Cleans merged results by removing redundant entries.

- **Example**:
  .. code-block:: python

      fusion_vgb.delated_multiple("path/to/catalog.csv", "1_2")

---

make_plot_1_2
-------------
Generates visual comparisons between two catalogs.

- **Parameters**:
  - `srcsave` (str): Directory for saving plots.
  - `catalogue_1` (list): First catalog.
  - `name_1` (str): Name of the first catalog.
  - `catalogue_2` (list): Second catalog.
  - `name_2` (str): Name of the second catalog.
  - `catalogue_1_2` (DataFrame): Merged catalog.
  - `save_string` (str): Filename for the plot.

- **Example**:
  .. code-block:: python

      fusion_vgb.make_plot_1_2("/path/to/save", cat1, "APC", cat2, "USA", merged_cat, "APC_USA")

---
check_overlap
-------------
Determines if two parameter intervals overlap.

- **Parameters**:
  - `interval1` (tuple): Center and error of the first interval (e.g., `(center1, error1)`).
  - `interval2` (tuple): Center and error of the second interval (e.g., `(center2, error2)`).

- **Purpose**:
  Used in overlap detection to determine if two entries from different catalogs represent the same source.

- **Returns**:
  - `bool`: True if the intervals overlap, False otherwise.

- **Example**:
  .. code-block:: python

      overlap = fusion_vgb.check_overlap((1.0, 0.05), (1.02, 0.03))
      print(f"Intervals overlap: {overlap}")


compare_catalogs_overlap
------------------------
Compares two catalogs and detects overlapping entries based on specified parameters.

- **Parameters**:
  - `catalogue_1` (list): First catalog for comparison.
  - `name_1` (str): Name of the first catalog.
  - `gbeval_1` (GBEval): GBEval object containing metadata for the first catalog.
  - `catalogue_2` (list): Second catalog for comparison.
  - `name_2` (str): Name of the second catalog.
  - `gbeval_2` (GBEval): GBEval object containing metadata for the second catalog.
  - `Params_set` (list): List of parameters used for comparison (e.g., `["Frequency", "Amplitude"]`).
  - `Nb_std` (float): Number of standard deviations used as a threshold for overlap detection.
  - `save_name` (str): Directory name where results are saved.

- **Purpose**:
  Detects and records overlapping entries in two catalogs, saving the results as a CSV file.

- **Returns**:
  - None.

- **Example**:
  .. code-block:: python

      fusion_vgb.compare_catalogs_overlap(
          catalogue_1, "APC", gbeval_1,
          catalogue_2, "USA", gbeval_2,
          ["Frequency", "Amplitude"], 2.0, "Overlap_Results")


compare_catalogs_overlap_Only
-----------------------------
A specialized version of `compare_catalogs_overlap` for comparing VGB catalogs with additional SNR filtering.

- **Parameters**:
  - Same as `compare_catalogs_overlap` with an additional:
  - `snrthresh` (float): Minimum Signal-to-Noise Ratio for considering entries.

- **Purpose**:
  Filters entries based on SNR before detecting overlaps.

- **Returns**:
  - None.

- **Example**:
  .. code-block:: python

      fusion_vgb.compare_catalogs_overlap_Only(
          catalogue_1, "APC", gbeval_1,
          catalogue_2, "USA", gbeval_2,
          ["Frequency", "Amplitude"], 2.0, "Filtered_Results", snrthresh=8.0)

generate_vgb_plots
------------------
Generates and saves multiple visualizations for VGB catalog analysis.

- **Parameters**:
  - `Nb_binaries_vgb` (ndarray): Array containing the number of binaries detected.
  - `Only_value_vgb` (ndarray): Array of binary counts without SNR threshold.
  - `Only_value_vgb_SNR` (ndarray): Array of binary counts with SNR threshold.
  - `X_tick` (list): Labels for x-axis representing parameter sets.
  - `Max_candidate_vgb` (list): Maximum number of candidates for each subplot.
  - `Name_subplot_vgb` (list): Titles for each subplot.
  - `output_folder` (str): Directory for saving the generated plots.

- **Purpose**:
  Visualizes recovery rates and overlaps between catalogs.

- **Returns**:
  - None.

- **Example**:
  .. code-block:: python

      fusion_vgb.generate_vgb_plots(
          Nb_binaries_vgb, Only_value_vgb, Only_value_vgb_SNR,
          X_tick, [36, 36, 36, 36, 36],
          ["APC vs VGB", "USA vs VGB", "ETH vs VGB"],
          "/path/to/output")

main_fusion_vgb.py
++++++++++++++++++

Overview
--------
The `main_fusion_vgb.py` script orchestrates the analysis of **Verification Galactic Binary (VGB)** catalogs by comparing team submissions with the VGB ground truth. This script integrates with the `FusionVGBProcessor` class to perform the following tasks:

- Loading and formatting catalogs.
- Detecting overlaps between team and VGB catalogs.
- Cleaning duplicate entries.
- Generating visualizations to analyze recovery rates and overlaps.

Workflow
--------
 - Initialization: Sets up the working environment, directories, and the `FusionVGBProcessor` instance.

 - Loading Catalogs: Reads team and VGB catalogs from CSV files and formats them into Pandas DataFrames.

 - Overlap Detection: Compares team catalogs against the VGB catalog to detect overlapping entries based on specific parameters.

 - Data Cleaning: Removes redundant entries from merged results to ensure data consistency.

 - Visualization: Generates plots to visualize overlaps, parameter distributions, and recovery rates.


Code Walkthrough
+++++++++++++++


Initialization
--------------

Sets up the working directories and initializes the `FusionVGBProcessor`.

.. code-block:: python

    from GalacticBinaries.FusionVGBProcessor import FusionVGBProcessor
    from GalacticBinaries.gbeval import GBEval
    import os
    import pandas as pd

    workdir = "/home/gboileau/Documents/Postdoc/Data"
    src_folder = os.path.join(workdir, "Figures")
    fusion_folder = os.path.join(src_folder, "Mean_FusionL3_Me_Injection")
    fusion_vgb = FusionVGBProcessor(workdir, src_folder, fusion_folder)

    output_folder = f"{SrcFolder}{Fusion_Folder}/Compile_plots"
    os.makedirs(output_folder, exist_ok=True)

Loading Catalogs
----------------
Loads catalogs for VGB and various teams (e.g., AEI, APC, USA).

.. code-block:: python

    gb_aei = GBEval('erebor', workdir, submitted_noise=True)
    gb_apc = GBEval('apc-l2it', workdir, submitted_noise=True)
    gb_eth = GBEval('eth', workdir, submitted_noise=True)
    gb_usa = GBEval('msfc-montana', workdir, submitted_noise=True)
    gb_gee = GBEval('Gee-moo', workdir, submitted_noise=True)

    catalogue_vgb = fusion_vgb.load_catalog_vgb("DATA_error_from_posterior/VGB_full.csv")
    catalogue_aei = fusion_vgb.load_catalog_vgb("DATA_error_from_posterior/AEI_full.csv")
    catalogue_apc = fusion_vgb.load_catalog_vgb("DATA_error_from_posterior/APC_full.csv")
    catalogue_eth = fusion_vgb.load_catalog_vgb("DATA_error_from_posterior/ETH_full.csv")
    catalogue_usa = fusion_vgb.load_catalog_vgb("DATA_error_from_posterior/USA_full.csv")
    catalogue_gee = fusion_vgb.load_catalog_vgb("DATA_error_from_posterior/GEE_full.csv")

Overlap Detection
-----------------
Performs overlap detection for different team and VGB catalogs.

.. code-block:: python

    for nstd in Nb_std:
        output_path = os.path.join(fusion_folder, f'{nstd}STD')
        os.makedirs(output_path, exist_ok=True)

    Params_sets = [
        ['Frequency'],
        ['Frequency', 'Amplitude'],
        ['Frequency', 'lat', 'lon'],
        ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota']
    ]

Data Cleaning
-------------
Cleans merged results by removing duplicate entries.

.. code-block:: python

    for folder in Folders:
        base_path = os.path.join(SrcFolder, 'FusionL3_Me_Injection', 'Only', folder)
        if not os.path.exists(base_path):
            os.makedirs(base_path)
        for subfolder in SubFolder:
            subfolder_path = os.path.join(base_path, subfolder)
            if not os.path.exists(subfolder_path):
                os.makedirs(subfolder_path)

Visualization
-------------
Generates and saves recovery and overlap plots.

.. code-block:: python

    fusion_vgb.generate_vgb_plots(
        Nb_binaries_vgb=Nb_binaries_vgb,
        Only_value_vgb=Only_value_vgb,
        Only_value_vgb_SNR=Only_value_vgb_SNR,
        X_tick=X_tick,
        Max_candidate_vgb=Max_candidate_vgb,
        Name_subplot_vgb=Name_subplot_vgb,
        output_folder=output_folder
    )

Conclusion
++++++++++

The `main_fusion_vgb.py` script automates the comparison and visualization of VGB catalogs, offering a comprehensive toolset for astrophysical data analysis. Its modular design allows seamless integration with the `FusionVGBProcessor` class.



