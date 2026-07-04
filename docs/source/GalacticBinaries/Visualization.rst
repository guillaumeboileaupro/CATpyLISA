Visualization Documentation
===========================

Introduction and Context
++++++++++++++++++++++++

Purpose and Scope
-----------------
The **Visualizer** framework is designed to load, process, and visualize data related to **Verification Galactic Binary (VGB)** and their recovery across different research teams. The visualizations help analyze parameter distributions, signal-to-noise ratios (SNR), and overlaps between detected and injected data.

The main goal of this framework is to generate various plots that aid in understanding the accuracy and efficiency of detections across different catalogs.

Key Concepts
------------

 **Injected Data**: Reference dataset used to compare the performance of different teams.
 **VGB Catalog**: Known sources with well-defined parameters used as a benchmark.
 **Amplitude and Frequency Bounds**: Predefined limits for expected values in astrophysical data.
 **Visualization Methods**: Various plots generated to analyze and compare results.

Workflow Overview
-----------------
The framework follows a structured workflow:

 **Input Data**:
  * Injected astrophysical data stored in `.npz` format.
  * Catalogs submitted by different teams (e.g., APC, USA, ETH).
  * Verification Galactic Binary (VGB) dataset.

 **Processing Steps**:
  - Load raw data and format it into structured Pandas DataFrames.
  - Compute frequency derivatives and other necessary transformations.
  - Generate various plots such as histograms, scatter plots, and SNR analysis.

 **Output Data**:
  - Figures stored in the designated output folder.
  - Interactive Bokeh visualizations for amplitude recoveries.

---

Input Data Structure
++++++++++++++++++++
The input data files are stored in `.npz` or `.h5` formats, containing key astrophysical parameters:

 - **Frequency**: The gravitational wave frequency (Hz).
 - **Amplitude**: Signal strength in dimensionless units.
 - **Frequency Derivative (fdot)**: Change in frequency over time.
 - **Ecliptic Latitude and Longitude**: Source location in radians.
 - **Inclination**: Angle of the binary’s orbital plane relative to the observer.
 - **Polarization**: Orientation of the gravitational wave polarization.
 - **Signal-to-Noise Ratio (SNR)**: Measure of signal strength relative to noise.

For example, a typical `.npz` file may contain:

.. code-block:: text

    Frequency, Amplitude, fdot, lat, lon, iota, phi, Pol, SNR
    1e-3, 1e-21, 1e-18, 0.5, 1.0, 0.7, 3.14, 1.57, 25

Output Data Structure
+++++++++++++++++++++
The output visualizations are saved in structured folders under `Figures/Visualization`. The directory structure is as follows:

.. code-block::

    Visualization_Results/
    ├── Histograms/
    │   ├── MassChirp_Histogram.png
    │   ├── SNR_Histogram.png
    ├── ScatterPlots/
    │   ├── Fdot_vs_Frequency.png
    │   ├── Amplitude_vs_Frequency.png
    ├── OverlapAnalysis/
    │   ├── SNR_Overlap.png
    │   ├── Comparison_Histogram.png
    └── Interactive/
        ├── SNR_vs_Frequency.html
        ├── Amplitude_Recoveries.html

---

Visualization Process
+++++++++++++++++++++

Data Loading
------------

  - Injected data and VGB catalogs are loaded from `.npz` and `.h5` files.
  - Team submissions are processed using `GBEval` instances.

Plot Generation
---------------

 - Scatter plots and histograms are created to visualize data distributions.
 - SNR vs Frequency plots are generated using Bokeh for interactive exploration.
 - Comparison plots show differences between injected and recovered values.

---

Visualizer Class
++++++++++++++++

__init__
--------

Initializes the `Visualizer` class with paths to data sources and output directories.

 **Parameters**:
  - `workdir` (*str*): Path to the working directory where outputs and figures will be saved.
  - `src_data` (*str*): Directory containing the input data files.

 **Purpose**:
  Sets up the environment for handling injected data, VGB catalogs, and team submissions.

 **Returns**:
  - None.

 **Example**:
  .. code-block:: python

      visualizer = Visualizer("/data/workdir", "/data/src")

colorsub
--------
Assigns a color to a given submission team.

 **Parameters**:
  `namesub` (*str*): Name of the team (e.g., "APC", "USA", "ETH", "AEI", "GEE").

 **Returns**:
   `str`: The color code associated with the team.

 **Example**:
 
  .. code-block:: python

      color_apc = visualizer.colorsub("APC")
      print(color_apc)  # Output: 'b'

load_injected_data
------------------
Loads and processes injected astrophysical data from an `.npz` file.

 **Parameters**:
  - `filename` (*str*): Name of the injected data file (relative to `workdir`).

 **Returns**:
  - `pandas.DataFrame`: Preprocessed injected data containing logarithmic values of parameters.

 **Purpose**:
  This function extracts key astrophysical parameters from the injected dataset and applies logarithmic transformations where necessary.

 **Example**:
  .. code-block:: python

      injected_data = visualizer.load_injected_data("injected_data.npz")
      print(injected_data.head())

load_injection_reduce
---------------------
Loads and processes reduced injection data from a CSV file.

 **Returns**:
  - `pandas.DataFrame`: DataFrame containing processed injection data.

 **Purpose**:
  This function loads injection data from a reduced dataset, extracts key parameters, and formats them into a structured table.

 **Example**:
  .. code-block:: python

      reduced_data = visualizer.load_injection_reduce()
      print(reduced_data.head())

load_vgb_catalog
----------------
Loads and processes the Verification Galactic Binary (VGB) catalog from an `.h5` file.

 **Parameters**:
  - `filename` (*str*): Name of the VGB catalog file.

 **Returns**:
  - `pandas.DataFrame`: Processed VGB data with extracted parameters.

 **Purpose**:
  This function extracts astrophysical parameters from the `.h5` dataset, calculates derived quantities like chirp mass and amplitude errors, and formats the data into a DataFrame.

 **Example**:
  .. code-block:: python

      vgb_data = visualizer.load_vgb_catalog("LDC2_sangria_training_v2.h5")
      print(vgb_data.head())

calculate_fdot_bounds
----------------------
Calculates the lower and upper bounds for `fdot` (frequency derivative) for a specific team.

 **Parameters**:
  - `team_name` (*str*): Name of the team (e.g., "APC", "USA", "ETH", "AEI", "GEE").
  - `frequencies` (*numpy.ndarray*): Array of frequency values.

 **Returns**: `dict`: A dictionary containing:
    
    - `'fdot_Lowerbound'` (*numpy.ndarray*): Lower bound values for `fdot`.
    - `'fdot_Upperbound'` (*numpy.ndarray*): Upper bound values for `fdot`.
    - `'C_fdot_Lower_latex'` (*str*): LaTeX representation of the lower bound constant.
    - `'C_fdot_Upper_latex'` (*str*): LaTeX representation of the upper bound constant.

 **Purpose**:
  This function computes theoretical frequency derivative bounds based on team-specific constants.

 **Example**:
  .. code-block:: python

      fdot_bounds = visualizer.calculate_fdot_bounds("APC", np.logspace(-4, -1, 100))
      print(fdot_bounds['fdot_Lowerbound'])

Amp_SNR
-------
Computes the amplitude required to achieve a given signal-to-noise ratio (SNR).

 **Parameters**:
  - `SNR` (*float*): Desired signal-to-noise ratio.
  - `f0` (*float*): Signal frequency in Hz.
  - `S_A` (*float*): Noise spectral density in Hz\ :sup:`-1`.
  - `Tobs` (*float*, default=1 year): Observation time in seconds.

 **Returns**:
  - `float`: Amplitude corresponding to the given SNR.

 **Purpose**:
  This function calculates the amplitude needed to reach a target SNR based on noise levels and observation time.

 **Example**:
  .. code-block:: python

      amplitude = visualizer.Amp_SNR(10, 1e-3, 1e-22)
      print(amplitude)
      
plot_fdot_vs_frequency
----------------------
Generates and saves a plot of `fdot` vs frequency.

 **Parameters**:
  - `GB` (*list*): List of `GBEval` instances containing sub-catalog data.
  - `frequencies` (*numpy.ndarray*): Array of frequency values for plotting.
  - `fdot_bounds` (*dict*): Dictionary containing lower and upper `fdot` bounds for each team.
  - `linthresh` (*float*): Threshold value for the symlog scale on the Y-axis.
  - `subdir_name` (*str*): Subdirectory where the plot will be saved.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function visualizes frequency derivatives against frequency, comparing team-submitted catalogs with injected data.

 **Example**:
  .. code-block:: python

      visualizer.plot_fdot_vs_frequency(GBs, frequencies, fdot_bounds, 1e-21, "plots")

plot_symlog_fdot_vs_frequency
-----------------------------
Generates a symlog-scale plot of `fdot` vs frequency.

 **Parameters**:
  - Same as `plot_fdot_vs_frequency`.

 **Returns**:
  - None.

 **Purpose**:
  This function plots `fdot` vs frequency with a symmetrical logarithmic scale on the Y-axis.

 **Example**:
  .. code-block:: python

      visualizer.plot_symlog_fdot_vs_frequency(GBs, frequencies, fdot_bounds, 1e-21, "plots")

plot_fdot_with_vgb
------------------
Generates a plot of `fdot` vs frequency, including the VGB catalog and injected data.

 **Parameters**:
  - `frequencies` (*numpy.ndarray*): Array of frequency values.
  - `fdot_bounds` (*dict*): Dictionary of lower and upper `fdot` bounds.
  - `GBs` (*list*): List of `GBEval` instances representing different teams.
  - `output_path` (*str*): Path to save the generated plot.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function compares `fdot` vs frequency for the injected data, VGB sources, and team submissions.

 **Example**:
  .. code-block:: python

      visualizer.plot_fdot_with_vgb(frequencies, fdot_bounds, GBs, "Figures/Fdot_vs_Frequency_VGB.png")

plot_amplitude_vs_frequency
---------------------------
Generates and saves a plot of amplitude vs frequency.

 **Parameters**:
  - `frequencies` (*numpy.ndarray*): Array of frequency values.
  - `A_Lowerbounds` (*dict*): Dictionary of lower amplitude bounds for each submission.
  - `A_Upperbounds` (*dict*): Dictionary of upper amplitude bounds for each submission.
  - `GBs` (*list*): List of `GBEval` instances representing different teams.
  - `output_path` (*str*): Path to save the generated plot.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function compares amplitude recoveries against frequency for different submissions.

 **Example**:
  .. code-block:: python

      visualizer.plot_amplitude_vs_frequency(frequencies, A_Lowerbounds, A_Upperbounds, GBs, "Figures/Amplitude_vs_Frequency.png")

plot_amplitude_with_VGB
-----------------------
Generates and saves a plot of amplitude vs frequency, including injected data and VGB sources.

 **Parameters**:
  - Same as `plot_amplitude_vs_frequency`.

 **Returns**:
  - None.

 **Purpose**:
  This function overlays injected data and verification binaries for a comparative visualization of amplitude recoveries.

 **Example**:
  .. code-block:: python

      visualizer.plot_amplitude_with_VGB(frequencies, A_Lowerbounds, A_Upperbounds, GBs, "Figures/Amplitude_vs_Frequency_VGB.png")

plot_beta_vs_frequency
----------------------
Generates and saves a plot of ecliptic longitude (`sin(Beta)`) vs frequency.

 **Parameters**:
  - `frequencies` (*numpy.ndarray*): Array of frequency values.
  - `beta_Lowerbounds` (*dict*): Dictionary of lower `Beta` bounds for each submission.
  - `beta_Upperbounds` (*dict*): Dictionary of upper `Beta` bounds for each submission.
  - `GBs` (*list*): List of `GBEval` instances representing different teams.
  - `output_path` (*str*): Path to save the generated plot.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function visualizes the distribution of ecliptic longitudes across different submissions.

 **Example**:
  .. code-block:: python

      visualizer.plot_beta_vs_frequency(frequencies, beta_Lowerbounds, beta_Upperbounds, GBs, "Figures/Beta_vs_Frequency.png")

plot_beta_with_VGB
------------------
Generates and saves a plot of ecliptic longitude (`sin(Beta)`) vs frequency, including VGB sources.

 **Parameters**:
  - Same as `plot_beta_vs_frequency`.

 **Returns**:
  - None.

 **Purpose**:
  This function overlays VGB sources to analyze positional discrepancies between teams.

 **Example**:
  .. code-block:: python

      visualizer.plot_beta_with_VGB(frequencies, beta_Lowerbounds, beta_Upperbounds, GBs, "Figures/Beta_vs_Frequency_VGB.png")

plot_lambda_vs_frequency
------------------------
Generates and saves a plot of ecliptic latitude (`λ`) vs frequency.

 **Parameters**:
  - `frequencies` (*numpy.ndarray*): Array of frequency values.
  - `lambda_Lowerbounds` (*dict*): Dictionary of lower `λ` bounds for each submission.
  - `lambda_Upperbounds` (*dict*): Dictionary of upper `λ` bounds for each submission.
  - `lambda_Lowerbounds2` (*dict*): Alternative lower bounds (π/2-based).
  - `lambda_Upperbounds2` (*dict*): Alternative upper bounds (π/2-based).
  - `GBs` (*list*): List of `GBEval` instances representing different teams.
  - `output_path` (*str*): Path to save the generated plot.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function visualizes the latitude distribution of different submissions.

 **Example**:
  .. code-block:: python

      visualizer.plot_lambda_vs_frequency(frequencies, lambda_Lowerbounds, lambda_Upperbounds, lambda_Lowerbounds2, lambda_Upperbounds2, GBs, "Figures/Lambda_vs_Frequency.png")

plot_lambda_with_VGB
--------------------
Generates and saves a plot of ecliptic latitude (`λ`) vs frequency, including VGB sources.

 **Parameters**:
  - Same as `plot_lambda_vs_frequency`.

 **Returns**:
  - None.

 **Purpose**:
  This function overlays VGB data to analyze positional accuracy.

 **Example**:
  .. code-block:: python

      visualizer.plot_lambda_with_VGB(frequencies, lambda_Lowerbounds, lambda_Upperbounds, lambda_Lowerbounds2, lambda_Upperbounds2, GBs, "Figures/Lambda_vs_Frequency_VGB.png")

plot_psi_vs_frequency
---------------------
Generates and saves a plot of polarization (`ψ`) vs frequency.

 **Parameters**:
  - `frequencies` (*numpy.ndarray*): Array of frequency values.
  - `psi_Lowerbounds` (*dict*): Dictionary of lower `ψ` bounds for each submission.
  - `psi_Upperbounds` (*dict*): Dictionary of upper `ψ` bounds for each submission.
  - `GBs` (*list*): List of `GBEval` instances representing different teams.
  - `output_path` (*str*): Path to save the generated plot.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function visualizes the distribution of polarization angles across submissions.

 **Example**:
  .. code-block:: python

      visualizer.plot_psi_vs_frequency(frequencies, psi_Lowerbounds, psi_Upperbounds, GBs, "Figures/Psi_vs_Frequency.png")

plot_psi_with_VGB
-----------------
Generates and saves a plot of polarization (`ψ`) vs frequency, including VGB sources.

 **Parameters**:
  - Same as `plot_psi_vs_frequency`.

 **Returns**:
  - None.

 **Purpose**:
  This function overlays VGB polarization data for comparative analysis.

 **Example**:
  .. code-block:: python

      visualizer.plot_psi_with_VGB(frequencies, psi_Lowerbounds, psi_Upperbounds, GBs, "Figures/Psi_vs_Frequency_VGB.png")

plot_phi_vs_frequency
---------------------
Generates and saves a plot of initial phase (`φ₀`) vs frequency.

 **Parameters**:
  - `frequencies` (*numpy.ndarray*): Array of frequency values.
  - `phi_Lowerbounds` (*dict*): Dictionary of lower `φ₀` bounds for each submission.
  - `phi_Upperbounds` (*dict*): Dictionary of upper `φ₀` bounds for each submission.
  - `GBs` (*list*): List of `GBEval` instances representing different teams.
  - `output_path` (*str*): Path to save the generated plot.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function visualizes the distribution of the initial phase (`φ₀`) across submissions.

 **Example**:
  .. code-block:: python

      visualizer.plot_phi_vs_frequency(frequencies, phi_Lowerbounds, phi_Upperbounds, GBs, "Figures/Phi_vs_Frequency.png")

plot_phi_with_VGB
-----------------
Generates and saves a plot of initial phase (`φ₀`) vs frequency, including VGB sources.

 **Parameters**:
  - Same as `plot_phi_vs_frequency`.

 **Returns**:
  - None.

 **Purpose**:
  This function overlays VGB initial phase data for comparative analysis.

 **Example**:
  .. code-block:: python

      visualizer.plot_phi_with_VGB(frequencies, phi_Lowerbounds, phi_Upperbounds, GBs, "Figures/Phi_vs_Frequency_VGB.png")

plot_histogram_mass_chirp
-------------------------
Generates a histogram of chirp mass (`MChirp`) distributions.

 **Parameters**:
  - `MChirp_data` (*dict*): Dictionary containing chirp masses for each submission.
  - `GBs` (*list*): List of `GBEval` instances representing different teams.
  - `output_path` (*str*): Path to save the generated plot.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function visualizes the distribution of chirp mass values across submissions.

 **Example**:
  .. code-block:: python

      visualizer.plot_histogram_mass_chirp(MChirp_data, GBs, "Figures/MChirp_Histogram.png")

plot_comparison_histograms
--------------------------
Generates and saves histograms comparing injected and recovered data.

 **Parameters**:
  - `GBs` (*list*): List of `GBEval` instances representing different teams.
  - `output_folder` (*str*): Directory to save the generated histograms.
  - `close` (*bool*, default=True): If True, closes the plots after saving; otherwise, displays them.

 **Returns**:
  - None.

 **Purpose**:
  This function generates histograms for all relevant parameters, comparing injected data with recovered data.

 **Example**:
  .. code-block:: python

      visualizer.plot_comparison_histograms(GBs, "Figures/Comparison_Histograms")

plot_snr_vs_frequency
---------------------
Creates an interactive Bokeh plot of SNR vs Frequency.

 **Parameters**:
  - `sources` (*dict*): Dictionary of Bokeh `ColumnDataSource` objects for each submission.
  - `output_file_path` (*str*): Path to save the HTML file.

 **Returns**:
  - None.

 **Purpose**:
  This function creates an interactive scatter plot of signal-to-noise ratio vs frequency.

 **Example**:
  .. code-block:: python

      visualizer.plot_snr_vs_frequency(sources, "Figures/SNR_vs_Frequency.html")

plot_amplitude_recoveries
-------------------------
Generates an interactive Bokeh plot for amplitude recoveries.

 **Parameters**:
  - `sources_GBs` (*dict*): Dictionary of `ColumnDataSource` objects for each submission.
  - `source_INJ` (*ColumnDataSource*): Bokeh `ColumnDataSource` object for injected data.
  - `output_file_path` (*str*): Path to save the HTML file.

 **Returns**:
  - None.

 **Purpose**:
  This function visualizes recovered amplitudes compared to injected data.

 **Example**:
  .. code-block:: python

      visualizer.plot_amplitude_recoveries(sources_GBs, source_INJ, "Figures/Amplitude_Recoveries.html")

plot_snr_levels
---------------
Generates a plot of SNR levels for different submissions.

 **Parameters**:
  - `GBs` (*list*): List of `GBEval` instances representing different teams.
  - `output_folder` (*str*): Directory to save the generated plots.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function categorizes signals by SNR levels and visualizes their distributions.

 **Example**:
  .. code-block:: python

      visualizer.plot_snr_levels(GBs, "Figures/SNR_Levels")

plot_snr_scatter
----------------
Generates scatter plots of SNR vs amplitude recoveries for all teams.

 **Parameters**:
  - `GBs` (*list*): List of `GBEval` instances representing different teams.
  - `output_folder` (*str*): Directory to save the generated scatter plots.
  - `close` (*bool*, default=True): If True, closes the plots after saving; otherwise, displays them.

 **Returns**:
  - None.

 **Purpose**:
  This function provides an alternative visualization of SNR distributions.

 **Example**:
  .. code-block:: python

      visualizer.plot_snr_scatter(GBs, "Figures/SNR_Scatter")      
      
plot_snr_overlap
----------------
Generates scatter plots for each `GBEval` instance based on overlap threshold and SNR levels.

 **Parameters**:
  - `GBs` (*list*): List of `GBEval` instances (e.g., `[gb_apc, gb_usa, gb_eth, gb_gee, gb_aei]`).
  - `output_folder` (*str*): Directory to save the generated plots.
  - `thresh` (*list*): List of overlap thresholds.
  - `close` (*bool*, default=True): If True, closes the plots after saving; otherwise, displays them.

 **Returns**:
  - `numpy.ndarray`: Array `SNR_Overlap` containing the count of injections meeting the overlap criteria.

 **Purpose**:
  This function generates scatter plots showing the correlation between overlap fraction and SNR.

 **Example**:
  .. code-block:: python

      SNR_Overlap = visualizer.plot_snr_overlap(GBs, "Figures/SNR_Overlap", [0.1, 0.5, 0.75, 0.9, 0.99], close=True)

plot_snr_overlap_histograms
---------------------------
Generates bar plots for SNR overlap counts at different threshold levels.

 **Parameters**:
  - `SNR_Overlap` (*numpy.ndarray*): Array containing counts of injections per threshold and team.
  - `output_folder` (*str*): Directory to save the generated plots.
  - `name_thresh` (*list*): List of threshold names.
  - `GBs` (*list*): List of `GBEval` instances (e.g., `[gb_usa, gb_eth, gb_apc, gb_aei, gb_gee]`).
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function creates bar plots to visualize how many injections meet different overlap thresholds.

 **Example**:
  .. code-block:: python

      visualizer.plot_snr_overlap_histograms(SNR_Overlap, "Figures/SNR_Overlap_Hist", ["0.1", "0.5", "0.75", "0.9", "0.99"], GBs, close=True)

plot_fdoubledot_vs_frequency
----------------------------
Generates subplots for `f̈` (fdoubledot) vs frequency for each `GBEval` instance.

 **Parameters**:
  - `GBs` (*list*): List of `GBEval` instances.
  - `output_file_path` (*str*): Path to save the generated plot.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function visualizes the second derivative of frequency against frequency for different teams.

 **Example**:
  .. code-block:: python

      visualizer.plot_fdoubledot_vs_frequency(GBs, "Figures/Fdoubledot_vs_Frequency.png")

plot_fdoubledot_vs_fdot
------------------------
Generates subplots for `f̈` (fdoubledot) vs `fdot` (frequency derivative) for each `GBEval` instance.

 **Parameters**:
  - Same as `plot_fdoubledot_vs_frequency`.

 **Returns**:
  - None.

 **Purpose**:
  This function examines the correlation between `fdot` and `f̈`.

 **Example**:
  .. code-block:: python

      visualizer.plot_fdoubledot_vs_fdot(GBs, "Figures/Fdoubledot_vs_Fdot.png")

plot_fdot_vs_frequency
----------------------
Generates subplots for `fdot` vs frequency for each `GBEval` instance.

 **Parameters**:
  - Same as `plot_fdoubledot_vs_frequency`.

 **Returns**:
  - None.

 **Purpose**:
  This function provides a detailed view of frequency evolution.

 **Example**:
  .. code-block:: python

      visualizer.plot_fdot_vs_frequency(GBs, "Figures/Fdot_vs_Frequency.png")

construct_individual_sources
----------------------------
Constructs data sources for each submission with their specific attributes.

 **Parameters**:
  - `GBs` (*list*): List of `GBEval` instances representing the submissions.

 **Returns**:
  - `dict`: Dictionary of Bokeh `ColumnDataSource` objects for each submission.

 **Purpose**:
  This function organizes submission data into interactive Bokeh plots.

 **Example**:
  .. code-block:: python

      sources = visualizer.construct_individual_sources(GBs)
      print(sources.keys())

create_injection_source
-----------------------
Creates a Bokeh `ColumnDataSource` for injected data.

 **Returns**:
  - `ColumnDataSource`: Source containing injection data for interactive visualizations.

 **Purpose**:
  This function prepares injection data for Bokeh-based interactive plots.

 **Example**:
  .. code-block:: python

      source_inj = visualizer.create_injection_source()
      print(source_inj.data.keys())      
      
plot_snr_levels
---------------
Generates a plot of SNR levels for a specific team, showing amplitude recoveries.

 **Parameters**:
  - `GBs` (*list*): List of `GBEval` instances representing the submissions.
  - `output_folder` (*str*): Directory to save the generated plots.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function groups recovered signals into different SNR ranges and visualizes their amplitude recoveries.

 **Example**:
  .. code-block:: python

      visualizer.plot_snr_levels(GBs, "Figures/SNR_Levels")

plot_snr_scatter
----------------
Generates scatter plots of SNR vs amplitude recoveries for all teams.

 **Parameters**:
  - `GBs` (*list*): List of `GBEval` instances representing different teams.
  - `output_folder` (*str*): Path to the folder where the plots will be saved.
  - `close` (*bool*, default=True): If True, closes the plots after saving; otherwise, displays them.

 **Returns**:
  - None.

 **Purpose**:
  This function provides an alternative visualization of SNR distributions across different teams.

 **Example**:
  .. code-block:: python

      visualizer.plot_snr_scatter(GBs, "Figures/SNR_Scatter")

plot_snr_overlap
----------------
Generates scatter plots for each `GBEval` instance based on overlap threshold and SNR levels.

 **Parameters**:
  - `GBs` (*list*): List of `GBEval` instances.
  - `output_folder` (*str*): Path to save the generated plots.
  - `thresh` (*list*): List of overlap thresholds.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - `numpy.ndarray`: Array `SNR_Overlap` containing the count of injections meeting the overlap criteria.

 **Purpose**:
  This function categorizes recovered signals by overlap fraction and SNR levels.

 **Example**:
  .. code-block:: python

      SNR_Overlap = visualizer.plot_snr_overlap(GBs, "Figures/SNR_Overlap", [0.1, 0.5, 0.75, 0.9, 0.99])

plot_snr_overlap_histograms
---------------------------
Generates bar plots for SNR overlap counts at different threshold levels.

 **Parameters**:
  - `SNR_Overlap` (*numpy.ndarray*): Array containing counts of injections per threshold and team.
  - `output_folder` (*str*): Path to save the generated plots.
  - `name_thresh` (*list*): List of threshold names.
  - `GBs` (*list*): List of `GBEval` instances.
  - `close` (*bool*, default=True): If True, closes the plot after saving; otherwise, displays it.

 **Returns**:
  - None.

 **Purpose**:
  This function creates bar plots to visualize how many injections meet different overlap thresholds.

 **Example**:
  .. code-block:: python

      visualizer.plot_snr_overlap_histograms(SNR_Overlap, "Figures/SNR_Overlap_Hist", ["0.1", "0.5", "0.75", "0.9", "0.99"], GBs)

hc_approx
---------
Calculates the characteristic strain (`hc`) approximation.

 **Parameters**:
  - `A` (*float*): Amplitude of the signal.
  - `b` (*float*): Ecliptic latitude (in radians).
  - `iota` (*float*): Inclination angle (in radians).
  - `f0` (*float*): Frequency of the signal (in Hz).
  - `Tobs` (*float*, default=1 year): Observation time in seconds.

 **Returns**:
  - `float`: Approximation of the characteristic strain (`hc`).

 **Purpose**:
  This function estimates the characteristic strain based on the amplitude, frequency, and inclination.

 **Example**:
  .. code-block:: python

      hc_value = visualizer.hc_approx(1e-21, 0.5, 0.7, 1e-3)

MChirp
------
Calculates the chirp mass (`MChirp`) for a given submission.

 **Parameters**:
  - `gb` (*GBEval*): Instance of `GBEval` containing submission data.

 **Returns**:
  - `numpy.ndarray`: Array of chirp mass values.

 **Purpose**:
  This function estimates the chirp mass for a given submission based on `fdot` and frequency.

 **Example**:
  .. code-block:: python

      mchirp_values = visualizer.MChirp(gb_apc)

Dl
--
Calculates the luminosity distance for a given submission.

 **Parameters**:
  - `gb` (*GBEval*): Instance of `GBEval` containing submission data.

 **Returns**:
  - `numpy.ndarray`: Array of luminosity distances.

 **Purpose**:
  This function computes the luminosity distance based on frequency, amplitude, and frequency derivative.

 **Example**:
  .. code-block:: python

      dl_values = visualizer.Dl(gb_apc)


      
Main Script: main_visualization.py
++++++++++++++++++++++++++++++++++

Overview
--------
The `main_visualization.py` script manages the visualization data using the `Visualizer` class. It performs the following tasks:

- Initializes the `Visualizer` instance.
- Loads injected data and VGB catalogs.
- Creates `GBEval` instances for multiple research teams.
- Computes parameter bounds for `fdot`, `amplitude`, and spatial distributions.
- Generates **static and interactive** plots for analyzing parameter recoveries, signal-to-noise ratios (SNR), and overlaps.

Workflow
--------
 **Initialization**:
  - Sets up directories for input data and output figures.
  - Loads injected data, VGB catalogs, and initializes `GBEval` instances.

 **Parameter Computation**:
  - Defines frequency arrays.
  - Computes `fdot` bounds based on team-specific parameters.
  - Computes amplitude limits for various SNR thresholds.

 **Plot Generation**:
  - Produces scatter plots (`fdot`, `amplitude`, `spatial distribution`).
  - Generates histograms of mass chirp and parameter recoveries.
  - Creates **interactive** Bokeh visualizations.

 **SNR and Overlap Analysis**:
  - Computes overlap thresholds.
  - Generates SNR-based scatter plots and histograms.

Importing Required Libraries
----------------------------

The script starts by importing the necessary libraries:

.. code-block:: python

    from Visualization import Visualizer
    from GalacticBinaries.gbeval import GBEval
    import numpy as np
    from numpy import log10 as l10
    import os
    from numpy import pi

This section loads essential Python modules:

- **`from Visualization import Visualizer`** : Imports the `Visualizer` class, which handles data processing and visualization.
- **`from GalacticBinaries.gbeval import GBEval`** : Imports `GBEval`, which is used to process submission data from different teams.
- **`import numpy as np`** : NumPy is used for numerical operations.
- **`from numpy import log10 as l10`** : Aliases `log10` as `l10` for logarithmic transformations.
- **`import os`** : Used for file path management and directory creation.
- **`from numpy import pi`** : Imports the mathematical constant `π`, used for angular calculations.


---

Setting Up Directories
----------------------
The script defines the **working directories** for input data and output figures:

  .. code-block:: python

    workdir = "/home/gboileau/Documents/Postdoc/Data"
    src_data = f"{workdir}/DATA_error_from_posterior"
    src_figures = f"{workdir}/Figures/Vizualisation"

 **`workdir`** : Base directory containing all data files.
 **`src_data`** : Directory where the **injected and team-submitted datasets** are stored.
 **`src_figures`** : Directory where **generated visualizations** will be saved.

The script ensures that the output directory exists:

  .. code-block:: python

    if not os.path.exists(src_figures):
        os.makedirs(src_figures)

If **`Figures/Vizualisation`** does not exist, it is **automatically created**.

---

Initializing the Visualizer
---------------------------

The script initializes the `Visualizer` instance, which will be responsible for loading data and generating visualizations.

  .. code-block:: python

    print("Initializing Visualizer...")
    visualizer = Visualizer(workdir, src_data)

 **`Visualizer(workdir, src_data)`** :  
  - Loads injected data from `src_data`.  
  - Prepares the **VGB catalog** for analysis.  
  - Initializes methods for **parameter computation and plotting**.

---

Loading Injected Data and VGB Catalog
-------------------------------------

Once the `Visualizer` is initialized, the script loads:

- The **reduced injected dataset** (`injected_reduce_data`).
- The **full injected dataset** (`injected_data`).
- The **Verification Galactic Binary (VGB) catalog** (`vgb_catalog`).

  .. code-block:: python

    print("Loading injected and vgb data...")
    injected_reduce_data = visualizer.injected_reduce_data
    injected_data = visualizer.injected_data
    vgb_catalog = visualizer.vgb_catalog

 **`visualizer.injected_reduce_data`** : Reduced version of the injected dataset.
 **`visualizer.injected_data`** : Full dataset of injected sources.
 **`visualizer.vgb_catalog`** : Catalog of **VGB sources** used as a reference.


Initializing GBEval Instances
-----------------------------

The script initializes `GBEval` instances for each participating research team.  
These instances process and evaluate the submission data.

 .. code-block:: python

    print("Initializing GBEval instances...")
    gb_apc = GBEval('apc-l2it', workdir, submitted_noise=True)
    gb_usa = GBEval('msfc-montana', workdir, submitted_noise=True)
    gb_eth = GBEval('eth', workdir, submitted_noise=True)
    gb_aei = GBEval('erebor', workdir, submitted_noise=True)
    gb_gee = GBEval('Gee-moo', workdir, submitted_noise=True)
    GBs = [gb_apc, gb_usa, gb_eth, gb_aei, gb_gee]

 **`GBEval(team_name, workdir, submitted_noise=True)`** :  
  - Loads submission data for the specified `team_name`.
  - Retrieves noise levels if `submitted_noise=True`.

- The teams processed are:
   **APC** (`apc-l2it`)
   **MSFC-Montana** (`msfc-montana`)
   **ETH** (`eth`)
   **Erebor** (`erebor`)
   **Gee-Moo** (`Gee-moo`)

---

Testing Team Color Assignments
------------------------------

Each team is assigned a **specific color** for visualization purposes.

  .. code-block:: python

    print("Testing team colors:")
    teams = ['apc-l2it', 'msfc-montana', 'eth', 'erebor', 'Gee-moo', 'unknown']
    for team in teams:
        print(f"Team: {team}, Color: {visualizer.colorsub(team)}")

 **`visualizer.colorsub(team)`** :  
  - Returns the **assigned color** for each team.
  - If the team is **unknown**, it assigns a default color.

---

Computing Chirp Mass for Each Team
----------------------------------

The script computes the **Chirp Mass** (`MChirp`) for each team's detected sources.

  .. code-block:: python

    MChirp_data = {'APC': visualizer.MChirp(gb_apc),
                   'USA': visualizer.MChirp(gb_usa),
                   'ETH': visualizer.MChirp(gb_eth),
                   'AEI': visualizer.MChirp(gb_aei),
                   'GEE': visualizer.MChirp(gb_gee)}

 **`visualizer.MChirp(gb_instance)`** : Computes the **Chirp Mass** for a given `GBEval` instance.
 **Why it matters** : The **Chirp Mass** is a fundamental quantity in gravitational wave physics.

---

Computing Frequency Derivative Bounds
-------------------------------------

Each team has **predefined bounds** for the frequency derivative (`fdot`), based on scaling constants.

  .. code-block:: python

    Cst_fdot = {'APC': {'C_fdot_Lower': 1.25e-6,
                        'C_fdot_Upper': 1e-5,
                        'power_Lower': 15/3,
                        'power_Upper': 11/3},
                'USA': {'C_fdot_Lower': -5e-6,
                        'C_fdot_Upper': 1e-6,
                        'power_Lower': 13/3,
                        'power_Upper': 11/3},
                'ETH': {'C_fdot_Lower': -5e-6,
                        'C_fdot_Upper': 0.82e-6,
                        'power_Lower': 13/3,
                        'power_Upper': 11/3},
                'AEI': {'C_fdot_Lower': -5e-6,
                        'C_fdot_Upper': 1e-6,
                        'power_Lower': 13/3,
                        'power_Upper': 11/3},
                'GEE': {'C_fdot_Lower': 1.25e-6,
                        'C_fdot_Upper': 1e-5,
                        'power_Lower': 15/3,
                        'power_Upper': 11/3}}

 **Each team has** :
  - A **lower and upper bound** (`C_fdot_Lower`, `C_fdot_Upper`).
  - A **power law exponent** (`power_Lower`, `power_Upper`).

---

Defining Frequency Array
------------------------

A **logarithmically spaced frequency array** is created for visualization and parameter computations.

  .. code-block:: python

    frequencies = np.logspace(-4., l10(.3), 10000)

 **Why?**  
  - Logarithmic spacing provides **better resolution** at low frequencies.
  - The array spans from **10⁻⁴ Hz to 0.3 Hz**.

---

Computing Amplitude Bounds
--------------------------

The script calculates **amplitude limits** for different **signal-to-noise ratios (SNRs)**.

  .. code-block:: python

    A_bounds = {'APC': {'Lowerbound': visualizer.Amp_SNR(7, frequencies, gb_apc.noise(frequencies)),
                        'Upperbound': visualizer.Amp_SNR(1000, frequencies, gb_apc.noise(frequencies))},
                'USA': {'Lowerbound': visualizer.Amp_SNR(7, frequencies, gb_usa.noise(frequencies)),
                        'Upperbound': visualizer.Amp_SNR(1000, frequencies, gb_usa.noise(frequencies))},
                'ETH': {'Lowerbound': visualizer.Amp_SNR(7, frequencies, gb_eth.noise(frequencies)),
                        'Upperbound': visualizer.Amp_SNR(1000, frequencies, gb_eth.noise(frequencies))},
                'AEI': {'Lowerbound': visualizer.Amp_SNR(5, frequencies, gb_aei.noise(frequencies)),
                        'Upperbound': visualizer.Amp_SNR(1000, frequencies, gb_aei.noise(frequencies))},
                'GEE': {'Lowerbound': visualizer.Amp_SNR(7, frequencies, gb_gee.noise(frequencies)),
                        'Upperbound': visualizer.Amp_SNR(1000, frequencies, gb_gee.noise(frequencies))}}

 **`visualizer.Amp_SNR(SNR, frequencies, noise)`** :  
  - Computes the **minimum detectable amplitude** for a given SNR.
 **Thresholds** :
   **7** (lower bound).
   **1000** (upper bound).

Generating Spatial Parameter Bounds
-----------------------------------

This section defines **bounds for spatial parameters**:
 **Ecliptic latitude (`Beta`)** : Defines the position of the source in the sky.
 **Ecliptic longitude (`λ`)** : Angular position of the source.
 **Inclination (`ψ`)** : Angle between the source’s orbital plane and the observer.
 **Initial phase (`φ`)** : Defines the starting phase of the waveform.

Defining 'Beta' (Ecliptic Latitude) Bounds
------------------------------------------

The ecliptic latitude (`Beta`) is constrained between `-1` and `1` for all teams.

  .. code-block:: python

    beta_bounds = {'APC': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies},
                   'USA': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies},
                   'ETH': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies},
                   'AEI': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies},
                   'GEE': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies}}

 **Why these values?**  
  - In a normalized system, `Beta` is defined between `-1` and `1`, representing the range of possible locations.

---

Defining λ (Ecliptic Longitude) Bounds
--------------------------------------

The script assigns **longitude constraints** with additional `Lowerbound2` and `Upperbound2` values.

  .. code-block:: python

    lambda_bounds = {'APC': {'Lowerbound': -pi + 0*frequencies,
                             'Upperbound': pi + 0*frequencies,
                             'Lowerbound2': -pi/2 + 0*frequencies,
                             'Upperbound2': pi/2 + 0*frequencies},
                     'USA': {'Lowerbound': -pi + 0*frequencies,
                             'Upperbound': pi + 0*frequencies,
                             'Lowerbound2': -pi/2 + 0*frequencies,
                             'Upperbound2': pi/2 + 0*frequencies},
                     'ETH': {'Lowerbound': -pi + 0*frequencies,
                             'Upperbound': pi + 0*frequencies,
                             'Lowerbound2': -pi/2 + 0*frequencies,
                             'Upperbound2': pi/2 + 0*frequencies},
                     'AEI': {'Lowerbound': -pi + 0*frequencies,
                             'Upperbound': pi + 0*frequencies,
                             'Lowerbound2': -pi/2 + 0*frequencies,
                             'Upperbound2': pi/2 + 0*frequencies},
                     'GEE': {'Lowerbound': -pi + 0*frequencies,
                             'Upperbound': pi + 0*frequencies,
                             'Lowerbound2': -pi/2 + 0*frequencies,
                             'Upperbound2': pi/2 + 0*frequencies}}

 **Why multiple bounds?**  
  - `Lowerbound` and `Upperbound` define the standard longitude range (`-π` to `π`).
  - `Lowerbound2` and `Upperbound2` restrict the area further (`-π/2` to `π/2`).

---

Defining ψ (Inclination) Bounds
-------------------------------

Inclination (`ψ`) defines how the source is tilted relative to the observer.

  .. code-block:: python

    psi_bounds = {'APC': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': pi + 0*frequencies},
                  'USA': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': pi + 0*frequencies},
                  'ETH': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': pi + 0*frequencies},
                  'AEI': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': pi + 0*frequencies},
                  'GEE': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': pi + 0*frequencies}}

 **Why `0` to `π`?**  
  - This covers all possible inclination angles of the source’s orbit.

---

Defining φ (Initial Phase) Bounds
---------------------------------

The initial phase (`φ`) sets the reference point of the waveform.

  .. code-block:: python

    phi_bounds = {'APC': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': 2*pi + 0*frequencies},
                  'USA': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': 2*pi + 0*frequencies},
                  'ETH': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': 2*pi + 0*frequencies},
                  'AEI': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': 2*pi + 0*frequencies},
                  'GEE': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': 2*pi + 0*frequencies}}

 **Why `0` to `2π`?**  
  - This covers a full cycle of the wave's phase evolution.

---

Generating Scatter Plots
++++++++++++++++++++++++

These plots visualize how different parameters evolve with frequency.

Plotting `fdot` vs Frequency
----------------------------

  .. code-block:: python

    output_path = f"{src_figures}/Prior_fdotvsf.png"
    visualizer.plot_fdot_vs_frequency(GBs, frequencies, fdot_bounds, linthresh_value, subdir_name="plots", close=True)

 **Displays how the frequency derivative `fdot` changes** with frequency.

Adding VGB Sources to `fdot` Plot
---------------------------------

  .. code-block:: python

    output_path_vgb = f"{src_figures}/Prior_fdotvsf_VGB.png"
    visualizer.plot_fdot_with_vgb(frequencies, fdot_bounds, GBs, output_path_vgb, close=True)

 **Compares detected signals with the reference VGB catalog.**

---

Generating Histograms
+++++++++++++++++++++

Plotting Chirp Mass Distribution
--------------------------------

  .. code-block:: python

    output_path_histogram = f"{src_figures}/HistMassChirp.png"
    visualizer.plot_histogram_mass_chirp(MChirp_data, GBs, output_path_histogram, close=True)

 **Shows the detected mass distribution for each team.**

---

Interactive Plots with Bokeh
++++++++++++++++++++++++++++

Generating interactive visualizations:

  .. code-block:: python

    sources_inj = visualizer.create_injection_source()  
    sources_GBs = visualizer.construct_individual_sources(GBs)

    output_file_path = f"{src_figures}/Bokeh_Plot/SNR_vs_freq.html"
    visualizer.plot_snr_vs_frequency(sources_GBs, output_file_path)

    output_file_path = f"{src_figures}/Bokeh_Plot/Amplitude_Recoveries.html"
    visualizer.plot_amplitude_recoveries(sources_GBs, sources_inj, output_file_path)

 **Allows exploration of SNR and amplitude recoveries dynamically.**

---

Generating Final Visualizations
+++++++++++++++++++++++++++++++

This section executes the **final visualizations**, covering:
 **Frequency evolution** of `fdot` and amplitudes.
 **Spatial parameter distributions** (`Beta`, `λ`, `ψ`, `φ`).
 **Chirp mass histograms**.
 **Interactive visualizations with Bokeh**.
 **SNR-based scatter plots**.
 **Overlap analysis**.

---

Plotting `fdot` vs Frequency
----------------------------

The script generates two **scatter plots** for `fdot`:
1. **Linear plot**.
2. **Symmetric log-scale plot**.

  .. code-block:: python

    visualizer.plot_fdot_vs_frequency(GBs, frequencies, fdot_bounds, linthresh_value, subdir_name="plots", close=True)
    visualizer.plot_symlog_fdot_vs_frequency(GBs, frequencies, fdot_bounds, linthresh_value, subdir_name=src_figures, close=True)

 **Why two versions?**
  - The **standard plot** allows direct comparisons.
  - The **log-scale plot** enhances visualization of small `fdot` variations.

Adding VGB Sources to `fdot` Plot
---------------------------------

The VGB catalog is overlaid on `fdot` plots for **direct comparison**.

  .. code-block:: python

    output_path_vgb = f"{src_figures}/Prior_fdotvsf_VGB.png"
    visualizer.plot_fdot_with_vgb(frequencies, fdot_bounds, GBs, output_path_vgb, close=True)

 **Purpose**:  
  - Shows **how detected sources align with known VGB sources**.

---

Plotting Amplitude vs Frequency
-------------------------------

The script generates **amplitude recovery plots** for different teams.

  .. code-block:: python

    output_path_ampl = f"{src_figures}/Prior_Amplvsf.png"
    visualizer.plot_amplitude_vs_frequency(frequencies, A_Lowerbounds, A_Upperbounds, GBs, output_path_ampl, close=True)

 **Illustrates the expected vs detected amplitude constraints**.

Adding VGB Sources to Amplitude Plot
------------------------------------

  .. code-block:: python

    output_path_vgb = f"{src_figures}/Prior_Amplvsf_VGB.png"
    visualizer.plot_amplitude_with_VGB(frequencies, A_Lowerbounds, A_Upperbounds, GBs, output_path_vgb, close=True)

 **Comparing the reference sources with detected signals**.

---

Plotting Beta (Ecliptic Latitude) vs Frequency
----------------------------------------------

  .. code-block:: python

    output_path_ampl = f"{src_figures}/Prior_sinbetavsf.png"
    visualizer.plot_beta_vs_frequency(frequencies, beta_Lowerbounds, beta_Upperbounds, GBs, output_path_ampl, close=True)

Adding VGB Sources to Beta Plot
-------------------------------

  .. code-block:: python

    output_path_vgb = f"{src_figures}/Prior_sinbetavsf_VGB.png"
    visualizer.plot_beta_with_VGB(frequencies, beta_Lowerbounds, beta_Upperbounds, GBs, output_path_vgb, close=True)

---

Plotting λ (Ecliptic Longitude) vs Frequency
--------------------------------------------

  .. code-block:: python

    output_path_ampl = f"{src_figures}/Prior_lambdavsf.png"
    visualizer.plot_lambda_vs_frequency(frequencies, lambda_Lowerbounds, lambda_Upperbounds, lambda_Lowerbounds2, lambda_Upperbounds2, GBs, output_path_ampl, close=True)

Adding VGB Sources to λ Plot
----------------------------

  .. code-block:: python

    output_path_vgb = f"{src_figures}/Prior_lambdavsf_VGB.png"
    visualizer.plot_lambda_with_VGB(frequencies, lambda_Lowerbounds, lambda_Upperbounds, lambda_Lowerbounds2, lambda_Upperbounds2, GBs, output_path_vgb, close=True)

---

Plotting ψ (Inclination) vs Frequency
-------------------------------------

  .. code-block:: python

    output_path_ampl = f"{src_figures}/Prior_psivsf.png"
    visualizer.plot_psi_vs_frequency(frequencies, psi_Lowerbounds, psi_Upperbounds, GBs, output_path_ampl, close=True)

Adding VGB Sources to ψ Plot
----------------------------

  .. code-block:: python

    output_path_vgb = f"{src_figures}/Prior_psivsf_VGB.png"
    visualizer.plot_psi_with_VGB(frequencies, psi_Lowerbounds, psi_Upperbounds, GBs, output_path_vgb, close=True)

---

Plotting φ (Initial Phase) vs Frequency
---------------------------------------

  .. code-block:: python

    output_path_ampl = f"{src_figures}/Prior_phivsf.png"
    visualizer.plot_phi_vs_frequency(frequencies, phi_Lowerbounds, phi_Upperbounds, GBs, output_path_ampl, close=True)

Adding VGB Sources to φ Plot
----------------------------

  .. code-block:: python

    output_path_vgb = f"{src_figures}/Prior_phivsf_VGB.png"
    visualizer.plot_phi_with_VGB(frequencies, phi_Lowerbounds, phi_Upperbounds, GBs, output_path_vgb, close=True)

---

Generating Histograms
+++++++++++++++++++++

The script generates **histograms of chirp mass distributions**.

  .. code-block:: python

    output_path_histogram = f"{src_figures}/HistMassChirp.png"
    visualizer.plot_histogram_mass_chirp(MChirp_data, GBs, output_path_histogram, close=True)

 **Shows how the detected chirp mass values compare across teams**.

Comparing Detected vs Injected Data
-----------------------------------

  .. code-block:: python

    visualizer.plot_comparison_histograms(GBs, src_figures, close=True)

 **Purpose**: Highlights **differences between detected and expected values**.

---

Generating Interactive Bokeh Plots
++++++++++++++++++++++++++++++++++

**Creates interactive visualizations** for SNR and amplitude comparisons.

  .. code-block:: python

    sources_inj = visualizer.create_injection_source()  
    sources_GBs = visualizer.construct_individual_sources(GBs)

    if not os.path.exists(f"{src_figures}/Bokeh_Plot"):
        os.makedirs(f"{src_figures}/Bokeh_Plot")

    output_file_path = f"{src_figures}/Bokeh_Plot/SNR_vs_freq.html"
    visualizer.plot_snr_vs_frequency(sources_GBs, output_file_path)

    output_file_path = f"{src_figures}/Bokeh_Plot/Amplitude_Recoveries.html"
    visualizer.plot_amplitude_recoveries(sources_GBs, sources_inj, output_file_path)

 **Why Bokeh?**  
  - Allows **zooming, hovering, and filtering** of data interactively.

---

Computing Maximum Overlap Per Team
++++++++++++++++++++++++++++++++++

Each team's **maximum overlap value** is extracted.

  .. code-block:: python

    overlaps = {gb.team: gb.get_max_overlap() for gb in GBs}

 **What is an overlap?**  
  - A metric comparing detected sources to injected signals.

---

Final SNR and Scatter Plot Analysis
+++++++++++++++++++++++++++++++++++

The script generates **SNR-based visualizations**.

  .. code-block:: python

    if not os.path.exists(f"{src_figures}/SNR"):
        os.makedirs(f"{src_figures}/SNR")   
    visualizer.plot_snr_levels(GBs, output_folder, close=True)

Generating Scatter Plots
------------------------

  .. code-block:: python

    visualizer.plot_snr_scatter(GBs, output_folder, close=True)

 **Purpose**: Shows the relationship between **SNR and amplitude recovery**.


---

Overlap Analysis
++++++++++++++++

The script computes **signal-to-noise ratio (SNR) overlap metrics**, which evaluate how well the detected signals match the injected ones.

Computing Overlap Thresholds
----------------------------

The script defines **six threshold values** to classify the overlap levels.

  .. code-block:: python

    output_folder = f"{src_figures}/SNR/Overlap_thresh/"
    if not os.path.exists(output_folder): os.makedirs(output_folder)

    thresh = [0.1, 0.5, 0.75, 0.9, 0.99, 0.999]
    name_thresh = ['0.1', '0.5', '0.75', '0.9', '0.99', '0.999']

    SNR_Overlap = visualizer.plot_snr_overlap(GBs, output_folder, thresh, close=True)

 **Threshold values (`thresh`)**:
  - `0.1`: Loose detection criteria.
  - `0.5`: Medium overlap.
  - `0.75, 0.9, 0.99, 0.999`: Strict matching.

 **Functionality**:
   **`visualizer.plot_snr_overlap(GBs, output_folder, thresh, close=True)`**:
    - Computes overlap statistics for each team.
    - Saves the results in **SNR/Overlap_thresh/**.

---

Generating Overlap Histograms
-----------------------------

The script generates **bar plots** to show how many detections satisfy each overlap threshold.

 .. code-block:: python

    output_folder = f"{src_figures}/SNR/Hist"
    if not os.path.exists(output_folder): os.makedirs(output_folder)

    visualizer.plot_snr_overlap_histograms(SNR_Overlap, output_folder, name_thresh, GBs, close=True)

 **Why histograms?**
  - To **visualize the distribution of overlap values** across teams.
  - Helps analyze **which thresholds have the most detections**.

---
