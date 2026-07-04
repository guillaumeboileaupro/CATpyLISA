Sangria Analysis Module
=======================

Overview
--------

The `Sangria_Analysis` module is designed to streamline the analysis and visualization of Galactic Binary data. It provides tools for:
- Managing team submissions and Galactic Binary data.
- Generating catalogs for different Galactic Binary populations.
- Analyzing spectral properties and noise components.
- Fitting models to data for insights into source characteristics.
- Visualizing frequency, amplitude, SNR, and sky positions across multiple datasets.

This module integrates with external datasets and uses established noise models to process both synthetic and real-world data.

Key Features
------------
- **Data Management**: Load and organize team submissions.
- **Catalog Generation**: Create structured data catalogs for VGB, IGB, and DGB sources.
- **Spectral and Noise Analysis**: Compute noise spectral densities and characteristic strain values.
- **Model Fitting**: Apply and visualize power-law models for source characteristics.
- **Data Visualization**: Generate plots for frequency, amplitude, SNR, and sky positions.

Dependencies
------------
- `numpy`
- `pandas`
- `matplotlib`
- `h5py`
- `astropy`
- `galactic_binaries`
- `compute_overlap_statistics`

Classes
-------

SangriaAnalysis
---------------

The `SangriaAnalysis` class centralizes operations for Galactic Binary data processing.

**Initialization**:

.. code-block:: python

    analysis = SangriaAnalysis(workdir="/path/to/data", src_folder="Figures/", submissions=["APC", "ETH", "GEE"])

**Parameters**:
- `workdir` *(str)*: Path to the working directory containing input data and results.
- `src_folder` *(str)*: Directory for saving plots and other outputs.
- `submissions` *(list of str)*: List of submission names (e.g., "APC", "ETH", "USA").

**Attributes**:
- `teams`: A list containing data for each submission after loading.
- `workdir`: Path to the working directory.
- `src_folder`: Directory for saving figures and outputs.
- `submissions`: Names of the team submissions to load.

---

Data Management
---------------

**load_gb_teams**

Loads team submissions and organizes them for processing.

.. code-block:: python

    analysis.load_gb_teams()

**Description**:
This method reads data from the specified submissions in the `workdir` and initializes the `teams` attribute. Each team's data includes frequency, amplitude, and SNR information.

**Parameters**:
None

**Returns**:
- None: Updates the `teams` attribute internally.

---

Catalog Generation
------------------

**generate_vgb_catalog**

Creates a catalog for Verification Galactic Binary (VGB) sources.

.. code-block:: python

    vgb_catalog = analysis.generate_vgb_catalog(hdf5_file="vgb_data.h5", output_csv="vgb_catalog.csv")

**Description**:
This method reads VGB data from an HDF5 file, computes necessary parameters (e.g., SNR, frequency derivatives), and saves the catalog as a CSV file.

**Parameters**:
- `hdf5_file` *(str)*: Path to the HDF5 file containing VGB source data.
- `output_csv` *(str)*: Path to save the catalog as a CSV file.

**Returns**:
- `pd.DataFrame`: A catalog containing VGB data with columns such as `Frequency`, `Amplitude`, `SNR`, and `Type`.

**generate_igb_catalog**

Creates a catalog for Isolated Galactic Binary (IGB) sources.

.. code-block:: python

    igb_catalog = analysis.generate_igb_catalog(hdf5_file="igb_data.h5", output_csv="igb_catalog.csv")

**Description**:
Reads IGB data from an HDF5 file and saves it as a structured catalog.

**Parameters**:
- `hdf5_file` *(str)*: Path to the HDF5 file containing IGB source data.
- `output_csv` *(str)*: Path to save the catalog as a CSV file.

**Returns**:
- `pd.DataFrame`: A catalog containing IGB data with relevant properties.

**generate_dgb_catalog**

Creates a catalog for Detached Galactic Binary (DGB) sources, applying an optional SNR threshold.

.. code-block:: python

    dgb_catalog = analysis.generate_dgb_catalog(hdf5_file="dgb_data.h5", output_csv="dgb_catalog.csv", snr_threshold=7)

**Description**:
Filters DGB sources based on a minimum SNR threshold and saves the resulting catalog.

**Parameters**:
- `hdf5_file` *(str)*: Path to the HDF5 file containing DGB source data.
- `output_csv` *(str)*: Path to save the catalog as a CSV file.
- `snr_threshold` *(float)*: Minimum SNR value for including sources in the catalog.

**Returns**:
- `pd.DataFrame`: A catalog containing DGB data.

**plot_density_scatter**

Generates a density scatter plot for sky positions of sources.

.. code-block:: python

    analysis.plot_density_scatter(x=longitudes, y=latitudes, output_file="density_scatter.png")

**Description**:
Plots the density of sources on the sky based on their positions.

**Parameters**:
- `x` *(np.ndarray)*: Array of longitudes of sources.
- `y` *(np.ndarray)*: Array of latitudes of sources.
- `output_file` *(str)*: Path to save the density scatter plot.

**Returns**:
- None

---

Spectral and Noise Analysis
---------------------------


This section provides details on spectral and noise-related functions, including the computation of noise spectral densities, characteristic strain, and Signal-to-Noise Ratio (SNR) for Galactic Binary sources.

---

**Sc**

Computes the confusion noise spectral density caused by unresolved Galactic Binaries.

.. code-block:: python

    confusion_noise = analysis.Sc(frequencies)

**Parameters**:
- `frequencies` *(np.ndarray)*: Array of frequencies in Hz.

**Returns**:
- `np.ndarray`: Spectral density values for confusion noise at each frequency.

---

**noise**

Calculates instrumental noise components, including position noise and acceleration noise.

.. code-block:: python

    P_OMS, P_acc = analysis.noise(frequencies)

**Parameters**:
- `frequencies` *(np.ndarray)*: Array of frequencies in Hz.

**Returns**:
- `tuple`: Position noise (`P_OMS`) and acceleration noise (`P_acc`) components.

---

**Sn**

Computes the total noise spectral density by combining all noise components.

.. code-block:: python

    total_noise = analysis.Sn(frequencies)

**Parameters**:
- `frequencies` *(np.ndarray)*: Array of frequencies in Hz.

**Returns**:
- `np.ndarray`: Total noise spectral density at each frequency.

---

**Sx, Sa, Ss**

Spectral density components for position, acceleration, and strain noise.

**Sx** computes the total position noise.

.. code-block:: python

    position_noise = analysis.Sx(frequencies)

**Sa** computes the acceleration noise.

.. code-block:: python

    acceleration_noise = analysis.Sa(frequencies)

**Ss** computes the strain noise.

.. code-block:: python

    strain_noise = analysis.Ss(frequencies)

**Parameters**:
- `frequencies` *(np.ndarray)*: Array of frequencies in Hz.

**Returns**:
- `np.ndarray`: Noise spectral density for the respective component.

---

**SX, SXY, NA, RA, SA, NT, RT, ST**

Advanced noise-related spectral density functions.

**SX** computes the spectral density of the X noise channel.

.. code-block:: python

    sx_channel = analysis.SX(frequencies)

**SXY** computes the spectral density of the XY cross-channel noise.

.. code-block:: python

    sxy_channel = analysis.SXY(frequencies)

**NA, RA, SA** are spectral density functions related to the noise amplitude, response, and total strain for the A channel.

.. code-block:: python

    na = analysis.NA(frequencies)
    ra = analysis.RA(frequencies)
    sa = analysis.SA(frequencies)

**NT, RT, ST** compute similar values for the T channel.

.. code-block:: python

    nt = analysis.NT(frequencies)
    rt = analysis.RT(frequencies)
    st = analysis.ST(frequencies)

**Parameters**:
- `frequencies` *(np.ndarray)*: Array of frequencies in Hz.

**Returns**:
- `np.ndarray`: Spectral density values for the respective channel or response.

---

**hc_approx**

Approximates the characteristic strain of a source.

.. code-block:: python

    hc = analysis.hc_approx(amplitude, latitude, inclination, frequency, Tobs=365.25*24*3600)

**Parameters**:
- `amplitude` *(float)*: Amplitude of the source signal.
- `latitude` *(float)*: Ecliptic latitude of the source in radians.
- `inclination` *(float)*: Inclination of the source in radians.
- `frequency` *(float)*: Frequency of the source in Hz.
- `Tobs` *(float, optional)*: Observation time in seconds. Default is one year.

**Returns**:
- `float`: Approximated characteristic strain value.

---

Signal-to-Noise Ratio (SNR)
---------------------------

**Square_SNR_t_phi, Square_SNR_t_phi_iota, Square_SNR_t_phi_b, Square_SNR_t_phi_b_iota**

Compute the squared SNR for specific combinations of source parameters.

**Square_SNR_t_phi**

Calculates squared SNR for time and phase parameters.

.. code-block:: python

    snr_t_phi = analysis.Square_SNR_t_phi(amplitude, latitude, inclination, noise_curve)

**Square_SNR_t_phi_iota**

Includes inclination in the SNR calculation.

.. code-block:: python

    snr_t_phi_iota = analysis.Square_SNR_t_phi_iota(amplitude, latitude, noise_curve)

**Square_SNR_t_phi_b**

Includes ecliptic latitude in the SNR calculation.

.. code-block:: python

    snr_t_phi_b = analysis.Square_SNR_t_phi_b(amplitude, inclination, noise_curve)

**Square_SNR_t_phi_b_iota**

Combines all parameters for the most comprehensive squared SNR calculation.

.. code-block:: python

    snr_t_phi_b_iota = analysis.Square_SNR_t_phi_b_iota(amplitude, noise_curve)

**Parameters**:
- `amplitude` *(float)*: Amplitude of the source signal.
- `latitude` *(float)*: Ecliptic latitude in radians.
- `inclination` *(float)*: Inclination in radians.
- `noise_curve` *(callable)*: Function for noise spectral density.

**Returns**:
- `float`: Computed squared SNR value.

---

**SNR_Amp**

Calculates the SNR for a given amplitude and noise curve.

.. code-block:: python

    snr = analysis.SNR_Amp(amplitude, frequency, noise_curve)

**Parameters**:
- `amplitude` *(float)*: Amplitude of the source signal.
- `frequency` *(float)*: Frequency of the source in Hz.
- `noise_curve` *(callable)*: Function for noise spectral density.

**Returns**:
- `float`: Computed SNR value.

---

LISA-Specific Calculations
--------------------------

**lisastrain**

Computes the strain of a source using LISA-specific parameters.

.. code-block:: python

    strain = analysis.lisastrain(frequency, amplitude, alpha, beta, kappa, gamma, fk)

**Parameters**:
- `frequency` *(float)*: Frequency of the source in Hz.
- `amplitude` *(float)*: Amplitude of the source signal.
- `alpha` *(float)*: Parameter for noise model.
- `beta` *(float)*: Parameter for noise model.
- `kappa` *(float)*: Parameter for noise model.
- `gamma` *(float)*: Parameter for noise model.
- `fk` *(float)*: Knee frequency for the noise model.

**Returns**:
- `float`: Computed strain value.

---

**Note**:
All functions are optimized for processing Galactic Binary datasets and adhere to the conventions used in LISA noise modeling and astrophysical signal analysis.

---


Model Fitting
-------------

**power_law**

Defines a power-law model to fit frequency and frequency derivative data.

.. code-block:: python

    y = analysis.power_law(x, A, alpha)

**Parameters**:
- `x` *(np.ndarray)*: Array of input data.
- `A` *(float)*: Amplitude of the power-law model.
- `alpha` *(float)*: Exponent of the power-law model.

**Returns**:
- `np.ndarray`: Computed values based on the input data.

**fit_power_law**

Fits a power-law model to the input data and computes uncertainties.

**fit_power_law_vgb**

Fits a power-law model specifically for VGB data.

---

Data Visualization
------------------

**plot_frequency_amplitude**

Generates a plot of frequency vs amplitude for all sources.

.. code-block:: python

    analysis.plot_frequency_amplitude(df=catalog, output_file="freq_amp.png")

**Parameters**:
- `df` *(pd.DataFrame)*: Catalog containing frequency and amplitude data.
- `output_file` *(str)*: Path to save the plot.

**plot_characteristic_strain**

Visualizes the characteristic strain of sources against noise curves.

**plot_team_submissions**

Generates a plot comparing team submissions based on frequency and amplitude.

**plot_sky_positions**

Plots the sky positions of sources with different markers for each source type.

---

plot_frequency_derivative
~~~~~~~~~~~~~~~~~~~~~~~~~~

Plots frequency versus frequency derivative for VGB sources, with markers based on source type.

.. code-block:: python

    analysis.plot_frequency_derivative(
        GB=analysis.teams,
        Fre_vgb=vgb_data["Frequency"],
        Fdo_vgb=vgb_data["fdot"],
        Name_vgb=vgb_data["Name"],
        Type_vgb=vgb_data["Type"],
        Source_type=["AMCVn", "DWD", "sdB", "UCXB"],
        Markers=["x", "o", "*", "s"],
        Colors=["blue", "green", "orange", "purple"],
        SrcFolder="Figures/",
        output_file="frequency_derivative_plot.png"
    )

**Parameters**:
- `GB` *(list)*: List of team submission data.
- `Fre_vgb` *(np.ndarray)*: Frequencies of VGB sources.
- `Fdo_vgb` *(np.ndarray)*: Frequency derivatives of VGB sources.
- `Name_vgb` *(list of str)*: Names of VGB sources.
- `Type_vgb` *(np.ndarray)*: Types of VGB sources (e.g., "AMCVn", "DWD").
- `Source_type` *(list of str)*: List of valid source types.
- `Markers` *(list of str)*: Markers corresponding to each source type.
- `Colors` *(list of str)*: Colors corresponding to each source type.
- `SrcFolder` *(str)*: Directory for saving plots.
- `output_file` *(str)*: Path to save the plot.

**Returns**:
- None

plot_combined_strain
~~~~~~~~~~~~~~~~~~~~

Generates a plot of characteristic strain for VGB, IGB, and DGB sources combined, overlayed with a noise curve.

.. code-block:: python

    analysis.plot_combined_strain(
        GB=analysis.teams,
        Fre_vgb=vgb_data["Frequency"],
        Amp_vgb=vgb_data["Amplitude"],
        Fre_igb=igb_data["Frequency"],
        Amp_igb=igb_data["Amplitude"],
        Fre_dgb=dgb_data["Frequency"],
        Amp_dgb=dgb_data["Amplitude"],
        Sn=analysis.Sn,
        output_file="combined_strain_plot.png"
    )

**Parameters**:
- `GB` *(list)*: List of team submission data.
- `Fre_vgb` *(np.ndarray)*: Frequencies of VGB sources.
- `Amp_vgb` *(np.ndarray)*: Amplitudes of VGB sources.
- `Fre_igb` *(np.ndarray)*: Frequencies of IGB sources.
- `Amp_igb` *(np.ndarray)*: Amplitudes of IGB sources.
- `Fre_dgb` *(np.ndarray)*: Frequencies of DGB sources.
- `Amp_dgb` *(np.ndarray)*: Amplitudes of DGB sources.
- `Sn` *(callable)*: Noise spectral density function.
- `output_file` *(str)*: Path to save the plot.

**Returns**:
- None

plot_combined_sky_positions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Generates a combined plot of sky positions for VGB, IGB, and DGB sources.

.. code-block:: python

    analysis.plot_combined_sky_positions(
        GB=analysis.teams,
        Lon_vgb=vgb_data["Longitude"],
        Lat_vgb=vgb_data["Latitude"],
        Lon_igb=igb_data["Longitude"],
        Lat_igb=igb_data["Latitude"],
        Lon_dgb=dgb_data["Longitude"],
        Lat_dgb=dgb_data["Latitude"],
        Name_vgb=vgb_data["Name"],
        Type_vgb=vgb_data["Type"],
        Source_type=["AMCVn", "DWD", "sdB", "UCXB"],
        Markers=["x", "o", "*", "s"],
        Colors=["blue", "green", "orange", "purple"],
        SrcFolder="Figures/",
        output_file="combined_sky_positions_plot.png"
    )

**Parameters**:
- `GB` *(list)*: List of team submission data.
- `Lon_vgb` *(np.ndarray)*: Longitudes of VGB sources in degrees.
- `Lat_vgb` *(np.ndarray)*: Latitudes of VGB sources in degrees.
- `Lon_igb` *(np.ndarray)*: Longitudes of IGB sources in degrees.
- `Lat_igb` *(np.ndarray)*: Latitudes of IGB sources in degrees.
- `Lon_dgb` *(np.ndarray)*: Longitudes of DGB sources in degrees.
- `Lat_dgb` *(np.ndarray)*: Latitudes of DGB sources in degrees.
- `Name_vgb` *(list of str)*: Names of VGB sources.
- `Type_vgb` *(np.ndarray)*: Types of VGB sources.
- `Source_type` *(list of str)*: List of valid source types.
- `Markers` *(list of str)*: Markers corresponding to each source type.
- `Colors` *(list of str)*: Colors corresponding to each source type.
- `SrcFolder` *(str)*: Directory for saving plots.
- `output_file` *(str)*: Path to save the plot.

**Returns**:
- None

generate_combined_catalog
~~~~~~~~~~~~~~~~~~~~~~~~~

Generates a combined catalog for VGB, IGB, and DGB sources.

.. code-block:: python

    combined_catalog = analysis.generate_combined_catalog(
        vgb_catalog=vgb_data,
        igb_catalog=igb_data,
        dgb_catalog=dgb_data
    )

**Parameters**:
- `vgb_catalog` *(pd.DataFrame)*: Catalog of VGB sources.
- `igb_catalog` *(pd.DataFrame)*: Catalog of IGB sources.
- `dgb_catalog` *(pd.DataFrame)*: Catalog of DGB sources.

**Returns**:
- `pd.DataFrame`: Combined catalog containing data for all sources.

Main Script for Sangria Analysis
--------------------------------

Overview
~~~~~~~~

The `Main_Sangria_Analysis.py` script orchestrates the entire pipeline for analyzing Galactic Binary data using the `SangriaAnalysis` class. It processes data from multiple team submissions, generates catalogs for different source populations, applies spectral analysis, fits power-law models, and produces detailed visualizations.

Workflow
~~~~~~~~

The main script follows these steps:

1. **Initialization**:
   - Load team submissions.
   - Set up paths for saving results.
   
2. **Catalog Generation**:
   - Create catalogs for Verification Galactic Binaries (VGB), Isolated Galactic Binaries (IGB), and Detached Galactic Binaries (DGB).

3. **Visualization**:
   - Generate plots for frequency vs amplitude, SNR vs frequency, sky positions, and more.

4. **Model Fitting**:
   - Apply power-law fits to source data and visualize the results.

5. **Combined Analysis**:
   - Generate combined plots and catalogs for all sources.

Dependencies
~~~~~~~~~~~~

This script depends on:
- `numpy`
- `pandas`
- `matplotlib`
- `Sangria_Analysis` (custom module)

Usage
~~~~~

Run the script from the command line:

.. code-block:: bash

    python Main_Sangria_Analysis.py

**Expected Outputs**:
- CSV files for VGB, IGB, and DGB catalogs.
- Plots for frequency, amplitude, SNR, and sky positions.
- Power-law fit results and summary files.

---

Script Breakdown
~~~~~~~~~~~~~~~~

**Initialization**

The script begins by initializing the `SangriaAnalysis` class with the working directory, source folder, and team submissions.

.. code-block:: python

    submissions = ["APC", "USA", "ETH", "GEE", "AEI"]
    analysis = SangriaAnalysis(
        workdir="/home/gboileau/Documents/Postdoc/Data",
        src_folder="Figure/",
        submissions=submissions
    )

**Description**:
- `submissions`: List of team submission names.
- `workdir`: Path to the directory containing input data and results.
- `src_folder`: Path for saving plots and outputs.

**load_gb_teams**

Loads the team submissions and initializes the `teams` attribute.

.. code-block:: python

    analysis.load_gb_teams()
    print("Teams loaded:", [team['name'] for team in analysis.teams])

**Outputs**:
- `teams`: A list containing data for each team submission.

---

Catalog Generation
~~~~~~~~~~~~~~~~~~

**generate_vgb_catalog**

Creates a catalog for Verification Galactic Binaries (VGB).

.. code-block:: python

    vgb_catalog = analysis.generate_vgb_catalog(hdf5_file="vgb_data.h5", output_csv="VGB_catalog.csv")

**Outputs**:
- CSV file: `VGB_catalog.csv` containing frequencies, amplitudes, SNR, and more.

**generate_igb_catalog**

Creates a catalog for Isolated Galactic Binaries (IGB).

.. code-block:: python

    igb_catalog = analysis.generate_igb_catalog(hdf5_file="igb_data.h5", output_csv="IGB_catalog.csv")

**generate_dgb_catalog**

Creates a catalog for Detached Galactic Binaries (DGB) with a minimum SNR threshold.

.. code-block:: python

    dgb_catalog = analysis.generate_dgb_catalog(hdf5_file="dgb_data.h5", output_csv="DGB_catalog.csv", snr_threshold=7)

**Outputs**:
- CSV file: `DGB_catalog.csv` with filtered sources based on the SNR threshold.

---

Visualization
~~~~~~~~~~~~~

**plot_team_submissions**

Generates a plot of team submissions for frequency vs amplitude.

.. code-block:: python

    team_plot_file = "Figure/team_submissions.png"
    analysis.plot_team_submissions(output_file=team_plot_file)

**Outputs**:
- PNG file: `team_submissions.png` comparing team submissions.

**plot_frequencies_amplitudes**

Plots combined frequency vs amplitude data for all sources.

.. code-block:: python

    freq_amp_plot_file = "Figure/frequencies_amplitudes.png"
    analysis.plot_frequencies_amplitudes(
        df=pd.concat([vgb_catalog, igb_catalog, dgb_catalog]),
        noise_curve=analysis.Sn,
        output_file=freq_amp_plot_file
    )

**Outputs**:
- PNG file: `frequencies_amplitudes.png`.

**plot_characteristic_strain**

Generates a characteristic strain plot for VGB sources.

.. code-block:: python

    analysis.plot_characteristic_strain(
        GB=analysis.teams,
        Fre_vgb=vgb_catalog["Frequency"],
        Amp_vgb=vgb_catalog["Amplitude"],
        Name_vgb=vgb_catalog["Name"],
        SNR_vgb=vgb_catalog["SNR"],
        SrcFolder="Figure/",
        Sn=analysis.Sn,
        output_file="Strain_VGB.png"
    )

**Outputs**:
- PNG file: `Strain_VGB.png`.

**plot_sky_positions**

Plots the sky positions for all sources.

.. code-block:: python

    analysis.plot_sky_positions(
        GB=analysis.teams,
        Lon_vgb=vgb_catalog["Longitude"],
        Lat_vgb=vgb_catalog["Latitude"],
        Name_vgb=vgb_catalog["Name"],
        Type_vgb=vgb_catalog["Type"],
        Markers={"AMCVn": "x", "DWD": "o", "sdB": "s", "UCXB": "*"},
        SrcFolder="Figure/",
        output_file="sky_positions.png"
    )

**Outputs**:
- PNG file: `sky_positions.png`.

---

Model Fitting
~~~~~~~~~~~~~

**fit_and_plot_power_law_vgb**

Fits a power-law model to VGB data and visualizes the results.

.. code-block:: python

    vgb_fit_file = "Figure/f_fdot_fit_vgb.png"
    analysis.fit_and_plot_power_law_vgb(
        fre_vgb=vgb_catalog["Frequency"],
        fdot_vgb=vgb_catalog["fdot"],
        names_vgb=vgb_catalog["Name"],
        exclusions=["4U1820-30", "ESCet", "ZTFj2243"],
        output_path=vgb_fit_file
    )

**Outputs**:
- PNG file: `f_fdot_fit_vgb.png`.

**fit_and_plot_all_sources**

Fits power-law models for all sources (VGB, IGB, DGB) and generates a combined plot.

.. code-block:: python

    all_sources_fit_file = "Figure/FIT_symlog_f_fdot.png"
    analysis.fit_and_plot_all_sources(
        GB=analysis.teams,
        fre_dgb=dgb_catalog["Frequency"],
        fdot_dgb=dgb_catalog["fdot"],
        fre_igb=igb_catalog["Frequency"],
        fdot_igb=igb_catalog["fdot"],
        fre_vgb=vgb_catalog["Frequency"],
        fdot_vgb=vgb_catalog["fdot"],
        names_vgb=vgb_catalog["Name"],
        output_path=all_sources_fit_file
    )

**Outputs**:
- PNG file: `FIT_symlog_f_fdot.png`.

---

Combined Analysis
~~~~~~~~~~~~~~~~~

**generate_combined_catalog**

Combines the VGB, IGB, and DGB catalogs into a single catalog.

.. code-block:: python

    combined_catalog = analysis.generate_combined_catalog(
        vgb_catalog=vgb_catalog,
        igb_catalog=igb_catalog,
        dgb_catalog=dgb_catalog
    )

**Outputs**:
- `pd.DataFrame`: Combined catalog for all sources.

**generate_combined_snr_plot**

Creates a combined plot of SNR vs Frequency for VGB, IGB, and DGB sources.

.. code-block:: python

    analysis.generate_combined_snr_plot(
        Fre_vgb=vgb_catalog["Frequency"],
        SNR_vgb=vgb_catalog["SNR"],
        Fre_igb=igb_catalog["Frequency"],
        SNR_igb=igb_catalog["SNR"],
        Fre_dgb=dgb_catalog["Frequency"],
        SNR_dgb=dgb_catalog["SNR"],
        output_file="combined_snr_plot.png"
    )

**Outputs**:
- PNG file: `combined_snr_plot.png`.

---

Execution
~~~~~~~~~

Run the script to process Galactic Binary data and generate all outputs.

**Workflow Summary**:
1. Initialize `SangriaAnalysis` and load team submissions.
2. Generate catalogs for VGB, IGB, and DGB sources.
3. Create visualizations for frequency, amplitude, SNR, and sky positions.
4. Fit power-law models and save the results.
5. Generate combined plots and export data.

**Expected Output Files**:
- CSV: `VGB_catalog.csv`, `IGB_catalog.csv`, `DGB_catalog.csv`.
- PNG: Multiple plots for visualizations.
- JSON: Combined results (if applicable).



