Prior Module Documentation
==========================

Introduction and Context
++++++++++++++++++++++++

Purpose and Scope
-----------------
The **Prior** framework provides tools to apply astrophysical priors and validate catalogs submitted by multiple teams. It is specifically designed for gravitational wave data analysis, with an emphasis on ensuring consistency in parameter constraints, such as frequency, amplitude, and signal-to-noise ratios (SNR).

This module works seamlessly with `GBEval` objects to extract, process, and validate astrophysical data, applying configurable constraints dynamically across different teams and submissions.

Key Concepts
------------
- **Astrophysical Priors**: Constraints derived from theoretical and observational knowledge to validate astrophysical data.
- **SNR (Signal-to-Noise Ratio)**: A key metric for determining the detectability of gravitational wave signals.
- **Frequency Derivative (fdot)**: Represents the change in frequency over time, used as an indicator of source dynamics.
- **Amplitude Constraints**: Validate signal strength against noise thresholds and theoretical bounds.

Workflow Overview
-----------------
The workflow for applying priors and analyzing catalogs includes the following steps:

1. **Initialization**:
   - Set up the working environment and configure constants using the `Prior` class.
   
2. **Catalog Loading**:
   - Extract data such as frequency, amplitude, and SNR from team catalogs using `GBEval`.

3. **Application of Priors**:
   - Validate data against frequency derivative and amplitude constraints.
   - Apply SNR thresholds to filter observable sources.

4. **Result Analysis and Visualization**:
   - Generate masks, plots, and detailed output for each team's submission.

---

Input Data Structure
++++++++++++++++++++

The module expects input catalogs structured as `GBEval` objects or CSV/NPZ files containing the following fields:

- **Frequency** (*float*): Gravitational wave frequency in Hz.
- **Amplitude** (*float*): Signal amplitude in dimensionless units.
- **Frequency Derivative (fdot)** (*float*): Time derivative of frequency in Hz/s.
- **Ecliptic Latitude** (*float*): Source location in radians.
- **Ecliptic Longitude** (*float*): Source location in radians.
- **Inclination** (*float*): Angle of the binary's orbital plane relative to the observer in radians.
- **Signal-to-Noise Ratio (SNR)** (*float*): Ratio of signal strength to noise.

For example, a typical row in the catalog might look like:

.. code-block:: text

    Frequency,Amplitude,FreqDerivative,EclLat,EclLon,Inclination,SNR
    1e-3,1e-21,1e-18,0.5,1.0,0.7,25



Output Data Structure
+++++++++++++++++++++

The module produces cleaned and validated data stored in CSV files. Additionally, it generates visualizations for analysis. The output data structure includes:

Structure
---------

- **Cleaned Catalogs**:
  - Contains validated entries with parameters such as frequency, amplitude, and SNR.
  - Filters applied to remove outliers and invalid data points.

- **Figures**:
  - Scatter plots and histograms visualizing parameter distributions and recovery rates.

The folder structure for outputs is organized as follows:

.. code-block::

    Prior_Results/
    ├── Data/
    │   ├── Team1.csv
    │   ├── Team2.csv
    ├── Figures/
    │   ├── Frequency_vs_SNR.png
    │   ├── Amplitude_Distribution.png
    │   ├── SNR_vs_Frequency.png
    │   ├── Amplitude_vs_Frequency.png

Output Files
------------
1. **Cleaned Catalogs**:
    - **Path**: `Prior_Results/Data/`
    - **Format**: CSV files containing validated data for each team.
    - **Columns**:
        - `Frequency` (*float*): Gravitational wave frequency (Hz).
        - `Amplitude` (*float*): Signal amplitude.
        - `FreqDerivative` (*float*): Time derivative of frequency (Hz/s).
        - `SNR` (*float*): Signal-to-noise ratio.
        - `Observability` (*bool*): Indicates whether the source meets SNR and amplitude criteria.

    Example:

    .. code-block:: text

        Frequency,Amplitude,FreqDerivative,SNR,Observability
        1e-3,1e-21,1e-18,25,True
        2e-3,5e-22,5e-19,15,False

2. **Visualization Outputs**:
    - **Path**: `Prior_Results/Figures/`
    - **Purpose**: Provide graphical representations of the cleaned and validated data.
    - **Types**:
        - **Frequency vs. SNR**: Shows the distribution of frequencies against their signal-to-noise ratios.
        - **Amplitude Distribution**: Highlights the range of amplitudes present in the catalogs.
        - **Fdot vs. Frequency**: Visualizes frequency derivatives against frequencies.
        - **SNR vs. Frequency**: Plots SNR against frequency to analyze signal detectability.
        - **Amplitude vs. Frequency**: Shows the relationship between amplitude and frequency for sources.

Prior Class
+++++++++++

Overview
--------
The `Prior` class provides tools for initializing constants, applying priors, and validating astrophysical data from multiple submissions. It is designed to be modular, flexible, and compatible with different team catalogs.

Methods
-------
The following methods are part of the `Prior` class and are explained in detail below:

__init__
~~~~~~~~
Initializes the `Prior` class with directories and configuration constants.

**Parameters**:
  - `workdir` (*str*): Path to the working directory for storing and accessing data.
  - `src_folder` (*str*): Path to the directory where results will be saved.
  - `close_plots` (*bool*, optional): Whether to close plots automatically after generation. Default is `False`.

**Returns**:
  - None.

**Purpose**:
  Sets up the environment for applying priors, processing submissions, and generating results.

**Example**:
  .. code-block:: python

      pr = Prior("/data/workdir", "/data/results", close_plots=True)


_initialize_constants
~~~~~~~~~~~~~~~~~~~~~
Sets up physical constants required for calculations.

- **Parameters**:  None.

- **Returns**:  `dict`: Dictionary containing initialized constants:
  
    - `c` (*float*): Speed of light in m/s.
    - `G` (*float*): Gravitational constant in m³/kg/s².
    - `Msun` (*float*): Solar mass in kg.
    - `pc` (*float*): Parsec in meters.
    - `Tobs` (*float*): Observation time in seconds (default: one year).
    - `A` (*float*): Scaling constant for noise models.

- **Purpose**:
  Centralizes constants to ensure consistency across all calculations.

- **Example**:
  .. code-block:: python

      constants = pr._initialize_constants()
      print(constants["c"])  # Outputs the speed of light in m/s


update_constants
~~~~~~~~~~~~~~~~

Updates specific constants dynamically for recalculations.

**Parameters**:
  
  - `updates` (*dict*): Dictionary of constants to update. Keys must match those in `self.constants`.

**Returns**:
  - None.

**Raises**:
  - `KeyError`: If a constant name in `updates` does not exist in `self.constants`.

**Purpose**:
  Provides flexibility to adapt constants dynamically without reinitializing the class.

**Example**:
  .. code-block:: python

      pr.update_constants({"Tobs": 86400, "A": 1e-44})


calculate_fdoubledot_and_noise
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Calculates the second frequency derivative (`fdoubledot`) and noise spectrum.

**Parameters**:

  - `freq` (*array*): Frequency array for the submission.
  - `freq_derivative` (*array*): Frequency derivative array for the submission.
  - `gb` (*GBEval*): GBEval instance containing team-specific data.

**Returns**:  `dict`: Dictionary containing:
  - `fdoubledot` (*array*): Second derivative of frequency.
  - `noise_spectrum` (*array*): Noise spectrum values.

**Purpose**:

  Evaluates `fdoubledot` for astrophysical sources and retrieves noise spectrum values for further calculations.

**Example**:
  .. code-block:: python

      results = pr.calculate_fdoubledot_and_noise(freq, freq_derivative, gb)
      print(results["fdoubledot"])

---

check_prior_fdot_bounds
~~~~~~~~~~~~~~~~~~~~~~~
Validates frequency derivatives (`fdot`) against prior bounds.

**Parameters**:

  - `freq` (*array*): Frequency array for the submission.
  - `freq_derivative` (*array*): Frequency derivative array for the submission.
  - `team_constants` (*dict*): Dictionary containing team-specific constants:

    - `C_fdot_Lower`: Scaling constant for the lower bound.
    - `C_fdot_Upper`: Scaling constant for the upper bound.
    - `fdot_slope_lower`: Slope for the lower bound calculation.
    - `fdot_slope_upper`: Slope for the upper bound calculation.

**Returns**:  `dict`: Dictionary containing:
  
    - `fdot_Lowerbound` (*array*): Calculated lower bounds.
    - `fdot_Upperbound` (*array*): Calculated upper bounds.
    - `Masks` (*dict*): Boolean masks for validating `fdot`.

**Purpose**:
  Ensures frequency derivatives fall within specified astrophysical limits.

**Example**:
  .. code-block:: python

      fdot_bounds = pr.check_prior_fdot_bounds(freq, freq_derivative, team_constants)
      print(fdot_bounds["Masks"]["Mask_prior_fdot"])


evaluate_observability
~~~~~~~~~~~~~~~~~~~~~~
Applies SNR thresholds and checks source observability.

**Parameters**:

  - `gb` (*GBEval*): GBEval instance for the submission.
  - `snr_threshold` (*float*): Minimum SNR required for a source to be considered observable.

**Returns**: `dict`: Dictionary containing:
  
    - `SNR_criteria` (*list*): Boolean list indicating sources meeting the SNR threshold.
    - `Observable_criteria` (*list*): Boolean list indicating sources deemed observable.

**Purpose**:
  Filters sources based on SNR thresholds and observability criteria.

**Example**:
  .. code-block:: python

      observability = pr.evaluate_observability(gb, snr_threshold=7)
      print(observability["Observable_criteria"])

Square_SNR_t_phi
~~~~~~~~~~~~~~~~
Calculates the squared SNR with time and phi dependence.

**Parameters**:

  - `amplitude` (*array*): Amplitude of the sources.
  - `ecliptic_lat` (*array*): Ecliptic latitude values in radians.
  - `inclination` (*array*): Inclination values in radians.
  - `noise_spectrum` (*array*): Noise spectrum values.

**Returns**:

  - `array`: Squared SNR values.

**Purpose**:
  Computes the SNR contribution for sources based on their amplitude, location, and inclination.

**Example**:
  .. code-block:: python

      SNR_t_phi = pr.Square_SNR_t_phi(amplitude, ecliptic_lat, inclination, noise_spectrum)
      print(SNR_t_phi)

Square_SNR_t_phi_iota
~~~~~~~~~~~~~~~~~~~~~
Calculates the squared SNR with time, phi, and iota dependence.

**Parameters**:

  - `amplitude` (*array*): Amplitude of the sources.
  - `ecliptic_lat` (*array*): Ecliptic latitude values in radians.
  - `noise_spectrum` (*array*): Noise spectrum values.

**Returns**:

- `array`: Squared SNR values.

**Example**:
  .. code-block:: python

      SNR_t_phi_iota = pr.Square_SNR_t_phi_iota(amplitude, ecliptic_lat, noise_spectrum)
      print(SNR_t_phi_iota)


Square_SNR_t_phi_b
~~~~~~~~~~~~~~~~~~
Calculates the squared SNR with time, phi, and b dependence.

**Parameters**:

  - `amplitude` (*array*): Amplitude of the sources.
  - `inclination` (*array*): Inclination values in radians.
  - `noise_spectrum` (*array*): Noise spectrum values.

**Returns**:

 - `array`: Squared SNR values.

**Example**:
  .. code-block:: python

      SNR_t_phi_b = pr.Square_SNR_t_phi_b(amplitude, inclination, noise_spectrum)
      print(SNR_t_phi_b)


Square_SNR_t_phi_b_iota
~~~~~~~~~~~~~~~~~~~~~~~
Calculates the squared SNR with time, phi, b, and iota dependence.

**Parameters**:

  - `amplitude` (*array*): Amplitude of the sources.
  - `noise_spectrum` (*array*): Noise spectrum values.

**Returns**:

  - `array`: Squared SNR values.

**Example**:
  .. code-block:: python

      SNR_t_phi_b_iota = pr.Square_SNR_t_phi_b_iota(amplitude, noise_spectrum)
      print(SNR_t_phi_b_iota)

hc_approx
~~~~~~~~~

Approximates the characteristic strain.

- **Parameters**:

  - `amplitude` (*array*): Amplitude of the sources.
  - `ecliptic_lat` (*array*): Ecliptic latitude values in radians.
  - `inclination` (*array*): Inclination values in radians.
  - `freq` (*array*): Frequency array.

- **Returns**:
  
  - `array`: Characteristic strain values.

- **Purpose**:
  Provides an estimation of the characteristic strain for astrophysical sources.

- **Example**:
  .. code-block:: python

      hc = pr.hc_approx(amplitude, ecliptic_lat, inclination, freq)
      print(hc)
      
Observe_true
~~~~~~~~~~~~
Evaluates whether sources are observable based on their SNR and frequency criteria.

- **Parameters**:
  
  - `frequency` (*array*): Frequency array of the sources in Hz.
  - `amplitude` (*array*): Amplitude array of the sources.
  - `SNR_criteria` (*list*): Boolean list indicating if SNR exceeds the threshold.
  - `snr_threshold` (*float*): Minimum SNR required for observability.

- **Returns**:
  
  - `list`: Boolean list indicating if each source is observable.

- **Purpose**:
  Combines frequency, amplitude, and SNR criteria to determine observability.

- **Example**:
  .. code-block:: python

generate_fdot_vs_frequency_plot
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Creates a plot of frequency derivatives (`fdot`) vs. frequency.

- **Parameters**:

  - `gb` (*GBEval*): GBEval instance for the team.
  - `team_name` (*str*): Name of the team.
  - `results` (*dict*): Results containing `fdot` calculations.
  - `close` (*bool*, optional): Whether to close the plot after saving. Default is `True`.

- **Returns**:
  - None.

- **Purpose**:
  Visualizes the relationship between frequency derivatives and frequency, providing insights into source dynamics.

- **Example**:
  .. code-block:: python

      pr.generate_fdot_vs_frequency_plot(gb, "apc-l2it", results, close=True)



generate_amplitude_vs_frequency_plot
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates a plot of amplitude vs. frequency for the catalog.

- **Parameters**:
  
  - `gb` (*GBEval*): GBEval instance for the team.
  - `team_name` (*str*): Name of the team.
  - `results` (*dict*): Results containing amplitude calculations.
  - `close` (*bool*, optional): Whether to close the plot after saving. Default is `True`.

- **Returns**:
  - None.

- **Purpose**:
  Provides a graphical representation of how signal amplitudes vary with frequency.

- **Example**:
  .. code-block:: python

      pr.generate_amplitude_vs_frequency_plot(gb, "eth", results, close=True)

---

generate_snr_vs_frequency_plot
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Creates a plot of SNR vs. frequency for the catalog.

- **Parameters**:
  - `gb` (*GBEval*): GBEval instance for the team.
  - `team_name` (*str*): Name of the team.
  - `results` (*dict*): Results containing SNR calculations.
  - `close` (*bool*, optional): Whether to close the plot after saving. Default is `True`.

- **Returns**:
  - None.

- **Purpose**:
  Visualizes the distribution of SNR values across different frequencies.

- **Example**:
  .. code-block:: python

      pr.generate_snr_vs_frequency_plot(gb, "msfc-montana", results, close=True)

---

generate_lambda_vs_frequency_plot
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates a plot of lambda vs. frequency for the catalog.

- **Parameters**:
  - `gb` (*GBEval*): GBEval instance for the team.
  - `team_name` (*str*): Name of the team.
  - `results` (*dict*): Results containing lambda calculations.
  - `close` (*bool*, optional): Whether to close the plot after saving. Default is `True`.

- **Returns**:
  - None.

- **Purpose**:
  Highlights the relationship between lambda (orbital parameter) and frequency.

- **Example**:
  .. code-block:: python

      pr.generate_lambda_vs_frequency_plot(gb, "erebor", results, close=True)


generate_cosiota_vs_frequency_plot
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Creates a plot of `cos(iota)` vs. frequency for the catalog.

- **Parameters**:
  - `gb` (*GBEval*): GBEval instance for the team.
  - `team_name` (*str*): Name of the team.
  - `results` (*dict*): Results containing `cos(iota)` calculations.
  - `close` (*bool*, optional): Whether to close the plot after saving. Default is `True`.

- **Returns**:
  - None.

- **Purpose**:
  Explores how `cos(iota)` values vary with frequency.

- **Example**:
  .. code-block:: python

      pr.generate_cosiota_vs_frequency_plot(gb, "Gee-moo", results, close=True)


generate_psi_vs_frequency_plot
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Creates a plot of psi (polarization angle) vs. frequency.

- **Parameters**:
  
  - `gb` (*GBEval*): GBEval instance for the team.
  - `team_name` (*str*): Name of the team.
  - `results` (*dict*): Results containing psi calculations.
  - `close` (*bool*, optional): Whether to close the plot after saving. Default is `True`.

- **Returns**:
  - None.

- **Purpose**:
  Visualizes the relationship between psi and frequency.

- **Example**:
  .. code-block:: python

      pr.generate_psi_vs_frequency_plot(gb, "apc-l2it", results, close=True)
      observable = pr.Observe_true(freq, amp, SNR_criteria, 7)
      print(observable)

---

frequency_near
~~~~~~~~~~~~~~
Checks whether a frequency is close to a target value within a specified tolerance.

- **Parameters**:
  - `freq` (*array*): Frequency array of the sources.
  - `freq_target` (*float*): Target frequency to compare against.
  - `tolerance` (*float*, optional): Allowed deviation from the target frequency. Default is `1e-4`.

- **Returns**:
  - `list`: Boolean mask indicating which frequencies are near the target.

- **Example**:
  .. code-block:: python

      mask = pr.frequency_near(freq, 1e-3)
      print(mask)


apply_mask_after_removal
~~~~~~~~~~~~~~~~~~~~~~~~
Applies a mask to data after removing specific entries.

- **Parameters**:
  - `data` (*pd.DataFrame*): Input catalog to apply the mask on.
  - `mask` (*array*): Boolean mask indicating which entries to retain.

- **Returns**:
  - `pd.DataFrame`: Masked data.

- **Purpose**:
  Enables efficient removal of invalid or unobservable entries from the catalog.

- **Example**:
  .. code-block:: python

      masked_data = pr.apply_mask_after_removal(data, mask)
      print(masked_data)


check_amplitude_and_parameter_bounds
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Validates amplitudes and additional parameters (e.g., sin(beta), lambda) against their respective bounds.

- **Parameters**:
  - `freq` (*array*): Frequency array of the sources.
  - `amplitude` (*array*): Amplitude array of the sources.
  - `inclination` (*array*): Inclination angle array in radians.
  - `gb` (*GBEval*): GBEval instance for accessing noise spectra.
  - `team_constants` (*dict*): Team-specific constants for amplitude bounds and margins.

- **Returns**: `dict`: Dictionary containing:
    - `Amplitude_Bounds` (*dict*): Lower and upper bounds and validation masks for amplitudes.
    - `Parameter_Bounds` (*dict*): Bounds for parameters like `sin(beta)`, `lambda`, and `cos(iota)`.
    - `Combined_Mask` (*list*): Combined mask for all bounds.

- **Purpose**:
  Applies astrophysical priors to validate amplitudes and related parameters.

- **Example**:
  .. code-block:: python

      results = pr.check_amplitude_and_parameter_bounds(freq, amp, inc, gb, team_constants)
      print(results["Combined_Mask"])


generate_plots
~~~~~~~~~~~~~~
Generates visualizations for validated catalogs and their distributions.

- **Parameters**:
  - `gb` (*GBEval*): GBEval instance for the team.
  - `team_name` (*str*): Name of the team.
  - `results` (*dict*): Results from prior calculations and validations.
  - `close` (*bool*, optional): Whether to close plots automatically after saving. Default is `True`.

- **Returns**:
  - None.

- **Purpose**:
  Creates a set of visualizations including frequency vs. SNR, amplitude distributions, and more.

- **Example**:
  .. code-block:: python

      pr.generate_plots(gb, "apc-l2it", results, close=True)

generate_snr_amplitude_prior_subplot
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates a subplot combining SNR and amplitude prior distributions.

- **Parameters**:
  - `gb` (*GBEval*): GBEval instance for the team.
  - `team_name` (*str*): Name of the team.
  - `results` (*dict*): Results containing SNR and amplitude prior calculations.
  - `close` (*bool*, optional): Whether to close the subplot after saving. Default is `True`.

- **Returns**:
  - None.

- **Purpose**:
  Combines SNR and amplitude distributions into a single visualization for easier analysis.

- **Example**:
  .. code-block:: python

      pr.generate_snr_amplitude_prior_subplot(gb, "eth", results, close=True)


generate_amplitude_prior_plots
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Creates plots for amplitude priors and distributions.

- **Parameters**:
  - `gb` (*GBEval*): GBEval instance for the team.
  - `team_name` (*str*): Name of the team.
  - `results` (*dict*): Results containing amplitude prior calculations.
  - `close` (*bool*, optional): Whether to close the plots after saving. Default is `True`.

- **Returns**:
  - None.

- **Purpose**:
  Visualizes amplitude priors to evaluate source detectability and constraints.

- **Example**:
  .. code-block:: python

      pr.generate_amplitude_prior_plots(gb, "msfc-montana", results, close=True)

---

apply_snr_criteria
~~~~~~~~~~~~~~~~~~
Applies SNR thresholds to identify sources that meet the criteria.

- **Parameters**:
  - `gb` (*GBEval*): GBEval instance containing source data.
  - `snr_threshold` (*float*): Minimum SNR required for a source to pass the criteria.

- **Returns**: `dict`: Dictionary containing:
  - `SNR_criteria` (*list*): Boolean list indicating if SNR exceeds the threshold.

- **Purpose**:
  Filters sources based on their SNR values to identify detectable sources.

- **Example**:
  .. code-block:: python

      snr_results = pr.apply_snr_criteria(gb, snr_threshold=7)
      print(snr_results["SNR_criteria"])


process_submission
~~~~~~~~~~~~~~~~~~
Processes a single submission to apply priors, validate data, and calculate results.


**Parameters**:
  - `gb` (*GBEval*): GBEval instance containing the submission data.
  - `freq` (*array*): Frequency array for the submission.
  - `freq_derivative` (*array*): Frequency derivative array for the submission.
  - `amplitude` (*array*): Amplitude array for the submission.
  - `team_constants` (*dict*): Team-specific constants for priors and thresholds.

**Returns**: `dict`: Consolidated results of prior calculations and validations, including:
    - `fdoubledot_and_noise`
    - `snr_and_hc`
    - `observability`
    - `prior_bounds_fdot`
    - `prior_bounds_amplitude`

**Purpose**:
  Orchestrates the application of priors and validations for a single team submission.

**Example**:
  .. code-block:: python

      results = pr.process_submission(gb, freq, freq_derivative, amplitude, team_constants)
      print(results["prior_bounds_fdot"])
 
calculate_physical_properties
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Calculates physical properties such as chirp mass and luminosity distance for astrophysical sources.

**Parameters**:
  - `freq` (*array*): Frequency array in Hz.
  - `freq_derivative` (*array*): Frequency derivative array in Hz/s.
  - `amplitude` (*array*): Amplitude array of the sources.

**Returns**:
  - `dict`: Dictionary containing:
    - `MChirp` (*array*): Chirp mass of the sources.
    - `DL` (*array*): Luminosity distance of the sources.

**Purpose**:
  Provides key physical parameters to characterize gravitational wave sources.

**Example**:
  .. code-block:: python

      physical_properties = pr.calculate_physical_properties(freq, freq_derivative, amplitude)
      print(physical_properties["MChirp"])


generate_plots
~~~~~~~~~~~~~~
Generates all visualization outputs for a given submission.

**Parameters**:
  - `gb` (*GBEval*): GBEval instance for the team.
  - `team_name` (*str*): Name of the team.
  - `results` (*dict*): Dictionary containing the results of prior calculations.
  - `close` (*bool*, optional): Whether to close plots after saving. Default is `True`.

**Returns**:
  - None.

**Purpose**:
  Generates a comprehensive set of plots, including frequency vs. SNR, amplitude distributions, and more.

**Example**:
  .. code-block:: python

      pr.generate_plots(gb, "apc-l2it", results, close=True)

---

apply_prior_bounds
~~~~~~~~~~~~~~~~~~
Applies prior bounds to evaluate valid ranges for specific astrophysical parameters.

**Parameters**:
  - `freq` (*array*): Frequency array.
  - `freq_derivative` (*array*): Frequency derivative array.
  - `team_constants` (*dict*): Team-specific constants defining the bounds.

**Returns**:
  - `dict`: Contains masks and bounds for validation:
    - `fdot_Lowerbound` (*array*): Lower bound for frequency derivative.
    - `fdot_Upperbound` (*array*): Upper bound for frequency derivative.
    - `Mask_prior_fdot_low` (*list*): Mask for values below the lower bound.
    - `Mask_prior_fdot_up` (*list*): Mask for values above the upper bound.

**Purpose**:
  Validates astrophysical parameters against prior bounds specific to each team.

**Example**:
  .. code-block:: python

      prior_bounds = pr.apply_prior_bounds(freq, freq_derivative, team_constants)
      print(prior_bounds["Mask_prior_fdot_low"])



calculate_snr_and_hc
~~~~~~~~~~~~~~~~~~~~
Calculates SNR and characteristic strain (hc) for astrophysical sources.

**Parameters**:
  - `freq` (*array*): Frequency array.
  - `freq_derivative` (*array*): Frequency derivative array.
  - `amplitude` (*array*): Amplitude array of the sources.

**Returns**:
  - `dict`: Contains SNR and hc calculations:
    - `SNR` (*array*): Signal-to-noise ratio.
    - `hc` (*array*): Characteristic strain.

**Purpose**:
  Evaluates the detectability and strain characteristics of sources.

**Example**:
  .. code-block:: python

      snr_and_hc = pr.calculate_snr_and_hc(freq, freq_derivative, amplitude)
      print(snr_and_hc["SNR"])


Workflow and Usage
++++++++++++++++++

Introduction
------------
This section explains the typical workflow for using the `Prior` module with multiple team submissions. It outlines the steps involved in applying priors, validating data, and generating results.

Step-by-Step Workflow
----------------------
1. **Initialization**:
    - Create an instance of the `Prior` class, specifying directories and configurations.
    - Optionally update constants dynamically.

2. **Catalog Loading**:
    - Use `GBEval` objects to load team-specific data catalogs.

3. **Priors Application**:
    - Apply prior constraints to frequency derivatives (`fdot`), amplitudes, and observability criteria.

4. **Results Generation**:
    - Generate masks, plots, and cleaned catalogs for each team submission.

Example Workflow
----------------
.. code-block:: python

    from Prior import Prior
    from GalacticBinaries.gbeval import GBEval

    workdir = "/path/to/workdir"
    src_folder = f"{workdir}/Figures/Prior"
    pr = Prior(workdir, src_folder)

    gb_submissions = {
        "team1": GBEval("team1", workdir),
        "team2": GBEval("team2", workdir)
    }

    for team_name, gb in gb_submissions.items():
        freq = gb.sub_cat["Frequency"]
        freq_derivative = gb.sub_cat["FrequencyDerivative"]
        amplitude = gb.sub_cat["Amplitude"]
        team_constants = {
            "C_fdot_Lower": 1e-5,
            "C_fdot_Upper": 1.25e-6,
            "fdot_slope_lower": 15 / 3,
            "fdot_slope_upper": 11 / 3
        }

        results = pr.process_submission(gb, freq, freq_derivative, amplitude, team_constants)
        pr.generate_plots(gb, team_name, results, close=True)

Main Script: main_prior.py
++++++++++++++++++++++++++

Overview
--------
The `main_prior.py` script is designed to orchestrate the application of priors across multiple team submissions. It integrates the `Prior` class and uses `GBEval` objects to process astrophysical data, validate priors, and generate results.

Description
-----------
The script performs the following tasks:
- Initializes the working environment and directories.
- Loads data catalogs for each team using `GBEval`.
- Defines team-specific constants for prior application.
- Processes each submission to apply priors and validate data.
- Generates results, including cleaned catalogs and visualizations.

Detailed Explanation
--------------------
The script starts by importing the necessary modules and initializing the `Prior` class with paths for storing results.

.. code-block:: python

    from GalacticBinaries.gbeval import GBEval
    from Prior import Prior

    workdir = "/path/to/workdir"
    src_folder = f"{workdir}/Figures/Prior"
    pr = Prior(workdir, src_folder)

Team submissions are loaded into a dictionary, where each team is associated with its corresponding `GBEval` object.

.. code-block:: python

    gb_submissions = {
        "apc-l2it": GBEval("apc-l2it", workdir),
        "eth": GBEval("eth", workdir),
        "msfc-montana": GBEval("msfc-montana", workdir)
    }

Submission-specific constants are defined, including bounds for frequency derivatives and thresholds for SNR.

.. code-block:: python

    submission_constants = {
        "apc-l2it": {"C_fdot_Lower": 1e-5, "C_fdot_Upper": 1.25e-6, "snr_threshold": 7},
        "eth": {"C_fdot_Lower": -5e-6, "C_fdot_Upper": 0.82e-6, "snr_threshold": 7},
        "msfc-montana": {"C_fdot_Lower": -5e-6, "C_fdot_Upper": 1.0e-6, "snr_threshold": 7}
    }

The script processes each submission by applying priors and generating results.

.. code-block:: python

    results_by_team = {}
    for team_name, gb in gb_submissions.items():
        freq = gb.sub_cat["Frequency"]
        freq_derivative = gb.sub_cat["FrequencyDerivative"]
        amplitude = gb.sub_cat["Amplitude"]
        team_constants = submission_constants[team_name]

        results = pr.process_submission(gb, freq, freq_derivative, amplitude, team_constants)
        results_by_team[team_name] = results

        pr.generate_plots(gb, team_name, results)

The `results_by_team` dictionary contains processed results for each submission.

.. code-block:: python

    print(results_by_team)

Results include:
- Validation masks for frequency derivatives and amplitudes.
- Observability criteria based on SNR thresholds.
- Cleaned data and corresponding visualizations.

Usage Example
-------------
The script can be executed directly to process all submissions and generate results:

.. code-block:: console

    python main_prior.py

Make sure the working directory and team submissions are correctly configured before running the script.
      
