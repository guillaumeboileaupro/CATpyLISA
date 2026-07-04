Main Script for Sangria Analysis
=================================

Overview
--------

The `Main_Sangria_Analysis.py` script orchestrates the entire pipeline for analyzing Galactic Binary data using the `SangriaAnalysis` class. It processes data from multiple team submissions, generates catalogs for different source populations, applies spectral analysis, fits power-law models, and produces detailed visualizations.

Workflow
--------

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
------------

This script depends on:
- `numpy`
- `pandas`
- `matplotlib`
- `Sangria_Analysis` (custom module)

Usage
-----

Run the script from the command line:

.. code-block:: bash

    python Main_Sangria_Analysis.py

**Expected Outputs**:
- CSV files for VGB, IGB, and DGB catalogs.
- Plots for frequency, amplitude, SNR, and sky positions.
- Power-law fit results and summary files.

---

Script Breakdown
----------------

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
------------------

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
-------------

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
-------------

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
-----------------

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
---------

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

