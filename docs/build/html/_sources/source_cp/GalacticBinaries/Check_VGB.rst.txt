===================================
 CheckVBFusion Class Documentation
===================================

Overview
++++++++
The `CheckVBFusion` class facilitates the analysis, visualization, and comparison of Verification Binaries (VB) across multiple submissions.

Methods
+++++++

ParamsposteriorVGB Method
--------------------------

Generates and saves posterior distribution plots for specified parameters.

**Usage**:

.. code-block:: python

    fusion_checker.ParamsposteriorVGB(
        nstd=3,
        name1="APC",
        name2="VGB",
        Params_set_index=0,
        index_cat_1_2=5
    )

**Parameters**:
- `nstd` *(int)*: Number of standard deviations for thresholding.
- `name1` *(str)*: First submission name.
- `name2` *(str)*: Second submission name.
- `Params_set_index` *(int)*: Index of parameter set.
- `index_cat_1_2` *(int)*: Matched category index.

**Returns**:
None

**Side Effects**:
- Saves plots to the specified folder.

---

get_Name_Cat
~~~~~~~~~~~~
Matches categories from the provided dataset with corresponding VB names.

**Usage**:

.. code-block:: python

    name_cat = fusion_checker.get_Name_Cat(cat, Fre_vgb, Name_vgb)

**Parameters**:
- `cat` *(pd.DataFrame)*: Category data containing frequencies.
- `Fre_vgb` *(np.ndarray)*: Array of VB frequencies.
- `Name_vgb` *(np.ndarray)*: Array of VB names.

**Returns**:
- `np.ndarray`: VB names for each category frequency.

---

get_Criteria_Cat
~~~~~~~~~~~~~~~~
Determines indices of the nearest VB frequencies for each category.

**Usage**:

.. code-block:: python

    criteria_cat = fusion_checker.get_Criteria_Cat(cat, Fre_vgb)

**Parameters**:
- `cat` *(pd.DataFrame)*: Category data.
- `Fre_vgb` *(np.ndarray)*: VB frequencies.

**Returns**:
- `np.ndarray`: Indices of nearest VB frequencies.

---

add_error_ellipse
~~~~~~~~~~~~~~~~~
Adds error ellipses to a plot for visualizing uncertainties.

**Usage**:

.. code-block:: python

    fusion_checker.add_error_ellipse(ax, x, y, xerr, yerr, color)

**Parameters**:
- `ax` *(matplotlib.axes.Axes)*: Plot axes.
- `x` *(np.ndarray)*: X-coordinates of ellipse centers.
- `y` *(np.ndarray)*: Y-coordinates of ellipse centers.
- `xerr` *(np.ndarray)*: X-direction errors.
- `yerr` *(np.ndarray)*: Y-direction errors.
- `color` *(str)*: Ellipse edge color.

**Returns**:
None

---

load_team_data
~~~~~~~~~~~~~~
Loads team data for comparison.

**Usage**:

.. code-block:: python

    fusion_checker.load_team_data()

**Parameters**:
None

**Returns**:
None

---

plot_vgb_for_submission
~~~~~~~~~~~~~~~~~~~~~~~
Plots VB amplitude versus frequency for a given submission.

**Usage**:

.. code-block:: python

    fusion_checker.plot_vgb_for_submission(team_name, dfVGB, output_file)

**Parameters**:
- `team_name` *(str)*: Name of the team.
- `dfVGB` *(pd.DataFrame)*: DataFrame containing VB data.
- `output_file` *(str)*: File path to save the plot.

**Returns**:
None

---

plot_sky_positions
~~~~~~~~~~~~~~~~~~
Plots sky positions of VBs for a given team.

**Usage**:

.. code-block:: python

    fusion_checker.plot_sky_positions(team_name, dfVGB, output_file)

**Parameters**:
- `team_name` *(str)*: Team name.
- `dfVGB` *(pd.DataFrame)*: VB data.
- `output_file` *(str)*: File path to save the plot.

**Returns**:
None

process_submission_data
~~~~~~~~~~~~~~~~~~~~~~~
Processes data for a given submission and a specific analysis case.

**Usage**:

.. code-block:: python

    result = fusion_checker.process_submission_data(
        submission="APC",
        case="f_A",
        file_mapping={
            "f_A": "/path/to/APC/Fre_Amp_apc-l2it_Verification.csv"
        }
    )

**Parameters**:
- `submission` *(str)*: Name of the submission (e.g., 'APC', 'USA').
- `case` *(str)*: The specific analysis case (e.g., 'f_A', 'SNR').
- `file_mapping` *(dict)*: Dictionary mapping cases to file paths.
- `custom_error_data` *(list, optional)*: Custom error data to modify the 'Error_Amplitude' column.

**Returns**:
- `dict`: Contains processed data (`cat` and `name`).
- `None`: If file path is not found.

---

plot_posteriors_VGB
~~~~~~~~~~~~~~~~~~~
Generates posterior plots for Verification Binaries (VB) comparison.

**Usage**:

.. code-block:: python

    fusion_checker.plot_posteriors_VGB(
        index_cat_1=0,
        gb1=gb1_data,
        cat1=cat1_data,
        team1="APC",
        index_cat_2=5,
        gb2=gb2_data,
        cat2=cat2_data,
        team2="VGB",
        namevgb="APC_vs_VGB",
        savefolders="/path/to/save/posterior_plot.png"
    )

**Parameters**:
- `index_cat_1` *(int)*: Index in the first category.
- `gb1` *(pd.DataFrame)*: First team's VB data.
- `cat1` *(pd.DataFrame)*: First team's category data.
- `team1` *(str)*: Name of the first team.
- `index_cat_2` *(int)*: Index in the second category.
- `gb2` *(pd.DataFrame)*: Second team's VB data.
- `cat2` *(pd.DataFrame)*: Second team's category data.
- `team2` *(str)*: Name of the second team.
- `namevgb` *(str)*: Name of the VB comparison.
- `savefolders` *(str)*: Path to save the output plot.

**Returns**:
None

---

plot_chains_VGB
~~~~~~~~~~~~~~~~
Visualizes MCMC chains for VB analysis.

**Usage**:

.. code-block:: python

    fusion_checker.plot_chains_VGB(
        index_cat_1=0,
        gb1=gb1_data,
        cat1=cat1_data,
        team1="APC",
        index_cat_2=5,
        gb2=gb2_data,
        cat2=cat2_data,
        team2="VGB",
        namevgb="APC_vs_VGB",
        savefolders="/path/to/save/chains_plot.png"
    )

**Parameters**:
- `index_cat_1` *(int)*: Index in the first category.
- `gb1` *(pd.DataFrame)*: First team's VB data.
- `cat1` *(pd.DataFrame)*: First team's category data.
- `team1` *(str)*: Name of the first team.
- `index_cat_2` *(int)*: Index in the second category.
- `gb2` *(pd.DataFrame)*: Second team's VB data.
- `cat2` *(pd.DataFrame)*: Second team's category data.
- `team2` *(str)*: Name of the second team.
- `namevgb` *(str)*: Name of the VB comparison.
- `savefolders` *(str)*: Path to save the output plot.

**Returns**:
None

---

load_or_generate_vgb
~~~~~~~~~~~~~~~~~~~~
Loads VB data or generates it if not available.

**Usage**:

.. code-block:: python

    dfVGB = fusion_checker.load_or_generate_vgb()

**Parameters**:
None

**Returns**:
- `pd.DataFrame`: VB data.

---

nametogb
~~~~~~~~
Fetches VB data for a given team name.

**Usage**:

.. code-block:: python

    gb_data = fusion_checker.nametogb("APC")

**Parameters**:
- `name` *(str)*: Team name.

**Returns**:
- `pd.DataFrame`: VB data for the specified team.

---

nametocat
~~~~~~~~~
Fetches category data for a given team name.

**Usage**:

.. code-block:: python

    cat_data = fusion_checker.nametocat("USA")

**Parameters**:
- `name` *(str)*: Team name.

**Returns**:
- `pd.DataFrame`: Category data for the specified team.

---

nametoTeamname
~~~~~~~~~~~~~~
Converts a short team identifier to its full name.

**Usage**:

.. code-block:: python

    full_team_name = fusion_checker.nametoTeamname("AEI")

**Parameters**:
- `name` *(str)*: Short team identifier.

**Returns**:
- `str`: Full team name.


add_error_ellipse
~~~~~~~~~~~~~~~~~~
Adds error ellipses to a plot for visualizing uncertainties in VB data.

**Usage**:

.. code-block:: python

    ax = plt.gca()
    fusion_checker.add_error_ellipse(
        ax=ax,
        x=Freq_data,
        y=Amplitude_data,
        xerr=Freq_error,
        yerr=Amplitude_error,
        color="blue"
    )

**Parameters**:
- `ax` *(matplotlib.axes.Axes)*: The axes object where ellipses will be added.
- `x` *(np.ndarray)*: X-coordinates of the ellipse centers.
- `y` *(np.ndarray)*: Y-coordinates of the ellipse centers.
- `xerr` *(np.ndarray)*: Errors in the x-direction (ellipse width).
- `yerr` *(np.ndarray)*: Errors in the y-direction (ellipse height).
- `color` *(str)*: Color of the ellipse edges.

**Returns**:
None

---

plot_vgb_for_submission
~~~~~~~~~~~~~~~~~~~~~~~~
Plots the comparison of VB amplitudes and frequencies for a given submission.

**Usage**:

.. code-block:: python

    fusion_checker.plot_vgb_for_submission(
        submission="APC",
        dfVGB=vb_data,
        output_file="/path/to/save/plot.png"
    )

**Parameters**:
- `submission` *(str)*: Name of the submission (e.g., 'APC', 'USA').
- `dfVGB` *(pd.DataFrame)*: VB data for comparison.
- `output_file` *(str)*: Path to save the output plot.

**Returns**:
None

---

plot_sky_positions
~~~~~~~~~~~~~~~~~~~
Plots the sky positions of VB data for a given submission.

**Usage**:

.. code-block:: python

    fusion_checker.plot_sky_positions(
        submission="USA",
        dfVGB=vb_data,
        output_file="/path/to/save/sky_position.png"
    )

**Parameters**:
- `submission` *(str)*: Name of the submission.
- `dfVGB` *(pd.DataFrame)*: VB data containing sky position information.
- `output_file` *(str)*: Path to save the output sky position plot.

**Returns**:
None

---

data_set_stat
~~~~~~~~~~~~~~
Extracts statistical summaries for a given submission's dataset.

**Usage**:

.. code-block:: python

    df_stats = fusion_checker.data_set_stat(
        submission="ETH",
        data_set_name="ETH_Statistics"
    )

**Parameters**:
- `submission` *(str)*: Name of the submission.
- `data_set_name` *(str)*: Name of the dataset for statistical analysis.

**Returns**:
- `pd.DataFrame`: A DataFrame containing statistical summaries.

---

save_submission_results
~~~~~~~~~~~~~~~~~~~~~~~~
Saves processed results for a given submission to the specified folder.

**Usage**:

.. code-block:: python

    fusion_checker.save_submission_results(
        submission="GEE",
        data=processed_data,
        save_folder="/path/to/results/"
    )

**Parameters**:
- `submission` *(str)*: Name of the submission.
- `data` *(dict)*: Processed data containing categories and VB names.
- `save_folder` *(str)*: Folder path to save the results.

**Returns**:
None

---

handle_aei_specific_cases
~~~~~~~~~~~~~~~~~~~~~~~~~~
Handles specific error amplitudes for AEI submissions.

**Usage**:

.. code-block:: python

    updated_data = fusion_checker.handle_aei_specific_cases(
        data=aei_data
    )

**Parameters**:
- `data` *(dict)*: Data containing categories and VB names for AEI.

**Returns**:
- `dict`: Updated data with custom error amplitudes applied to the 'Error_Amplitude' column.

---

validate_file_paths
~~~~~~~~~~~~~~~~~~~~
Validates file paths for a submission's data.

**Usage**:

.. code-block:: python

    is_valid = fusion_checker.validate_file_paths(
        submission="APC",
        file_mapping={
            "SNR": "/path/to/SNR_file.csv",
            "f_A": "/path/to/f_A_file.csv"
        }
    )

**Parameters**:
- `submission` *(str)*: Name of the submission.
- `file_mapping` *(dict)*: Dictionary mapping cases to file paths.

**Returns**:
- `bool`: True if all file paths exist, False otherwise.

---

**Additional Notes**:
Ensure that all function calls adhere to the defined parameter types and expected data formats. For any exceptions or custom cases, refer to the class documentation and adapt accordingly.


plot_posteriors_VGB
~~~~~~~~~~~~~~~~~~~~
Plots posterior distributions for VB data comparisons between two submissions.

**Usage**:

.. code-block:: python

    fusion_checker.plot_posteriors_VGB(
        index_cat_1=0,
        gb1=gb_apc,
        cat1=cat_apc,
        Name1="APC",
        index_cat_2=1,
        gb2=gb_usa,
        cat2=cat_usa,
        Name2="USA",
        Namevgb="VGB_APC_vs_USA",
        savefolders="/path/to/save/posteriors.png"
    )

**Parameters**:
- `index_cat_1` *(int)*: Index of the first category.
- `gb1` *(object)*: GB object for the first submission.
- `cat1` *(pd.DataFrame)*: Category data for the first submission.
- `Name1` *(str)*: Name of the first submission.
- `index_cat_2` *(int)*: Index of the second category.
- `gb2` *(object)*: GB object for the second submission.
- `cat2` *(pd.DataFrame)*: Category data for the second submission.
- `Name2` *(str)*: Name of the second submission.
- `Namevgb` *(str)*: Name of the comparison VB dataset.
- `savefolders` *(str)*: Path to save the posterior plot.

**Returns**:
None

---

plot_chains_VGB
~~~~~~~~~~~~~~~~
Plots MCMC chains for VB data comparisons between two submissions.

**Usage**:

.. code-block:: python

    fusion_checker.plot_chains_VGB(
        index_cat_1=0,
        gb1=gb_apc,
        cat1=cat_apc,
        Name1="APC",
        index_cat_2=1,
        gb2=gb_usa,
        cat2=cat_usa,
        Name2="USA",
        Namevgb="VGB_APC_vs_USA",
        savefolders="/path/to/save/chains.png"
    )

**Parameters**:
- `index_cat_1` *(int)*: Index of the first category.
- `gb1` *(object)*: GB object for the first submission.
- `cat1` *(pd.DataFrame)*: Category data for the first submission.
- `Name1` *(str)*: Name of the first submission.
- `index_cat_2` *(int)*: Index of the second category.
- `gb2` *(object)*: GB object for the second submission.
- `cat2` *(pd.DataFrame)*: Category data for the second submission.
- `Name2` *(str)*: Name of the second submission.
- `Namevgb` *(str)*: Name of the comparison VB dataset.
- `savefolders` *(str)*: Path to save the chains plot.

**Returns**:
None

---

ParamsposteriorVGB
~~~~~~~~~~~~~~~~~~~
Visualizes the posterior distributions for a specific set of parameters in a VB comparison.

**Usage**:

.. code-block:: python

    fusion_checker.ParamsposteriorVGB(
        nstd=5,
        name1="APC",
        name2="VGB",
        Params_set_index=2,
        index_cat_1_2=0
    )

**Parameters**:
- `nstd` *(int)*: Number of standard deviations for the analysis.
- `name1` *(str)*: Name of the first submission (e.g., 'APC').
- `name2` *(str)*: Name of the second submission (e.g., 'VGB').
- `Params_set_index` *(int)*: Index of the parameter set for visualization.
- `index_cat_1_2` *(int)*: Index for the comparison data.

**Returns**:
None

**Notes**:
The method saves the posterior plots in a predefined folder structure.

---

load_or_generate_vgb
~~~~~~~~~~~~~~~~~~~~~
Loads or generates the VB dataset for comparisons.

**Usage**:

.. code-block:: python

    dfVGB = fusion_checker.load_or_generate_vgb()

**Parameters**:
None

**Returns**:
- `pd.DataFrame`: The VB dataset for comparisons.

---

load_team_data
~~~~~~~~~~~~~~~
Loads team-specific data for all defined submissions.

**Usage**:

.. code-block:: python

    fusion_checker.load_team_data()

**Parameters**:
None

**Returns**:
None


Main Script Workflow
--------------------

This script is responsible for processing data, generating visualizations, and comparing the performance of different teams in the context of Verification Binaries (VB). The workflow is structured to ensure clarity and modularity.

Initialization
~~~~~~~~~~~~~~

The script begins by defining the working directory and ensuring that the necessary folders for saving outputs exist. Team names are loaded, and their full names are resolved using the `get_full_name` function.

.. code-block:: python

   workdir = "/home/gboileau/Documents/Postdoc/Data"
   SrcFolder = workdir + '/Figures/CheckVBFusion/'
   teams = ["APC", "USA", "ETH", "AEI", "GEE"]
   full_team_names = [get_full_name(team) for team in teams]

The `CheckVBFusion` class is then instantiated to manage the analysis process.

Data Processing
~~~~~~~~~~~~~~~

Each team's data is processed for specific cases. File paths for the data files are dynamically constructed, and if necessary, custom error data is added.

.. code-block:: python

   cases = ["SNR", "f_A", "f"]
   maude_cases = ["maude_SNR", "maude"]

   for team in full_team_names:
       file_mapping = {
           "SNR": os.path.join(workdir, "Compared_plots", "FusionL3", team, "Data", f"SNR_Fre_{team.lower()}_Verification.csv"),
           "f_A": os.path.join(workdir, "Compared_plots", "FusionL3", team, "Data", f"Fre_Amp_{team.lower()}_Verification.csv"),
           "f": os.path.join(workdir, "Compared_plots", "FusionL3", team, "Data", f"Fre_{team.lower()}_Verification.csv")
       }

       for case in cases:
           custom_error_data = None
           if team == "AEI" and case == "SNR":
               custom_error_data = [
                   5.245322425425597e-23, 3.160691124108175e-23, 1.842267292830303e-23,
                   # ... (rest of the error values)
               ]
           data = fusion_checker.process_submission_data(team, case, file_mapping, custom_error_data)

Visualization
-------------

Several types of plots are generated to visualize the data. These include amplitude vs. frequency plots, sky position maps, and posterior distribution visualizations.

.. code-block:: python

   for team in full_team_names:
       fusion_checker.plot_amplitude_vs_frequency(team, dfVGB, f"{SrcFolder}/{team}_Amplitude_vs_Frequency.png")
       fusion_checker.plot_sky_positions(team, dfVGB, f"{SrcFolder}/sky_position_{team}.png")

Error and Performance Analysis
------------------------------

The script performs detailed error analysis, generating visualizations of scalar errors and sky position errors. It also compares team performances using posterior distributions and MCMC chains.

.. code-block:: python

   nstd = 2
   for name1 in ['APC', 'USA', 'ETH', 'AEI', 'GEE']:
       for name2 in ['VGB', 'INJ']:
           fusion_checker.ParamsposteriorVGB(nstd, name1, name2, 0, 5)

Reports and Summaries
---------------------

Reports summarizing key metrics for each team are generated, along with statistical summaries saved in CSV format.

.. code-block:: python

   for team, full_team_name in zip(teams, full_team_names):
       fusion_checker.generate_report(full_team_name, f"{SrcFolder}/{team}_report.txt")
       df_stats = fusion_checker.data_set_stat(team, f"{team}_Statistics")
       df_stats.to_csv(f"{SrcFolder}/stats_{team}.csv", index=False)
       
Team Comparisons and Overlap Analysis
-------------------------------------

The script performs comparisons between team submissions, generating overlap distributions, posterior plots, and MCMC chains for validation and analysis.

.. code-block:: python

   for team1 in ['APC', 'USA', 'ETH']:
       for team2 in ['VGB', 'INJ']:
           Name1 = fusion_checker.nametoTeamname(team1)
           Name2 = fusion_checker.nametoTeamname(team2)
           gb1 = fusion_checker.nametogb(team1)
           gb2 = fusion_checker.nametogb(team2)
           cat1 = fusion_checker.nametocat(team1)
           cat2 = fusion_checker.nametocat(team2)
           Namevgb = f"VGB_{team1}_Comparison"

           save_path_posterior = f"{SrcFolder}/{team1}_vs_{team2}_{Namevgb}_posterior.png"
           fusion_checker.plot_posteriors_VGB(0, gb1, cat1, team1, 0, gb2, cat2, team2, Namevgb, savefolders=save_path_posterior)

   for team1 in ['APC', 'USA', 'ETH']:
       for team2 in ['VGB', 'INJ']:
           Name1 = fusion_checker.nametoTeamname(team1)
           Name2 = fusion_checker.nametoTeamname(team2)
           gb1 = fusion_checker.nametogb(team1)
           gb2 = fusion_checker.nametogb(team2)
           cat1 = fusion_checker.nametocat(team1)
           cat2 = fusion_checker.nametocat(team2)
           Namevgb = f"VGB_{team1}_Comparison"

           save_path_chains = f"{SrcFolder}/{team1}_vs_{team2}_{Namevgb}_chains.png"
           fusion_checker.plot_chains_VGB(0, gb1, cat1, team1, 0, gb2, cat2, team2, Namevgb, savefolders=save_path_chains)

Report Generation
-----------------

The script generates various reports summarizing the results and performance metrics of each team.

.. code-block:: python

   print("Generating reports for each team...")
   for team, full_team_name in zip(teams, full_team_names):
       output_file = f"{SrcFolder}/{team}_report.txt"
       fusion_checker.generate_report(full_team_name, output_file)

   print("Comparing performances between APC and ETH...")
   comparison_output = f"{SrcFolder}/comparison_apc_eth.png"
   fusion_checker.plot_team_comparison(get_full_name("APC"), get_full_name("ETH"), comparison_output)

VGB Catalog and Sky Position Errors
-----------------------------------

The script processes the VGB catalog and generates visualizations for sky position errors and scalar distributions.

.. code-block:: python

   sangria_fn = '/home/gboileau/Documents/Postdoc/Data/LDC2_sangria_training_v2.h5'
   sangria_f5 = h5py.File(sangria_fn, 'r')
   group_hdf5 = sangria_f5['sky/vgb/cat/']

   print("Generating VGB catalog...")
   output_csv = f"{SrcFolder}/vgb_catalog.csv"
   fusion_checker.sangria.generate_vgb_catalog(output_csv)
   print(f"VGB catalog successfully saved to {output_csv}.")

   print("Plotting sky position errors...")
   sky_error_output = f"{SrcFolder}/sky_position_errors.png"
   fusion_checker.plot_sky_position_errors(sky_error_output)
   print(f"Sky position errors plot saved to {sky_error_output}.")

   print("Plotting SNR distribution...")
   snr_distribution_output = f"{SrcFolder}/snr_distribution.png"
   fusion_checker.plot_snr_distribution(snr_distribution_output)
   print(f"SNR distribution plot saved to {snr_distribution_output}.")

   print("Plotting scalar errors...")
   scalar_error_output = f"{SrcFolder}/scalar_errors.png"
   fusion_checker.plot_scalar_errors(scalar_error_output)
   print(f"Scalar errors plot saved to {scalar_error_output}.")       

Analyzing Overlap Distribution
------------------------------

The script evaluates the overlap distribution for the APC team and generates the corresponding plot:

.. code-block:: python

    print("Plotting overlap distribution for APC...")
    overlap_output = f"{SrcFolder}/overlap_distribution_apc.png"
    fusion_checker.plot_overlap_distribution("APC", overlap_output)
    print(f"Overlap distribution plot saved to {overlap_output}.")

Sky Positions Analysis
----------------------

The script includes commands to plot sky positions for specific teams, such as ETH:

.. code-block:: python

    print("Plotting sky positions for ETH...")
    sky_positions_output = f"{SrcFolder}/sky_positions_eth.png"
    fusion_checker.plot_sky_positions("ETH", sky_positions_output)
    print(f"Sky positions plot saved to {sky_positions_output}.")

Detecting Missing Submissions
-----------------------------

The script identifies any missing detections across all teams:

.. code-block:: python

    print("Checking missing detections for all teams...")
    for team in teams:
        missing_detections = fusion_checker.list_missing_detections(team)
        print(f"Missing detections for {team}: {missing_detections}")

Analyzing Partial Detections
-----------------------------

Partial detections for the APC team are listed and analyzed:

.. code-block:: python

    print("Listing partial detections for APC...")
    partial_detections_apc = fusion_checker.list_partial_detections("APC")
    print(f"Partial detections for APC: {partial_detections_apc}")

Detailed Reports Generation
---------------------------

The script generates detailed reports for the USA team:

.. code-block:: python

    print("Generating detailed report for USA...")
    detailed_report_output = f"{SrcFolder}/detailed_report_usa.txt"
    fusion_checker.generate_detailed_report("USA", detailed_report_output)
    print(f"Detailed report for USA saved to {detailed_report_output}.")

Posterior Distributions and MCMC Chains
----------------------------------------

The script generates plots for posterior distributions and MCMC chains:

.. code-block:: python

    print("Plotting posterior distributions for APC...")
    posterior_plot_output = f"{SrcFolder}/posteriors_vgb_apc"
    fusion_checker.plot_posteriors_VGB("APC", posterior_plot_output)
    print(f"Posterior distributions plot saved to {posterior_plot_output}.")

    print("Plotting MCMC chains for ETH...")
    mcmc_chains_output = f"{SrcFolder}/mcmc_chains_eth.png"
    fusion_checker.plot_chains_VGB("ETH", mcmc_chains_output)
    print(f"MCMC chains plot saved to {mcmc_chains_output}.")       

