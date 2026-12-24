GMM Documentation
==================

Introduction and Context
++++++++++++++++++++++++

The **GMM** framework is a tool designed to analyze Gaussian Mixture Models (GMMs) applied to posterior astrophysical data. It supports the processing, visualization, and statistical analysis of parameter distributions across multiple datasets.

Purpose and Scope
-----------------
The framework provides functionalities to:

- Fit Gaussian Mixture Models to posterior data samples.
- Analyze distributions of astrophysical parameters.
- Generate visualizations to compare parameter distributions and GMM results.
- Process data submissions from multiple teams and evaluate their contributions.

Key Concepts
------------

* **Gaussian Mixture Model (GMM)**: A probabilistic model representing data as a combination of Gaussian distributions, each characterized by mean, variance, and weight.
* **Posterior Analysis**: A statistical examination of parameter distributions derived from Bayesian models.
* **Parameter Processing**: Extraction and interpretation of key statistics such as means, variances, and mixing weights for astrophysical parameters.

Workflow Overview
-----------------
The workflow is structured as follows:

- **Input Data** 
  
    - Posterior samples from astrophysical models, provided in CSV or other structured formats
    - Metadata and configuration parameters specific to each team's data submission.

- **Processing**
  
    - Fit GMMs to the posterior data.
    - Analyze and compare distributions across parameters.
    - Evaluate and store results for statistical and visual interpretation.

- **Output Data**
  
    - Statistical summaries of GMM parameters.
    - Visualizations showing GMM fits and posterior distributions.
    - Tabular distributions and histograms for parameter comparisons.

Input Data Structure
--------------------
The input includes posterior samples and metadata associated with astrophysical parameters.

Structure
~~~~~~~~~

* **Posterior Samples**: Numerical values representing parameter distributions (e.g., frequency, amplitude, etc.).
* **Metadata**: Information on data submissions, such as team identifiers and submission-specific configurations.

Example Data
~~~~~~~~~~~~
Input data files are structured as tabular CSV files. A typical file may include:

- Columns: `Frequency`, `Amplitude`, `Inclination`, etc.
- Rows: Samples representing the distribution of each parameter.

Output Data Structure
---------------------
The framework generates output data structured in organized directories.

Structure
~~~~~~~~~

* **Processed Data**: CSV files summarizing fitted GMM parameters, such as means, variances, and weights.
* **Visualizations**: PNG files visualizing posterior distributions and GMM results.
* **Statistical Summaries**: Tabular data summarizing distributions and histograms.

Example Directory Structure
~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: text

    GMM_Results/
    ├── Data/
    │   ├── GMM_Parameters.csv
    │   └── Statistical_Summaries.csv
    ├── Figures/
    │   ├── Posterior_Distribution_Frequency.png
    │   └── GMM_Fit_Amplitude.png

Functions
---------

The `GMManalyse` class provides several methods to process posterior data, fit Gaussian Mixture Models (GMMs), analyze statistical properties, and generate visualizations. Below are the detailed descriptions of the key functions.

__init__
~~~~~~~~
Initializes the `GMManalyse` class with working directories and configuration parameters.

* **Parameters**:
  
  * `workdir` (str): Path to the working directory.
  * `src_folder` (str): Path to the source folder for saving figures.
  * `load_data_folder` (str): Path to the folder containing data to load.
  * `df` (pd.DataFrame): DataFrame containing posterior data (optional for AEI team).

* **Purpose**:
  Sets up the environment for GMM fitting and posterior data analysis.

* **Example**:
  .. code-block:: python

      gmm = GMManalyse("/workdir", "/src_folder", "/data_folder", None)


stack_hist
~~~~~~~~~~
Generates histograms of the number of Gaussian components for each parameter.

- **Parameters**:

  - `N_GMM` (np.ndarray): 2D array where rows represent subsets and columns represent parameters.

- **Returns**:

  - `np.ndarray`: Histogram data for each parameter.

- **Example**:
  .. code-block:: python

      histogram = gmm.stack_hist(N_GMM)


posterior_aei
~~~~~~~~~~~~~
Processes posterior data for a specific subset index.

- **Parameters**:

  - `i_sub` (int): Subset index to filter the data.

- **Returns**:

  - `np.ndarray`: Structured array containing the filtered and processed posterior data.

- **Example**:
  .. code-block:: python

      posterior_data = gmm.posterior_aei(3)
      

colorsub
~~~~~~~~
Determines the color associated with a specific team.

- **Parameters**:

  - `namesub` (str): Team identifier.

- **Returns**:

  - `str`: Color corresponding to the team.

- **Example**:
  .. code-block:: python

      color = gmm.colorsub("apc-l2it")

gmm_data
~~~~~~~~
Fits a Gaussian Mixture Model to the given data and computes statistical properties.

- **Parameters**:

  - `data` (np.ndarray): The posterior data to model.
  - `n_gauss` (int): Maximum number of Gaussian components to fit.

- **Returns**:

  - `tuple`: Contains:

    - `m_best` (GaussianMixture): Best-fit GMM model.
    - `indo` (np.ndarray): Sorted indices of components.
    - `pdf` (np.ndarray): Probability density function of the GMM.
    - `pdf_individual` (np.ndarray): PDFs of individual components.
    - `q1`, `q2`, `q3` (float): Quartiles of the data.

- **Example**:
  .. code-block:: python

      m_best, indo, pdf, pdf_individual, q1, q2, q3 = gmm.gmm_data(data)

plot_gmm
~~~~~~~~
Plots the Gaussian Mixture Model results.

- **Parameters**:

  - `m_best` (GaussianMixture): Best-fit GMM model.
  - `indo` (np.ndarray): Indices of sorted components.
  - `pdf` (np.ndarray): Probability density function.
  - `pdf_individual` (np.ndarray): PDFs of individual components.
  - `q1`, `q2`, `q3` (float): Quartiles of the data.
  - `data` (np.ndarray): The data used for modeling.
  - `param` (str): Parameter name.

- **Purpose**:
  Visualizes the GMM fit along with the posterior data distribution.

- **Example**:
  .. code-block:: python

      gmm.plot_gmm(m_best, indo, pdf, pdf_individual, q1, q2, q3, data, "Frequency")


transform_data
~~~~~~~~~~~~~~
Transforms posterior data based on parameter type.

- **Parameters**:

  - `post` (np.ndarray): The posterior data.
  - `param` (str): Parameter name.

- **Returns**:

  - `np.ndarray`: Transformed data.

- **Example**:
  .. code-block:: python

      transformed_data = gmm.transform_data(posterior, "Frequency")
      
save_results
~~~~~~~~~~~~
Saves the results of the GMM analysis to files.

- **Parameters**:

  - `m_best` (GaussianMixture): Best-fit GMM model.
  - `indo` (np.ndarray): Sorted indices of GMM components.
  - `pdf` (np.ndarray): Probability density function of the GMM.
  - `pdf_individual` (np.ndarray): Individual PDFs for each GMM component.
  - `q1`, `q2`, `q3` (float): Quartiles of the data.
  - `strGMM_team` (str): Path to save results for a specific team.
  - `param` (str): Parameter name.
  - `team` (str): Team name.
  - `i` (int): Subset index.

- **Example**:
  .. code-block:: python

      gmm.save_results(m_best, indo, pdf, pdf_individual, q1, q2, q3, "/path/to/team", "Frequency", "APC", 1)

index_m
~~~~~~~
Finds indices in a list where the value matches a specified number.

- **Parameters**:

  - `lst` (list or np.ndarray): The list to search.
  - `m` (int): The value to find.

- **Returns**:

  - `list`: Indices where the value matches `m`.

- **Example**:
  .. code-block:: python

      indices = gmm.index_m([1, 2, 2, 3, 2], 2)


get_posterior
~~~~~~~~~~~~~

Retrieves posterior data for a specific team and subset.

- **Parameters**:

  - `team` (str): Team name.
  - `gb_eval` (GBEval): GBEval object for the team's data.
  - `i` (int): Subset index.

- **Returns**:

  - `dict`: Posterior data for the specified subset.

- **Example**:
  .. code-block:: python

      posterior_data = gmm.get_posterior("APC", gb_eval_apc, 2)


process_selected_parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~
Processes selected parameters based on user-defined configurations.

- **Parameters**:

  - `N_GMM` (np.ndarray): Matrix containing the number of GMM components for each subset and parameter.
  - `data_folder` (str): Directory to save results.
  - `team_name` (str): Name of the team.
  - `Name_keys` (list): List of parameter names.
  - `Name_OnOFF` (list): Indicators for whether a parameter should be processed (1 = process, 0 = skip).
  - `N_bin` (int): Number of Gaussian components to process.

- **Example**:
  .. code-block:: python

      gmm.process_selected_parameters(N_GMM, "/path/to/data", "APC", ["Frequency"], [1], 2)


process_all_submissions
~~~~~~~~~~~~~~~~~~~~~~~
Processes GMM data for all team submissions.

- **Parameters**:

  - `data` (dict): Dictionary containing team names as keys and tuples of (`GBEval`, `DataFrame`) as values.
  - `strGMM_base` (str): Base directory for saving GMM results.
  - `max_n_gmm` (int): Maximum number of Gaussian components to compute.

- **Example**:
  .. code-block:: python

      gmm.process_all_submissions(team_data, "/path/to/GMM/", 20)


compute_n_gmm_and_hist
~~~~~~~~~~~~~~~~~~~~~~
Computes `N_GMM` matrices and histograms for each team based on saved GMM results.

- **Parameters**:

  - `data` (dict): Dictionary with team names and their respective `GBEval` objects.
  - `strGMM_base` (str): Base directory for saving GMM results.

- **Returns**:

  - `dict`: Matrices (`N_GMM`) indicating the number of Gaussian components for each subset and parameter.
  - `dict`: Histograms of Gaussian components for each team.

- **Example**:
  .. code-block:: python

      N_GMM, histograms = gmm.compute_n_gmm_and_hist(team_data, "/path/to/GMM/")


compute_tabular_distribution
~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Computes the tabular distribution of Gaussian components for each parameter.

- **Parameters**:

  - `N_GMM` (np.ndarray): Matrix representing the number of Gaussian components per subset and parameter.
  - `max_n_gmm` (int): Maximum number of Gaussian components to consider.

- **Returns**:

  - `np.ndarray`: Tabular distribution of Gaussian components.

- **Example**:
  .. code-block:: python

      table = gmm.compute_tabular_distribution(N_GMM, 20)


plot_gmm_histogram
~~~~~~~~~~~~~~~~~~
Generates histograms for Gaussian Mixture Models for each parameter.

- **Parameters**:

  - `Hist_N_GMM` (dict): Dictionary of histograms for each team.
  - `ShortStringParams` (list): List of short parameter names.
  - `teams` (dict): Dictionary of team names and their associated colors.
  - `save_path` (str): Path to save the generated plots.
  - `bar_width` (float): Width of the bars.
  - `alpha` (float): Transparency of the bars.
  - `max_n_gmm` (int): Maximum number of Gaussian components to plot.
  - `log_scale` (bool): Whether to use logarithmic scale on the y-axis.

- **Example**:
  .. code-block:: python

      gmm.plot_gmm_histogram(histograms, params, teams, "/path/to/save/plot.png", max_n_gmm=20)


plot_density_histogram
~~~~~~~~~~~~~~~~~~~~~~
Plots density histograms for Gaussian Mixture Models for each parameter.

- **Parameters**:

  - `Hist_N_GMM` (dict): Dictionary of histograms for each team.
  - `N_GMM` (dict): Matrices of GMM counts for each team.
  - `ShortStringParams` (list): List of short parameter names.
  - `teams` (dict): Dictionary of team names and their associated colors.
  - `save_path` (str): Path to save the generated plots.
  - `bar_width` (float): Width of the bars.
  - `alpha` (float): Transparency of the bars.
  - `max_n_gmm` (int): Maximum number of Gaussian components to plot.
  - `log_scale` (bool): Whether to use logarithmic scale on the y-axis.

- **Example**:
  .. code-block:: python

      gmm.plot_density_histogram(histograms, N_GMM, params, teams, "/path/to/save/plot_density.png", max_n_gmm=20)
      
      
plot_single_team_histogram
~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates histograms for Gaussian Mixture Models for a single team.

- **Parameters**:

  - `Hist_N_GMM` (np.ndarray): Histogram data for the team.
  - `ShortStringParams` (list): List of short parameter names.
  - `team` (str): Name of the team.
  - `color` (str): Color used for plotting.
  - `save_path` (str): Path to save the generated plot.
  - `max_n_gmm` (int): Maximum number of Gaussian components to plot.
  - `log_scale` (bool): Whether to use logarithmic scale on the y-axis.

- **Example**:
  .. code-block:: python

      gmm.plot_single_team_histogram(Hist_N_GMM["APC"], params, "APC", "blue", "/path/to/save/plot.png", max_n_gmm=20)



plot_density_single_team_histogram
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Plots density histograms for Gaussian Mixture Models for a single team.

- **Parameters**:

  - `Hist_N_GMM` (np.ndarray): Histogram data for the team.
  - `N_GMM` (np.ndarray): Matrix of GMM counts for the team.
  - `ShortStringParams` (list): List of short parameter names.
  - `team` (str): Name of the team.
  - `color` (str): Color used for plotting.
  - `save_path` (str): Path to save the generated plot.
  - `max_n_gmm` (int): Maximum number of Gaussian components to plot.
  - `log_scale` (bool): Whether to use logarithmic scale on the y-axis.

- **Example**:
  .. code-block:: python

      gmm.plot_density_single_team_histogram(Hist_N_GMM["APC"], N_GMM["APC"], params, "APC", "blue", "/path/to/save/plot_density.png", max_n_gmm=20)



plot_team_histogram
~~~~~~~~~~~~~~~~~~~
Generates histograms for a team with customized plotting styles.

- **Parameters**:

  - `Hist_N_GMM` (np.ndarray): Histogram data for the team.
  - `ShortStringParams` (list): List of short parameter names.
  - `team` (str): Name of the team.
  - `color` (str): Color used for plotting.
  - `save_path` (str): Path to save the generated plot.
  - `max_n_gmm` (int): Maximum number of Gaussian components to plot.
  - `log_scale` (bool): Whether to use logarithmic scale on the y-axis.

- **Example**:
  .. code-block:: python

      gmm.plot_team_histogram(Hist_N_GMM["USA"], params, "USA", "red", "/path/to/save/team_plot.png", max_n_gmm=20)



plot_team_histogram_density
~~~~~~~~~~~~~~~~~~~~~~~~~~~
Plots density histograms for Gaussian Mixture Models for a team with customized plotting styles.

- **Parameters**:

  - `Hist_N_GMM` (np.ndarray): Histogram data for the team.
  - `ShortStringParams` (list): List of short parameter names.
  - `team` (str): Name of the team.
  - `color` (str): Color used for plotting.
  - `save_path` (str): Path to save the generated plot.
  - `max_n_gmm` (int): Maximum number of Gaussian components to plot.
  - `log_scale` (bool): Whether to use logarithmic scale on the y-axis.

- **Example**:
  .. code-block:: python

      gmm.plot_team_histogram_density(Hist_N_GMM["ETH"], params, "ETH", "green", "/path/to/save/team_density.png", max_n_gmm=20)


generate_final_statistics
~~~~~~~~~~~~~~~~~~~~~~~~~
Generates final statistics for Gaussian Mixture Model analysis.

- **Parameters**:

  - `N_GMM` (dict): Matrices of GMM counts for each team.
  - `Hist_N_GMM` (dict): Histograms of GMM counts for each team.
  - `ShortStringParams` (list): List of short parameter names.
  - `teams` (dict): Dictionary mapping team names to their respective colors.
  - `save_path` (str): Path to save the final statistics.

- **Example**:
  .. code-block:: python

      gmm.generate_final_statistics(N_GMM, histograms, params, teams, "/path/to/save/final_stats.csv")



cleanup_directories
~~~~~~~~~~~~~~~~~~~
Cleans up temporary directories used during the GMM analysis process.

- **Parameters**:

  - `paths` (list): List of paths to directories that need to be cleaned.

- **Example**:
  .. code-block:: python

      gmm.cleanup_directories(["/temp/path1", "/temp/path2"])

Philosophy and Methodology
++++++++++++++++++++++++++
The **GMM** framework is built to perform robust posterior analysis of astrophysical data using Gaussian Mixture Models (GMMs). Its design adheres to the following principles:

- The framework is structured to handle data submissions from multiple teams in a consistent and reproducible way. Each team’s data is processed uniformly to ensure comparability.
- It provides flexibility to target specific astrophysical parameters for detailed analysis while maintaining the ability to process all available parameters.
- Generating clear and meaningful visualizations is a core philosophy of the framework. These visualizations help users interpret posterior distributions, evaluate recovery rates, and compare results between teams.
- The modular design of the `GMManalyse` class and its associated methods allows the framework to accommodate additional data sources, parameters, and analysis requirements without major structural changes.

Workflow and Functionality
++++++++++++++++++++++++++

The framework's workflow is split into two main levels of analysis:

- **Team-Wide Analysis** (`process_all_submissions`):

  - This method is used to process all data submissions from multiple teams, providing a global overview of their contributions.
  - Its purpose is to process all parameters across all datasets submitted by various teams and to generate results uniformly, including fitted GMM parameters, histograms, and visualizations.
  - It iterates through all team datasets, loads posterior samples for each team, fits GMMs to posterior data, and saves fitted parameters, distributions, and visualizations in a structured directory for each team.

- **Parameter-Specific Analysis** (`process_selected_parameters`):

  - This method focuses on specific parameters selected by the user for targeted analysis.
  - Its purpose is to provide detailed analysis of selected parameters, based on user-defined configurations (e.g., parameter subsets or activation flags).
  - It reads the `N_GMM` matrix, which indicates the number of Gaussian components for each parameter and subset, activates specific parameters based on the `Name_OnOFF` list, fits GMMs to the selected parameters, and saves results for the selected parameters in a specified directory.

Differences Between `process_all_submissions` and `process_selected_parameters`
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

The two methods serve distinct purposes and operate at different levels of granularity:

- **Scope**: `process_all_submissions` processes all parameters for all teams in a comprehensive manner, while `process_selected_parameters` focuses on specific parameters, based on user-defined criteria.
- **Flexibility**: `process_all_submissions` follows a predefined workflow to handle entire datasets uniformly, while `process_selected_parameters` allows users to define which parameters to process and how many Gaussian components to fit.
- **Output**: `process_all_submissions` generates a full set of results for each team, including all parameters. `process_selected_parameters` produces results for only the parameters specified in the user configuration.

Integration of Functions
++++++++++++++++++++++++
The `GMManalyse` class uses these methods as part of a larger workflow:

- `process_all_submissions` provides a broad overview, ensuring all data is processed and compared systematically.
- `process_selected_parameters` enables fine-tuned analysis for cases where specific parameters require additional focus or custom configurations.

Both methods work together to offer a flexible and comprehensive analysis toolkit for astrophysical posterior data.

main_gmm Documentation
++++++++++++++++++++++

The **main_gmm.py** script orchestrates the analysis of Gaussian Mixture Models (GMMs) applied to posterior astrophysical data. It integrates with the `GMManalyse` class to process team submissions, analyze parameter distributions, and generate visualizations.

Overview
--------
The script performs the following tasks:

- Initializes working directories, data paths, and team-specific configurations.
- Loads posterior data submissions from multiple teams.
- Processes all submissions using the `GMManalyse` class.
- Computes and visualizes results, including fitted GMM parameters, histograms, and density plots.

Workflow
--------
The workflow is structured as follows:

- **Initialization**:

  - Sets up working directories and paths for data input and output.
  - Creates instances of `GBEval` for each team to handle their data submissions.
  - Loads additional metadata, such as team-specific parameters and configurations.

- **Data Loading**:

  - Reads posterior samples from CSV files for each team.
  - Extracts additional posterior samples from HDF5 files where applicable.

- **Submission Processing**:

  - Uses the `GMManalyse` class to fit GMMs to all team submissions.
  - Computes tabular distributions and histograms of GMM components for each team.

- **Visualization**:

  - Generates combined visualizations, including histograms and density plots for all teams.
  - Creates team-specific visualizations, highlighting individual parameter distributions.

- **Parameter Processing**:

  - Processes selected parameters for each team, based on user-defined configurations.
  - Applies GMM fitting and analysis to these parameters, saving detailed results.

Input Data Structure
--------------------
The input data consists of posterior samples and metadata for each team, formatted as CSV or HDF5 files.

- **Posterior Samples**: Numerical values representing the distribution of astrophysical parameters.
- **Metadata**: Information on team-specific submissions, including configurations and parameter lists.

Example of input files:

- `APC_full.csv`
- `team_erebor_LDC_submission_Sangria.h5`

Output Data Structure
---------------------
The results are stored in structured directories containing processed data, statistical summaries, and visualizations.

Structure
~~~~~~~~~

- **Processed Data**: CSV files with GMM parameters and distributions.
- **Visualizations**: PNG files showing combined and team-specific histograms and density plots.
- **Tabular Summaries**: Detailed tabular distributions for each team and parameter.

Example directory structure:

.. code-block:: text

    GMM_Results/
    ├── Data/
    │   ├── APC_GMM_Parameters.csv
    │   ├── USA_GMM_Distributions.csv
    │   ├── ETH_GMM_Parameters.csv
    │   ├── AEI_GMM_Distributions.csv
    │   └── GEE_GMM_Distributions.csv
    ├── Figures/
    │   ├── Combined_Histograms.png
    │   ├── Combined_Density_Plots.png
    │   ├── APC_Density_Plots.png
    │   ├── USA_Histograms.png
    │   ├── ETH_Histograms.png
    │   ├── AEI_Density_Plots.png
    │   └── GEE_Histograms.png
    ├── Summaries/
    │   ├── Tabular_Distribution_APC.csv
    │   ├── Tabular_Distribution_USA.csv
    │   ├── Tabular_Distribution_ETH.csv
    │   ├── Tabular_Distribution_AEI.csv
    │   └── Tabular_Distribution_GEE.csv

Description of Files
~~~~~~~~~~~~~~~~~~~~

- **Data**:

  - Contains GMM parameters and distributions for each team.
  - Example:

    - `APC_GMM_Parameters.csv`: Includes the mean, variance, and weight of each Gaussian component for the APC team.

- **Figures**:

  - Visualizations summarizing the GMM analysis for all teams and specific parameters.
  - Examples:

    - `Combined_Histograms.png`: Shows a combined histogram for all teams.
    - `APC_Density_Plots.png`: Visualizes the density plots for parameters of the APC team.

- **Summaries**:

  - Tabular representations of GMM results, including the number of Gaussian components and distributions for each parameter.
  - Example:

    - `Tabular_Distribution_USA.csv`: Contains a summary of GMM distributions for the USA team.

Purpose of the Directory Structure
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Organized Results**:

  - Each team's data and results are clearly separated to avoid confusion.
  - Combined visualizations provide an overview of all teams' contributions.

- **Ease of Access**:

  - The structure ensures that users can quickly locate and analyze results for specific teams or parameters.

- **Flexibility**:

  - The modular design allows for easy addition of new teams, parameters, or visualizations without disrupting the existing organization.
    
main_gmm Workflow
+++++++++++++++++

Initialization
--------------
The script begins by setting up the working environment:

- **Working Directories**:

  - `workdir`: Path to the main working directory containing all data and results.
  - `load_data_folder`: Directory containing posterior samples in CSV format.
  - `strGMM_base`: Base directory for saving GMM analysis results.

- **Team Data Configuration**:

  - Instances of `GBEval` are created for each team to manage their specific submissions.
  - CSV files for posterior samples are loaded into Pandas DataFrames (`dfAPC`, `dfUSA`, etc.).
  - Metadata and additional posterior samples are extracted from HDF5 files for teams like `AEI`.

Example code:

.. code-block:: python

    workdir = "/path/to/Data"
    load_data_folder = workdir + "/DATA_error_from_posterior/"
    strGMM_base = workdir + "/GMM/"
    gb_apc = GBEval('apc-l2it', workdir, submitted_noise=True)
    dfAPC = pd.read_csv(load_data_folder + 'APC_full.csv')

Data Loading
------------
The script loads data for all teams, combining posterior samples from CSV files and additional metadata from HDF5 files. The loaded data is organized into dictionaries:

- **Data Dictionary**:

  - Keys: Team names (`"APC"`, `"USA"`, etc.).
  - Values: Tuples containing the `GBEval` instance and the corresponding DataFrame.

Example code:

.. code-block:: python

    data = {
        "APC": (gb_apc, dfAPC),
        "USA": (gb_usa, dfUSA),
        "ETH": (gb_eth, dfETH),
        "AEI": (gb_aei, dfAEI, df),
        "GEE": (gb_gee, dfGEE)
    }

Submission Processing
---------------------
The `process_all_submissions` method of the `GMManalyse` class is invoked to process all team submissions:

- **Steps**:

  - Iterates through all teams and their respective data.
  - Fits Gaussian Mixture Models (GMMs) to the posterior samples.
  - Saves fitted parameters, histograms, and density plots in team-specific directories.

- **Parameters**:

  - `data`: Dictionary of team data.
  - `strGMM_base`: Base directory for saving GMM results.
  - `max_n_gmm`: Maximum number of Gaussian components to fit.

Example code:

.. code-block:: python

    gmm_analyser.process_all_submissions(data, strGMM_base, max_n_gmm)

Visualization
-------------
The script generates visualizations to summarize GMM analysis results:

- **Combined Visualizations**:

  - Histograms and density plots for all teams, saved as PNG files.
  - Examples:

    - `GMM_stats_combined.png`: Combined histogram.
    - `GMM_density_combined.png`: Combined density plot.

- **Team-Specific Visualizations**:

  - Individual histograms and density plots for each team.
  - Saved as `GMM_stats_<team>.png` and `GMM_density_<team>.png`.

Example code:

.. code-block:: python

    gmm_analyser.plot_gmm_histogram(
        Hist_N_GMM, ShortStringParams, teams,
        os.path.join(save_path_base, "GMM_stats_combined.png"), max_n_gmm=max_n_gmm
    )

Parameter Processing
---------------------
The script uses the `process_selected_parameters` method to analyze specific parameters for each team:

- **Steps**:

  - Activates specific parameters based on the `Name_keys` and `Name_OnOFF` configuration.
  - Fits GMMs to the selected parameters.
  - Saves results, including fitted GMM parameters and visualizations.

- **Parameters**:

  - `N_GMM`: Matrix indicating the number of GMM components for each subset and parameter.
  - `data_folder`: Directory for saving results.
  - `team_name`: Name of the team being processed.
  - `Name_keys`: List of parameter names to analyze.
  - `Name_OnOFF`: List of binary flags indicating whether a parameter is active (1 = active, 0 = inactive).
  - `N_bin`: Number of Gaussian components to fit.

Example code:

.. code-block:: python

    gmm_analyser.process_selected_parameters(
        N_GMM[team_name], strGMM_base + f"{team_name}/", team_name,
        Name_keys, Name_OnOFF, N_bin
    )    

Usage
-----
To execute the **main_gmm.py** script:

- Verify that all input data files (e.g., posterior samples) are correctly placed in the directories specified in the script.
- Adjust the `workdir` and other paths in the script to match your system setup.

Run the script in a terminal:

.. code-block:: bash

    python main_gmm.py

Expected Outputs
----------------
The script generates:

- Fitted GMM parameters as CSV files for each team.
- Visualizations such as histograms and density plots.
- Summaries of tabular distributions for posterior analysis.

Dependencies
------------
Ensure the following Python packages are installed before running the script:

- `numpy`
- `pandas`
- `matplotlib`
- `scikit-learn`

Error Handling
--------------
If any input file is missing or paths are incorrect, the script will raise a `FileNotFoundError`. Double-check the `workdir` and input file paths in the script configuration.
    
      
