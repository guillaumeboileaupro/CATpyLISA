=============================
Normal_Test Documentation
=============================

Introduction
============

The `Normal_Test` module is a powerful tool for assessing the normality of data through statistical analysis. 
It implements three widely used statistical tests: the Shapiro-Wilk test, the Kolmogorov-Smirnov test, 
and the Agostino-Pearson test. These tests help determine whether a dataset follows a normal distribution, 
a critical assumption for many statistical methods and models.

Statistical Tests
=================

The `Normal_Test` module incorporates three main statistical tests to evaluate the normality of data distributions. Each test is tailored for specific scenarios and provides unique insights.

Shapiro-Wilk Test
-----------------

The Shapiro-Wilk test is one of the most commonly used tests for assessing normality in a dataset.

- **Statistic (W)**: The test generates a statistic, W, where values closer to 1 indicate stronger similarity to a normal distribution.
- **p-value**: A p-value less than 0.05 suggests that the null hypothesis of normality is rejected.
- **Use Case**: Particularly effective for small to medium-sized datasets.

The Shapiro-Wilk test evaluates how well the data matches the properties of a normal distribution by comparing observed data quantiles against expected normal quantiles.

Kolmogorov-Smirnov Test
-----------------------

The Kolmogorov-Smirnov (K-S) test compares a sample's empirical distribution with a theoretical reference distribution.

- **Statistic (D)**: The statistic, D, represents the maximum distance between the empirical and theoretical cumulative distribution functions.
- **p-value**: A p-value below 0.05 indicates a significant difference from the reference distribution.
- **Use Case**: Effective for large datasets but can lack sensitivity for smaller datasets.

The K-S test can detect deviations such as shifts or spreads in the dataset relative to the theoretical distribution.

Agostino-Pearson Test
----------------------

The Agostino-Pearson test assesses normality by analyzing the skewness and kurtosis of a dataset.

- **Statistic (K²)**: Combines measures of skewness (asymmetry) and kurtosis (tailedness) into a single value.
- **p-value**: If the p-value is below 0.05, the data significantly deviates from a normal distribution.
- **Use Case**: Best suited for moderate to large datasets.

This test evaluates whether the asymmetry and peak characteristics of the data deviate significantly from those of a normal distribution.



Tests Explained
===============

Shapiro-Wilk Test
-----------------

The Shapiro-Wilk test evaluates whether a dataset is drawn from a normal distribution. It is particularly 
useful for small to medium-sized datasets and is one of the most powerful normality tests available.

- **Null Hypothesis** (*H_0*): The dataset follows a normal distribution.
- **Alternative Hypothesis** (*H_1*): The dataset does not follow a normal distribution.

The test computes a statistic *W*, which measures how well the data matches a normal distribution. The closer *W* is to 1, the more likely the data is normally distributed. A *p* value is also calculated:
- If *p < 0.05*, reject *H_0*: the data is not normally distributed.
- If *p >= 0.05*, fail to reject *H_0*: the data may be normally distributed.

The Shapiro-Wilk test is particularly sensitive to departures from normality in small datasets. However, its sensitivity may decrease for very large datasets, where even small deviations from normality can lead to a rejection of *H_0*.

Kolmogorov-Smirnov Test
-----------------------

The Kolmogorov-Smirnov (K-S) test compares the empirical cumulative distribution function (ECDF) of a dataset 
to a reference distribution (e.g., a normal distribution). It is versatile and works with datasets of various sizes.

- **Null Hypothesis** (*H_0*): The dataset follows the reference distribution.
- **Alternative Hypothesis** (*H_1*): The dataset does not follow the reference distribution.

The test calculates a statistic *D*, which represents the maximum difference between the ECDF of the data 
and the CDF of the reference distribution. A *p* value is also calculated:
- If *p < 0.05*, reject *H_0*: the dataset significantly differs from the reference distribution.
- If *p >= 0.05*, fail to reject *H_0*: the dataset may follow the reference distribution.

The K-S test is less sensitive to deviations in the tails of the distribution and works best for larger datasets. However, it is less powerful than the Shapiro-Wilk test for small datasets.

Agostino-Pearson Test
---------------------

The Agostino-Pearson test evaluates normality by combining skewness (asymmetry of the distribution) 
and kurtosis (tailedness of the distribution) into a single test statistic. It is ideal for medium to large datasets.

- **Null Hypothesis** (*H_0*): The dataset follows a normal distribution.
- **Alternative Hypothesis** (*H_1*): The dataset does not follow a normal distribution.

The test computes the skewness (*g_1*) and kurtosis (*g_2*) of the dataset. These are used to calculate 
a statistic *K^2*, which combines both metrics. The *p* value associated with *K^2* determines the result:
- If *p < 0.05*, reject *H_0*: the data is not normally distributed.
- If *p >= 0.05*, fail to reject *H_0*: the data may be normally distributed.

The Agostino-Pearson test is particularly powerful for detecting deviations from normality in both skewness and kurtosis. However, it requires a minimum sample size to provide reliable results.

Together, these three tests offer complementary insights into normality. The Shapiro-Wilk test excels for smaller datasets, the Kolmogorov-Smirnov test is flexible for larger datasets, and the Agostino-Pearson test provides additional granularity by analyzing skewness and kurtosis.


Purpose and Scope
=================

The `Normal_Test` module is designed to assess the normality of datasets submitted by various teams. It applies rigorous statistical testing and visualization techniques to evaluate deviations from normality. By automating the analysis process, the module provides clarity on the statistical properties of datasets, ensuring the reliability of downstream analyses.

This tool is particularly suited for datasets from astrophysics experiments or other scientific domains where statistical integrity is essential.

Key Concepts
============

Statistical Normality
---------------------

Statistical normality is a fundamental property in data analysis. A dataset is considered normal if its distribution aligns with the Gaussian (or normal) distribution, characterized by its symmetrical bell shape. Assessing normality is a prerequisite for many statistical methods and tests.

Statistical Tests Implemented
-----------------------------

The module employs three key tests:

- **Shapiro-Wilk Test**:
  The Shapiro-Wilk test assesses whether a dataset follows a normal distribution. The statistic \(W\) measures alignment with normality, with values closer to 1 indicating greater normality. The p-value determines significance; if it is less than 0.05, the null hypothesis of normality is rejected. This test is most effective for small-to-medium sample sizes.

- **Kolmogorov-Smirnov Test**:
  The Kolmogorov-Smirnov test compares the dataset's empirical distribution to a theoretical normal distribution. The statistic \(D\) represents the largest difference between the empirical and theoretical distributions. A p-value below 0.05 suggests significant deviation from normality. This test is applicable to datasets of all sizes but is less powerful for small samples.

- **Agostino-Pearson Test**:
  The Agostino-Pearson test evaluates normality by analyzing skewness (asymmetry) and kurtosis (peakedness). The statistic \(K^2\) combines these measures to detect deviations from normality. A p-value below 0.05 indicates significant non-normality. This test is particularly suited for medium-to-large datasets.


Workflow Overview
=================

The `Normal_Test` module follows a streamlined workflow:

- **Dataset Loading**:
  Submissions from different teams are loaded into a structured format to ensure compatibility with statistical tests.

- **Application of Statistical Tests**:
  The Shapiro-Wilk, Kolmogorov-Smirnov, and Agostino-Pearson tests are applied to each dataset, computing statistics (\(W\), \(D\), \(K^2\)) and p-values for all parameters.

- **Visualization**:
  Comparative plots are generated for each test and dataset, highlighting parameters that deviate significantly from normality.

- **Output Generation**:
  Test results and visualizations are saved in predefined directories for easy access and further analysis.

Input Data Structure
====================

The module accepts datasets structured as CSV files, with each file containing the following columns:

- `Frequency`: Frequency values for the data.
- `Amplitude`: Signal amplitude values.
- `fdot`: Frequency derivative values.
- `EclipticLatitude`: Latitude in radians.
- `EclipticLongitude`: Longitude in radians.
- `Inclination`: Inclination angle in radians.
- `InitialPhase`: Initial phase of the signal.
- `Polarization`: Polarization angle.

Each CSV file corresponds to a submission from a team, and its name indicates the team (e.g., `APC_full.csv`).

Output Data Structure
=====================

The module produces the following outputs:

**Visualizations**:

  - Plots for each statistical test (e.g., Shapiro-Wilk, Kolmogorov-Smirnov, Agostino-Pearson).
  - Comparative visualizations highlighting significant deviations from normality.

**Processed CSV Files**:
  CSV files containing the computed statistics (\(W\), \(D\), \(K^2\)) and p-values for each parameter.

**Summary Reports**:
  Summary statistics and visualizations stored in dedicated directories for each test and team.

Classes and Methods
===================

The main class in the module is `NormalTestProcessor`. It handles the following:

**Initialization**:
  Sets the working directory, source folder for plots, and folder for loading datasets.

**Data Loading**:
  Reads CSV files for each submission and prepares them for analysis.

**Statistical Testing**:
  Applies the Shapiro-Wilk, Kolmogorov-Smirnov, and Agostino-Pearson tests to the datasets.

**Visualization**:
  Generates plots for the test results, including mean-over-standard-deviation plots and comparative analyses.

**File Management**:
  Saves results and visualizations in organized directories.

Each method in the class is designed for modularity, allowing users to execute specific tests or generate custom visualizations.


NormalTestProcessor Class
-------------------------

Attributes
~~~~~~~~~~

- **`workdir`** *(str)*:  
  The working directory for all data processing and outputs.

- **`src_folder`** *(str)*:  
  Directory where output plots and visualizations are saved.

- **`load_data_folder`** *(str)*:  
  Path to the directory containing the input data files.

- **`params`** *(list[str])*:  
  List of parameter names analyzed (e.g., `Frequency`, `Amplitude`).

- **`string_params`** *(list[str])*:  
  Human-readable labels for parameters, used in visualizations.

- **`short_string_params`** *(list[str])*:  
  Abbreviated labels for parameters, useful in compact plots.

Methods
~~~~~~~

Functions
=========

__init__
--------
Initializes the `NormalTestProcessor` class with required paths and constants.

 **Parameters**:

  - `workdir` (*str*): Working directory containing data files.
  - `src_folder` (*str*): Directory to save plots and results.
  - `load_data_folder` (*str*): Directory containing loaded posterior data.

 **Purpose**:
  Sets up the processing environment for normality tests, including Shapiro-Wilk, Kolmogorov-Smirnov, and Agostino-Pearson tests. It also initializes visualization settings and stores team-specific configurations.

 **Returns**: None.

 **Example**:

.. code-block:: python

      processor = NormalTestProcessor("/path/to/workdir", "/path/to/src", "/path/to/data")
      print("Processor initialized successfully.")

colorsub
--------
Returns a color based on the team name.

 **Parameters**: `namesub` (*str*): Name of the team.

 **Returns**:  (*str*): Color associated with the team.

 **Purpose**:
  Assigns a specific color to each team for consistent visualization in plots.

 **Example**:

 .. code-block:: python

      color = processor.colorsub("apc-l2it")
      print(f"Color for APC: {color}")


nametogb
--------
Retrieves the `GBEval` object or "injection" corresponding to the given name.

 **Parameters**: `name` (*str*): Name of the dataset (e.g., `"APC"`, `"USA"`, `"ETH"`, `"AEI"`, `"INJ"`).

 **Returns**:  Corresponding `GBEval` object or `"injection"`.

 **Purpose**:
  Maps dataset names to their respective objects or identifiers for further processing.

 **Example**:
  
  .. code-block:: python

      gb_object = processor.nametogb("APC")
      print(f"GBEval Object: {gb_object}")

---

nametocat
---------
Retrieves the DataFrame corresponding to the given dataset name.

 **Parameters**: `name` (*str*): Name of the dataset (e.g., `"APC"`, `"USA"`, `"ETH"`, `"AEI"`, `"INJ"`).

 **Returns**:  (*DataFrame*): Corresponding dataset.

 **Example**:
  
  .. code-block:: python

      df = processor.nametocat("APC")
      print(f"Dataset loaded with {len(df)} entries.")

load_submission_data
--------------------
Loads data for a specific team from a CSV file.

 **Parameters**:  `team_name` (*str*): Name of the team (e.g., `"apc-l2it"`).

 **Returns**: (*DataFrame*): Loaded data.

 **Raises**: `FileNotFoundError`: If the data file for the specified team is not found.

 **Purpose**:
  Fetches the precomputed catalog for the given team to facilitate further analysis.

 **Example**:
  
  .. code-block:: python

      data = processor.load_submission_data("apc-l2it")
      print(f"Loaded data with {len(data)} entries.")

process_injection_data
-----------------------
Processes the injection data for the specified team.

 **Parameters**:

  `gb_apc` (*GBEval*): The evaluation object for APC.
  
 **Returns**:

  (*DataFrame*): Processed DataFrame containing injection data.

 **Purpose**:

  Generates and saves the injection dataset with all necessary parameters and their errors, including SNR.

 **Example**:
  
  .. code-block:: python

      df_injection = processor.process_injection_data(gb_apc)
      print(f"Injection data contains {len(df_injection)} entries.")

_create_aei_catalog
--------------------
Creates a catalog for the AEI submission.

 **Parameters**:

  - `gb` (*GBEval*): Team-specific evaluation object.

 **Returns**:

  - (*DataFrame*): Constructed AEI catalog.

 **Purpose**:

  Generates the catalog for AEI submissions, computes parameter errors, and saves the results as a CSV file.

 **Example**:

  .. code-block:: python

      aei_catalog = processor._create_aei_catalog(gb)
      print(f"AEI catalog generated with {len(aei_catalog)} entries.")
      
_create_submission_catalog
--------------------------
Creates a catalog for a submission from the `GBEval` object.

 **Parameters**:

  - `gb` (*GBEval*): Team-specific evaluation object.

 **Returns**:

  - (*DataFrame*): Constructed catalog.

 **Purpose**:

  Extracts parameter data and associated errors from the submission and saves the catalog.

 **Example**:

  .. code-block:: python

      submission_catalog = processor._create_submission_catalog(gb)
      print(f"Submission catalog contains {len(submission_catalog)} entries.")

shapiro_wilk
------------
Performs the Shapiro-Wilk test for a set of parameters on a specific injection.

 **Parameters**:

  - `gb` (*GBEval*): Team-specific evaluator object.
  - `params` (*list*): List of parameter names to evaluate.
  - `index` (*int*): Index of the injection.

 **Returns**:  (*tuple*): A tuple containing two lists:

  - Shapiro-Wilk test statistics for each parameter.
  - Corresponding p-values.

 **Purpose**:

  Evaluates the normality of parameter distributions for a specific injection.

 **Example**:

  .. code-block:: python

      stats, pvalues = processor.shapiro_wilk(gb, ["Frequency", "Amplitude"], 0)
      print(f"Shapiro-Wilk stats: {stats}, p-values: {pvalues}")

shapiro_wilk_aei
----------------
Performs the Shapiro-Wilk test for AEI-specific data.

 **Parameters**:

  - `posteriors` (*dict*): Posterior data for AEI.

 **Returns**: (*tuple*): A tuple containing two lists:
  
  - Shapiro-Wilk test statistics for each parameter.
  - Corresponding p-values.

 **Purpose**:

  Evaluates the normality of posterior data distributions specific to AEI.

 **Example**:
  
  .. code-block:: python

      stats, pvalues = processor.shapiro_wilk_aei(aei_posteriors)
      print(f"Shapiro-Wilk stats: {stats}, p-values: {pvalues}")

agostino_pearson
-----------------
Performs the Agostino-Pearson test for a set of parameters on a specific injection.

 **Parameters**:  
  - `gb` (*GBEval*): Team-specific evaluator object.
  - `params` (*list*): List of parameter names to evaluate.
  - `index` (*int*): Index of the injection.


 **Returns**: (*tuple*): A tuple containing two lists:
  - Agostino-Pearson test statistics for each parameter.
  - Corresponding p-values.

 **Purpose**:
  
  Test the normality of parameter distributions for a specific injection.

 **Example**:
  
  .. code-block:: python

      stats, pvalues = processor.agostino_pearson(gb, ["Frequency", "Amplitude"], 0)
      print(f"Agostino-Pearson stats: {stats}, p-values: {pvalues}")

agostino_pearson_aei
---------------------
Performs the Agostino-Pearson test for AEI-specific data.

 **Parameters**:
  
  - `posteriors` (*dict*): Posterior data for AEI.

 **Returns**: (*tuple*): A tuple containing two lists:

  - Agostino-Pearson test statistics for each parameter.
  - Corresponding p-values.

 **Purpose**:

  Evaluate the normality of posterior data distributions specific to AEI.

 **Example**:

.. code-block:: python

      stats, pvalues = processor.agostino_pearson_aei(aei_posteriors)
      print(f"Agostino-Pearson stats: {stats}, p-values: {pvalues}")

kolmogorov_smirnov
-------------------
Performs the Kolmogorov-Smirnov test for a set of parameters on a specific injection.

 **Parameters**:
  
  - `gb` (*GBEval*): Team-specific evaluator object.
  - `params` (*list*): List of parameter names to evaluate.
  - `index` (*int*): Index of the injection.

 **Returns**: (*tuple*): A tuple containing two lists:
  
    - Kolmogorov-Smirnov test statistics for each parameter.
    - Corresponding p-values.

 **Purpose**:

  Tests the similarity of parameter distributions to a normal distribution for a specific injection.

 **Example**:

.. code-block:: python

      stats, pvalues = processor.kolmogorov_smirnov(gb, ["Frequency", "Amplitude"], 0)
      print(f"Kolmogorov-Smirnov stats: {stats}, p-values: {pvalues}")

kolmogorov_smirnov_aei
-----------------------
Performs the Kolmogorov-Smirnov test for AEI-specific data.

 **Parameters**:
  - `posteriors` (*dict*): Posterior data for AEI.

 **Returns**: (*tuple*): A tuple containing two lists:

  - Kolmogorov-Smirnov test statistics for each parameter.
  - Corresponding p-values.

 **Purpose**:

  Tests the similarity of AEI posterior data distributions to a normal distribution.

 **Example**:

.. code-block:: python

      stats, pvalues = processor.kolmogorov_smirnov_aei(aei_posteriors)
      print(f"Kolmogorov-Smirnov stats: {stats}, p-values: {pvalues}")

process_submission
------------------
Processes a single submission: loads data, computes statistics, and saves results.

 **Parameters**:
  
  - `gb` (*GBEval*): Team-specific evaluation object.
  - `team_name` (*str*): Name of the team.

 **Returns**:
  - (*DataFrame*): Processed results with computed statistics.

 **Purpose**: Handles the complete processing workflow for a submission, including:

  - Loading the team’s data.
  - Computing Shapiro-Wilk, Kolmogorov-Smirnov, and Agostino-Pearson statistics.
  - Saving processed results to a CSV file.

 **Example**:

  .. code-block:: python

      processed_df = processor.process_submission(gb, "apc-l2it")
      print(f"Processed results saved with {len(processed_df)} entries.")

data_set_stat
--------------
Extracts and organizes statistical test results into a structured DataFrame.

 **Parameters**:

  - `cat` (*DataFrame*): Dataset containing statistical test results.
  - `index_cat` (*int*): Index of the dataset to extract statistics for.
  - `name` (*str*): Name of the dataset or team.

 **Returns**:
  - (*DataFrame*): Structured DataFrame with statistical test results.

 **Purpose**:
  Aggregates statistics and p-values for Shapiro-Wilk, Kolmogorov-Smirnov, and Agostino-Pearson tests into a tabular format for easy analysis.

 **Example**:
  .. code-block:: python

      stats_df = processor.data_set_stat(cat, 0, "apc-l2it")
      print(f"Structured stats DataFrame:\n{stats_df}")

posteriors
----------
Generates and saves plots comparing posterior distributions for two datasets.

 **Parameters**:
  - `latex_params` (*str*): Parameter set in LaTeX format for the title.
  - `index1` (*int*): Index of the first dataset.
  - `gb1` (*GBEval*): Evaluator for the first dataset.
  - `cat1` (*DataFrame*): Data for the first dataset.
  - `name1` (*str*): Name of the first dataset or team.
  - `index2` (*int*): Index of the second dataset.
  - `gb2` (*GBEval*): Evaluator for the second dataset.
  - `cat2` (*DataFrame*): Data for the second dataset.
  - `name2` (*str*): Name of the second dataset or team.
  - `savefolders` (*str*, optional): Path to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Compares posterior distributions between two datasets, including injection data, by generating histograms, scatter plots, and summaries.

 **Example**:
  .. code-block:: python

      processor.posteriors("Frequency", 0, gb1, cat1, "apc-l2it", 1, gb2, cat2, "Injection")

traces
-------
Generates and saves line plots comparing posterior traces for two datasets.

 **Parameters**:
  - `latex_params` (*str*): Parameter set in LaTeX format for the title.
  - `index1` (*int*): Index of the first dataset.
  - `gb1` (*GBEval*): Evaluator for the first dataset.
  - `cat1` (*DataFrame*): Data for the first dataset.
  - `name1` (*str*): Name of the first dataset or team.
  - `index2` (*int*): Index of the second dataset.
  - `gb2` (*GBEval*): Evaluator for the second dataset.
  - `cat2` (*DataFrame*): Data for the second dataset.
  - `name2` (*str*): Name of the second dataset or team.
  - `savefolders` (*str*, optional): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Visualizes posterior traces between two datasets, allowing detailed comparison of parameter evolution.

 **Example**:
  .. code-block:: python

      processor.traces("Frequency", 0, gb1, cat1, "apc-l2it", 1, gb2, cat2, "Injection")

plot_posteriors
---------------
Plots posterior distributions for multiple teams, including AEI.

 **Parameters**:
  - `gb_objects` (*dict*): Mapping of team names to their `GBEval` objects.
  - `i_inj` (*int*): Index of the injection to plot.
  - `save_path` (*str*, optional): Path to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Generates scatter plots comparing pairs of posterior parameters across multiple teams, handling specific cases like AEI data.

 **Example**:
  .. code-block:: python

      processor.plot_posteriors(gb_objects, 0, save_path="/path/to/output.png")

paramsposterior
---------------
Generates posterior parameters and saves the corresponding plots.

 **Parameters**:
  - `nstd` (*int*): Standard deviation level (e.g., 1, 2, 3, or 5).
  - `name1` (*str*): Name of the first submission (e.g., `"APC"`, `"USA"`, `"ETH"`, or `"INJ"`).
  - `name2` (*str*): Name of the second submission.
  - `params_set_index` (*int*): Index of the parameter set.
  - `index_cat_1_2` (*int*): Index of the catalog to process.

 **Returns**:
  - None.

 **Purpose**:
  Compares posterior parameters between two submissions and saves the results as visual plots.

 **Example**:
  .. code-block:: python

      processor.paramsposterior(1, "APC", "USA", 0, 1220)

paramsposterior_withhtmlplot
----------------------------
Generates posterior parameters and saves plots in an HTML-compatible format.

 **Parameters**:
  - `name1` (*str*): Name of the first submission.
  - `index1` (*int*): Index of the first submission.
  - `name2` (*str*): Name of the second submission.
  - `index2` (*int*): Index of the second submission.

 **Returns**:
  - None.

 **Purpose**:
  Creates detailed visual comparisons between two datasets and saves them in an accessible format for web-based analysis.

 **Example**:
  .. code-block:: python

      processor.paramsposterior_withhtmlplot("APC", 5279, "USA", 5564)

params_trace
------------
Generates trace parameters and saves the corresponding plots.

 **Parameters**:
  - `nstd` (*int*): Standard deviation level (e.g., 1, 2, 3, or 5).
  - `name1` (*str*): Name of the first submission.
  - `name2` (*str*): Name of the second submission.
  - `params_set_index` (*int*): Index of the parameter set.
  - `index_cat_1_2` (*int*): Index of the catalog to process.

 **Returns**:
  - None.

 **Purpose**:
  Compares parameter traces between two submissions and saves the results as visual plots.

 **Example**:
  .. code-block:: python

      processor.params_trace(1, "APC", "USA", 0, 1220)

params_trace_withhtmlplot
-------------------------
Generates trace parameters and saves plots in an HTML-compatible format.

 **Parameters**:
  - `name1` (*str*): Name of the first submission.
  - `index1` (*int*): Index of the first submission.
  - `name2` (*str*): Name of the second submission.
  - `index2` (*int*): Index of the second submission.

 **Returns**:
  - None.

 **Purpose**:
  Create detailed visual comparisons of traces between two datasets and saves them in an accessible format for web-based analysis.

 **Example**:

  .. code-block:: python

      processor.params_trace_withhtmlplot("APC", 5279, "USA", 5564)

plot_mean_over_std
------------------
Generates scatter plots for parameters and their mean over standard deviation for a single submission.

 **Parameters**:

   - `gb` (*GBEval*): The evaluator object for the submission.
   - `dataframe` (*DataFrame*): Data corresponding to the submission.
   - `save_folder` (*str*): Folder to save the plot.

 **Returns**: None

 **Purpose**:

  Visualize the ratio of the mean over the standard deviation for parameters in a submission.

 **Example**:

.. code-block:: python

      processor.plot_mean_over_std(gb, dataframe, save_folder="/path/to/save")

plot_shapiro_test
-----------------

Generates Shapiro-Wilk test plots for a single submission.

 **Parameters**:

  - `gb` (*GBEval*): The evaluator object for the submission.
  - `stats` (*list*): Shapiro-Wilk statistics for the submission.
  - `pvalues` (*list*): P-values for the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:

  Visualizes Shapiro-Wilk test results for parameters, including test statistics and p-values.

 **Example**:

 .. code-block:: python

      processor.plot_shapiro_test(gb, stats, pvalues, save_folder="/path/to/save")

plot_shapiro_with_snr
---------------------
Generates Shapiro-Wilk test plots with SNR color coding for a single submission.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `stats` (*list*): Shapiro-Wilk statistics for the submission.
  - `pvalues` (*list*): P-values for the submission.
  - `snr` (*list*): Signal-to-Noise Ratio (SNR) for the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Visualizes Shapiro-Wilk test results for parameters, with color-coded SNR values.

 **Example**:
  .. code-block:: python

      processor.plot_shapiro_with_snr(gb, stats, pvalues, snr, save_folder="/path/to/save")

plot_shapiro_above_threshold
----------------------------
Generates Shapiro-Wilk test plots for values above a p-value threshold.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - (*np.ndarray*): The count of candidates with p-values above the threshold for each parameter.

 **Purpose**:
  Highlights parameter distributions where Shapiro-Wilk test p-values exceed a defined threshold, providing insights into candidate reliability.

 **Example**:
  .. code-block:: python

      nb_candidates = processor.plot_shapiro_above_threshold(gb, dataframe, save_folder="/path/to/save")
      print(f"Number of candidates above threshold: {nb_candidates}")

plot_shapiro_above_threshold_with_snr
-------------------------------------
Generates Shapiro-Wilk test plots with SNR color coding for values above a p-value threshold.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Visualizes Shapiro-Wilk test results for candidates above the threshold with SNR color coding, enhancing the interpretation of data quality.

 **Example**:
  .. code-block:: python

      processor.plot_shapiro_above_threshold_with_snr(gb, dataframe, save_folder="/path/to/save")

plot_shapiro_params_above_threshold
-----------------------------------
Generates Shapiro-Wilk test plots for parameters above a p-value threshold.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Highlights parameter distributions where Shapiro-Wilk test p-values exceed a threshold, broken down by parameter for detailed insights.

 **Example**:
 
  .. code-block:: python

      processor.plot_shapiro_params_above_threshold(gb, dataframe, save_folder="/path/to/save")

plot_mean_over_std [see previous with same name ?]
--------------------------------------------------
Generates scatter plots of mean over standard deviation for parameters in a single submission.

 **Parameters**:
  
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:  None.

 **Purpose**:
  
  Visualize the ratio of the mean to the standard deviation for parameters to analyze relative variability.

 **Example**:
  
  .. code-block:: python

      processor.plot_mean_over_std(gb, dataframe, save_folder="/path/to/save")

plot_kolmogorov_smirnov
-----------------------
Generates Kolmogorov-Smirnov test plots for a single submission.

 **Parameters**:
  
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**: None.

 **Purpose**:
  Visualize the Kolmogorov-Smirnov test results for parameters, highlighting discrepancies from a normal distribution.

 **Example**:
  .. code-block:: python

      processor.plot_kolmogorov_smirnov(gb, dataframe, save_folder="/path/to/save")

plot_agostino_pearson
---------------------
Generates Agostino-Pearson test plots for a single submission.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Visualizes Agostino-Pearson test results for parameters, showcasing deviations from normality.

 **Example**:
  .. code-block:: python

      processor.plot_agostino_pearson(gb, dataframe, save_folder="/path/to/save")
      
plot_kolmogorov_with_snr
------------------------
Generates Kolmogorov-Smirnov test plots with SNR color coding for a single submission.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Visualizes the Kolmogorov-Smirnov test results for parameters, with SNR values represented using a color-coded scale.

 **Example**:
  .. code-block:: python

      processor.plot_kolmogorov_with_snr(gb, dataframe, save_folder="/path/to/save")

plot_kolmogorov_above_threshold
-------------------------------
Generates Kolmogorov-Smirnov test plots for values above a p-value threshold.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - (*np.ndarray*): The count of candidates with p-values above the threshold for each parameter.

 **Purpose**:
  Highlights parameter distributions where Kolmogorov-Smirnov test p-values exceed a defined threshold, providing insights into candidate reliability.

 **Example**:
  .. code-block:: python

      nb_candidates = processor.plot_kolmogorov_above_threshold(gb, dataframe, save_folder="/path/to/save")
      print(f"Number of candidates above threshold: {nb_candidates}")

plot_kolmogorov_params_above_threshold
--------------------------------------
Generates Kolmogorov-Smirnov test plots for parameters above a p-value threshold.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Highlights parameter distributions where Kolmogorov-Smirnov test p-values exceed a threshold, broken down by parameter for detailed insights.

 **Example**:
  .. code-block:: python

      processor.plot_kolmogorov_params_above_threshold(gb, dataframe, save_folder="/path/to/save")

plot_agostino_with_snr
----------------------
Generates Agostino-Pearson test plots with SNR color coding for a single submission.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Visualizes the Agostino-Pearson test results for parameters, with SNR values represented using a color-coded scale.

 **Example**:
  .. code-block:: python

      processor.plot_agostino_with_snr(gb, dataframe, save_folder="/path/to/save")

plot_agostino_pvalues
---------------------
Generates visualizations of Agostino-Pearson test p-values for a single submission.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Visualizes the p-values from Agostino-Pearson tests, aiding in identifying candidates with high statistical significance.

 **Example**:
  .. code-block:: python

      processor.plot_agostino_pvalues(gb, dataframe, save_folder="/path/to/save")

plot_agostino_with_params
-------------------------
Generates Agostino-Pearson test plots for specific parameters.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Visualizes Agostino-Pearson test results for specific parameters to evaluate their deviations from normality.

 **Example**:
  .. code-block:: python

      processor.plot_agostino_with_params(gb, dataframe, save_folder="/path/to/save")

plot_agostino_snr
-----------------
Generates Agostino-Pearson test plots with SNR values.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Creates visualizations that include both Agostino-Pearson test results and SNR information, offering a multi-dimensional perspective on data quality.

 **Example**:
  .. code-block:: python

      processor.plot_agostino_snr(gb, dataframe, save_folder="/path/to/save")
      
plot_agostino_with_snr
----------------------
Generates Agostino-Pearson test plots with SNR color coding for a single submission.

 **Parameters**:
  - `gb` (*GBEval*): The evaluator object for the submission.
  - `dataframe` (*DataFrame*): Data corresponding to the submission.
  - `save_folder` (*str*): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Visualizes Agostino-Pearson test results for parameters with SNR values as a color-coded scale to enhance data interpretation.

 **Example**:
  .. code-block:: python

      processor.plot_agostino_with_snr(gb, dataframe, save_folder="/path/to/save")

data_set_stat
--------------
Extracts and organizes statistical test results into a structured DataFrame.

 **Parameters**:
  - `cat` (*DataFrame*): Dataset containing statistical test results.
  - `index_cat` (*int*): Index of the dataset to extract statistics for.
  - `name` (*str*): Name of the dataset or team.

 **Returns**:
  - (*DataFrame*): Structured DataFrame with statistical test results.

 **Purpose**:
  Aggregates statistics and p-values for Shapiro-Wilk, Kolmogorov-Smirnov, and Agostino-Pearson tests into a tabular format for easy analysis.

 **Example**:
  .. code-block:: python

      stats_df = processor.data_set_stat(cat, 0, "apc-l2it")
      print(f"Structured stats DataFrame:\n{stats_df}")

paramsposterior
---------------
Generates posterior parameters and saves the corresponding plots.

 **Parameters**:
  - `nstd` (*int*): Standard deviation level (e.g., 1, 2, 3, or 5).
  - `name1` (*str*): Name of the first submission (e.g., `"APC"`, `"USA"`, `"ETH"`, or `"INJ"`).
  - `name2` (*str*): Name of the second submission.
  - `params_set_index` (*int*): Index of the parameter set.
  - `index_cat_1_2` (*int*): Index of the catalog to process.

 **Returns**:
  - None.

 **Purpose**:
  Compares posterior parameters between two submissions and saves the results as visual plots.

 **Example**:
  .. code-block:: python

      processor.paramsposterior(1, "APC", "USA", 0, 1220)

paramsposterior_withhtmlplot
----------------------------
Generates posterior parameters and saves plots in an HTML-compatible format.

 **Parameters**:
  - `name1` (*str*): Name of the first submission.
  - `index1` (*int*): Index of the first submission.
  - `name2` (*str*): Name of the second submission.
  - `index2` (*int*): Index of the second submission.

 **Returns**:
  - None.

 **Purpose**:
  Creates detailed visual comparisons between two datasets and saves them in an accessible format for web-based analysis.

 **Example**:
  .. code-block:: python

      processor.paramsposterior_withhtmlplot("APC", 5279, "USA", 5564)

params_trace
------------
Generates trace parameters and saves the corresponding plots.

 **Parameters**:
  - `nstd` (*int*): Standard deviation level (e.g., 1, 2, 3, or 5).
  - `name1` (*str*): Name of the first submission.
  - `name2` (*str*): Name of the second submission.
  - `params_set_index` (*int*): Index of the parameter set.
  - `index_cat_1_2` (*int*): Index of the catalog to process.

 **Returns**:
  - None.

 **Purpose**:
  Compares parameter traces between two submissions and saves the results as visual plots.

 **Example**:
  .. code-block:: python

      processor.params_trace(1, "APC", "USA", 0, 1220)

params_trace_withhtmlplot
-------------------------
Generates trace parameters and saves plots in an HTML-compatible format.

 **Parameters**:
  - `name1` (*str*): Name of the first submission.
  - `index1` (*int*): Index of the first submission.
  - `name2` (*str*): Name of the second submission.
  - `index2` (*int*): Index of the second submission.

 **Returns**:
  - None.

 **Purpose**:
  Creates detailed visual comparisons of traces between two datasets and saves them in an accessible format for web-based analysis.

 **Example**:
  .. code-block:: python

      processor.params_trace_withhtmlplot("APC", 5279, "USA", 5564)

plot_traces
-----------
Generates and saves line plots comparing posterior traces for two datasets.

 **Parameters**:
  - `latex_params` (*str*): Parameter set in LaTeX format for the title.
  - `index1` (*int*): Index of the first dataset.
  - `gb1` (*GBEval*): Evaluator for the first dataset.
  - `cat1` (*DataFrame*): Data for the first dataset.
  - `name1` (*str*): Name of the first dataset or team.
  - `index2` (*int*): Index of the second dataset.
  - `gb2` (*GBEval*): Evaluator for the second dataset.
  - `cat2` (*DataFrame*): Data for the second dataset.
  - `name2` (*str*): Name of the second dataset or team.
  - `savefolders` (*str*, optional): Folder to save the plot.

 **Returns**:
  - None.

 **Purpose**:
  Visualizes posterior traces between two datasets, allowing detailed comparison of parameter evolution.

 **Example**:
  .. code-block:: python

      processor.plot_traces("Frequency", 0, gb1, cat1, "apc-l2it", 1, gb2, cat2, "Injection")
      
Main Script Description
=======================

The `main_normal_test.py` script orchestrates the processing and analysis of data from various teams using the `NormalTestProcessor` class. It integrates data processing, statistical testing, and visualization in a structured workflow.

Initialization
--------------
The working directory, source folder for results and plots, and the folder for loading data are defined. If these directories do not exist, they are created. An instance of the `NormalTestProcessor` class is then initialized with these paths to manage the normality testing workflow.

.. code-block:: python

    workdir = "/home/gboileau/Documents/Postdoc/Data"
    src_folder = f"{workdir}/Figures/Normal"
    load_data_folder = f"{workdir}/DATA_error_from_posterior/"
    if not os.path.exists(src_folder): os.makedirs(src_folder)
    if not os.path.exists(load_data_folder): os.makedirs(load_data_folder)

    processor = NormalTestProcessor(workdir, src_folder, load_data_folder)

Loading and Processing Submissions
----------------------------------
A list of teams is defined, and a `GBEval` object is instantiated for each team. Each team's data is processed using the `process_submission` method of `NormalTestProcessor`. If required, missing catalogs are created using methods like `_create_submission_catalog`.

.. code-block:: python

    teams = ["apc-l2it", "msfc-montana", "eth", "erebor", "Gee-moo"]
    gb_objects = {team: GBEval(team, workdir, submitted_noise=True) for team in teams}

    for team, gb in gb_objects.items():
        processor.process_submission(gb, team)

Processing Injection Data
-------------------------
Injection data is processed separately to provide a baseline for comparison. Using the `process_injection_data` method, the injection catalog is generated, including parameters like frequency, amplitude, and their associated errors. The resulting catalog is saved for future analysis.

.. code-block:: python

    gb_apc = gb_objects["apc-l2it"]
    df_inj = processor.process_injection_data(gb_apc)

Generating Visualizations
-------------------------
Several visualizations are generated for both the team submissions and the injection data. These visualizations are created using methods like:
- `plot_posteriors`: Generates scatter plots comparing posterior parameter distributions across teams.
- `params_trace`: Compares parameter traces between submissions.
- `paramsposterior`: Provides a detailed comparison of posterior parameter distributions.

Visualizations are saved in the specified directories for future interpretation.

.. code-block:: python

    i_inj = 0
    processor.posteriors("Frequency", 0, gb_apc, pd.read_csv(f"{load_data_folder}/apc-l2it_full.csv"),
                         "apc-l2it", i_inj, None, pd.read_csv(f"{load_data_folder}/INJ_full.csv"), "Injection", src_folder)
    processor.params_trace(1, "APC", "USA", 0, 1220)

Analyzing Statistical Tests
---------------------------
For each team, statistical tests such as Shapiro-Wilk, Kolmogorov-Smirnov, and Agostino-Pearson are performed on the catalog data. Results are visualized and saved, including:
- Candidates that pass defined p-value thresholds.
- Trends and comparisons of test statistics (e.g., Shapiro-Wilk statistics plotted against SNR).

.. code-block:: python

    dataframes = [
        pd.read_csv(f"{load_data_folder}/{team}_full.csv") for team in ["APC", "USA", "ETH", "AEI"]
    ]

    for gb, dataframe in zip(gb_objects.values(), dataframes):
        nb_shap = processor.plot_shapiro_above_threshold(gb, dataframe, save_folder=os.path.join(src_folder, "Shapiro_Up005"))
        print(f"Submission {gb.team}: Candidates above threshold per parameter: {nb_shap}")

Highlighting Candidate Reliability
----------------------------------
Statistical results, including candidates that pass significance thresholds, are summarized for each team. For instance, the number of candidates with p-values above 0.05 is highlighted for Shapiro-Wilk, Kolmogorov-Smirnov, and Agostino-Pearson tests.

.. code-block:: python

    for gb, dataframe in zip(gb_objects.values(), dataframes):
        nb_agostino = processor.plot_agostino_with_snr(gb, dataframe, save_folder=os.path.join(src_folder, "Agostino"))
        print(f"Number of candidates passing Agostino-Pearson test for {gb.team}: {nb_agostino}")


Classes interactions and dependencies
=====================================

Main Classes and interactions
-----------------------------
`NormalTestProcessor` is the primary class responsible for processing data, performing normality tests, and generating visualizations. 
`GBEval` is an external class used to represent team submissions. It contains catalogs and methods for extracting raw or posterior data.

The `GBEval` class provides data required by `NormalTestProcessor`, such as team catalogs and posteriors. Methods in `NormalTestProcessor`, like `process_submission` and `plot_posteriors`, rely on `GBEval` objects to access these datasets.

.. code-block:: python

    gb = GBEval("apc-l2it", workdir, submitted_noise=True)
    processor.process_submission(gb, "apc-l2it")

Dependencies Between Functions
------------------------------
- Data loading functions (`load_submission_data`, `_create_submission_catalog`) depend on `GBEval` to fetch or generate team catalogs.
- Normality test functions (`shapiro_wilk`, `kolmogorov_smirnov`, `agostino_pearson`) require catalogs or posteriors extracted using `GBEval`.
- Visualization functions (`plot_posteriors`, `params_trace`) combine data from `GBEval` with results from statistical tests.

Logical Flow
------------
The logical workflow begins with loading data through `GBEval`. This data is processed using methods in `NormalTestProcessor` for statistical testing and visualization. Results are then saved for further analysis or presentation.
      
