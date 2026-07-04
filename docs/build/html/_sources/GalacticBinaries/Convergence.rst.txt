==============================
Convergence Analysis Documentation
==============================


Introduction
++++++++++++

This document provides an in-depth guide to the `Convergence.py` module and its corresponding usage in `main_convergence.py`. These scripts are part of a broader framework for analyzing gravitational wave data, detecting changepoints, and managing data visualizations.

Convergence.py
++++++++++++++
This module contains the main logic for data analysis, including:
- Detection of changepoints in data sequences.
- Calculation of statistical metrics such as moving averages, variances, and covariances.
- Handling data from multiple teams and comparing their results.

Key Components
~~~~~~~~~~~~~~
 **Classes**:
-  **ConvergenceAnalysis**:
    Provides the core functionality for analyzing data, detecting issues, and processing team submissions.

 **Functions**:
- `moving_average`: Computes the moving average over a sliding window.
- `moving_variance`: Calculates the moving variance of a sequence.
- `detect_changepoints_with_threshold`: Identifies abrupt changepoints in data.
- `process_team_data`: Processes and evaluates data for specific teams.

 **Example Usage**:
The following block demonstrates how to use the key components of `ConvergenceAnalysis`:

.. code-block:: python

    from Convergence import ConvergenceAnalysis
    workdir = "/path/to/workdir"
    analysis = ConvergenceAnalysis(workdir, Nb_std=5, Npart=5, window_size=30)
    trace = [random.gauss(0, 1) for _ in range(1000)]
    changepoints = analysis.detect_changepoints_with_threshold(trace)

main_convergence.py
+++++++++++++++++++
This script serves as a practical demonstration of how to use the `ConvergenceAnalysis` class.

 **Workflow**:

1. Initializes the `ConvergenceAnalysis` object with specific parameters.
2. Processes team data using the `process_team_data` and `process_aei_data` methods.
3. Detects changepoints and calculates statistical metrics.
4. Generates visualizations for the results.

 **Example Execution**:
The following demonstrates a typical run of `main_convergence.py`:

 .. code-block:: python

    python main_convergence.py

Structure
+++++++++
The files are organized as follows:

- `Convergence.py`: Contains the logic for analyzing and processing data.
- `main_convergence.py`: Demonstrates usage of the `ConvergenceAnalysis` class and its methods.

ConvergenceAnalysis Class
+++++++++++++++++++++++++

The `ConvergenceAnalysis` class is the primary class for analyzing gravitational wave data. It includes methods for processing team data, detecting changepoints, and calculating statistical metrics.

Attributes
~~~~~~~~~~
- `workdir`:
    Path to the working directory where data and results are stored.
- `Nb_std`:
    Standard deviation threshold used for detecting changepoints.
- `Npart`:
    Number of partitions for data analysis.
- `window_size`:
    Size of the sliding window used in calculations.

Methods
~~~~~~~
- **`__init__`**:
    Initializes the `ConvergenceAnalysis` object with default configurations.

    Parameters:
        - `workdir` (str): Working directory path.
        - `Nb_std` (int): Standard deviation threshold.
        - `Npart` (int): Number of data partitions.
        - `window_size` (int): Size of the moving window.

- **`load_team_data`**:
    Loads data for a specific team.

    Parameters:
        - `team_name` (str): Name of the team.
        - `file_name` (str): CSV file containing team data.

    Example:
    .. code-block:: python

        dfAPC = analysis.load_team_data("apc-l2it", "APC_full.csv")

- **`process_team_data`**:
    Processes and evaluates data for specific teams.

    Parameters:
        - `team_name` (str): Name of the team.
        - `df_team` (pd.DataFrame): Team's DataFrame.
        - `gb_instance` (GBEval): GBEval object for the team.
        - `save_path` (str): Path for saving processed results.

- **`detect_changepoints_with_threshold`**:
    Detects abrupt changepoints in a data sequence based on a given threshold.

    Parameters:
        - `trace` (list or np.ndarray): Data sequence.
        - `window_size` (int): Size of the moving window.
        - `N_std` (float): Threshold for detecting changepoints.

    Returns:
        - List of detected changepoints.

 **Examples**:
Here is a sample workflow using the `ConvergenceAnalysis` class:

 .. code-block:: python

    from Convergence import ConvergenceAnalysis

    workdir = "/path/to/workdir"
    analysis = ConvergenceAnalysis(workdir, Nb_std=3, Npart=10, window_size=50)
    trace = [random.gauss(0, 1) for _ in range(1000)]
    changepoints = analysis.detect_changepoints_with_threshold(trace)

    print("Detected changepoints:", changepoints)

main_convergence.py Workflow
++++++++++++++++++++++++++++
The `main_convergence.py` script showcases the application of the `ConvergenceAnalysis` class for real-world data analysis.  

 **Steps in the script**:
- **Setup**: Initializes the `ConvergenceAnalysis` object.
- **Data Loading**: Loads team data using `load_team_data`.
- **Analysis**: Detects changepoints and evaluates statistical metrics.
- **Visualization**: Generates plots of the analysis results.

 **Execution Example**:
Run the script using:

 .. code-block:: bash

    python main_convergence.py

 **File Outputs**:
- Figures are saved in the specified `save_path`.
- Processed data results are saved as `.txt` files for each team.

Detailed Descriptions of the Methods
------------------------------------
Below is an in-depth explanation of the remaining key methods from `ConvergenceAnalysis`.

process_aei_data
~~~~~~~~~~~~~~~~
This method handles data specific to the AEI team, leveraging additional handling for submission files.

Parameters:
    - `df_team` (pd.DataFrame): DataFrame containing AEI's data.
    - `gb_instance` (GBEval): Instance of the GBEval class for AEI.
    - `save_path` (str): Path for saving processed results.

Returns:
    - `np.ndarray`: Stacked histogram of mismatches.

Example:
    .. code-block:: python

        Tab_AEI = analysis.process_aei_data(dfAEI, gb_aei, save_path)

detect_changepoints_with_threshold
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Detects abrupt changes in a sequence based on a statistical threshold.

Parameters:
    - `trace` (list or np.ndarray): Input sequence of data.
    - `window_size` (int): Size of the moving window.
    - `N_std` (float): Threshold for changepoint detection.

Returns:
    - `tuple`: Detected changepoints and the moving average.

Example:
    .. code-block:: python

        changepoints, moving_avg = analysis.detect_changepoints_with_threshold(trace)

check_consecutive_group
~~~~~~~~~~~~~~~~~~~~~~~
Checks for consecutive groupings in a list of integers, marking any sequences of three or more consecutive values.

Parameters:
    - `integer_list` (list of int): Input list of integers.

Returns:
    - `list of str`: A list indicating "black" for consecutive groups and "grey" for non-consecutive entries.

Example:
    .. code-block:: python

        result = analysis.check_consecutive_group([1, 2, 3, 5, 7, 8])
        print(result)  # ['black', 'black', 'black', 'grey', 'grey', 'grey']

Visualization Methods
---------------------
The following methods generate visualizations based on processed data.

plot_with_threshold
~~~~~~~~~~~~~~~~~~~
Plots the input data sequence along with detected changepoints and thresholds.

Parameters:
    - `trace` (list or np.ndarray): Input data sequence.
    - `Name` (str): Team name.
    - `i_sub` (int): Index of the submission.
    - `IndexName` (int): Parameter index.
    - `save_path` (str): Directory to save the plot.

Example:
    .. code-block:: python

        analysis.plot_with_threshold(trace, Name='APC', save_path=save_path)

plot_issues
~~~~~~~~~~~
Generates bar plots summarizing issues across multiple submissions.

Parameters:
    - `data_dict` (dict): Dictionary with team names as keys and issue data as values.
    - `save_path` (str): Directory to save the plots.
    - `log_scale` (bool): If True, applies a logarithmic scale to the y-axis.

Example:
    .. code-block:: python

        analysis.plot_issues(data_dict, save_path, log_scale=True)

plot_issues_rate
~~~~~~~~~~~~~~~~
Creates bar plots showing issue rates normalized by the number of submissions.

Parameters:
    - `data_dict` (dict): Dictionary with team names as keys and issue data as values.
    - `submission_instances` (dict): Mapping of team names to GBEval instances.
    - `save_path` (str): Directory to save the plots.
    - `log_scale` (bool): If True, applies a logarithmic scale to the y-axis.

Example:
    .. code-block:: python

        analysis.plot_issues_rate(data_dict, submission_instances, save_path)

File Outputs
~~~~~~~~~~~~
- `Issue.png`: Summary of issues for all teams.
- `Issue_log.png`: Log-scaled summary of issues.
- `IssueRate.png`: Normalized issue rates.
- `IssueRate_log.png`: Log-scaled normalized issue rates.

Additional Notes
~~~~~~~~~~~~
- Ensure the working directory (`workdir`) is correctly set to avoid file path issues.
- The processed results and plots will be automatically saved in the specified `save_path`.

Function Documentation
----------------------

load_team_data
~~~~~~~~~~~~~~
Loads and processes data for a specific team.

 **Detailed Description**
This function retrieves a team's data from a specified CSV file and processes it. It initializes an instance of `GBEval` to handle the team's data and optionally applies noise corrections if `submitted_noise` is set to True.

 **Parameters**
- `team_name` : str  
    Name of the team (e.g., `"apc-l2it"`).
- `file_name` : str  
    Name of the CSV file containing the team's data.
- `submitted_noise` : bool  
    Specifies whether to use submitted noise data.

 **Returns**:
- `pd.DataFrame`  
    The loaded DataFrame containing the team's data.

 **Example**:
 .. code-block:: python

    dfAPC = analysis.load_team_data("apc-l2it", "APC_full.csv")
    print(dfAPC.head())
    
process_team_data
~~~~~~~~~~~~~~~~~
Processes and analyzes data for a specific team, saving results to a file.

 **Detailed Description**:
This method evaluates a team's submission data against expected values. It identifies mismatches between the posterior distributions and the submission values and stores these mismatches in a file for later analysis.

 **Parameters**:
- `team_name` : str  
    Name of the team (e.g., `"APC"`).
- `df_team` : pd.DataFrame  
    DataFrame containing the team's results and associated errors.
- `gb_instance` : GBEval  
    Instance of `GBEval` representing the team.
- `save_path` : str  
    Path to save the results.

 **Returns**:
- `np.ndarray`  
    A stacked histogram representing the mismatches.

 **Example**

 .. code-block:: python

    Tab_APC = analysis.process_team_data("APC", dfAPC, gb_apc, save_path)
    print(Tab_APC)


process_aei_data
~~~~~~~~~~~~~~~~~
Processes data specific to AEI, including submission file handling.

Detailed Description
--------------------
This function handles the unique structure of AEI's data. It processes data from an HDF5 submission file, extracts relevant features, and compares them against the expected values. Results are saved for further analysis.

Parameters
----------
- `df_team` : pd.DataFrame  
    DataFrame containing AEI's data.
- `gb_instance` : GBEval  
    Instance of `GBEval` specific to AEI.
- `save_path` : str  
    Path to save the results.

Returns
-------
- `np.ndarray`  
    Stacked histogram representing mismatches.

Example
-------
 .. code-block:: python

    Tab_AEI = analysis.process_aei_data(dfAEI, gb_aei, save_path)
    print(Tab_AEI)    
    

detect_changepoints_with_threshold
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Detects changepoints in a sequence based on a statistical threshold.

Detailed Description
--------------------
This function identifies points in a time series where a significant change occurs. It uses a moving window to compute the mean and standard deviation and flags points that deviate beyond a specified threshold.

Parameters
----------
- `trace` : list or np.ndarray  
    The input time series data.
- `window_size` : int  
    The size of the moving window for calculating statistics.
- `N_std` : float  
    The threshold in terms of standard deviations for detecting changepoints.

Returns
-------
- `tuple`  
    A tuple containing the list of changepoint indices and the moving average.

Example
-------
 .. code-block:: python

    changepoints, moving_avg = analysis.detect_changepoints_with_threshold(trace, window_size=30, N_std=3)
    print("Changepoints:", changepoints)



check_consecutive_group
~~~~~~~~~~~~~~~~~~~~~~~
Identifies consecutive groups in a list of integers and labels them appropriately.

Detailed Description
--------------------
This function examines a list of integers to detect consecutive sequences. A sequence is considered "consecutive" if three or more numbers follow one another without interruption. Such groups are labeled as `'black'`. Isolated numbers or pairs that do not belong to any sequence are labeled as `'grey'`.

Parameters
----------
- `integer_list` : list
    A list of integers to analyze.

Returns
-------
- list
    A list of strings where each element corresponds to a label (`'black'` or `'grey'`) for the respective group in the input list.

Example
-------
 .. code-block:: python

    integer_list = [1, 2, 3, 5, 6, 7, 9]
    result = analysis.check_consecutive_group(integer_list)
    print(result)  # Output: ['black', 'black', 'black', 'grey', 'black', 'black', 'grey']

Notes
-----
- Groups of length less than 3 are automatically labeled as `'grey'`.
- Ensure the input list is sorted for meaningful results.


nametogb
~~~~~~~~
Retrieves the GBEval instance associated with a given team name.

Detailed Description
--------------------
This function maps a team name (e.g., `'APC'`, `'USA'`) to its corresponding `GBEval` instance. It ensures that data for the specified team can be accessed efficiently.

Parameters
----------
- `name` : str
    The team name (e.g., `'APC'`, `'USA'`).

Returns
-------
- GBEval
    The corresponding `GBEval` instance for the specified team.

Example
-------
 .. code-block:: python

    gb_instance = analysis.nametogb("APC")
    print(gb_instance.team_name)  # Output: 'apc-l2it'
    
nametoTeamname
~~~~~~~~~~~~~~
Retrieves the full team name associated with a given shorthand.

Detailed Description
--------------------
This function provides the full team name (as stored in the GBEval instance) for a given shorthand, ensuring consistency across analyses.

Parameters
----------
- `name` : str
    The shorthand for the team name (e.g., `'APC'`, `'USA'`).

Returns
-------
- str
    The full team name.

Example
-------
 .. code-block:: python

    full_team_name = analysis.nametoTeamname("APC")
    print(full_team_name)  # Output: 'apc-l2it'
    
nametocat
~~~~~~~~~~
Retrieves the catalog DataFrame associated with a given team name.

Detailed Description
--------------------
This function maps a team name (e.g., `'APC'`, `'USA'`) to its corresponding catalog DataFrame, enabling quick access to team-specific data.

Parameters
----------
- `name` : str
    The team name (e.g., `'APC'`, `'USA'`).

Returns
-------
- pd.DataFrame
    The catalog DataFrame for the specified team.

Example
-------
 .. code-block:: python

    df_catalog = analysis.nametocat("APC")
    print(df_catalog.head())    

stack_hist
~~~~~~~~~~
Calculates a stacked histogram from categorized data.

Detailed Description
--------------------
This function processes categorized data to generate a histogram that represents the distribution of data points across different categories. Each row in the input array corresponds to a category, and the function stacks the data vertically.

Parameters
----------
- `data` : np.ndarray  
    A 2D array where rows represent categories and columns represent data points.

Returns
-------
- `np.ndarray`  
    The stacked histogram as a 2D array.

Example
-------
 .. code-block:: python

    categorized_data = np.random.randint(0, 3, (8, 100))
    stacked_histogram = analysis.stack_hist(categorized_data)
    print("Stacked Histogram:", stacked_histogram)

interpol
~~~~~~~~
Interpolates data points using cubic splines.

Detailed Description
--------------------
This function uses cubic spline interpolation to estimate values for a new set of x-coordinates based on the provided x and y data points. It ensures smooth transitions between data points, making it useful for resampling or refining data.

Parameters
----------
- `x` : np.ndarray  
    Original x-coordinates.
- `new_x` : np.ndarray  
    New x-coordinates for which the y-values will be interpolated.
- `Y` : np.ndarray  
    Original y-coordinates corresponding to `x`.

Returns
-------
- `np.ndarray`  
    The interpolated y-coordinates corresponding to `new_x`.

Example
-------
 .. code-block:: python

    x = np.linspace(0, 10, 10)
    Y = np.sin(x)
    new_x = np.linspace(0, 10, 50)
    interpolated_values = analysis.interpol(x, new_x, Y)
    print("Interpolated values:", interpolated_values)interpol
~~~~~~~~
Interpolates data points using cubic splines.

Detailed Description
--------------------
This function uses cubic spline interpolation to estimate values for a new set of x-coordinates based on the provided x and y data points. It ensures smooth transitions between data points, making it useful for resampling or refining data.

Parameters
----------
- `x` : np.ndarray  
    Original x-coordinates.
- `new_x` : np.ndarray  
    New x-coordinates for which the y-values will be interpolated.
- `Y` : np.ndarray  
    Original y-coordinates corresponding to `x`.

Returns
-------
- `np.ndarray`  
    The interpolated y-coordinates corresponding to `new_x`.

Example
-------
 .. code-block:: python

    x = np.linspace(0, 10, 10)
    Y = np.sin(x)
    new_x = np.linspace(0, 10, 50)
    interpolated_values = analysis.interpol(x, new_x, Y)
    print("Interpolated values:", interpolated_values)


check_overlap
~~~~~~~~~~~~~
Checks if two intervals overlap.

Detailed Description
--------------------
This function determines whether two numerical intervals overlap. It takes the center and error of each interval and calculates whether the intervals intersect.

Parameters
----------
- `interval1` : tuple  
    First interval specified as (center, error).
- `interval2` : tuple  
    Second interval specified as (center, error).

Returns
-------
- `bool`  
    True if the intervals overlap, otherwise False.

Example
-------
 .. code-block:: python

    is_overlapping = OverlapEvaluator.check_overlap((5.0, 0.5), (4.8, 0.3))
    print("Intervals overlap:", is_overlapping)

rescaleX
~~~~~~~~
Rescales x-coordinates to match a new range.

Detailed Description
--------------------
This function adjusts the x-coordinates of a dataset to fit within a new range, preserving the relative spacing of the original coordinates.

Parameters
----------
- `Y_old` : np.ndarray  
    Original y-values corresponding to the x-coordinates.
- `N` : int  
    The new range to which the x-coordinates should be rescaled.

Returns
-------
- `np.ndarray`  
    Rescaled x-coordinates.

Example
-------
 .. code-block:: python

    Y_old = np.linspace(0, 10, 50)
    rescaled_X = analysis.rescaleX(Y_old, 100)
    print("Rescaled X:", rescaled_X)


split_list
~~~~~~~~~~
Splits a list into approximately equal parts.

Detailed Description
--------------------
This function divides a list into a specified number of parts, ensuring that each part contains roughly the same number of elements. Any remainder is distributed evenly among the parts.

Parameters
----------
- `lst` : list  
    The list to be split.
- `Npart` : int  
    The number of parts to divide the list into.

Returns
-------
- `list`  
    A list of sublists, each containing a segment of the original list.

Example
-------
 .. code-block:: python

    lst = list(range(100))
    split_parts = analysis.split_list(lst, 5)
    print("Split List:", split_parts)

calculate_team_issues
~~~~~~~~~~~~~~~~~~~~~
Analyzes and summarizes the issues for a specific team.

Detailed Description
--------------------
This function evaluates the submission data for a given team and identifies the number of submissions that meet specific criteria. It calculates:
- `N_Good_channel`: The count of submissions that have no detected issues for key parameters.
- `Pb_Conv`: Indices of submissions with convergence issues.
- `Where`: A list of indices where specific parameters exhibit issues.

Parameters
----------
- `L_team` : np.ndarray  
    An array containing mismatch data for the team. Each row corresponds to a submission, and columns represent parameters.

Returns
-------
- `tuple`  
    A tuple containing:
    - `int`: Number of good channels (`N_Good_channel`).
    - `list`: Indices of problematic submissions (`Pb_Conv`).
    - `list`: Indices of parameters with issues for each submission (`Where`).

Example
-------
 .. code-block:: python

    N_Good_channel, Pb_Conv, Where = analysis.calculate_team_issues(L_APC)
    print("Good Channels:", N_Good_channel)
    print("Problematic Convergence Indices:", Pb_Conv)
    print("Parameter Issues Indices:", Where)

detect_changepoints_with_adaptive_threshold
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Identifies changepoints in a trace using an adaptive threshold.

Detailed Description
--------------------
This function analyzes a trace of data to detect significant changes by adapting the threshold based on the trace's moving average and standard deviation.

Parameters
----------
- `trace` : list or np.ndarray  
    Input sequence of data.
- `window_size` : int  
    Size of the moving window used to compute statistics.
- `threshold_factor` : float  
    Multiplicative factor for determining the threshold.

Returns
-------
- `tuple`  
    A tuple containing:
    - `list`: Indices of detected changepoints.
    - `list`: Differences in means at the detected changepoints.

Example
-------
 .. code-block:: python

    trace = np.random.normal(0, 1, 1000)
    changepoints, mean_diff = analysis.detect_changepoints_with_adaptive_threshold(trace, window_size=30, threshold_factor=3)
    print("Changepoints:", changepoints)
    print("Mean Differences:", mean_diff)

plot_with_threshold
~~~~~~~~~~~~~~~~~~~
Plots a trace with detected changepoints and statistical thresholds.

Detailed Description
--------------------
This function visualizes a trace of data, overlaying the detected changepoints and calculated thresholds for a selected parameter.

Parameters
----------
- `trace` : list or np.ndarray  
    Input trace of data.
- `Name` : str  
    Name of the team (e.g., "APC").
- `i_sub` : int  
    Index of the submission being analyzed.
- `IndexName` : int  
    Index of the parameter in the trace.
- `save_path` : str, optional  
    Path where the plot will be saved. If not specified, the plot will only be displayed.

Returns
-------
- None  

Example
-------
 .. code-block:: python

    trace = np.random.normal(0, 1, 1000)
    analysis.plot_with_threshold(trace=trace, Name='APC', i_sub=0, IndexName=0, save_path="/path/to/save/plot.png")

plot_issues
~~~~~~~~~~~
Generates bar plots for issues with posteriors across multiple submissions.

Detailed Description
--------------------
This function creates bar plots showing the number of issues detected for different parameters across various teams. It uses the team mapping and color schemes to ensure clarity and uniformity.

Parameters
----------
- `data_dict` : dict  
    Dictionary where keys are team names (e.g., "APC", "USA") and values are data arrays (e.g., Tab_APC, Tab_USA, ...).
- `save_path` : str  
    Path to save the generated plots.
- `log_scale` : bool  
    If True, apply logarithmic scale to the y-axis.

Returns
-------
- None  

Example
-------
 .. code-block:: python

    data_dict = {'APC': Tab_APC, 'USA': Tab_USA, 'ETH': Tab_ETH}
    analysis.plot_issues(data_dict, save_path="/path/to/save/plots", log_scale=False)


plot_issues_rate
~~~~~~~~~~~~~~~~~
Generates normalized bar plots for issues with posteriors across multiple submissions.

Detailed Description
--------------------
This function creates bar plots showing the normalized number of issues for different parameters across various teams. It accounts for submission sizes to provide a fair comparison.

Parameters
----------
- `data_dict` : dict  
    Dictionary where keys are team names (e.g., "APC", "USA") and values are data arrays (e.g., Tab_APC, Tab_USA, ...).
- `submission_instances` : dict  
    Dictionary where keys are team names (e.g., "APC", "USA") and values are `GBEval` instances for the respective teams.
- `save_path` : str  
    Path to save the generated plots.
- `log_scale` : bool  
    If True, apply logarithmic scale to the y-axis.

Returns
-------
- None  

Example
-------
 .. code-block:: python

    data_dict = {'APC': Tab_APC, 'USA': Tab_USA, 'ETH': Tab_ETH}
    submission_instances = {'apc-l2it': gb_apc, 'msfc-montana': gb_usa, 'eth': gb_eth}
    analysis.plot_issues_rate(data_dict, submission_instances, save_path="/path/to/save/plots", log_scale=True)


moving_average
~~~~~~~~~~~~~~
Calculates the moving average over a specified window.

Detailed Description
--------------------
This function computes the moving average of a sequence of data over a defined window size.

Parameters
----------
- `data` : list or np.ndarray  
    Input sequence of data.
- `window_size` : int  
    Size of the moving window.

Returns
-------
- `np.ndarray`  
    Array containing the moving averages.

Example
-------
 .. code-block:: python

    data = np.random.normal(0, 1, 1000)
    moving_avg = analysis.moving_average(data, window_size=10)
    print("Moving Average:", moving_avg)

moving_variance
~~~~~~~~~~~~~~~
Calculates the moving variance over a specified window.

Detailed Description
--------------------
This function computes the moving variance of a sequence of data over a defined window size.

Parameters
----------
- `data` : list or np.ndarray  
    Input sequence of data.
- `window_size` : int  
    Size of the moving window.

Returns
-------
- `np.ndarray`  
    Array containing the moving variances.

Example
-------
 .. code-block:: python

    data = np.random.normal(0, 1, 1000)
    moving_var = analysis.moving_variance(data, window_size=10)
    print("Moving Variance:", moving_var)

detect_changepoints_with_adaptive_threshold
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Detects changepoints in a sequence using an adaptive threshold.

Detailed Description
--------------------
This function identifies changepoints in a sequence by computing an adaptive threshold based on the moving standard deviation.

Parameters
----------
- `trace` : list or np.ndarray  
    Input sequence of data.
- `window_size` : int  
    Size of the moving window.
- `N_std` : float  
    Threshold multiplier for standard deviation.

Returns
-------
- `tuple`  
    A tuple containing:
    - A list of changepoint indices.
    - A list of mean differences between adjacent windows.

Example
-------
 .. code-block:: python

    trace = np.random.normal(0, 1, 1000)
    changepoints, mean_diff = analysis.detect_changepoints_with_adaptive_threshold(trace, window_size=30, N_std=2)
    print("Changepoints:", changepoints)
    print("Mean differences:", mean_diff)

calculate_team_issues
~~~~~~~~~~~~~~~~~~~~~
Calculates team-specific issues based on the results from `process_team_data` or `process_aei_data`.

Detailed Description
--------------------
This function analyzes the processed data to determine the number of "good channels," problematic submissions, and specific parameter issues.

Parameters
----------
- `L_team` : np.ndarray  
    Array of results for the team, typically loaded from saved mismatch data.

Returns
-------
- `tuple`  
    A tuple containing:
    - `int`: Number of good channels.
    - `list`: Indices of problematic submissions.
    - `list`: Lists of parameter indices for each issue.

Example
-------
 .. code-block:: python

    N_good, Pb_conv, Where = analysis.calculate_team_issues(L_APC)
    print("Good channels:", N_good)
    print("Problematic submissions:", Pb_conv)
    print("Parameter issues:", Where)

plot_distribution_issues
~~~~~~~~~~~~~~~~~~~~~~~~~
Plots the distribution of issues for a specific team.

Detailed Description
--------------------
This function generates histograms for each parameter to visualize the distribution of submission mismatches.

Parameters
----------
- `team_name` : str  
    Name of the team (e.g., "APC").
- `L_team` : np.ndarray  
    Results array for the team.
- `gb_instance` : GBEval  
    Instance of GBEval for the team.
- `save_path` : str  
    Directory path where the plot will be saved.
- `log_scale` : bool  
    If True, apply logarithmic scale to the y-axis.

Returns
-------
- None  

Example
-------
 .. code-block:: python

    analysis.plot_distribution_issues('APC', L_APC, gb_apc, save_path='/path/to/save', log_scale=False)

set_window_size
~~~~~~~~~~~~~~~
Sets the window size for moving statistics.

Detailed Description
--------------------
This function updates the window size for calculations involving moving averages and moving variances.

Parameters
----------
- `window_size` : int  
    The new window size.

Returns
-------
- None  

Example
-------
 .. code-block:: python

    analysis.set_window_size(50)

set_Nb_std
~~~~~~~~~~
Sets the standard deviation threshold multiplier.

Detailed Description
--------------------
This function updates the standard deviation multiplier used in changepoint detection.

Parameters
----------
- `N_std` : float  
    The new standard deviation multiplier.

Returns
-------
- None  

Example
-------
 .. code-block:: python

    analysis.set_Nb_std(3)


process_jumps
~~~~~~~~~~~~~
Processes and analyzes jumps for a specific team and saves the results.

 **Parameters**:
    - `team_name` (str): Name of the team (e.g., 'APC').
    - `gb_instance` (GBEval): Instance of GBEval for the team.
    - `save_path` (str): Path where the results will be saved.
    - `window_size` (int): Size of the moving window for changepoint detection.
    - `N_std` (float): Threshold for detecting changepoints in terms of standard deviation.
    - `N_part` (int): Number of parts for splitting the data.

 **Returns**:
    - `np.ndarray`: Stacked histogram of detected jumps.

 **Example**:
    .. code-block:: python

        Tab_APC_Jumps = analysis.process_jumps("APC", gb_apc, save_path, window_size=30, N_std=3, N_part=5)


calculate_jumps_issues
~~~~~~~~~~~~~~~~~~~~~~
Calculates jump-related metrics for a team, including the number of good channels, problematic submissions, and jump locations.

 **Parameters**:
    - `L_team` (np.ndarray): Matrix indicating jumps for each parameter and submission.

 **Returns**:
    - `tuple`: A tuple containing:
        - `N_Good_channel` (int): Number of submissions with no jumps.
        - `Pb_Jumps` (list): List of indices with problematic jumps.
        - `Where` (list): Indices of jumps for each parameter.

 **Example**:
    .. code-block:: python

        N_Good_channel_APC, Pb_Jumps_APC, Where_APC = analysis.calculate_jumps_issues(L_APC)


process_aei_jumps
~~~~~~~~~~~~~~~~~~~~~~
Processes jump data specifically for AEI, handling its unique submission format.

 **Parameters**:
    - `gb_instance` (GBEval): Instance of GBEval for AEI.
    - `save_path` (str): Path where the jump results will be saved.
    - `window_size` (int): Size of the moving window for changepoint detection.
    - `N_std` (float): Threshold in terms of standard deviation.
    - `N_part` (int): Number of parts for split analysis.

 **Returns**:
    - `np.ndarray`: Processed jump data for AEI.

 **Details**:
This function extracts posterior samples from the AEI-specific submission format, detects changepoints in each parameter, and determines if consecutive jumps exist. The results are saved for further analysis.

 **Example**:
    .. code-block:: python

        L_AEI = analysis.process_aei_jumps(gb_aei, save_path, window_size=30, N_std=3, N_part=5)


plot_jumps
~~~~~~~~~~

Generates bar plots illustrating jumps or discontinuities in posteriors for multiple submissions.

 **Parameters**:
    - `data_dict` (dict): Dictionary where keys are team names and values are data arrays (e.g., Tab_APC, Tab_USA).
    - `save_path` (str): Path to save the generated plots.
    - `log_scale` (bool): If True, apply logarithmic scale to the y-axis.

 **Example**:
    .. code-block:: python

        analysis.plot_jumps(data_dict, save_path, log_scale=False)
        analysis.plot_jumps(data_dict, save_path, log_scale=True)

plot_jumps_rate
~~~~~~~~~~~~~~~
Generates normalized bar plots for the analysis of jumps per category in posteriors.

 **Parameters**:
    - `data_dict` (dict): Dictionary where keys are team names and values are data arrays.
    - `submission_instances` (dict): Dictionary mapping team names to their corresponding GBEval instances.
    - `save_path` (str): Path to save the generated plots.
    - `log_scale` (bool): If True, applies logarithmic scale to the y-axis.

 **Example**:
    .. code-block:: python

        analysis.plot_jumps_rate(data_dict, submission_instances, save_path, log_scale=False)
        analysis.plot_jumps_rate(data_dict, submission_instances, save_path, log_scale=True)


process_team_jumps
~~~~~~~~~~~~~~~~~~
Processes jumps or discontinuities for a specific team, returning the number of good channels, problematic jumps, and their locations.

 **Parameters**:
    - `L_team` (np.ndarray): Array containing jump data for the team.
    - `team_name` (str): Name of the team (e.g., 'APC', 'USA').
    - `Name_keys` (list): List of parameter names.

 **Returns**:
    - `tuple`: Contains the following:
        - `N_Good_channel` (int): Number of good channels.
        - `Pb_Jumps` (list): Indices of problematic jumps.
        - `Where` (list): Indices where jumps occur for each parameter.

 **Example**:
    .. code-block:: python

        N_Good_channel_APC, Pb_Jumps_APC, Where_APC = analysis.process_team_jumps(L_APC, "APC", Name_keys)

Testing with multiple N_std values
----------------------------------

To explore the impact of different thresholds, you can iterate over multiple values of `N_std`. 
This allows you to evaluate how sensitive the changepoint detection is to varying thresholds.

Example code for testing multiple N_std values:

.. code-block:: python

    N_stds = [5, 3, 2, 1]
    for N_std in N_stds:
        analysis = ConvergenceAnalysis(workdir, Nb_std=N_std, Npart=5, window_size=30)
        changepoints, moving_avg = analysis.detect_changepoints_with_threshold(trace)
        print(f"Changepoints for N_std={N_std}:", changepoints)

This approach is particularly useful when fine-tuning the detection process for different datasets or experimental conditions.    
