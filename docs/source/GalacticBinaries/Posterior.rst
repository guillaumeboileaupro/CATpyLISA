=========================================
Posterior Analysis Documentation
=========================================

Introduction
++++++++++++
This document provides a detailed guide to the `Posterior.py` module and its corresponding usage in `main_posterior.py`. These scripts are part of a broader framework for analyzing gravitational wave posterior distributions and generating comparative visualizations.

Posterior.py
++++++++++++
This module contains the main logic for posterior analysis, including:
- Conversion of input data into structured formats.
- Application of frequency-based filters.
- Generation of visualizations for comparing posterior distributions across datasets.

Key Components
~~~~~~~~~~~~~~
 **Classes**:
- **PosteriorAnalyzer**:
    Provides the core functionality for preparing data, applying filters, and visualizing posterior distributions.

 **Functions**:
- `convert_to_array`: Converts input data to a NumPy array.
- `build_dataset`: Constructs datasets by extracting specified keys and applying optional filters.
- `apply_mask_after_removal`: Applies masks to data arrays after removing specific elements.
- `frequency_near`: Identifies frequencies near a given target.
- `observe_true`: Evaluates observability of frequencies based on criteria like SNR and amplitude.
- `plot_corner_combine`: Generates corner plots for visualizing multiple datasets.
- `plot_with_variations`: Handles datasets with varying configurations for comparative analysis.

 **Example Usage**:
The following block demonstrates how to use the key components of `PosteriorAnalyzer`:

.. code-block:: python

    from Posterior import PosteriorAnalyzer
    workdir = "/path/to/workdir"
    src_folder = "/path/to/output"
    analyzer = PosteriorAnalyzer(workdir, src_folder, close=True)
    data = analyzer.build_dataset(my_data, keys=['key1', 'key2'])

main_posterior.py
-----------------
This script serves as a practical demonstration of how to use the `PosteriorAnalyzer` class.

 **Workflow**:
- Initializes the `PosteriorAnalyzer` object with specific configurations.
- Loads team datasets from `ETH`, `APC`, `USA`, `AEI`, and `GEE`.
- Defines parameter labels for analysis.
- Uses `plot_corner_combine` for generating comparative visualizations of posterior distributions.
- Evaluates observability criteria and refines results with additional visualizations.

 **Example Execution**:
The following demonstrates a typical run of `main_posterior.py`:

.. code-block:: python

    python main_posterior.py

Structure
+++++++++
The files are organized as follows:

- `Posterior.py`: Contains the main logic for posterior analysis.
- `main_posterior.py`: Demonstrates usage of the `PosteriorAnalyzer` class and its methods.

PosteriorAnalyzer Class
-----------------------
The `PosteriorAnalyzer` class is the primary class for analyzing posterior distributions. It includes methods for data preparation, applying filters, and generating comparative visualizations.

Attributes
~~~~~~~~~~
- `workdir`:
    Path to the working directory for data and results.
- `src_folder`:
    Directory for saving output plots.
- `close`:
    Whether to automatically close plots after saving.
- `f_bin_1year`:
    Frequency bin corresponding to a one-year period.

Key Components
~~~~~~~~~~~~~~
 **Classes**:
- **PosteriorAnalyzer**:
    Provides methods for constructing datasets, applying filters, and generating visualizations.

 **Functions**:
- `convert_to_array`: Converts input data to a NumPy array.
- `build_dataset`: Constructs datasets by extracting specified keys and applying optional filters.
- `apply_mask_after_removal`: Applies masks after removing specific elements from arrays.
- `frequency_near`: Identifies frequencies near a target value.
- `observe_true`: Evaluates observability based on criteria like SNR and amplitude.
- `plot_corner_combine`: Generates corner plots for comparative analysis.
- `plot_with_variations`: Handles datasets with varying configurations.


 **Example Usage**:
The following demonstrates how to use `PosteriorAnalyzer`:

.. code-block:: python

    from Posterior import PosteriorAnalyzer
    workdir = "/path/to/workdir"
    src_folder = "/path/to/output"
    analyzer = PosteriorAnalyzer(workdir, src_folder, close=True)
    datasets = analyzer.build_dataset(data, keys=['key1', 'key2'])

Function Documentation
----------------------

convert_to_array
~~~~~~~~~~~~~~~~
Converts input data into a NumPy array format.

 ** Detailed Description:
This function ensures that the input is in a compatible format for further numerical operations. It can handle both lists and existing NumPy arrays, returning a standardized format for consistency.

 ** Parameters:
 - `quantity` : list or np.ndarray  
    Input data to be converted.

** Returns:
- `ndarray`  
    A NumPy array containing the same data as the input.

Example
-------
.. code-block:: python

    array = analyzer.convert_to_array([1, 2, 3])
    print(array)  # Output: array([1, 2, 3])

build_dataset
~~~~~~~~~~~~~
Constructs a dataset by extracting specified keys and applying optional filters.

**Detailed Description

This function extracts data corresponding to specific keys from a dictionary or DataFrame. Optionally, a filter can be applied to include only rows that satisfy certain conditions.

 ** Parameters

 - `data` : dict or pd.DataFrame  
    Source data from which to extract subsets.
 - `keys` : list of str  
    List of keys or column names to extract.
 - `conditions` : array-like, optional  
    Boolean mask to filter the data.

 ** Returns
- `ndarray`  
    A NumPy array containing the filtered data for the specified keys.

** Example

 .. code-block:: python

    dataset = analyzer.build_dataset(data=my_data, keys=['key1', 'key2'], conditions=my_conditions)
    print(dataset.shape)  # Output: (N, len(keys))

apply_mask_after_removal
~~~~~~~~~~~~~~~~~~~~~~~~
Applies a mask after removing specific indices from data arrays.

Detailed Description
--------------------
This function removes an element at a given index from two arrays and then applies a boolean mask to filter the remaining elements.

Parameters
----------
- `input_array1` : np.ndarray  
    First input array.
- `input_array2` : np.ndarray  
    Second input array.
- `i` : int  
    Index to remove from both arrays.
- `mask` : array-like  
    Boolean mask to apply after removal.

Returns
-------
- `tuple`  
    Filtered arrays, each reduced to the elements satisfying the mask.
Example
-------
 .. code-block:: python

    analyzer.plot_corner_combine([data1, data2], ['Dataset 1', 'Dataset 2'], ['red', 'blue'], 'Parameter', ['Label 1', 'Label 2'])

plot_with_variations
~~~~~~~~~~~~~~~~~~~~
Generates plots for datasets with varying configurations.

Detailed Description
--------------------
This function allows the user to handle multiple datasets with different configurations such as colors, names, and sizes. It provides a flexible approach for visualizing variations in posterior data.

Parameters
----------
- `datasets_info` : list of dict  
    Each dictionary in the list contains keys such as `datasets`, `names`, and `colors`, representing individual datasets and their associated properties.
- `param_name` : str  
    Name of the parameter used for saving the plot.
- `labels` : list of str  
    Axis labels for the plot.
- `loc_legend` : tuple, optional  
    Location of the legend in the plot.

Returns
-------
- None  

Example
-------
 .. code-block:: python

    datasets_info = [
        {'datasets': data1, 'names': 'Dataset1', 'colors': 'red'},
        {'datasets': data2, 'names': 'Dataset2', 'colors': 'blue'}
    ]
    analyzer.plot_with_variations(datasets_info, 'ParameterName', ['X-axis Label', 'Y-axis Label'], loc_legend=(0, 1))

main_posterior.py Workflow
--------------------------
The `main_posterior.py` script demonstrates the application of the `PosteriorAnalyzer` class for real-world posterior data analysis.

Steps in the script:
~~~~~~~~~~~~~~~~~~~~
- **Setup**: Initializes the `PosteriorAnalyzer` object with the specified working directory and output folder.
- **Data Loading**: Loads datasets from multiple teams such as `ETH`, `APC`, `USA`, `AEI`, and `GEE`.
- **Parameter Definition**: Defines key parameters like `Amplitude` and `Frequency` for analysis.
- **Corner Plot Generation**: Uses `plot_corner_combine` to create comparative visualizations of posterior distributions.
- **Observability Analysis**: Applies the `observe_true` method to filter data based on observability criteria.

Execution Example
~~~~~~~~~~~~~~~~~
Run the script using the following command:

 .. code-block:: bash

    python main_posterior.py

File Outputs
~~~~~~~~~~~~
- Figures are saved in the designated `src_folder`.
- Processed datasets are visualized for each team.

Additional Notes
----------------
Ensure that the working directory (`workdir`) is correctly set to avoid file path errors. All plots and results will be automatically saved in the specified `src_folder`.


Steps in the script:
~~~~~~~~~~~~~~~~~~~~

 - **Setup**: Initializes the `PosteriorAnalyzer` object.
 - **Data Loading**: Loads datasets for multiple teams.
 - **Analysis**: Generates comparative corner plots and evaluates observability criteria.
 - **Visualization**: Creates refined visualizations for posterior distributions.

Execution Example
~~~~~~~~~~~~~~~~~
Run the script using:

 .. code-block:: bash

    python main_posterior.py

File Outputs
~~~~~~~~~~~~
- Figures are saved in the specified `src_folder`.
- Analysis results are visualized for each team.

Conclusion
----------
The `Posterior.py` and `main_posterior.py` modules form a cohesive framework for posterior analysis. By leveraging the `PosteriorAnalyzer` class, users can efficiently process and visualize posterior distributions, ensuring robust insights into gravitational wave data.


