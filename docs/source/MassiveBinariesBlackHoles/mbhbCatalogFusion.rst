MBHB Catalog Processor
=======================

Overview
--------
This module provides tools for processing and analyzing Massive Black Hole Binary (MBHB) catalogs. The `MBHBCatalogProcessor` class facilitates operations such as merging catalogs, calculating derived properties like chirp mass, and plotting results.

Classes
-------

.. autoclass:: catpylisa.mbhb.mbhbCatalogFusion.MBHBCatalogProcessor
   :members:
   :undoc-members:
   :show-inheritance:

Usage
-----

Basic initialization::

    from mbhbCatalogFusion import MBHBCatalogProcessor

    processor = MBHBCatalogProcessor(
        workdir="/home/user/workdir",
        savedata="/home/user/savedata",
        src_folder="src_folder",
        fusion_folder="fusion_folder"
    )

Combining catalogs::

    catalog1 = {...}  # Example catalog dictionary
    catalog2 = {...}
    combined = processor.process_mean_std_catalog(catalog1, catalog2)

Plotting overlaps::

    processor.plot_overlap(
        save_path="/home/user/plots",
        catalog1=catalog1,
        catalog2=catalog2,
        combined_catalog=combined
    )



Classes and Methods
-------------------

MBHBCatalogProcessor
~~~~~~~~~~~~~~~~~~~~~

.. autoclass:: catpylisa.mbhb.mbhbCatalogFusion.MBHBCatalogProcessor
   :members:
   :special-members: __init__
   :no-index:

Initialization
--------------
The `MBHBCatalogProcessor` class is initialized as follows:

.. code-block:: python

    from mbhbCatalogFusion import MBHBCatalogProcessor

    processor = MBHBCatalogProcessor(
        workdir="/home/user/workdir",
        savedata="/home/user/savedata",
        src_folder="src_folder",
        fusion_folder="fusion_folder"
    )

**Parameters**:

- `workdir` (str): Directory where processing takes place.
- `savedata` (str): Path where processed data will be saved.
- `src_folder` (str): Folder containing source data.
- `fusion_folder` (str): Folder where fused data will be stored.

Methods
-------

scale_params
~~~~~~~~~~~~
Adjusts the scale for parameter plots based on parameter types.

**Parameters**:

- `params` (list): List of parameters to determine the scale.

Example:

.. code-block:: python

    processor.scale_params(["param1", "param2"])

combine_errors
~~~~~~~~~~~~~~
Combines errors from two standard deviations using the root mean square method.

**Parameters**:

- `std1` (float): First standard deviation.
- `std2` (float): Second standard deviation.

**Returns**:

- (float): Combined standard deviation.

Example:

.. code-block:: python

    combined_error = processor.combine_errors(0.1, 0.2)

upper_limit
~~~~~~~~~~~
Calculates the upper limit between two distributions.

**Parameters**:

- `mean1`, `std1` (float): Mean and standard deviation of the first distribution.
- `mean2`, `std2` (float): Mean and standard deviation of the second distribution.

**Returns**:

- (float): Upper limit value.

Example:

.. code-block:: python

    upper = processor.upper_limit(10, 2, 12, 1.5)

lower_limit
~~~~~~~~~~~
Calculates the lower limit between two distributions.

**Parameters**:

- `mean1`, `std1` (float): Mean and standard deviation of the first distribution.
- `mean2`, `std2` (float): Mean and standard deviation of the second distribution.

**Returns**:

- (float): Lower limit value.

Example:

.. code-block:: python

    lower = processor.lower_limit(10, 2, 12, 1.5)

find_duplicates
~~~~~~~~~~~~~~~
Identifies duplicate elements in a list.

**Parameters**:

- `lst` (list): List to check for duplicates.

**Returns**:

- (dict): Dictionary where keys are duplicate elements and values are their indices.

Example:

.. code-block:: python

    duplicates = processor.find_duplicates([1, 2, 3, 1, 4, 2])

compare_catalogs_overlap_day
~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Compares two catalogs over a single day, identifying overlaps based on specific parameters.

**Parameters**:

- `catalogue_1`, `catalogue_2` (list): Lists of dictionaries representing the two catalogs.
- `name_1`, `name_2` (str): Names of the two catalogs.
- `mbhb1`, `mbhb2` (object): Evaluation objects for the catalogs.
- `params_set` (list): List of parameters to consider for overlap.
- `save_name` (str): Name for saving results.
- `snr_thresh` (float, optional): Threshold for signal-to-noise ratio (default: 0).
- `thresh` (float, optional): Overlap threshold (default: 0.1).

Example:

.. code-block:: python

    processor.compare_catalogs_overlap_day(
        catalogue_1=[{"param": 1.2}],
        catalogue_2=[{"param": 1.3}],
        name_1="Catalog1",
        name_2="Catalog2",
        mbhb1=MBHBEval(),
        mbhb2=MBHBEval(),
        params_set=["param"],
        save_name="comparison_results"
    )

compare_catalogs_overlap
~~~~~~~~~~~~~~~~~~~~~~~~~
Compares two catalogs and identifies overlaps based on parameter thresholds.

Example:

.. code-block:: python

    processor.compare_catalogs_overlap(
        catalogue_1=[{"param": 1.2}],
        catalogue_2=[{"param": 1.3}],
        name_1="Catalog1",
        name_2="Catalog2",
        mbhb1=MBHBEval(),
        mbhb2=MBHBEval(),
        params_set=["param"],
        nb_std=2,
        save_name="comparison_results"
    )

make_plot_12_3
~~~~~~~~~~~~~~
Creates plots for the comparison of combined catalogs (12 and 3).

Example:

.. code-block:: python

    processor.make_plot_12_3(
        srcsave="/path/to/save",
        src_catalogue_12="/path/to/catalog12.csv",
        name_12="Catalog12",
        catalogue_3=[{"param": 1.2}],
        name_3="Catalog3",
        catalogue_12_3=[{"param": 1.3}],
        save_string="plot12_3"
    )

patch_index_overlap
~~~~~~~~~~~~~~~~~~~
Updates overlaps and indices in the combined catalog (12 and 3).

Example:

.. code-block:: python

    processor.patch_index_overlap(
        src_catalogue_12="/path/to/catalog12.csv",
        src_catalogue_12_3="/path/to/catalog12_3.csv"
    )

make_plot_1_2
~~~~~~~~~~~~~
Creates plots for the comparison of two catalogs (1 and 2).

Example:

.. code-block:: python

    processor.make_plot_1_2(
        srcsave="/path/to/save",
        catalogue_1=[{"param": 1.2}],
        name_1="Catalog1",
        catalogue_2=[{"param": 1.3}],
        name_2="Catalog2",
        catalogue_1_2=[{"param": 1.4}],
        save_string="plot1_2"
    )

plot_overlap
~~~~~~~~~~~~
Plots the overlaps between two catalogs and their combined catalog.

Example:

.. code-block:: python

    processor.plot_overlap(
        save_path="/path/to/plots",
        catalog1=[{"param": 1.2}],
        catalog2=[{"param": 1.3}],
        combined_catalog=[{"param": 1.4}]
    )

Main Script
-----------

The main script demonstrates how to initialize the `MBHBCatalogProcessor` and run basic operations.

.. code-block:: python

    if __name__ == "__main__":
        processor = MBHBCatalogProcessor(
            workdir="/home/user/workdir",
            savedata="/home/user/savedata",
            src_folder="src_folder",
            fusion_folder="fusion_folder"
        )
        
        # Example of combining two catalogs
        catalog1 = [{"Deltat": 1.0, "m1": 10, "m2": 20}]
        catalog2 = [{"Deltat": 1.5, "m1": 15, "m2": 25}]
        combined = processor.process_mean_std_catalog(catalog1, catalog2)
        
        # Example of plotting overlaps
        processor.plot_overlap(
            save_path="/home/user/plots",
            catalog1=catalog1,
            catalog2=catalog2,
            combined_catalog=combined
        )
