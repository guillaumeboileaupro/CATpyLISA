======================
 MapSky Documentation
======================

Introduction and Context
++++++++++++++++++++++++

The **MapSky** class is a utility designed to process and visualize sky maps of astrophysical data. It provides functionalities for filtering, analyzing, and mapping ecliptic and galactic coordinate data with amplitude distributions.

Purpose and Scope
-----------------
The **MapSky** class is used to:
- Filter and process astrophysical data based on ecliptic coordinates and amplitude errors.
- Generate visualizations of sky maps, including ellipses representing sources and amplitude-based coloring.
- Convert ecliptic coordinates to galactic coordinates, supporting optional error propagation.

Key Concepts
------------
- **Ecliptic Coordinates**: The positions of celestial objects defined in the plane of Earth's orbit around the Sun.
- **Galactic Coordinates**: A celestial coordinate system based on the plane of the Milky Way galaxy.
- **Amplitude Maps**: Visual representations of astrophysical data where amplitude values determine color intensity.

Workflow Overview
-----------------
The workflow involves the following steps:

- **Input Data**:

  - Arrays of amplitude values, ecliptic coordinates, and associated errors.
  - Configuration parameters like the working directory and colormap.
    
- **Processing**:
  
  - Filtering and sorting data based on error thresholds.
  - Generating visualizations with ellipses for each data point.
  - Converting ecliptic coordinates to galactic coordinates.
    
- **Output Data**:
  
  - PNG files visualizing amplitude distributions.
  - Processed data arrays for further analysis.

    
Input Data Structure
++++++++++++++++++++

The input data includes numerical arrays for amplitudes, ecliptic coordinates, and errors.

Structure
---------
- **Amplitudes**: Numerical values representing signal strengths.
- **Coordinates**: Ecliptic latitude and longitude values in radians.
- **Errors**: Associated latitude and longitude error values.

Example Data
------------
Input data arrays are structured as follows:

- `amp`: Amplitude values.
- `ecl_lat`, `ecl_lon`: Ecliptic latitude and longitude values.
- `ecl_lat_err`, `ecl_lon_err`: Latitude and longitude errors.

Output Data Structure
+++++++++++++++++++++

The class generates visualizations and processed data for astrophysical analysis.

Structure
---------
- **Visualizations**: PNG files representing amplitude distributions in ecliptic coordinates.
- **Processed Data**: Filtered arrays of amplitudes, coordinates, and errors.

Example Directory Structure
---------------------------
.. code-block:: text

    MapSky_Results/
    ├── Figures/
    │   ├── APC_gw_amplitude_map.png
    │   ├── ETH_gw_amplitude_map.png
    │   ├── AEI_gw_amplitude_map.png
    │   ├── GEE_gw_amplitude_map.png
    │   └── USA_gw_amplitude_map.png
    ├── Processed_Data/
    │   ├── APC_processed_data.npy
    │   ├── ETH_processed_data.npy
    │   ├── AEI_processed_data.npy
    │   ├── GEE_processed_data.npy
    │   └── USA_processed_data.npy
    └── Logs/
        └── processing_log.txt

Functions
+++++++++

__init__
--------

Initializes the `MapSky` class with configuration parameters.

- **Parameters**:
  - `workdir` (str): Path to the working directory.
  - `src_folder` (str): Path to the output folder for saving figures.
  - `cmap` (str): Colormap for visualizing amplitude data.

- **Purpose**:
  Configures the environment for processing sky maps.

- **Example**:
  .. code-block:: python

      map_sky = MapSky("/workdir", "/output_folder", "viridis")

set_cmap
--------
Updates the colormap used for visualizing amplitude data.

- **Parameters**:
  - `cmap` (str): Name of the new colormap to use for visualizations.

- **Purpose**:
  Allows dynamic updates to the colormap during runtime, enabling flexibility in visualization styles.

- **Returns**:
  None.

- **Example**:
  .. code-block:: python

      map_sky.set_cmap("plasma")
      # Output: "Cmap updated to plasma"

filter_data
-----------

Filters and sorts data arrays based on ecliptic latitude errors.

- **Parameters**:
  - `amp` (np.ndarray): Amplitude values.
  - `ecl_lat` (np.ndarray): Ecliptic latitude values.
  - `ecl_lat_err` (np.ndarray): Ecliptic latitude errors.
  - `ecl_lon` (np.ndarray): Ecliptic longitude values.
  - `ecl_lon_err` (np.ndarray): Ecliptic longitude errors.

- **Returns**:
  - `dict`: Filtered and sorted data arrays.

- **Example**:
  .. code-block:: python

      filtered_data = map_sky.filter_data(amp, ecl_lat, ecl_lat_err, ecl_lon, ecl_lon_err)

calculate_amplitude
-------------------

Calculates adjusted amplitude values for a Gaussian-like distribution.

- **Parameters**:
  - `amp` (float): Amplitude value.
  - `x`, `y` (float): Point coordinates.
  - `x_center`, `y_center` (float): Center coordinates.
  - `a`, `b` (float): Widths of the distribution along the x and y axes.

- **Returns**:
  - `float`: Adjusted amplitude value.

- **Example**:
  .. code-block:: python

      adjusted_amp = map_sky.calculate_amplitude(amp, x, y, x_center, y_center, a, b)

ellipse_amplitude
-----------------

Calculates amplitude values within an elliptical Gaussian distribution.

- **Parameters**:
  - `amp` (float): Amplitude value.
  - `x`, `y` (float): Point coordinates.
  - `x_center`, `y_center` (float): Center coordinates.
  - `a`, `b` (float): Widths of the ellipse.

- **Returns**:
  - `float`: Amplitude value within the ellipse.

- **Example**:
  .. code-block:: python

      ellipse_amp = map_sky.ellipse_amplitude(amp, x, y, x_center, y_center, a, b)

convert_ecliptic_to_galactic
----------------------------

Converts ecliptic coordinates (longitude and latitude) to galactic coordinates. Optionally, errors on ecliptic coordinates can also be provided, and these will be propagated to the galactic coordinate system.

- **Parameters**:
  
  - `ecl_lon` (np.ndarray): Ecliptic longitudes in radians.
  - `ecl_lat` (np.ndarray): Ecliptic latitudes in radians.
  - `ecl_lon_err` (np.ndarray, optional): Errors on ecliptic longitudes in radians. Defaults to `None`.
  - `ecl_lat_err` (np.ndarray, optional): Errors on ecliptic latitudes in radians. Defaults to `None`.

- **Returns**:
  
  - `dict`:
    - `gal_lon` (np.ndarray): Galactic longitudes in degrees.
    - `gal_lat` (np.ndarray): Galactic latitudes in degrees.
    - `gal_lon_err` (np.ndarray): Propagated errors on galactic longitudes in degrees, or `None` if no errors are provided.
    - `gal_lat_err` (np.ndarray): Propagated errors on galactic latitudes in degrees, or `None` if no errors are provided.

- **Purpose**:
  Converts ecliptic coordinate data into galactic coordinates, which are often more relevant for astrophysical analyses. The method ensures that all coordinate transformations are performed consistently and can include error propagation if the input errors are provided.

- **Example**:
  .. code-block:: python

      ecl_lon = np.array([0.1, 0.2, 0.3])
      ecl_lat = np.array([0.4, 0.5, 0.6])
      ecl_lon_err = np.array([0.01, 0.02, 0.03])
      ecl_lat_err = np.array([0.04, 0.05, 0.06])

      galactic_data = map_sky.convert_ecliptic_to_galactic(ecl_lon, ecl_lat, ecl_lon_err, ecl_lat_err)

      print(galactic_data["gal_lon"])
      print(galactic_data["gal_lat"])

generate_amplitude_map
----------------------
Generates amplitude maps visualizing the distribution of astrophysical sources in ecliptic coordinates. Each source is represented as an ellipse, with the size determined by the errors in longitude and latitude, and the color corresponding to the amplitude.


- **Parameters**:
  - `amp` (np.ndarray): Amplitude values for the sources.
  - `ecl_lat` (np.ndarray): Ecliptic latitude values for the sources.
  - `ecl_lon` (np.ndarray): Ecliptic longitude values for the sources.
  - `ecl_lat_err` (np.ndarray): Errors on ecliptic latitudes.
  - `ecl_lon_err` (np.ndarray): Errors on ecliptic longitudes.
  - `file_suffix` (str): Suffix to append to the output filename.

- **Returns**:
  None. The generated amplitude map is saved as a PNG file in the specified output folder.

- **Purpose**:
  This method creates a visual representation of the amplitude data. It plots each source as an ellipse whose size corresponds to the errors on the coordinates, and whose color reflects the logarithm of the amplitude. The visualization aids in understanding the spatial distribution of astrophysical sources.

- **Details**:
  - The colormap is dynamically set using the class attribute `self.cmap`.
  - The method normalizes the amplitude values to a logarithmic scale for consistent visualization.
  - The alpha transparency of the ellipses is adjusted using a scaling factor based on the total number of sources.

- **Example**:
  .. code-block:: python

      amp = np.array([1.0, 2.0, 3.0])
      ecl_lat = np.array([0.1, 0.2, 0.3])
      ecl_lon = np.array([0.4, 0.5, 0.6])
      ecl_lat_err = np.array([0.01, 0.02, 0.03])
      ecl_lon_err = np.array([0.02, 0.03, 0.04])

      map_sky.generate_amplitude_map(amp, ecl_lat, ecl_lon, ecl_lat_err, ecl_lon_err, "example_map")
      

Main Script for MapSky
+++++++++++++++++++++++

Introduction
------------
The main script is the entry point for using the **MapSky** class. It orchestrates the processing and visualization of astrophysical data. The script is responsible for:
- Configuring the working environment, including input/output directories and visualization settings.
- Loading data from both `GBEval` instances and external files (e.g., `.csv`).
- Applying the functionalities provided by **MapSky** to process and visualize data.
- Saving amplitude maps as `.png` files for further analysis.

Workflow Overview
-----------------
The workflow consists of the following steps:

- **Define Configuration**:
  - Specify the working directory, output folder, and default colormap.
- **Load Data**:
  - Load amplitude data, ecliptic coordinates, and associated errors from:
    - `GBEval` instances for submissions like `apc-l2it` and `Gee-moo`.
    - External `.csv` files for other sources (e.g., `ETH`, `AEI`).
- **Process Data**:
  - Filter and sort the data based on latitude errors.
  - Generate amplitude maps using the `generate_amplitude_map` method.
- **Save Results**:
  - Save the processed maps to the specified output folder.

Directory Structure
-------------------
.. code-block:: text

    MapSky_Project/
    ├── main_map_sky.py
    ├── Map_Sky.py
    ├── Data/
    │   ├── ETH_full.csv
    │   ├── USA_full.csv
    │   ├── AEI_full.csv
    │   └── GEE_full.csv
    └── Results/
        ├── Figures/
        │   ├── APC_gw_amplitude_map.png
        │   ├── ETH_gw_amplitude_map.png
        │   ├── AEI_gw_amplitude_map.png
        │   ├── GEE_gw_amplitude_map.png
        │   └── USA_gw_amplitude_map.png


Main Script Details
+++++++++++++++++++

Purpose
-------
The script demonstrates the use of the **MapSky** class to process and visualize amplitude data. It ensures that the full pipeline—from data loading to map generation—is executed efficiently.

Key Components
--------------
- **Configuration**:
  Sets the working directory, output folder, and colormap.
- **Data Loading**:
  Handles submissions (`apc-l2it`, `Gee-moo`) via `GBEval` and loads additional datasets from `.csv` files.
- **Visualization**:
  Uses `generate_amplitude_map` to create PNG files representing amplitude distributions.

Script
------

.. code-block:: python

    from gbeval import GBEval
    from Map_Sky import MapSky
    import pandas as pd
    import os

    if __name__ == "__main__":
        workdir = "/home/gboileau/Documents/Postdoc/Data"
        src_folder = workdir + "/Figures/Map_err/"
        if not os.path.exists(src_folder):
            os.makedirs(src_folder)

        cmap = "viridis"

        submissions = ["apc-l2it", "Gee-moo", "eth", "msfc-montana", "erebor"]
        files = ["APC_full.csv", "GEE_full.csv", "ETH_full.csv", "USA_full.csv", "AEI_full.csv"]

        map_sky = MapSky(workdir, src_folder, cmap)

        gb_data = {name: GBEval(name, workdir, submitted_noise=True) for name in submissions[:2]}
        csv_data = {name: pd.read_csv(f"{workdir}/DATA_error_from_posterior/{file}") for name, file in zip(submissions[2:], files[2:])}

        for name, gb_eval in gb_data.items():
            gb_eval.load_from_workspace()
            data = {
                "amp": gb_eval.sub_cat["Amplitude"],
                "ecl_lat": gb_eval.sub_cat["EclipticLatitude"],
                "ecl_lon": gb_eval.sub_cat["EclipticLongitude"],
                "ecl_lat_err": gb_eval.sub_cat["EclipticLatitude_error"],
                "ecl_lon_err": gb_eval.sub_cat["EclipticLongitude_error"]
            }
            map_sky.generate_amplitude_map(
                amp=data["amp"],
                ecl_lat=data["ecl_lat"],
                ecl_lon=data["ecl_lon"],
                ecl_lat_err=data["ecl_lat_err"],
                ecl_lon_err=data["ecl_lon_err"],
                file_suffix=name
            )

        for name, csv_data in csv_data.items():
            data = {
                "amp": csv_data["Amplitude"].to_numpy(),
                "ecl_lat": csv_data["Latitude"].to_numpy(),
                "ecl_lon": csv_data["Longitude"].to_numpy(),
                "ecl_lat_err": csv_data["Latitude_error"].to_numpy(),
                "ecl_lon_err": csv_data["Longitude_error"].to_numpy()
            }
            map_sky.generate_amplitude_map(
                amp=data["amp"],
                ecl_lat=data["ecl_lat"],
                ecl_lon=data["ecl_lon"],
                ecl_lat_err=data["ecl_lat_err"],
                ecl_lon_err=data["ecl_lon_err"],
                file_suffix=name
            )

Explanations
------------

The working directory and output folder are defined, and the colormap `viridis` is specified for visualizations. Amplitude data, ecliptic coordinates, and associated errors are loaded from two sources:

- `GBEval` instances process `apc-l2it` for example.
- External `.csv` files provide data for all submissions `APC`, `GEE`, `ETH`, `USA`, and `AEI`.

For each dataset, the `generate_amplitude_map` method of **MapSky** is called to create PNG files representing amplitude distributions.


Results
-------
After execution, the following output files are created:

.. code-block:: text

    Results/Figures/
    ├── APC_gw_amplitude_map.png
    ├── ETH_gw_amplitude_map.png
    ├── AEI_gw_amplitude_map.png
    ├── GEE_gw_amplitude_map.png
    └── USA_gw_amplitude_map.png      


Generate_sky_map
++++++++++++++++

The `Generate_sky_map` script automates the generation of visualizations for galactic datasets. It processes data submissions and injections, creating scatter plots and histograms for galactic coordinates (XY, XZ, and YZ).

Main Features
-------------

The script includes several key functions, detailed below:

**load_and_process_datasets**  

.. code-block:: python

    load_and_process_datasets(workdir, teams)

This function loads and processes datasets for all specified teams.

- **Parameters**:
  - `workdir` (str): Path to the working directory containing the data files.
  - `teams` (list): List of team names to process.

- **Returns**:
  - `dict`: A dictionary of processed datasets, grouped by team.

- **Usage example**:

  .. code-block:: python

      datasets = load_and_process_datasets('/path/to/workdir', ['team1', 'team2'])

---

**split_datasets**  

.. code-block:: python

    split_datasets(datasets)

Splits the datasets into three categories: submissions, standard injections, and full injections.

- **Parameters**:
  - `datasets` (dict): Dictionary containing datasets for each team, with keys `submissions`, `injections`, and `injections_full`.

- **Returns**:
  - `tuple`: Contains three dictionaries:
    - `submissions`: Datasets for team submissions.
    - `injections`: Datasets for standard injections.
    - `full_injections`: Datasets for full injections.

- **Usage example**:

  .. code-block:: python

      submissions, injections, full_injections = split_datasets(datasets)

---

**generate_plots**  

.. code-block:: python

    generate_plots(workdir, datasets_sub, datasets_inj, datasets_injfull, sky_map)

Generates and saves all required plots for submissions, injections, and full injections.

- **Parameters**:
  - `workdir` (str): Path to the working directory where plots will be saved.
  - `datasets_sub` (dict): Datasets for team submissions.
  - `datasets_inj` (dict): Datasets for standard injections.
  - `datasets_injfull` (dict): Datasets for full injections.
  - `sky_map` (SkyMap): Instance of the `SkyMap` class used for generating the plots.

- **Usage example**:

  .. code-block:: python

      generate_plots('/path/to/workdir', submissions, injections, full_injections, sky_map)

---

Workflow Example
-----------------

Here is an example of a complete workflow using the `Generate_sky_map` script:

1. **Retrieve all team names dynamically**:

   .. code-block:: python

      teams = ['team1', 'team2', 'team3']

2. **Initialize the `SkyMap` instance**:

   .. code-block:: python

      sky_map = SkyMap(teams, '/path/to/workdir')

3. **Process datasets for all teams**:

   .. code-block:: python

      datasets = load_and_process_datasets('/path/to/workdir', teams)

4. **Split datasets into categories**:

   .. code-block:: python

      submissions, injections, full_injections = split_datasets(datasets)

5. **Generate all plots and save them in the `Figures` folder**:

   .. code-block:: python

      generate_plots('/path/to/workdir', submissions, injections, full_injections, sky_map)

---

Results
-------

After running the script, the following outputs will be available:

1. **Scatter plots**:
   - `XY_sub.png`, `XY_inj.png`, `XY_injfull.png`
   - `XZ_sub.png`, `XZ_inj.png`, `XZ_injfull.png`
   - `YZ_sub.png`, `YZ_inj.png`, `YZ_injfull.png`

2. **Histograms**:
   - `XY_sub_histogram.png`, `XY_inj_histogram.png`, `XY_injfull_histogram.png`
   - `XZ_sub_histogram.png`, `XZ_inj_histogram.png`, `XZ_injfull_histogram.png`
   - `YZ_sub_histogram.png`, `YZ_inj_histogram.png`, `YZ_injfull_histogram.png`

---

Script Execution
-----------------

To run the script, use the following command in the terminal:

.. code-block:: bash

    python Generate_sky_map.py

All generated plots will be saved in the `Figures` directory under the specified working directory.


    
