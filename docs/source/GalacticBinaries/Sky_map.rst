Sky_map
========

The `Sky_map` module provides a comprehensive toolkit for processing and visualizing galactic datasets from multiple teams and submissions. It offers methods to compute physical properties, such as chirp mass and luminosity distance, transform coordinate systems, and generate detailed visualizations like scatter plots and histograms.

This module is essential for analyzing data in galactic astronomy, particularly in the context of projects involving multiple data submissions from different research groups.


SkyMap Class
++++++++++++

The `SkyMap` class is the core of the `Sky_map` module, designed to process data submissions and injections, and provide visual representations of galactic data.

Methods
-------

**__init__(team_name, workdir, submitted_noise=True)**  
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Initializes the `SkyMap` instance, configuring it for a specific team and working directory.

.. code-block:: python

    sky_map = SkyMap(team_name="APC", workdir="/path/to/data", submitted_noise=True)

**Parameters**:
~~~~~~~~~~~~~~~

  - `team_name` (str): The name of the team (e.g., "APC", "USA").
  - `workdir` (str): Path to the working directory containing data files.
  - `submitted_noise` (bool): Whether to use the submitted noise model (default: `True`).

**calculate_sun_position()**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Calculates the current position of the Sun in the galactocentric coordinate system.

.. code-block:: python

    sun_position = sky_map.calculate_sun_position()

**Returns**:  
  A dictionary with `x`, `y`, `z` coordinates in kiloparsecs (kpc).

**get_submission_colors()**
~~~~~~~~~~~~~~~~~~~~~~~~~~~
Retrieves colors associated with each team's submission using `OverlapEvaluator`.

.. code-block:: python

    colors = sky_map.get_submission_colors()

 **Returns**:  
  A dictionary where keys are team names and values are their respective colors.

**process_submission(submission_name)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Processes the data for a specific submission and computes galactic coordinates.

.. code-block:: python

    coords = sky_map.process_submission("APC")

- **Parameters**:  
  - `submission_name` (str): Name of the submission.  

- **Returns**:  
  A dictionary containing `submissions` with 'x', 'y', 'z' galactic coordinates in kpc.

**ecliptic_to_galactic(ecl_lon, ecl_lat, distance)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Converts ecliptic coordinates to galactic Cartesian coordinates.

.. code-block:: python

    galactic_coords = sky_map.ecliptic_to_galactic(ecl_lon, ecl_lat, distance)

- **Parameters**:  

  - `ecl_lon` (numpy.ndarray): Longitude in radians (in ecliptic coordinates).
  - `ecl_lat` (numpy.ndarray): Latitude in radians (in ecliptic coordinates).
  - `distance` (numpy.ndarray): Distance in meters.

- **Returns**:  
  A dictionary containing `x`, `y`, `z` coordinates in kiloparsecs (kpc).

**Mc(f, fdot)**
~~~~~~~~~~~~~~~
Calculates the chirp mass from the frequency and its derivative.

.. code-block:: python

    chirp_mass = sky_map.Mc(f, fdot)

- **Parameters**:  
  - `f` (numpy.ndarray): Frequency.
  - `fdot` (numpy.ndarray): Frequency derivative.
- **Returns**:  
  Chirp mass in kilograms.

**Dl(Mc, f, A)**
~~~~~~~~~~~~~~~~

Calculates the luminosity distance from chirp mass, frequency, and amplitude.

.. code-block:: python

    luminosity_distance = sky_map.Dl(Mc, f, A)

- **Parameters**:  

  - `Mc` (numpy.ndarray): Chirp mass.
  - `f` (numpy.ndarray): Frequency.
  - `A` (numpy.ndarray): Amplitude.

- **Returns**:  
  Luminosity distance in meters.

**load_injection_data()**
~~~~~~~~~~~~~~~~~~~~~~~~~

Loads the injection data for VGB, IGB, and DGB and calculates the Galactic coordinates using the `ecliptic_to_galactic` method. Additionally, it loads full injection data for IGB.

.. code-block:: python

    datasets_injfull = sky_map.load_injection_data()

- **Returns**:  
  A dictionary containing full injection data for VGB, IGB, and DGB with galactic coordinates (X, Y, Z) in kpc.

**plot_injection_xy(self, datasets_inj, output_file, title_suffix)**  
Generates a scatter plot for XY coordinates of injection data.

.. code-block:: python

    sky_map.plot_injection_xy(datasets_inj, "output.png", "Injections")

- **Parameters**:  
  - `datasets_inj` (dict): Dictionary containing datasets to plot, with injection names as keys.
  - `output_file` (str): Path to save the generated plot.
  - `title_suffix` (str): Suffix for the plot title.

**plot_injection_xz(self, datasets_inj, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates a scatter plot for XZ coordinates of injection data.

**plot_injection_yz(self, datasets_inj, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates a scatter plot for YZ coordinates of injection data.

**plot_injection_xy_histograms(self, datasets_inj, output_file_prefix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates histogram plots for XY coordinates for injections.

.. code-block:: python

    sky_map.plot_injection_xy_histograms(datasets_inj, "histogram_prefix")

- **Parameters**:  
  - `datasets_inj` (dict): Dictionary containing injection datasets to plot, with injection names as keys.
  - `output_file_prefix` (str): Prefix for saving the histogram figures.

**plot_injection_xz_histograms(self, datasets_inj, output_file_prefix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates histogram plots for XZ coordinates for injections.

**plot_injection_yz_histograms(self, datasets_inj, output_file_prefix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates histogram plots for YZ coordinates for injections.

**plot_submissions_xy(self, datasets_sub, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates scatter plots for XY coordinates of submissions, adjusting subplot size based on the number of submissions.

.. code-block:: python

    sky_map.plot_submissions_xy(datasets_sub, "output.png", "Submissions")

- **Parameters**:  
  - `datasets_sub` (dict): Dictionary containing datasets for submissions with X, Y, Z coordinates.
  - `output_file` (str): Path to save the generated figure.
  - `title_suffix` (str): Suffix for the plot title.

**plot_submissions_xz(self, datasets_sub, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates scatter plots for XZ coordinates of submissions, adjusting subplot size based on the number of submissions.

**plot_submissions_yz(self, datasets_sub, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates scatter plots for YZ coordinates of submissions, adjusting subplot size based on the number of submissions.

**plot_xy_scatter(self, datasets, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates scatter plots for XY galactic coordinates.

.. code-block:: python

    sky_map.plot_xy_scatter(datasets, "output.png", "Submissions")

- **Parameters**:  
  - `datasets` (dict): Dictionary containing datasets with `x`, `y`, `z` coordinates.
  - `output_file` (str): Path to save the scatter plot.
  - `title_suffix` (str): Suffix for the plot title.

**plot_xy_histograms(self, datasets, output_file_prefix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates 2D histograms for XY galactic coordinates.

.. code-block:: python

    sky_map.plot_xy_histograms(datasets, "histogram_prefix")

- **Parameters**:  
  - `datasets` (dict): Dictionary containing datasets with `x`, `y`, `z` coordinates.
  - `output_file_prefix` (str): Prefix for saving the histogram plots.

**plot_xz_scatter(self, datasets, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates scatter plots for XZ galactic coordinates.

.. code-block:: python

    sky_map.plot_xz_scatter(datasets, "output_xz.png", "Submissions")

- **Parameters**:  
  - `datasets` (dict): Dictionary containing datasets with `x`, `z`, and `y` coordinates.  
  - `output_file` (str): Path to save the generated plot.  
  - `title_suffix` (str): Suffix for the plot title.

**plot_yz_scatter(self, datasets, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates scatter plots for YZ galactic coordinates.

.. code-block:: python

    sky_map.plot_yz_scatter(datasets, "output_yz.png", "Submissions")

- **Parameters**:  
  - `datasets` (dict): Dictionary containing datasets with `y`, `z`, and `x` coordinates.  
  - `output_file` (str): Path to save the generated plot.  
  - `title_suffix` (str): Suffix for the plot title.

**plot_injection_xy(self, datasets_inj, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates a scatter plot for XY coordinates of injection data.

.. code-block:: python

    sky_map.plot_injection_xy(datasets_inj, "output_injection_xy.png", "Injections")

- **Parameters**:  
  - `datasets_inj` (dict): Dictionary containing injection datasets to plot, with injection names as keys.
  - `output_file` (str): Path to save the generated plot.
  - `title_suffix` (str): Suffix for the plot title.

**plot_injection_xz(self, datasets_inj, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates a scatter plot for XZ coordinates of injection data.

.. code-block:: python

    sky_map.plot_injection_xz(datasets_inj, "output_injection_xz.png", "Injections")

- **Parameters**:  
  - `datasets_inj` (dict): Dictionary containing injection datasets to plot, with injection names as keys.
  - `output_file` (str): Path to save the generated plot.
  - `title_suffix` (str): Suffix for the plot title.

**plot_injection_yz(self, datasets_inj, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates a scatter plot for YZ coordinates of injection data.

.. code-block:: python

    sky_map.plot_injection_yz(datasets_inj, "output_injection_yz.png", "Injections")

- **Parameters**:  
  - `datasets_inj` (dict): Dictionary containing injection datasets to plot, with injection names as keys.
  - `output_file` (str): Path to save the generated plot.
  - `title_suffix` (str): Suffix for the plot title.

**plot_injection_xy_histograms(self, datasets_inj, output_file_prefix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates histogram plots for XY coordinates for injections.

.. code-block:: python

    sky_map.plot_injection_xy_histograms(datasets_inj, "injection_histogram_prefix")

- **Parameters**:  
  - `datasets_inj` (dict): Dictionary containing injection datasets to plot, with injection names as keys.
  - `output_file_prefix` (str): Prefix for saving the histogram figures.

**plot_injection_xz_histograms(self, datasets_inj, output_file_prefix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates histogram plots for XZ coordinates for injections.

.. code-block:: python

    sky_map.plot_injection_xz_histograms(datasets_inj, "injection_xz_histogram_prefix")

- **Parameters**:  
  - `datasets_inj` (dict): Dictionary containing injection datasets to plot, with injection names as keys.
  - `output_file_prefix` (str): Prefix for saving the histogram figures.

**plot_injection_yz_histograms(self, datasets_inj, output_file_prefix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates histogram plots for YZ coordinates for injections.

.. code-block:: python

    sky_map.plot_injection_yz_histograms(datasets_inj, "injection_yz_histogram_prefix")

- **Parameters**:  
  - `datasets_inj` (dict): Dictionary containing injection datasets to plot, with injection names as keys.
  - `output_file_prefix` (str): Prefix for saving the histogram figures.

**plot_submissions_xy(self, datasets_sub, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates scatter plots for XY coordinates of submissions, adjusting subplot size based on the number of submissions.

.. code-block:: python

    sky_map.plot_submissions_xy(datasets_sub, "output_submissions_xy.png", "Submissions")

- **Parameters**:  
  - `datasets_sub` (dict): Dictionary containing datasets for submissions with `x`, `y`, and `z` coordinates.
  - `output_file` (str): Path to save the generated figure.
  - `title_suffix` (str): Suffix for the plot title.

**plot_submissions_xz(self, datasets_sub, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates scatter plots for XZ coordinates of submissions, adjusting subplot size based on the number of submissions.

.. code-block:: python

    sky_map.plot_submissions_xz(datasets_sub, "output_submissions_xz.png", "Submissions")

- **Parameters**:  
  - `datasets_sub` (dict): Dictionary containing datasets for submissions with `x`, `z`, and `y` coordinates.
  - `output_file` (str): Path to save the generated figure.
  - `title_suffix` (str): Suffix for the plot title.

**plot_submissions_yz(self, datasets_sub, output_file, title_suffix)**
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Generates scatter plots for YZ coordinates of submissions, adjusting subplot size based on the number of submissions.

.. code-block:: python

    sky_map.plot_submissions_yz(datasets_sub, "output_submissions_yz.png", "Submissions")

- **Parameters**:  
  - `datasets_sub` (dict): Dictionary containing datasets for submissions with `y`, `z`, and `x` coordinates.
  - `output_file` (str): Path to save the generated figure.
  - `title_suffix` (str): Suffix for the plot title.

----------------------------------------------------------------------------------------------------------------------------------------
------------------------------------------------------------------------------------------------------------------------------------

