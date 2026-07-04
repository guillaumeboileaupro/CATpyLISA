Generate_sky_map
=================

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

