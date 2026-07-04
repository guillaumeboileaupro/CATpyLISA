VisualizationMBHB Module
========================

This module provides tools for visualizing and analyzing Massive Black Hole Binaries (MBHB) data. It includes classes and functions for data manipulation, visualization, and cross-team comparison.

Classes
-------

VisualizationMBHB
~~~~~~~~~~~~~~~~~

.. code-block:: python

    class VisualizationMBHB:
        """
        A class to handle visualization and data manipulation for MBHB datasets.

        Attributes
        ----------
        workdir : str
            Working directory for data files.
        src_apc_data : str
            Path to APC data source.
        sangria_file : str
            Path to the Sangria data file.
        """
        
**Methods:**

.. contents::

    __init__
    _load_datasets
    _load_sangria_data
    get_data
    plot_chirp_mass
    plot_spin_projection
    plot_mass_ratio_vs_spin
    plot_mass_distributions
    plot_sky_position
    generate_ellipses
    plot_cross_submissions

---

Method Details
--------------

__init__
~~~~~~~~

.. code-block:: python

    def __init__(self, workdir, src_apc_data, sangria_file):
        """
        Initializes the VisualizationMBHB class.

        Parameters
        ----------
        workdir : str
            Working directory path.
        src_apc_data : str
            Path to the APC data sources.
        sangria_file : str
            Path to the Sangria data file.
        """
        
---

_load_datasets
~~~~~~~~~~~~~~

.. code-block:: python

    def _load_datasets(self):
        """
        Loads datasets for different teams.

        Initializes MBHB evaluation objects and assigns their submission catalogs
        to respective attributes for further processing.
        """
        
---

_load_sangria_data
~~~~~~~~~~~~~~~~~~

.. code-block:: python

    def _load_sangria_data(self):
        """
        Loads Sangria data and prepares related datasets.

        Reads TDI (Time-Delay Interferometry) data and MBHB injection catalogs.
        """
        
---

get_data
~~~~~~~~

.. code-block:: python

    def get_data(self, team):
        """
        Retrieves and processes data for a specific team.

        Parameters
        ----------
        team : str
            The team identifier ("APC", "USA", "EREBOR", or "GEE").

        Returns
        -------
        tuple
            Processed data including sorted catalogs, conversions, indices, and derived values.
        """
        
---

plot_chirp_mass
~~~~~~~~~~~~~~~

.. code-block:: python

    def plot_chirp_mass(self, derived_values, team):
        """
        Plots the chirp mass distribution for a given team's data.

        Parameters
        ----------
        derived_values : dict
            Derived values including chirp mass.
        team : str
            Team identifier.
        """
        
---

plot_spin_projection
~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

    def plot_spin_projection(self, derived_values, team):
        """
        Plots spin projections Xi1 and Xi2 for a given team's data.

        Parameters
        ----------
        derived_values : dict
            Derived values including spin projections.
        team : str
            Team identifier.
        """
        
---

plot_mass_ratio_vs_spin
~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

    def plot_mass_ratio_vs_spin(self, derived_values, team):
        """
        Plots mass ratio versus spin projections for a given team's data.

        Parameters
        ----------
        derived_values : dict
            Derived values including mass ratio and spin projections.
        team : str
            Team identifier.
        """
        
---

plot_mass_distributions
~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

    def plot_mass_distributions(self, sorted_data, keys, team):
        """
        Plots distributions of component masses for a team's data.

        Parameters
        ----------
        sorted_data : DataFrame
            The sorted dataset for the team.
        keys : dict
            Keys for accessing dataset attributes.
        team : str
            Team identifier.
        """
        
---

plot_sky_position
~~~~~~~~~~~~~~~~~

.. code-block:: python

    def plot_sky_position(self, sorted_data, keys, team):
        """
        Plots sky positions (ecliptic latitude and longitude) of events.

        Parameters
        ----------
        sorted_data : DataFrame
            Sorted dataset for the team.
        keys : dict
            Keys for accessing dataset attributes.
        team : str
            Team identifier.
        """
        
---

generate_ellipses
~~~~~~~~~~~~~~~~~

.. code-block:: python

    def generate_ellipses(self, ecliptic_lat, ecliptic_long, errors, team):
        """
        Generates uncertainty ellipses for sky localization.

        Parameters
        ----------
        ecliptic_lat : array
            Ecliptic latitude values.
        ecliptic_long : array
            Ecliptic longitude values.
        errors : array
            Error values for uncertainty ellipses.
        team : str
            Team identifier.
        """
        
---

plot_cross_submissions
~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

    def plot_cross_submissions(self, data_dict, key, team_list):
        """
        Compares a specific parameter across multiple team submissions.

        Parameters
        ----------
        data_dict : dict
            Data dictionary containing team-specific datasets.
        key : str
            Parameter to compare.
        team_list : list
            List of team identifiers for the comparison.

        Example
        -------
        >>> viz.plot_cross_submissions(data_dict, "Mass1", ["APC", "USA"])
        """
        
---

__main__
~~~~~~~~

.. code-block:: python

    if __name__ == "__main__":
        """
        Executes the main script for visualizing MBHB datasets.

        Configures paths, initializes the `VisualizationMBHB` class, and generates plots
        for all participating teams.

        Example
        -------
        To run:
        ```
        python visualization_mbhb.py
        ```
        """
        workdir = "/home/gboileau/Documents/Postdoc/Data"
        src_apc_data = "APC_L2IT_noise_MBHBs/Noise_MBHBs"
        sangria_file = "/home/gboileau/Documents/Postdoc/Data/LDC2_sangria_training_v2.h5"
        output_dir = "/home/gboileau/Documents/Postdoc/Data/Figures"

        viz = VisualizationMBHB(workdir, src_apc_data, sangria_file)

        teams = ["APC", "USA", "EREBOR", "GEE"]
        data_dict = {}

        for team in teams:
            sorted_inj, sorted_cat, sorted_data, conversions, new_indices, new_index, keys, derived_values = viz.get_data(team)
            data_dict[team] = {"data": sorted_data, "keys": keys, "derived": derived_values}

            viz.plot_mass_distributions(sorted_data, keys, team)
            viz.plot_sky_position(sorted_data, keys, team)
            viz.plot_chirp_mass(derived_values, team)
            viz.plot_spin_projection(derived_values, team)
            viz.plot_mass_ratio_vs_spin(derived_values, team)

        all_parameters = [
            "Mass1", "Mass2", "ChirpMass", "ProjectedSpin1", "ProjectedSpin2",
            "Spin1", "Spin2", "Distance", "EclipticLatitude", "EclipticLongitude",
            "Inclination", "CoalescenceTime"
        ]

        for key in all_parameters:
            for team in teams:
                if key in data_dict[team]["data"].columns:
                    viz.plot_cross_submissions(data_dict, key, teams)

        print(f"All plots have been generated and saved to: {output_dir}")
        

