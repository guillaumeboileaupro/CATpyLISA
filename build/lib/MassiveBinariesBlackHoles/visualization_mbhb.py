import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Ellipse
import pandas as pd
import h5py
import warnings
from astropy.constants import G, c, M_sun
from numpy import pi
import lisaconstants as constants
import ldc.io.hdf5 as hdfio
from mbhb_evaluation import MBHBEval

warnings.filterwarnings("ignore", category=UserWarning, module="matplotlib.mathtext")
mpl.rcParams.update({'font.size': 16})
mpl.rcParams["axes.grid"] = True
mpl.rcParams["figure.figsize"] = (12, 7)

class VisualizationMBHB:
    """
    A class to handle visualization and data manipulation for MBHB datasets.

    Attributes:
        workdir (str): Working directory for data files.
        src_apc_data (str): Path to APC data source.
        sangria_file (str): Path to the Sangria data file.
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
    def __init__(self, workdir, src_apc_data, sangria_file):
        self.c = constants.c
        self.G = constants.G
        self.Msun = constants.M_sun
        self.pc = 3.086e16
        self.L = 2.5e9
        self.Tobs = 365.25 * 24 * 3600
        self.workdir = workdir
        self.src_apc_data = src_apc_data
        self.sangria_file = sangria_file

        self.keys = {
            "APC": ['Mass1', 'Mass2', 'ProjectedSpin1', 'ProjectedSpin2', 'CoalescenceTime', 'Distance', 'Inclination', 'EclipticLatitude', 'EclipticLongitude', 'Polarization', 'PhaseAtCoalescence'],
            "USA": ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'Barycenter Merge Time', 'Luminosity Distance', 'cos inclination', 'Ecliptic Latitude', 'Ecliptic Longitude', 'Polarization', 'Merger Phase'],
            "EREBOR": ['m1', 'm2', 'a1', 'a2', 't_ref', 'dL', 'inclination', 'beta', 'lambda', 'psi', 'phi_ref'],
            "GEE": ['mass_1', 'mass_2', 'spin_1', 'spin_2', 'coalescence_time', 'luminosity_distance', 'cos_inclination', 'ecliptic_latitude', 'ecliptic_longitude', 'polarization', 'merger_phase']
        }

        self._load_datasets()
        self._load_sangria_data()

    def _load_datasets(self):
        """
        Loads datasets for different teams.

        Initializes MBHB evaluation objects and assigns their submission catalogs
        to respective attributes for further processing.
        """
        self.mbhb_apc = MBHBEval('apc-l2it', os.path.join(self.workdir, self.src_apc_data), submitted_noise=True)
        self.Data_APC = self.mbhb_apc.sub_cat
        self.mbhb_usa = MBHBEval('msfc-montana', self.workdir, submitted_noise=True)
        self.Data_USA = self.mbhb_usa.sub_cat
        self.mbhb_erebor = MBHBEval('erebor', self.workdir, submitted_noise=True)
        self.Data_EREBOR = self.mbhb_erebor.sub_cat
        self.mbhb_gee = MBHBEval('Gee-moo', self.workdir, submitted_noise=True)
        self.Data_GEE = self.mbhb_gee.sub_cat

    def _load_sangria_data(self):
        """
        Loads Sangria data and prepares related datasets.

        Reads TDI (Time-Delay Interferometry) data and MBHB injection catalogs.
        """
        self.sangria_fn = self.sangria_file
        self.tdi_ts = TDI.load(self.sangria_fn, name="obs/tdi")
        self.dt = self.tdi_ts["X"].attrs["dt"]
        self.tdi_fs = TDI(dict([(k, self.tdi_ts[k].ts.fft(win=window)) for k in ["X", "Y", "Z"]]))
        self.mbhb, self.units = hdfio.load_array(self.sangria_fn, name="sky/mbhb/cat")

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
        if team == "APC":
            inj_cat = self.mbhb_apc.inj_cat
            sub_cat = self.mbhb_apc.sub_cat
            data_cat = self.Data_APC
            keys = {
                "inj": ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime',
                         'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude',
                         'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence'],
                "post": ['Mass1', 'Mass2', 'ProjectedSpin1', 'ProjectedSpin2', 'CoalescenceTime',
                          'Distance', 'Inclination', 'EclipticLatitude', 'EclipticLongitude',
                          'Polarization', 'PhaseAtCoalescence']
            }
            conversions = [1, 1, 1, 1, 1, 1e-3, 1, 1, 1, 1, 1]
            sort_key = 'CoalescenceTime'
        elif team == "USA":
            inj_cat = self.mbhb_usa.inj_cat
            sub_cat = self.mbhb_usa.sub_cat
            data_cat = self.Data_USA
            keys = {
                "inj": ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime',
                         'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude',
                         'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence'],
                "post": ['Mass 1', 'Mass 2', 'Spin 1', 'Spin 2', 'Barycenter Merge Time',
                          'Luminosity Distance', 'cos inclination', 'Ecliptic Latitude',
                          'Ecliptic Longitude', 'Polarization', 'Merger Phase']
            }
            conversions = [1, 1, 1, 1, 1, 1e-3, 1, 1, 1, 1, 1]
            sort_key = 'Barycenter Merge Time'
        elif team == "EREBOR":
            inj_cat = self.mbhb_erebor.inj_cat
            sub_cat = self.mbhb_erebor.sub_cat
            data_cat = self.Data_EREBOR
            keys = {
                "inj": ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime',
                         'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude',
                         'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence'],
                "post": ['m1', 'm2', 'a1', 'a2', 't_ref', 'dL', 'inclination',
                          'beta', 'lambda', 'psi', 'phi_ref']
            }
            conversions = [1, 1, 1, 1, 1, 1 / (3.086e16 * 1e9), 1, 1, 1, 1, 1]
            sort_key = 't_ref'
        elif team == "GEE":
            inj_cat = self.mbhb_gee.inj_cat
            sub_cat = self.mbhb_gee.sub_cat
            data_cat = self.Data_GEE
            keys = {
                "inj": ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime',
                         'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude',
                         'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence'],
                "post": ['mass_1', 'mass_2', 'spin_1', 'spin_2', 'coalescence_time',
                          'luminosity_distance', 'cos_inclination', 'ecliptic_latitude',
                          'ecliptic_longitude', 'polarization', 'merger_phase']
            }
            conversions = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
            sort_key = 'coalescence_time'
        else:
            raise ValueError(f"Team {team} is not recognized.")

        sorted_inj = inj_cat.sort_values(by=sort_key).reset_index(drop=True)
        sorted_cat = sub_cat.sort_values(by=sort_key).reset_index(drop=True)
        sorted_data = data_cat.sort_values(by=sort_key).reset_index(drop=True)

        sorted_indices = sub_cat.sort_values(by=sort_key).index.tolist()
        sorted_inj = sorted_inj.reindex(sorted_indices).reset_index(drop=True)
        sorted_cat = sorted_cat.reindex(sorted_indices).reset_index(drop=True)
        sorted_data = sorted_data.reindex(sorted_indices).reset_index(drop=True)

        new_indices = [sorted_indices.index(i) for i in range(min(15, len(sorted_indices)))]

        mass1 = sorted_data[keys['post'][0]]
        mass2 = sorted_data[keys['post'][1]]
        spin1 = sorted_data[keys['post'][2]]
        spin2 = sorted_data[keys['post'][3]]
        polar_angle_spin1 = sorted_data[keys['post'][9]]
        polar_angle_spin2 = sorted_data[keys['post'][10]]

        xi1 = spin1 * np.cos(polar_angle_spin1)
        xi2 = spin2 * np.cos(polar_angle_spin2)
        mc = ((mass1 * mass2) ** (3 / 5)) / (mass1 + mass2) ** (1 / 5)

        index_post_cat = sub_cat.sort_values(by=sort_key).index.tolist()
        new_index = [index_post_cat.index(i) for i in range(min(15, len(index_post_cat)))]

        derived_values = {
            "Xi1": xi1,
            "Xi2": xi2,
            "Mc": mc
        }

        return sorted_inj, sorted_cat, sorted_data, conversions, new_indices, new_index, keys, derived_values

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
        mc = derived_values["Mc"]
        plt.figure()
        plt.hist(mc, bins=30, alpha=0.7, label=f"Chirp Mass - {team}")
        plt.xlabel("Chirp Mass (M_sun)")
        plt.ylabel("Frequency")
        plt.legend()
        plt.title(f"Chirp Mass Distribution for {team}")
        plt.show()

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
        xi1 = derived_values["Xi1"]
        xi2 = derived_values["Xi2"]
        plt.figure()
        plt.scatter(xi1, xi2, alpha=0.5, label=f"Spin Projection - {team}")
        plt.xlabel("Xi1")
        plt.ylabel("Xi2")
        plt.legend()
        plt.title(f"Spin Projections for {team}")
        plt.grid(True)
        plt.show()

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
        mass_ratio = derived_values["Xi1"] / derived_values["Xi2"]
        spin1 = derived_values["Xi1"]
        plt.figure()
        plt.scatter(mass_ratio, spin1, alpha=0.5, label=f"Mass Ratio vs Spin - {team}")
        plt.xlabel("Mass Ratio")
        plt.ylabel("Spin 1")
        plt.legend()
        plt.title(f"Mass Ratio vs Spin Projections for {team}")
        plt.grid(True)
        plt.show()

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
        mass1 = sorted_data[keys['post'][0]]
        mass2 = sorted_data[keys['post'][1]]

        plt.figure()
        plt.hist(mass1, bins=30, alpha=0.7, label=f"Mass 1 - {team}")
        plt.hist(mass2, bins=30, alpha=0.7, label=f"Mass 2 - {team}")
        plt.xlabel("Mass (M_sun)")
        plt.ylabel("Frequency")
        plt.legend()
        plt.title(f"Mass Distributions for {team}")
        plt.show()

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
        ecliptic_lat = sorted_data[keys['post'][7]]
        ecliptic_long = sorted_data[keys['post'][8]]

        plt.figure()
        plt.scatter(ecliptic_long, ecliptic_lat, alpha=0.5, label=f"Sky Positions - {team}")
        plt.xlabel("Ecliptic Longitude")
        plt.ylabel("Ecliptic Latitude")
        plt.legend()
        plt.title(f"Sky Positions for {team}")
        plt.grid(True)
        plt.show()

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
        plt.figure()
        for lat, long, err in zip(ecliptic_lat, ecliptic_long, errors):
            ellipse = Ellipse((long, lat), width=err, height=err / 2, alpha=0.3)
            plt.gca().add_patch(ellipse)
        plt.scatter(ecliptic_long, ecliptic_lat, alpha=0.5, label=f"Sky Ellipses - {team}")
        plt.xlabel("Ecliptic Longitude")
        plt.ylabel("Ecliptic Latitude")
        plt.legend()
        plt.title(f"Sky Localization Ellipses for {team}")
        plt.grid(True)
        plt.show()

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
        """
        plt.figure()
        for team in team_list:
            plt.hist(data_dict[team][key], bins=30, alpha=0.5, label=f"{team}")
        plt.xlabel(key)
        plt.ylabel("Frequency")
        plt.legend()
        plt.title(f"Cross-Submission Comparison of {key}")
        plt.show()

if __name__ == "__main__":
    """
    Main function to generate plots for MBHB data visualizations.
    Iterates over teams, processes their data, and generates plots.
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

