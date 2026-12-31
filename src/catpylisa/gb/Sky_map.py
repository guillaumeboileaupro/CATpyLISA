import pandas as pd
import h5py
import numpy as np
from astropy.coordinates import SkyCoord, get_sun, Galactocentric
from astropy.time import Time
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import astropy.units as u
from .gbeval import GBEval
from .compute_overlap_statistics import OverlapEvaluator
from astropy.constants import G, c, M_sun
import os 
import yaml 

from ._sangria_hdf5 import read_source_vector
from ..config import legacy_config_file
CONFIG_FILE = str(legacy_config_file())  # same file as before the src/ move: <project root>/config.yaml
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

c = c.value
G = G.value
Msun = M_sun.value

team_mapping = {
    "APC": "apc-l2it",
    "USA": "msfc-montana",
    "ETH": "eth",
    "AEI": "erebor",
    "GEE": "Gee-moo"
}

def get_full_name(abbreviation):
    """
    Retrieve the full submission name given its 3-letter abbreviation.

    Parameters
    ----------
    abbreviation : str
        Abbreviation of the team (e.g., "APC", "USA").

    Returns
    -------
    str
        Full submission name (e.g., "apc-l2it") if the abbreviation exists;
        otherwise, returns "Unknown Team".
    """
    return team_mapping.get(abbreviation, "Unknown Team")
    
class SkyMap:
    def __init__(self, team_name, workdir, submitted_noise=True, close = True):
        """
        Initializes the SkyMap for a specific team.

        Parameters
        ----------
        team_name : str
            Name of the team.
        workdir : str
            Path to the working directory.
        submitted_noise : bool, optional
            Whether to use the team's submitted noise model (default is True).
        """
        self.team_name = team_name
        self.workdir = workdir
        self.close = close
        self.gb_eval = GBEval(team_name, workdir, submitted_noise=submitted_noise)
        self.gb_eval.load_from_workspace()
        self.sun_coords = self.calculate_sun_position()
        self.colors = self.get_submission_colors()
        self.inj_colors = self.get_injection_colors()
        
    def calculate_sun_position(self):
        """
        Computes the current galactocentric position of the Sun.

        Returns
        -------
        dict
            Dictionary containing X, Y, Z coordinates in kpc.
        """
        time_now = Time.now()
        sun_coords = get_sun(time_now).transform_to(Galactocentric())
        return {
            'x': -sun_coords.cartesian.x.to(u.parsec).value/1e3,
            'y': -sun_coords.cartesian.y.to(u.parsec).value/1e3,
            'z': -sun_coords.cartesian.z.to(u.parsec).value/1e3,
        }

    def get_submission_colors(self):
        """
        Retrieve the colors associated with each submission using predefined mapping.

        Returns
        -------
        dict
            Dictionary where keys are full submission names and values are their associated colors.
        """
        abbreviations = ["APC", "USA", "ETH", "AEI", "GEE"]
        return {get_full_name(abbr): OverlapEvaluator.get_team_color(abbr) for abbr in abbreviations}

    def get_injection_colors(self):
        """
        Retrieve the colors associated with each injection using predefined mapping.

        Returns
        -------
        dict
            Dictionary where keys are full injection type names and values are their associated colors.
        """
        return {
            'VGB': '#800080',
            'IGB': '#A52A2A',
            'DGB': '#808080'
        }

    def load_injection_data(self):
        """
        Loads the injection data from various sources and calculates the Galactic coordinates for both the injections and full injections.
        The data is processed from CSV files and converted to galactic coordinates using the ecliptic_to_galactic function.

        This function retrieves the following:
        - The injection data for the VGB, IGB, and DGB teams (standard injections).
        - The full injection data for the IGB team.
        - The data from the DGB catalog in a specific HDF5 file.

        Returns
        -------
        tuple
            A tuple containing:
            - datasets_sub : dict
                Datasets for the team submissions (APC, USA, ETH, AEI).
            - datasets_inj : dict
                Datasets for the standard injections (VGB, IGB, DGB).
            - datasets_injfull : dict
                Datasets for the full injections (VGB, IGB, DGB).
        """
        dfVGB = pd.read_csv(self.workdir + '/DATA_error_from_posterior/VGB_full.csv')
        McVGB = self.Mc(dfVGB.Frequency, abs(dfVGB.fdot))
        DlVGB = self.Dl(McVGB, dfVGB.Frequency, dfVGB.Amplitude)
        xVGB, yVGB, zVGB = self.ecliptic_to_galactic(dfVGB.lon, dfVGB.lat, DlVGB)

        """
        dfIGB = pd.read_csv(self.workdir + '/DATA_error_from_posterior/IGB_SNR_reduce.csv')
        McIGB = self.Mc(dfIGB.Frequency, abs(dfIGB.fdot))
        DlIGB = self.Dl(McIGB, dfIGB.Frequency, dfIGB.Amplitude)
        xIGB, yIGB, zIGB = self.ecliptic_to_galactic(dfIGB.lon, dfIGB.lat, DlIGB)

        dfDGB = pd.read_csv(self.workdir + '/DATA_error_from_posterior/DGB_SNR_reduce.csv')
        McDGB = self.Mc(dfDGB.Frequency, abs(dfDGB.fdot))
        DlDGB = self.Dl(McDGB, dfDGB.Frequency, dfDGB.Amplitude)
        xDGB, yDGB, zDGB = self.ecliptic_to_galactic(dfDGB.lon, dfDGB.lat, DlDGB)
        """
        dfIGBfull = pd.read_csv(self.workdir + '/DATA_error_from_posterior/IGB_full.csv')
        McIGBfull = self.Mc(dfIGBfull.Frequency, abs(dfIGBfull.fdot))
        DlIGBfull = self.Dl(McIGBfull, dfIGBfull.Frequency, dfIGBfull.Amplitude)
        xIGBfull, yIGBfull, zIGBfull = self.ecliptic_to_galactic(dfIGBfull.lon.values, dfIGBfull.lat.values, DlIGBfull.values)

        sangria_fn = self.workdir + '/LDC2_sangria_training_v2.h5'
        with h5py.File(sangria_fn, 'r') as sangria_f5:
            cat_dgb = sangria_f5['sky/dgb/cat/']

            Amp_dgb = read_source_vector(cat_dgb['Amplitude'])
            Fre_dgb = read_source_vector(cat_dgb['Frequency'])
            Fdo_dgb = read_source_vector(cat_dgb['FrequencyDerivative'])
            Lat_dgb = read_source_vector(cat_dgb['EclipticLatitude'])
            Lon_dgb = read_source_vector(cat_dgb['EclipticLongitude'])

        McDGBfull = self.Mc(Fre_dgb, abs(Fdo_dgb))
        DlDGBfull = self.Dl(McDGBfull, Fre_dgb, Amp_dgb)
        xDGBfull, yDGBfull, zDGBfull = self.ecliptic_to_galactic(Lon_dgb, Lat_dgb, DlDGBfull)

        datasets_injfull = {
            'VGB': (xVGB, yVGB, zVGB),
            'IGB': (xIGBfull, yIGBfull, zIGBfull),
            'DGB': (xDGBfull, yDGBfull, zDGBfull)
        }

        return datasets_injfull

    def process_submission(self, submission_name):
        """
        Processes the data for a specific submission and includes both submissions and injections.

        Parameters
        ----------
        submission_name : str
            Name of the submission.

        Returns
        -------
        dict
            Contains:
            - 'submissions': Galactic cartesian coordinates (X, Y, Z) for submissions.
            - 'injections': Galactic cartesian coordinates (X, Y, Z) for standard injections.
        """
        catalog = self.gb_eval.sub_cat
        frequency = np.array([src['Frequency'] for src in catalog])
        fdot = np.array([src['FrequencyDerivative'] for src in catalog])
        amplitude = np.array([src['Amplitude'] for src in catalog])
        lon = np.array([src['EclipticLongitude'] for src in catalog])
        lat = np.array([src['EclipticLatitude'] for src in catalog])

        mc_values = self.Mc(frequency, abs(fdot))
        dl_values = self.Dl(mc_values, frequency, amplitude)
        galactic_coords_sub = self.ecliptic_to_galactic(lon, lat, dl_values)

        inj_catalog = self.gb_eval.inj_cat
        lon_inj = np.array([src['EclipticLongitude'] for src in inj_catalog])
        lat_inj = np.array([src['EclipticLatitude'] for src in inj_catalog])
        frequency_inj = np.array([src['Frequency'] for src in inj_catalog])
        fdot_inj = np.array([src['FrequencyDerivative'] for src in inj_catalog])
        amplitude_inj = np.array([src['Amplitude'] for src in inj_catalog])

        mc_inj = self.Mc(frequency_inj, abs(fdot_inj))
        dl_inj = self.Dl(mc_inj, frequency_inj, amplitude_inj)
        galactic_coords_inj = self.ecliptic_to_galactic(lon_inj, lat_inj, dl_inj)

        return {
            'submissions': galactic_coords_sub,
            'injections': galactic_coords_inj,
        }

    def ecliptic_to_galactic(self, ecl_lon_rad, ecl_lat_rad, distance_m):
        """
        Converts ecliptic coordinates to galactic cartesian coordinates.

        Parameters
        ----------
        ecl_lon_rad : numpy.ndarray
            Longitude in radians (in ecliptic coordinates).
        ecl_lat_rad : numpy.ndarray
            Latitude in radians (in ecliptic coordinates).
        distance_m : numpy.ndarray
            Distance in meters.

        Returns
        -------
        tuple
            Galactic X, Y, Z coordinates in kiloparsecs (kpc).
        """
        
        ecl_coords = SkyCoord(lon=ecl_lon_rad * u.rad, lat=ecl_lat_rad * u.rad, distance=distance_m * u.m,
                              frame='barycentrictrueecliptic', obstime='J2000')
        equ_coords = ecl_coords.icrs
        
        galactic_coords = equ_coords.galactic

        x_galactic = galactic_coords.cartesian.x.to(u.parsec).value / 1e3
        y_galactic = galactic_coords.cartesian.y.to(u.parsec).value / 1e3
        z_galactic = galactic_coords.cartesian.z.to(u.parsec).value / 1e3

        return x_galactic, y_galactic, z_galactic
    def Mc(self, f, fdot):
        """
        Calculates the chirp mass.

        Parameters
        ----------
        f : numpy.ndarray
            Frequency.
        fdot : numpy.ndarray
            Derivative of the frequency.

        Returns
        -------
        numpy.ndarray
            Chirp mass in kg.
        """
        return (c**3 / G) * (5 / (96 * np.pi**(8/3)) * f**(-11/3) * fdot)**(3/5)


    def Dl(self, Mc, f, A):
        """
        Calculates the luminosity distance.

        Parameters
        ----------
        Mc : numpy.ndarray
            Chirp mass.
        f : numpy.ndarray
            Frequency.
        A : numpy.ndarray
            Amplitude.

        Returns
        -------
        numpy.ndarray
            Luminosity distance in meters.
        """
        return 2 * (G * Mc)**(5/3) * (np.pi * f)**(2/3) / (A * c**4)

    def plot_xy_scatter(self, datasets, output_file, title_suffix):
        """
        Generates XY scatter plots with the predefined colors for each team.

        Parameters
        ----------
        datasets : dict
            Dictionary containing datasets to plot, with team names as keys.
        output_file : str
            Path to save the generated plot.
        title_suffix : str
            Suffix for the plot titles.
        """
        fig, axs = plt.subplots(2, 2, figsize=(18, 12))
        axs = axs.flatten()

        for i, (name, coords) in enumerate(datasets.items()):
            x, y, z = coords
            ax = axs[i]
            ax.scatter(x, y, marker='x', s=50, c=self.colors[name], label=name)
            ax.scatter(self.sun_coords['x'], self.sun_coords['y'], color='black', label='Sun')
            ax.set_xlabel('X [kpc]')
            ax.set_ylabel('Y [kpc]')
            ax.set_title(f'Position XY - {name} {title_suffix}')
            ax.legend()

        plt.tight_layout()
        plt.savefig(output_file)
        if self.close: plt.close()

    def plot_xz_scatter(self, datasets, output_file, title_suffix):
        """
        Generates XZ scatter plots with the predefined colors for each team.

        Parameters
        ----------
        datasets : dict
            Dictionary containing datasets to plot, with team names as keys.
        output_file : str
            Path to save the generated plot.
        title_suffix : str
            Suffix for the plot titles.
        """
        fig, axs = plt.subplots(2, 2, figsize=(18, 12))
        axs = axs.flatten()

        for i, (name, coords) in enumerate(datasets.items()):
            x, y, z = coords
            ax = axs[i]
            ax.scatter(x, z, marker='x', s=50, c=self.colors[name], label=name)
            ax.scatter(self.sun_coords['x'], self.sun_coords['z'], color='black', label='Sun')
            ax.set_xlabel('X [kpc]')
            ax.set_ylabel('Z [kpc]')
            ax.set_title(f'Position XZ - {name} {title_suffix}')
            ax.legend()

        plt.tight_layout()
        plt.savefig(output_file)
        if self.close: plt.close()

    def plot_yz_scatter(self, datasets, output_file, title_suffix):
        """
        Generates YZ scatter plots with the predefined colors for each team.

        Parameters
        ----------
        datasets : dict
            Dictionary containing datasets to plot, with team names as keys.
        output_file : str
            Path to save the generated plot.
        title_suffix : str
            Suffix for the plot titles.
        """
        fig, axs = plt.subplots(2, 2, figsize=(18, 12))
        axs = axs.flatten()

        for i, (name, coords) in enumerate(datasets.items()):
            x, y, z = coords
            ax = axs[i]
            ax.scatter(y, z, marker='x', s=50, c=self.colors[name], label=name)
            ax.scatter(self.sun_coords['y'], self.sun_coords['z'], color='black', label='Sun')
            ax.set_xlabel('Y [kpc]')
            ax.set_ylabel('Z [kpc]')
            ax.set_title(f'Position YZ - {name} {title_suffix}')
            ax.legend()

        plt.tight_layout()
        plt.savefig(output_file)
        if self.close: plt.close()

    def plot_xy_histograms(self, datasets, output_file_prefix):
        """
        Generates histogram plots for XY coordinates.

        Parameters
        ----------
        datasets : dict
            Dictionary containing datasets with X, Y, Z coordinates. Keys are team names.
        output_file_prefix : str
            Prefix for saving the histogram figures.

        Returns
        -------
        None
            Saves the generated histograms to files with the given prefix.
        """
        num_datasets = len(datasets)
        nrows = (num_datasets + 1) // 2  
        ncols = 2 if num_datasets > 1 else 1

        for plot_type in ['histogram', 'histogram_logcolorbar']:
            fig, axs = plt.subplots(nrows, ncols, figsize=(18, 12))
            axs = axs.flatten()

            for i, (name, coords) in enumerate(datasets.items()):
                x, y, z = coords
                ax = axs[i]
                H, xedges, yedges = np.histogram2d(x, y, bins=100, range=[[-20, 20], [-20, 20]])

                if plot_type == 'histogram':
                    im = ax.imshow(H.T, origin='lower', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]],
                                   aspect='auto', cmap='viridis')
                    cbar_label = 'Counts'
                elif plot_type == 'histogram_logcolorbar':
                    im = ax.imshow(H.T, origin='lower', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]],
                                   aspect='auto', cmap='viridis', norm=LogNorm())
                    cbar_label = 'Counts (log scale)'

                cbar = fig.colorbar(im, ax=ax)
                cbar.set_label(cbar_label)

                ax.set_xlabel('X [kpc]')
                ax.set_ylabel('Y [kpc]')
                ax.set_title(name)

                ax.scatter(self.sun_coords['x'], self.sun_coords['y'], c='red', label='Sun', marker='*', s=100)
                ax.legend()

            plt.tight_layout(rect=[0, 0.03, 1, 0.95])

            if plot_type == 'histogram':
                plt.savefig(f'{output_file_prefix}_histogram.png')
            elif plot_type == 'histogram_logcolorbar':
                plt.savefig(f'{output_file_prefix}_histogram_logcolorbar.png')

            if self.close: plt.close()

    def plot_xz_histograms(self, datasets, output_file_prefix):
        """
        Generates histogram plots for XZ coordinates.

        Parameters
        ----------
        datasets : dict
            Dictionary containing datasets with X, Y, Z coordinates. Keys are team names.
        output_file_prefix : str
            Prefix for saving the histogram figures.

        Returns
        -------
        None
            Saves the generated histograms to files with the given prefix.
        """
        num_datasets = len(datasets)
        nrows = (num_datasets + 1) // 2  
        ncols = 2 if num_datasets > 1 else 1

        for plot_type in ['histogram', 'histogram_logcolorbar']:
            fig, axs = plt.subplots(nrows, ncols, figsize=(18, 12))
            axs = axs.flatten()

            for i, (name, coords) in enumerate(datasets.items()):
                x, y, z = coords
                ax = axs[i]
                H, xedges, yedges = np.histogram2d(x, z, bins=100, range=[[-20, 20], [-20, 20]])

                if plot_type == 'histogram':
                    im = ax.imshow(H.T, origin='lower', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]],
                                   aspect='auto', cmap='viridis')
                    cbar_label = 'Counts'
                elif plot_type == 'histogram_logcolorbar':
                    im = ax.imshow(H.T, origin='lower', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]],
                                   aspect='auto', cmap='viridis', norm=LogNorm())
                    cbar_label = 'Counts (log scale)'

                cbar = fig.colorbar(im, ax=ax)
                cbar.set_label(cbar_label)

                ax.set_xlabel('X [kpc]')
                ax.set_ylabel('Z [kpc]')
                ax.set_title(name)

                ax.scatter(self.sun_coords['x'], self.sun_coords['z'], c='red', label='Sun', marker='*', s=100)
                ax.legend()

            plt.tight_layout(rect=[0, 0.03, 1, 0.95])

            if plot_type == 'histogram':
                plt.savefig(f'{output_file_prefix}_histogram.png')
            elif plot_type == 'histogram_logcolorbar':
                plt.savefig(f'{output_file_prefix}_histogram_logcolorbar.png')

            if self.close: plt.close()

    def plot_yz_histograms(self, datasets, output_file_prefix):

        """
        Generates histogram plots for YZ coordinates.

        Parameters
        ----------
        datasets : dict
            Dictionary containing datasets with X, Y, Z coordinates. Keys are team names.
        output_file_prefix : str
            Prefix for saving the histogram figures.

        Returns
        -------
        None
            Saves the generated histograms to files with the given prefix.
        """
        num_datasets = len(datasets)
        nrows = (num_datasets + 1) // 2  
        ncols = 2 if num_datasets > 1 else 1

        for plot_type in ['histogram', 'histogram_logcolorbar']:
            fig, axs = plt.subplots(nrows, ncols, figsize=(18, 12))
            axs = axs.flatten()

            for i, (name, coords) in enumerate(datasets.items()):
                x, y, z = coords
                ax = axs[i]
                H, xedges, yedges = np.histogram2d(x, y, bins=100, range=[[-20, 20], [-20, 20]])

                if plot_type == 'histogram':
                    im = ax.imshow(H.T, origin='lower', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]],
                                   aspect='auto', cmap='viridis')
                    cbar_label = 'Counts'
                elif plot_type == 'histogram_logcolorbar':
                    im = ax.imshow(H.T, origin='lower', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]],
                                   aspect='auto', cmap='viridis', norm=LogNorm())
                    cbar_label = 'Counts (log scale)'

                cbar = fig.colorbar(im, ax=ax)
                cbar.set_label(cbar_label)

                ax.set_xlabel('X [kpc]')
                ax.set_ylabel('Y [kpc]')
                ax.set_title(name)

                ax.scatter(self.sun_coords['x'], self.sun_coords['y'], c='red', label='Sun', marker='*', s=100)
                ax.legend()

            plt.tight_layout(rect=[0, 0.03, 1, 0.95])

            if plot_type == 'histogram':
                plt.savefig(f'{output_file_prefix}_histogram.png')
            elif plot_type == 'histogram_logcolorbar':
                plt.savefig(f'{output_file_prefix}_histogram_logcolorbar.png')

            if self.close: plt.close()
            
    def plot_submissions_xy(self, datasets_sub, output_file, title_suffix):
        """
        Generates scatter plots for XY coordinates of submissions, adjusting subplot size based on the number of submissions.

        Parameters
        ----------
        datasets_sub : dict
            Dictionary containing datasets for submissions with X, Y, Z coordinates.
        output_file : str
            Path to save the generated figure.
        """
        num_submissions = len(datasets_sub)
        ncols = 2
        nrows = (num_submissions + 1) // ncols
        fig, axs = plt.subplots(nrows, ncols, figsize=(18, 12))
        axs = axs.flatten()

        for i, (name, coords) in enumerate(datasets_sub.items()):
            x, y, z = coords
            ax = axs[i]
            ax.scatter(x, y, marker='x', s=50, c=self.colors[name], label=name)
            ax.scatter(self.sun_coords['x'], self.sun_coords['y'], c='black', label='Sun')
            ax.set_xlabel('X [kpc]')
            ax.set_ylabel('Y [kpc]')
            ax.set_title(f'Position XY - {name} {title_suffix}')
            ax.legend()

        for j in range(i + 1, len(axs)):
            fig.delaxes(axs[j])

        plt.tight_layout()
        plt.savefig(output_file)
        if self.close: plt.close()    

    def plot_submissions_xz(self, datasets_sub, output_file, title_suffix):
        """
        Generates scatter plots for XZ coordinates of submissions, adjusting subplot size based on the number of submissions.

        Parameters
        ----------
        datasets_sub : dict
            Dictionary containing datasets for submissions with X, Y, Z coordinates.
        output_file : str
            Path to save the generated figure.
        """
        num_submissions = len(datasets_sub)
        ncols = 2
        nrows = (num_submissions + 1) // ncols
        fig, axs = plt.subplots(nrows, ncols, figsize=(18, 12))
        axs = axs.flatten()

        for i, (name, coords) in enumerate(datasets_sub.items()):
            x, y, z = coords
            ax = axs[i]
            ax.scatter(x, z, marker='x', s=50, c=self.colors[name], label=name)
            ax.scatter(self.sun_coords['x'], self.sun_coords['y'], c='black', label='Sun')
            ax.set_xlabel('X [kpc]')
            ax.set_ylabel('Z [kpc]')
            ax.set_title(f'Position XZ - {name} {title_suffix}')
            ax.legend()

        for j in range(i + 1, len(axs)):
            fig.delaxes(axs[j])

        plt.tight_layout()
        plt.savefig(output_file)
        if self.close: plt.close()  

    def plot_submissions_yz(self, datasets_sub, output_file, title_suffix):
        """
        Generates scatter plots for YZ coordinates of submissions, adjusting subplot size based on the number of submissions.

        Parameters
        ----------
        datasets_sub : dict
            Dictionary containing datasets for submissions with X, Y, Z coordinates.
        output_file : str
            Path to save the generated figure.
        """
        num_submissions = len(datasets_sub)
        ncols = 2
        nrows = (num_submissions + 1) // ncols
        fig, axs = plt.subplots(nrows, ncols, figsize=(18, 12))
        axs = axs.flatten()

        for i, (name, coords) in enumerate(datasets_sub.items()):
            x, y, z = coords
            ax = axs[i]
            ax.scatter(y, z, marker='x', s=50, c=self.colors[name], label=name)
            ax.scatter(self.sun_coords['x'], self.sun_coords['y'], c='black', label='Sun')
            ax.set_xlabel('Y [kpc]')
            ax.set_ylabel('Z [kpc]')
            ax.set_title(f'Position YZ - {name} {title_suffix}')
            ax.legend()

        for j in range(i + 1, len(axs)):
            fig.delaxes(axs[j])

        plt.tight_layout()
        plt.savefig(output_file)
        if self.close: plt.close()  
       
    def plot_injection_xy(self, datasets_inj, output_file, title_suffix):
        """
        Generates a scatter plot for XY coordinates of injection data.

        Parameters
        ----------
        datasets_inj : dict
            Dictionary containing datasets to plot, with injection names as keys.
        output_file : str
            Path to save the generated plot.
        title_suffix : str
            Suffix for the plot titles.
        """
        fig, axs = plt.subplots(1, 3, figsize=(24, 8))
        axs = axs.flatten()

        for i, (name, coords) in enumerate(datasets_inj.items()):
            x, y, z = coords
            color = self.inj_colors[name]
            ax = axs[i]
            
            ax.scatter(x, y, marker='x', s=50, c=color, label=name)  
            ax.set_xlabel('X [kpc]')
            ax.set_ylabel('Y [kpc]')
            ax.set_title(f'Position XY - {name} {title_suffix}')
            ax.legend()

        plt.tight_layout()
        plt.savefig(output_file)
        if self.close: plt.close()
            
    def plot_injection_xz(self, datasets_inj, output_file, title_suffix):
        """
        Generates a scatter plot for XZ coordinates of injection data.

        Parameters
        ----------
        datasets_inj : dict
            Dictionary containing datasets to plot, with injection names as keys.
        output_file : str
            Path to save the generated plot.
        title_suffix : str
            Suffix for the plot titles.
        """
        fig, axs = plt.subplots(1, 3, figsize=(24, 8))
        axs = axs.flatten()

        for i, (name, coords) in enumerate(datasets_inj.items()):
            x, y, z = coords
            color = self.inj_colors[name]
            ax = axs[i]
            
            ax.scatter(x, z, marker='x', s=50, c=color, label=name)  
            ax.set_xlabel('X [kpc]')
            ax.set_ylabel('Z [kpc]')
            ax.set_title(f'Position XZ - {name} {title_suffix}')
            ax.legend()

        plt.tight_layout()
        plt.savefig(output_file)
        if self.close: plt.close()

    def plot_injection_yz(self, datasets_inj, output_file, title_suffix):
        """
        Generates a scatter plot for YZ coordinates of injection data.

        Parameters
        ----------
        datasets_inj : dict
            Dictionary containing datasets to plot, with injection names as keys.
        output_file : str
            Path to save the generated plot.
        title_suffix : str
            Suffix for the plot titles.
        """
        fig, axs = plt.subplots(1, 3, figsize=(24, 8))
        axs = axs.flatten()

        for i, (name, coords) in enumerate(datasets_inj.items()):
            x, y, z = coords
            color = self.inj_colors[name]
            ax = axs[i]
            
            ax.scatter(y, z, marker='x', s=50, c=color, label=name)  
            ax.set_xlabel('Y [kpc]')
            ax.set_ylabel('Z [kpc]')
            ax.set_title(f'Position YZ - {name} {title_suffix}')
            ax.legend()

        plt.tight_layout()
        plt.savefig(output_file)
        if self.close: plt.close()   
        
    def plot_injection_xy_histograms(self, datasets_inj, output_file_prefix):
        """
        Generates histogram plots for XY coordinates for injections.

        Parameters
        ----------
        datasets_inj : dict
            Dictionary containing datasets to plot, with injection names as keys.
        output_file_prefix : str
            Prefix for saving the histogram figures.

        Returns
        -------
        None
            Saves the generated histograms to files with the given prefix.
        """
        for plot_type in ['histogram', 'histogram_logcolorbar']:
            fig, axs = plt.subplots(1, 3, figsize=(24, 8))
            axs = axs.flatten()

            for i, (name, coords) in enumerate(datasets_inj.items()):
                x, y, z = coords  
                H, xedges, yedges = np.histogram2d(x, y, bins=100, range=[[-20, 20], [-20, 20]])

                ax = axs[i]
                if plot_type == 'histogram':
                    im = ax.imshow(H.T, origin='lower', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]], aspect='auto', cmap='viridis')
                    cbar_label = 'Counts'
                elif plot_type == 'histogram_logcolorbar':
                    im = ax.imshow(H.T, origin='lower', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]], aspect='auto', cmap='viridis', norm=LogNorm())
                    cbar_label = 'Counts (log scale)'

                cbar = fig.colorbar(im, ax=ax)
                cbar.set_label(cbar_label)
                ax.set_xlabel('X [kpc]')
                ax.set_ylabel('Y [kpc]')
                ax.set_title(name)
                ax.scatter(self.sun_coords['x'], self.sun_coords['y'], c='red', label='Sun', marker='*', s=100)
                ax.legend()

            plt.tight_layout(rect=[0, 0.03, 1, 0.95])

            if plot_type == 'histogram':
                plt.savefig(f'{output_file_prefix}_histogram.png')
            elif plot_type == 'histogram_logcolorbar':
                plt.savefig(f'{output_file_prefix}_histogram_logcolorbar.png')
            if self.close: plt.close()        
    
    def plot_injection_xz_histograms(self, datasets_inj, output_file_prefix):
        """
        Generates histogram plots for XZ coordinates for injections.

        Parameters
        ----------
        datasets_inj : dict
            Dictionary containing datasets to plot, with injection names as keys.
        output_file_prefix : str
            Prefix for saving the histogram figures.

        Returns
        -------
        None
            Saves the generated histograms to files with the given prefix.
        """
        for plot_type in ['histogram', 'histogram_logcolorbar']:
            fig, axs = plt.subplots(1, 3, figsize=(24, 8))
            axs = axs.flatten()

            for i, (name, coords) in enumerate(datasets_inj.items()):
                x, y, z = coords  
                H, xedges, yedges = np.histogram2d(x, z, bins=100, range=[[-20, 20], [-20, 20]])

                ax = axs[i]
                if plot_type == 'histogram':
                    im = ax.imshow(H.T, origin='lower', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]], aspect='auto', cmap='viridis')
                    cbar_label = 'Counts'
                elif plot_type == 'histogram_logcolorbar':
                    im = ax.imshow(H.T, origin='lower', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]], aspect='auto', cmap='viridis', norm=LogNorm())
                    cbar_label = 'Counts (log scale)'

                cbar = fig.colorbar(im, ax=ax)
                cbar.set_label(cbar_label)
                ax.set_xlabel('X [kpc]')
                ax.set_ylabel('Z [kpc]')
                ax.set_title(name)
                ax.scatter(self.sun_coords['x'], self.sun_coords['z'], c='red', label='Sun', marker='*', s=100)
                ax.legend()

            plt.tight_layout(rect=[0, 0.03, 1, 0.95])

            if plot_type == 'histogram':
                plt.savefig(f'{output_file_prefix}_histogram.png')
            elif plot_type == 'histogram_logcolorbar':
                plt.savefig(f'{output_file_prefix}_histogram_logcolorbar.png')
            if self.close: plt.close()        

    def plot_injection_yz_histograms(self, datasets_inj, output_file_prefix):
        """
        Generates histogram plots for YZ coordinates for injections.

        Parameters
        ----------
        datasets_inj : dict
            Dictionary containing datasets to plot, with injection names as keys.
        output_file_prefix : str
            Prefix for saving the histogram figures.

        Returns
        -------
        None
            Saves the generated histograms to files with the given prefix.
        """
        for plot_type in ['histogram', 'histogram_logcolorbar']:
            fig, axs = plt.subplots(1, 3, figsize=(24, 8))
            axs = axs.flatten()

            for i, (name, coords) in enumerate(datasets_inj.items()):
                x, y, z = coords  
                H, xedges, yedges = np.histogram2d(x, z, bins=100, range=[[-20, 20], [-20, 20]])

                ax = axs[i]
                if plot_type == 'histogram':
                    im = ax.imshow(H.T, origin='lower', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]], aspect='auto', cmap='viridis')
                    cbar_label = 'Counts'
                elif plot_type == 'histogram_logcolorbar':
                    im = ax.imshow(H.T, origin='lower', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]], aspect='auto', cmap='viridis', norm=LogNorm())
                    cbar_label = 'Counts (log scale)'

                cbar = fig.colorbar(im, ax=ax)
                cbar.set_label(cbar_label)
                ax.set_xlabel('Y [kpc]')
                ax.set_ylabel('Z [kpc]')
                ax.set_title(name)
                ax.scatter(self.sun_coords['y'], self.sun_coords['z'], c='red', label='Sun', marker='*', s=100)
                ax.legend()

            plt.tight_layout(rect=[0, 0.03, 1, 0.95])

            if plot_type == 'histogram':
                plt.savefig(f'{output_file_prefix}_histogram.png')
            elif plot_type == 'histogram_logcolorbar':
                plt.savefig(f'{output_file_prefix}_histogram_logcolorbar.png')
            if self.close: plt.close()                                      
