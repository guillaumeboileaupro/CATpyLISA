import numpy as np
import pandas as pd
from .gbeval import GBEval
import numpy as np
import healpy as hp
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import matplotlib.patches as patches
from matplotlib.colors import Normalize
from tqdm import tqdm
from matplotlib.colors import LogNorm
from astropy.coordinates import SkyCoord
import astropy.units as u
import astropy.coordinates as coord
plt.ion()
import os 
import yaml

from ..config import legacy_config_file
CONFIG_FILE = str(legacy_config_file())  # same file as before the src/ move: <project root>/config.yaml
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

plt.rcParams.update({'font.size': 55})
plt.rcParams['figure.figsize'] = (40, 24)
plt.rcParams['tk.window_focus'] = False
plt.rc('mathtext', fontset='cm')

class MapSky:
    """
    Class to handle the generation and plotting of sky maps with error bars for amplitude and positions.
    """

    def __init__(self, workdir, src_folder, cmap):
        """
        Initialize the MapSky class with global parameters.

        Parameters:
        - workdir: str
            Path to the working directory.
        - src_folder: str
            Path to the folder where figures will be saved.
        - cmap: str
            Name of the colormap to use for visualizations.
        """
        self.workdir = workdir
        self.src_folder = src_folder
        self.cmap = cmap
        
        plt.rcParams.update({"font.size": 55})
        plt.rcParams["figure.figsize"] = (40, 24)
        plt.rcParams["tk.window_focus"] = False
        plt.rc("mathtext", fontset="cm")

    def set_cmap(self, cmap):
        """
        Sets a new value for the moving window size.

        Parameters:
        - cmap (int): New name of the colormap to use for visualizations.
        """
        self.cmap = cmap
        print(f"Cmap updated to {self.cmap}")

    def filter_data(self, amp, ecl_lat, ecl_lat_err, ecl_lon, ecl_lon_err):
        """
        Filter and sort input data based on latitude errors.

        Parameters:
        - amp: array-like
            Amplitude data.
        - ecl_lat: array-like
            Ecliptic latitude data.
        - ecl_lat_err: array-like
            Ecliptic latitude error data.
        - ecl_lon: array-like
            Ecliptic longitude data.
        - ecl_lon_err: array-like
            Ecliptic longitude error data.

        Returns:
        - dict
            Filtered and sorted data.
        """
        sorted_indices = np.argsort(ecl_lat_err)[::-1]
        cut = (np.log10(ecl_lat_err) < 10.) & (np.log10(ecl_lat_err) < 10.)

        return {"amp": amp[sorted_indices][cut],
                "ecl_lat": ecl_lat[sorted_indices][cut],
                "ecl_lat_err": ecl_lat_err[sorted_indices][cut],
                "ecl_lon": ecl_lon[sorted_indices][cut],
                "ecl_lon_err": ecl_lon_err[sorted_indices][cut]}

    def calculate_amplitude(self, Amp, x, y, x_center, y_center, a, b):
        """
        Calculate the amplitude of a point in an elliptical Gaussian distribution.

        Parameters:
        - Amp: float
            Amplitude of the distribution.
        - x: float
            X-coordinate of the point.
        - y: float
            Y-coordinate of the point.
        - x_center: float
            X-coordinate of the ellipse center.
        - y_center: float
            Y-coordinate of the ellipse center.
        - a: float
            Width of the ellipse along the X-axis.
        - b: float
            Width of the ellipse along the Y-axis.

        Returns:
        - float
            The calculated amplitude at the given point.
        """
        longitude = (x_center + (x - np.pi) - np.pi / 2) % (2 * np.pi)
        return Amp * np.exp(-((longitude - x_center) ** 2 / a ** 2 + (y - y_center) ** 2 / b ** 2))

    def ellipse_amplitude(self, Amp, x, y, x_center, y_center, a, b):
        """
        Calculate the amplitude of a point in a standard elliptical distribution.

        Parameters:
        - Amp: float
            Amplitude of the distribution.
        - x: float
            X-coordinate of the point.
        - y: float
            Y-coordinate of the point.
        - x_center: float
            X-coordinate of the ellipse center.
        - y_center: float
            Y-coordinate of the ellipse center.
        - a: float
            Width of the ellipse along the X-axis.
        - b: float
            Width of the ellipse along the Y-axis.

        Returns:
        - float
            The calculated amplitude at the given point.
        """
        return Amp * np.exp(-((x - x_center) ** 2 / a ** 2 + (y - y_center) ** 2 / b ** 2)) 
        
    def convert_ecliptic_to_galactic(self, ecliptic_longitudes_rad, ecliptic_latitudes_rad, ecliptic_lon_errors_rad=None, ecliptic_lat_errors_rad=None):
        """
        Convert ecliptic coordinates to galactic coordinates, optionally propagating errors.

        Parameters:
        - ecliptic_longitudes_rad: list or np.ndarray
            Array of ecliptic longitudes in radians.
        - ecliptic_latitudes_rad: list or np.ndarray
            Array of ecliptic latitudes in radians.
        - ecliptic_lon_errors_rad: list or np.ndarray, optional
            Array of ecliptic longitude errors in radians. Default is None.
        - ecliptic_lat_errors_rad: list or np.ndarray, optional
            Array of ecliptic latitude errors in radians. Default is None.

        Returns:
        - tuple:
            - galactic_longitudes: list
                Galactic longitudes in degrees.
            - galactic_latitudes: list
                Galactic latitudes in degrees.
            - galactic_lon_errors: np.ndarray or None
                Propagated longitude errors in degrees, or None if not provided.
            - galactic_lat_errors: np.ndarray or None
                Propagated latitude errors in degrees, or None if not provided.
        """
        galactic_longitudes = []
        galactic_latitudes = []
        galactic_lon_errors = []
        galactic_lat_errors = []
        if ecliptic_lon_errors_rad is None:
            ecliptic_lon_errors_rad = [None] * len(ecliptic_longitudes_rad)
        if ecliptic_lat_errors_rad is None:
            ecliptic_lat_errors_rad = [None] * len(ecliptic_latitudes_rad)
        for lon_rad, lat_rad, lon_error_rad, lat_error_rad in tqdm(zip(ecliptic_longitudes_rad, ecliptic_latitudes_rad, ecliptic_lon_errors_rad, ecliptic_lat_errors_rad), total=len(ecliptic_longitudes_rad), desc="Converting"):
            ecliptic_coord = SkyCoord(lon=lon_rad * u.radian, lat=lat_rad * u.radian, frame="barycentrictrueecliptic")
            if lon_error_rad is not None and lat_error_rad is not None:
                galactic_coord = ecliptic_coord.transform_to("galactic")
                lon_error = lon_error_rad * u.radian
                lat_error = lat_error_rad * u.radian
                galactic_lon_error = ((galactic_coord.l.rad - ecliptic_coord.lon.rad) / ecliptic_coord.lon.rad) * lon_error
                galactic_lat_error = ((galactic_coord.b.rad - ecliptic_coord.lat.rad) / ecliptic_coord.lat.rad) * lat_error
            else:
                galactic_coord = ecliptic_coord.transform_to("galactic")
                galactic_lon_error = None
                galactic_lat_error = None
            galactic_longitudes.append(galactic_coord.l.degree)
            galactic_latitudes.append(galactic_coord.b.degree)
            galactic_lon_errors.append(galactic_lon_error.to(u.degree) if galactic_lon_error is not None else None)
            galactic_lat_errors.append(galactic_lat_error.to(u.degree) if galactic_lat_error is not None else None)
        if lon_error_rad is not None and lat_error_rad is not None:
            galactic_lon_errors = np.array([galactic_lon_errors[i].value for i in range(len(galactic_lon_errors))])
            galactic_lat_errors = np.array([galactic_lat_errors[i].value for i in range(len(galactic_lat_errors))])
        return galactic_longitudes, galactic_latitudes, galactic_lon_errors, galactic_lat_errors

    def generate_amplitude_map(self, amp, ecl_lat, ecl_lon, ecl_lat_err, ecl_lon_err, file_suffix, close=True):
        """
        Generate and save amplitude maps based on input data.

        Parameters:
        - amp: np.ndarray
            Amplitudes of the sources.
        - ecl_lat: np.ndarray
            Ecliptic latitudes of the sources.
        - ecl_lon: np.ndarray
            Ecliptic longitudes of the sources.
        - ecl_lat_err: np.ndarray
            Errors on the ecliptic latitudes.
        - ecl_lon_err: np.ndarray
            Errors on the ecliptic longitudes.
        - file_suffix: str
            Suffix for the output filename.
        """
        filtered_data = self.filter_data(amp, ecl_lat, ecl_lat_err, ecl_lon, ecl_lon_err)
        amp = abs(filtered_data["amp"])
        ecl_lat = filtered_data["ecl_lat"]
        ecl_lat_err = filtered_data["ecl_lat_err"]
        ecl_lon = filtered_data["ecl_lon"]
        ecl_lon_err = filtered_data["ecl_lon_err"]
        
        alpha = np.linspace(0, 1, len(amp))**1.7
        fig, ax = plt.subplots()
        ax.set_facecolor("black")

        min_amplitude = min(np.log10(amp))
        max_amplitude = max(np.log10(amp))
        norm = Normalize(vmin=min_amplitude, vmax=max_amplitude)

        for i in tqdm(range(len(amp)), desc=f"Map Creation for {file_suffix}", unit="Binary"):
            width = ecl_lon_err[i]
            height = ecl_lat_err[i]
            normalized_amplitude = norm(np.log10(amp[i]))
            color = plt.get_cmap(self.cmap)(normalized_amplitude)

            ellipse = Ellipse(
                xy=(ecl_lon[i], ecl_lat[i]),
                width=width,
                height=height,
                color=color,
                alpha=alpha[i]
            )
            ax.add_patch(ellipse)

        cbar = plt.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=self.cmap), ax=ax)
        cbar.set_label(r"$\log_{10}\left({\cal A}_{GW}\right)$", fontsize=100)
        ax.set_xlabel(r"Ecliptic Longitude $\beta$ in rad", fontsize=100)
        ax.set_ylabel(r"Ecliptic Latitude $\lambda$ in rad", fontsize=100)
        ax.set_ylim((-np.pi / 2, np.pi / 2))
        ax.set_xlim((0, 2 * np.pi))
        plt.savefig(f"{self.src_folder}{file_suffix}_gw_amplitude_map{self.cmap}.png", dpi=300)
        if close: plt.close()            

    def generate_healpy_map_with_zones(self, amp, ecl_lat, ecl_lon, ecl_lat_err, ecl_lon_err, file_suffix, close=True):
        """
        Generate and save a Galactic map with ellipses correctly integrated into the Aitoff projection.

        Parameters:
        - amp: np.ndarray
            Amplitudes of the sources.
        - ecl_lat: np.ndarray
            Ecliptic latitudes of the sources.
        - ecl_lon: np.ndarray
            Ecliptic longitudes of the sources.
        - ecl_lat_err: np.ndarray
            Errors on the ecliptic latitudes.
        - ecl_lon_err: np.ndarray
            Errors on the ecliptic longitudes.
        - file_suffix: str
            Suffix for the output filename.
        """
        filtered_data = self.filter_data(amp, ecl_lat, ecl_lat_err, ecl_lon, ecl_lon_err)
        amp = abs(filtered_data["amp"])
        ecl_lat = filtered_data["ecl_lat"]
        ecl_lon = filtered_data["ecl_lon"]
        ecl_lat_err = filtered_data["ecl_lat_err"]
        ecl_lon_err = filtered_data["ecl_lon_err"]

        alpha = np.linspace(0, 1, len(amp))**2
        
        galactic_coords = self.convert_ecliptic_to_galactic(ecl_lon, ecl_lat)

        gal_lon = galactic_coords[0] * u.deg
        gal_lat = galactic_coords[1] * u.deg
        
        err_gal_lon = abs(ecl_lon_err * gal_lon.value / ecl_lon)#galactic_coords[2]# * u.deg#
        err_gal_lat = abs(ecl_lat_err * gal_lat.value / ecl_lat)#galactic_coords[3]# * u.deg#

        coordinates = coord.SkyCoord(l=gal_lon, b=gal_lat, frame="galactic")

        log_amplitude = np.log10(amp)

        min_amplitude = min(log_amplitude)
        max_amplitude = max(log_amplitude)
        norm = Normalize(vmin=min_amplitude, vmax=max_amplitude)

        fig = plt.figure(figsize=(12, 8))
        ax = fig.add_subplot(111, projection="aitoff")
        ax.set_facecolor("black")

        for lon, lat, lon_err, lat_err, amp_log, alpha_val in zip(
            coordinates.galactic.l.wrap_at(180 * u.deg).radian,
            coordinates.galactic.b.radian,
            err_gal_lon, err_gal_lat, log_amplitude, alpha
        ):
            ellipse = patches.Ellipse(
                (lon, lat),
                width=np.radians(lon_err),
                height=np.radians(lat_err),
                edgecolor="none",
                facecolor=plt.cm.get_cmap(self.cmap)(norm(amp_log)),
                alpha=alpha_val
            )
            ax.add_patch(ellipse)

        ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.5)

        ax.tick_params(axis='x', labelsize=10)
        ax.tick_params(axis='y', labelsize=10)

        sm = plt.cm.ScalarMappable(cmap=self.cmap, norm=norm)
        sm._A = []
        cbar = fig.colorbar(sm, ax=ax, orientation="horizontal", pad=0.1)
        cbar.set_label("log10(Amplitude)", fontsize=12)
        cbar.ax.tick_params(labelsize=10)

        plt.title(f"Point Distribution Map - {file_suffix}", fontsize=14, pad=30)
        plt.savefig(
            f"{self.src_folder}{file_suffix}_aitoff_point_distribution.png",
            dpi=300, bbox_inches="tight", facecolor="white")
        if close: plt.close()




