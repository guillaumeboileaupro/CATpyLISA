import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import h5py
import warnings
from bokeh.models import ColumnDataSource, HoverTool, Legend, LegendItem
from bokeh.plotting import figure, output_file, show
from bokeh.layouts import column
from astropy.constants import G, c, M_sun
from numpy import sqrt, sin, pi, cos
from GalacticBinaries.Sangria_Analysis import SangriaAnalysis
import os
import yaml
from numpy import log10 as l10
from numpy import array as ar
#from bokeh.io import curdoc
from GalacticBinaries.Check_VGB import CheckVBFusion
from GalacticBinaries.gbeval import GBEval
import sympy as sp
from scipy.stats import gaussian_kde
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from tqdm import tqdm
import matplotlib.ticker as ticker

"""	    
CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")
#print(f"Project root: {PROJECT_ROOT}")
#print(f"Workdir: {WORKDIR}")
"""

#curdoc().clear()
plt.ion()

plt.rcParams.update({'font.size': 18})
plt.rcParams['figure.figsize'] = (20, 12)
plt.rcParams['tk.window_focus'] = False
warnings.filterwarnings("ignore", category=UserWarning, module="matplotlib.mathtext")
plt.rc('mathtext', fontset='cm')

c = c.value
G = G.value
Msun = M_sun.value
pc = 3.086e16
Tobs = 365.25 * 24 * 3600
f_bin_1year = 1 / Tobs
fstar = c / (2 * pi * 2.5e9)
pi = np.pi

team_mapping = {"APC": "apc-l2it",
                "USA": "msfc-montana",
                "ETH": "eth",
                "AEI": "erebor",
                "GEE": "Gee-moo"}

team_swapping = {"apc-l2it":"APC",
                 "msfc-montana":"USA",
                 "eth":"ETH",
                 "erebor":"AEI",
                 "Gee-moo": "GEE"}

class Visualizer:
    """
    A class for managing constants, data loading, and visualizations.
    """

    def __init__(self, teams, workdir, src_data, src_figures):
        """
        Initialize the Visualizer with the working directory and source data directory.

        Parameters:
        - workdir (str): Directory for saving outputs or intermediate files.
        - src_data (str): Directory where input data files are located.
        - src_figures (str): Directory where input figures files are saved.
        """
        self.workdir = workdir
        self.src_data = src_data
        self.src_figures = src_figures
        self.injected_reduce_data = self.load_injection_reduce()
        self.injected_data = self.load_injected_data("injected_data.npz")

        self.GB_dict = {}  
        for name_team in teams:
            submission_name = team_mapping[name_team.upper()]
            self.GB_dict[submission_name] = GBEval(submission_name, self.workdir, submitted_noise=True)
    
        """
        self.GB_dict = {"apc-l2it": GBEval("apc-l2it", self.workdir, submitted_noise=True),
                        "erebor": GBEval("erebor", self.workdir, submitted_noise=True)}
        """
        
        """
        self.GB_dict = {"apc-l2it": GBEval("apc-l2it", self.workdir, submitted_noise=True),
                        "msfc-montana": GBEval("msfc-montana", self.workdir, submitted_noise=True),
                        "eth": GBEval("eth", self.workdir, submitted_noise=True),
                        "erebor": GBEval("erebor", self.workdir, submitted_noise=True),
                        "Gee-moo": GBEval("Gee-moo", self.workdir, submitted_noise=True)}
        """
        self.df_dict = {name: gb.sub_cat for name, gb in self.GB_dict.items()}
        self.teams = list(self.GB_dict.keys())
        self.check_vgb = CheckVBFusion(self.workdir, self.src_data, self.GB_dict, self.df_dict, self.teams)
        #submissions = ["APC", "USA", "ETH", "GEE", "AEI"]
        submissions = [team.upper() for team in teams]
        sub_long_name = [team_mapping[sub] for sub in submissions]
        src_folder = self.workdir + "/Figures/Sangria/"
        self.analysis = SangriaAnalysis(workdir=self.workdir, src_folder=src_folder, submissions=sub_long_name)
        self.vgb_catalog = self.check_vgb.load_vgb_data()     
        self.Params = ['Amplitude', 'EclipticLatitude', 'EclipticLongitude', 'Frequency', 'FrequencyDerivative', 'Inclination', 'InitialPhase', 'Polarization','snr']
        
    def colorsub(self, namesub):
        """
        Return a color based on the team name.

        Parameters:
        - namesub: str, name of the team.

        Returns:
        - str: Color associated with the team.
        """
        color_map = {'apc-l2it': 'blue',
                     'msfc-montana': 'red',
                     'eth': 'green',
                     'erebor': 'orange',
                     'Gee-moo': 'purple',
                     'APC': 'blue',
                     'USA': 'red',
                     'ETH': 'green',
                     'AEI': 'orange',
                     'GEE': 'purple'}
                     
        return color_map.get(namesub, 'k') 

    def load_injected_data(self, filename):
        """
        Load and preprocess injected data from the `.npz` file.

        Parameters:
            filename (str): File name of the injected data (relative to workdir).

        Returns:
            DataFrame: Preprocessed injected data.
        """
        filepath = f"{self.workdir}/DATA_error_from_posterior/{filename}"
        print(filepath)
        data = np.load(filepath, allow_pickle=True)
        return pd.DataFrame({
            'Amplitude': data['Amplitude'],
            'Frequency': data['Frequency'],
            'FrequencyDerivative': data['FrequencyDerivative'],
            'Inclination': data['Inclination'],
            'EclipticLatitude': data['EclipticLatitude'],
            'EclipticLongitude': data['EclipticLongitude'],
            'InitialPhase': data['InitialPhase'],
            'Polarization': data['Polarization'],
            'SNR': data['SNR']
        })

    def load_injection_reduce(self):
        """
        Load and process reduced injection data from a predefined folder.

        Returns:
        - pd.DataFrame: DataFrame containing the processed injection data.
        """
        LoadDATAFolder = f"{self.workdir}/DATA_error_from_posterior/"
        if os.path.exists(LoadDATAFolder + 'Full_SNR_reduce.csv'):
            npz_file_INJ = pd.read_csv(LoadDATAFolder + 'Full_SNR_reduce.csv')
            freq_INJ = npz_file_INJ['Frequency']
            Amp_INJ = npz_file_INJ['Amplitude']
            fdot_INJ = npz_file_INJ['fdot']
            Lat_INJ = npz_file_INJ['lat']
            Lon_INJ = npz_file_INJ['lon']
            iota_INJ = npz_file_INJ['iota']
            phi_INJ = npz_file_INJ['phi']
            Pol_INJ = npz_file_INJ['Pol']
            SNR_INJ = npz_file_INJ['snr']
        else:
            print("Injection not found!!")
            return pd.DataFrame()

        catalogue_INJ = [
            {
                'Frequency': freq_INJ[i],
                'Amplitude': Amp_INJ[i],
                'fdot': fdot_INJ[i],
                'lon': Lon_INJ[i],
                'lat': Lat_INJ[i],
                'iota': iota_INJ[i],
                'phi': phi_INJ[i],
                'Pol': Pol_INJ[i],
                'Error_Frequency': 0 * freq_INJ[i],
                'Error_Amplitude': 0 * Amp_INJ[i],
                'Error_fdot': 0 * fdot_INJ[i],
                'Error_lon': 0 * Lon_INJ[i],
                'Error_lat': 0 * Lat_INJ[i],
                'Error_iota': 0 * iota_INJ[i],
                'Error_phi': 0 * phi_INJ[i],
                'Error_Pol': 0 * Pol_INJ[i],
                'SNR': SNR_INJ[i]
            }
            for i in range(len(freq_INJ))
        ]

        dfINJ = pd.DataFrame(catalogue_INJ)
        return dfINJ

    def Amp_SNR(self, SNR, f0, S_A, Tobs=Tobs):
        """
        Compute the amplitude required to achieve a given signal-to-noise ratio (SNR).

        Parameters:
        - SNR (float): Desired signal-to-noise ratio.
        - f0 (float): Signal frequency in Hz.
        - S_A (float): Noise spectral density in Hz^-1.
        - Tobs (float): Observation time in seconds. Defaults to one year.

        Returns:
        - float: Amplitude corresponding to the given SNR.
        """
        return 2 * SNR * sqrt(S_A / Tobs / sin(f0 / fstar) ** 2)

    def calculate_fdot_bounds(self, team_name, frequencies, Cst_fdot):
        """
        Calculate fdot bounds for a specific team.

        Parameters:
        - team_name (str): Name of the team (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        - frequencies (np.ndarray): Array of frequencies to calculate bounds.

        Returns:
        - dict: A dictionary containing:
            - 'fdot_Lowerbound' (np.ndarray): Calculated lower bounds for fdot.
            - 'fdot_Upperbound' (np.ndarray): Calculated upper bounds for fdot.
            - 'C_fdot_Lower_latex' (str): LaTeX representation of the lower constant.
            - 'C_fdot_Upper_latex' (str): LaTeX representation of the upper constant.
        """
        team_data = Cst_fdot[team_name]
        lower_constant = team_data['C_fdot_Lower']
        upper_constant = team_data['C_fdot_Upper']
        power_lower = team_data['power_Lower']
        power_upper = team_data['power_Upper']

        lowerbound = lower_constant * frequencies ** power_lower
        upperbound = upper_constant * frequencies ** power_upper

        lower_constant_latex = sp.latex(sp.Float(lower_constant))
        upper_constant_latex = sp.latex(sp.Float(upper_constant))

        return {'fdot_Lowerbound': lowerbound,
                'fdot_Upperbound': upperbound,
                'C_fdot_Lower_latex': lower_constant_latex,
                'C_fdot_Upper_latex': upper_constant_latex}          
                    
    def plot_fdot_vs_frequency(self, GB, frequencies, fdot_bounds, linthresh, subdir_name, Cst_fdot, close=True):
        """
        Plot fdot vs frequency using a symlog scale for the Y-axis and save it in a specified directory.

        Parameters:
        - GB (list): List of GBEval instances containing sub_cat data for each submission.
        - frequencies (np.ndarray): Array of frequencies used for plotting bounds.
        - fdot_bounds (dict): Dictionary containing lower and upper bounds for each submission.
        - linthresh (float): Threshold value for the symlog scale on the Y-axis.
        - subdir_name (str): Name of the subdirectory where the plot will be saved.
        - Cst_fdot (dict): Dictionary containing the constants for fdot calculation per team.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        output_dir = os.path.join(self.src_figures, subdir_name)
        os.makedirs(output_dir, exist_ok=True)

        output_path = os.path.join(output_dir, "fdot_vs_frequency.png")

        fig = plt.figure(figsize=(15, 10))
        plt.title(r'$\dot{f}$ vs $f$')

        plt.scatter(self.injected_data['Frequency'][self.injected_data['FrequencyDerivative']>0], self.injected_data['FrequencyDerivative'][self.injected_data['FrequencyDerivative']>0], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')
        plt.scatter(self.injected_data['Frequency'][self.injected_data['FrequencyDerivative']<0], self.injected_data['FrequencyDerivative'][self.injected_data['FrequencyDerivative']<0], marker='+', color='grey', label=r'${\rm Injection \ LDC} 2a$')

        for gb_instance in GB:
            color = self.colorsub(gb_instance.team)
            plt.scatter(gb_instance.sub_cat['Frequency'], gb_instance.sub_cat['FrequencyDerivative'], marker='.', color=color, alpha=0.2, label=gb_instance.team)

        for team_name, bounds in fdot_bounds.items():
            color = self.colorsub(team_name)
            mapped_team = team_swapping.get(team_name, team_name)
            team_constants = Cst_fdot[mapped_team]

            c_fdot_lower_latex = f"{team_constants['C_fdot_Lower']:.2e}"
            c_fdot_upper_latex = f"{team_constants['C_fdot_Upper']:.2e}"
            power_lower = team_constants["power_Lower"]
            power_upper = team_constants["power_Upper"]

            plt.plot(frequencies, bounds['fdot_Lowerbound'], color=color, ls='--', label=f"$\dot{{f}} = {c_fdot_lower_latex}f^{{{power_lower}}}$")
            plt.plot(frequencies, bounds['fdot_Upperbound'], color=color, label=f"$\dot{{f}} = {c_fdot_upper_latex}f^{{{power_upper}}}$")

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('symlog', linthresh=linthresh)
        plt.xlabel('Frequency [Hz]')
        plt.ylabel(r'Frequency Derivative $\dot{f}$ in Hz.s$^{-1}$')
        plt.legend(loc='best')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()
        
    def plot_iota_vs_amplitude(self, GB, subdir_name, close=True):
        """
        Plot iota vs amplitude using and save it in a specified directory.

        Parameters:
        - GB (list): List of GBEval instances containing sub_cat data for each submission.
        - subdir_name (str): Name of the subdirectory where the plot will be saved.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        output_dir = os.path.join(self.src_figures, subdir_name)
        os.makedirs(output_dir, exist_ok=True)

        output_path = os.path.join(output_dir, "iota_vs_amplitude.png")

        fig = plt.figure(figsize=(15, 10))
        plt.title(r'$\iota$ vs $A$')

        plt.scatter(self.injected_data['Amplitude'], self.injected_data['Inclination'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')

        for gb_instance in GB:
            color = self.colorsub(gb_instance.team)
            plt.scatter(gb_instance.sub_cat['Amplitude'], gb_instance.sub_cat['Inclination'], marker='.', color=color, alpha=0.2, label=gb_instance.team)

        plt.grid(True, which="both", ls="-")
        plt.yscale('linear')
        plt.xscale('log')
        plt.xlabel('Amplitude')
        plt.ylabel(r' Inclination [$\iota$]')
        plt.legend(loc='best')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()      
      
        
    def plot_symlog_fdot_vs_frequency(self, GB, frequencies, fdot_bounds, linthresh, subdir_name, Cst_fdot, close=True):

        """
        Plot fdot vs frequency using a symlog scale for the Y-axis and save it in a specified directory.

        Parameters:
        - GB (list): List of GBEval instances containing sub_cat data for each submission.
        - frequencies (np.ndarray): Array of frequencies used for plotting bounds.
        - fdot_bounds (dict): Dictionary containing lower and upper bounds for each submission.
        - linthresh (float): Threshold value for the symlog scale on the Y-axis.
        - subdir_name (str): Name of the subdirectory where the plot will be saved.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        output_dir = os.path.join(self.src_figures, subdir_name)
        os.makedirs(output_dir, exist_ok=True)

        output_path = os.path.join(output_dir, "fdot_vs_frequency_symlog.png")

        fig = plt.figure(figsize=(15, 10))
        plt.title(r'$\dot{f}$ vs $f$')

        for gb_instance in GB:
            color = self.colorsub(gb_instance.team)
            plt.scatter(gb_instance.sub_cat['Frequency'], gb_instance.sub_cat['FrequencyDerivative'], marker='.', color=color, alpha=0.2, label=gb_instance.team)


        for team_name, bounds in fdot_bounds.items():
            color = self.colorsub(team_name)
            mapped_team = team_swapping.get(team_name, team_name)
            team_constants = Cst_fdot[mapped_team]
            color = self.colorsub(team_name)

            c_fdot_lower_latex = f"{team_constants['C_fdot_Lower']:.2e}"
            c_fdot_upper_latex = f"{team_constants['C_fdot_Upper']:.2e}"
            power_lower = team_constants["power_Lower"]
            power_upper = team_constants["power_Upper"]

            plt.plot(frequencies, bounds['fdot_Lowerbound'], color=color, ls='--', label=f"$\dot{{f}} = {c_fdot_lower_latex}f^{{{power_lower}}}$")
            plt.plot(frequencies, bounds['fdot_Upperbound'], color=color, label=f"$\dot{{f}} = {c_fdot_upper_latex}f^{{{power_upper}}}$")

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('symlog', linthresh=linthresh)
        plt.xlabel('Frequency [Hz]')
        plt.ylabel(r'Frequency Derivative $\dot{f}$ in Hz.s$^{-1}$')
        plt.legend(loc='best')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()
    
    def plot_fdot_with_vgb(self, frequencies, fdot_bounds, GBs, output_path, Cst_fdot, close=True):
        """
        Plot fdot vs frequency including VGB catalog and injected data.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies used for plotting bounds.
        - fdot_bounds (dict): Dictionary containing lower and upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\dot{f}$ vs $f$')

        plt.scatter(self.injected_data['Frequency'], abs(self.injected_data['FrequencyDerivative']), marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')
        plt.scatter(self.vgb_catalog['Frequency'], abs(self.vgb_catalog['fdot']), marker='+', color='Tab:orange', label=r'${\rm Verification \ Binaries}$')

        for gb_instance in GBs:
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            color = self.colorsub(team_name)
            mapped_team = team_swapping.get(team_name, team_name)
            team_constants = Cst_fdot[mapped_team]

            plt.plot(frequencies, fdot_bounds[team_name]['fdot_Lowerbound'], color=color, ls='--', label=f"$\dot{{f}} = {team_constants['C_fdot_Lower']:.2e}f^{{{team_constants['power_Lower']}}}$")
            plt.plot(frequencies, fdot_bounds[team_name]['fdot_Upperbound'], color=color, label=f"$\dot{{f}} = {team_constants['C_fdot_Upper']:.2e}f^{{{team_constants['power_Upper']}}}$")

        legend1 = plt.legend(loc='center left')
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(gb.team), label=gb.team) for gb in GBs] +
                           [plt.Line2D([], [], color='gray', label=r'Upper bound'),
                            plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound')],
                   loc='best')

        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\dot{f}$')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()

    def plot_amplitude_vs_frequency(self, frequencies, A_Lowerbounds, A_Upperbounds, GBs, output_path, close=True):
        """
        Plot amplitude vs frequency for injected data and amplitude bounds.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies.
        - A_Lowerbounds (dict): Dictionary of lower bounds for each submission.
        - A_Upperbounds (dict): Dictionary of upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\cal{A}$ vs $f$, ${\cal A}(\rho) = 2\rho\sqrt{\frac{S_A(f_0)}{T_{obs}(=1{\rm yr})\sin^2\left(\frac{f_0}{f_*}\right)}}$')

        plt.scatter(self.injected_data['Frequency'], self.injected_data['Amplitude'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            plt.plot(frequencies, A_Lowerbounds[team_name], color=color, ls='--')
            plt.plot(frequencies, A_Upperbounds[team_name], color=color)

        legend1 = plt.legend(loc='center left')
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(team_swapping.get(gb.team, gb.team)), label=team_swapping.get(gb.team, gb.team)) for gb in GBs] +
                   [plt.Line2D([], [], color='gray', label=r'Upper bound ${\cal A}(\rho=1000)$'),
                    plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound ${\cal A}(\rho=7)$')],
                   loc='best')
                   
        plt.xlim((7e-5, 0.15))
        plt.ylim((4e-24, 1e-17))
        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\cal{A}$')
        plt.tight_layout()
        plt.savefig(output_path)

        plt.close() if close else plt.show()
            
    def plot_amplitude_with_VGB(self, frequencies, A_Lowerbounds, A_Upperbounds, GBs, output_path, close=True):
        """
        Plot amplitude vs frequency including injected data, verification binaries, and amplitude bounds.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies.
        - A_Lowerbounds (dict): Dictionary of lower bounds for each submission.
        - A_Upperbounds (dict): Dictionary of upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\cal{A}$ vs $f$, ${\cal A}(\rho) = 2\rho\sqrt{\frac{S_A(f_0)}{T_{obs}(=1{\rm yr})\sin^2\left(\frac{f_0}{f_*}\right)}}$')

        plt.scatter(self.injected_data['Frequency'], self.injected_data['Amplitude'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')
        plt.scatter(self.vgb_catalog['Frequency'], self.vgb_catalog['Amplitude'], marker='+', color='Tab:orange', label=r'${\rm Verification \ Binaries}$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            plt.plot(frequencies, A_Lowerbounds[team_name], color=color, ls='--')
            plt.plot(frequencies, A_Upperbounds[team_name], color=color)  
     
        legend1 = plt.legend(loc='center left')
        
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(team_swapping.get(gb.team, gb.team)), label=team_swapping.get(gb.team, gb.team)) for gb in GBs] +
                            [plt.Line2D([], [], color='gray', label=r'Upper bound ${\cal A}(\rho=1000)$'),
                             plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound ${\cal A}(\rho=7)$')],loc='best')
                
        plt.xlim((7e-5, 0.15))
        plt.ylim((4e-24, 1e-17))
        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\dot{f}$')
        plt.tight_layout()
        plt.savefig(output_path)

        plt.close() if close else plt.show()
        
    def plot_beta_vs_frequency(self, frequencies, beta_Lowerbounds, beta_Upperbounds, GBs, output_path, close=True):
        """
        Plot longitude vs frequency for injected data and amplitude bounds.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies.
        - beta_Lowerbounds (dict): Dictionary of lower bounds for each submission.
        - beta_Upperbounds (dict): Dictionary of upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\sin{\beta}$ vs $f$ ')
        plt.scatter(self.injected_data['Frequency'], sin(self.injected_data['EclipticLongitude']), marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            plt.plot(frequencies, beta_Lowerbounds[team_name], color=color, ls='--')
            plt.plot(frequencies, beta_Upperbounds[team_name], color=color)

        legend1 = plt.legend(loc='center left')
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(team_swapping.get(gb.team, gb.team)), label=team_swapping.get(gb.team, gb.team)) for gb in GBs] +
                            [plt.Line2D([], [], color='gray', label=r'Upper bound $\sin\beta = 1$'),
                             plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound $\sin\beta = -1$')], loc='best')

        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\sin{\beta}$')
        plt.xscale('log')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()
            
    def plot_beta_with_VGB(self, frequencies, beta_Lowerbounds, beta_Upperbounds, GBs, output_path, close=True):
        """
        Plot longitude vs frequency including injected data, verification binaries, and longitude bounds.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies.
        - beta_Lowerbounds (dict): Dictionary of lower bounds for each submission.
        - beta_Upperbounds (dict): Dictionary of upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\sin{\beta}$ vs $f$ ')

        plt.scatter(self.injected_data['Frequency'], sin(self.injected_data['EclipticLongitude']), marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')
        plt.scatter(self.vgb_catalog['Frequency'], sin(self.vgb_catalog['lon']), marker='+', color='Tab:orange', label=r'${\rm Verification \ Binaries}$')


        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            plt.plot(frequencies, beta_Lowerbounds[team_name], color=color, ls='--')
            plt.plot(frequencies, beta_Upperbounds[team_name], color=color)

        legend1 = plt.legend(loc='center left')
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(team_swapping.get(gb.team, gb.team)), label=team_swapping.get(gb.team, gb.team)) for gb in GBs] +
                            [plt.Line2D([], [], color='gray', label=r'Upper bound $\sin\beta = 1$'),
                             plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound $\sin\beta = -1$')], loc='best')

        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\sin{\beta}$')
        plt.xscale('log')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()
 
    def plot_lambda_vs_frequency(self, frequencies, lambda_Lowerbounds, lambda_Upperbounds, lambda_Lowerbounds2, lambda_Upperbounds2, GBs, output_path, close=True):
        """
        Plot latitude vs frequency for injected data and longitude bounds.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies.
        - lambda_Lowerbounds (dict): Dictionary of lower bounds for each submission.
        - lambda_Upperbounds (dict): Dictionary of upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\lambda$ vs $f$ ')
        plt.scatter(self.injected_data['Frequency'], self.injected_data['EclipticLatitude'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            plt.plot(frequencies, lambda_Lowerbounds[team_name], color=color, ls='--')
            plt.plot(frequencies, lambda_Upperbounds[team_name], color=color)
            plt.plot(frequencies, lambda_Lowerbounds2[team_name], color=color, ls=':')
            plt.plot(frequencies, lambda_Upperbounds2[team_name], color=color, ls='-.')

        legend1 = plt.legend(loc='center left')
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(team_swapping.get(gb.team, gb.team)), label=team_swapping.get(gb.team, gb.team)) for gb in GBs] +
                            [plt.Line2D([], [], color='gray', label=r'Upper bound $\lambda = \pi$'),
                             plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound $\lambda = -\pi$'),
                             plt.Line2D([], [], color='gray', ls=':', label=r'Upper bound $\lambda = \frac{\pi}{2}$'),
                             plt.Line2D([], [], color='gray', ls='-.', label=r'Lower bound $\lambda = -\frac{\pi}{2}$')], loc='best')
        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\lambda$')
        plt.xscale('log')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()
            
    def plot_lambda_with_VGB(self, frequencies, lambda_Lowerbounds, lambda_Upperbounds, GBs, output_path, close=True):
        """
        Plot latitude vs frequency including injected data, verification binaries, and latitude bounds.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies.
        - lambda_Lowerbounds (dict): Dictionary of lower bounds for each submission.
        - lambda_Upperbounds (dict): Dictionary of upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\lambda$ vs $f$ ')

        plt.scatter(self.injected_data['Frequency'], self.injected_data['EclipticLatitude'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')
        plt.scatter(self.vgb_catalog['Frequency'], self.vgb_catalog['lat'], marker='+', color='Tab:orange', label=r'${\rm Verification \ Binaries}$')

    
        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            plt.plot(frequencies, lambda_Lowerbounds[team_name], color=color, ls='--')
            plt.plot(frequencies, lambda_Upperbounds[team_name], color=color)     
        legend1 = plt.legend(loc='center left')
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(team_swapping.get(gb.team, gb.team)), label=team_swapping.get(gb.team, gb.team)) for gb in GBs] +
                            [plt.Line2D([], [], color='gray', label=r'Upper bound $\lambda = \pi$'),
                             plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound $\lambda = -\pi$'),
                             plt.Line2D([], [], color='gray', ls=':', label=r'Upper bound $\lambda = \frac{\pi}{2}$'),
                             plt.Line2D([], [], color='gray', ls='-.', label=r'Lower bound $\lambda = -\frac{\pi}{2}$')], loc='best')
        
        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\lambda$')
        plt.xscale('log')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()       
        
    def plot_psi_vs_frequency(self, frequencies, psi_Lowerbounds, psi_Upperbounds, GBs, output_path, close=True):
        """
        Plot Polarization vs frequency for injected data and Polarization bounds.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies.
        - psi_Lowerbounds (dict): Dictionary of lower bounds for each submission.
        - psi_Upperbounds (dict): Dictionary of upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\Psi$ vs $f$')
        plt.scatter(self.injected_data['Frequency'], self.injected_data['Polarization'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            plt.plot(frequencies, psi_Lowerbounds[team_name], color=color, ls='--')
            plt.plot(frequencies, psi_Upperbounds[team_name], color=color)

        legend1 = plt.legend(loc='center left')
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(team_swapping.get(gb.team, gb.team)), label=team_swapping.get(gb.team, gb.team)) for gb in GBs] +
                            [plt.Line2D([], [], color='gray', label=r'Upper bound $\Psi = \pi$'),
                             plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound  $\Psi = 0$')], loc='best')

        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\Psi$')
        plt.xscale('log')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()
            
    def plot_psi_with_VGB(self, frequencies, psi_Lowerbounds, psi_Upperbounds, GBs, output_path, close=True):
        """
        Plot Polarization vs frequency including injected data, verification binaries, and Polarization bounds.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies.
        - psi_Lowerbounds (dict): Dictionary of lower bounds for each submission.
        - psi_Upperbounds (dict): Dictionary of upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\Psi$ vs $f$')

        plt.scatter(self.injected_data['Frequency'], self.injected_data['Polarization'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')
        plt.scatter(self.vgb_catalog['Frequency'], self.vgb_catalog['Pol'], marker='+', color='Tab:orange', label=r'${\rm Verification \ Binaries}$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            plt.plot(frequencies, psi_Lowerbounds[team_name], color=color, ls='--')
            plt.plot(frequencies, psi_Upperbounds[team_name], color=color)     
        legend1 = plt.legend(loc='center left')
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(team_swapping.get(gb.team, gb.team)), label=team_swapping.get(gb.team, gb.team)) for gb in GBs] +
                            [plt.Line2D([], [], color='gray', label=r'Upper bound $\Psi = \pi$'),
                             plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound  $\Psi = 0$')], loc='best') 
                        
        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\Psi$')
        plt.xscale('log')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()        
        
        
    def plot_phi_vs_frequency(self, frequencies, phi_Lowerbounds, phi_Upperbounds, GBs, output_path, close=True):
        """
        Plot Initial Phase vs frequency for injected data and Initial Phase bounds.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies.
        - phi_Lowerbounds (dict): Dictionary of lower bounds for each submission.
        - phi_Upperbounds (dict): Dictionary of upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\phi_0$ vs $f$')
        plt.scatter(self.injected_data['Frequency'], self.injected_data['InitialPhase'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            plt.plot(frequencies, phi_Lowerbounds[team_name], color=color, ls='--')
            plt.plot(frequencies, phi_Upperbounds[team_name], color=color)

        legend1 = plt.legend(loc='center left')
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(team_swapping.get(gb.team, gb.team)), label=team_swapping.get(gb.team, gb.team)) for gb in GBs] +
                            [plt.Line2D([], [], color='gray', label=r'Upper bound $\phi_0 = 2 \pi$'),
                             plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound  $\phi_0 = 0$')], loc='best')

        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\phi_0$')
        plt.xscale('log')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()
            
    def plot_phi_with_VGB(self, frequencies, phi_Lowerbounds, phi_Upperbounds, GBs, output_path, close=True):
        """
        Plot Initial Phase vs frequency including injected data, verification binaries, and Initial Phase bounds.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies.
        - phi_Lowerbounds (dict): Dictionary of lower bounds for each submission.
        - phi_Upperbounds (dict): Dictionary of upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\phi_0$ vs $f$')

        plt.scatter(self.injected_data['Frequency'], self.injected_data['InitialPhase'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')
        plt.scatter(self.vgb_catalog['Frequency'], self.vgb_catalog['phi'], marker='+', color='Tab:orange', label=r'${\rm Verification \ Binaries}$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            plt.plot(frequencies, phi_Lowerbounds[team_name], color=color, ls='--')
            plt.plot(frequencies, phi_Upperbounds[team_name], color=color)     
        legend1 = plt.legend(loc='center left')
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(team_swapping.get(gb.team, gb.team)), label=team_swapping.get(gb.team, gb.team)) for gb in GBs] +
                            [plt.Line2D([], [], color='gray', label=r'Upper bound $\phi_0 = 2*\pi$'),
                             plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound  $\phi_0 = 0$')], loc='best') 
        
        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\phi_0$')
        plt.xscale('log')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()     

    def plot_iota_vs_frequency(self, frequencies, iota_Lowerbounds, iota_Upperbounds, GBs, output_path, close=True):
        """
        Plot Inclicnation vs frequency for injected data and Initial Phase bounds.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies.
        - iota_Lowerbounds (dict): Dictionary of lower bounds for each submission.
        - iota_Upperbounds (dict): Dictionary of upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\cos \iota$ vs $f$')
        plt.scatter(self.injected_data['Frequency'], cos(self.injected_data['Inclination']), marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            plt.plot(frequencies, iota_Lowerbounds[team_name], color=color, ls='--')
            plt.plot(frequencies, iota_Upperbounds[team_name], color=color)

        legend1 = plt.legend(loc='center left')
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(team_swapping.get(gb.team, gb.team)), label=team_swapping.get(gb.team, gb.team)) for gb in GBs] +
                            [plt.Line2D([], [], color='gray', label=r'Upper bound $\cos \iota = 1 $'),
                             plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound  $\cos \iota = -1$')], loc='best')

        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\cos\iota$')
        plt.xscale('log')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()
            
    def plot_iota_with_VGB(self, frequencies, iota_Lowerbounds, iota_Upperbounds, GBs, output_path, close=True):
        """
        Plot Inclination vs frequency including injected data, verification binaries, and Initial Phase bounds.

        Parameters:
        - frequencies (np.ndarray): Array of frequencies.
        - phi_Lowerbounds (dict): Dictionary of lower bounds for each submission.
        - phi_Upperbounds (dict): Dictionary of upper bounds for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\cos\iota$ vs $f$')

        plt.scatter(self.injected_data['Frequency'], cos(self.injected_data['Inclination']), marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')
        plt.scatter(self.vgb_catalog['Frequency'], cos(self.vgb_catalog['iota']), marker='+', color='Tab:orange', label=r'${\rm Verification \ Binaries}$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            team_name = team_swapping.get(gb_instance.team, gb_instance.team)
            plt.plot(frequencies, iota_Lowerbounds[team_name], color=color, ls='--')
            plt.plot(frequencies, iota_Upperbounds[team_name], color=color)     
        legend1 = plt.legend(loc='center left')
        plt.legend(handles=[plt.Line2D([], [], color=self.colorsub(team_swapping.get(gb.team, gb.team)), label=team_swapping.get(gb.team, gb.team)) for gb in GBs] +
                            [plt.Line2D([], [], color='gray', label=r'Upper bound $\cos \iota = 1$'),
                             plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound  $\cos \iota = -1$')], loc='best') 
        
        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\cos\iota$')
        plt.xscale('log')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()    

        
    def hc_approx(self, A, b, iota, f0, Tobs=365.25 * 24 * 3600):
        """
        Calculate the characteristic strain (hc) approximation.

        Parameters:
        - A (float): Amplitude of the signal.
        - b (float): Ecliptic latitude (in radians).
        - iota (float): Inclination angle (in radians).
        - f0 (float): Frequency of the signal (in Hz).
        - Tobs (float): Observation time (default is 1 year in seconds).

        Returns:
        - float: Approximation of the characteristic strain (hc).
        """
        Cst = 3 * A * Tobs * f0 / 4096
        Cst_b = 443 - 78 * sin(b) ** 2 - 37 * sin(b) ** 4
        Cst_iota = 1 + 6 * cos(iota) ** 2 + cos(iota) ** 4
        return Cst * Cst_b * Cst_iota   
             
    def MChirp(self, gb):
        """
        Calculate the chirp mass (MChirp) for all submissions.

        Returns:
        - gb : GBEval instances representing submission.
        - dict: Dictionary containing the chirp mass for each submission.
        """
        freq = gb.sub_cat['Frequency']
        fdot = abs(gb.sub_cat['FrequencyDerivative'])
        return (c**3 / G)*((5/96)*(pi**-8/3)*(freq**-11/3)*fdot)**(3/5)/Msun                

    def Dl(self, gb):
        """
        Calculate the Luminosity distance for all submissions.

        Returns:
        - gb : GBEval instances representing submission.
        - dict: Dictionary containing the chirp mass for each submission.
        """
        freq = gb.sub_cat['Frequency']
        Amp = gb.sub_cat['Amplitude']
        fdot = abs(gb.sub_cat['FrequencyDerivative'])
        return 5*fdot*c/(48*Amp*np.pi**2*freq**3)   

        
    def plot_histogram_mass_chirp(self, MChirp_data, GBs, output_path, close=True):
        """
        Plot histograms of the chirp mass (MChirp) for all submissions.

        Parameters:
        - MChirp_data (dict): Dictionary containing the chirp masses for each submission.
        - GBs (list): List of GBEval instances representing each submission.
        - output_path (str): Path to save the histogram plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig = plt.figure(figsize=(15, 8))
        for gb in GBs:
            team_name = team_swapping.get(gb.team, gb.team)
            color = self.colorsub(team_name)
            MChirp_log = np.log10(MChirp_data[team_name])
            plt.hist(MChirp_log, alpha=0.5, bins=200, color=color, label=f"{team_name} (Nb: {len(MChirp_log)})")
        
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$\log_{10} {\cal M}_c $')
        plt.ylabel('Count')
        plt.legend()
        plt.savefig(output_path)
        plt.yscale('log')
        plt.savefig(output_path.replace('.png', '_log.png'))
        
        if close:
            plt.close()
        else:
            plt.show()
                
    def plot_comparison_histograms(self, GBs, close=True):
        """
        Generate and save histograms comparing injected and recovered data.

        Parameters:
        - GBs (list): List of GBEval instances representing the submissions.
        - close (bool): If True, closes the plots after saving. If False, displays the plots.
        """
        for param in self.Params:
            fig = plt.figure(figsize=(20, 18))
            plt.title(str(param))
            for J, gb in enumerate(GBs):
                color = self.colorsub(gb.team)
                inj, sub = gb.get_single_detection(thresh=0.5)
                if param in ['Amplitude', 'Frequency', 'FrequencyDerivative', 'snr']:
                    plt.hist(np.log10(inj[param]), alpha=0.2, bins=100, color=color, label=f'Injected {gb.team}')
                    plt.hist(np.log10(sub[param]), bins=100, color=color, label=f'Recovered {gb.team}', histtype='step')
                else:
                    plt.hist(inj[param], alpha=0.2, bins=100, color=color, label=f'Injected {gb.team}')
                    plt.hist(sub[param], bins=100, color=color, label=f'Recovered {gb.team}', histtype='step')
            plt.legend(loc='best')
            plt.ylabel('Counts')
            plt.xlabel(param)
            plt.grid(True, which="both", ls="-")
            plt.savefig(f"{self.src_figures}/{param}_Injected_vs_recovered.png")
            plt.yscale('log')
            plt.savefig(f"{self.src_figures}/{param}_Injected_vs_recoveredlog.png")
            if close:
                plt.close()
            else:
                plt.show()   
                
    def plot_comparison_histograms_injection(self, GBs, thresh=0.9, close=True):
        """
        Generate and save histograms comparing injected and recovered data.

        Parameters:
        - GBs (list): List of GBEval instances representing the submissions.
        - close (bool): If True, closes the plots after saving. If False, displays the plots.
        """

        dfINJ = self.injected_reduce_data
        Amp_INJ = dfINJ['Amplitude']
        freq_INJ = dfINJ['Frequency']
        IniPhase_INJ = dfINJ['phi']
        EclLon_INJ = dfINJ['lon']
        Freqderive_INJ = dfINJ['fdot']
        Inc_INJ = dfINJ['iota']
        Index_INJ = np.arange(len(Inc_INJ))
        EclLat_INJ = dfINJ['lat']
        Pol_INJ = dfINJ['Pol']
        DL_INJ = 5 * abs(Freqderive_INJ)*c / (48 * Amp_INJ * np.pi**2 * freq_INJ**3)
        hc_INJ = self.analysis.hc_approx(Amp_INJ, EclLon_INJ, Inc_INJ, freq_INJ)
        SNR_INJ = hc_INJ / self.analysis.Sn(freq_INJ)
        gb_inj = GBs[0].inj_cat
        
        for param in self.Params:
            fig = plt.figure(figsize=(20, 18))
            plt.title(str(param), fontsize = 25)#+ r' $O(Inj, Sub) \leq $'+str(thresh))
            if param in ['Amplitude', 'Frequency', 'FrequencyDerivative']:#, 'snr']:
                plt.hist(np.log10(gb_inj[param]), bins=100, color='k', label=f'Injected Data', histtype='step', density=True)
            elif param == 'snr':
                plt.hist(np.log10(SNR_INJ), bins=100, color='k', label=f'Injected Data', histtype='step', density=True)
            else:
                plt.hist(gb_inj[param], bins=100, color='k', label=f'Injected Data', histtype='step', density=True)                       
            for J, gb in enumerate(GBs):
                color = self.colorsub(gb.team)
                #inj, sub = gb.get_single_detection(thresh=thresh)
                if param in ['Amplitude', 'Frequency', 'FrequencyDerivative', 'snr']:
                    plt.hist(np.log10(gb.sub_cat[param]), bins=100, color=color, label=f'Recovered {gb.team}', histtype='step', density=True)
                else:
                    plt.hist(gb.sub_cat[param], bins=100, color=color, label=f'Recovered {gb.team}', histtype='step', density=True)
            plt.legend(loc='best', fontsize = 25)
            plt.ylabel('Density', fontsize = 25)
            plt.xlabel(param, fontsize = 25)
            plt.grid(True, which="both", ls="-")
            plt.savefig(f"{self.src_figures}/LDC_sangria_plots/{param}_{str(thresh)}.png")
            plt.yscale('log')
            plt.savefig(f"{self.src_figures}/LDC_sangria_plots/{param}_{str(thresh)}_log.png")
            if close:
                plt.close()
            else:
                plt.show()                  
                 
                    
    def construct_individual_sources(self, GBs):
        """
        Construct data sources for each submission with their specific attributes.

        Parameters:
        - GBs (list): List of GBEval instances representing the submissions.

        Returns:
        - dict: Dictionary of ColumnDataSource objects for each submission, handling specific cases.
        """
        sources = {}

        for gb in GBs:
            team = team_swapping.get(gb.team, gb.team)
            sub_cat = gb.sub_cat

            Amp = sub_cat['Amplitude']
            Amp_err = sub_cat['Amplitude_error'] if 'Amplitude_error' in sub_cat.dtype.names else [None] * len(Amp)
            freq = sub_cat['Frequency']
            freq_err = sub_cat['Frequency_error'] if 'Frequency_error' in sub_cat.dtype.names else [None] * len(freq)
            IniPhase = sub_cat['InitialPhase']
            IniPhase_err = sub_cat['InitialPhase_error'] if 'InitialPhase_error' in sub_cat.dtype.names else [None] * len(freq)
            EclLon = sub_cat['EclipticLongitude']
            EclLon_err = sub_cat['EclipticLongitude_error'] if 'EclipticLongitude_error' in sub_cat.dtype.names else [None] * len(freq)
            EclLat = sub_cat['EclipticLatitude']
            EclLat_err = sub_cat['EclipticLatitude_error'] if 'EclipticLatitude_error' in sub_cat.dtype.names else [None] * len(freq)
            Pol = sub_cat['Polarization']
            Pol_err = sub_cat['Polarization_error'] if 'Polarization_error' in sub_cat.dtype.names else [None] * len(freq)
            Freqderive = sub_cat['FrequencyDerivative']
            Freqderive_err = sub_cat['FrequencyDerivative_error'] if 'FrequencyDerivative_error' in sub_cat.dtype.names else [None] * len(freq)
            Inc = sub_cat['Inclination']
            Inc_err = sub_cat['Inclination_error'] if 'Inclination_error' in sub_cat.dtype.names else [None] * len(freq)
            Index = sub_cat['index']
            SNR = sub_cat['snr']
            
            MChirp = (c**3 / G) * ((5/96) * (pi**-8/3) * (freq**-11/3) * abs(Freqderive))**(3/5) / Msun
            DL = 5 * abs(Freqderive) * c / (48 * Amp * pi**2 * freq**3)
            
            if 'IntrinsicSNR' in sub_cat.dtype.names:
                IntrinsicSNR = sub_cat['IntrinsicSNR']
            else:
                IntrinsicSNR = [None] * len(freq)

            if 'record' in sub_cat.dtype.names:
                record = sub_cat['record']
            else:
                record = [None] * len(freq)

            if 'evidence' in sub_cat.dtype.names:
                evidence = sub_cat['evidence']
            else:
                evidence = [None] * len(freq)

            sources[team] = ColumnDataSource(dict(
                x=freq,
                y=SNR,
                freq_err=freq_err,
                Amplitude=Amp,
                Err_Amplitude=Amp_err,
                M_Chirp=MChirp,
                fdot=Freqderive,
                fdot_err=Freqderive_err,
                IniPhase=IniPhase,
                IniPhase_err=IniPhase_err,
                legend=[team] * len(freq),
                EclipticLongitude=EclLon,
                EclipticLongitude_err=EclLon_err,
                EclipticLatitude=EclLat,
                EclipticLatitude_err=EclLat_err,
                Inclination=Inc,
                Inclination_err=Inc_err,
                index=Index,
                Polarization=Pol,
                Polarization_err=Pol_err,
                record=record,
                evidence=evidence,
                DL=DL / 1e3 / pc,
                IntrinsicSNR=IntrinsicSNR
            ))

        return sources
    def create_injection_source(self):
        """
        Create a Bokeh ColumnDataSource for injection data.

        Returns:
        - ColumnDataSource: Source containing injection data for plotting.
        """
        if self.injected_reduce_data.empty:
            print("Injected data is empty. Cannot create source.")
            return None

        dfINJ = self.injected_reduce_data
        Amp_INJ = dfINJ['Amplitude']
        freq_INJ = dfINJ['Frequency']
        IniPhase_INJ = dfINJ['phi']
        EclLon_INJ = dfINJ['lon']
        Freqderive_INJ = dfINJ['fdot']
        Inc_INJ = dfINJ['iota']
        Index_INJ = np.arange(len(Inc_INJ))
        EclLat_INJ = dfINJ['lat']
        Pol_INJ = dfINJ['Pol']
        DL_INJ = 5 * abs(Freqderive_INJ)*c / (48 * Amp_INJ * np.pi**2 * freq_INJ**3)
        hc_INJ = self.analysis.hc_approx(Amp_INJ, EclLon_INJ, Inc_INJ, freq_INJ)
        SNR_INJ = hc_INJ / self.analysis.Sn(freq_INJ)
        MChirp_INJ = (c**3 /G) * ((5/96) * (np.pi**-8/3) * (freq_INJ**-11/3) * abs(Freqderive_INJ))**(3/5)/Msun

        source_INJ = ColumnDataSource(data=dict(
            x=freq_INJ,
            y=SNR_INJ,
            freq_err=[None] * len(freq_INJ),
            Amplitude=Amp_INJ,
            Err_Ampitude=[None] * len(freq_INJ),
            M_Chirp=MChirp_INJ,
            fdot=Freqderive_INJ,
            fdot_err=[None] * len(freq_INJ),
            IniPhase=IniPhase_INJ,
            IniPhase_err=[None] * len(freq_INJ),
            legend=["INJ"] * len(freq_INJ),
            EclipticLongitude=EclLon_INJ,
            EclipticLongitude_err=[None] * len(freq_INJ),
            EclipticLatitude=EclLat_INJ,
            EclipticLatitude_err=[None] * len(freq_INJ),
            Inclination=Inc_INJ,
            Inclination_err=[None] * len(freq_INJ),
            index=Index_INJ,
            Polarization=Pol_INJ,
            Polarization_err=[None] * len(freq_INJ),
            record=[None] * len(freq_INJ),
            evidence=[None] * len(freq_INJ),
            DL=DL_INJ / 1e3 /pc,
            IntrinsicSNR=[None] * len(freq_INJ)
        ))

        return source_INJ

    def plot_snr_vs_frequency(self, sources, output_file_path, close=True):
        """
        Generate an interactive Bokeh plot for SNR vs Frequency.

        Parameters:
        - sources (dict): Dictionary of Bokeh ColumnDataSource objects for each submission.
        - output_file_path (str): Path to save the generated HTML file.
        """
        #curdoc().clear()
        TOOLS = "hover,crosshair,pan,wheel_zoom,zoom_in,zoom_out,box_zoom,undo,redo,reset,tap,save,box_select,poly_select,lasso_select,help"

        fig = figure(
            title='Signal to Noise', 
            width=1600, 
            height=1000, 
            x_axis_type='log', 
            y_axis_type='log', 
            tools=TOOLS
        )
      
       # Cloner chaque ColumnDataSource pour éviter l'erreur de document multiple
        cloned_sources = {
            name: ColumnDataSource(data=dict(source.data))
            for name, source in sources.items()
        }
        
        scatters = {}
        for team_name, source in cloned_sources.items():
            color_name = self.colorsub(team_name)
            scatters[team_name] = fig.scatter(
                'x', 'y',
                marker='x', 
                size=8, 
                line_color=color_name, 
                legend_label=team_name, 
                source=source
                )
        
        # Hover tool
        renderers = list(scatters.values())
        scatter_hover_tool = HoverTool(
            renderers=renderers, #[scatter_USA, scatter_APC, scatter_ETH, scatter_GEE, scatter_AEI],
            tooltips=[
                ("Team", "@legend"),
                ("Frequency", "@x"),
                ("SNR", "@y"),
                ("Amplitude", "@Amplitude"),
                ("Mc in Msun", "@M_Chirp"),
                ("Initial Phase", "@IniPhase"),
                ("Ecliptic Longitude", "@EclipticLongitude"),
                ("Ecliptic Latitude", "@EclipticLatitude"),
                ("Inclination", "@Inclination"),
                ("Index", "@index"),
                ("Polarization", "@Polarization"),
                ("Record", "@record"),
                ("Evidence", "@evidence"),
                ("DL in kpc", "@DL"),
                ("Intrinsic SNR", "@IntrinsicSNR"),
                ("fdot", "@fdot"),
                ("fdot Error", "@fdot_err"),
                ("Amplitude Error", "@Err_Amplitude"),
                ("Ecliptic Longitude Error", "@EclipticLongitude_err"),
                ("Ecliptic Latitude Error", "@EclipticLatitude_err"),
                ("Inclination Error", "@Inclination_err"),
                ("Polarization Error", "@Polarization_err"),
                ("IniPhase Error", "@IniPhase_err"),
            ]
        )
        fig.add_tools(scatter_hover_tool)

        fig.grid.grid_line_color = 'black'
        fig.grid.grid_line_alpha = 0.2
        fig.xaxis.axis_label = 'Frequency [Hz]'
        fig.yaxis.axis_label = 'SNR'

        legend_items = [
            LegendItem(label=team_name, renderers=[renderer])
            for team_name, renderer in scatters.items()
        ]

        fig.add_layout(Legend(items=legend_items), 'right')

        output_file(output_file_path)
        show(column(fig))


        
    def plot_amplitude_recoveries(self, sources_GBs, source_INJ, output_file_path):
        """
        Generate an interactive Bokeh plot for amplitude recoveries.

        Parameters:
        - sources_GBs (dict): Dictionary of Bokeh ColumnDataSource objects for each submission (e.g., 'USA', 'APC', etc.).
        - source_INJ (ColumnDataSource): Bokeh ColumnDataSource object for injection data.
        - output_file_path (str): Path to save the generated HTML file.
        """
        #curdoc().clear()
        TOOLS = "hover,crosshair,pan,wheel_zoom,zoom_in,zoom_out,box_zoom,undo,redo,reset,tap,save,box_select,poly_select,lasso_select,help"
        
        fig = figure(
            title='Amplitude Recoveries', 
            width=1600, 
            height=1000, 
            x_axis_type='log', 
            y_axis_type='log', 
            tools=TOOLS
        )

        # Cloner les sources pour éviter l'erreur "already in a doc"
        cloned_inj = ColumnDataSource(data=dict(source_INJ.data))
        cloned_GBs = {
            team: ColumnDataSource(data=dict(source.data))
            for team, source in sources_GBs.items()
        }
        
        scatters = {}
    
        # Scatter pour l'injection
        scatters['INJ'] = fig.scatter(
            'x', 'y', 
            marker='x', 
            size=8, 
            line_color='black', 
            legend_label="INJ", 
            source=cloned_inj
        )
        
        # Scatter pour chaque équipe
        for team_name, source in cloned_GBs.items():
            color_name = self.colorsub(team_name)
            scatters[team_name] = fig.scatter(
                'x', 'y', 
                marker='x', 
                size=8, 
                line_color=color_name,
                legend_label=team_name, 
                source=source
            )
        
        # Hover tool
        renderers = list(scatters.values())
        scatter_hover_tool = HoverTool(
            renderers=renderers, #[scatter_INJ, scatter_USA, scatter_APC, scatter_ETH, scatter_GEE, scatter_AEI], 
            tooltips=[
                ("Team", "@legend"),
                ("Frequency", "@x"),
                ("SNR", "@y"),
                ("Amplitude", "@Amplitude"),
                ("Mc in Msun", "@M_Chirp"),
                ("Initial Phase", "@IniPhase"),
                ("Ecliptic Longitude", "@EclipticLongitude"),
                ("Ecliptic Latitude", "@EclipticLatitude"),
                ("Inclination", "@Inclination"),
                ("Index", "@index"),
                ("Polarization", "@Polarization"),
                ("Record", "@record"),
                ("Evidence", "@evidence"),
                ("DL in kpc", "@DL"),
                ("Intrinsic SNR", "@IntrinsicSNR"),
                ("fdot", "@fdot"),
                ("fdot Error", "@fdot_err"),
                ("Amplitude Error", "@Err_Amplitude"),
                ("Ecliptic Longitude Error", "@EclipticLongitude_err"),
                ("Ecliptic Latitude Error", "@EclipticLatitude_err"),
                ("Inclination Error", "@Inclination_err"),
                ("Polarization Error", "@Polarization_err"),
                ("IniPhase Error", "@IniPhase_err"),
            ]
        )
        fig.add_tools(scatter_hover_tool)

        fig.grid.grid_line_color = 'black'
        fig.grid.grid_line_alpha = 0.2
        fig.xaxis.axis_label = 'Frequency [Hz]'
        fig.yaxis.axis_label = 'SNR'
        
        legend_items = [
            LegendItem(label=team_name, renderers=[renderer])
            for team_name, renderer in scatters.items()
        ]
       
        fig.add_layout(Legend(items=legend_items), 'right')

        output_file(output_file_path)
        show(column(fig))

           
            
    def plot_fdoubledot_vs_frequency(self, GBs, output_file_path, close=True):
        """
        Generate subplots for fdoubledot vs frequency for each GBEval instance.

        Parameters:
        - GBs (list): List of GBEval instances (e.g., [gb_apc, gb_usa, gb_eth, gb_gee, gb_aei]).
        - output_file_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig, axes = plt.subplots(2, 3, figsize=(18, 12))
        axes = axes.flatten()

        for i, gb in enumerate(GBs):
            freq = gb.sub_cat['Frequency']
            fdot = gb.sub_cat['FrequencyDerivative']
            fdoubledot = 11 / 3 * abs(fdot)**2 / freq
            color = self.colorsub(gb.team)

            ax = axes[i]
            ax.scatter(freq, fdoubledot, marker='.', color=color, label=gb.team)
            ax.grid(True, which="both", ls="-")
            ax.set_xscale('log')
            ax.set_yscale('log')
            ax.set_xlabel(r'$f$')
            ax.set_title(f'{gb.team}')
            if i % 3 == 0:
                ax.set_ylabel(r'$\ddot{f}$')
            ax.legend()
        for j in range(len(GBs), len(axes)):
            fig.delaxes(axes[j])
        plt.tight_layout()
        plt.savefig(output_file_path)
        if close:
            plt.close()
        else:
            plt.show()

    def plot_fdoubledot_vs_fdot(self, GBs, output_file_path, close=True):
        """
        Generate subplots for fdoubledot vs frequency for each GBEval instance.

        Parameters:
        - GBs (list): List of GBEval instances (e.g., [gb_apc, gb_usa, gb_eth, gb_gee, gb_aei]).
        - output_file_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig, axes = plt.subplots(2, 3, figsize=(18, 12))
        axes = axes.flatten()

        for i, gb in enumerate(GBs):
            freq = gb.sub_cat['Frequency']
            fdot = gb.sub_cat['FrequencyDerivative']
            fdoubledot = 11 / 3 * abs(fdot)**2 / freq
            color = self.colorsub(gb.team)
            ax = axes[i]
            ax.scatter(fdot, fdoubledot, marker='.', color=color, label=gb.team)
            ax.grid(True, which="both", ls="-")
            ax.set_xscale('log')
            ax.set_yscale('log')
            ax.set_xlabel(r'$|\dot{f}|$')
            ax.set_title(f'{gb.team}')
            if i % 3 == 0:
                ax.set_ylabel(r'$\ddot{f}$')
            ax.legend()
        for j in range(len(GBs), len(axes)):
            fig.delaxes(axes[j])
        plt.tight_layout()
        plt.savefig(output_file_path)
        if close:
            plt.close()
        else:
            plt.show()
            
    def plot_fdot_vs_frequencysubplot(self, GBs, output_file_path, close=True):
        """
        Generate subplots for fdoubledot vs frequency for each GBEval instance.

        Parameters:
        - GBs (list): List of GBEval instances (e.g., [gb_apc, gb_usa, gb_eth, gb_gee, gb_aei]).
        - output_file_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig, axes = plt.subplots(2, 3, figsize=(18, 12))
        axes = axes.flatten()

        for i, gb in enumerate(GBs):
            freq = gb.sub_cat['Frequency']
            fdot = gb.sub_cat['FrequencyDerivative']
            color = self.colorsub(gb.team)
            ax = axes[i]
            ax.scatter(freq, fdot, marker='.', color=color, label=gb.team)
            ax.grid(True, which="both", ls="-")
            ax.set_xscale('log')
            ax.set_yscale('log')
            ax.set_xlabel(r'$f$')
            ax.set_title(f'{gb.team}')
            if i % 3 == 0:
                ax.set_ylabel(r'$\dot{f}$')
            ax.legend()
        for j in range(len(GBs), len(axes)):
            fig.delaxes(axes[j])
        plt.tight_layout()
        plt.savefig(output_file_path)
        if close:
            plt.close()
        else:
            plt.show()

    def plot_iota_vs_amplitudesubplot(self, GBs, output_file_path, close=True):
        """
        Generate subplots for inclination vs amplitude for each GBEval instance.

        Parameters:
        - GBs (list): List of GBEval instances (e.g., [gb_apc, gb_usa, gb_eth, gb_gee, gb_aei]).
        - output_file_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        fig, axes = plt.subplots(2, 3, figsize=(18, 12))
        axes = axes.flatten()

        for i, gb in enumerate(GBs):
            Ampl = gb.sub_cat['Amplitude']
            iota = gb.sub_cat['Inclination']
            color = self.colorsub(gb.team)
            ax = axes[i]
            ax.scatter(Ampl, iota, marker='.', color=color, label=gb.team)
            ax.grid(True, which="both", ls="-")
            ax.set_xscale('log')
            ax.set_xlabel(r'$A$')
            ax.set_title(f'{gb.team}')
            if i % 3 == 0:
                ax.set_ylabel(r'$\iota$')
            ax.legend()
        for j in range(len(GBs), len(axes)):
            fig.delaxes(axes[j])
        plt.tight_layout()
        plt.savefig(output_file_path)
        if close:
            plt.close()
        else:
            plt.show()
                    
    def plot_snr_levels(self, GBs, output_folder, close=True):
        """
        Generate a plot of SNR levels for a specific team, showing amplitude recoveries.

        Parameters:
        - gb (GBEval): GBEval instance for the team (e.g., gb_apc).
        - frequencies (array-like): Array of frequency values.
        - output_path (str): Path to save the generated plot.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        levelSNRmin = np.array([0, 7, 20, 50, 100])
        levelSNRmax = np.array([7, 20, 50, 100, 800])
        colors = ['b', 'g', 'r', 'c', 'm']
        for gb in GBs:
            fig = plt.figure(figsize=(19, 15))
            for i in range(len(colors)):
                cutoff = (gb.sub_cat['snr'] > levelSNRmin[i]) & (gb.sub_cat['snr'] < levelSNRmax[i])
                plt.scatter( gb.sub_cat['Frequency'][cutoff], gb.sub_cat['Amplitude'][cutoff], s=100, marker='.', color=colors[i], label=f"SNR $\in$ [{levelSNRmin[i]}, {levelSNRmax[i]}] Nb: {len(gb.sub_cat['Frequency'][cutoff])}")
            plt.grid(True, which="both", ls="-")
            plt.xscale('log')
            plt.yscale('log')
            plt.xlabel('Frequency [Hz]')
            plt.ylabel('Amplitude Recoveries')
            plt.legend()
            output_path = os.path.join(output_folder, f"{gb.team}_SNR_level.png")
            plt.savefig(output_path)
            if close:
                plt.close()
            else:
                plt.show()
        
    def plot_snr_scatter(self, GBs, output_folder, close=True):
        """
        Generate scatter plots of SNR vs amplitude recoveries for all teams.

        Parameters:
        - GBs (list): List of GBEval instances (e.g., [gb_apc, gb_usa, gb_eth, gb_gee, gb_aei]).
        - output_folder (str): Path to the folder where the plots will be saved.
        - close (bool): If True, closes the plots after saving. If False, displays the plots.
        """
        for gb in GBs:
            freq = gb.sub_cat['Frequency']
            amp = gb.sub_cat['Amplitude']
            snr = gb.sub_cat['snr']
            fig = plt.figure(figsize=(15, 8))
            scatter = plt.scatter(freq, amp, c=l10(snr), cmap='plasma', s=50, label=gb.team)
            cbar = plt.colorbar(scatter, label=r'$\log_{10}(SNR)$')
            plt.grid(True, which="both", ls="-")
            plt.xscale('log')
            plt.yscale('log')
            plt.xlabel('Frequency [Hz]')
            plt.ylabel('Amplitude Recoveries')
            plt.legend()
            output_path = os.path.join(output_folder, f"{gb.team}_SNR.png")
            plt.savefig(output_path)
            if close:
                plt.close()
            else:
                plt.show()
        
    def plot_snr_overlap(self, GBs, output_folder, thresh, close=True):
        """
        Generate scatter plots for each GBEval instance based on overlap threshold and SNR levels.

        Parameters:
        - GBs (list): List of GBEval instances (e.g., [gb_usa, gb_eth, gb_apc, gb_aei, gb_gee]).
        - output_folder (str): Path to save the generated plots.
        - thresh (list): List of overlap thresholds.
        - close (bool): If True, closes the plot after saving. If False, displays the plot.

        Returns:
        - np.ndarray: Array `SNR_Overlap` containing the count of injections meeting the criteria.
        """
        levelSNRmin = ar([0,7,20,50,100])
        levelSNRmax = ar([7,20,50,100,800])	
        colors=['b', 'g', 'r', 'c', 'm']		

        if not os.path.exists(output_folder):
            os.makedirs(output_folder)
        SNR_Overlap = np.zeros((len(thresh), len(GBs), len(levelSNRmin)))
        for k, thr in enumerate(thresh):
            for j, gb in enumerate(GBs):
                fig = plt.figure(figsize=(19, 15))
                plt.title(gb.team + r' ${\cal O} = $' + str(thr))
                for i, color in enumerate(colors):
                    cutoff = (ar(gb.get_max_overlap()) > thr) & (gb.inj_cat["snr"] > levelSNRmin[i]) & (gb.inj_cat["snr"] < levelSNRmax[i])
                    plt.scatter(gb.inj_cat["Frequency"][cutoff], gb.inj_cat["Amplitude"][cutoff], s=100, marker='.', color=color, label=f'SNR $\in$ [{levelSNRmin[i]}, {levelSNRmax[i]}] Nb: {len(gb.inj_cat["Frequency"][cutoff])}')
                    SNR_Overlap[k, j, i] = len(gb.inj_cat["Frequency"][cutoff])
                plt.grid(True, which="both", ls="-")
                plt.xscale('log')
                plt.yscale('log')
                plt.xlabel('Frequency [Hz]')
                plt.ylabel('Amplitude Recoveries')
                plt.legend()
                output_path = os.path.join(output_folder,f'SNR_level_Injection_O_{thr}_{gb.team}.png')
                plt.savefig(output_path)
                if close: plt.close()
                else: plt.show()
        return SNR_Overlap

    def plot_snr_overlap_histograms(self, SNR_Overlap, output_folder, name_thresh, GBs, close=True):
        """
        Generate bar plots for SNR overlap counts at different threshold levels.

        Parameters:
        - SNR_Overlap (np.ndarray): Array containing counts of injections per threshold and team.
        - output_folder (str): Path to save the generated plots.
        - name_thresh (list): List of threshold names.
        - GBs (list): List of GBEval instances (e.g., [gb_usa, gb_eth, gb_apc, gb_aei, gb_gee]).
        - close (bool): If True, closes the plot after saving. If False, displays the plot.
        """
        if not os.path.exists(output_folder): os.makedirs(output_folder)
        levelSNRmin = ar([0,7,20,50,100])
        levelSNRmax = ar([7,20,50,100,800])	
        for k, thr in enumerate(name_thresh):
            data = SNR_Overlap[k]
            fig = plt.figure(figsize=(30, 30))
            plt.title(r'${\cal O} = $' + str(thr), fontsize=30)
            num_columns = len(data[0])
            column_indices = np.arange(num_columns) * 1.5
            for i, gb in enumerate(GBs):
                color = self.colorsub(gb.team) 
                plt.bar(column_indices + i * 0.2, data[i], width=0.2, color=color, label=gb.team)
                for x, y in zip(column_indices + i * 0.2, data[i]):
                    plt.text(x, y, str(int(y)), ha='center', va='bottom', color=color, fontsize=20)
            xtick_positions = np.arange(len(levelSNRmax)) * 1.5
            xtick_labels = [r'SNR $\in$ [' + str(min) + ', ' + str(max) + ']' for min, max in zip(levelSNRmin, levelSNRmax)]
            plt.xticks(xtick_positions, xtick_labels, rotation=45, ha='right', fontsize=25)
            plt.tick_params(axis='x', bottom=False)
            plt.yticks(fontsize=25)
            plt.xlabel('SNR Ranges', fontsize=30)
            plt.ylabel('Count', fontsize=30)
            plt.legend(loc='best', fontsize=30)
            output_path = os.path.join(output_folder, f'Injection_O_{thr}.png')
            plt.savefig(output_path)
            if close: plt.close()
            else: plt.show()


    def plot_confidence_contours(self, team_name, N_sub, save_path=None):
        """
        Generate and save confidence contour plots with posterior data for a specific team.

        This function creates two subplots:
        - A full-sky view showing the entire posterior distribution.
        - A zoomed-in view focused on the region of interest.

        Parameters:
        - team_name (str): The name of the team (e.g., 'apc-l2it').
        - N_sub (int): Index of the submission to highlight.
        - save_path (str, optional): Path to save the figure. If None, it defaults to `Figures/Vizualisation/Contours/`.

        Saves:
        - A PNG file containing both the full-sky and zoomed-in confidence contours.
        """
        gb = self.GB_dict[team_name]
        if team_name == 'erebor':
            pdf = gb.get_pdf(i_sub = N_sub+1)
        else:
            pdf = gb.get_pdf(i_sub = N_sub)
        if pdf is None:
            return    
        Lon = np.mod(pdf['EclipticLongitude'] * 180 / np.pi + 180, 360) - 180
        Lat = pdf['EclipticLatitude'] * 180 / np.pi

        Lon_table, Lat_table = np.mod(gb.sub_cat['EclipticLongitude'][N_sub] * 180 / np.pi + 180, 360) - 180, gb.sub_cat['EclipticLatitude'][N_sub] * 180 / np.pi
        SNR_table = np.round(gb.sub_cat['snr'][N_sub], 2)
        A_table = gb.sub_cat['Amplitude'][N_sub]
        f_table = np.round(gb.sub_cat['Frequency'][N_sub], 4)
        xy = np.vstack([Lon, Lat])
        kde = gaussian_kde(xy)

        xmin, xmax = Lon.min(), Lon.max()
        ymin, ymax = Lat.min(), Lat.max()

        X, Y = np.meshgrid(np.linspace(xmin, xmax, 300), np.linspace(ymin, ymax, 150))
        positions = np.vstack([X.ravel(), Y.ravel()])
        Z = np.reshape(kde(positions), X.shape)

        density_sorted = np.sort(Z.ravel())[::-1]
        cumsum_density = np.cumsum(density_sorted) / np.sum(density_sorted)
        levels = [0.5, 0.6, 0.68, 0.8, 0.95]
        level_values = np.array([density_sorted[np.searchsorted(cumsum_density, l)] for l in levels])
        level_values = np.sort(np.unique(level_values))

        colors = ["blue", "green", "yellow", "orange", "red"]

        fig, axes = plt.subplots(1, 2, figsize=(22, 10))

        ax1 = axes[0]
        contour1 = ax1.contour(X, Y, Z, levels=level_values, colors=colors, linewidths=1.5)
        ax1.scatter(np.mod(gb.sub_cat['EclipticLongitude'] * 180 / np.pi + 180, 360) - 180, gb.sub_cat['EclipticLatitude'] * 180 / np.pi, color=self.colorsub(gb.team), s=1, alpha=0.1, label=f"All source {gb.team}")
        ax1.scatter(Lon, Lat, color="black", s=2, alpha=0.6, label="Posterior")
        legend_elements = [Line2D([0], [0], color=color, lw=2, label= "confidence proba " + f"{int(l*100)}" + r'$\%$' ) for l, color in zip(levels[::-1], colors[::-1])]
        #legend_elements.append(Line2D([0], [0], color="black", marker="o", linestyle="None", markersize=5, label="Posterior"))
        legend_elements.append(Line2D([0], [0], color=self.colorsub(gb.team), marker="o", linestyle="None", markersize=5, label=f"All source {gb.team}"))

        ax1.legend(handles=legend_elements)
        ax1.set_xlim((180, -180))
        ax1.set_ylim((-90, 90))
        ax1.set_xlabel("Ecliptic Longitude (degrees)")
        ax1.set_ylabel("Ecliptic Latitude (degrees)")
        ax1.grid(True, linestyle="dotted")
        #plt.title(f"Confidence Contours with Posterior: Team {gb.team}")

        ax2 = axes[1]
        contour2 = ax2.contour(X, Y, Z, levels=level_values, colors=colors, linewidths=1.5)
        ax2.scatter(Lon, Lat, color="black", s=2, alpha=0.6, label="Posterior")
        ax2.scatter(Lon_table, Lat_table, color="red", marker="*", s=100, label=f"Candidate Table Value {N_sub}")
        #legend_elements_no_candidate = [Line2D([0], [0], color=color, lw=2, label="confidence proba " + f"{int(l*100)}" + r'$\%$') for l, color in zip(levels[::-1], colors[::-1])]
        #legend_elements_no_candidate.append(Line2D([0], [0], color="black", marker="o", linestyle="None", markersize=5, label="Posterior"))
        
        legend_elements_no_candidate = [Line2D([0], [0], color="black", marker="o", linestyle="None", markersize=5, label="Posterior")]
        legend_elements_no_candidate.append(Line2D([0], [0], color="red", marker="*", linestyle="None", markersize=10, label=f"Candidate Table Value {N_sub}"))
        ax2.legend(handles=legend_elements_no_candidate)
        ax2.set_xlabel("Ecliptic Longitude (degrees)")
        ax2.set_ylabel("Ecliptic Latitude (degrees)")
        ax2.grid(True, linestyle="dotted")
        plt.suptitle(f"Confidence Contours with Posterior: Team {gb.team}: SNR = {SNR_table}, f,A = [{f_table} Hz, {A_table:.2e}]")
        if not os.path.exists(os.path.join(save_path, team_name)):
            os.makedirs(os.path.join(save_path, team_name))   
        figure_filename = os.path.join(save_path, team_name, f"Confidence_Contours_{team_name}_Nsub{N_sub}.png")
        fig.tight_layout()
        plt.savefig(figure_filename, dpi=300)
        plt.close()
            
    def plot_confidence_contours_injection(self, team_name, N_cat, src_load_cat, save_path=None):
        """
        Generate and save confidence contour plots with posterior data for a specific team.

        This function creates two subplots:
        - A full-sky view showing the entire posterior distribution.
        - A zoomed-in view focused on the region of interest.

        Parameters:
        - team_name (str): The name of the team (e.g., 'apc-l2it').
        - N_cat (int): Index of the catalogue line.
        - save_path (str, optional): Path to save the figure. If None, it defaults to `Figures/Vizualisation/Contours/`.

        Saves:
        - A PNG file containing both the full-sky and zoomed-in confidence contours.
        """
        Cat_sub_inj = pd.read_csv(src_load_cat)
        Cat_inj = pd.read_csv(f"{self.workdir}/DATA_error_from_posterior/Full_SNR_reduce.csv")
        Index_cat_sub = Cat_sub_inj['Index_cat_1'][N_cat]
        Index_cat_inj = Cat_sub_inj['Index_cat_2'][N_cat]
        gb = self.GB_dict[team_name]
        if team_name == 'erebor':
            pdf = gb.get_pdf(i_sub = Index_cat_sub+1)
        else:
            pdf = gb.get_pdf(i_sub = Index_cat_sub)
        if pdf is None:
            return    
        Lon = np.mod(pdf['EclipticLongitude'] * 180 / np.pi + 180, 360) - 180
        Lat = pdf['EclipticLatitude'] * 180 / np.pi

        Lon_table, Lat_table = np.mod(gb.sub_cat['EclipticLongitude'][Index_cat_sub] * 180 / np.pi + 180, 360) - 180, gb.sub_cat['EclipticLatitude'][Index_cat_sub] * 180 / np.pi
        Lon_injec, Lat_injec = np.mod(Cat_inj['lon'][Index_cat_inj] * 180 / np.pi + 180, 360) - 180, Cat_inj['lat'][Index_cat_inj] * 180 / np.pi
        SNR_table = np.round(gb.sub_cat['snr'][Index_cat_sub], 2)
        A_table = gb.sub_cat['Amplitude'][Index_cat_sub]
        f_table = np.round(gb.sub_cat['Frequency'][Index_cat_sub], 4)
        
        xy = np.vstack([Lon, Lat])
        kde = gaussian_kde(xy)

        xmin, xmax = Lon.min(), Lon.max()
        ymin, ymax = Lat.min(), Lat.max()

        X, Y = np.meshgrid(np.linspace(xmin, xmax, 300), np.linspace(ymin, ymax, 150))
        positions = np.vstack([X.ravel(), Y.ravel()])
        Z = np.reshape(kde(positions), X.shape)

        density_sorted = np.sort(Z.ravel())[::-1]
        cumsum_density = np.cumsum(density_sorted) / np.sum(density_sorted)
        levels = [0.5, 0.6, 0.68, 0.8, 0.95]
        level_values = np.array([density_sorted[np.searchsorted(cumsum_density, l)] for l in levels])
        level_values = np.sort(np.unique(level_values))

        colors = ["blue", "green", "yellow", "orange", "red"]

        fig, axes = plt.subplots(1, 2, figsize=(22, 10))
        plt.suptitle(f"Confidence Contours with Posterior: Team {gb.team}: SNR = {SNR_table}, f,A = [{f_table} Hz, {A_table:.2e}]")
        ax1 = axes[0]
        contour1 = ax1.contour(X, Y, Z, levels=level_values, colors=colors, linewidths=1.5)
        ax1.scatter(np.mod(gb.sub_cat['EclipticLongitude'] * 180 / np.pi + 180, 360) - 180, gb.sub_cat['EclipticLatitude'] * 180 / np.pi, color=self.colorsub(gb.team), s=1, alpha=0.1, label=f"All source {gb.team}")
        ax1.scatter(Lon, Lat, color="black", s=2, alpha=0.6, label="Posterior")
        legend_elements = [Line2D([0], [0], color=color, lw=2, label= "confidence proba " + f"{int(l*100)}" + r'$\%$' ) for l, color in zip(levels[::-1], colors[::-1])]
        #legend_elements.append(Line2D([0], [0], color="black", marker="o", linestyle="None", markersize=5, label="Posterior"))
        legend_elements.append(Line2D([0], [0], color=self.colorsub(gb.team), marker="o", linestyle="None", markersize=5, label=f"All source {gb.team}"))

        ax1.legend(handles=legend_elements)
        ax1.set_xlim((180, -180))
        ax1.set_ylim((-90, 90))
        ax1.set_xlabel("Ecliptic Longitude (degrees)")
        ax1.set_ylabel("Ecliptic Latitude (degrees)")
        ax1.grid(True, linestyle="dotted")
        #plt.title(f"Confidence Contours with Posterior: Team {gb.team}")

        ax2 = axes[1]
        contour2 = ax2.contour(X, Y, Z, levels=level_values, colors=colors, linewidths=1.5)
        ax2.scatter(Lon, Lat, color="black", s=2, alpha=0.6, label="Posterior")
        ax2.scatter(Lon_table, Lat_table, color="red", marker="*", s=200, label=f"Candidate Table Value {Index_cat_sub}")
        ax2.scatter(Lon_injec, Lat_injec, color="orange", marker="*", s=200, label=f"Injected Source {Index_cat_inj}")
        #legend_elements_no_candidate = [Line2D([0], [0], color=color, lw=2, label="confidence proba " + f"{int(l*100)}" + r'$\%$') for l, color in zip(levels[::-1], colors[::-1])]
        #legend_elements_no_candidate.append(Line2D([0], [0], color="black", marker="o", linestyle="None", markersize=5, label="Posterior"))
        
        legend_elements_no_candidate = [Line2D([0], [0], color="black", marker="o", linestyle="None", markersize=5, label="Posterior")]
        legend_elements_no_candidate.append(Line2D([0], [0], color="red", marker="*", linestyle="None", markersize=10, label=f"Candidate Table Value {Index_cat_sub}"))
        legend_elements_no_candidate.append(Line2D([0], [0], color="orange", marker="*", linestyle="None", markersize=10, label=f"Injected Source {Index_cat_inj}"))
        ax2.legend(handles=legend_elements_no_candidate)
        ax2.set_xlabel("Ecliptic Longitude (degrees)")
        ax2.set_ylabel("Ecliptic Latitude (degrees)")
        ax2.grid(True, linestyle="dotted")
        #plt.title(f"Team {gb.team}: SNR = {SNR_table}")
        if not os.path.exists(os.path.join(save_path, team_name)):
            os.makedirs(os.path.join(save_path, team_name))   
        figure_filename = os.path.join(save_path, team_name, f"Confidence_Contours_{team_name}_Nsub{Index_cat_sub}.png")
        fig.tight_layout()
        plt.savefig(figure_filename, dpi=300)
        plt.close()        
        
    def plot_confidence_contours_vgb(self, team_name, N_cat, Cat_sub_vgb, save_path=None):
        """
        Generate and save confidence contour plots with posterior data for a specific team.

        This function creates two subplots:
        - A full-sky view showing the entire posterior distribution.
        - A zoomed-in view focused on the region of interest.

        Parameters:
        - team_name (str): The name of the team (e.g., 'apc-l2it').
        - N_cat (int): Index of the catalogue line.
        - save_path (str, optional): Path to save the figure. If None, it defaults to `Figures/Vizualisation/Contours/`.

        Saves:
        - A PNG file containing both the full-sky and zoomed-in confidence contours.
        """

        Cat_vgb = pd.read_csv(f"{self.workdir}/DATA_error_from_posterior/VGB_full.csv")
        Index_cat_sub = Cat_sub_vgb['Index_cat_2'][N_cat]
        Index_cat_vgb = Cat_sub_vgb['Index_cat_1'][N_cat]
        gb = self.GB_dict[team_name]
        if team_name == 'erebor':
            pdf = gb.get_pdf(i_sub = Index_cat_sub+1)
        else:
            pdf = gb.get_pdf(i_sub = Index_cat_sub)
        if pdf is None:
            return    
        Lon = np.mod(pdf['EclipticLongitude'] * 180 / np.pi + 180, 360) - 180
        Lat = pdf['EclipticLatitude'] * 180 / np.pi
        if all(x == Lon[0] for x in Lon):
            return 
        Lon_table, Lat_table = np.mod(gb.sub_cat['EclipticLongitude'][Index_cat_sub] * 180 / np.pi + 180, 360) - 180, gb.sub_cat['EclipticLatitude'][Index_cat_sub] * 180 / np.pi
        Lon_vgb, Lat_vgb = np.mod(Cat_vgb['lon'][Index_cat_vgb] * 180 / np.pi + 180, 360) - 180, Cat_vgb['lat'][Index_cat_vgb] * 180 / np.pi
        SNR_table = np.round(gb.sub_cat['snr'][Index_cat_sub], 2)
        A_table = gb.sub_cat['Amplitude'][Index_cat_sub]
        f_table = np.round(gb.sub_cat['Frequency'][Index_cat_sub], 4)
        Name_vgb = Cat_vgb['Name'][Index_cat_vgb]

        xy = np.vstack([Lon, Lat])
        kde = gaussian_kde(xy)

        xmin, xmax = Lon.min(), Lon.max()
        ymin, ymax = Lat.min(), Lat.max()

        X, Y = np.meshgrid(np.linspace(xmin, xmax, 300), np.linspace(ymin, ymax, 150))
        positions = np.vstack([X.ravel(), Y.ravel()])
        Z = np.reshape(kde(positions), X.shape)

        density_sorted = np.sort(Z.ravel())[::-1]
        cumsum_density = np.cumsum(density_sorted) / np.sum(density_sorted)
        levels = [0.5, 0.6, 0.68, 0.8, 0.95]
        level_values = np.array([density_sorted[np.searchsorted(cumsum_density, l)] for l in levels])
        level_values = np.sort(np.unique(level_values))

        colors = ["blue", "green", "yellow", "orange", "red"]

        fig, axes = plt.subplots(1, 2, figsize=(22, 10))
        plt.suptitle(f"Confidence Contours with Posterior: Team {gb.team}: SNR = {SNR_table}, f,A = [{f_table} Hz, {A_table:.2e}]")
        ax1 = axes[0]
        contour1 = ax1.contour(X, Y, Z, levels=level_values, colors=colors, linewidths=1.5)
        ax1.scatter(np.mod(gb.sub_cat['EclipticLongitude'] * 180 / np.pi + 180, 360) - 180, gb.sub_cat['EclipticLatitude'] * 180 / np.pi, color=self.colorsub(gb.team), s=1, alpha=0.1, label=f"All source {gb.team}")
        ax1.scatter(Lon, Lat, color="black", s=2, alpha=0.6, label="Posterior")
        legend_elements = [Line2D([0], [0], color=color, lw=2, label= "confidence proba " + f"{int(l*100)}" + r'$\%$' ) for l, color in zip(levels[::-1], colors[::-1])]
        #legend_elements.append(Line2D([0], [0], color="black", marker="o", linestyle="None", markersize=5, label="Posterior"))
        legend_elements.append(Line2D([0], [0], color=self.colorsub(gb.team), marker="o", linestyle="None", markersize=5, label=f"All source {gb.team}"))

        ax1.legend(handles=legend_elements)
        ax1.set_xlim((180, -180))
        ax1.set_ylim((-90, 90))
        ax1.set_xlabel("Ecliptic Longitude (degrees)")
        ax1.set_ylabel("Ecliptic Latitude (degrees)")
        ax1.grid(True, linestyle="dotted")
        #plt.title(f"Confidence Contours with Posterior: Team {gb.team}")

        ax2 = axes[1]
        contour2 = ax2.contour(X, Y, Z, levels=level_values, colors=colors, linewidths=1.5)
        ax2.scatter(Lon, Lat, color="black", s=2, alpha=0.6, label="Posterior")
        ax2.scatter(Lon_table, Lat_table, color="red", marker="*", s=200, label=f"Candidate Table Value {Index_cat_sub}")
        ax2.scatter(Lon_vgb, Lat_vgb, color="orange", marker="*", s=200, label=f"VGB Source {Name_vgb}")
        #legend_elements_no_candidate = [Line2D([0], [0], color=color, lw=2, label="confidence proba " + f"{int(l*100)}" + r'$\%$') for l, color in zip(levels[::-1], colors[::-1])]
        #legend_elements_no_candidate.append(Line2D([0], [0], color="black", marker="o", linestyle="None", markersize=5, label="Posterior"))
        
        legend_elements_no_candidate = [Line2D([0], [0], color="black", marker="o", linestyle="None", markersize=5, label="Posterior")]
        legend_elements_no_candidate.append(Line2D([0], [0], color="red", marker="*", linestyle="None", markersize=10, label=f"Candidate Table Value {Index_cat_sub}"))
        legend_elements_no_candidate.append(Line2D([0], [0], color="orange", marker="*", linestyle="None", markersize=10, label=f"VGB Source {Name_vgb}"))
        ax2.legend(handles=legend_elements_no_candidate)
        ax2.set_xlabel("Ecliptic Longitude (degrees)")
        ax2.set_ylabel("Ecliptic Latitude (degrees)")
        ax2.grid(True, linestyle="dotted")
        #plt.title(f"Team {gb.team}: SNR = {SNR_table}")
        if not os.path.exists(os.path.join(save_path, team_name)):
            os.makedirs(os.path.join(save_path, team_name))   
        figure_filename = os.path.join(save_path, team_name, f"Confidence_Contours_{team_name}_Nsub{Index_cat_sub}_{Name_vgb}.png")
        fig.tight_layout()
        plt.savefig(figure_filename, dpi=300)
        plt.close()

    # def get_sub_indices_in_sub_cat(self, sub_cat, sub):
    #     """
    #     Returns the indices in sub_cat that match the rows in sub.

    #     Parameters:
    #     - sub_cat (np.ndarray): Full submission catalog.
    #     - sub (np.ndarray): Subset from get_single_detection.

    #     Returns:
    #     - np.ndarray: Indices of sub_cat rows corresponding to sub.
    #     """
    #     index_list = []
    #     for row in sub:
    #         matches = np.where([np.all(row == full_row) for full_row in sub_cat])[0]
    #         if len(matches) == 1:
    #             index_list.append(matches[0])
    #         else:
    #             raise ValueError("Sub row not uniquely found in sub_cat.")
    #     return np.array(index_list)

    def get_sub_indices_in_sub_cat(self, sub_cat, sub):
        """
        Returns the indices in sub_cat that match the rows in sub (optimized version with tqdm).

        Parameters:
        - sub_cat (np.ndarray): Full submission catalog.
        - sub (np.ndarray): Subset from get_single_detection.

        Returns:
        - np.ndarray: Indices of sub_cat rows corresponding to sub.
        """
        sub_cat_tuples = [tuple(row) for row in sub_cat]
        sub_cat_index = {row: i for i, row in enumerate(sub_cat_tuples)}
        sub_tuples = [tuple(row) for row in sub]

        index_list = []
        for row in tqdm(sub_tuples, desc="Matching sub to sub_cat", unit="row"):
            if row in sub_cat_index:
                index_list.append(sub_cat_index[row])
            else:
                raise ValueError("Sub row not found in sub_cat.")
        return np.array(index_list)

    # def plot_nsigma_histograms(self, GBs, output_folder, thresh=0.9, close=True):
    #     """
    #     Generate NSigma histograms per parameter and submission from full CSV errors.

    #     Parameters:
    #     - GBs (list): List of GBEval objects.
    #     - output_folder (str): Folder under src_figures where plots are saved.
    #     - thresh (float): Overlap threshold for detection.
    #     - close (bool): Whether to close figures after saving.
    #     """
    #     parameters = ["Frequency", "FrequencyDerivative", "EclipticLatitude", "EclipticLongitude", "Amplitude", "Inclination"]
    #     error_column_map = {"Frequency": "Error_Frequency",
    #                         "FrequencyDerivative": "Error_fdot",
    #                         "EclipticLatitude": "Error_lat",
    #                         "EclipticLongitude": "Error_lon",
    #                         "Amplitude": "Error_Amplitude",
    #                         "Inclination": "Error_iota" }
    #     units_map = {"Frequency": r"[{\rm Hz}]",
    #                  "FrequencyDerivative": r"[{\rm Hz/s}]",
    #                  "Amplitude": "",
    #                  "EclipticLatitude": r"[{\rm rad}]",
    #                  "EclipticLongitude": r"[{\rm rad}]",
    #                  "Inclination": r"[{\rm rad}]"}
    #     save_dir = os.path.join(self.src_figures, output_folder)
    #     os.makedirs(save_dir, exist_ok=True)

    #     figure_all, axes_all = plt.subplots(2, 3, figsize=(18, 6), sharex=True, sharey=True)
    #     for gb in GBs:
    #         team = gb.team
    #         sub_cat = gb.sub_cat
    #         mapped_team = team_swapping[team]
    #         csv_path = os.path.join(self.workdir, "DATA_error_from_posterior", mapped_team + "_full.csv")
    #         error_data = np.genfromtxt(csv_path, delimiter=",", names=True, encoding=None)
    #         color = self.colorsub(team)

    #         inj, sub = gb.get_single_detection(thresh=thresh)
    #         indices = self.get_sub_indices_in_sub_cat(sub_cat, sub)
 
    #         figure, axes = plt.subplots(2, 3, figsize=(18, 6), sharex=True, sharey=True)

    #         for param, ax, ax_all in zip(parameters, axes.flatten(), axes_all.flatten()):
    #             if param in sub_cat.dtype.names and error_column_map[param] in error_data.dtype.names:
    #                 estimated = sub_cat[param][indices]
    #                 errors = error_data[error_column_map[param]][indices]
    #                 injected = inj[param]

    #                 if len(estimated) == len(errors) == len(injected):
    #                     nsigma = (injected - estimated) / errors
    #                     nsigma = nsigma[np.isfinite(nsigma)]

    #                     if len(nsigma) > 0:
    #                         ax.hist(nsigma, bins=100, range=(-8, 8), alpha=0.6, color=color)
    #                         ax.set_title(param)
    #                         ax.grid(True, linestyle='--', alpha=0.5)

    #                         ax_all.hist(nsigma, bins=100, range=(-8, 8), alpha=0.5, label=team, color=color)
    #                         ax_all.set_title(param)
    #                         ax_all.grid(True, linestyle='--', alpha=0.5)

    #         for i, param in enumerate(parameters):
    #             unit = units_map.get(param, "")
    #             if unit:
    #                 axes[1, i % 3].set_xlabel(f"true - est / error {unit}")
    #             else:
    #                 axes[1, i % 3].set_xlabel("true - est / error")
    #             if unit:
    #                 axes_all[1, i % 3].set_xlabel(f"true - est / error {unit}")
    #             else:
    #                 axes_all[1, i % 3].set_xlabel("true - est / error")


    #         for i in range(2):
    #             axes[i, 0].set_ylabel("count")
    #             axes_all[i, 0].set_ylabel("count")

    #         figure.suptitle(f"NSigma per parameter: {team} — {len(indices)} sources recovered")
    #         plt.tight_layout()
    #         figure.savefig(os.path.join(save_dir, f"{team}_nsigma.png"))
    #         figure.savefig(os.path.join(save_dir, f"{team}_nsigma.pdf"))
    #         if close:
    #             plt.close(figure)

    #     handles, labels = axes_all[0, 0].get_legend_handles_labels()
    #     if handles:
    #         axes_all[0, 0].legend(handles=handles, labels=labels)

    #     figure_all.suptitle(f"NSigma per parameter - All submissions (thresh={thresh})")
    #     plt.tight_layout()
    #     figure_all.savefig(os.path.join(save_dir, "nsigma_all_submissions.png"))
    #     figure_all.savefig(os.path.join(save_dir, "nsigma_all_submissions.pdf"))
    #     if close:
    #         plt.close(figure_all)
   
    
    def plot_nsigma_histograms(self, GBs, output_folder, thresh=0.9, close=True):
        
        """
        Generate NSigma histograms per parameter and submission from full CSV errors.

        Parameters
        ----------
        GBs : list
            List of GBEval objects.
        output_folder : str
            Folder under src_figures where plots are saved.
        thresh : float  breakpoint()
            Overlap threshold for detection.
        close : bool
            Whether to close figures after saving.
        """
        parameters = ["Frequency", "FrequencyDerivative", "EclipticLatitude", "EclipticLongitude", "Amplitude", "Inclination"]

        error_column_map = {
            "Frequency": "Error_Frequency",
            "FrequencyDerivative": "Error_fdot",
            "EclipticLatitude": "Error_lat",
            "EclipticLongitude": "Error_lon",
            "Amplitude": "Error_Amplitude",
            "Inclination": "Error_iota"
        }

        latex_labels = {
            "Frequency": r"$\displaystyle\frac{f_{\rm inj} - f_{\rm sub}}{\sigma_f}$",
            "FrequencyDerivative": r"$\displaystyle\frac{\dot{f}_{\rm inj} - \dot{f}_{\rm sub}}{\sigma_{\dot{f}}}$",
            "EclipticLatitude": r"$\displaystyle\frac{\beta_{\rm inj} - \beta_{\rm sub}}{\sigma_\beta}$",
            "EclipticLongitude": r"$\displaystyle\frac{\lambda_{\rm inj} - \lambda_{\rm sub}}{\sigma_\lambda}$",
            "Amplitude": r"$\displaystyle\frac{\mathcal{A}_{\rm inj} - \mathcal{A}_{\rm sub}}{\sigma_\mathcal{A}}$",
            "Inclination": r"$\displaystyle\frac{\iota_{\rm inj} - \iota_{\rm sub}}{\sigma_\iota}$"
        }

        save_dir = os.path.join(self.src_figures, output_folder)
        os.makedirs(save_dir, exist_ok=True)

        figure_all, axes_all = plt.subplots(2, 3, figsize=(18, 6), sharex=True, sharey=True)

        for gb in GBs:
            team = gb.team
            sub_cat = gb.sub_cat
            mapped_team = team_swapping[team]
            csv_path = os.path.join(self.workdir, "DATA_error_from_posterior", mapped_team + "_full.csv")
            error_data = np.genfromtxt(csv_path, delimiter=",", names=True, encoding=None)
            color = self.colorsub(team)
            inj, sub = gb.get_single_detection(thresh=thresh)
           
            indices = self.get_sub_indices_in_sub_cat(sub_cat, sub)
         
            figure, axes = plt.subplots(2, 3, figsize=(18, 6), sharex=True, sharey=True)

            for param, ax, ax_all in zip(parameters, axes.flatten(), axes_all.flatten()):
                if param in sub_cat.dtype.names and error_column_map[param] in error_data.dtype.names:
                    estimated = sub_cat[param][indices]
                    errors = error_data[error_column_map[param]][indices]
                    injected = inj[param]

                    if len(estimated) == len(errors) == len(injected):
                        nsigma = (injected - estimated) / errors
                        nsigma = nsigma[np.isfinite(nsigma)]

                        if len(nsigma) > 0:
                            ax.hist(nsigma, bins=100, range=(-8, 8), alpha=0.6, color=color)
                            ax_all.hist(nsigma, bins=100, range=(-8, 8), alpha=0.5, label=team, color=color)

                            ax.set_title(param)
                            ax.grid(True, linestyle='--', alpha=0.5)
                            ax_all.set_title(param)
                            ax_all.grid(True, linestyle='--', alpha=0.5)
                                
                            ax.xaxis.set_major_locator(ticker.MaxNLocator(nbins=8))
                            ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=6))
                            ax_all.xaxis.set_major_locator(ticker.MaxNLocator(nbins=8))
                            ax_all.yaxis.set_major_locator(ticker.MaxNLocator(nbins=6))
            for ax, param in zip(axes.flatten(), parameters):
                ax.set_xlabel(latex_labels[param], fontsize=14)

            for i in range(2):
                axes[i, 0].set_ylabel("count")

            figure.suptitle(r"$\mathrm{Distribution\ of\ } \frac{\mathrm{injected} - \mathrm{s}}{\mathrm{error}}$ per parameter" + f" {team} — {len(indices)} sources recovered (thresh = {thresh})", fontsize=18)



            plt.tight_layout(pad=0.5)
            plt.tight_layout(h_pad=0.5)
            figure.savefig(os.path.join(save_dir, f"{team}_nsigma.png"), bbox_inches="tight")
            figure.savefig(os.path.join(save_dir, f"{team}_nsigma.pdf"), bbox_inches="tight")
            if close:
                plt.close(figure)

        for ax_all, param in zip(axes_all.flatten(), parameters):
            ax_all.set_xlabel(latex_labels[param], fontsize=14)
        for i in range(2):
            axes_all[i, 0].set_ylabel("count")

        handles, labels = axes_all[0, 0].get_legend_handles_labels()
        if handles:
            figure_all.legend(handles=handles, labels=labels, loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=len(GBs), frameon=True, fontsize=18)

        figure_all.suptitle(r"$\mathrm{Distribution\ of\ } \frac{\mathrm{injected} - \mathrm{recovered}}{\mathrm{error}}$ per parameter" + f" All submissions (thresh = {thresh})", fontsize=18, y=1.04)
        plt.tight_layout(pad=0.5)
        plt.tight_layout(h_pad=0.5)
        figure_all.savefig(os.path.join(save_dir, "nsigma_all_submissions.png"), bbox_inches="tight")
        figure_all.savefig(os.path.join(save_dir, "nsigma_all_submissions.pdf"), bbox_inches="tight")
        if close:
            plt.close(figure_all)

    def plot_completeness_vs_snr(self, GBs, thresh_values=[0.9, 0.7], close=True):
        """
        Plot completeness as a function of SNR for all submissions using get_single_detection.

        Parameters
        ----------
        GBs : list
            List of GBEval objects, one per submission.
        thresh_values : list of float
            List of overlap thresholds to use for detection matching.
        close : bool
            Whether to close the figure after saving (default: True).
        """
        
        SNRS = np.arange(6., 52., 2.)
        fig, axs = plt.subplots(1, len(thresh_values), figsize=(15, 7))
        fig.suptitle("Completeness vs SNR threshold on injected sources", fontsize=16, y=1.03)
        plt.suptitle(r"$\mathrm{Completeness\ vs\ SNR\ threshold\ on\ injected\ sources}$ " + rf"$\mathrm{{SNR\ range: {int(SNRS[0])}\ to\ {int(SNRS[-1])},\ Overlap\ thresholds:\ {thresh_values}}}$", fontsize=15)


        for idx, thresh in enumerate(thresh_values):
            ax = axs[idx] if len(thresh_values) > 1 else axs
            for gb in GBs:
                team = gb.team
                inj_cat = gb.inj_cat
                inj_detected, _ = gb.get_single_detection(thresh=thresh)
                color = self.colorsub(team)
                completeness = []
                for snr in SNRS:
                    total = np.count_nonzero(inj_cat["snr"] > snr)
                    found = np.count_nonzero(inj_detected["snr"] > snr)
                    completeness.append(found / total * 100 if total > 0 else 0.0)

                ax.plot(SNRS, completeness, marker='o', linewidth=1.5, label=team, color=color)
            ax.set_title(r"$\mathrm{Overlap\ threshold:\ }" + f"{thresh}" + r"$", fontsize=13)
            ax.set_xlabel(r"$\mathrm{Injected\ sources\ with\ SNR} > \mathrm{threshold}$", fontsize=15)
            ax.set_ylabel(r"$\mathrm{Completeness\ (\%)}\ \mathrm{of\ injected\ sources\ recovered}$", fontsize=15, labelpad=10)

            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=15, loc="lower right")

        plt.tight_layout(pad=0.5)
        save_dir = os.path.join(self.src_figures, "Completeness")
        os.makedirs(save_dir, exist_ok=True)
        fig.savefig(os.path.join(save_dir, "completeness_vs_snr.png"))
        fig.savefig(os.path.join(save_dir, "completeness_vs_snr.pdf"))
        if close:
            plt.close(fig)

    def plot_cdf_survival_by_submission(self, GBs, snr_thresholds=[6, 8, 10], close=True):
        """
        Plot CDF and survival of max overlap per submission, and a global version.

        Parameters
        ----------
        GBs : list
            List of GBEval objects.
        snr_thresholds : list of float
            SNR thresholds to filter submission catalog.
        close : bool
            Whether to close the figures after saving.
        """
        save_dir = os.path.join(self.src_figures, "Overlap_Distribution")
        os.makedirs(save_dir, exist_ok=True)
        linestyles = {6: "solid", 8: "dashed", 10: "dotted"}
        
        all_curves = {}

        for gb in GBs:
            team = gb.team
            match = gb.match
            sub_snr = gb.sub_cat["snr"]

            max_olap_reverse = np.zeros(len(sub_snr))
            for k, v in match.items():
                for i, o in v:
                    if o > max_olap_reverse[i]:
                        max_olap_reverse[i] = o

            fig, ax = plt.subplots(2, 1, figsize=(12, 9), sharex=True)
            team_curves = {}

            for snr in snr_thresholds:
                mask = sub_snr > snr
                values = max_olap_reverse[mask]

                count, bins = np.histogram(values, bins=1000)
                pdf = count / np.sum(count)
                cdf = np.cumsum(pdf)
                survival = np.sum(count) - np.cumsum(count)

                ax[0].plot(bins[1:], cdf, label=fr"$\mathrm{{SNR}} > {snr}$", color=self.colorsub(team), linestyle=linestyles[snr])
                ax[1].plot(bins[1:], survival, label=fr"$\mathrm{{SNR}} > {snr}$", color=self.colorsub(team), linestyle=linestyles[snr])
                

                team_curves[snr] = (bins[1:], cdf, survival)

            ax[0].set_ylabel(r"Cumulative fraction of recovered sources", fontsize=16)
            ax[1].set_ylabel(r"Surviving number of recovered sources", fontsize=16)
            ax[1].set_xlabel(r"Overlap between submission and injection (best match)", fontsize=16)

            ax[0].legend(fontsize=15)
            ax[0].set_title(rf"$\mathrm{{{team}}}\ \mathrm{{–\ overlap\ distribution}}$", fontsize=16)
            ax[0].grid(True, alpha=0.3)
            ax[1].grid(True, alpha=0.3)
            plt.tight_layout(pad=0.5)
            plt.tight_layout(h_pad=0.5)
            fig.savefig(os.path.join(save_dir, f"{team}_cdf_survival.png"))
            fig.savefig(os.path.join(save_dir, f"{team}_cdf_survival.pdf"))
            if close:
                plt.close(fig)

            all_curves[team] = team_curves

        fig, axs = plt.subplots(len(snr_thresholds), 2, figsize=(16, 12), sharex=True)
        linestyles = {6: "solid", 8: "dashed", 10: "dotted"}
        for i, snr in enumerate(snr_thresholds):
            ax_cdf = axs[i, 0]
            ax_surv = axs[i, 1]
            for gb in GBs:
                team = gb.team
                match = gb.match
                sub_snr = gb.sub_cat["snr"]

                max_olap_reverse = np.zeros(len(sub_snr))
                for k, v in match.items():
                    for idx_sub, olap in v:
                        if olap > max_olap_reverse[idx_sub]:
                            max_olap_reverse[idx_sub] = olap

                mask = sub_snr > snr
                overlaps = max_olap_reverse[mask]
                count, bins = np.histogram(overlaps, bins=1000)
                pdf = count / np.sum(count)
                cdf = np.cumsum(pdf)
                survival = np.sum(count) - np.cumsum(count)

                color = self.colorsub(team)
                linestyle = linestyles[snr]
                ax_cdf.plot(bins[1:], cdf, label=team, color=color, linestyle=linestyle)
                ax_surv.plot(bins[1:], survival, label=team, color=color, linestyle=linestyle)

            ax_cdf.set_title(rf"$\mathrm{{SNR > {snr}}}$ — Cumulative distribution", fontsize=15)
            ax_surv.set_title(rf"$\mathrm{{SNR > {snr}}}$ — Survival function", fontsize=15)

            ax_cdf.set_ylabel(r"Cumulative fraction of recovered sources", fontsize=15)

            ax_surv.set_ylabel(r"Surviving number of recovered sources", fontsize=15)
            ax_cdf.tick_params(axis='both', labelsize=11)
            ax_surv.tick_params(axis='both', labelsize=11)
            ax_cdf.grid(True, alpha=0.3)
            ax_surv.grid(True, alpha=0.3)

        axs[-1, 0].set_xlabel(r"Overlap between submission and injection (best match)", fontsize=15)
        axs[-1, 1].set_xlabel(r"Overlap between submission and injection (best match)", fontsize=15)

        axs[0, 0].legend(loc="best", fontsize=15)

        fig.suptitle(r"Distribution of maximum overlap between recovered and injected sources", fontsize=19)

        plt.tight_layout(pad=0.5)
        plt.tight_layout(h_pad=0.5)

        fig.savefig(os.path.join(save_dir, "all_submissions_cdf_survival.png"))
        fig.savefig(os.path.join(save_dir, "all_submissions_cdf_survival.pdf"))
        if close:
            plt.close(fig)


