import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import h5py
import warnings
from bokeh.models import ColumnDataSource
from bokeh.plotting import figure, output_file, show
from bokeh.models import HoverTool, Legend, LegendItem
from bokeh.layouts import column
from astropy.constants import G, c, M_sun
from numpy import sqrt, sin, pi
import os
from numpy import sqrt, log10, array as l10, ar, zeros 
from numpy import sqrt

curdoc().clear()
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

class Visualizer:
    """
    A class for managing constants, data loading, and visualizations.
    """

    def __init__(self, workdir, src_data):
        """
        Initialize the Visualizer with the working directory and source data directory.

        Parameters:
        - workdir (str): Directory for saving outputs or intermediate files.
        - src_data (str): Directory where input data files are located.
        """
        self.workdir = workdir
        self.src_data = src_data
        self.injected_reduce_data = load_injection_reduce()
        self.injected_data = load_injected_data("injected_data.npz")
        self.vgb_catalog = load_vgb_catalog("LDC2_sangria_training_v2.h5")
        self.Params = 'Amplitude', 'EclipticLatitude', 'EclipticLongitude', 'Frequency', 'FrequencyDerivative', 'Inclination', 'InitialPhase', 'Polarization','snr']

    def colorsub(self, namesub):
        """
        Return a color based on the team name.

        Parameters:
        - namesub: str, name of the team.

        Returns:
        - str: Color associated with the team.
        """
        color_map = {
            'apc-l2it': 'b',
            'msfc-montana': 'r',
            'eth': 'g',
            'erebor': 'Tab:orange',
            'Gee-moo': 'tab:purple',
            'APC': 'b',
            'USA': 'r',
            'ETH': 'g',
            'AEI': 'Tab:orange',
            'GEE': 'tab:purple'

        }
        return color_map.get(namesub, 'k') 


    def load_injected_data(self, filename):
        """
        Load and preprocess injected data from the `.npz` file.

        Parameters:
            filename (str): File name of the injected data (relative to workdir).

        Returns:
            DataFrame: Preprocessed injected data.
        """
        filepath = f"{self.workdir}/injection/{filename}"
        data = np.load(filepath, allow_pickle=True)
        return pd.DataFrame({
            'Amplitude': np.log10(data['Amplitude']),
            'Frequency': np.log10(data['Frequency']),
            'FrequencyDerivative': np.log10(np.abs(data['FrequencyDerivative'])),
            'Inclination': data['Inclination'],
            'EclipticLatitude': data['EclipticLatitude'],
            'EclipticLongitude': data['EclipticLongitude'],
            'InitialPhase': data['InitialPhase'],
            'Polarization': data['Polarization'],
            'SNR': np.log10(data['SNR'])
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

    def load_vgb_catalog(self, filename):
        """
        Load and preprocess VGB catalog data from the `.h5` file.

        Parameters:
        - filename (str): File name of the catalog data (relative to workdir).

        Returns:
        - pd.DataFrame: A DataFrame containing the VGB catalog.
        """
        filepath = f"{self.workdir}/{filename}"
        with h5py.File(filepath, 'r') as file:
            group = file['sky/vgb/cat/']

            Name_vgb = [item.decode('utf-8') for item in group['Name'][:]]
            Amp_vgb = group['Amplitude'][:]
            Fre_vgb = group['Frequency'][:]
            Fdo_vgb = group['FrequencyDerivative'][:]
            Lat_vgb = group['EclipticLatitude'][:]
            Lon_vgb = group['EclipticLongitude'][:]
            Inc_vgb = group['Inclination'][:]
            phi_vgb = group['InitialPhase'][:]
            Pol_vgb = group['Polarization'][:]
            Dis_vgb = group['Distance'][:] * pc
            Err_Dis_vgb = group['ErrorDistance'][:] * pc
            Dri_vgb = group['Drift'][:]
            M1_vgb = group['Mass1'][:] * Msun
            M2_vgb = group['Mass2'][:] * Msun
            Err_M1_vgb = group['ErrorMass1'][:] * Msun
            Err_M2_vgb = group['ErrorMass2'][:] * Msun
            Glat_vgb = group['GalacticLatitude'][:]
            Glon_vgb = group['GalacticLongitude'][:]
            Per_vgb = group['Period'][:]

            Mc = ((M1_vgb * M2_vgb) ** (3 / 5)) / (M1_vgb + M2_vgb) ** (1 / 5)
            dMc_dM1 = M2_vgb * (2 * M1_vgb + 3 * M2_vgb) / (5 * (M1_vgb * M2_vgb) ** 0.4 * (M1_vgb + M2_vgb) ** 1.2)
            dMc_dM2 = M1_vgb * (2 * M2_vgb + 3 * M1_vgb) / (5 * (M2_vgb * M1_vgb) ** 0.4 * (M2_vgb + M1_vgb) ** 1.2)

            dMc = np.sqrt((dMc_dM1 * Err_M1_vgb) ** 2 + (dMc_dM2 * Err_M2_vgb) ** 2)
            Amp = 2 * (G * Mc) ** (5 / 3) / c ** 4 / Dis_vgb * (np.pi * Fre_vgb) ** (2 / 3)
            dAmp_dD = -Amp / Dis_vgb
            dAmp_dM = 10 * G * (G * Mc) ** (2 / 3) / c ** 4 / Dis_vgb * (np.pi * Fre_vgb) ** (2 / 3) / 3

            dAmp = np.sqrt((dAmp_dD * Err_Dis_vgb) ** 2 + (dAmp_dM * dMc) ** 2)

            catalogue_vgb = [
                {
                    'Frequency': Fre_vgb[i],
                    'Amplitude': Amp_vgb[i],
                    'fdot': Fdo_vgb[i],
                    'lon': Lon_vgb[i],
                    'lat': Lat_vgb[i],
                    'iota': Inc_vgb[i],
                    'phi': phi_vgb[i],
                    'Pol': Pol_vgb[i],
                    'Error_Frequency': 0.,
                    'Error_Amplitude': dAmp[i],
                    'Error_fdot': 0.,
                    'Error_lon': 0.,
                    'Error_lat': 0.,
                    'Error_iota': 0.,
                    'Error_phi': 0.,
                    'Error_Pol': 0.,
                    'Name': Name_vgb[i],
                    'Distance': Dis_vgb[i],
                    'Error_Distance': Err_Dis_vgb[i],
                    'Drift': Dri_vgb[i],
                    'Mass1': M1_vgb[i],
                    'Mass2': M2_vgb[i],
                    'Error_Mass1': Err_M1_vgb[i],
                    'Error_Mass2': Err_M2_vgb[i],
                    'Glat': Glat_vgb[i],
                    'Glon': Glon_vgb[i],
                    'Period': Per_vgb[i],
                    'MassChirp': Mc[i],
                    'Error_MassChirp': dMc[i]
                }
                for i in range(len(Fre_vgb))
            ]

        return pd.DataFrame(catalogue_vgb)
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

    def calculate_fdot_bounds(self, team_name, frequencies):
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
                    
    def plot_fdot_vs_frequency(self, GB, frequencies, fdot_bounds, linthresh, subdir_name, close=True):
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
        output_dir = f"{self.src_data}/{subdir_name}"
        os.makedirs(output_dir, exist_ok=True)
        output_path = f"{output_dir}/fdot_vs_frequency.png"

        fig = plt.figure(figsize=(15, 10))
        plt.title(r'$\dot{f}$ vs $f$')

        plt.scatter(self.injected_data['Frequency'], self.injected_data['FrequencyDerivative'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')
        plt.scatter(self.injected_data['Frequency'], -self.injected_data['FrequencyDerivative'], marker='+', color='grey', label=r'${\rm Injection \ LDC} 2a$')

        for gb_instance in GB:
            color = self.colorsub(gb_instance.team)
            plt.scatter(gb_instance.sub_cat['Frequency'], gb_instance.sub_cat['FrequencyDerivative'], marker='.', color=color, alpha=0.2, label=gb_instance.team)

        for team_name, bounds in fdot_bounds.items():
            color = self.colorsub(team_name)
            plt.plot(frequencies, bounds['fdot_Lowerbound'], color=color, ls='--', label=f"$\dot{{f}} = {bounds['C_fdot_Lower_latex']}f^{{{bounds['power_Lower']}}}$")
            plt.plot(frequencies, bounds['fdot_Upperbound'], color=color, label=f"$\dot{{f}} = {bounds['C_fdot_Upper_latex']}f^{{{bounds['power_Upper']}}}$")

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('symlog', linthresh=linthresh)
        plt.xlabel('Frequency [Hz]')
        plt.ylabel(r'Frequency Derivative $\dot{f}$ in Hz.s$^{-1}$')
        plt.legend(loc='lower left')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()
        
    def plot_symlog_fdot_vs_frequency(self, GB, frequencies, fdot_bounds, linthresh, subdir_name, close=True):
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
        output_dir = f"{self.src_data}/{subdir_name}"
        os.makedirs(output_dir, exist_ok=True)
        output_path = f"{output_dir}/symlog_Prior_fdotvsf.png"

        fig = plt.figure(figsize=(15, 10))
        plt.title(r'$\dot{f}$ vs $f$')

        plt.scatter(self.injected_data['Frequency'], self.injected_data['FrequencyDerivative'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')
        plt.scatter(self.injected_data['Frequency'], -self.injected_data['FrequencyDerivative'], marker='+', color='grey', label=r'${\rm Injection \ LDC} 2a$')

        for i, gb_instance in enumerate(GB):
            color = self.colorsub(gb_instance.team)
            plt.scatter(gb_instance.sub_cat['Frequency'], gb_instance.sub_cat['FrequencyDerivative'], marker='.', color=color, alpha=0.2, label=gb_instance.team)

        for team_name, bounds in fdot_bounds.items():
            color = self.colorsub(team_name)
            plt.plot(frequencies, bounds['fdot_Lowerbound'], color=color, ls='--', label=f"$\dot{{f}} = {bounds['C_fdot_Lower_latex']}f^{{{bounds['power_Lower']}}}$")
            plt.plot(frequencies, bounds['fdot_Upperbound'], color=color, label=f"$\dot{{f}} = {bounds['C_fdot_Upper_latex']}f^{{{bounds['power_Upper']}}}$")

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('symlog', linthresh=linthresh)
        plt.xlabel('Frequency [Hz]')
        plt.ylabel(r'Frequency Derivative $\dot{f}$ in Hz.s$^{-1}$')
        plt.legend(loc='lower left')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()
    
    def plot_fdot_with_vgb(self, frequencies, fdot_bounds, GBs, output_path, close=True):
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
            color = self.colorsub(gb_instance.team)
            plt.plot(frequencies, fdot_bounds[gb_instance.team]['fdot_Lowerbound'], color=color, ls='--', label=f"$\dot{{f}} = {fdot_bounds[gb_instance.team]['C_fdot_Lower_latex']}f^{{{fdot_bounds[gb_instance.team]['power_Lower']}}}$")
            plt.plot(frequencies, fdot_bounds[gb_instance.team]['fdot_Upperbound'], color=color, label=f"$\dot{{f}} = {fdot_bounds[gb_instance.team]['C_fdot_Upper_latex']}f^{{{fdot_bounds[gb_instance.team]['power_Upper']}}}$")

        legend1 = plt.legend(loc='upper left')
        plt.legend(handles=[
            plt.Line2D([], [], color=self.colorsub(GBs[0].team), label=GBs[0].team),
            plt.Line2D([], [], color=self.colorsub(GBs[1].team), label=GBs[1].team),
            plt.Line2D([], [], color=self.colorsub(GBs[2].team), label=GBs[2].team),
            plt.Line2D([], [], color=self.colorsub(GBs[3].team), label=GBs[3].team),
            plt.Line2D([], [], color=self.colorsub(GBs[4].team), label=GBs[4].team),
            plt.Line2D([], [], color='gray', label=r'Upper bound'),
            plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound')
        ], loc='upper center')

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
            plt.plot(frequencies, A_Lowerbounds[gb_instance.team], color=color, ls='--')
            plt.plot(frequencies, A_Upperbounds[gb_instance.team], color=color)

        legend1 = plt.legend(loc='upper left')
        plt.legend(handles=[
            plt.Line2D([], [], color=self.colorsub(GBs[0].team), label=GBs[0].team),
            plt.Line2D([], [], color=self.colorsub(GBs[1].team), label=GBs[1].team),
            plt.Line2D([], [], color=self.colorsub(GBs[2].team), label=GBs[2].team),
            plt.Line2D([], [], color=self.colorsub(GBs[3].team), label=GBs[3].team),
            plt.Line2D([], [], color=self.colorsub(GBs[4].team), label=GBs[4].team),
            plt.Line2D([], [], color='gray', label=r'Upper bound ${\cal A}(\rho=1000)$'),
            plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound ${\cal A}(\rho=7)$')
        ], loc='upper center')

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
            plt.plot(frequencies, A_Lowerbounds[gb_instance.team], color=color, ls='--')
            plt.plot(frequencies, A_Upperbounds[gb_instance.team], color=color)     
               legend1 = plt.legend(loc='upper left')
        plt.legend(handles=[
            plt.Line2D([], [], color=self.colorsub(GBs[0].team), label=GBs[0].team),
            plt.Line2D([], [], color=self.colorsub(GBs[1].team), label=GBs[1].team),
            plt.Line2D([], [], color=self.colorsub(GBs[2].team), label=GBs[2].team),
            plt.Line2D([], [], color=self.colorsub(GBs[3].team), label=GBs[3].team),
            plt.Line2D([], [], color=self.colorsub(GBs[4].team), label=GBs[4].team),
            plt.Line2D([], [], color='gray', label=r'Upper bound ${\cal A}(\rho=1000)$'),
            plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound ${\cal A}(\rho=7)$')
        ], loc='upper center') 
        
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
        plt.scatter(self.injected_data['Frequency'], self.injected_data['EclipticLongitude'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            plt.plot(frequencies, beta_Lowerbounds[gb_instance.team], color=color, ls='--')
            plt.plot(frequencies, beta_Upperbounds[gb_instance.team], color=color)

        legend1 = plt.legend(loc='upper left')
        plt.legend(handles=[
            plt.Line2D([], [], color=self.colorsub(GBs[0].team), label=GBs[0].team),
            plt.Line2D([], [], color=self.colorsub(GBs[1].team), label=GBs[1].team),
            plt.Line2D([], [], color=self.colorsub(GBs[2].team), label=GBs[2].team),
            plt.Line2D([], [], color=self.colorsub(GBs[3].team), label=GBs[3].team),
            plt.Line2D([], [], color=self.colorsub(GBs[4].team), label=GBs[4].team),
            plt.Line2D([], [], color='gray', label=r'Upper bound $\sin\beta = 1$'),
            plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound $\sin\beta = -1$')
        ], loc='upper center')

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

        plt.scatter(self.injected_data['Frequency'], self.injected_data['EclipticLongitude'], marker='+', color='black', label=r'${\rm Injection \ LDC} 2a$')
        plt.scatter(self.vgb_catalog['Frequency'], self.vgb_catalog['EclipticLongitude'], marker='+', color='Tab:orange', label=r'${\rm Verification \ Binaries}$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            plt.plot(frequencies, beta_Lowerbounds[gb_instance.team], color=color, ls='--')
            plt.plot(frequencies, beta_Upperbounds[gb_instance.team], color=color)     
               legend1 = plt.legend(loc='upper left')
        plt.legend(handles=[
            plt.Line2D([], [], color=self.colorsub(GBs[0].team), label=GBs[0].team),
            plt.Line2D([], [], color=self.colorsub(GBs[1].team), label=GBs[1].team),
            plt.Line2D([], [], color=self.colorsub(GBs[2].team), label=GBs[2].team),
            plt.Line2D([], [], color=self.colorsub(GBs[3].team), label=GBs[3].team),
            plt.Line2D([], [], color=self.colorsub(GBs[4].team), label=GBs[4].team),
            plt.Line2D([], [], color='gray', label=r'Upper bound $\sin\beta = 1$'),
            plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound $\sin\beta = -1$')
        ], loc='upper center') 
        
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
            plt.plot(frequencies, lambda_Lowerbounds[gb_instance.team], color=color, ls='--')
            plt.plot(frequencies, lambda_Upperbounds[gb_instance.team], color=color)
            plt.plot(frequencies, lambda_Lowerbounds2[gb_instance.team], color=color, ls=':')
            plt.plot(frequencies, lambda_Upperbounds2[gb_instance.team], color=color, ls='-.')

        legend1 = plt.legend(loc='upper left')
        plt.legend(handles=[
            plt.Line2D([], [], color=self.colorsub(GBs[0].team), label=GBs[0].team),
            plt.Line2D([], [], color=self.colorsub(GBs[1].team), label=GBs[1].team),
            plt.Line2D([], [], color=self.colorsub(GBs[2].team), label=GBs[2].team),
            plt.Line2D([], [], color=self.colorsub(GBs[3].team), label=GBs[3].team),
            plt.Line2D([], [], color=self.colorsub(GBs[4].team), label=GBs[4].team),
            plt.Line2D([], [], color='gray', label=r'Upper bound $\lambda = \pi$'),
            plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound $\lambda = -\pi$')
            plt.Line2D([], [], color='gray', ls=':', label=r'Upper bound $\lambda = \frac{\pi}{2}$'),
            plt.Line2D([], [], color='gray', ls='-.', label=r'Lower bound $\lambda = -\frac{\pi}{2}$')
        ], loc='upper center')
        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\lambda$')
        plt.xscale('log')
        plt.tight_layout()
        plt.savefig(output_path)
        plt.close() if close else plt.show()
            
    def plot_lambda_with_VGB(self, frequencies, lambda_Lowerbounds, lambda_Upperbounds, lambda_Lowerbounds2, lambda_Upperbounds2, GBs, output_path, close=True):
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
        plt.scatter(self.vgb_catalog['Frequency'], self.vgb_catalog['EclipticLatitude'], marker='+', color='Tab:orange', label=r'${\rm Verification \ Binaries}$')

    
        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            plt.plot(frequencies, beta_Lowerbounds[gb_instance.team], color=color, ls='--')
            plt.plot(frequencies, beta_Upperbounds[gb_instance.team], color=color)     
        legend1 = plt.legend(loc='upper left')
        plt.legend(handles=[
            plt.Line2D([], [], color=self.colorsub(GBs[0].team), label=GBs[0].team),
            plt.Line2D([], [], color=self.colorsub(GBs[1].team), label=GBs[1].team),
            plt.Line2D([], [], color=self.colorsub(GBs[2].team), label=GBs[2].team),
            plt.Line2D([], [], color=self.colorsub(GBs[3].team), label=GBs[3].team),
            plt.Line2D([], [], color=self.colorsub(GBs[4].team), label=GBs[4].team),
            plt.Line2D([], [], color='gray', label=r'Upper bound $\lambda = \pi$'),
            plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound $\lambda = -\pi$')
            plt.Line2D([], [], color='gray', ls=':', label=r'Upper bound $\lambda = \frac{\pi}{2}$'),
            plt.Line2D([], [], color='gray', ls='-.', label=r'Lower bound $\lambda = -\frac{\pi}{2}$')
        ], loc='upper center')
        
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
            plt.plot(frequencies, psi_Lowerbounds[gb_instance.team], color=color, ls='--')
            plt.plot(frequencies, psi_Upperbounds[gb_instance.team], color=color)

        legend1 = plt.legend(loc='upper left')
        plt.legend(handles=[
            plt.Line2D([], [], color=self.colorsub(GBs[0].team), label=GBs[0].team),
            plt.Line2D([], [], color=self.colorsub(GBs[1].team), label=GBs[1].team),
            plt.Line2D([], [], color=self.colorsub(GBs[2].team), label=GBs[2].team),
            plt.Line2D([], [], color=self.colorsub(GBs[3].team), label=GBs[3].team),
            plt.Line2D([], [], color=self.colorsub(GBs[4].team), label=GBs[4].team),
            plt.Line2D([], [], color='gray', label=r'Upper bound $\Psi = \pi$'),
            plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound  $\Psi = 0$')
        ], loc='upper center')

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
        plt.scatter(self.vgb_catalog['Frequency'], self.vgb_catalog['Polarization'], marker='+', color='Tab:orange', label=r'${\rm Verification \ Binaries}$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            plt.plot(frequencies, psi_Lowerbounds[gb_instance.team], color=color, ls='--')
            plt.plot(frequencies, psi_Upperbounds[gb_instance.team], color=color)     
               legend1 = plt.legend(loc='upper left')
        plt.legend(handles=[
            plt.Line2D([], [], color=self.colorsub(GBs[0].team), label=GBs[0].team),
            plt.Line2D([], [], color=self.colorsub(GBs[1].team), label=GBs[1].team),
            plt.Line2D([], [], color=self.colorsub(GBs[2].team), label=GBs[2].team),
            plt.Line2D([], [], color=self.colorsub(GBs[3].team), label=GBs[3].team),
            plt.Line2D([], [], color=self.colorsub(GBs[4].team), label=GBs[4].team),
            plt.Line2D([], [], color='gray', label=r'Upper bound $\Psi = \pi$'),
            plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound  $\Psi = 0$')
        ], loc='upper center') 
        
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
            plt.plot(frequencies, phi_Lowerbounds[gb_instance.team], color=color, ls='--')
            plt.plot(frequencies, phi_Upperbounds[gb_instance.team], color=color)

        legend1 = plt.legend(loc='upper left')
        plt.legend(handles=[
            plt.Line2D([], [], color=self.colorsub(GBs[0].team), label=GBs[0].team),
            plt.Line2D([], [], color=self.colorsub(GBs[1].team), label=GBs[1].team),
            plt.Line2D([], [], color=self.colorsub(GBs[2].team), label=GBs[2].team),
            plt.Line2D([], [], color=self.colorsub(GBs[3].team), label=GBs[3].team),
            plt.Line2D([], [], color=self.colorsub(GBs[4].team), label=GBs[4].team),
            plt.Line2D([], [], color='gray', label=r'Upper bound $\phi_0 = 2 \pi$'),
            plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound  $\phi_0 = 0$')
        ], loc='upper center')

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
        plt.scatter(self.vgb_catalog['Frequency'], self.vgb_catalog['InitialPhase'], marker='+', color='Tab:orange', label=r'${\rm Verification \ Binaries}$')

        for gb_instance in GBs:
            color = self.colorsub(gb_instance.team)
            plt.plot(frequencies, phi_Lowerbounds[gb_instance.team], color=color, ls='--')
            plt.plot(frequencies, phi_Upperbounds[gb_instance.team], color=color)     
               legend1 = plt.legend(loc='upper left')
        plt.legend(handles=[
            plt.Line2D([], [], color=self.colorsub(GBs[0].team), label=GBs[0].team),
            plt.Line2D([], [], color=self.colorsub(GBs[1].team), label=GBs[1].team),
            plt.Line2D([], [], color=self.colorsub(GBs[2].team), label=GBs[2].team),
            plt.Line2D([], [], color=self.colorsub(GBs[3].team), label=GBs[3].team),
            plt.Line2D([], [], color=self.colorsub(GBs[4].team), label=GBs[4].team),
            plt.Line2D([], [], color='gray', label=r'Upper bound $\phi_0 = 2*\pi$'),
            plt.Line2D([], [], color='gray', ls='--', label=r'Lower bound  $\phi_0 = 0$')
        ], loc='upper center') 
        
        plt.gca().add_artist(legend1)
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\phi_0$')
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
            team_name = gb.team
            color = self.colorsub(team_name)
            MChirp_log = np.log10(MChirp_data[team_name])
            plt.hist(MChirp_log, alpha=0.5, bins=100, color=color, label=f"{team_name} (Nb: {len(MChirp_log)})")
        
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
                
    def plot_comparison_histograms(self, GBs, output_folder, close=True):
        """
        Generate and save histograms comparing injected and recovered data.

        Parameters:
        - GBs (list): List of GBEval instances representing the submissions.
        - output_folder (str): Directory to save the generated histograms.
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
            Savefoler = f"{output_folder}/Compared_histogram/"
            if not os.path.exists(src_figures):
                os.makedirs(src_figures)  
            plt.savefig(f"{param}_Injected_vs_recovered.png")
            plt.yscale('log')
            plt.savefig(f"{param}_Injected_vs_recoveredlog.png")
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
            sub_cat = gb.sub_cat
            team = gb.team

            if team == 'APC':
                sources[team] = ColumnDataSource(dict(
                    x=sub_cat['Frequency'],
                    y=sub_cat['snr'],
                    freq_err=sub_cat['Frequency_error'],
                    Amplitude=sub_cat['Amplitude'],
                    Err_Amplitude=sub_cat['Amplitude_error'],
                    M_Chirp=(self.c**3 / self.G) * ((5 / 96) * (pi**-8 / 3) * (sub_cat['Frequency']**-11 / 3) * abs(sub_cat['FrequencyDerivative']))**(3 / 5) / self.Msun,
                    fdot=sub_cat['FrequencyDerivative'],
                    fdot_err=sub_cat['FrequencyDerivative_error'],
                    IniPhase=sub_cat['InitialPhase'],
                    IniPhase_err=sub_cat['InitialPhase_error'],
                    legend=[team] * len(sub_cat['Frequency']),
                    EclipticLongitude=sub_cat['EclipticLongitude'],
                    EclipticLongitude_err=sub_cat['EclipticLongitude_error'],
                    EclipticLatitude=sub_cat['EclipticLatitude'],
                    EclipticLatitude_err=sub_cat['EclipticLatitude_error'],
                    Inclination=sub_cat['Inclination'],
                    Inclination_err=sub_cat['Inclination_error'],
                    DL=5 * abs(sub_cat['FrequencyDerivative']) * self.c / (48 * sub_cat['Amplitude'] * pi**2 * sub_cat['Frequency']**3) / 1e3 / self.pc
                ))
            
            elif team == 'USA':
                sources[team] = ColumnDataSource(dict(
                    x=sub_cat['Frequency'],
                    y=sub_cat['snr'],
                    freq_err=[None] * len(sub_cat['Frequency']),
                    Amplitude=sub_cat['Amplitude'],
                    Err_Amplitude=[None] * len(sub_cat['Frequency']),
                    M_Chirp=(self.c**3 / self.G) * ((5 / 96) * (pi**-8 / 3) * (sub_cat['Frequency']**-11 / 3) * abs(sub_cat['FrequencyDerivative']))**(3 / 5) / self.Msun,
                    fdot=sub_cat['FrequencyDerivative'],
                    fdot_err=[None] * len(sub_cat['Frequency']),
                    IniPhase=sub_cat['InitialPhase'],
                    IniPhase_err=[None] * len(sub_cat['Frequency']),
                    legend=[team] * len(sub_cat['Frequency']),
                    EclipticLongitude=sub_cat['EclipticLongitude'],
                    EclipticLatitude=sub_cat['EclipticLatitude'],
                    Inclination=sub_cat['Inclination'],
                    DL=5 * abs(sub_cat['FrequencyDerivative']) * self.c / (48 * sub_cat['Amplitude'] * pi**2 * sub_cat['Frequency']**3) / 1e3 / self.pc
                ))
            
            elif team == 'ETH':
                sources[team] = ColumnDataSource(dict(
                    x=sub_cat['Frequency'],
                    y=sub_cat['snr'],
                    freq_err=[None] * len(sub_cat['Frequency']),
                    Amplitude=sub_cat['Amplitude'],
                    IntrinsicSNR=sub_cat['IntrinsicSNR'],
                    M_Chirp=(self.c**3 / self.G) * ((5 / 96) * (pi**-8 / 3) * (sub_cat['Frequency']**-11 / 3) * abs(sub_cat['FrequencyDerivative']))**(3 / 5) / self.Msun,
                    fdot=sub_cat['FrequencyDerivative'],
                    legend=[team] * len(sub_cat['Frequency']),
                    EclipticLongitude=sub_cat['EclipticLongitude'],
                    EclipticLatitude=sub_cat['EclipticLatitude'],
                    Inclination=sub_cat['Inclination'],
                    DL=5 * abs(sub_cat['FrequencyDerivative']) * self.c / (48 * sub_cat['Amplitude'] * pi**2 * sub_cat['Frequency']**3) / 1e3 / self.pc
                ))

            elif team == 'GEE':
                sources[team] = ColumnDataSource(dict(
                    x=sub_cat['Frequency'],
                    y=sub_cat['snr'],
                    freq_err=sub_cat['Frequency_error'],
                    Amplitude=sub_cat['Amplitude'],
                    Err_Amplitude=sub_cat['Amplitude_error'],
                    M_Chirp=(self.c**3 / self.G) * ((5 / 96) * (pi**-8 / 3) * (sub_cat['Frequency']**-11 / 3) * abs(sub_cat['FrequencyDerivative']))**(3 / 5) / self.Msun,
                    fdot=sub_cat['FrequencyDerivative'],
                    fdot_err=sub_cat['FrequencyDerivative_error'],
                    legend=[team] * len(sub_cat['Frequency']),
                    EclipticLongitude=sub_cat['EclipticLongitude'],
                    EclipticLatitude=sub_cat['EclipticLatitude'],
                    Inclination=sub_cat['Inclination'],
                    DL=5 * abs(sub_cat['FrequencyDerivative']) * self.c / (48 * sub_cat['Amplitude'] * pi**2 * sub_cat['Frequency']**3) / 1e3 / self.pc
                ))

            elif team == 'AEI':
                sources[team] = ColumnDataSource(dict(
                    x=sub_cat['Frequency'],
                    y=sub_cat['snr'],
                    freq_err=[None] * len(sub_cat['Frequency']),
                    Amplitude=sub_cat['Amplitude'],
                    M_Chirp=(self.c**3 / self.G) * ((5 / 96) * (pi**-8 / 3) * (sub_cat['Frequency']**-11 / 3) * abs(sub_cat['FrequencyDerivative']))**(3 / 5) / self.Msun,
                    fdot=sub_cat['FrequencyDerivative'],
                    legend=[team] * len(sub_cat['Frequency']),
                    EclipticLongitude=sub_cat['EclipticLongitude'],
                    EclipticLatitude=sub_cat['EclipticLatitude'],
                    Inclination=sub_cat['Inclination'],
                    DL=5 * abs(sub_cat['FrequencyDerivative']) * self.c / (48 * sub_cat['Amplitude'] * pi**2 * sub_cat['Frequency']**3) / 1e3 / self.pc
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
        SNR_INJ = dfINJ['SNR']
        MChirp_INJ = (c**3 /G) * ((5/96) * (np.pi**-8/3) * (freq_INJ**-11/3) * abs(Freqderive_INJ))**(3/5)/Msun

        source_INJ = ColumnDataSource(data=dict(
            x=freq_INJ,
            y=SNR_INJ,
            strain_INJ=Amp_INJ * np.sqrt(Tobs),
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
            snr=SNR_INJ,
            IntrinsicSNR=[None] * len(freq_INJ)
        ))

        return source_INJ

    def plot_snr_vs_frequency(self, sources, output_file_path):
        """
        Generate an interactive Bokeh plot for SNR vs Frequency.

        Parameters:
        - sources (dict): Dictionary of Bokeh ColumnDataSource objects for each submission.
        - output_file_path (str): Path to save the generated HTML file.
        """
        TOOLS = "hover,crosshair,pan,wheel_zoom,zoom_in,zoom_out,box_zoom,undo,redo,reset,tap,save,box_select,poly_select,lasso_select,help"

        fig = figure(title='Signal to Noise', width=1600, height=1000, x_axis_type='log', y_axis_type='log', tools=TOOLS)
        scatter_renderers = {}
        for team, source in sources.items():
            color = self.colorsub(team)
            scatter_renderers[team] = fig.scatter('x', 'y', marker='x', size=8, color=color, legend_label=team, source=source)
        scatter_hover_tool = HoverTool(renderers=list(scatter_renderers.values()),
                                       tooltips=[("Team", "@legend"),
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
                                                 ("SNR", "@snr"),
                                                 ("Intrinsic SNR", "@IntrinsicSNR"),
                                                 ("fdot", "@fdot"),
                                                 ("fdot Error", "@fdot_err"),
                                                 ("Amplitude Error", "@Err_Ampitude"),
                                                 ("Ecliptic Longitude Error", "@EclipticLongitude_err"),
                                                 ("Ecliptic Latitude Error", "@EclipticLatitude_err"),
                                                 ("Inclination Error", "@Inclination_err"),
                                                 ("Polarization Error", "@Polarization_err"),
                                                 ("IniPhase Error", "@IniPhase_err"),])
        fig.add_tools(scatter_hover_tool)
        fig.grid.grid_line_color = 'black'
        fig.grid.grid_line_alpha = 0.2
        fig.xaxis.axis_label = 'Frequency [Hz]'
        fig.yaxis.axis_label = 'SNR'
        legend_items = [LegendItem(label=team, renderers=[renderer]) for team, renderer in scatter_renderers.items()]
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
        TOOLS = "hover,crosshair,pan,wheel_zoom,zoom_in,zoom_out,box_zoom,undo,redo,reset,tap,save,box_select,poly_select,lasso_select,help"
        fig = figure(title='Amplitude Recoveries', width=1600, height=1000, x_axis_type='log', y_axis_type='log', tools=TOOLS)

        scatter_renderers = {}
        scatter_renderers["INJ"] = fig.scatter('x', 'y', marker='x', size=8, color='black', legend_label="INJ", source=source_INJ)
        for team, source in sources_GBs.items():
            color = self.colorsub(team)
            scatter_renderers[team] = fig.scatter('x', 'y', marker='x', size=8, color=color, legend_label=team, source=source)
        scatter_hover_tool = HoverTool(
            renderers=list(scatter_renderers.values()),tooltips=[("Team", "@legend"),
                                                                 ("Frequency", "@x"),
                                                                 ("ADS", "@y"),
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
                                                                 ("SNR", "@snr"),
                                                                 ("Intrinsic SNR", "@IntrinsicSNR"),
                                                                 ("fdot", "@fdot"),
                                                                 ("fdot Error", "@fdot_err"),
                                                                 ("Amplitude Error", "@Err_Ampitude"),
                                                                 ("Ecliptic Longitude Error", "@EclipticLongitude_err"),
                                                                 ("Ecliptic Latitude Error", "@EclipticLatitude_err"),
                                                                 ("Inclination Error", "@Inclination_err"),
                                                                 ("Polarization Error", "@Polarization_err"),
                                                                 ("IniPhase Error", "@IniPhase_err"),])
        fig.add_tools(scatter_hover_tool)
        fig.grid.grid_line_color = 'black'
        fig.grid.grid_line_alpha = 0.2
        fig.xaxis.axis_label = 'Frequency [Hz]'
        fig.yaxis.axis_label = 'SNR'
        legend_items = [LegendItem(label=team, renderers=[renderer]) for team, renderer in scatter_renderers.items()]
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
            
    def plot_fdot_vs_frequency(self, GBs, output_file_path, close=True):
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
                plt.scatter( gb.sub_cat['Frequency'][cutoff], gb.sub_cat['Amplitude'][cutoff] * np.sqrt(self.Tobs), s=100, marker='.', color=colors[i], label=f"SNR ∈ [{levelSNRmin[i]}, {levelSNRmax[i]}] Nb: {len(gb.sub_cat['Frequency'][cutoff])}")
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
            scatter = plt.scatter(freq, amp * sqrt(Tobs), c=l10(snr), cmap='plasma', s=50, label=gb.team)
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
        SNR_Overlap = zeros((len(thresh), len(GBs), len(levelSNRmin)))
        for k, thr in enumerate(thresh):
            for j, gb in enumerate(GBs):
                fig = plt.figure(figsize=(19, 15))
                plt.title(gb.team + r' ${\cal O} = $' + str(thr))
                for i, color in enumerate(colors):
                    cutoff = (ar(gb.get_max_overlap()) > thr) & (gb.inj_cat["snr"] > levelSNRmin[i]) & (gb.inj_cat["snr"] < levelSNRmax[i])
                    plt.scatter(gb.inj_cat["Frequency"][cutoff], gb.inj_cat["Amplitude"][cutoff] * sqrt(Tobs), s=100, marker='.', color=color, label=f'SNR ∈ [{levelSNRmin[i]}, {levelSNRmax[i]}] Nb: {len(gb.inj_cat["Frequency"][cutoff])}')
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


        
        
        
        
        
        
        
        
                
