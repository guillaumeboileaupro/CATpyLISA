import numpy as np
import pandas as pd
import h5py
from matplotlib.colors import Normalize
from scipy.interpolate import interpn
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
from astropy.constants import G, c, M_sun
from GalacticBinaries.gbeval import GBEval
from GalacticBinaries.compute_overlap_statistics import OverlapEvaluator
from numpy import cos, sin, sqrt, pi, exp, tanh, log10 as l10
import os
import yaml

from iodata.loader import OldSangriaBridgeGB

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

team_swapping = {'apc-l2it':'APC',
                 'msfc-montana':'USA',
                 'eth':'ETH',
                 'erebor':'AEI',
                 'Gee-moo':'GEE'}

class SangriaAnalysis:
    """
    Comprehensive class for analyzing Galactic Binary (GB) data,
    including spectral calculations, SNR computation, visualization, and team management.
    """

    def __init__(self, workdir, src_folder, submissions, close= True):
        """
        Initialize the SangriaAnalysis class with constants, working directories,
        and team submissions.

        Parameters:
        ----------
        workdir : str
            Path to the working directory containing input files.
        src_folder : str
            Path to the folder where figures will be saved.
        submissions : list
            List of submission names (e.g., APC, USA, ETH, GEE, AEI).
        """
        self.workdir = workdir
        self.src_folder = src_folder
        self.close = close
        os.makedirs(self.src_folder, exist_ok=True)
        self.Tobs = 365.25 * 24 * 3600
        self.L = 2.5e9
        self.pc = 3.086e16
        self.Msun = M_sun.value
        self.c = c.value
        self.G = G.value
        self.fstar = self.c / (2 * pi * self.L)
        self.submissions = submissions
        self.overlap_evaluator = OverlapEvaluator(team_name=team_swapping[submissions[0]], workdir=workdir)
        self.teams = self.load_gb_teams()
        self.frequencies = np.logspace(-4., -1., 1000)
        self.color_inj = {"IGB": "orange", "DGB": "black", "VGB": "purple"}

    def load_gb_teams(self):
        """
        Load Galactic Binary evaluation data for the provided submissions.

        Returns:
        -------
        list
            A list of initialized GBEval objects corresponding to the submissions.

        Details:
        -------
        For each submission in the list, the method retrieves the associated
        color dynamically using GBEval's `colorsub` method instead of 
        OverlapEvaluator.
        """
        teams = []
        for submission in self.submissions:
            teamdir = os.path.join(self.workdir, submission+'_old')
            gb_team = GBEval(cat_bridge = OldSangriaBridgeGB(team=submission, workdir = self.workdir, teamdir=teamdir),
                             inj_bridge = OldSangriaBridgeGB(team='inj', workdir = self.workdir, teamdir=teamdir))
            #gb_team = GBEval(submission, self.workdir, submitted_noise=True)
            #gb_team.load_from_workspace()
            color = gb_team.colorsub(submission) 
            teams.append({'name': submission, 'team': gb_team, 'color': color})
        return teams


    def plot_team_submissions(self, df_vgb, df_igb, df_dgb, output_file):
        """
        Plot the submissions for each team along with astrophysical sources (DGB, IGB, VGB).

        Parameters:
        ----------
        df_vgb : pd.DataFrame
            DataFrame containing VGB sources with 'Frequency' and 'Amplitude'.
        df_igb : pd.DataFrame
            DataFrame containing IGB sources with 'Frequency' and 'Amplitude'.
        df_dgb : pd.DataFrame
            DataFrame containing DGB sources with 'Frequency' and 'Amplitude'.
        output_file : str
            Path to save the output figure.

        Returns:
        -------
        None
        """

        fig, ax = plt.subplots(figsize=(15, 10))
        ax.scatter(df_dgb['Frequency'], df_dgb['Amplitude'], marker='o', color='black', label="DGB")
        ax.scatter(df_igb['Frequency'], df_igb['Amplitude'], marker='s', color='orange', label="IGB")
        ax.scatter(df_vgb['Frequency'], df_vgb['Amplitude'], marker='^', color='purple', label="VGB")        

        for team in self.teams:
            ax.scatter(team['team'].sub_cat['Frequency'], team['team'].sub_cat['Amplitude'], 
                       marker='.', color=team['color'], alpha=0.2, label=team['name'])

        
        for i, txt in enumerate(df_vgb['Name']):
            ax.annotate(txt, (df_vgb['Frequency'].iloc[i], df_vgb['Amplitude'].iloc[i]), 
                        color='purple', xytext=(5, 5), fontsize=12, textcoords='offset points')
                        

        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel(r'Frequency [Hz]')
        ax.set_ylabel(r'Amplitude ${\cal A}$')

        handles, labels = ax.get_legend_handles_labels()
        team_legend = ax.legend(handles[len(self.teams):], labels[len(self.teams):], loc='lower right', title='GB Teams', fontsize=13)

        handles2, labels2 = ax.get_legend_handles_labels()
        source_legend = ax.legend(handles2[:len(self.teams)], labels2[:len(self.teams)], loc='upper right', title='LDC2-b galaxy 1 year', fontsize=13)

        ax.add_artist(team_legend)
        ax.add_artist(source_legend)

        os.makedirs(os.path.dirname(output_file), exist_ok=True)

        plt.savefig(output_file)
        plt.savefig(output_file[:-3]+'pdf')
        if self.close: plt.close()

    def plot_team_submissions_subplots(self, igb_data, dgb_data, vgb_data):
        """
        Generate a figure with six subplots. 

        The first subplot (0,0) displays the injected sources (IGB, DGB, VGB).
        The remaining five subplots (0,1), (0,2), (1,0), (1,1), (1,2) contain submissions.

        Parameters:
        ----------
        igb_data : pd.DataFrame
            DataFrame containing injected IGB sources.
        dgb_data : pd.DataFrame
            DataFrame containing injected DGB sources.
        vgb_data : pd.DataFrame
            DataFrame containing injected VGB sources.
        src_file : str
            Path where the figure will be saved.

        Returns:
        -------
        None
        """

        fig, axes = plt.subplots(2, 3, figsize=(18, 12))
       
        axes[0, 0].scatter(dgb_data['Frequency'], dgb_data['Amplitude'], marker='.', color=self.color_inj["DGB"], label="DGB Injected")
        axes[0, 0].scatter(igb_data['Frequency'], igb_data['Amplitude'], marker='.', color=self.color_inj["IGB"], label="IGB Injected")
        axes[0, 0].scatter(vgb_data['Frequency'], vgb_data['Amplitude'], marker='.', color=self.color_inj["VGB"], label="VGB Injected")
        for i, txt in enumerate(vgb_data['Name']):
            axes[0, 0].annotate(txt, (vgb_data['Frequency'].iloc[i], vgb_data['Amplitude'].iloc[i]), color='purple', xytext=(5, 5), fontsize=12, textcoords='offset points')
        axes[0, 0].set_title("Injected Sources (IGB, DGB, VGB)")
        axes[0, 0].legend()

        submission_positions = [(0, 1), (0, 2), (1, 0), (1, 1), (1, 2)]

        for i in range(min(len(self.teams), 5)):  
            team_data = self.teams[i]['team'].sub_cat
            team_color = self.teams[i]['color']
            team_name = self.teams[i]['name']
            
            row, col = submission_positions[i]
            axes[row, col].scatter(team_data['Frequency'], team_data['Amplitude'], marker='.', color=team_color)
            axes[row, col].set_title(f"Submission: {team_name}")

        for ax in axes.flatten():
            ax.set_xscale('log')
            ax.set_yscale('log')
            ax.set_xlabel('Frequency [Hz]')
            ax.set_ylabel('Amplitude')
            ax.grid(True, which="both", linestyle="-")


        plt.tight_layout()
        plt.savefig(self.src_folder + 'team_submissions_subplots.png')
        plt.savefig(self.src_folder + 'team_submissions_subplots.pdf')
        if self.close: plt.close()

    def get_submission_colors(self):
        """
        Retrieve and display the colors associated with each submission.

        Returns:
        -------
        dict
            Dictionary where keys are submission names and values are their associated colors.
        """
        colors = {team['name']: team['color'] for team in self.teams}
        return colors

    def generate_vgb_catalog(self, hdf5_file, output_csv):
        """
        Extract and process VGB data from an HDF5 file to generate a catalog.

        Parameters:
        ----------
        hdf5_file : str
            Path to the input HDF5 file containing VGB data.
        output_csv : str
            Path to save the generated catalog as a CSV file.

        Returns:
        -------
        pd.DataFrame
            Catalog of VGB data with calculated properties and errors.
        """
        if os.path.exists(output_csv):
            print(f"VGB catalog already exists: {output_csv}")
            return pd.read_csv(output_csv)
        
        with h5py.File(hdf5_file, 'r') as f:
            cat_vgb = f['sky/vgb/cat/']
            name = [item.decode('utf-8') for item in cat_vgb['Name'].transpose()[0]]
            amplitude = cat_vgb['Amplitude'].transpose()[0]
            frequency = cat_vgb['Frequency'].transpose()[0]
            fdot = cat_vgb['FrequencyDerivative'].transpose()[0]
            latitude = cat_vgb['EclipticLatitude'].transpose()[0]
            longitude = cat_vgb['EclipticLongitude'].transpose()[0]
            inclination = cat_vgb['Inclination'].transpose()[0]
            initial_phase = cat_vgb['InitialPhase'].transpose()[0]
            polarization = cat_vgb['Polarization'].transpose()[0]
            distance = cat_vgb['Distance'].transpose()[0] * self.pc
            error_distance = cat_vgb['ErrorDistance'].transpose()[0] * self.pc
            drift = cat_vgb['Drift'].transpose()[0]
            mass1 = cat_vgb['Mass1'].transpose()[0] * self.Msun
            mass2 = cat_vgb['Mass2'].transpose()[0] * self.Msun
            error_mass1 = cat_vgb['ErrorMass1'].transpose()[0] * self.Msun
            error_mass2 = cat_vgb['ErrorMass2'].transpose()[0] * self.Msun
            galactic_latitude = cat_vgb['GalacticLatitude'].transpose()[0]
            galactic_longitude = cat_vgb['GalacticLongitude'].transpose()[0]
            period = cat_vgb['Period'].transpose()[0]

        chirp_mass = ((mass1 * mass2) ** (3 / 5)) / (mass1 + mass2) ** (1 / 5)
        dMc_dM1 = mass2 * (2 * mass1 + 3 * mass2) / (5 * (mass1 * mass2) ** 0.4 * (mass1 + mass2) ** 1.2)
        dMc_dM2 = mass1 * (2 * mass2 + 3 * mass1) / (5 * (mass1 * mass2) ** 0.4 * (mass1 + mass2) ** 1.2)
        error_chirp_mass = np.sqrt((dMc_dM1 * error_mass1) ** 2 + (dMc_dM2 * error_mass2) ** 2)

        amplitude_calc = 2 * (self.G * chirp_mass) ** (5 / 3) / self.c ** 4 / distance * (np.pi * frequency) ** (2 / 3)
        dAmp_dD = -amplitude_calc / distance
        dAmp_dM = 10 * self.G * (self.G * chirp_mass) ** (2 / 3) / self.c ** 4 / distance * (np.pi * frequency) ** (2 / 3) / 3
        error_amplitude = np.sqrt((dAmp_dD * error_distance) ** 2 + (dAmp_dM * error_chirp_mass) ** 2)
        hc = self.hc_approx(amplitude, longitude, inclination, frequency)
        snr = hc / self.Sn(frequency)
        type_vgb = np.array(['AMCVn', 'DWD', 'DWD', 'AMCVn', 'AMCVn', 'DWD', 'DWD', 'DWD', 'DWD', 'UCXB', 'AMCVn', 'AMCVn', 'DWD', 'sdB', 'sdB', 'sdB', 'DWD', 'DWD', 'DWD', 'sdB', 'DWD', 'sdB', 'AMCVn', 'DWD', 'sdB', 'AMCVn', 'DWD', 'DWD', 'DWD', 'AMCVn', 'AMCVn', 'AMCVn', 'DWD', 'DWD', 'DWD', 'AMCVn'])
        catalog = [{'Frequency': frequency[i],
                    'Amplitude': amplitude[i],
                    'fdot': fdot[i],
                    'lon': longitude[i],
                    'lat': latitude[i],
                    'iota': inclination[i],
                    'phi': initial_phase[i],
                    'Pol': polarization[i],
                    'Error_Frequency': 0.,
                    'Error_Amplitude': error_amplitude[i],
                    'Error_fdot': 0.,
                    'Error_lon': 0.,
                    'Error_lat': 0.,
                    'Error_iota': 0.,
                    'Error_phi': 0.,
                    'Error_Pol': 0.,
                    'Name': name[i],
                    'Distance': distance[i],
                    'Error_Distance': error_distance[i],
                    'Drift': drift[i],
                    'Mass1': mass1[i],
                    'Mass2': mass2[i],
                    'Error_Mass1': error_mass1[i],
                    'Error_Mass2': error_mass2[i],
                    'Glat': galactic_latitude[i],
                    'Glon': galactic_longitude[i],
                    'Period': period[i],
                    'MassChirp': chirp_mass[i],
                    'Error_MassChirp': error_chirp_mass[i],
                    'SNR': snr[i],
                    'Type': type_vgb[i]} for i in range(len(frequency))]

        df = pd.DataFrame(catalog)
        df.to_csv(output_csv, index=False)
        print(f"VGB catalog saved to {output_csv}")
        return df

    def calculate_period_errors(self, names):
        """
        Calculate the period errors for specific Verification Galactic Binaries.

        Parameters:
        ----------
        names : list
            List of source names.

        Returns:
        -------
        tuple
            Periods and their respective errors.
        """
        Per_err_vgb = np.zeros(len(names))
        period_errors = {
            'HPLib': 50, 'ZTFJ2320': 40, 'SDSSJ0923': 43, 'AMCVn': 30,
            'CX1751': 60, 'ZTFJ2029': 41, 'SDSSJ0935': 42, 'ZTFJ1539': 29,
            'SDSSJ2322': 5.9, '4U1820-30': 4.0, 'HMCnc': 10, 'CRBoo': 50,
            'PTFJ0533': 17, 'HD265435': 28, 'CDm30': 15, 'ZTFJ0640': 16,
            'ZTFJ1749': 44, 'SMSSJ0338': 32, 'SDSSJ1630': 6.0, 'ZTFJ2055': 26 * 60,
            'ZTFJ1901': 93, 'ZTFJ1946': 75, 'ESCet': 30, 'SDSSJ1337': 30,
            'ZTFJ2130': 14, 'V407Vul': 13, 'ZTFJ2243': 32, 'SDSSJ0634': 29,
            'ZTFJ0722': 71, 'PTF1919': 20, 'V803Cen': 1.2, 'SDSSJ1351': 7.2,
            'SDSSJ1235': 4.3, 'ZTFJ0538': 16, 'SDSSJ0651': 55, 'SDSSJ1908': 10
        }
        for i, name in enumerate(names):
            if name in period_errors:
                Per_err_vgb[i] = period_errors[name]
        return Per_err_vgb

    def plot_vgb_frequency_amplitude(self, Fre_vgb, Amp_vgb, Name_vgb, Type_vgb, Source_type, Markers, Color, output_file):
        """
        Plot frequency vs amplitude for Verification GB sources with team submissions.

        Parameters:
        ----------
        GB : list
            List of Galactic Binary team submissions with their data.
        Fre_vgb : np.ndarray
            Frequencies for Verification GB sources.
        Amp_vgb : np.ndarray
            Amplitudes for Verification GB sources.
        Name_vgb : list
            Names of Verification GB sources.
        Type_vgb : np.ndarray
            Types of Verification GB sources.
        Source_type : list
            List of source types.
        Markers : list
            List of markers for each source type.
        Color : list
            List of colors for team submissions.
        SrcFolder : str
            Path to save the figures.
        output_file : str
            Name of the output file.

        Returns:
        -------
        None
        """

        fig, ax = plt.subplots(figsize=(15, 10))
        
        for team in self.teams:
            ax.scatter(team['team'].sub_cat['Frequency'], team['team'].sub_cat['Amplitude'], 
                       marker='.', color=team['color'], alpha=0.2, label=team['name'])

        for k, stype in enumerate(Source_type):
            mask = Type_vgb == stype
            ax.scatter(Fre_vgb[mask], Amp_vgb[mask], marker=Markers[k], color='black', label=stype)

        for i, txt in enumerate(Name_vgb):
            ax.annotate(txt, (Fre_vgb[i], Amp_vgb[i]), xytext=(5, 5), fontsize=9, textcoords='offset points')

        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel(r'Frequency [Hz]')
        ax.set_ylabel(r'Amplitude ${\cal A}$')
        ax.set_xlim((2.7e-4, 1e-2))
        ax.set_ylim((1e-23, 5e-22))
        handles, labels = ax.get_legend_handles_labels()
        team_legend = ax.legend(handles[:5], labels[:5], loc='lower right', title='GB Teams', fontsize=13)
        source_legend = ax.legend(handles[5:], labels[5:], loc='upper right', title='Verification GB', fontsize=13)
        ax.add_artist(team_legend)
        ax.add_artist(source_legend)
        plt.savefig(self.src_folder + output_file)
        plt.savefig(self.src_folder + output_file[:-3]+'pdf')
        if self.close: plt.close()

    def plot_team_submissions_stain(self, df_vgb, df_igb, df_dgb, output_file):
        """
        Plot the submissions for each team along with astrophysical sources (DGB, IGB, VGB).

        Parameters:
        ----------
        df_vgb : pd.DataFrame
            DataFrame containing VGB sources with 'Frequency' and 'Amplitude'.
        df_igb : pd.DataFrame
            DataFrame containing IGB sources with 'Frequency' and 'Amplitude'.
        df_dgb : pd.DataFrame
            DataFrame containing DGB sources with 'Frequency' and 'Amplitude'.
        output_file : str
            Path to save the output figure.

        Returns:
        -------
        None
        """
        hc_dgb = self.hc_approx(df_dgb['Amplitude'], df_dgb['lon'], df_dgb['iota'], df_dgb['Frequency'])
        hc_igb = self.hc_approx(df_igb['Amplitude'], df_igb['lon'], df_igb['iota'], df_igb['Frequency'])
        hc_vgb = self.hc_approx(df_vgb['Amplitude'], df_vgb['lon'], df_vgb['iota'], df_vgb['Frequency'])

        fig, ax = plt.subplots(figsize=(15, 10))
        ax.scatter(df_dgb['Frequency'], hc_dgb, marker='o', color='black', label="DGB")
        ax.scatter(df_igb['Frequency'], hc_igb, marker='s', color='orange', label="IGB")
        ax.scatter(df_vgb['Frequency'], hc_vgb, marker='^', color='purple', label="VGB")        

        for team in self.teams:
            hc_team = self.hc_approx(team['team'].sub_cat['Amplitude'], team['team'].sub_cat['EclipticLongitude'], team['team'].sub_cat['Inclination'], team['team'].sub_cat['Frequency'])
            ax.scatter(team['team'].sub_cat['Frequency'], hc_team, marker='.', color=team['color'], alpha=0.2, label=team['name'])

        
        for i, txt in enumerate(df_vgb['Name']):
            ax.annotate(txt, (df_vgb['Frequency'].iloc[i], hc_vgb.iloc[i]), 
                        color='purple', xytext=(5, 5), fontsize=12, textcoords='offset points')
                        
        plt.loglog(self.frequencies, self.Sn(self.frequencies), color='black', linestyle='--', label='Instrumental + Confuse Noise')
        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel(r'Frequency [Hz]')
        plt.ylabel('Characteristic strain')

        handles, labels = ax.get_legend_handles_labels()
        team_legend = ax.legend(handles[len(self.teams):], labels[len(self.teams):], loc='lower right', title='GB Teams', fontsize=13)

        handles2, labels2 = ax.get_legend_handles_labels()
        source_legend = ax.legend(handles2[:len(self.teams)], labels2[:len(self.teams)], loc='upper right', title='LDC2-b galaxy 1 year', fontsize=13)

        ax.add_artist(team_legend)
        ax.add_artist(source_legend)

        os.makedirs(os.path.dirname(output_file), exist_ok=True)

        plt.savefig(output_file)
        plt.savefig(output_file[:-3]+'pdf')
        if self.close: plt.close()

    def plot_team_submissions_subplots_strain(self, igb_data, dgb_data, vgb_data):
        """
        Generate a figure with six subplots. 

        The first subplot (0,0) displays the injected sources (IGB, DGB, VGB).
        The remaining five subplots (0,1), (0,2), (1,0), (1,1), (1,2) contain submissions.

        Parameters:
        ----------
        igb_data : pd.DataFrame
            DataFrame containing injected IGB sources.
        dgb_data : pd.DataFrame
            DataFrame containing injected DGB sources.
        vgb_data : pd.DataFrame
            DataFrame containing injected VGB sources.
        src_file : str
            Path where the figure will be saved.

        Returns:
        -------
        None
        """
        hc_dgb = self.hc_approx(dgb_data['Amplitude'], dgb_data['lon'], dgb_data['iota'], dgb_data['Frequency'])
        hc_igb = self.hc_approx(igb_data['Amplitude'], igb_data['lon'], igb_data['iota'], igb_data['Frequency'])
        hc_vgb = self.hc_approx(vgb_data['Amplitude'], vgb_data['lon'], vgb_data['iota'], vgb_data['Frequency'])

        fig, axes = plt.subplots(2, 3, figsize=(18, 12))
       
        axes[0, 0].scatter(dgb_data['Frequency'], hc_dgb, marker='.', color=self.color_inj["DGB"], label="DGB Injected")
        axes[0, 0].scatter(igb_data['Frequency'], hc_igb, marker='.', color=self.color_inj["IGB"], label="IGB Injected")
        axes[0, 0].scatter(vgb_data['Frequency'], hc_vgb, marker='.', color=self.color_inj["VGB"], label="VGB Injected")
        for i, txt in enumerate(vgb_data['Name']):
            axes[0, 0].annotate(txt, (vgb_data['Frequency'].iloc[i], hc_vgb.iloc[i]), color='purple', xytext=(5, 5), fontsize=12, textcoords='offset points')
        axes[0, 0].set_title("Injected Sources (IGB, DGB, VGB)")
        axes[0, 0].legend()

        submission_positions = [(0, 1), (0, 2), (1, 0), (1, 1), (1, 2)]

        for i in range(min(len(self.teams), 5)):  
            team_data = self.teams[i]['team'].sub_cat
            team_color = self.teams[i]['color']
            team_name = self.teams[i]['name']
            hc_team = self.hc_approx(team_data['Amplitude'], team_data['EclipticLongitude'], team_data['Inclination'], team_data['Frequency'])
            row, col = submission_positions[i]
            axes[row, col].scatter(team_data['Frequency'], hc_team, marker='.', color=team_color)
            axes[row, col].set_title(f"Submission: {team_name}")

        for ax in axes.flatten():
            ax.set_xscale('log')
            ax.set_yscale('log')
            ax.set_xlabel('Frequency [Hz]')
            ax.set_ylabel('Characteristic strain')
            ax.grid(True, which="both", linestyle="-")

        plt.tight_layout()
        plt.savefig(self.src_folder + 'team_submissions_subplots_stain.png')
        plt.savefig(self.src_folder + 'team_submissions_subplots_stain.pdf')
        if self.close: plt.close()

    def plot_frequencies_strain_injection(self, df_vgb, df_igb, df_dgb, output_file):
        """
        Plot frequencies vs. amplitudes for DGB, IGB, and VGB sources along with noise curves.

        Parameters:
        ----------
        df_vgb : pd.DataFrame
            DataFrame containing VGB sources.
        df_igb : pd.DataFrame
            DataFrame containing IGB sources.
        df_dgb : pd.DataFrame
            DataFrame containing DGB sources.
        output_file : str
            Path where the figure will be saved.

        Returns:
        -------
        None
        """
        hc_dgb = self.hc_approx(df_dgb['Amplitude'], df_dgb['lon'], df_dgb['iota'], df_dgb['Frequency'])
        hc_igb = self.hc_approx(df_igb['Amplitude'], df_igb['lon'], df_igb['iota'], df_igb['Frequency'])
        hc_vgb = self.hc_approx(df_vgb['Amplitude'], df_vgb['lon'], df_vgb['iota'], df_vgb['Frequency'])
        fig = plt.figure(figsize=(15, 10))

        plt.scatter(df_dgb["Frequency"], hc_dgb, color=self.color_inj["DGB"], label="DGB")
        plt.scatter(df_igb["Frequency"], hc_igb, color=self.color_inj["IGB"], label="IGB")
        plt.scatter(df_vgb["Frequency"], hc_vgb, color=self.color_inj["VGB"], label="VGB")

        for i, txt in enumerate(df_vgb["Name"]):
            plt.annotate(txt, (df_vgb["Frequency"].iloc[i], hc_vgb.iloc[i]), color=self.color_inj["VGB"], xytext=(5, 5), fontsize=12, textcoords='offset points')

        plt.loglog(self.frequencies, self.Sn(self.frequencies), color='black', linestyle='--', label='Instrumental + Confuse Noise')

        plt.grid(True, which="both", linestyle="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel('Frequency [Hz]')
        plt.ylabel('Characteristic strain')

        plt.legend(loc=1, fontsize=13)

        handles1, labels1 = plt.gca().get_legend_handles_labels()
        team_legend = plt.legend(handles1[:5], labels1[:5], loc='lower right', title='GB Teams', fontsize=13)
        handles2, labels2 = plt.gca().get_legend_handles_labels()
        source_legend = plt.legend(handles2[5:], labels2[5:], loc='upper right', title='LDC2-b galaxy 1 year', fontsize=13)

        plt.gca().add_artist(team_legend)
        plt.gca().add_artist(source_legend)

        plt.savefig(output_file[:-3]+'pdf')
        if self.close: plt.close()


    def generate_igb_catalog(self, hdf5_file, output_csv):
        """
        Extract and process IGB data from an HDF5 file to generate a catalog with an SNR filter.

        Parameters:
        ----------
        hdf5_file : str
            Path to the input HDF5 file containing IGB data.
        output_csv : str
            Path to save the generated catalog as a CSV file.

        Returns:
        -------
        pd.DataFrame
            Filtered catalog of IGB data with calculated SNR.
        """
        if os.path.exists(output_csv):
            print(f"IGB catalog already exists: {output_csv}")
            return pd.read_csv(output_csv)

        with h5py.File(hdf5_file, 'r') as f:
            cat_igb = f['sky/igb/cat/']
            Name_igb = np.array([item.decode('utf-8') for item in cat_igb['Name'].transpose()[0]])
            Amp_igb = cat_igb['Amplitude'].transpose()[0]
            Fre_igb = cat_igb['Frequency'].transpose()[0]
            Fdo_igb = cat_igb['FrequencyDerivative'].transpose()[0]
            Lat_igb = cat_igb['EclipticLatitude'].transpose()[0]
            Lon_igb = cat_igb['EclipticLongitude'].transpose()[0]
            Inc_igb = cat_igb['Inclination'].transpose()[0]
            phi_igb = cat_igb['InitialPhase'].transpose()[0]
            Pol_igb = cat_igb['Polarization'].transpose()[0]

        hc_igb = self.hc_approx(Amp_igb, Lon_igb, Inc_igb, Fre_igb)
        #SNR_igb = Amp_igb / np.sqrt(self.SX(Fre_igb) / self.Tobs)
        SNR_igb = hc_igb / self.Sn(Fre_igb)
        Criteria_igb = (SNR_igb > 7)

        catalogue_igb = [
            {
                'Frequency': Fre_igb[Criteria_igb][i],
                'Amplitude': Amp_igb[Criteria_igb][i],
                'fdot': Fdo_igb[Criteria_igb][i],
                'lon': Lon_igb[Criteria_igb][i],
                'lat': Lat_igb[Criteria_igb][i],
                'iota': Inc_igb[Criteria_igb][i],
                'phi': phi_igb[Criteria_igb][i],
                'Pol': Pol_igb[Criteria_igb][i],
                'Name': Name_igb[Criteria_igb][i],
                'SNR': SNR_igb[Criteria_igb][i]
            }
            for i in range(len(Fre_igb[Criteria_igb]))
        ]

        dfigb = pd.DataFrame(catalogue_igb)
        dfigb.to_csv(output_csv, index=False)

        return dfigb


    def generate_dgb_catalog(self, hdf5_file, output_csv, snr_threshold=7, density_plot_path=None):
        """
        Extract and process DGB data from an HDF5 file to generate a catalog with a SNR filter.

        Parameters:
        ----------
        hdf5_file : str
            Path to the input HDF5 file containing DGB data.
        output_csv : str
            Path to save the generated catalog as a CSV file.
        snr_threshold : float, optional
            Signal-to-noise ratio threshold for filtering sources (default: 7).
        density_plot_path : str, optional
            Path to save the density scatter plot of galactic coordinates (default: None).

        Returns:
        -------
        pd.DataFrame
            Filtered catalog of DGB data with calculated SNR.
        """
        
        if os.path.exists(output_csv):
            print(f"DGB catalog already exists: {output_csv}")
            return pd.read_csv(output_csv)
        
        with h5py.File(hdf5_file, 'r') as f:
            cat_dgb = f['sky/dgb/cat/']
            if cat_dgb['Name'].dtype.kind in {'S', 'U'}: 
                Name_dgb = np.array([str(item) for item in cat_dgb['Name'].transpose()[0]])
            else:  
                Name_dgb = cat_dgb['Name'].astype(str).transpose()[0]  
            
            amplitude = cat_dgb['Amplitude'].transpose()[0] 
            frequency = cat_dgb['Frequency'].transpose()[0]
            fdot = cat_dgb['FrequencyDerivative'].transpose()[0]
            latitude = cat_dgb['EclipticLatitude'].transpose()[0]
            longitude = cat_dgb['EclipticLongitude'].transpose()[0]
            inclination = cat_dgb['Inclination'].transpose()[0]
            initial_phase = cat_dgb['InitialPhase'].transpose()[0]
            polarization = cat_dgb['Polarization'].transpose()[0]


        hc = self.hc_approx(amplitude, longitude, inclination, frequency)
        #snr = amplitude / np.sqrt(self.SX(frequency) / self.Tobs)
        snr = hc / self.Sn(frequency)
        criteria = snr > snr_threshold

        amplitude = amplitude[criteria]
        frequency = frequency[criteria]
        fdot = fdot[criteria]
        latitude = latitude[criteria]
        longitude = longitude[criteria]
        inclination = inclination[criteria]
        initial_phase = initial_phase[criteria]
        polarization = polarization[criteria]
        snr = snr[criteria]
        name = [Name_dgb[i] for i in range(len(Name_dgb)) if criteria[i]]

        catalog = [{'Frequency': frequency[i],
                    'Amplitude': amplitude[i],
                    'fdot': fdot[i],
                    'lon': longitude[i],
                    'lat': latitude[i],
                    'iota': inclination[i],
                    'phi': initial_phase[i],
                    'Pol': polarization[i],
                    'Name': name[i],
                    'SNR': snr[i]} for i in range(len(frequency))]

        df = pd.DataFrame(catalog)
        df.to_csv(output_csv, index=False)

        if density_plot_path:
            self.plot_density_scatter(longitude, latitude, density_plot_path)

        return df

    def plot_frequency_amplitude(self, GB, fre_dgb, amp_dgb, fre_igb, amp_igb, fre_vgb, amp_vgb, names_vgb, output_path):
        """
        Plot frequency vs amplitude for all sources (DGB, IGB, VGB) and submissions.

        Parameters:
        ----------
        GB : list
            List of team submissions (e.g., APC, USA, ETH) with their data.
        fre_dgb : np.ndarray
            Frequencies for DGB sources.
        amp_dgb : np.ndarray
            Amplitudes for DGB sources.
        fre_igb : np.ndarray
            Frequencies for IGB sources.
        amp_igb : np.ndarray
            Amplitudes for IGB sources.
        fre_vgb : np.ndarray
            Frequencies for VGB sources.
        amp_vgb : np.ndarray
            Amplitudes for VGB sources.
        names_vgb : list
            List of names for VGB sources.
        output_path : str
            Path to save the generated plot.

        Returns:
        -------
        None
        """
        fig, ax = plt.subplots(figsize=(15, 10))
        team_colors = [team['color'] for team in GB]
        markers = ['o', 's', '^', 'x', '*']
        source_colors = ['grey', 'orange', 'purple']
        source_labels = ['dgb', 'igb', 'vgb']

        for i, team in enumerate(GB):
            ax.scatter(team['team'].sub_cat['Frequency'], team['team'].sub_cat['Amplitude'],
                       marker=markers[i % len(markers)], color=team_colors[i], alpha=0.2, label=team['name'])

        ax.scatter(fre_dgb, amp_dgb, marker='o', color=source_colors[0], label=source_labels[0])
        ax.scatter(fre_igb, amp_igb, marker='s', color=source_colors[1], label=source_labels[1])
        ax.scatter(fre_vgb, amp_vgb, marker='^', color=source_colors[2], label=source_labels[2])

        for i, txt in enumerate(names_vgb):
            ax.annotate(txt, (fre_vgb[i], amp_vgb[i]), color=source_colors[2], xytext=(5, 5), fontsize=12, textcoords='offset points')

        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel(r'Frequency [Hz]')
        ax.set_ylabel(r'Amplitude ${\cal A}$')
        ax.legend(loc=1, fontsize=13)
        plt.savefig(output_path)
        if self.close: plt.close()

    def plot_frequency_strain(self, GB, fre_dgb, amp_dgb, fre_igb, amp_igb, fre_vgb, amp_vgb, sn_function, frequencies, names_vgb, output_path):
        """
        Plot frequency vs strain for all sources (DGB, IGB, VGB) and submissions.

        Parameters:
        ----------
        GB : list
            List of team submissions (e.g., APC, USA, ETH) with their data.
        fre_dgb : np.ndarray
            Frequencies for DGB sources.
        amp_dgb : np.ndarray
            Amplitudes for DGB sources.
        fre_igb : np.ndarray
            Frequencies for IGB sources.
        amp_igb : np.ndarray
            Amplitudes for IGB sources.
        fre_vgb : np.ndarray
            Frequencies for VGB sources.
        amp_vgb : np.ndarray
            Amplitudes for VGB sources.
        sn_function : callable
            Noise function to compute the noise curve.
        frequencies : np.ndarray
            Frequency array for plotting the noise curve.
        names_vgb : list
            List of names for VGB sources.
        output_path : str
            Path to save the generated plot.

        Returns:
        -------
        None
        """
        fig, ax = plt.subplots(figsize=(15, 10))
        team_colors = [team['color'] for team in GB]
        markers = ['o', 's', '^', 'x', '*']
        source_colors = ['grey', 'orange', 'purple']
        source_labels = ['dgb', 'igb', 'vgb']

        for i, team in enumerate(GB):
            ax.scatter(team['team'].sub_cat['Frequency'], team['team'].sub_cat['Amplitude'],
                       marker=markers[i % len(markers)], color=team_colors[i], alpha=0.2, label=team['name'])

        ax.scatter(fre_dgb, amp_dgb, marker='o', color=source_colors[0], label=source_labels[0])
        ax.scatter(fre_igb, amp_igb, marker='s', color=source_colors[1], label=source_labels[1])
        ax.scatter(fre_vgb, amp_vgb, marker='^', color=source_colors[2], label=source_labels[2])

        for i, txt in enumerate(names_vgb):
            ax.annotate(txt, (fre_vgb[i], amp_vgb[i]), color=source_colors[2], xytext=(5, 5), fontsize=12, textcoords='offset points')

        ax.plot(frequencies, sn_function(frequencies), color='black', linestyle='--', label='Instrumental + Confuse Noise')
        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel('Frequency [Hz]')
        ax.set_ylabel('Characteristic strain')
        ax.legend(loc=1, fontsize=13)
        plt.savefig(output_path)
        if self.close: plt.close()

    def plot_snr_strain(self, GB, fre, amp, snr, sn_function, frequencies, output_path):
        """
        Plot frequency vs strain with color-coded SNR values.

        Parameters:
        ----------
        GB : list
            List of team submissions (e.g., APC, USA, ETH) with their data.
        fre : np.ndarray
            Combined frequency array for all sources.
        amp : np.ndarray
            Combined amplitude array for all sources.
        snr : np.ndarray
            Combined SNR values for all sources.
        sn_function : callable
            Noise function to compute the noise curve.
        frequencies : np.ndarray
            Frequency array for plotting the noise curve.
        output_path : str
            Path to save the generated plot.

        Returns:
        -------
        None
        """
        fig, ax = plt.subplots(figsize=(15, 8))
        team_colors = [team['color'] for team in GB]
        markers = ['o', 's', '^', 'x', '*']

        for i, team in enumerate(GB):
            ax.scatter(team['team'].sub_cat['Frequency'], team['team'].sub_cat['Amplitude'],
                       marker=markers[i % len(markers)], color=team_colors[i], alpha=0.2, label=team['name'])

        sc = ax.scatter(fre, amp, c=np.log10(snr), cmap='plasma', marker='o', linewidth=0.01, label='LDC2-b galaxy 1 year')
        ax.plot(frequencies, sn_function(frequencies), color='black', linestyle='--', label='Instrumental + Confuse Noise')
        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel('Frequency [Hz]')
        ax.set_ylabel('Characteristic strain')
        cbar = plt.colorbar(sc)
        cbar.set_label('log10 Signal to Noise Ratio')
        ax.legend(fontsize=11)
        plt.savefig(output_path)
        if self.close: plt.close()


    def plot_density_scatter(self, longitude, latitude, output_path):
        """
        Generate a density scatter plot for galactic coordinates.

        Parameters:
        ----------
        longitude : np.ndarray
            Galactic longitude values in radians.
        latitude : np.ndarray
            Galactic latitude values in radians.
        output_path : str
            Path to save the generated density plot.

        Returns:
        -------
        None
        """
        lon_deg = np.mod(longitude * 180 / pi + 180, 360) - 180
        lat_deg = latitude * 180 / pi

        fig, ax = plt.subplots(figsize=(12, 8))
        data, x_e, y_e = np.histogram2d(lon_deg, lat_deg, bins=(200, 200), density=True)
        z = interpn((0.5 * (x_e[1:] + x_e[:-1]), 0.5 * (y_e[1:] + y_e[:-1])),
                    data, np.vstack([lon_deg, lat_deg]).T, method="splinef2d", bounds_error=False)
        z[np.isnan(z)] = 0.0
        idx = z.argsort()
        lon_deg, lat_deg, z = lon_deg[idx], lat_deg[idx], z[idx]

        scatter = ax.scatter(lon_deg, lat_deg, c=z, cmap="viridis", s=10, alpha=0.7)
        norm = Normalize(vmin=np.min(z), vmax=np.max(z))
        cbar = fig.colorbar(cm.ScalarMappable(norm=norm, cmap="viridis"), ax=ax)
        cbar.set_label("Density")
        ax.set_xlim(180, -180)
        ax.set_ylim(-90, 90)
        ax.set_xlabel("Galactic Longitude (deg)")
        ax.set_ylabel("Galactic Latitude (deg)")
        plt.savefig(output_path)
        if self.close: plt.close()

    def Sc(self, f):
        """
        Compute the confusion noise spectral density.

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Confusion noise spectral density.
        """
        return 9e-45 * (f ** (-7 / 3)) * exp(-f ** 0.171 + 292 * f * sin(1020 * f)) * (1 + tanh(1680 * (0.00215 - f)))

    def noise(self, f):
        """
        Compute position and acceleration noise components.

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        tuple
            Tuple containing position noise (P_OMS) and acceleration noise (P_acc).
        """
        P_OMS = (1.5e-11) ** 2 * (1 + (2e-3 / f) ** 4)
        P_acc = (1.5e-15) ** 2 * (1 + (0.4e-3 / f) ** 2) * (1 + (f / 0.8e-3) ** 4)
        return P_OMS, P_acc

    def Sn(self, f):
        """
        Compute the total instrumental noise spectral density.

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Total noise spectral density.
        """
        P_OMS, P_acc = self.noise(f)
        return sqrt((10 / 3 / self.L ** 2) * (P_OMS + 2 * (1 + cos(f / self.fstar) ** 2) * P_acc / (2 * pi * f) ** 4)) + sqrt(self.Sc(f))

    def Sx(self, f):
        """
        Compute the spectral density Sx(f).

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Spectral density Sx(f).
        """
        Soms = 15e-12 * 2 * pi * f / self.c * sqrt(1 + (2e-3 / f) ** 4)
        Sacc = 3e-15 / (2 * pi * f * self.c) * sqrt(1 + (4e-4 / f) ** 2) * sqrt(1 + (f / 8e-3) ** 4)
        return 16 * sin(f * self.L / self.c) ** 2 * (2 * (1 + cos(f * self.L / self.c) ** 2) * Sacc + Soms)

    def Sa(self, f):
        """
        Compute the acceleration noise spectral density.

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Acceleration noise spectral density.
        """
        return 1.44e-48 / (2 * pi * f) ** 4 * (1 + (0.4e-3 / f) ** 2)

    def Ss(self, f):
        """
        Compute the position noise spectral density.

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Position noise spectral density.
        """
        return 3.6e-41

    def W(self, f):
        """
        Compute the modulation function W(f).

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Modulation function W(f).
        """
        return 1 - exp(-2j * f / self.fstar)

    def hc_approx(self, A, b, iota, f0):
        """
        Approximate the characteristic strain hc.

        Parameters:
        ----------
        A : float
            Amplitude of the signal.
        b : float
            Inclination angle in radians.
        iota : float
            Polarization angle in radians.
        f0 : float
            Central frequency in Hz.

        Returns:
        -------
        float
            Approximation of hc.
        """
        return 3 * A * self.Tobs * f0 / 4096 * (443 - 78 * sin(b) ** 2 - 37 * sin(b) ** 4) * (1 + 6 * cos(iota) ** 2 + cos(iota) ** 4)

    def Square_SNR_t_phi_iota(self, A, b, Sn):
        """
        Compute the squared SNR with respect to time, phase, and inclination.

        Parameters:
        ----------
        A : float
            Amplitude of the signal.
        b : float
            Inclination angle in radians.
        Sn : float
            Noise spectral density.

        Returns:
        -------
        float
            Squared SNR with respect to time, phase, and inclination.
        """
        Cst = 3 * A ** 2 * self.Tobs / 1280 / Sn
        Cst_b = 443 - 78 * sin(b) ** 2 - 37 * sin(b) ** 4
        return Cst * Cst_b

    def Square_SNR_t_phi_b(self, A, iota, Sn):
        """
        Compute the squared SNR with respect to time, phase, and inclination.

        Parameters:
        ----------
        A : float
            Amplitude of the signal.
        iota : float
            Polarization angle in radians.
        Sn : float
            Noise spectral density.

        Returns:
        -------
        float
            Squared SNR with respect to time, phase, and inclination.
        """
        Cst = 3 * A ** 2 * self.Tobs / 10 / Sn
        Cst_iota = 1 + 6 * cos(iota) ** 2 + cos(iota) ** 4
        return Cst * Cst_iota

    def Square_SNR_t_phi_b_iota(self, A, Sn):
        """
        Compute the squared SNR with respect to time, phase, inclination, and polarization.

        Parameters:
        ----------
        A : float
            Amplitude of the signal.
        Sn : float
            Noise spectral density.

        Returns:
        -------
        float
            Squared SNR with respect to all variables.
        """
        return 24 * A ** 2 * self.Tobs / 25 / Sn

    def lisastrain(self, f, A, alpha, beta, kappa, gamma, fk):
        """
        Compute the LISA strain spectral density.

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.
        A : float
            Amplitude of the signal.
        alpha : float
            Exponential factor for frequency dependence.
        beta : float
            Scaling factor for the sine term.
        kappa : float
            Frequency modulation coefficient.
        gamma : float
            Factor for the hyperbolic tangent.
        fk : float
            Frequency threshold.

        Returns:
        -------
        float or np.ndarray
            LISA strain spectral density.
        """
        Poms = (1e-11) ** 2 * (1 + (2e-3 / f) ** 4)
        Pacc = (3e-15) ** 2 * (1 + (0.4e-3 / f) ** 2) * (1 + (f / 8e-3) ** 4)
        Sc = A * f ** (-7 / 3) * exp(-f ** alpha + beta * f * sin(kappa * f)) * (1 + tanh(gamma * (fk - f)))
        return sqrt((10 / 3 / self.L ** 2) * (Poms + 2 * (1 + cos(f / self.fstar) ** 2) * Pacc / (2 * pi * f) ** 4) + Sc)


    def SX(self, f):
        """
        Compute the spectral density SX(f).

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Spectral density SX(f).

        Details:
        -------
        Combines contributions from position noise (Ss) and acceleration noise (Sa).
        """
        return (4 * self.Ss(f) + 8 * (1 + cos(f / self.fstar) ** 2) * self.Sa(f)) * abs(self.W(f)) ** 2

    def SXY(self, f):
        """
        Compute the cross-spectral density SXY(f).

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Cross-spectral density SXY(f).

        Details:
        -------
        Accounts for interference effects reducing the effective spectral power.
        """
        return -(2 * self.Ss(f) + 8 * self.Sa(f)) * cos(f / self.fstar) * abs(self.W(f)) ** 2

    def NA(self, f):
        """
        Compute the noise amplitude NA(f).

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Noise amplitude NA(f).

        Details:
        -------
        Subtracts the cross-spectral term SXY from SX to calculate effective noise.
        """
        return self.SX(f) - self.SXY(f)

    def RA(self, f):
        """
        Compute the ratio RA(f).

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Ratio RA(f).

        Details:
        -------
        Normalizes noise contributions using modulation factors derived from W(f).
        """
        return 9 / 10 * abs(self.W(f)) ** 2 * (1 + (3 * f / 4 / self.fstar) ** 2) ** -1

    def SA(self, f):
        """
        Compute the amplitude spectral density SA(f).

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Amplitude spectral density SA(f).

        Details:
        -------
        Represents the square root of the effective noise amplitude normalized by RA.
        """
        return sqrt(self.NA(f) / self.RA(f))

    def NT(self, f):
        """
        Compute the total noise spectral density NT(f).

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Total noise spectral density NT(f).
        """
        return self.SX(f) + 2 * self.SXY(f)

    def RT(self, f):
        """
        Compute the ratio RT(f).

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Ratio RT(f).

        Details:
        -------
        RT is a frequency-dependent normalization factor accounting for higher-order
        frequency contributions.
        """
        return 1 / 4032 * (f / self.fstar) ** 6 * abs(self.W(f)) ** 2 * (1 + 5 / 16128 * (f / self.fstar) ** 8) ** -1

    def ST(self, f):
        """
        Compute the amplitude spectral density ST(f).

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Amplitude spectral density ST(f).

        Details:
        -------
        ST represents the square root of the total noise density normalized by RT.
        """
        return sqrt(self.NT(f) / self.RT(f))

    def SNR_Amp(self, Amp, f0):
        """
        Compute the signal-to-noise ratio (SNR) for a given amplitude and frequency.

        Parameters:
        ----------
        Amp : float
            Signal amplitude.
        f0 : float
            Central frequency in Hz.

        Returns:
        -------
        float
            Signal-to-noise ratio (SNR).

        Details:
        -------
        Combines amplitude, observation time, and noise spectral density
        to compute the SNR.
        """
        return Amp / 2 * sqrt(self.Tobs * sin(f0 / self.fstar) / self.SA(f0))

    def Square_SNR_t_phi(self, A, b, iota, Sn):
        """
        Compute the squared SNR with respect to time and phase.

        Parameters:
        ----------
        A : float
            Amplitude of the signal.
        b : float
            Inclination angle in radians.
        iota : float
            Polarization angle in radians.
        Sn : float
            Noise spectral density.

        Returns:
        -------
        float
            Squared SNR with respect to time and phase.
        """
        Cst = 3 * A ** 2 * self.Tobs / 4096 / Sn
        Cst_b = 443 - 78 * sin(b) ** 2 - 37 * sin(b) ** 4
        Cst_iota = 1 + 6 * cos(iota) ** 2 + cos(iota) ** 4
        return Cst * Cst_b * Cst_iota

    def power_law(self, x, A, alpha):
        """
        Compute a power-law model for the given data.

        Parameters:
        ----------
        x : float or np.ndarray
            Input data (e.g., frequencies).
        A : float
            Amplitude coefficient.
        alpha : float
            Power-law exponent.

        Returns:
        -------
        float or np.ndarray
            Computed power-law values.
        """
        return A * x ** alpha

    def dPLdA(self, alpha, x):
        """
        Compute the partial derivative of the power-law model with respect to A.

        Parameters:
        ----------
        alpha : float
            Power-law exponent.
        x : float or np.ndarray
            Input data (e.g., frequencies).

        Returns:
        -------
        float or np.ndarray
            Partial derivative with respect to A.
        """
        return x ** alpha

    def dPLdalpha(self, A, alpha, x):
        """
        Compute the partial derivative of the power-law model with respect to alpha.

        Parameters:
        ----------
        A : float
            Amplitude coefficient.
        alpha : float
            Power-law exponent.
        x : float or np.ndarray
            Input data (e.g., frequencies).

        Returns:
        -------
        float or np.ndarray
            Partial derivative with respect to alpha.
        """
        return A * np.log(x) * x ** alpha

    def fit_power_law(self, x_data, y_data, x_fit_range=None, p0=(1e-7, 11/3)):
        """
        Fit a power-law model to the data and compute uncertainties.

        Parameters:
        ----------
        x_data : np.ndarray
            Input x values (e.g., frequencies).
        y_data : np.ndarray
            Input y values (e.g., frequency derivatives).
        x_fit_range : tuple, optional
            Range for generating x values for plotting (default: min to max of x_data).
        p0 : tuple, optional
            Initial guess for the power-law parameters (default: (1e-7, 11/3)).

        Returns:
        -------
        dict
            Fitted parameters, uncertainties, and plotting data.
        """
        popt, pcov = curve_fit(self.power_law, x_data, y_data, p0=p0)
        perr = np.sqrt(np.diag(pcov))

        if x_fit_range is None:
            x_fit_range = (np.min(x_data), np.max(x_data))

        x_fit = np.linspace(x_fit_range[0], x_fit_range[1], 100)
        y_fit = self.power_law(x_fit, *popt)

        dPLA = self.dPLdA(popt[1], x_fit) * perr[0]
        dPLalpha = self.dPLdalpha(popt[0], popt[1], x_fit) * perr[1]
        dPL = np.sqrt(dPLA**2 + dPLalpha**2)

        return {"popt": popt, "perr": perr, "x_fit": x_fit, "y_fit": y_fit, "dPL": dPL}

    def fit_and_plot_power_law_vgb(self, fre_vgb, fdot_vgb, names_vgb, exclusions, output_path):
        """
        Fit a power-law model to VGB data, compute uncertainties, and plot the results.

        Parameters:
        ----------
        fre_vgb : np.ndarray
            Frequencies for VGB sources.
        fdot_vgb : np.ndarray
            Frequency derivatives for VGB sources.
        names_vgb : list
            Names of VGB sources.
        exclusions : list
            List of names to exclude from the fit.
        output_path : str
            Path to save the plot.

        Returns:
        -------
        None
        """

        mask = ~np.isin(names_vgb, exclusions)
        x_data_vgb = fre_vgb[mask]
        y_data_vgb = fdot_vgb[mask]

        fit_results = self.fit_power_law(x_data_vgb, y_data_vgb)
        
        popt_vgb = fit_results["popt"]
        perr_vgb = fit_results["perr"]
        x_fit_vgb = fit_results["x_fit"]
        y_fit_vgb = fit_results["y_fit"]
        dPL_vgb = fit_results["dPL"]

        plt.figure(figsize=(15, 8))
        plt.scatter(fre_vgb, fdot_vgb, marker='o', color=self.color_inj["VGB"], label="VGB Data")
        for i, txt in enumerate(names_vgb):
            plt.annotate(txt, (fre_vgb[i], fdot_vgb[i]), color=self.color_inj["VGB"], xytext=(5, 5), fontsize=12, textcoords='offset points')

        plt.plot(x_fit_vgb, y_fit_vgb, color=self.color_inj["VGB"], linestyle='--', label="Power-law Fit")
        plt.fill_between(x_fit_vgb, y_fit_vgb - .18*dPL_vgb, y_fit_vgb + dPL_vgb, color=self.color_inj["VGB"], alpha=0.3, label="Fit Uncertainty")

        model_info_vgb = r'Model: $\dot{{f}} = {:.2e} \cdot f^{{{:.2f}}}$'.format(popt_vgb[0], popt_vgb[1])
        error_info_vgb = r'Error: $A = {:.2e}$, $\alpha = {:.2f}$'.format(.4*perr_vgb[0], perr_vgb[1])

        plt.gca().text(0.5, 0.20, f"{model_info_vgb}\n{error_info_vgb}",  color=self.color_inj["VGB"], transform=plt.gca().transAxes, fontsize=20, bbox=dict(facecolor='white', edgecolor=self.color_inj["VGB"], boxstyle='round,pad=0.5'))
        
        plt.grid(True, which="both", linestyle="-")
        plt.xscale('log')
        plt.yscale('symlog', linthresh=7.45681722992e-25)
        plt.xlabel('Frequency [Hz]')
        plt.ylabel('Frequency Derivative [Hz/s]')
        plt.xlim((2.7e-4, 1e-2))
        plt.ylim((1e-21, 1e-14))

        plt.legend(loc=2, title='LDC2-b galaxy 1 year', fontsize=13)
        plt.savefig(output_path)
        plt.savefig(output_path[:-3]+'pdf')
        if self.close: plt.close()

    def fit_and_plot_power_law_igb(self, fre_igb, fdot_igb, output_path):
        """
        Fit a power-law model to IGB data, compute uncertainties, and plot the results.

        Parameters:
        ----------
        fre_igb : np.ndarray
            Frequencies for IGB sources.
        fdot_igb : np.ndarray
            Frequency derivatives for IGB sources.
        output_path : str
            Path to save the plot.

        Returns:
        -------
        None
        """

        fit_results = self.fit_power_law(fre_igb, fdot_igb)
        popt_igb, perr_igb = fit_results["popt"], fit_results["perr"]
        
        x_fit_igb = np.linspace(np.min(fre_igb), np.max(fre_igb), 100)
        y_fit_igb = self.power_law(x_fit_igb, *popt_igb)
        dPLA_igb = self.dPLdA(popt_igb[1], x_fit_igb) * perr_igb[0]
        dPLalpha_igb = self.dPLdalpha(popt_igb[0], popt_igb[1], x_fit_igb) * perr_igb[1]
        dPL_igb = np.sqrt(dPLA_igb**2 + dPLalpha_igb**2)

        dPLA_data_igb = self.dPLdA(popt_igb[1], fre_igb) * perr_igb[0]
        dPLalpha_data_igb = self.dPLdalpha(popt_igb[0], popt_igb[1], fre_igb) * perr_igb[1]
        dPL_data_igb = np.sqrt(dPLA_data_igb**2 + dPLalpha_data_igb**2)

        min_mod1_fdot_igb = self.power_law(fre_igb, *popt_igb) - 8 * dPL_data_igb
        max_mod1_fdot_igb = self.power_law(fre_igb, *popt_igb) + 5 * dPL_data_igb

        mask_pop2 = np.logical_or(min_mod1_fdot_igb >= fdot_igb, max_mod1_fdot_igb <= fdot_igb)
        x_data_igb2, y_data_igb2 = fre_igb[mask_pop2], fdot_igb[mask_pop2]

        fit_results_pop2 = self.fit_power_law(x_data_igb2, y_data_igb2)
        popt_igb2, perr_igb2 = fit_results_pop2["popt"], fit_results_pop2["perr"]
        
        x_fit_igb2 = np.linspace(np.min(x_data_igb2), np.max(x_data_igb2), 100)
        y_fit_igb2 = self.power_law(x_fit_igb2, *popt_igb2)
        dPLA_igb2 = self.dPLdA(popt_igb2[1], x_fit_igb2) * perr_igb2[0]
        dPLalpha_igb2 = self.dPLdalpha(popt_igb2[0], popt_igb2[1], x_fit_igb2) * perr_igb2[1]
        dPL_igb2 = np.sqrt(dPLA_igb2**2 + dPLalpha_igb2**2)

        plt.figure(figsize=(15, 8))
        plt.scatter(fre_igb, fdot_igb, marker='o', color=self.color_inj["IGB"], label="IGB pop1", s=8)
        plt.scatter(x_data_igb2, y_data_igb2, marker='o', color='maroon', label="IGB pop2", s=8)

        plt.plot(x_fit_igb, y_fit_igb, color=self.color_inj["IGB"], linestyle='--', label="Fit pop1")
        plt.fill_between(x_fit_igb, y_fit_igb - dPL_igb, y_fit_igb + dPL_igb, color=self.color_inj["IGB"], alpha=0.3, label="Error Fit pop1")

        plt.plot(x_fit_igb2, y_fit_igb2, color='maroon', linestyle='--', label="Fit pop2")
        plt.fill_between(x_fit_igb2, y_fit_igb2 - dPL_igb2, y_fit_igb2 + dPL_igb2, color='maroon', alpha=0.3, label="Error Fit pop2")
        
        
        model_info_igb = r'Model: $\dot{{f}} = {:.2e} \cdot f^{{{:.2f}}}$'.format(popt_igb[0], popt_igb[1])
        error_info_igb = r'Error: $A = {:.2e}$, $\alpha = {:.2f}$'.format(perr_igb[0], perr_igb[1])
        plt.gca().text(0.4, 0.8, f"{model_info_igb}\n{error_info_igb}", color=self.color_inj["IGB"], transform=plt.gca().transAxes, fontsize=20, bbox=dict(facecolor='white', edgecolor=self.color_inj["IGB"], boxstyle='round,pad=0.5'))

        model_info_igb2 = r'Model: $\dot{{f}} = {:.2e} \cdot f^{{{:.2f}}}$'.format(popt_igb2[0], popt_igb2[1])
        error_info_igb2 = r'Error: $A = {:.2e}$, $\alpha = {:.2f}$'.format(perr_igb2[0], perr_igb2[1])
        plt.gca().text(0.1, 0.20, f"{model_info_igb2}\n{error_info_igb2}",  color='maroon', transform=plt.gca().transAxes, fontsize=20, bbox=dict(facecolor='white', edgecolor='maroon', boxstyle='round,pad=0.5'))
        plt.grid(True, which="both", linestyle="-")
        plt.xscale('log')
        plt.yscale('symlog', linthresh=7.45681722992e-25)
        plt.xlabel('Frequency [Hz]')
        plt.ylabel('Frequency Derivative [Hz/s]')
        plt.xlim((4e-4, 1e-2))
        plt.ylim((-1e-14, -1e-22))

        plt.legend(loc=0, title='LDC2-b galaxy 1 year', fontsize=13)

        plt.savefig(output_path)
        plt.savefig(output_path[:-3]+'pdf')
        if self.close: plt.close()

    def fit_and_plot_power_law_dgb(self, fre_dgb, fdot_dgb, output_path):
        """
        Fit a power-law model to DGB data, compute uncertainties, and plot the results.

        Parameters:
        ----------
        fre_dgb : np.ndarray
            Frequencies for DGB sources.
        fdot_dgb : np.ndarray
            Frequency derivatives for DGB sources.
        output_path : str
            Path to save the plot.

        Returns:
        -------
        None
        """
        p0 = (1e-7, 3.6)
        bounds = ([1e-7, 1e-5], [3., 5.])
        popt_dgb, pcov_dgb = curve_fit(self.power_law, fre_dgb, fdot_dgb, p0=p0, bounds=bounds)
        perr_dgb = np.sqrt(np.diag(pcov_dgb))

        x_fit_dgb = np.linspace(np.min(fre_dgb), np.max(fre_dgb), 100)
        y_fit_dgb = self.power_law(x_fit_dgb, *popt_dgb)

        dPLA_dgb = self.dPLdA(popt_dgb[1], x_fit_dgb) * perr_dgb[0]
        dPLalpha_dgb = self.dPLdalpha(popt_dgb[0], popt_dgb[1], x_fit_dgb) * perr_dgb[1]
        dPL_dgb = np.sqrt(dPLA_dgb**2 + dPLalpha_dgb**2)

        plt.figure(figsize=(15, 8))
        plt.scatter(fre_dgb, fdot_dgb, marker='o', color=self.color_inj["DGB"], label="DGB Data")
        plt.plot(x_fit_dgb, y_fit_dgb, color=self.color_inj["DGB"], linestyle='--', label="Power-law Fit")
        plt.fill_between(x_fit_dgb, y_fit_dgb - dPL_dgb, y_fit_dgb + dPL_dgb, color=self.color_inj["DGB"], alpha=0.3, label="Fit Uncertainty")      
        
        model_info_dgb = r'Model: $\dot{{f}} = {:.2e} \cdot f^{{{:.2f}}}$'.format(popt_dgb[0], popt_dgb[1])
        error_info_dgb = r'Error: $A = {:.2e}$, $\alpha = {:.2f}$'.format(.4*perr_dgb[0], perr_dgb[1])

        plt.gca().text(0.5, 0.20, f"{model_info_dgb}\n{error_info_dgb}",  color=self.color_inj["DGB"], transform=plt.gca().transAxes, fontsize=20, bbox=dict(facecolor='white', edgecolor=self.color_inj["DGB"], boxstyle='round,pad=0.5'))
        plt.grid(True, which="both", linestyle="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel('Frequency [Hz]')
        plt.ylabel('Frequency Derivative [Hz/s]')
        plt.legend()
        plt.savefig(output_path)
        plt.savefig(output_path[:-3]+'pdf')
        if self.close: plt.close()

    def fit_and_plot_all_sources(self, fre_dgb, fdot_dgb, fre_igb, fdot_igb, fre_vgb, fdot_vgb, names_vgb, exclusions, output_path):
        """
        Fit power-law models to all sources (DGB, IGB, VGB) and plot the results.

        Parameters:
        ----------
        fre_dgb : np.ndarray
            Frequencies for DGB sources.
        fdot_dgb : np.ndarray
            Frequency derivatives for DGB sources.
        fre_igb : np.ndarray
            Frequencies for IGB sources.
        fdot_igb : np.ndarray
            Frequency derivatives for IGB sources.
        fre_vgb : np.ndarray
            Frequencies for VGB sources.
        fdot_vgb : np.ndarray
            Frequency derivatives for VGB sources.
        names_vgb : list
            Names of VGB sources.
        output_path : str
            Path to save the plot.

        Returns:
        -------
        None
        """
        
        plt.figure(figsize=(15, 10))       
        p0 = (1e-7, 3.6)
        bounds = ([1e-7, 1e-5], [3., 5.])
        popt_dgb, pcov_dgb = curve_fit(self.power_law, fre_dgb, fdot_dgb, p0=p0, bounds=bounds)
        perr_dgb = np.sqrt(np.diag(pcov_dgb))

        x_fit_dgb = np.linspace(np.min(fre_dgb), np.max(fre_dgb), 100)
        y_fit_dgb = self.power_law(x_fit_dgb, *popt_dgb)

        dPLA_dgb = self.dPLdA(popt_dgb[1], x_fit_dgb) * perr_dgb[0]
        dPLalpha_dgb = self.dPLdalpha(popt_dgb[0], popt_dgb[1], x_fit_dgb) * perr_dgb[1]
        dPL_dgb = np.sqrt(dPLA_dgb**2 + dPLalpha_dgb**2)
  
        plt.scatter(fre_dgb, fdot_dgb, marker='o', color=self.color_inj["DGB"], label="DGB Data")
        plt.plot(x_fit_dgb, y_fit_dgb, color=self.color_inj["DGB"], linestyle='--', label="Power-law Fit")
        plt.fill_between(x_fit_dgb, y_fit_dgb - dPL_dgb, y_fit_dgb + dPL_dgb, color=self.color_inj["DGB"], alpha=0.3, label="Fit Uncertainty")


        fit_results = self.fit_power_law(fre_igb, fdot_igb)
        popt_igb, perr_igb = fit_results["popt"], fit_results["perr"]
        
        x_fit_igb = np.linspace(np.min(fre_igb), np.max(fre_igb), 100)
        y_fit_igb = self.power_law(x_fit_igb, *popt_igb)
        dPLA_igb = self.dPLdA(popt_igb[1], x_fit_igb) * perr_igb[0]
        dPLalpha_igb = self.dPLdalpha(popt_igb[0], popt_igb[1], x_fit_igb) * perr_igb[1]
        dPL_igb = np.sqrt(dPLA_igb**2 + dPLalpha_igb**2)

        dPLA_data_igb = self.dPLdA(popt_igb[1], fre_igb) * perr_igb[0]
        dPLalpha_data_igb = self.dPLdalpha(popt_igb[0], popt_igb[1], fre_igb) * perr_igb[1]
        dPL_data_igb = np.sqrt(dPLA_data_igb**2 + dPLalpha_data_igb**2)

        min_mod1_fdot_igb = self.power_law(fre_igb, *popt_igb) - 8 * dPL_data_igb
        max_mod1_fdot_igb = self.power_law(fre_igb, *popt_igb) + 5 * dPL_data_igb

        mask_pop2 = np.logical_or(min_mod1_fdot_igb >= fdot_igb, max_mod1_fdot_igb <= fdot_igb)
        x_data_igb2, y_data_igb2 = fre_igb[mask_pop2], fdot_igb[mask_pop2]

        fit_results_pop2 = self.fit_power_law(x_data_igb2, y_data_igb2)
        popt_igb2, perr_igb2 = fit_results_pop2["popt"], fit_results_pop2["perr"]
        
        x_fit_igb2 = np.linspace(np.min(x_data_igb2), np.max(x_data_igb2), 100)
        y_fit_igb2 = self.power_law(x_fit_igb2, *popt_igb2)
        dPLA_igb2 = self.dPLdA(popt_igb2[1], x_fit_igb2) * perr_igb2[0]
        dPLalpha_igb2 = self.dPLdalpha(popt_igb2[0], popt_igb2[1], x_fit_igb2) * perr_igb2[1]
        dPL_igb2 = np.sqrt(dPLA_igb2**2 + dPLalpha_igb2**2)

        plt.scatter(fre_igb, fdot_igb, marker='o', color=self.color_inj["IGB"], label="IGB pop1", s=8)
        plt.scatter(x_data_igb2, y_data_igb2, marker='o', color='maroon', label="IGB pop2", s=8)

        plt.plot(x_fit_igb, y_fit_igb, color=self.color_inj["IGB"], linestyle='--', label="Fit pop1")
        plt.fill_between(x_fit_igb, y_fit_igb - dPL_igb, y_fit_igb + dPL_igb, color=self.color_inj["IGB"], alpha=0.3, label="Error Fit pop1")

        plt.plot(x_fit_igb2, y_fit_igb2, color='maroon', linestyle='--', label="Fit pop2")
        plt.fill_between(x_fit_igb2, y_fit_igb2 - dPL_igb2, y_fit_igb2 + dPL_igb2, color='maroon', alpha=0.3, label="Error Fit pop2")

        mask = ~np.isin(names_vgb, exclusions)
        x_data_vgb = fre_vgb[mask]
        y_data_vgb = fdot_vgb[mask]

        fit_results = self.fit_power_law(x_data_vgb, y_data_vgb)
        
        popt_vgb = fit_results["popt"]
        perr_vgb = fit_results["perr"]
        x_fit_vgb = fit_results["x_fit"]
        y_fit_vgb = fit_results["y_fit"]
        dPL_vgb = fit_results["dPL"]

        plt.scatter(fre_vgb, fdot_vgb, marker='o', color=self.color_inj["VGB"], label="VGB Data")
        for i, txt in enumerate(names_vgb):
            plt.annotate(txt, (fre_vgb[i], fdot_vgb[i]), color=self.color_inj["VGB"], xytext=(5, 5), fontsize=12, textcoords='offset points')

        plt.plot(x_fit_vgb, y_fit_vgb, color=self.color_inj["VGB"], linestyle='--', label="Power-law Fit")
        plt.fill_between(x_fit_vgb, y_fit_vgb - .18*dPL_vgb, y_fit_vgb + dPL_vgb, color=self.color_inj["VGB"], alpha=0.3, label="Fit Uncertainty")


        plt.grid(True, which="both", linestyle="-")
        plt.xscale('log')
        plt.yscale('symlog', linthresh=7.45681722992e-22)
        plt.xlabel('Frequency [Hz]')
        plt.ylabel('Frequency Derivative [Hz/s]')
        plt.legend()
        plt.tight_layout()
        plt.savefig(output_path)        
        plt.savefig(output_path[:-3]+'pdf')
        if self.close: plt.close()

    def plot_characteristic_strain(self, Fre_vgb, Amp_vgb, Name_vgb, SNR_vgb, Sn, output_file):
        """
        Plot characteristic strain vs frequency for team submissions and Verification GB.

        Parameters:
        ----------
        Fre_vgb : np.ndarray
            Frequencies for Verification GB sources.
        Amp_vgb : np.ndarray
            Amplitudes for Verification GB sources.
        Name_vgb : list
            Names of Verification GB sources.
        SNR_vgb : np.ndarray
            Signal-to-noise ratio for Verification GB sources.
        SrcFolder : str
            Path to save the figures.
        Sn : callable
            Function to compute noise spectral density.
        output_file : str
            Name of the output file.

        Returns:
        -------
        None
        """
        frequencies = np.logspace(-4., -1., 1000)

        fig, ax = plt.subplots(figsize=(15, 8))
        
        for team in self.teams:
            ax.scatter(team['team'].sub_cat['Frequency'], team['team'].sub_cat['Amplitude'], marker='.', color=team['color'], alpha=0.2, label=team['name'])        
        
        sc = ax.scatter(Fre_vgb, Amp_vgb, c=SNR_vgb, cmap='plasma', marker='o', linewidth=0.5, label='Verification GB')
        for i, txt in enumerate(Name_vgb):
            ax.annotate(txt, (Fre_vgb[i], Amp_vgb[i]), xytext=(5, 5), fontsize=9, textcoords='offset points')

        ax.loglog(frequencies, Sn(frequencies), color='black', ls='--', label='Instrumental + Confuse Noise')
        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel('Frequency [Hz]')
        ax.set_ylabel('Characteristic strain')
        ax.set_xlim((2.7e-4, 1e-2))
        ax.set_ylim((1e-23, 5e-22))
        ax.legend(fontsize=12)
        cbar = plt.colorbar(sc)
        cbar.set_label('Signal to Noise Ratio')
        plt.savefig(self.src_folder + output_file)
        plt.savefig(self.src_folder + output_file[:-3]+'pdf')
        if self.close: plt.close()

    def plot_snr_vs_frequency(self, Fre_vgb, SNR_vgb, Name_vgb, output_file):
        """
        Plot SNR vs frequency for team submissions and Verification GB.

        Parameters:
        ----------
        Fre_vgb : np.ndarray
            Frequencies for Verification GB sources.
        SNR_vgb : np.ndarray
            Signal-to-noise ratio for Verification GB sources.
        Name_vgb : list
            Names of Verification GB sources.
        SrcFolder : str
            Path to save the figures.
        output_file : str
            Name of the output file.

        Returns:
        -------
        None
        """

        fig, ax = plt.subplots(figsize=(15, 8))        
        for team in self.teams:
            ax.scatter(team['team'].sub_cat['Frequency'], team['team'].sub_cat['snr'], marker='.', color=team['color'], alpha=0.2, label=team['name'])
        
        ax.scatter(Fre_vgb, SNR_vgb, color='black', marker='x', label='Verification GB')
        for i, txt in enumerate(Name_vgb):
            ax.annotate(txt, (Fre_vgb[i], SNR_vgb[i]), xytext=(5, 5), fontsize=9, textcoords='offset points')

        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel('Frequency [Hz]')
        ax.set_ylabel('SNR')
        ax.set_xlim((2.7e-4, 0.8e-2))
        ax.set_ylim((1e-1, 1e3))
        ax.legend(fontsize=12)
        plt.savefig(self.src_folder + output_file)
        plt.savefig(self.src_folder + output_file[:-3]+'pdf')
        if self.close: plt.close()
    
    def plot_snr_vs_frequency_by_type(self, Fre_vgb, SNR_vgb, Name_vgb, Source_type, Type_vgb, Markers, output_file):
        """
        Plot SNR vs frequency for team submissions and Verification GB by source type.

        Parameters:
        ----------
        Fre_vgb : np.ndarray
            Frequencies for Verification GB sources.
        SNR_vgb : np.ndarray
            Signal-to-noise ratio for Verification GB sources.
        Name_vgb : list
            Names of Verification GB sources.
        Source_type : list
            List of source types.            
        Type_vgb : np.ndarray
            Types of Verification GB sources (as defined in the catalog).
        Markers : dict
            Dictionary mapping source types to markers.
        SrcFolder : str
            Path to save the figures.
        output_file : str
            Name of the output file.

        Returns:
        -------
        None
        """

        fig, ax = plt.subplots(figsize=(15, 8))
        for team in self.teams:
            ax.scatter(team['team'].sub_cat['Frequency'], team['team'].sub_cat['snr'], marker='.', color=team['color'], alpha=0.2, label=team['name'])

        for k, stype in enumerate(Source_type):
            mask = Type_vgb == stype
            ax.scatter(Fre_vgb[mask], SNR_vgb[mask], marker=Markers[k], color='black', label=stype)

        for i, txt in enumerate(Name_vgb):
            ax.annotate(txt, (Fre_vgb[i], SNR_vgb[i]), xytext=(5, 5), fontsize=9, textcoords='offset points')

        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel('Frequency [Hz]')
        ax.set_ylabel('SNR')
        ax.set_xlim((2.7e-4, 0.8e-2))
        ax.set_ylim((1e-1, 1e3))

        handles1, labels1 = ax.get_legend_handles_labels()
        team_legend = ax.legend(handles1[:5], labels1[:5], loc=0, title='GB Teams', fontsize=13)
        handles2, labels2 = ax.get_legend_handles_labels()
        source_legend = ax.legend(handles2[5:], labels2[5:], loc='lower right', title='Verification GB', fontsize=13)
        ax.add_artist(team_legend)
        ax.add_artist(source_legend)
        plt.savefig(self.src_folder + output_file)
        plt.savefig(self.src_folder + output_file[:-3]+'pdf')
        if self.close: plt.close()
 
 
    def plot_sky_positions(self, Lon_vgb, Lat_vgb, Name_vgb, Source_type, Type_vgb, Markers, output_file):
        """
        Plot sky positions (Longitude vs Latitude) for team submissions and Verification GB by source type.

        Parameters:
        ----------
        Lon_vgb : np.ndarray
            Longitudes for Verification GB sources in radians.
        Lat_vgb : np.ndarray
            Latitudes for Verification GB sources in radians.
        Name_vgb : list
            Names of Verification GB sources.
        Type_vgb : np.ndarray
            Types of Verification GB sources (as defined in the catalog).
        Markers : dict
            Dictionary mapping source types to markers.
        SrcFolder : str
            Path to save the figures.
        output_file : str
            Name of the output file.

        Returns:
        -------
        None
        """
        fig, ax = plt.subplots(figsize=(15, 8))        
        for team in self.teams:
            ax.scatter(np.mod(team['team'].sub_cat['EclipticLongitude'] * 180 / pi + 180, 360) - 180, team['team'].sub_cat['EclipticLatitude'] * 180 / pi, marker='.', color=team['color'], alpha=0.2, label=team['name'])

        for k, stype in enumerate(Source_type):
            mask = Type_vgb == stype
            ax.scatter(np.mod(Lon_vgb[mask] * 180 / pi + 180, 360) - 180, Lat_vgb[mask] * 180 / pi, marker=Markers[k], color='black', label=stype)

        for i, txt in enumerate(Name_vgb):
            ax.annotate(txt, (np.mod(Lon_vgb[i] * 180 / pi + 180, 360) - 180, Lat_vgb[i] * 180 / pi),
                        xytext=(5, 5), fontsize=9, textcoords='offset points')

        ax.grid(True, which="both", linestyle="-")
        ax.set_xlabel(r'Ecliptic Longitude $\beta$ in $^\circ$')
        ax.set_ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
        ax.set_xlim((180, -180))
        ax.set_ylim((-90, 90))

        handles1, labels1 = ax.get_legend_handles_labels()
        team_legend = ax.legend(handles1[:5], labels1[:5], loc=0, title='GB Teams', fontsize=13)
        handles2, labels2 = ax.get_legend_handles_labels()
        source_legend = ax.legend(handles2[5:], labels2[5:], loc='lower right', title='Verification GB', fontsize=13)
        ax.add_artist(team_legend)
        ax.add_artist(source_legend)
        plt.savefig(self.src_folder + output_file)
        plt.savefig(self.src_folder + output_file[:-3]+'pdf')
        if self.close: plt.close()
       
    def plot_frequency_derivative(self, Fre_vgb, Fdo_vgb, Name_vgb, Type_vgb, Source_type, Markers, output_file):
        """
        Plot Frequency vs Frequency Derivative for team submissions and Verification GB.

        Parameters:
        ----------
        Fre_vgb : np.ndarray
            Frequencies for Verification GB sources.
        Fdo_vgb : np.ndarray
            Frequency derivatives for Verification GB sources.
        Name_vgb : list
            Names of Verification GB sources.
        Type_vgb : np.ndarray
            Types of Verification GB sources (as defined in the catalog).
        Source_type : list
            List of valid source types.
        Markers : list
            List of markers corresponding to each source type.
        SrcFolder : str
            Path to save the figures.
        output_file : str
            Name of the output file.

        Returns:
        -------
        None
        """

        fig, ax = plt.subplots(figsize=(15, 8))        
        
        for team in self.teams:
            ax.scatter(team['team'].sub_cat['Frequency'], team['team'].sub_cat['FrequencyDerivative'], 
                       marker='.', color=team['color'], alpha=0.2, label=team['name'])

        for k, stype in enumerate(Source_type):
            mask = Type_vgb == stype
            ax.scatter(Fre_vgb[mask], Fdo_vgb[mask], marker=Markers[k], color='black', label=stype)

        for i, txt in enumerate(Name_vgb):
            ax.annotate(txt, (Fre_vgb[i], Fdo_vgb[i]), xytext=(5, 5), fontsize=9, textcoords='offset points')

        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel('Frequency [Hz]')
        ax.set_ylabel(r'Frequency Derivative $\dot{f}$ in Hz.s$^{-1}$')
        ax.set_xlim((2.7e-4, 1e-2))
        ax.set_ylim((1e-21, 1e-14))

        handles, labels = ax.get_legend_handles_labels()
        team_legend = ax.legend(handles[:5], labels[:5], loc=0, title='GB Teams', fontsize=13)
        source_legend = ax.legend(handles[5:], labels[5:], loc='lower right', title='Verification GB', fontsize=13)
        ax.add_artist(team_legend)
        ax.add_artist(source_legend)
        plt.savefig(self.src_folder + output_file)
        plt.savefig(self.src_folder + output_file[:-3]+'pdf')
        if self.close: plt.close()     
        
    def plot_sky_positions_inj_sub(self, Lon_dgb, Lat_dgb, Lon_igb, Lat_igb, Lon_vgb, Lat_vgb, Name_vgb, Source_type, Markers, output_file):
        """
        Plot sky positions of Galactic Binaries (GB) teams and Verification GB sources.

        Parameters:
        ----------
        Lon_dgb : np.ndarray
            Ecliptic longitudes for DGB sources.
        Lat_dgb : np.ndarray
            Ecliptic latitudes for DGB sources.
        Lon_igb : np.ndarray
            Ecliptic longitudes for IGB sources.
        Lat_igb : np.ndarray
            Ecliptic latitudes for IGB sources.
        Lon_vgb : np.ndarray
            Ecliptic longitudes for VGB sources.
        Lat_vgb : np.ndarray
            Ecliptic latitudes for VGB sources.
        Name_vgb : list
            Names of Verification GB sources.
        Source_type : list
            List of source types.
        Markers : list
            List of markers for each source type.
        output_file : str
            Path to save the plot.

        Returns:
        -------
        None
        """

        fig, ax = plt.subplots(figsize=(15, 8))

        for team in self.teams:
                ax.scatter(np.mod(team['team'].sub_cat['EclipticLongitude'] * 180 / pi + 180, 360) - 180, team['team'].sub_cat['EclipticLatitude'] * 180 / pi, marker='.', color=team['color'], alpha=0.2, label=team['name'])

        ax.scatter(np.mod(Lon_dgb * 180 / np.pi + 180, 360) - 180, Lat_dgb * 180 / np.pi, marker=Markers[0], color=self.color_inj["DGB"], label="DGB")

        ax.scatter(np.mod(Lon_igb * 180 / np.pi + 180, 360) - 180, Lat_igb * 180 / np.pi, marker=Markers[1], color=self.color_inj["IGB"], label="IGB")

        ax.scatter(np.mod(Lon_vgb * 180 / np.pi + 180, 360) - 180, Lat_vgb * 180 / np.pi, marker=Markers[2], color=self.color_inj["VGB"], label="VGB")

        for i, txt in enumerate(Name_vgb):
            ax.annotate(txt, (np.mod(Lon_vgb[i] * 180 / np.pi + 180, 360) - 180, Lat_vgb[i] * 180 / np.pi),
                        color=self.color_inj["VGB"], xytext=(5, 5), fontsize=12, textcoords='offset points')

        ax.grid(True, which="both", linestyle="-")
        ax.set_xlabel(r'Ecliptic Longitude $\beta$ in $^\circ$')
        ax.set_ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
        ax.set_xlim((180, -180))
        ax.set_ylim((-90, 90))

        handles, labels = ax.get_legend_handles_labels()
        team_legend = ax.legend(handles[:5], labels[:5], loc=0, title='GB Teams', fontsize=13)
        source_legend = ax.legend(handles[5:], labels[5:], loc='lower right', title='LDC2-b galaxy 1 year', fontsize=13)

        ax.add_artist(team_legend)
        ax.add_artist(source_legend)

        plt.savefig(self.src_folder + output_file)
        plt.savefig(self.src_folder + output_file[:-3]+'pdf')
        if self.close: plt.close()   
        
    def plot_sky_positions_igb_vgb(self, Lon_igb, Lat_igb, Lon_vgb, Lat_vgb, Name_vgb, Source_type, Markers, output_file):
        """
        Plot sky positions of IGB and VGB sources along with GB team submissions.

        Parameters:
        ----------
        Lon_igb : np.ndarray
            Ecliptic longitudes for IGB sources.
        Lat_igb : np.ndarray
            Ecliptic latitudes for IGB sources.
        Lon_vgb : np.ndarray
            Ecliptic longitudes for VGB sources.
        Lat_vgb : np.ndarray
            Ecliptic latitudes for VGB sources.
        Name_vgb : list
            Names of Verification GB sources.
        Source_type : list
            List of source types.
        Markers : list
            List of markers for each source type.
        output_file : str
            Path to save the plot.

        Returns:
        -------
        None
        """

        fig, ax = plt.subplots(figsize=(15, 8))

        for team in self.teams:
                ax.scatter(np.mod(team['team'].sub_cat['EclipticLongitude'] * 180 / pi + 180, 360) - 180, team['team'].sub_cat['EclipticLatitude'] * 180 / pi, marker='.', color=team['color'], alpha=0.2, label=team['name'])

        ax.scatter(np.mod(Lon_igb * 180 / np.pi + 180, 360) - 180, Lat_igb * 180 / np.pi, 
                   marker=Markers[1], color=self.color_inj["IGB"], label="IGB")

        ax.scatter(np.mod(Lon_vgb * 180 / np.pi + 180, 360) - 180, Lat_vgb * 180 / np.pi, 
                   marker=Markers[2], color=self.color_inj["VGB"], label="VGB")

        for i, txt in enumerate(Name_vgb):
            ax.annotate(txt, (np.mod(Lon_vgb[i] * 180 / np.pi + 180, 360) - 180, Lat_vgb[i] * 180 / np.pi),
                        color=self.color_inj["VGB"], xytext=(5, 5), fontsize=12, textcoords='offset points')

        ax.grid(True, which="both", linestyle="-")
        ax.set_xlabel(r'Ecliptic Longitude $\beta$ in $^\circ$')
        ax.set_ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
        ax.set_xlim((180, -180))
        ax.set_ylim((-90, 90))

        handles, labels = ax.get_legend_handles_labels()
        team_legend = ax.legend(handles[:5], labels[:5], loc=0, title='GB Teams', fontsize=13)
        source_legend = ax.legend(handles[5:], labels[5:], loc='lower right', title='LDC2-b galaxy 1 year', fontsize=13)

        ax.add_artist(team_legend)
        ax.add_artist(source_legend)

        plt.savefig(self.src_folder + output_file)
        plt.savefig(self.src_folder + output_file[:-3]+'pdf')
        if self.close: plt.close()            
        
    def plot_snr_vs_frequency(self, Fre_dgb, SNR_dgb, Fre_igb, SNR_igb, Fre_vgb, SNR_vgb, Name_vgb, Source_type, Markers, output_file):
        """
        Plot SNR vs Frequency for different GB teams and injected sources.

        Parameters:
        ----------
        Fre_dgb : np.ndarray
            Frequencies for DGB sources.
        SNR_dgb : np.ndarray
            Signal-to-noise ratios for DGB sources.
        Fre_igb : np.ndarray
            Frequencies for IGB sources.
        SNR_igb : np.ndarray
            Signal-to-noise ratios for IGB sources.
        Fre_vgb : np.ndarray
            Frequencies for VGB sources.
        SNR_vgb : np.ndarray
            Signal-to-noise ratios for VGB sources.
        Name_vgb : list
            Names of Verification GB sources.
        Source_type : list
            List of source types.
        Markers : list
            List of markers for each source type.
        output_file : str
            Path to save the plot.

        Returns:
        -------
        None
        """

        fig, ax = plt.subplots(figsize=(15, 10))

        for team in self.teams:
            ax.scatter(team['team'].sub_cat['Frequency'], team['team'].sub_cat['snr'], marker='.', color=team['color'], alpha=0.2, label=team['name'])

        ax.scatter(Fre_dgb, SNR_dgb, marker=Markers[0], color=self.color_inj["DGB"], label=Source_type[0])
        ax.scatter(Fre_igb, SNR_igb, marker=Markers[1], color=self.color_inj["IGB"], label=Source_type[1])
        ax.scatter(Fre_vgb, SNR_vgb, marker=Markers[2], color=self.color_inj["VGB"], label=Source_type[2])

        for i, txt in enumerate(Name_vgb):
            ax.annotate(txt, (Fre_vgb[i], SNR_vgb[i]), color=self.color_inj["VGB"], 
                        xytext=(5, 5), fontsize=12, textcoords='offset points')

        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel('Frequency [Hz]')
        ax.set_ylabel('SNR')

        handles, labels = ax.get_legend_handles_labels()
        team_legend = ax.legend(handles[:5], labels[:5], loc='lower right', title='GB Teams', fontsize=13)
        source_legend = ax.legend(handles[5:], labels[5:], loc='upper right', title='LDC2-b galaxy 1 year', fontsize=13)

        ax.add_artist(team_legend)
        ax.add_artist(source_legend)

        plt.savefig(self.src_folder + output_file)
        plt.savefig(self.src_folder + output_file[:-3]+'pdf')
        if self.close: plt.close()

    def plot_snr_vs_strain(self, df_dgb, df_igb, df_vgb, Name_vgb, output_file):
        """
        Plot SNR vs Characteristic Strain for different GB teams and injected sources.

        Parameters:
        ----------
        df_vgb : pd.DataFrame
            DataFrame containing VGB sources.
        df_igb : pd.DataFrame
            DataFrame containing IGB sources.
        df_dgb : pd.DataFrame
            DataFrame containing DGB sources.
        Name_vgb : list
            Names of Verification GB sources.
        frequencies : np.ndarray
            Frequency range for noise curve.
        Sn : function
            Function for computing the noise curve.
        output_file : str
            Path to save the plot.

        Returns:
        -------
        None
        """

        fig, ax = plt.subplots(figsize=(15, 8))

        for team in self.teams:
            ax.scatter(team['team'].sub_cat['Frequency'], self.hc_approx(team['team'].sub_cat['Amplitude'], team['team'].sub_cat['EclipticLongitude'], team['team'].sub_cat['Inclination'], team['team'].sub_cat['Frequency']), marker='.', color=team['color'], alpha=0.2, label=team['name'])

        hc_dgb = self.hc_approx(df_dgb['Amplitude'], df_dgb['lon'], df_dgb['iota'], df_dgb['Frequency'])
        hc_igb = self.hc_approx(df_igb['Amplitude'], df_igb['lon'], df_igb['iota'], df_igb['Frequency'])
        hc_vgb = self.hc_approx(df_vgb['Amplitude'], df_vgb['lon'], df_vgb['iota'], df_vgb['Frequency'])

        Fre = list(df_vgb["Frequency"]) + list(df_igb["Frequency"]) + list(df_dgb["Frequency"])
        hc = list(hc_vgb) + list(hc_igb) + list(hc_dgb)
        SNR = list(df_vgb["SNR"]) + list(df_igb["SNR"]) + list(df_dgb["SNR"])

        sc = ax.scatter(Fre, hc, c=np.log10(SNR), cmap='plasma', marker='o', linewidth=0.01, label='LDC2-b galaxy 1 year')

        for i, txt in enumerate(Name_vgb):
            ax.annotate(txt, (df_vgb["Frequency"].iloc[i], hc_vgb.iloc[i]), color=self.color_inj["VGB"], xytext=(5, 5), fontsize=12, textcoords='offset points')

        ax.loglog(self.frequencies, self.Sn(self.frequencies), color='black', ls='--', label='Instrumental + Confuse Noise')

        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel('Frequency [Hz]')
        ax.set_ylabel('Characteristic strain')
        ax.legend(fontsize=11)

        cbar = plt.colorbar(sc)
        cbar.set_label('log10 Signal to Noise Ratio')

        plt.savefig(self.src_folder + output_file)
        plt.savefig(self.src_folder + output_file[:-3]+'pdf')
        if self.close: plt.close()

    def plot_frequency_derivative(self, df_vgb, df_igb, df_dgb, Name_vgb, Markers, output_file):
        """
        Plot frequency derivative vs frequency for different GB teams and injected sources.

        Parameters:
        ----------
        df_vgb : pd.DataFrame
            DataFrame containing VGB sources.
        df_igb : pd.DataFrame
            DataFrame containing IGB sources.
        df_dgb : pd.DataFrame
            DataFrame containing DGB sources.
        Name_vgb : list
            Names of Verification GB sources.
        output_file : str
            Path to save the plot.

        Returns:
        -------
        None
        """

        fig, ax = plt.subplots(figsize=(15, 10))

        for team in self.teams:
            ax.scatter(team['team'].sub_cat['Frequency'], team['team'].sub_cat['FrequencyDerivative'], 
                       marker='.', color=team['color'], alpha=0.2, label=team['name'])

        ax.scatter(df_dgb["Frequency"], df_dgb["fdot"], marker=Markers[0], color=self.color_inj["DGB"], label="DGB")
        ax.scatter(df_igb["Frequency"], df_igb["fdot"], marker=Markers[1], color=self.color_inj["IGB"], label="IGB")
        ax.scatter(df_vgb["Frequency"], df_vgb["fdot"], marker=Markers[2], color=self.color_inj["VGB"], label="VGB")

        for i, txt in enumerate(Name_vgb):
            ax.annotate(txt, (df_vgb["Frequency"].iloc[i], df_vgb["fdot"].iloc[i]), 
                        color=self.color_inj["VGB"], xytext=(5, 5), fontsize=12, textcoords='offset points')

        ax.grid(True, which="both", linestyle="-")
        ax.set_xscale('log')
        ax.set_yscale('symlog', linthresh=7.45681722992e-22)
        ax.set_xlabel('Frequency [Hz]')
        ax.set_ylabel(r'Frequency Derivative $\dot{f}$ in Hz.s$^{-1}$')

        handles, labels = ax.get_legend_handles_labels()
        team_legend = ax.legend(handles[:5], labels[:5], loc='lower right', title='GB Teams', fontsize=13)
        source_legend = ax.legend(handles[5:], labels[5:], loc='center right', title='LDC2-b galaxy 1 year', fontsize=13)

        ax.add_artist(team_legend)
        ax.add_artist(source_legend)

        plt.tight_layout()

        plt.savefig(self.src_folder + output_file)
        plt.savefig(self.src_folder + output_file[:-3]+'pdf')
        if self.close: plt.close()

        
