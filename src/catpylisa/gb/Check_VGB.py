from .gbeval import GBEval
from .compute_overlap_statistics import OverlapEvaluator
from .Sangria_Analysis import SangriaAnalysis
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import pandas as pd
import os
import h5py
import numpy as np
import yaml
from tqdm import tqdm
from astropy.constants import G, c

from ._sangria_hdf5 import read_source_vector
from ..config import legacy_config_file
CONFIG_FILE = str(legacy_config_file())  # same file as before the src/ move: <project root>/config.yaml
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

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

custom_error_data = [5.245322425425597e-23, 3.160691124108175e-23, 1.842267292830303e-23,
                     7.671337040998922e-24, 7.735919387656336e-23, 9.105412884757315e-24,
                     2.7567265970639115e-23, 8.766419517809539e-25, 0.0,
                     4.963986894736001e-23, 1.0482863543568534e-23, 1.78118279261074e-23,
                     8.776091819361775e-24, 1.2589557829393973e-23, 1.2669761322406757e-23,
                     4.9344430823761904e-23, 3.5229385515450924e-23, 7.501014080998484e-24,
                     4.350716105225079e-23, 5.865553415780258e-23, 2.8273205070626857e-23,
                     1.3474546280510754e-23, 1.8305407271297835e-23, 5.2898655350635923e-23,
                     3.481902306018069e-23, 1.2170669993834549e-24, 2.926628972745739e-23,
                     8.614067266759775e-23, 2.1566980537769454e-23]

c = c.value
G = G.value
pi = np.pi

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

class CheckVBFusion:
    """
    Class to analyze and verify the fusion of Verification Binaries (VB) using GBEval, OverlapEvaluator, and SangriaAnalysis.

    Attributes
    ----------
    workdir : str
        Path to the working directory.
    src_folder : str
        Path to save plots and results.
    teams : list
        List of team names to evaluate.
    sangria : SangriaAnalysis
        Instance of SangriaAnalysis for advanced GB analysis.
    """

    def __init__(self, workdir, src_folder, GB_dict, df_dict, teams, close = True, savefig=True):
        """
        Initialize the CheckVBFusion class.

        Parameters
        ----------
        workdir : str
            Path to the working directory containing data files.
        src_folder : str
            Path to the folder for saving output files.
        teams : list
            List of team names to evaluate.
        """
        self.workdir = workdir
        self.src_folder = src_folder
        self.teams = teams
        self.GB_dict = GB_dict  
        self.df_dict = df_dict
        self.close = close
        self.savefig = savefig
        self.GBs = list(self.GB_dict.values())
        self.dfs = list(self.df_dict.values())
        self.dfVGB = self.load_or_generate_vgb()
        self.dfINJ = pd.read_csv(os.path.join(self.workdir + "/DATA_error_from_posterior/", "INJ_full.csv"))
        self.sangria = SangriaAnalysis(workdir, src_folder, teams)
        self.gb_eval = self.sangria.load_gb_teams()
        self.gb_eval = {team['name']: team['team'] for team in self.sangria.teams}
        self.overlap_evaluators = {team_name: OverlapEvaluator(team_swapping[team_name], self.workdir) for team_name in self.gb_eval}
        self.Name_keys = ['Frequency', 'Amplitude', 'FrequencyDerivative', 
                  'EclipticLatitude', 'EclipticLongitude', 
                  'Inclination', 'InitialPhase', 'Polarization']

        self.Params = ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']
        self.StringParams = [r'Frequency in Hz', r'${\cal A}$', r'$\dot{f}$ in Hz.s$^{-1}$', r'Ecliptic Latitude $\lambda$ in rad', r'Ecliptic Longitude $\beta$ in rad', r'$\iota$ in rad', r'Initial Phase $\phi_0$', r'Polarization $\Psi$']
        self.ShortStringParams = [r'f', r'${\cal A}$', r'$\dot{f}$', r'$\lambda$', r'$\beta$', r'$\iota$', r'$\phi_0$', r'$\Psi$']
        
        self.Params_sets = [['Frequency', 'Amplitude'], 
                            ['Frequency', 'Amplitude', 'fdot'],
                            ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon'],
                            ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota'],
                            ['Frequency'], 
                            ['Frequency', 'lat', 'lon'],
                            ['Frequency', 'fdot'],
                            ['Frequency', 'lat'],
                            ['Frequency', 'lon'],
                            ['Frequency', 'iota'],
                            #['Frequency', 'phi'],
                            #['Frequency', 'Pol']
                            #['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi'],
                            #['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']
                            ]

        self.Latex_params_sets = [r'$[f, {\cal A}]$',
                                  r'$[f, {\cal A}, \dot{f}]$',
                                  r'$[f, {\cal A}, \dot{f}, \lambda, \beta]$',
                                  r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota]$',
                                  r'$[f]$',
                                  r'$[f, \lambda, \beta]$',
                                  r'$[f, \dot{f}]$',
                                  r'$[f, \lambda]$',
                                  r'$[f, \beta]$',
                                  r'$[f, \iota]$',
                                  #r'$[f, \phi_0]$',
                                  #r'$[f, \Psi]$',
                                  #r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota, \phi_0]$',
                                  #r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota, \phi_0, \Psi]$'
                                 ]   
        self.submission_mapping = {"APC": "apc-l2it",
                                   "USA": "msfc-montana",
                                   "AEI": "erebor",
                                   "GEE": "Gee-moo",
                                   "ETH": "eth",
                                   "INJ": "injection"}
        self.processed_data = {}
       
    def short_to_long(self, short_name):
        """
        Converts a short submission name to its corresponding long name.

        Parameters
        ----------
        short_name : str
            Short submission name (e.g., "APC", "USA").

        Returns
        -------
        str
            Corresponding long submission name (e.g., "apc-l2it"), or None if not found.
        """
        return self.submission_mapping.get(short_name, None)

    def long_to_short(self, long_name):
        """
        Converts a long submission name to its corresponding short name.

        Parameters
        ----------
        long_name : str
            Long submission name (e.g., "apc-l2it", "msfc-montana").

        Returns
        -------
        str
            Corresponding short submission name (e.g., "APC"), or None if not found.
        """
        inverse_mapping = {v: k for k, v in self.submission_mapping.items()}
        return inverse_mapping.get(long_name, None)                                      

    def nametogb(self, name):
        """
        Retrieve the GBEval object for a given team name.

        Parameters
        ----------
        name : str
            Team name or identifier.

        Returns
        -------
        GBEval or str
            Corresponding GBEval object or 'injection'/'vgb'.
        """
        if name == 'INJ':
            return 'Injection'
        elif name == 'VGB':
            return 'vgb'    
        else:
            return self.GB_dict[name]

    def nametoTeamname(self, name):
        """
        Retrieve the team name for a given identifier.

        Parameters
        ----------
        name : str
            Team name or identifier.

        Returns
        -------
        str
            Corresponding team name or 'Injection'/'vgb'.
        """
        if name == 'INJ':
            return 'Injection'
        elif name == 'VGB':
            return 'vgb'    
        else:
            return self.GB_dict[name].team

    def nametocat(self, name):
        """
        Retrieve the data catalog (DataFrame) for a given team name.

        Parameters
        ----------
        name : str
            Team name or identifier.

        Returns
        -------
        pd.DataFrame
            Corresponding data catalog.
        """
        if name == 'INJ':
            return self.dfINJ
        elif name == 'VGB':
            return self.dfVGB
        else:
            return self.df_dict[name]

    def nametogbsubcat(self, name):
        """
        Retrieve the catalog entry for a source by its name.

        Parameters
        ----------
        name : str
            Name of the source.

        Returns
        -------
        dict
            Catalog entry for the source.
        """
        team_name = self.nametoTeamname(name)
        if team_name:
            return self.gb_eval[team_name].sub_cat[self.gb_eval[team_name].sub_cat["Name"] == name]
        return None

    def colorsub(self, namesub):
        """
        Retrieve the plotting color for a given team name.

        Parameters
        ----------
        namesub : str
            Team name or identifier.

        Returns
        -------
        str
            Corresponding color code.
        """
        colors = {'apc-l2it': 'b',
                  'msfc-montana': 'r',
                  'eth': 'g',
                  'erebor': 'Tab:orange',
                  'Gee-moo': 'Tab:purple',
                  'APC': 'b',
                  'USA': 'r',
                  'ETH': 'g',
                  'AEI': 'Tab:orange',
                  'GEE': 'Tab:purple'}
                  
        return colors.get(namesub, 'k') 
            
    def load_team_data(self):
        """
        Load data for all teams using SangriaAnalysis.

        Returns
        -------
        None
        """
        if not self.gb_eval:
            print("Loading team data for the first time...")
            self.gb_eval = self.sangria.load_gb_teams()
        else:
            print("Team data already loaded. Skipping redundant loading.")

    def get_Name_Cat(self, Cat):
        """
        Find the closest VGB names for a given catalog based on frequency matching.

        Parameters
        ----------
        Cat : pandas.DataFrame
            The team catalog containing frequencies.

        Returns
        -------
        np.ndarray
            Array of VGB names corresponding to the closest frequencies in the given catalog.
        """
        Freq_Cat = Cat['Frequency']
        N_Cat = len(Freq_Cat)
        Int_near_Cat = np.zeros(N_Cat, dtype=int)

        Fre_vgb = self.dfVGB["Frequency"].values
        Name_vgb = self.dfVGB["Name"].values

        for i in range(N_Cat):
            freq_value = Freq_Cat[i]
            Diff = abs(Fre_vgb - freq_value)
            min_Diff = min(Diff)
            Int_near_Cat[i] = list(Diff).index(min_Diff)
        
        Name_Cat = Name_vgb[Int_near_Cat]
        
        return Name_Cat

    def load_or_generate_vgb(self):
        """
        Load or generate the Verification Galactic Binary (VGB) catalog.

        If the file `VGB_full.csv` does not exist in the working directory, it is created
        using `generate_vgb_catalog`. Otherwise, it is loaded as a DataFrame.

        Returns
        -------
        pd.DataFrame
            The DataFrame containing the VGB catalog.
        """
        vgb_file = os.path.join(self.workdir, "DATA_error_from_posterior", "VGB_full.csv")
        hdf5_file = os.path.join(self.workdir, "LDC2_sangria_training_v2.h5") 

        if os.path.exists(vgb_file):
            print(f"Loading VGB catalog from {vgb_file}")
            dfVGB = pd.read_csv(vgb_file)
        else:
            print(f"VGB catalog not found. Generating it at {vgb_file}.")
            self.sangria.generate_vgb_catalog(hdf5_file=hdf5_file, output_csv=vgb_file)
            dfVGB = pd.read_csv(vgb_file)
        return dfVGB

    def load_vgb_data(self):
        vgb_file = os.path.join(self.workdir, "DATA_error_from_posterior", "VGB_full.csv")
        if os.path.exists(vgb_file):
            print(f"Loading VGB catalog from {vgb_file}")
            self.dfVGB = pd.read_csv(vgb_file)
        else:
            sangria_fn = self.workdir + '/LDC2_sangria_training_v2.h5'
            print(f"Loading VGB catalog from {sangria_fn}")

            with h5py.File(sangria_fn, 'r') as sangria_f5:
                group_hdf5 = sangria_f5['sky/vgb/cat/']

                Name_vgb = np.array([item.decode('utf-8') for item in read_source_vector(group_hdf5['Name'])])
                Amp_vgb = read_source_vector(group_hdf5['Amplitude'])
                Fre_vgb = read_source_vector(group_hdf5['Frequency'])
                Fdo_vgb = read_source_vector(group_hdf5['FrequencyDerivative'])
                Lat_vgb = read_source_vector(group_hdf5['EclipticLatitude'])
                Lon_vgb = read_source_vector(group_hdf5['EclipticLongitude'])
                Inc_vgb = read_source_vector(group_hdf5['Inclination'])
                phi_vgb = read_source_vector(group_hdf5['InitialPhase'])
                Pol_vgb = read_source_vector(group_hdf5['Polarization'])
                Dis_vgb = read_source_vector(group_hdf5['Distance'])
                Err_Dis_vgb = read_source_vector(group_hdf5['ErrorDistance'])
                Dri_vgb = read_source_vector(group_hdf5['Drift'])
                M1_vgb = read_source_vector(group_hdf5['Mass1'])
                M2_vgb = read_source_vector(group_hdf5['Mass2'])
                Err_M1_vgb = read_source_vector(group_hdf5['ErrorMass1'])
                Err_M2_vgb = read_source_vector(group_hdf5['ErrorMass2'])
                Glat_vgb = read_source_vector(group_hdf5['GalacticLatitude'])
                Glon_vgb = read_source_vector(group_hdf5['GalacticLongitude'])
                Per_vgb = read_source_vector(group_hdf5['Period'])

            Per_err_vgb = np.zeros(len(Per_vgb))
            erreurs_period = {'HPLib': 50, 'ZTFJ2320': 40, 'SDSSJ0923': 43, 'AMCVn': 30,
                              'CX1751': 60, 'ZTFJ2029': 41, 'SDSSJ0935': 42, 'ZTFJ1539': 29,
                              'SDSSJ2322': 5.9, '4U1820-30': 4.0, 'HMCnc': 10, 'CRBoo': 50,
                              'PTFJ0533': 17, 'HD265435': 28, 'CDm30': 15, 'ZTFJ0640': 16,
                              'ZTFJ1749': 44, 'SMSSJ0338': 32, 'SDSSJ1630': 6.0, 'ZTFJ2055': 26*60,
                              'ZTFJ1901': 93, 'ZTFJ1946': 75, 'ESCet': 30, 'SDSSJ1337': 30,
                              'ZTFJ2130': 14, 'V407Vul': 13, 'ZTFJ2243': 32, 'SDSSJ0634': 29,
                              'ZTFJ0722': 71, 'PTF1919': 20, 'V803Cen': 1.2, 'SDSSJ1351': 7.2,
                              'SDSSJ1235': 4.3, 'ZTFJ0538': 16, 'SDSSJ0651': 55, 'SDSSJ1908': 10}
            for name, error in erreurs_period.items():
                Per_err_vgb[Name_vgb == name] = error                  
                              
            Fre_err_vgb = 2 * Fre_vgb * Per_err_vgb / Per_vgb

            Mc = ((M1_vgb * M2_vgb) ** (3/5)) / (M1_vgb + M2_vgb) ** (1/5)
            dMc_dM1 = M2_vgb*(2*M1_vgb + 3*M2_vgb)/(5*(M1_vgb*M2_vgb)**0.4*(M1_vgb + M2_vgb)**1.2)
            dMc_dM2 = M1_vgb*(2*M2_vgb + 3*M1_vgb)/(5*(M2_vgb*M1_vgb)**0.4*(M2_vgb + M1_vgb)**1.2)

            dMc = np.sqrt((dMc_dM1*Err_M1_vgb)**2 +  (dMc_dM2*Err_M2_vgb)**2)
            Amp  = 2*(G*Mc)**(5/3)/c**4/Dis_vgb*(np.pi*Fre_vgb)**(2/3)
            dAmp_dD = - Amp/Dis_vgb
            dAmp_dM = 10*G*(G*Mc)**(2/3)/c**4/Dis_vgb*(np.pi*Fre_vgb)**(2/3)/3

            dAmp = np.sqrt((dAmp_dD*Err_Dis_vgb)**2 +  (dAmp_dM*dMc)**2)

            dfdot_dMc = 96/3*pi**(8/3)*Fre_vgb**(11/3)*G/c**3*(G*Mc/c**3)**(2/3)

            dfdot_df = 11/3*Fre_vgb**(8/3)

            dfdot = np.sqrt((dfdot_dMc*dMc)**2)# +(dfdot_df*Fre_err_vgb)**2)
            sangria = SangriaAnalysis(self.workdir, self.src_folder, self.teams)
            
            SNR_vgb = (Amp_vgb/sangria.Sn(Fre_vgb))**2

            catalogue_VGB = [{'Frequency': Fre_vgb[i],
                              'Amplitude': Amp_vgb[i],
                              'fdot': Fdo_vgb[i],
                              'lon': Lon_vgb[i],
                              'lat': Lat_vgb[i],
                              'iota': Inc_vgb[i],
                              'phi': phi_vgb[i],
                              'Pol': Pol_vgb[i],
                              'Error_Frequency': Fre_err_vgb[i],
                              'Error_Amplitude': dAmp[i],
                              'Error_fdot': dfdot[i],
                              'Error_lon': pi / 180,
                              'Error_lat': pi / 180,
                              'Error_iota': 2*pi / 180,
                              'Error_phi': 2*pi / 180,
                              'Error_Pol': 2*pi / 180,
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
                              'Error_MassChirp': dMc[i],
                              'SNR':SNR_vgb[i]} for i in range(len(Fre_vgb))]
            self.dfVGB = pd.DataFrame(catalogue_VGB)
            self.dfVGB.to_csv(vgb_file, index=False)
        print(f"Loaded VGB catalog with {len(self.dfVGB)} entries.")    
        return self.dfVGB    
        

    def check_overlap(self, interval1, interval2):
        """
        Check if two frequency intervals overlap.

        Parameters
        ----------
        interval1 : tuple
            (center frequency, error range) of the first interval.
        interval2 : tuple
            (center frequency, error range) of the second interval.

        Returns
        -------
        bool
            True if the intervals overlap, False otherwise.
        """
        center1, error1 = interval1
        center2, error2 = interval2
        return ((center1 + error1) >= (center2 - error2)) and ((center2 + error2) >= (center1 - error1))

    def plot_team_comparison(self, team1, team2, output_file, close = True):
        """
        Compare two teams and plot Frequency vs Amplitude with error bars.
        Highlight overlapping points between the two teams.

        Parameters
        ----------
        team1 : str
            Name of the first team (e.g., "APC").
        team2 : str
            Name of the second team (e.g., "USA").
        output_file : str
            Path to save the plot.

        Returns
        -------
        None
        """
        if team1 not in self.processed_data or team2 not in self.processed_data:
            raise ValueError(f"One or both teams {team1}, {team2} not found in processed_data.")

        data_team1 = self.processed_data[team1]["f_A"]["cat"]
        data_team2 = self.processed_data[team2]["f_A"]["cat"]

        freq_team1 = data_team1["Frequency"].values
        amp_team1 = data_team1["Amplitude"].values
        freq_err_team1 = data_team1["Error_Frequency"].values
        amp_err_team1 = data_team1["Error_Amplitude"].values

        freq_team2 = data_team2["Frequency"].values
        amp_team2 = data_team2["Amplitude"].values
        freq_err_team2 = data_team2["Error_Frequency"].values
        amp_err_team2 = data_team2["Error_Amplitude"].values

        n_team1 = len(freq_team1)
        int_near_team2 = np.zeros(n_team1, dtype=int)

        for i in range(n_team1):
            diff_team2 = abs(freq_team2 - freq_team1[i])
            int_near_team2[i] = np.argmin(diff_team2)

        overlap_values = np.array([
            int(self.check_overlap((freq_team1[i], freq_err_team1[i]), (freq_team2[int_near_team2[i]], freq_err_team2[int_near_team2[i]]))
                and self.check_overlap((amp_team1[i], amp_err_team1[i]), (amp_team2[int_near_team2[i]], amp_err_team2[int_near_team2[i]])))
            for i in range(n_team1)
        ])

        plt.figure(figsize=(10, 6))

        plt.errorbar(freq_team1, amp_team1, xerr=freq_err_team1, yerr=amp_err_team1, fmt='o', color=self.colorsub(team1), alpha=0.5, label=f"{team1}")
        plt.errorbar(freq_team2, amp_team2, xerr=freq_err_team2, yerr=amp_err_team2, fmt='o', color=self.colorsub(team2), alpha=0.5, label=f"{team2}")

        overlap_indices = np.where(overlap_values == 1)[0]
        plt.scatter(freq_team1[overlap_indices], amp_team1[overlap_indices], color='k', label=f"Overlap {team1} and {team2}")

        plt.xscale("log")
        plt.yscale("log")
        plt.xlabel("Frequency (Hz)")
        plt.ylabel("Amplitude")
        plt.title(f"Overlap Comparison: {team1} vs {team2}")
        plt.legend()
        plt.grid(True, which="both", linestyle="--")

        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()
        print(f"Comparison plot saved: {output_file}")


    def plot_vgb_for_submission(self, team_name, dfVGB, output_file, close = True):
        """
        Generate a plot comparing Verification Galactic Binary (VGB) data for a specific team.

        Parameters
        ----------
        team_name : str
            The name of the team whose data will be plotted.
        dfVGB : pd.DataFrame
            The DataFrame containing the VGB catalog.
        output_file : str
            The file path to save the generated plot.

        Raises
        ------
        ValueError
            If the team data is not found in processed_data.
        """
        short_team_name = self.long_to_short(team_name)
        team_data = self.processed_data[short_team_name]

        if "f_A" not in team_data or "f" not in team_data:
            raise ValueError(f"Missing data for team {short_team_name}. Found keys: {team_data.keys()}")

        Cat_VGB_f_A = team_data["f_A"]["cat"]
        Name_Cat_VGB_f_A = team_data["f_A"]["name"]
        Cat_VGB_Only = team_data["f"]["cat"]
        Name_Cat_VGB_Only = team_data["f"]["name"]

        Fre_vgb = dfVGB["Frequency"]
        Amp_vgb = dfVGB["Amplitude"]
        Fre_err_vgb = dfVGB["Error_Frequency"]
        dAmp_vgb = dfVGB["Error_Amplitude"]
        Name_vgb = dfVGB["Name"]

        fig = plt.figure(f'{short_team_name}vsVGB Amplitude vs f', figsize=(15, 10))

        plt.errorbar(Fre_vgb, Amp_vgb, xerr=Fre_err_vgb, yerr=dAmp_vgb, fmt='.', color='orange', markersize=2, capsize=3,
                     label=f'VGB Nb: {len(Fre_vgb)}')

        for i, txt in enumerate(Name_vgb):
            plt.annotate(txt, (Fre_vgb[i], Amp_vgb[i]), color='orange', xytext=(5, 5), fontsize=9, textcoords='offset points')
        plt.errorbar(Cat_VGB_f_A['Frequency'], Cat_VGB_f_A['Amplitude'], xerr=np.ones(len(Cat_VGB_f_A['Frequency'])) * 1e-5, yerr=Cat_VGB_f_A['Error_Amplitude'], fmt='.', color = self.colorsub(short_team_name), markersize=2, capsize=3, label=f'VGB \\& {short_team_name} Nb: {len(Cat_VGB_f_A["Frequency"])}')
        """
        for i in range(len(Cat_VGB_f_A['Frequency'])):
            txt = Name_Cat_VGB_f_A[i]
            plt.annotate(txt, (Cat_VGB_f_A['Frequency'][i], Cat_VGB_f_A['Amplitude'][i] * 0.9), color=self.colorsub(short_team_name), xytext=(5, 5), fontsize=9, textcoords='offset points')
        """
        plt.errorbar(Cat_VGB_Only['Frequency'], Cat_VGB_Only['Amplitude'], xerr=5 * Cat_VGB_Only['Error_Frequency'], yerr=Cat_VGB_Only['Error_Amplitude'], fmt='.', color='black', markersize=2, capsize=3, label=fr'VGB {short_team_name} $\Delta f = 1\times10^{{-5}}$ Hz Nb: {len(Cat_VGB_Only["Frequency"])}')
        """
        for i in range(len(Cat_VGB_Only['Frequency'])):
            txt = Name_Cat_VGB_Only[i]
            plt.annotate(txt, (Cat_VGB_Only['Frequency'][i], Cat_VGB_Only['Amplitude'][i] * 1.1), color='black', xytext=(5, 5), fontsize=9, textcoords='offset points')
        """
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.xlabel(r'Frequency [Hz]')
        plt.yscale('log')
        plt.ylabel(r'Amplitude ${\cal A}$')
        plt.xlim((2.7e-4, 1e-2))
        plt.legend()

        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()
        print(f"Comparison plot saved for {team_name} at {output_file}")


    def plot_global_sky_position_errors(self, output_file):
        """
        Generate a global sky position error plot for all teams using self.processed_data.

        Parameters
        ----------
        output_file : str
            Path to save the global sky position error plot.

        Returns
        -------
        None
        """
        fig = plt.figure(figsize=(15, 8))

        Lon_VGB = np.mod(self.dfVGB['lon'] * 180 / np.pi + 180, 360) - 180
        Lat_VGB = self.dfVGB['lat'] * 180 / np.pi
        Lon_err_VGB = np.mod(self.dfVGB['Error_lon'] * 180 / np.pi + 180, 360) - 180
        Lat_err_VGB = self.dfVGB['Error_lat'] * 180 / np.pi

        plt.errorbar(Lon_VGB, Lat_VGB, xerr=Lon_err_VGB, yerr=Lat_err_VGB, fmt='.', color='k', markersize=2, capsize=3, label='VGB')

        for team in self.processed_data.keys():
            data_team = self.processed_data[team]["f_A"]["cat"]

            Lon_team = np.mod(data_team['lon'] * 180 / np.pi + 180, 360) - 180
            Lat_team = data_team['lat'] * 180 / np.pi
            Lon_err_team = np.mod(data_team['Error_lon'] * 180 / np.pi + 180, 360) - 180
            Lat_err_team = data_team['Error_lat'] * 180 / np.pi

            team_color = self.colorsub(team)

            plt.errorbar(Lon_team, Lat_team, xerr=Lon_err_team, yerr=Lat_err_team, fmt='.', markersize=2, capsize=3, label=team, color=team_color, alpha=0.6)

        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'Ecliptic Longitude '+r'$\beta$' + r' in '+r'$^\circ$')
        plt.ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
        plt.xlim((180, -180))
        plt.ylim((-90, 90))
        plt.legend()
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()
        print(f"Saved global sky position plot: {output_file}")

    def plot_team_sky_position_errors(self, team_name, output_file, close = True):
        """
        Generate a sky position error plot for a specific team using self.processed_data.

        Parameters
        ----------
        team_name : str
            Name of the team.
        output_file : str
            Path to save the team's sky position error plot.

        Returns
        -------
        None
        """       
        data_team = self.processed_data[team_name]["f_A"]["cat"]
        team_color = self.colorsub(team_name)

        Lon_team = np.mod(data_team['lon'] * 180 / np.pi + 180, 360) - 180
        Lat_team = data_team['lat'] * 180 / np.pi
        Lon_err_team = np.mod(data_team['Error_lon'] * 180 / np.pi + 180, 360) - 180
        Lat_err_team = data_team['Error_lat'] * 180 / np.pi
        Lon_VGB = np.mod(self.dfVGB['lon'] * 180 / np.pi + 180, 360) - 180
        Lat_VGB = self.dfVGB['lat'] * 180 / np.pi
        Lon_err_VGB = np.mod(self.dfVGB['Error_lon'] * 180 / np.pi + 180, 360) - 180
        Lat_err_VGB = self.dfVGB['Error_lat'] * 180 / np.pi

        plt.figure(figsize=(15, 8))
        plt.errorbar(Lon_VGB, Lat_VGB, xerr=Lon_err_VGB, yerr=Lat_err_VGB, fmt='.', color='k', markersize=2, capsize=3, label='VGB')
        plt.errorbar(Lon_team, Lat_team, xerr=Lon_err_team, yerr=Lat_err_team, fmt='.', color=team_color, markersize=2, capsize=3, label=f'{team_name}')

        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'Ecliptic Longitude '+r'$\beta$' + r' in '+r'$^\circ$')
        plt.ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
        plt.xlim((180, -180))
        plt.ylim((-90, 90))
        plt.legend()

        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()
        print(f"Saved team-specific plot: {output_file}")
        
    def plot_all_sky_positions_with_ellipses(self, output_file):
        """
        Generate a global sky position error plot for all teams using self.processed_data, with ellipses for error representation.

        Parameters
        ----------
        output_file : str
            Path to save the global sky position error plot.

        Returns
        -------
        None
        """
        fig, ax = plt.subplots(figsize=(15, 8))

        Lon_VGB = np.mod(self.dfVGB['lon'] * 180 / np.pi + 180, 360) - 180
        Lat_VGB = self.dfVGB['lat'] * 180 / np.pi
        Lon_err_VGB = self.dfVGB['Error_lon'] * 180 / np.pi
        Lat_err_VGB = self.dfVGB['Error_lat'] * 180 / np.pi
        Name_VGB = self.dfVGB["Name"]

        for i in range(len(Lon_VGB)):
            ellipse = Ellipse((Lon_VGB[i], Lat_VGB[i]), width=2 * Lon_err_VGB[i], height=2 * Lat_err_VGB[i], edgecolor='k', facecolor='k', alpha=0.5)
            ax.add_patch(ellipse)
            plt.annotate(Name_VGB[i], (Lon_VGB[i], Lat_VGB[i]), color='k', xytext=(5, 5), fontsize=9, textcoords='offset points')

        ellipse.set_label('VGB Nb: ' + str(len(Lon_VGB)))

        for team_name in self.processed_data.keys():
            data_team = self.processed_data[team_name]["f_A"]["cat"]

            Lon_team = np.mod(data_team['lon'] * 180 / np.pi + 180, 360) - 180
            Lat_team = data_team['lat'] * 180 / np.pi
            Lon_err_team = data_team['Error_lon'] * 180 / np.pi
            Lat_err_team = data_team['Error_lat'] * 180 / np.pi
            Name_team = self.get_Name_Cat(data_team)
            
            team_color = self.colorsub(team_name)

            for i in range(len(Lon_team)):
                ellipse = Ellipse((Lon_team[i], Lat_team[i]), width=2  * Lon_err_team[i], height=2 * Lat_err_team[i], edgecolor=team_color, facecolor=team_color, alpha=0.5)
                ax.add_patch(ellipse)
                plt.annotate(Name_team[i], (Lon_team[i], Lat_team[i] + 5), color=team_color, xytext=(5, 5), fontsize=9, textcoords='offset points')
            ellipse.set_label(f"{team_name} Nb: " + str(len(Lon_team)))
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'Ecliptic Longitude '+r'$\beta$' + r' in '+r'$^\circ$')
        plt.ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
        plt.xlim((180, -180))
        plt.ylim((-90, 90))
        plt.legend()
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()
        print(f"Saved global sky position plot: {output_file}")



    def plot_team_sky_position_with_ellipses(self, team_name, output_file):
        """
        Generate a sky position error plot for a specific team using self.processed_data.
        The positional errors are represented as ellipses.

        Parameters
        ----------
        team_name : str
            Name of the team whose sky position errors will be plotted.
        output_file : str
            Path to save the team's sky position error plot.

        Returns
        -------
        None
        """
        data_team = self.processed_data[team_name]["f_A"]["cat"]
        team_color = self.colorsub(team_name)

        Lon_VGB = np.mod(self.dfVGB['lon'] * 180 / np.pi + 180, 360) - 180
        Lat_VGB = self.dfVGB['lat'] * 180 / np.pi
        Lon_err_VGB = self.dfVGB['Error_lon'] * 180 / np.pi
        Lat_err_VGB = self.dfVGB['Error_lat'] * 180 / np.pi
        Name_VGB = self.dfVGB["Name"]
        

        Lon_team = np.mod(data_team['lon'] * 180 / np.pi + 180, 360) - 180
        Lat_team = data_team['lat'] * 180 / np.pi
        Lon_err_team = data_team['Error_lon'] * 180 / np.pi
        Lat_err_team = data_team['Error_lat'] * 180 / np.pi
        Name_team = self.get_Name_Cat(data_team)
        
        fig, ax = plt.subplots(figsize=(15, 8))
        for i in range(len(Lon_VGB)):
            ellipse = Ellipse((Lon_VGB[i], Lat_VGB[i]), width=2 * Lon_err_VGB[i], height=2 * Lat_err_VGB[i], edgecolor='k', facecolor='k', alpha=0.5)
            ax.add_patch(ellipse)
            plt.annotate(Name_VGB[i], (Lon_VGB[i], Lat_VGB[i]), color='k', xytext=(5, 5), fontsize=9, textcoords='offset points')
        ellipse.set_label('VGB Nb: ' + str(len(Lon_VGB)))

        for i in range(len(Lon_team)):
            ellipse = Ellipse((Lon_team[i], Lat_team[i]), width=2 * Lon_err_team[i], height=2 * Lat_err_team[i], edgecolor=team_color, facecolor=team_color, alpha=0.5)
            ax.add_patch(ellipse)
            plt.annotate(Name_team[i], (Lon_team[i], Lat_team[i] + 5), color=team_color, xytext=(5, 5), fontsize=9, textcoords='offset points')
        ellipse.set_label(f"{team_name} Nb: " + str(len(Lon_team)))

        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'Ecliptic Longitude '+r'$\beta$' + r' in '+r'$^\circ$')
        plt.ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
        plt.xlim((180, -180))
        plt.ylim((-90, 90))
        plt.legend()
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()

    def plot_snr_distribution(self, output_file, log_scale=False, close = True):
        """
        Plot the SNR distribution for all teams.

        Parameters
        ----------
        output_file : str
            Path to save the SNR distribution plot.
        """
        plt.figure(figsize=(12, 8))
        for team in self.teams:
            snr_values = self.GB_dict[team_swapping[team]].sub_cat['snr']
            if log_scale:
                plt.hist(np.log10(snr_values), bins=100, alpha=0.5, color = self.colorsub(team), label=f"{team} SNR")
                plt.xlabel("log SNR")
            else:
                plt.hist(snr_values, bins=200, alpha=0.5, color = self.colorsub(team), label=f"{team} SNR")
                plt.xlabel("SNR")           
        plt.ylabel("Frequency")
        plt.title("SNR Distribution Across Teams")
        plt.legend()
        plt.grid(True)
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()     
        
    def plot_snr_team_distribution(self, output_file, team, log_scale=False, close = True):
        """
        Plot the SNR distribution for all teams.

        Parameters
        ----------
        output_file : str
            Path to save the SNR distribution plot.
        """
        plt.figure(figsize=(12, 8))
        snr_values = self.GB_dict[team].sub_cat['snr']
        if log_scale:
            plt.hist(np.log10(snr_values), bins=100, alpha=0.5, color = self.colorsub(team), label=f"{team} SNR")
            plt.xlabel("log SNR")
        else:
            plt.hist(snr_values, bins=200, alpha=0.5, color = self.colorsub(team), label=f"{team} SNR")
            plt.xlabel("SNR")
        plt.ylabel("Frequency")
        plt.title("SNR Distribution Across Teams")
        plt.legend()
        plt.grid(True)
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()
   
    def data_set_stat(self, team_name, name, case='f'):
        """
        Extract statistical metrics and p-values for a specified team and dataset.

        Parameters
        ----------
        team_name : str
            The name of the team whose data will be analyzed.
        name : str
            The name of the dataset.
        case : str
            The case to use ("f_A" or "f").

        Returns
        -------
        pd.DataFrame
            A DataFrame containing Shapiro, Kolmogorov, and Agostino statistics
            along with their corresponding p-values for the specified parameters.
        """
        file_mapping = {"APC": "APC_full.csv",
                        "USA": "USA_full.csv",
                        "ETH": "ETH_full.csv",
                        "AEI": "AEI_full.csv",
                        "GEE": "GEE_full.csv"}
        sort_team_name = team_swapping[team_name]
        
        if sort_team_name not in file_mapping:
            raise ValueError(f"Unknown team name: {sort_team_name}")
        
        
        file_path = os.path.join(self.workdir, "DATA_error_from_posterior", file_mapping[sort_team_name])
        Cat = pd.read_csv(file_path)
        df_index = self.processed_data[sort_team_name][case]["cat"]
        Index_Cat = df_index["Index_cat_1"].values  

        Shapiro_stats = [Cat[f'Shapiro_stats_{key}'][Index_Cat] for key in self.Name_keys]
        Kolmogorov_stats = [Cat[f'Kolmogorov_stats_{key}'][Index_Cat] for key in self.Name_keys]
        Agostino_stats = [Cat[f'Agostino_stats_{key}'][Index_Cat] for key in self.Name_keys]

        Shapiro_pvalue = [Cat[f'Shapiro_pvalue_{key}'][Index_Cat] for key in self.Name_keys]
        Kolmogorov_pvalue = [Cat[f'Kolmogorov_pvalue_{key}'][Index_Cat] for key in self.Name_keys]
        Agostino_pvalue = [Cat[f'Agostino_pvalue_{key}'][Index_Cat] for key in self.Name_keys]

        data_set = {r'$W$': Shapiro_stats,
                    r'$D$': Kolmogorov_stats,
                    r'$K^2$': Agostino_stats,
                    r'$P$-value $W$': Shapiro_pvalue,
                    r'$P$-value $D$': Kolmogorov_pvalue,
                    r'$P$-value $K^2$': Agostino_pvalue}

        return pd.DataFrame(data_set)

    def data_set_stat_plotting_indices(self, Cat, Index_Cat, name):
        """
        Extract statistical metrics and p-values from the dataset.

        Parameters
        ----------
        Cat : pd.DataFrame
            DataFrame containing statistical results.
        Index_Cat : array-like
            Indices corresponding to the dataset entries to be analyzed.
        name : str
            Name of the dataset for labeling.

        Returns
        -------
        pd.DataFrame
            DataFrame containing extracted statistical metrics and p-values.
        """
        Shapiro_stats = [Cat['Shapiro_stats_' + self.Name_keys[i]][Index_Cat] for i in range(len(self.Name_keys))]
        Kolmogorov_stats = [Cat['Kolmogorov_stats_' + self.Name_keys[i]][Index_Cat] for i in range(len(self.Name_keys))]
        Agostino_stats = [Cat['Agostino_stats_' + self.Name_keys[i]][Index_Cat] for i in range(len(self.Name_keys))]

        Shapiro_pvalue = [Cat['Shapiro_pvalue_' + self.Name_keys[i]][Index_Cat] for i in range(len(self.Name_keys))]
        Kolmogorov_pvalue = [Cat['Kolmogorov_pvalue_' + self.Name_keys[i]][Index_Cat] for i in range(len(self.Name_keys))]
        Agostino_pvalue = [Cat['Agostino_pvalue_' + self.Name_keys[i]][Index_Cat] for i in range(len(self.Name_keys))]

        data_set = {
            name: self.ShortStringParams,
            r'$W$': Shapiro_stats,
            r'$D$': Kolmogorov_stats,
            r'$K^2$': Agostino_stats,
            r'$P$-value $W$': Shapiro_pvalue,
            r'$P$-value $D$': Kolmogorov_pvalue,
            r'$P$-value $K^2$': Agostino_pvalue
        }

        return pd.DataFrame(data_set)

    def plot_posteriors_VGB(self, index1, gb1, cat1, Name1, index2, gb2, cat2, Name2, Namevgb, savefolders = None, close = True):
        """
        Generate posterior plots for Verification Galactic Binary (VGB) data, comparing two submissions or a submission with injected data.

        Parameters
        ----------
        index1 : int
            Index of the first dataset (submission or injection).
        gb1 : GBEval
            GBEval object for the first dataset.
        cat1 : dict
            Catalog of data for the first dataset.
        Name1 : str
            Name of the first dataset (e.g., team name).
        index2 : int
            Index of the second dataset (submission or injection).
        gb2 : GBEval
            GBEval object for the second dataset.
        cat2 : dict
            Catalog of data for the second dataset.
        Name2 : str
            Name of the second dataset. Use "vgb" for injected data.
        Namevgb : str
            Name of the specific VGB being analyzed.
        savefolders : str, optional
            Path to save the generated plot. If None, a default path is used.

        Returns
        -------
        None
            Saves the generated plot to the specified folder.
        """
        if savefolders:
            save_path = savefolders
        else:
            save_path = f"{self.src_folder}/{Name1}_vs_{Name2}_{Namevgb}_posterior.png"

        Latexparams = self.Latex_params_sets[4]
        Idxparams = self.Latex_params_sets.index(Latexparams)
        injection = True if Name2 in ['vgb','VGB', 'INJ'] else False

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"{Namevgb} | {Name1} Vs {Name2} | Case : {Latexparams}", fontsize=40)      
        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            ax.grid(True, which="both", linestyle="-")
            if self.Params[i] in ['Frequency', 'Amplitude']:
                pdf1 = np.log10(gb1.get_pdf(i_sub=index1)[self.Name_keys[i]])
                hist1 = ax.hist(pdf1, color=self.colorsub(Name1), histtype='stepfilled', alpha=0.3, density=True, bins=50, ec=self.colorsub(Name1), label=f"{Name1}: Nb {index1}")
                mean1, std1 = cat1[self.Params[i]][index1], cat1[f'Error_{self.Params[i]}'][index1]
                ax.axvline(np.log10(mean1), color=self.colorsub(Name1), linestyle='--', linewidth=2)
                ax.axvline(np.log10(mean1 + std1), color=self.colorsub(Name1), linestyle='-', linewidth=2)
                ax.axvline(np.log10(mean1 - std1), color=self.colorsub(Name1), linestyle='-', linewidth=2)
             
                ax.axvline(np.log10(mean1 + 2*std1), color = self.colorsub(Name1), linestyle=':', linewidth=2)
                ax.axvline(np.log10(mean1 - 2*std1), color = self.colorsub(Name1), linestyle=':', linewidth=2)
                
                ax.axvline(np.log10(mean1 + 3*std1), color = self.colorsub(Name1), linestyle='-.', linewidth=2)
                ax.axvline(np.log10(mean1 - 3*std1), color = self.colorsub(Name1), linestyle='-.', linewidth=2)
                
                ax.axvline(np.log10(mean1 + 5*std1), color = self.colorsub(Name1), linestyle='-', linewidth=2)
                ax.axvline(np.log10(mean1 - 5*std1), color = self.colorsub(Name1), linestyle='-', linewidth=2)
            else:
                pdf1 = gb1.get_pdf(i_sub=index1)[self.Name_keys[i]]
                hist1 = ax.hist(pdf1, color=self.colorsub(Name1), histtype='stepfilled', alpha=0.3, density=True, bins=50, ec=self.colorsub(Name1), label=f"{Name1}: Nb {index1}")
                mean1, std1 = cat1[self.Params[i]][index1], cat1[f'Error_{self.Params[i]}'][index1]
                ax.axvline(mean1, color=self.colorsub(Name1), linestyle='--', linewidth=2)
                ax.axvline(mean1 + std1, color=self.colorsub(Name1), linestyle='-', linewidth=2)
                ax.axvline(mean1 - std1, color=self.colorsub(Name1), linestyle='-', linewidth=2)
               
                ax.axvline(mean1 + 2*std1, color = self.colorsub(Name1), linestyle=':', linewidth=2)
                ax.axvline(mean1 - 2*std1, color = self.colorsub(Name1), linestyle=':', linewidth=2)
                
                ax.axvline(mean1 + 3*std1, color = self.colorsub(Name1), linestyle='-.', linewidth=2)
                ax.axvline(mean1 - 3*std1, color = self.colorsub(Name1), linestyle='-.', linewidth=2)
                
                ax.axvline(mean1 + 5*std1, color = self.colorsub(Name1), linestyle='-', linewidth=2)
                ax.axvline(mean1 - 5*std1, color = self.colorsub(Name1), linestyle='-', linewidth=2)
            df_set1 = self.data_set_stat_plotting_indices(cat1, index1, Name1)
            if not injection:
                pdf2 = gb2.get_pdf(i_sub=index2)[self.Name_keys[i]]
                mean2, std2 = cat2[self.Params[i]][index2], cat2[f'Error_{self.Params[i]}'][index2]
                hist2 = ax.hist(pdf2, color=self.colorsub(Name2), histtype='stepfilled', alpha=0.3, density=True, bins=50,
                                ec=self.colorsub(Name2), label=f"{Name2}: Nb {index2}")

                ax.axvline(mean2, color=self.colorsub(Name2), linestyle='--', linewidth=2)
                ax.axvline(mean2 + std2, color=self.colorsub(Name2), linestyle='-', linewidth=2)
                ax.axvline(mean2 - std2, color=self.colorsub(Name2), linestyle='-', linewidth=2)
               
                ax.axvline(mean2 + 2*std2, color = self.colorsub(Name2), linestyle=':', linewidth=2)
                ax.axvline(mean2 - 2*std2, color = self.colorsub(Name2), linestyle=':', linewidth=2)
                
                ax.axvline(mean2 + 3*std2, color = self.colorsub(Name2), linestyle='-.', linewidth=2)
                ax.axvline(mean2 - 3*std2, color = self.colorsub(Name2), linestyle='-.', linewidth=2)
                
                ax.axvline(mean2 + 5*std2, color = self.colorsub(Name2), linestyle='-', linewidth=2)
                ax.axvline(mean2 - 5*std2, color = self.colorsub(Name2), linestyle='-', linewidth=2)
                df_set2 = self.data_set_stat_plotting_indices(cat2, index2, Name2)

            if injection: 
                mean2, std2 = cat2[self.Params[i]][index2], cat2[f'Error_{self.Params[i]}'][index2]
                if self.Params[i] in ['Frequency', 'Amplitude']:
                    ax.axvline(np.log10(mean2), color='black', linestyle='--', linewidth=2, label='Injected')
                    ax.fill_betweenx(np.arange(len(pdf1)), np.log10(mean2 - std2), np.log10(mean2 + std2), color='black', alpha=0.3)
                ax.axvline(np.log10(mean2 + std2), color='black', linestyle='-', linewidth=2)
                ax.axvline(np.log10(mean2 - std2), color='black', linestyle='-', linewidth=2)
                    
                    
            else:
                ax.axvline(mean2, color='black', linestyle='--', linewidth=2, label='Injected')
                ax.fill_betweenx(np.arange(len(pdf1)), mean2 - std2, mean2 + std2, color='black', alpha=0.3)
                ax.axvline(mean2 + std2, color='black', linestyle='-', linewidth=2)
                ax.axvline(mean2 - std2, color='black', linestyle='-', linewidth=2)
        ax.legend()
            
        ax.set_title(f'Parameters : {self.StringParams[i]}')
        ax.set_xlabel(self.StringParams[i], fontsize = 20)
        
        
        if self.Params[i] in [ 'Frequency', 'Amplitude']:
            ax.set_yscale('log')
        elif self.Params[i] in ['fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']: 
            ax.set_xscale('linear')
        if not injection:
            if (max(hist1[0])/max(hist2[0])>=5) or (max(hist1[0])/max(hist2[0]))<=5:
                ax.set_yscale('log')
        
        
        axs[2, 2].axis('tight')
        axs[2, 2].axis('off')
        
        if injection:
            table_set1 = axs[2, 2].table(cellText=df_set1.values, colLabels=df_set1.columns, loc='center')
            for table in [table_set1]:
                table.auto_set_font_size(False)
                table.set_fontsize(10)
                table.auto_set_column_width(col=list(range(len(df_set1.columns))))

        
        if not injection:
            table_set1 = axs[2, 2].table(cellText=df_set1.values, colLabels=df_set1.columns, loc='upper center')
            table_set2 = axs[2, 2].table(cellText=df_set2.values, colLabels=df_set2.columns, loc='lower center')
            for table in [table_set1, table_set2]:
                table.auto_set_font_size(False)
                table.set_fontsize(10)
                table.auto_set_column_width(col=list(range(len(df_set1.columns))))
            
        
        plt.tight_layout()
        if self.savefig: plt.savefig(save_path)
        if self.savefig: plt.savefig(save_path[:-3]+'pdf')
        if self.close: plt.close()
        #print(f"Posterior plot saved at {save_path}")

    def plot_chains_VGB(self, index1, gb1, cat1, Name1, index2, gb2, cat2, Name2, Namevgb, savefolders=None, close =True):
        """
        Generate chain plots for Verification Galactic Binary (VGB) data, comparing two submissions or a submission with injected data.

        Parameters
        ----------
        index1 : int
            Index of the first dataset (submission or injection).
        gb1 : GBEval
            GBEval object for the first dataset.
        cat1 : dict
            Catalog of data for the first dataset.
        Name1 : str
            Name of the first dataset (e.g., team name).
        index2 : int
            Index of the second dataset (submission or injection).
        gb2 : GBEval
            GBEval object for the second dataset.
        cat2 : dict
            Catalog of data for the second dataset.
        Name2 : str
            Name of the second dataset. Use "vgb" for injected data.
        Namevgb : str
            Name of the specific VGB being analyzed.
        savefolders : str, optional
            Path to save the generated plot. If None, a default path is used.

        Returns
        -------
        None
            Saves the generated plot to the specified folder.
        """
        if savefolders:
            save_path = savefolders
        else:
            save_path = f"{self.src_folder}/{Name1}_vs_{Name2}_{Namevgb}_chain.png"
        
        
        Latexparams = self.Latex_params_sets[4]
        injection = True if Name2 in ['vgb','VGB', 'INJ'] else False

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"{Namevgb} | {Name1} Vs {Name2} | Case : {Latexparams}", fontsize=40)
        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            ax.grid(True, which="both", linestyle="-")
            pdf1 = gb1.get_pdf(i_sub=index1)[self.Name_keys[i]]
            ax.plot(pdf1, color=self.colorsub(Name1), alpha=0.3, label=f"{Name1}: Nb {index1}")

            mean1, std1 = cat1[self.Params[i]][index1], cat1[f'Error_{self.Params[i]}'][index1]
            ax.axhline(mean1, color=self.colorsub(Name1), linestyle='--', linewidth=2)
            ax.axhline(mean1 + std1, color=self.colorsub(Name1), linestyle='-', linewidth=2)
            ax.axhline(mean1 - std1, color=self.colorsub(Name1), linestyle='-', linewidth=2)
            ax.axhline(mean1 + 2 * std1, color=self.colorsub(Name1), linestyle=':', linewidth=2)
            ax.axhline(mean1 - 2 * std1, color=self.colorsub(Name1), linestyle=':', linewidth=2)
            ax.axhline(mean1 + 3 * std1, color=self.colorsub(Name1), linestyle='-.', linewidth=2)
            ax.axhline(mean1 - 3 * std1, color=self.colorsub(Name1), linestyle='-.', linewidth=2)
            ax.axhline(mean1 + 5 * std1, color=self.colorsub(Name1), linestyle='-', linewidth=2)
            ax.axhline(mean1 - 5 * std1, color=self.colorsub(Name1), linestyle='-', linewidth=2)

            df_set1 = self.data_set_stat_plotting_indices(cat1, index1, Name1)

            if not injection:
                pdf2 = gb2.get_pdf(i_sub=index2)[self.Name_keys[i]]
                ax.plot(pdf2, color=self.colorsub(Name2), label=f"{Name2}: Nb {index2}")

                mean2, std2 = cat2[self.Params[i]][index2], cat2[f'Error_{self.Params[i]}'][index2]
                ax.axhline(mean2, color=self.colorsub(Name2), linestyle='--', linewidth=2)
                ax.axhline(mean2 + std2, color=self.colorsub(Name2), linestyle='-', linewidth=2)
                ax.axhline(mean2 - std2, color=self.colorsub(Name2), linestyle='-', linewidth=2)
                ax.axhline(mean2 + 2 * std2, color=self.colorsub(Name2), linestyle=':', linewidth=2)
                ax.axhline(mean2 - 2 * std2, color=self.colorsub(Name2), linestyle=':', linewidth=2)
                ax.axhline(mean2 + 3 * std2, color=self.colorsub(Name2), linestyle='-.', linewidth=2)
                ax.axhline(mean2 - 3 * std2, color=self.colorsub(Name2), linestyle='-.', linewidth=2)
                ax.axhline(mean2 + 5 * std2, color=self.colorsub(Name2), linestyle='-', linewidth=2)
                ax.axhline(mean2 - 5 * std2, color=self.colorsub(Name2), linestyle='-', linewidth=2)
                df_set2 = self.data_set_stat_plotting_indices(cat2, index2, Name2)

           
            if injection:
                mean2 = cat2[self.Params[i]][index2]
                std2 = cat2[f'Error_{self.Params[i]}'][index2]
                ax.axhline(mean2, color='black', linestyle='--', linewidth=2, label='Injected')
                ax.fill_between(np.arange(len(pdf1)), mean2 - std2, mean2 + std2, color='black', alpha=0.3)
                ax.axhline(mean2 + std2, color = 'black', linestyle='-', linewidth=2)
                ax.axhline(mean2 - std2, color = 'black', linestyle='-', linewidth=2)
            ax.legend()
               
            ax.set_title(f'Parameters : {self.StringParams[i]}')
            ax.set_xlabel(self.StringParams[i], fontsize = 20)
            ax.grid(True, which="both", ls="-")
            
            if self.Params[i] in [ 'Frequency', 'Amplitude']:
                ax.set_yscale('log')
            elif self.Params[i] in ['fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']: 
                ax.set_xscale('linear')
            if not injection:
                if (max(hist1[0])/max(hist2[0])>=5) or (max(hist1[0])/max(hist2[0]))<=5:
                    ax.set_yscale('log')
        
        
        axs[2, 2].axis('tight')
        axs[2, 2].axis('off')
        
        if injection:
            table_set1 = axs[2, 2].table(cellText=df_set1.values, colLabels=df_set1.columns, loc='center')
            for table in [table_set1]:
                table.auto_set_font_size(False)
                table.set_fontsize(10)

            for table in [table_set1]:
                table.auto_set_column_width(col=list(range(len(df_set1.columns))))

        
        if not injection:
            table_set1 = axs[2, 2].table(cellText=df_set1.values, colLabels=df_set1.columns, loc='upper center')
            table_set2 = axs[2, 2].table(cellText=df_set2.values, colLabels=df_set2.columns, loc='lower center')
            for table in [table_set1, table_set2]:
                table.auto_set_font_size(False)
                table.set_fontsize(10)

            for table in [table_set1, table_set2]:
                table.auto_set_column_width(col=list(range(len(df_set1.columns))))
            
            
        save_path = savefolders or f"{self.src_folder}/{Name1}_vs_{Name2}_{Namevgb}_chains.png"
        plt.tight_layout()
        if self.savefig: plt.savefig(save_path)
        if self.savefig: plt.savefig(save_path[:-3]+'pdf')
        if self.close: plt.close()
        #print(f"Chain plot saved at {save_path}")
    


    def get_Criteria_Cat(self, Cat, Fre_vgb):
        """
        Determine the indices of the nearest VB frequencies for each category.

        Parameters
        ----------
        Cat : pd.DataFrame
            DataFrame containing the category data, including frequencies.
        Fre_vgb : np.ndarray
            Array of VB frequencies to compare with the category frequencies.

        Returns
        -------
        np.ndarray
            Array of indices representing the nearest VB frequencies for each category.
        """
        Freq_Cat = Cat['Frequency']
        N_Cat = len(Freq_Cat)
        Int_near_Cat = np.zeros(N_Cat, dtype=int)

        for i in range(N_Cat):
            freq_value = Freq_Cat[i]
            Diff = abs(Fre_vgb - freq_value)
            min_Diff = min(Diff)
            Int_near_Cat[i] = list(Diff).index(min_Diff)
        
        return Int_near_Cat

    def generate_team_posteriors_and_traces(self, savefolder):
        """
        Generate posterior distributions and trace plots for all teams using VGB data.

        Parameters
        ----------
        savefolder : str
            The root folder where the plots (posterior distributions and trace plots) will be saved.

        Returns
        -------
        None
            This method saves posterior distribution and trace plots in their respective directories
            for each team without returning any values.
        """
        
        Fre_vgb = self.dfVGB["Frequency"]
        Name_vgb = self.dfVGB["Name"]
      
        for full_team1 in self.teams:
            team1 = team_swapping[full_team1]
            team_data1 = self.processed_data[team1]        
            Cat_VGB_f = team_data1["f"]["cat"]
            Name_Cat_VGB_f = team_data1["f"]["name"]
            posterior_folder = os.path.join(savefolder, f'Check_VGB_{team1}/Posterior')
            trace_folder = os.path.join(savefolder, f'Check_VGB_{team1}/Trace')
            os.makedirs(posterior_folder, exist_ok=True)
            os.makedirs(trace_folder, exist_ok=True)
            for team2 in ['VGB']:
                Name1, Name2 = self.nametoTeamname(team1), self.nametoTeamname(team2)
                gb1, gb2 = self.nametogb(team1), self.nametogb(team2)
                cat1, cat2 = self.nametocat(team1), self.nametocat(team2)
                criteria_cat = Cat_VGB_f['Index_cat_1']
                #criteria_cat = self.get_Criteria_Cat(Cat_VGB_f, Fre_vgb)
                name_cat_vgb_f = [Name_vgb[i] for i in criteria_cat]
                #name_cat_vgb_f = self.get_Name_Cat(Cat_VGB_f)
                for i in tqdm(range(len(Cat_VGB_f['Index_cat_1'])), desc=f"Processing {team1}-{team2}" ):
                    #print(i)
                    savefigpos_posterior = f'{posterior_folder}/{name_cat_vgb_f[i]}.png'
                    self.plot_posteriors_VGB(Cat_VGB_f['Index_cat_2'][i], gb1, self.df_dict[team1], gb1.team, criteria_cat[i], gb2, self.dfVGB, 'vgb', name_cat_vgb_f[i], savefigpos_posterior)
                    

                    savefigpos_trace = f'{trace_folder}/{name_cat_vgb_f[i]}.png'
                    self.plot_chains_VGB(Cat_VGB_f['Index_cat_2'][i], gb1, self.df_dict[team1], gb1.team, criteria_cat[i], gb2, self.dfVGB, 'vgb', name_cat_vgb_f[i], savefigpos_trace)

    def add_error_ellipse(self, ax, x, y, xerr, yerr, color):
        """
        Add error ellipses to a plot for visualizing uncertainties.

        Parameters
        ----------
        ax : matplotlib.axes.Axes
            The axes object to which the ellipses will be added.
        x : np.ndarray
            Array of x-coordinates for the centers of the ellipses.
        y : np.ndarray
            Array of y-coordinates for the centers of the ellipses.
        xerr : np.ndarray
            Array of errors in the x-direction (width of the ellipses).
        yerr : np.ndarray
            Array of errors in the y-direction (height of the ellipses).
        color : str
            Color of the ellipse edges.

        Returns
        -------
        None
        """
        for i in range(len(x)):
            ellipse = Ellipse((x[i], y[i]), width=2*xerr[i], height=2*yerr[i], edgecolor=color, facecolor='none')
            ax.add_patch(ellipse)

    def process_submission_data(self, submission, case, file_mapping, custom_error_data=None):
        """
        Process data for a given submission and specific case.

        Parameters
        ----------
        submission : str
            The name of the submission (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        case : str
            The specific case to process (e.g., 'SNR', 'f_A', 'f').
        file_mapping : dict
            Dictionary mapping cases to file paths for a given submission.
        custom_error_data : list, optional
            Custom error data to add to the 'Error_Amplitude' column if needed.

        Returns
        -------
        dict
            Dictionary containing procOvelapessed data for the specified submission and case.
        """
        
        """    
        if case not in file_mapping:
            print(f"Case {case} not defined for submission {submission}.")
            return None

        file_path = file_mapping[case]
        
        if os.path.exists(file_path):
            cat_data = pd.read_csv(file_path)
            
            get_Name_Cat(self, Cat, Fre_vgb, Name_vgb):
            name_data = self.get_Name_Cat(cat_data, self.gb_eval['Fre_vgb'], self.gb_eval['Name_vgb'])

            if custom_error_data:
                cat_data['Error_Amplitude'] = custom_error_data

            return {"cat": cat_data, "name": name_data}
        else:
            print(f"File not found for {submission}, case {case}: {file_path}")
            return None
        """
        if case not in file_mapping:
            return {"cat": pd.DataFrame(), "name": []}

        file_path = file_mapping[case]
        if not os.path.exists(file_path):
            return {"cat": pd.DataFrame(), "name": []}

        try:
            cat_data = pd.read_csv(file_path)
        except Exception:
            return {"cat": pd.DataFrame(), "name": []}

        if not hasattr(self, "dfVGB") or "Frequency" not in self.dfVGB.columns or "Name" not in self.dfVGB.columns:
            return {"cat": pd.DataFrame(), "name": []}

        if "Frequency" not in cat_data.columns or "Amplitude" not in cat_data.columns:
            return {"cat": pd.DataFrame(), "name": []}

        Fre_vgb = self.dfVGB["Frequency"].values
        Name_vgb = self.dfVGB["Name"].values
        name_data = self.get_Name_Cat(cat_data)

        if custom_error_data is not None and submission != 'AEI':
            cat_data["Error_Amplitude"] = custom_error_data

        if submission == 'AEI' and case == 'SNR' and custom_error_data:
            cat_data["Error_Amplitude"] = custom_error_data

        return {"cat": cat_data, "name": name_data}

    def ParamsposteriorVGB(self, team_name, source_index):
        """
        Retrieve posterior parameters for a VGB source.

        Parameters
        ----------
        team_name : str
            Name of the team.
        source_index : int
            Index of the source.

        Returns
        -------
        dict
            Posterior parameters for the source.
        """
        return self.gb_eval[team_name].get_pdf(i_sub=source_index, full_chain=True)
        
    def plot_frequency_vs_amplitude(self, team_name, output_file):
        """
        Plot the relationship between frequency and amplitude for a given team.

        Parameters
        ----------
        team_name : str
            Name of the team to analyze.
        output_file : str
            Path to save the plot.
        """
        sub_cat = self.gb_eval[team_name].sub_cat
        plt.figure(figsize=(12, 8))
        plt.scatter(sub_cat['Frequency'], sub_cat['Amplitude'], alpha=0.7, label=team_name)
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel('Frequency (Hz)')
        plt.ylabel('Amplitude')
        plt.title(f'Frequency vs Amplitude for {team_name}')
        plt.legend()
        plt.grid(True, which="both", linestyle="--")
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()

    def plot_frequency_derivative(self, team_name, output_file):
        """
        Plot the relationship between frequency and frequency derivative for a given team.

        Parameters
        ----------
        team_name : str
            Name of the team to analyze.
        output_file : str
            Path to save the plot.
        """
        sub_cat = self.gb_eval[team_name].sub_cat
        plt.figure(figsize=(12, 8))
        plt.scatter(sub_cat['Frequency'], sub_cat['FrequencyDerivative'], alpha=0.7, label=team_name)
        plt.xscale('log')
        plt.yscale('symlog', linthresh=1e-22)
        plt.xlabel('Frequency (Hz)')
        plt.ylabel('Frequency Derivative (Hz/s)')
        plt.title(f'Frequency vs Frequency Derivative for {team_name}')
        plt.legend()
        plt.grid(True, which="both", linestyle="--")
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()



    def list_outliers(self, team_name, threshold=5.0):
        """
        List outlier sources with high SNR for a given team.

        Parameters
        ----------
        team_name : str
            Name of the team to analyze.
        threshold : float, optional
            Threshold for identifying outliers (default is 5.0).

        Returns
        -------
        list
            List of source indices that have SNR greater than the threshold.
        """
        sub_cat = self.gb_eval[team_name].sub_cat
        outliers = sub_cat[sub_cat['SNR'] > threshold]
        return outliers['index'].tolist()

    def visualize_error_ellipses(self, team_name, output_file):
        """
        Visualize the error ellipses for a team's submission data.

        Parameters
        ----------
        team_name : str
            Name of the team to analyze.
        output_file : str
            Path to save the visualization.
        """
        sub_cat = self.gb_eval[team_name].sub_cat
        plt.figure(figsize=(12, 8))
        ax = plt.gca()

        for i in range(len(sub_cat)):
            freq = sub_cat['Frequency'][i]
            amp = sub_cat['Amplitude'][i]
            cov_matrix = np.array([[sub_cat['Error_Frequency'][i]**2, 0], [0, sub_cat['Error_Amplitude'][i]**2]])
            self.add_error_ellipse(ax, (freq, amp), cov_matrix, edgeself.colorsub(team_name), alpha=0.5)

        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel('Frequency (Hz)')
        plt.ylabel('Amplitude')
        plt.title(f'Error Ellipses for {team_name}')
        plt.grid(True, which="both", linestyle="--")
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()     
        
    def calculate_overlap_statistics(self, team_name, threshold=0.9):
        """
        Calculate statistics for overlaps between injected and submitted sources for a team.

        Parameters
        ----------
        team_name : str
            Name of the team.
        threshold : float, optional
            Minimum overlap threshold to consider (default is 0.9).

        Returns
        -------
        dict
            Statistics of overlaps including mean, median, and standard deviation.
        """
        overlaps = self.gb_eval[team_name].get_max_overlap()
        filtered_overlaps = [o for o in overlaps if o >= threshold]
        return {'mean_overlap': np.mean(filtered_overlaps),
                'median_overlap': np.median(filtered_overlaps),
                'std_overlap': np.std(filtered_overlaps),
                'num_overlaps': len(filtered_overlaps)}

    def plot_overlap_distribution(self, output_file, close= True):
        """
        Plot the distribution of overlaps for a given team.

        Parameters
        ----------
        team_name : str
            Name of the team.
        output_file : str
            Path to save the plot.
        """
        
        plt.figure(figsize=(12, 8))
        for team in self.teams:
            overlaps = self.GB_dict[team_swapping[team]].get_max_overlap()    
            plt.hist(overlaps, bins=100, alpha=0.7, color=self.colorsub(team), label=f'{team} Overlaps')
        plt.yscale('log')    
        plt.xlabel('Overlap')
        plt.ylabel('Frequency')
        plt.title(f'Overlap Distribution')
        plt.grid(True)
        plt.legend()
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()

    def plot_overlap_team_distribution(self, team_name, output_file, close= True):
        """
        Plot the distribution of overlaps for a given team.

        Parameters
        ----------
        team_name : str
            Name of the team.
        output_file : str
            Path to save the plot.
        """
        overlaps = self.GB_dict[team_name].get_max_overlap()
        plt.figure(figsize=(12, 8))
        plt.hist(overlaps, bins=100, alpha=0.7, color=self.colorsub(team_name), label=f'{team_name} Overlaps')
        plt.yscale('log')   
        plt.xlabel('Overlap')
        plt.ylabel('Frequency')
        plt.title(f'Overlap Distribution for {team_name}')
        plt.grid(True)
        plt.legend()
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()


    def list_partial_detections(self, team_name, threshold=0.9):
        """
        List partial detections for a given team.

        Parameters
        ----------
        team_name : str
            Name of the team.
        threshold : float, optional
            Minimum overlap threshold to consider a detection partial (default is 0.9).

        Returns
        -------
        list
            Indices of sources considered as partial detections.
        """
        gb = self.GB_dict[team_name]
        partial = gb.get_partial_detection(thresh=threshold, injection=True)
        return [p['index'] for p in partial]

    def plot_sky_positions(self, team_name, output_file, close= True):
        """
        Generate a sky position plot comparing VGB data and a specific team's submission.

        Parameters
        ----------
        team_name : str
            The name of the team whose sky positions will be compared.
        output_file : str
            The file path to save the generated plot.

        Raises
        ------
        ValueError
            If the team data is not found in the loaded teams.
        """
        team_data = next((team for team in self.sangria.teams if team["name"] == team_name), None)
        if not team_data:
            raise ValueError(f"Team data not found for {team_name}. Ensure the team is loaded.")

        team_eval = team_data["team"]

        Lon_EM_vgb = np.mod(self.dfVGB["lon"].values * 180 / np.pi + 180, 360) - 180
        Lat_EM_vgb = self.dfVGB["lat"].values * 180 / np.pi
        Lon_err_EM_vgb = np.mod(self.dfVGB["Error_lon"].values * 180 / np.pi + 180, 360) - 180
        Lat_err_EM_vgb = self.dfVGB["Error_lat"].values * 180 / np.pi

        Lon_team_vgb = np.mod(team_eval.sub_cat["lon"].values * 180 / np.pi + 180, 360) - 180
        Lat_team_vgb = team_eval.sub_cat["lat"].values * 180 / np.pi
        Lon_err_team_vgb = np.mod(team_eval.sub_cat["Error_lon"].values * 180 / np.pi + 180, 360) - 180
        Lat_err_team_vgb = team_eval.sub_cat["Error_lat"].values * 180 / np.pi

        fig = plt.figure(figsize=(15, 8))

        plt.errorbar(Lon_EM_vgb, Lat_EM_vgb, xerr=Lon_err_EM_vgb, yerr=Lat_err_EM_vgb, fmt='.', color='k', markersize=2, capsize=3, label=f'VGB EM: {len(Lon_EM_vgb)}')
        for i, txt in enumerate(self.dfVGB["Name"]):
            plt.annotate(txt, (Lon_EM_vgb[i], Lat_EM_vgb[i]), color='k', xytext=(5, 5), fontsize=9, textcoords='offset points')

        for i in range(len(Lon_team_vgb)):
            plt.annotate(self.dfVGB["Name"].iloc[i % len(self.dfVGB)], (Lon_team_vgb[i], Lat_team_vgb[i] + 5), color='r', xytext=(5, 5), fontsize=9, textcoords='offset points')

        plt.grid(True, which="both", linestyle="-")
        plt.xlabel(r'Ecliptic Longitude $\beta$ in $^\circ$')
        plt.ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
        plt.xlim(180, -180)
        plt.ylim(-90, 90)
        plt.legend()
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()

        print(f"Sky position plot saved for team {team_name} at {output_file}")

    def plot_amplitude_vs_frequency(self, submission, dfVGB, output_file, close= True):
        """
        Generate a plot of amplitude vs frequency for a specific submission.

        Parameters
        ----------
        submission : str
            The name of the submission (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        dfVGB : pd.DataFrame
            The main dataset containing VB frequencies and amplitudes.
        output_file : str
            The path to save the generated plot.

        Returns
        -------
        None
        """
        Fre_vgb = dfVGB['Frequency']
        Amp_vgb = dfVGB['Amplitude']
        Fre_err_vgb = dfVGB['Error_Frequency']
        dAmp = dfVGB['Error_Amplitude']
        Name_vgb = dfVGB['Name']

        data = self.processed_data.get(submission)
        freqs = data['cat']['Frequency'].values
        amps = data['cat']['Amplitude'].values
        errors = {'xerr': data['cat']['Error_Frequency'].values, 'yerr': data['cat']['Error_Amplitude'].values}

        plt.figure(f'{submission}vsVGB Amplitude vs f', figsize=(15, 10))
        plt.errorbar(Fre_vgb, Amp_vgb, xerr=Fre_err_vgb, yerr=dAmp, fmt='.', color='k', markersize=2, capsize=3, label=f'VGB Nb: {len(Fre_vgb)}')
        for i, txt in enumerate(Name_vgb):
            plt.annotate(txt, (Fre_vgb[i], Amp_vgb[i]), color='k', xytext=(5, 5), fontsize=9, textcoords='offset points')

        for case, color, scale_factor in zip(['f_A', 'SNR'], [self.colorsub(submission), 'black'], [0.9, 1.1]):
            if case in data:
                cat_data = data[case]['cat']
                name_data = data[case]['name']
                plt.errorbar(cat_data['Frequency'], cat_data['Amplitude'],
                             xerr=5 * cat_data.get('Error_Frequency', 1e-5),
                             yerr=cat_data['Error_Amplitude'], fmt='.', color=color, markersize=2, capsize=3,
                             label=f'VGB \\& {submission} Nb: {len(cat_data["Frequency"])}')
                for i in range(len(cat_data['Frequency'])):
                    txt = name_data[i]
                    plt.annotate(txt, (cat_data['Frequency'][i], cat_data['Amplitude'][i] * scale_factor),
                                 color=color, xytext=(5, 5), fontsize=9, textcoords='offset points')

        if "Only" in data:
            Only_data = data["Only"]["cat"]
            Only_name_data = data["Only"]["name"]
            plt.errorbar(Only_data['Frequency'], Only_data['Amplitude'],
                         xerr=5 * Only_data.get('Error_Frequency', 1e-5),
                         yerr=Only_data['Error_Amplitude'], fmt='.', color='gray', markersize=2, capsize=3,
                         label=f'VGB {submission} (Only) Nb: {len(Only_data["Frequency"])}')
            for i in range(len(Only_data['Frequency'])):
                txt = Only_name_data[i]
                plt.annotate(txt, (Only_data['Frequency'][i], Only_data['Amplitude'][i] * 1.1),
                             color='gray', xytext=(5, 5), fontsize=9, textcoords='offset points')

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.xlabel(r'Frequency [Hz]')
        plt.yscale('log')
        plt.ylabel(r'Amplitude ${\cal A}$')
        plt.xlim((2.7e-4, 1e-2))
        plt.legend()
        print(output_file)
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()

    def plot_amplitude_vs_frequency_with_ellipses(self, submission, dfVGB, output_file):
        """
        Generate a plot of amplitude vs frequency with error ellipses for a specific submission.

        Parameters
        ----------
        submission : str
            The name of the submission (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        dfVGB : pd.DataFrame
            The main dataset containing VB frequencies and amplitudes.
        output_file : str
            The path to save the generated plot.

        Returns
        -------
        None
        """
        Fre_vgb = dfVGB['Frequency']
        Amp_vgb = dfVGB['Amplitude']
        Fre_err_vgb = dfVGB['Error_Frequency']
        dAmp = dfVGB['Error_Amplitude']
        Name_vgb = dfVGB['Name']

        data = self.team_data[submission]

        fig = plt.figure(f'{submission}vsVGB Amplitude vs f', figsize=(15, 10))
        ax = fig.gca()

        for i in range(len(Fre_vgb)):
            ellipse = Ellipse((Fre_vgb[i], Amp_vgb[i]), width=2 * Fre_err_vgb[i], height=2 * dAmp[i], edgecolor='k', facecolor='k', alpha=0.5)
            ax.add_patch(ellipse)
            plt.annotate(Name_vgb[i], (Fre_vgb[i], Amp_vgb[i]), color='k', xytext=(5, 5), fontsize=9, textcoords='offset points')
        ellipse.set_label(f'VGB Nb: {len(Fre_vgb)}')

        for case, color, scale_factor in zip(['f_A', 'SNR'], [self.colorsub(submission), 'black'], [0.9, 1.1]):
            if case in data:
                cat_data = data[case]['cat']
                name_data = data[case]['name']
                for i in range(len(cat_data['Frequency'])):
                    ellipse = Ellipse((cat_data['Frequency'][i], cat_data['Amplitude'][i]), 
                                      width=2 * 1e-5, 
                                      height=2 * cat_data['Error_Amplitude'][i], 
                                      edgecolor=color, facecolor=color, alpha=0.5)
                    ax.add_patch(ellipse)
                    plt.annotate(name_data[i], 
                                 (cat_data['Frequency'][i], cat_data['Amplitude'][i] * scale_factor), 
                                 color=color, xytext=(5, 5), fontsize=9, textcoords='offset points')
                ellipse.set_label(f'VGB \\& {submission} Nb: {len(cat_data["Frequency"])}')

        if "Only" in data:
            Only_data = data["Only"]["cat"]
            Only_name_data = data["Only"]["name"]
            for i in range(len(Only_data['Frequency'])):
                ellipse = Ellipse((Only_data['Frequency'][i], Only_data['Amplitude'][i]), 
                                  width=2 * 5 * Only_data.get('Error_Frequency', 1e-5), 
                                  height=2 * Only_data['Error_Amplitude'][i], 
                                  edgecolor='gray', facecolor='gray', alpha=0.5)
                ax.add_patch(ellipse)
                plt.annotate(Only_name_data[i], 
                             (Only_data['Frequency'][i], Only_data['Amplitude'][i] * 1.1), 
                             color='gray', xytext=(5, 5), fontsize=9, textcoords='offset points')
            ellipse.set_label(f'VGB {submission} (Only) Nb: {len(Only_data["Frequency"])}')

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.xlabel(r'Frequency [Hz]')
        plt.yscale('log')
        plt.ylabel(r'Amplitude ${\cal A}$')
        plt.xlim((2.7e-4, 1e-2))
        plt.legend()
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()

    def plot_sky_positions(self, team_name, output_file, close = True):
        """
        Generate a sky position plot for a given submission.

        Parameters
        ----------
        submission : str
            The name of the submission (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        output_file : str
            The path to save the generated plot.

        Returns
        -------
        None
        """
        short_team_name = self.long_to_short(team_name)
        team_data = self.processed_data[short_team_name]

        if "f_A" not in team_data or "f" not in team_data:
            raise ValueError(f"Missing data for team {short_team_name}. Found keys: {team_data.keys()}")

        Cat_VGB_f_A = team_data["f_A"]["cat"]
        Name_Cat_VGB_f_A = team_data["f_A"]["name"]

        
        Lon_EM_vgb = np.mod(self.dfVGB['lon'] * 180 / np.pi + 180, 360) - 180
        Lat_EM_vgb = self.dfVGB['lat'] * 180 / np.pi
        Lon_err_EM_vgb = np.mod(self.dfVGB['Error_lon'] * 180 / np.pi + 180, 360) - 180
        Lat_err_EM_vgb = self.dfVGB['Error_lat'] * 180 / np.pi
        Name_vgb = self.dfVGB['Name']

        Lon_submission = np.mod(Cat_VGB_f_A['lon'] * 180 / np.pi + 180, 360) - 180
        Lat_submission = Cat_VGB_f_A['lat'] * 180 / np.pi
        Lon_err_submission = np.mod(Cat_VGB_f_A['Error_lon'] * 180 / np.pi + 180, 360) - 180
        Lat_err_submission = Cat_VGB_f_A['Error_lat'] * 180 / np.pi

        fig = plt.figure(figsize=(15, 8))
        plt.errorbar(Lon_EM_vgb, Lat_EM_vgb, xerr=Lon_err_EM_vgb, yerr=Lat_err_EM_vgb, fmt='.', color='k', markersize=2, capsize=3, label='VGB Nb: ' + str(len(Lon_EM_vgb)))
        for i, txt in enumerate(Name_vgb):
            plt.annotate(txt, (Lon_EM_vgb[i], Lat_EM_vgb[i]), color='k', xytext=(5, 5), fontsize=9, textcoords='offset points')

        plt.errorbar(Lon_submission, Lat_submission, xerr=5 * Lon_err_submission, yerr=5 * Lat_err_submission, fmt='.', color=self.colorsub(short_team_name), markersize=2, capsize=3, label=f'VGB \\& {team_name} Nb: {len(Lon_submission)}')
        """
        for i in range(len(Lon_submission)):
            txt = Name_Cat_VGB_f_A[i]
            plt.annotate(txt, (Lon_submission[i], Lat_submission[i] + 5), color=self.colorsub(short_team_name), xytext=(5, 5), fontsize=9, textcoords='offset points')
        """    

        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'Ecliptic Longitude $\beta$ in $^\circ$')
        plt.ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
        plt.xlim((180, -180))
        plt.ylim((-90, 90))
        plt.legend()
        if self.savefig: plt.savefig(output_file)
        if self.close: plt.close()

    def plot_sky_positions_with_ellipses(self, submission, dfVGB, output_file):
        """
        Generate a sky position plot with error ellipses for a given submission.

        Parameters
        ----------
        submission : str
            The name of the submission (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        dfVGB : pd.DataFrame
            The main dataset containing VB sky positions and errors.
        output_file : str
            The path to save the generated plot.

        Returns
        -------
        None
        """
        Lon_EM_vgb = dfVGB['Longitude']
        Lat_EM_vgb = dfVGB['Latitude']
        Lon_err_EM_vgb = dfVGB['LongitudeError']
        Lat_err_EM_vgb = dfVGB['LatitudeError']
        Name_vgb = dfVGB['Name']

        data = self.team_data[submission]
        if 'f_A' in data:
            cat_data = data['f_A']['cat']
            name_data = data['f_A']['name']

            Lon_submission = np.mod(cat_data['lon'] * 180 / np.pi + 180, 360) - 180
            Lat_submission = cat_data['lat'] * 180 / np.pi
            Lon_err_submission = np.mod(cat_data['Error_lon'] * 180 / np.pi + 180, 360) - 180
            Lat_err_submission = cat_data['Error_lat'] * 180 / np.pi

            fig = plt.figure(figsize=(15, 8))
            ax = fig.gca()

            for i in range(len(Lon_EM_vgb)):
                ellipse = Ellipse((Lon_EM_vgb[i], Lat_EM_vgb[i]), width=2 * Lon_err_EM_vgb[i], height=2 * Lat_err_EM_vgb[i], edgecolor='k', facecolor='k', alpha=0.5)
                ax.add_patch(ellipse)
                plt.annotate(Name_vgb[i], (Lon_EM_vgb[i], Lat_EM_vgb[i]), color='k', xytext=(5, 5), fontsize=9, textcoords='offset points')
            ellipse.set_label('VGB Nb: ' + str(len(Lon_EM_vgb)))

            for i in range(len(Lon_submission)):
                ellipse = Ellipse((Lon_submission[i], Lat_submission[i]), width=2 * Lon_err_submission[i], height=2 * Lat_err_submission[i], edgecolor=self.colorsub(submission), facecolor=self.colorsub(submission), alpha=0.5)
                ax.add_patch(ellipse)
                plt.annotate(name_data[i], (Lon_submission[i], Lat_submission[i] + 5), color=self.colorsub(submission), xytext=(5, 5), fontsize=9, textcoords='offset points')
            ellipse.set_label(f'VGB \\& {submission} Nb: {len(Lon_submission)}')

            plt.grid(True, which="both", ls="-")
            plt.xlabel(r'Ecliptic Longitude $\beta$ in $^\circ$')
            plt.ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
            plt.xlim((180, -180))
            plt.ylim((-90, 90))
            plt.legend()
            if self.savefig: plt.savefig(output_file)
            if self.close: plt.close()

    def list_missing_detections(self, team_name):
        """
        Identify missing detections for a given team.

        Parameters
        ----------
        team_name : str
            Name of the team.

        Returns
        -------
        list
            List of missing detection indices.
        """
        gb = self.GB_dict[team_name]
        print(gb.inj_cat['Index'])
        missing, missing_indices = gb.get_missing(thresh=0.1, Index=True)
        return missing_indices       

    def analyze_missing_detections(self, team_name):
        """
        Analyze missing detections for a team and return relevant statistics.

        Parameters
        ----------
        team_name : str
            Name of the team.

        Returns
        -------
        dict
            Statistics on missing detections including total count and list of missing indices.
        """
        missing, missing_indices = self.GB_dict[team_name].get_missing(Index=True)
        missing_indices = [m['index'] for m in missing]
        return {'total_missing': len(missing_indices),
                'missing_indices': missing_indices}

    def analyze_team_snr(self, team_name):
        """
        Analyze the Signal-to-Noise Ratio (SNR) for a given team.

        Parameters
        ----------
        team_name : str
            Name of the team to analyze.

        Returns
        -------
        dict
            Dictionary containing the mean, median, and standard deviation of SNR.
        """
        sub_cat = self.gb_eval[team_name].sub_cat
        snr_values = sub_cat['snr']
        return {'mean_snr': np.mean(snr_values),
                'median_snr': np.median(snr_values),
                'std_snr': np.std(snr_values)}

    def generate_detailed_report(self, team_name, output_file):
        """
        Generate a detailed report summarizing the team's performance.

        Parameters
        ----------
        team_name : str
            Name of the team.
        output_file : str
            Path to save the report.
        """
        overlap_stats = self.calculate_overlap_statistics(team_name)
        snr_stats = self.analyze_team_snr(team_name)
        missing_stats = self.analyze_missing_detections(team_name)

        with open(output_file, 'w') as report:
            report.write(f"Detailed Report for Team: {team_name}\n")
            report.write("=" * 50 + "\n")
            report.write("Overlap Statistics:\n")
            for key, value in overlap_stats.items():
                report.write(f"{key}: {value}\n")
            report.write("\nSNR Statistics:\n")
            for key, value in snr_stats.items():
                report.write(f"{key}: {value}\n")
            report.write("\nMissing Detections:\n")
            report.write(f"Total Missing: {missing_stats['total_missing']}\n")
            report.write(f"Missing Indices: {missing_stats['missing_indices']}\n")
        print(f"Report saved to {output_file}")

    def ParamsposteriorVGB(self, nstd, name1, name2, Params_set_index, index_cat_1_2):
        """
        Generate and save posterior distribution plots for matched verification binaries (VGB).

        This method visualizes posterior distributions by comparing the parameter sets 
        between two teams or between a team and the reference VGB data.

        Parameters
        ----------
        nstd : int
            Number of standard deviations used for filtering the dataset (e.g., 1, 2, or 3).
        name1 : str
            Name of the first team (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        name2 : str
            Name of the second team or 'VGB' for reference data comparison.
        Params_set_index : int
            Index indicating which parameter set from `self.Params_sets` to use.
        index_cat_1_2 : int
            Index of the matched VGB pair in the posterior data.

        Returns
        -------
        None

        Workflow
        --------
        1. Retrieve the gravitational wave datasets (`gb1`, `gb2`) for the two teams.
        2. Load the corresponding posterior data file based on the parameter set and teams.
        3. Generate a unique save path for the plot.
        4. Visualize the posterior distributions using `plot_posteriors_VGB`.
        5. Print diagnostic information and open the saved plot directory in Nautilus.

        File Structure
        --------------
        Posterior data is loaded from the following path:
        `SrcFolder/FusionL3/{nstd}STD/{name1}_{name2}/Data/{save_string}.csv`

        The resulting plot is saved to:
        `SrcFolder/FusionL3/{nstd}STD/{name1}_{name2}/MatchPosteriors/{save_string}Nb_{index_cat_1_2}.png`

        Example
        -------
        >>> fusion_checker.ParamsposteriorVGB(2, 'APC', 'VGB', 0, 5)
        This will generate a posterior plot for the first parameter set with APC compared to VGB,
        considering the 2-STD filter and saving the plot for the 6th matched pair.

        """
        gb1 = self.nametogb(name1)
        gb2 = gb1 if name2 == 'VGB' else self.nametogb(name2)
        Name1, Name2 = self.nametoTeamname(name1), self.nametoTeamname(name2)
        cat1, cat2 = self.nametocat(name1), self.nametocat(name2)
        Params_set = self.Params_sets[Params_set_index]
        save_string = '_'.join([params[:3] for params in Params_set]) + '_' + Name1 + '_' + Name2

        srcload = os.path.join(
            self.src_folder, 'FusionL3', f'{nstd}STD', f'{name1}_{name2}', 'Data', f'{save_string}.csv'
        )
        df = pd.read_csv(srcload)
        Latexparams = self.Latex_params_sets[Params_set_index]

        print(f'Params set: {Latexparams}, Nstd = {nstd}, {Name1}_{Name2}, Index: {index_cat_1_2}')
        
        save_dir = os.path.join(self.src_folder, 'FusionL3', f'{nstd}STD', f'{name1}_{name2}', 'MatchPosteriors')
        os.makedirs(save_dir, exist_ok=True)

        savefigpos = os.path.join(save_dir, f'{save_string}Nb_{index_cat_1_2}.png')
        self.plot_posteriors_VGB(
            df['Index_cat_1'][index_cat_1_2], gb1, cat1, Name1,
            df['Index_cat_2'][index_cat_1_2], gb2, cat2, Name2, savefigpos
        )

        print(f'Matched Indices: {df["Index_cat_1"][index_cat_1_2]}, {df["Index_cat_2"][index_cat_1_2]}')
        print(f'nautilus {save_dir}')
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
               
    def compute_statistics(self, team_name, mode="worst", num_sources=20):
        """
        Compute overlap and scalar error statistics for a given team.

        Parameters
        ----------
        team_name : str
            Name of the team.
        mode : str, optional
            Either 'worst' or 'best' to select sources (default is 'worst').
        num_sources : int, optional
            Number of sources to analyze (default is 20).

        Returns
        -------
        dict
            A dictionary containing overlap and scalar error statistics.
        """
        print(f"Computing statistics for team: {team_name}")

        team_index = self._get_team_index(team_name)
        if team_index is None or team_index >= len(self.sangria.teams):
            return {}

        team_eval = OverlapEvaluator(team_name=team_swapping[team_name], workdir=self.workdir, submitted_noise=True)
        sub_cat = self.sangria.teams[team_index]['team'].sub_cat

        if isinstance(sub_cat, np.ndarray):
            sub_cat = pd.DataFrame(sub_cat)

        if sub_cat.empty or "Frequency" not in sub_cat.columns:
            print(f"Invalid or empty submission catalog for team {team_name}.")
            return {}

        source_idx = 0 if len(sub_cat) > 0 else None
        stats = team_eval.compute_statistics(sub_cat, mode=mode, source_idx=source_idx)

        return stats

    def generate_report(self, team_name, output_file):
        """
        Generate a detailed report for a team's VB evaluation.

        Parameters
        ----------
        team_name : str
            Name of the team.
        output_file : str
            Path to save the report.
        """
        
        print(f"Generating report for team: {team_name}")
        stats = self.compute_statistics(team_name)
        with open(output_file, 'w') as report:
            report.write(f"Report for {team_name}\n")
            report.write("=" * 40 + "\n")
            for key, value in stats.items():
                report.write(f"{key}: {value}\n")
        print(f"Report saved to {output_file}.")
        
    def _get_team_index(self, team_name):
        """
        Get the index of a team in the SangriaAnalysis teams list.

        Parameters
        ----------
        team_name : str
            Name of the team.

        Returns
        -------
        int
            Index of the team in the teams list.
        """
        for idx, team in enumerate(self.sangria.teams):
            if team['name'] == team_name:
                return idx
        raise ValueError(f"Team {team_name} not found.")        
        
        
    def list_missing_detections(self, team_name):
        """
        Identify missing detections for a given team.

        Parameters
        ----------
        team_name : str
            Name of the team.

        Returns
        -------
        list
            List of missing detection indices.
        """
        team = next(t for t in self.sangria.teams if t['name'] == team_name)
        missing = team['team'].get_missing(thresh=0.1)
        missing_indices = [m['index'] for m in missing]
        return missing_indices         
        

    def check_overlap_sub(self, team1, team2, threshold=0.9):
        """
        Check the overlap between two teams' submissions.

        Parameters
        ----------
        team1 : str
            Name of the first team.
        team2 : str
            Name of the second team.
        threshold : float, optional
            Overlap threshold (default is 0.9).

        Returns
        -------
        list
            List of overlapping sources.
        """
        eval1 = self.gb_eval[team1]
        eval2 = self.gb_eval[team2]
        return eval1.get_true_detection(thresh=threshold, injection=False), eval2.get_true_detection(thresh=threshold, injection=False)        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
                       
