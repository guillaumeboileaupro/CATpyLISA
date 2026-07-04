import numpy as np
import pandas as pd
from GalacticBinaries.gbeval import GBEval
from scipy.stats import shapiro, normaltest, kstest
from tqdm.auto import tqdm
import matplotlib.pyplot as plt
import numpy.lib.recfunctions as recf
import h5py
import warnings
import os
import ast
from tqdm.auto import tqdm
import yaml

from iodata.loader import SangriaBridgeGB

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")
warnings.filterwarnings("ignore", category=UserWarning)

plt.rcParams.update({
    'font.size': 18,
    'text.usetex': True,
    'figure.figsize': (20, 12),
    'tk.window_focus': False
})
plt.rcParams['text.latex.preamble'] = [r'\usepackage{calrsfs}']
plt.ion()

cmap = plt.get_cmap("tab10")

team_swapping = {'apc-l2it' : 'APC',
                 'msfc-montana' : 'USA', 
                 'eth' : 'ETH', 
                 'erebor' : 'AEI', 
                 'Gee-moo' :'GEE'}

team_mapping = {'APC':'apc-l2it',
                'USA':'msfc-montana', 
                'ETH':'eth', 
                'AEI':'erebor', 
                'GEE':'Gee-moo'}
                                
class NormalTestProcessor:
    """
    A class to process and perform normality tests on posterior data
    for different teams using Shapiro-Wilk, Kolmogorov-Smirnov, 
    and Agostino-Pearson tests.
    """
    def __init__(self, workdir, src_folder, load_data_folder, load_GB= False):
        """
        Initialize the NormalTestProcessor with required paths and constants.

        Parameters:
        - workdir: str, working directory containing data files.
        - src_folder: str, folder to save plots and results.
        - load_data_folder: str, folder containing loaded posterior data.
        """
        self.workdir = workdir
        self.src_folder = src_folder
        self.load_data_folder = load_data_folder
        if load_GB:
            '''
            self.teams = ["apc-l2it"]#, "msfc-montana", "eth", "erebor", "Gee-moo"]
            self.gbs = {team: GBEval(team, workdir, submitted_noise=True) for team in self.teams}
            for team in self.teams:
                self.gbs[team].load_from_workspace()
                self.dfs = {team: self.load_submission_data(team) for team in self.teams}   
            self.dfINJ = pd.read_csv(os.path.join(self.load_data_folder, "INJ_full.csv"))
            '''
            self.teams=['apc-l2it']
            self.gbs = {team : GBEval(cat_bridge=SangriaBridgeGB(team=team, workdir=self.workdir),
                                      inj_bridge=SangriaBridgeGB(team='inj'), workdir=self.workdir) for team in self.teams}
            self.dfs = {team: self.load_submission_data(team) for team in self.teams}

        self.params = ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']
        self.string_params = [
            r'Frequency in Hz', r'${\cal A}$', r'$\dot{f}$ in Hz.s$^{-1}$',
            r'Ecliptic Latitude $\lambda$ in rad', r'Ecliptic Longitude $\beta$ in rad',
            r'$\iota$ in rad', r'Initial Phase $\phi_0$', r'Polarization $\Psi$'
        ]
        self.short_string_params = [r'f', r'${\cal A}$', r'$\dot{f}$', r'$\lambda$', r'$\beta$', r'$\iota$', r'$\phi_0$', r'$\Psi$']
        self.colors = ['C0', 'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7']
        self.params_full = ['Frequency', 'Amplitude', 'FrequencyDerivative', 'EclipticLatitude', 'EclipticLongitude', 'Inclination', 'InitialPhase', 'Polarization']
                    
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

        self.latex_Params_sets = [r'$[f, {\cal A}]$',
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
                      
        self.results = {}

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
            'Gee-moo': 'tab:purple'
        }
        return color_map.get(namesub, 'k') 

    def nametogb(self, name):
        """
        Retrieve the GBEval object or 'injection' corresponding to the given name.

        Parameters:
        - name: str, name of the dataset (e.g., 'APC', 'USA', 'ETH', 'AEI', 'INJ').

        Returns:
        - Corresponding GBEval object or 'injection'.
        """
        if name == 'INJ':
            return 'injection'
        else:
            return self.gbs[team_mapping[name]]
        


    def nametoTeamname(self, name):
        """
        Retrieve the team name or 'Injection' corresponding to the given name.

        Parameters:
        - name: str, name of the dataset (e.g., 'APC', 'USA', 'ETH', 'AEI', 'INJ').

        Returns:
        - Corresponding team name or 'Injection'.
        """
        if name == 'INJ':
            return 'injection'
        else:
            return self.gbs[team_mapping[name]].team
        


    def nametocat(self, name):
        """
        Retrieve the DataFrame corresponding to the given name.

        Parameters:
        - name: str, name of the dataset (e.g., 'APC', 'USA', 'ETH', 'AEI', 'INJ').

        Returns:
        - Corresponding DataFrame.
        """
        if name == 'INJ':
            return self.dfINJ
        else:
            return self.dfs[team_mapping[name]]

    def load_submission_data(self, team_name):
        """
        Load data for a specific team.

        Parameters:
        - team_name: str, name of the team (e.g., 'APC').

        Returns:
        - DataFrame: Loaded data.
        """
        file_path = os.path.join(self.load_data_folder, f"{team_swapping[team_name]}_full.csv")
        if os.path.exists(file_path):
            return pd.read_csv(file_path)
        else:
            raise FileNotFoundError(f"Data file for {team_swapping[team_name]} not found in {self.load_data_folder}.")

    def process_injection_data(self, gb_apc):
        """
        Process injection data for Maude.

        Parameters:
        - gb_apc: GBEval, evaluation object for APC.

        Returns:
        - DataFrame: Processed DataFrame containing injection data.
        """
        file_path = os.path.join(self.load_data_folder, "INJ_full.csv")

        if os.path.exists(file_path):
            npz_file_inj = pd.read_csv(file_path)
            freq_inj = npz_file_inj['Frequency']
            amp_inj = npz_file_inj['Amplitude']
            fdot_inj = npz_file_inj['fdot']
            lat_inj = npz_file_inj['lat']
            lon_inj = npz_file_inj['lon']
            iota_inj = npz_file_inj['iota']
            phi_inj = npz_file_inj['phi']
            pol_inj = npz_file_inj['Pol']

            if 'SNR' not in npz_file_inj.keys():
                snr_inj = gb_apc.inj_cat['snr']
            else:
                snr_inj = npz_file_inj['SNR']
        else:
            freq_inj = gb_apc.inj_cat['Frequency']
            amp_inj = gb_apc.inj_cat['Amplitude']
            fdot_inj = gb_apc.inj_cat['FrequencyDerivative']
            lat_inj = gb_apc.inj_cat['EclipticLatitude']
            lon_inj = gb_apc.inj_cat['EclipticLongitude']
            iota_inj = gb_apc.inj_cat['Inclination']
            phi_inj = gb_apc.inj_cat['InitialPhase']
            pol_inj = gb_apc.inj_cat['Polarization']
            snr_inj = gb_apc.inj_cat['snr']

        catalogue_inj = [
            {
                'Frequency': freq_inj[i],
                'Amplitude': amp_inj[i],
                'fdot': fdot_inj[i],
                'lon': lon_inj[i],
                'lat': lat_inj[i],
                'iota': iota_inj[i],
                'phi': phi_inj[i],
                'Pol': pol_inj[i],
                'Error_Frequency': 0 * freq_inj[i],
                'Error_Amplitude': 0 * amp_inj[i],
                'Error_fdot': 0 * fdot_inj[i],
                'Error_lon': 0 * lon_inj[i],
                'Error_lat': 0 * lat_inj[i],
                'Error_iota': 0 * iota_inj[i],
                'Error_phi': 0 * phi_inj[i],
                'Error_Pol': 0 * pol_inj[i],
                'SNR': snr_inj[i]
            }
            for i in range(len(freq_inj))
        ]

        df_inj = pd.DataFrame(catalogue_inj)
        output_path = os.path.join(self.workdir, "DATA_error_from_posterior", "INJ_full.csv")
        df_inj.to_csv(output_path, index=False)
        #print(f"Injection data saved to {output_path}")
        return df_inj

    def _create_aei_catalog(self, gb):
        """
        Create a catalog for the AEI submission.

        Parameters:
        - gb: GBEval, team-specific evaluation object.

        Returns:
        - DataFrame: Constructed AEI catalog.
        """
        gb.load_from_workspace()
        freq_err = np.zeros(len(gb.sub_cat))
        amp_err = np.zeros(len(gb.sub_cat))
        fdot_err = np.zeros(len(gb.sub_cat))
        lat_err = np.zeros(len(gb.sub_cat))
        lon_err = np.zeros(len(gb.sub_cat))
        iota_err = np.zeros(len(gb.sub_cat))
        phi_err = np.zeros(len(gb.sub_cat))
        pol_err = np.zeros(len(gb.sub_cat))

        submission_path = os.path.join(gb.teamdir, "team_erebor_LDC_submission_Sangria.h5")
        with h5py.File(submission_path, 'r') as f:
            samples_group = f['dgb']['samples']
            df = pd.DataFrame(samples_group[:])

        dnames = {
            3: 'Frequency',
            2: 'Amplitude',
            4: 'FrequencyDerivative',
            9: 'EclipticLongitude',
            6: 'InitialPhase',
            8: 'Polarization',
            10: 'EclipticLatitude',
            7: 'Inclination'
        }
        columns_to_keep = list(dnames.keys())

        for i_sub in tqdm(range(len(gb.sub_cat)), desc="Processing AEI subcategories"):
            df_filtered = df[df[0] - 1 == i_sub]
            cat = df_filtered.iloc[:, columns_to_keep].rename(columns=dnames)
            cat["InitialPhase"] *= -1.0
            ldc_chain = np.array(cat.to_records(index=False), dtype=list(dnames.values()))

            freq_err[i_sub] = np.std(ldc_chain['Frequency'])
            amp_err[i_sub] = np.std(ldc_chain['Amplitude'])
            fdot_err[i_sub] = np.std(ldc_chain['FrequencyDerivative'])
            lat_err[i_sub] = np.std(ldc_chain['EclipticLatitude'])
            lon_err[i_sub] = np.std(ldc_chain['EclipticLongitude'])
            iota_err[i_sub] = np.std(ldc_chain['Inclination'])
            phi_err[i_sub] = np.std(ldc_chain['InitialPhase'])
            pol_err[i_sub] = np.std(ldc_chain['Polarization'])

        catalog = [
            {
                'Frequency': gb.sub_cat['Frequency'][i],
                'Amplitude': gb.sub_cat['Amplitude'][i],
                'fdot': gb.sub_cat['FrequencyDerivative'][i],
                'lon': gb.sub_cat['EclipticLongitude'][i],
                'lat': gb.sub_cat['EclipticLatitude'][i],
                'iota': gb.sub_cat['Inclination'][i],
                'phi': gb.sub_cat['InitialPhase'][i],
                'Pol': gb.sub_cat['Polarization'][i],
                'Error_Frequency': freq_err[i],
                'Error_Amplitude': amp_err[i],
                'Error_fdot': fdot_err[i],
                'Error_lon': lon_err[i],
                'Error_lat': lat_err[i],
                'Error_iota': iota_err[i],
                'Error_phi': phi_err[i],
                'Error_Pol': pol_err[i],
                'SNR': gb.sub_cat['snr'][i],
            }
            for i in range(len(gb.sub_cat))
        ]

        df = pd.DataFrame(catalog)
        output_path = os.path.join(self.load_data_folder, "AEI_full.csv")
        df.to_csv(output_path, index=False)
        return df

    def _create_submission_catalog(self, gb):
        """
        Creates a structured submission catalog for a given team.

        This method checks if a CSV file exists for the team; if not, it uses `gb.sub_cat`.
        It ensures consistency in column names across different teams by mapping 
        variations to a standard format.

        Parameters:
        - gb: GBEval instance containing the team's data.

        Returns:
        - pd.DataFrame containing the structured submission catalog.
        """

        team_mapping = {'apc-l2it': 'APC', 'msfc-montana': 'USA', 'eth': 'ETH', 'erebor': 'AEI', 'Gee-moo': 'GEE'}
        team_short = team_mapping.get(gb.team, gb.team)

        csv_file = os.path.join(self.load_data_folder, f"{team_short}_full.csv")
        if os.path.exists(csv_file):
            df_team = pd.read_csv(csv_file)
        else:
            df_team = pd.DataFrame(gb.sub_cat)

        column_mapping = {
            'Frequency': ['Frequency', 'freq'],
            'Frequency_error': ['Error_Frequency', 'Frequency_error', 'freq_err', 'sigma_f'],
            'Amplitude': ['Amplitude', 'amp'],
            'Amplitude_error': ['Error_Amplitude', 'Amplitude_error', 'amp_err', 'sigma_ampl'],
            'FrequencyDerivative': ['fdot', 'FrequencyDerivative', 'frequency_dot'],
            'FrequencyDerivative_error': ['Error_fdot', 'FrequencyDerivative_error', 'sigma_fdot'],
            'EclipticLatitude': ['lat', 'EclipticLatitude', 'ecliptic_latitude'],
            'EclipticLatitude_error': ['Error_lat', 'EclipticLatitude_error', 'sigma_latitude'],
            'EclipticLongitude': ['lon', 'EclipticLongitude', 'ecliptic_longitude'],
            'EclipticLongitude_error': ['Error_lon', 'EclipticLongitude_error', 'sigma_longitude'],
            'Inclination': ['iota', 'Inclination', 'inclination'],
            'Inclination_error': ['Error_iota', 'Inclination_error', 'sigma_incl'],
            'InitialPhase': ['phi', 'InitialPhase'],
            'InitialPhase_error': ['Error_phi', 'InitialPhase_error'],
            'Polarization': ['Pol', 'Polarization'],
            'Polarization_error': ['Error_Pol', 'Polarization_error'],
            'SNR': ['SNR', 'snr']}

        def get_column(possible_names):
            for name in possible_names:
                if name in df_team.columns:
                    return df_team[name]
                elif name in gb.sub_cat.dtype.names:
                    return gb.sub_cat[name]
            return np.zeros(len(gb.sub_cat))

        freq = get_column(column_mapping['Frequency'])
        freq_err = get_column(column_mapping['Frequency_error'])
        amp = get_column(column_mapping['Amplitude'])
        amp_err = get_column(column_mapping['Amplitude_error'])
        fdot = get_column(column_mapping['FrequencyDerivative'])
        fdot_err = get_column(column_mapping['FrequencyDerivative_error'])
        lat = get_column(column_mapping['EclipticLatitude'])
        lat_err = get_column(column_mapping['EclipticLatitude_error'])
        lon = get_column(column_mapping['EclipticLongitude'])
        lon_err = get_column(column_mapping['EclipticLongitude_error'])
        iota = get_column(column_mapping['Inclination'])
        iota_err = get_column(column_mapping['Inclination_error'])
        phi = get_column(column_mapping['InitialPhase'])
        phi_err = get_column(column_mapping['InitialPhase_error'])
        pol = get_column(column_mapping['Polarization'])
        pol_err = get_column(column_mapping['Polarization_error'])
        snr = get_column(column_mapping['SNR'])

        catalog = [
            {
                'Frequency': freq[i],
                'Amplitude': amp[i],
                'fdot': fdot[i],
                'lon': lon[i],
                'lat': lat[i],
                'iota': iota[i],
                'phi': phi[i],
                'Pol': pol[i],
                'Error_Frequency': freq_err[i],
                'Error_Amplitude': amp_err[i],
                'Error_fdot': fdot_err[i],
                'Error_lon': lon_err[i],
                'Error_lat': lat_err[i],
                'Error_iota': iota_err[i],
                'Error_phi': phi_err[i],
                'Error_Pol': pol_err[i],
                'SNR': snr[i],
            }
            for i in range(len(freq))
        ]

        return pd.DataFrame(catalog)
    
    def _create_aei_catalog(self, gb):
        """
        Create a catalog for the AEI submission.

        Parameters:
        - gb: GBEval, team-specific evaluation object.

        Returns:
        - DataFrame: Constructed AEI catalog.
        """
        gb.load_from_workspace()

        data = {param: [] for param in self.params_full}
        for i in range(len(gb.sub_cat)):
            posterior = gb.get_pdf(i_sub=i)
            for param in self.params_full:
                data[param].append(np.mean(posterior[param]) if posterior is not None else None)
        return pd.DataFrame(data)


    def _compute_aei_posteriors(self, gb):
        """
        Extracts AEI posterior data and stores each posterior in a separate CSV file inside a hidden directory.

        Parameters:
        - gb: GBEval, the evaluation object for AEI team.
        """
        submission = os.path.join(gb.teamdir, "team_erebor_LDC_submission_Sangria.h5")
        hidden_output_folder = os.path.join(self.load_data_folder, ".AEI_posteriors")

        if not os.path.exists(hidden_output_folder):
            os.makedirs(hidden_output_folder, exist_ok=True)

        if not os.path.exists(submission):
            print(f"ERROR: HDF5 file {submission} not found")
            return

        with h5py.File(submission, 'r') as f:
            if 'dgb' not in f or 'samples' not in f['dgb']:
                print("ERROR: 'dgb/samples' dataset not found in HDF5 file")
                return

            samples_group = f['dgb']['samples']
            df = pd.DataFrame(samples_group[:])

            if df.empty:
                print("ERROR: DataFrame is empty. No posteriors found.")
                return

            print(f"DataFrame loaded, dimensions: {df.shape}")

            unique_indices = df.iloc[:, 0].unique()

            for index in tqdm(unique_indices, desc="Saving AEI Posteriors"):
                df_filtered = df[df.iloc[:, 0] == index]

                post_df = self._convert_to_dataframe(df_filtered)

                if post_df is None or post_df.empty:
                    print(f"Warning: Empty DataFrame for posterior {index}, skipping.")
                    continue

                file_path = os.path.join(hidden_output_folder, f"AEI_posterior_{int(index)}.csv")
                post_df.to_csv(file_path, index=False)

        print("AEI posterior CSV files generation completed.")



    def _convert_to_dataframe(self, df):
        """
        Convertit un ensemble de postérieurs en DataFrame pour l'enregistrement en CSV.

        Parameters:
        - df (pd.DataFrame): DataFrame contenant un ensemble de postérieurs.

        Returns:
        - pd.DataFrame: DataFrame contenant les paramètres du postérieur.
        """
        dnames = {
            3: 'Frequency',
            2: 'Amplitude',
            4: 'FrequencyDerivative',
            9: 'EclipticLongitude',
            6: 'InitialPhase',
            8: 'Polarization',
            10: 'EclipticLatitude',
            7: 'Inclination'
        }

        columns_to_keep = list(dnames.keys())

        post_df = df.iloc[:, columns_to_keep].rename(columns=dnames)
        post_df["InitialPhase"] *= -1. 

        return post_df

    def _load_aei_posterior_by_index(self, index, gb):
        """
        Loads a specific AEI posterior from its CSV file in the hidden directory.
        If the file doesn't exist, it triggers the CSV generation.

        Parameters:
        - index (int): The index of the required posterior.
        - gb: GBEval object for AEI.

        Returns:
        - pd.DataFrame: DataFrame containing the requested posterior data.
        """
        hidden_output_folder = os.path.join(self.load_data_folder, ".AEI_posteriors")

        if not os.path.exists(hidden_output_folder) or not os.listdir(hidden_output_folder):
            print("No CSV files found. Generating them now...")
            self._compute_aei_posteriors(gb)

        file_path = os.path.join(hidden_output_folder, f"AEI_posterior_{index}.csv")
        if not os.path.exists(file_path):
            raise FileNotFoundError(f"Posterior file {file_path} not found even after generation.")

        return pd.read_csv(file_path)


    def _posterior_aei(self, i_sub, df):
        """
        Extracts the AEI posterior data for a given index.

        Parameters:
        - i_sub (int): Index of the posterior to extract.
        - df (DataFrame): The full dataset of AEI posteriors.

        Returns:
        - numpy.ndarray: Structured array containing the extracted posterior data.
        """
        df_filtered = df[df[0] - 1 == i_sub]

        dnames = {
            3: 'Frequency',
            2: 'Amplitude',
            4: 'FrequencyDerivative',
            9: 'EclipticLongitude',
            6: 'InitialPhase',
            8: 'Polarization',
            10: 'EclipticLatitude',
            7: 'Inclination'
        }

        columns_to_keep = list(dnames.keys())
        cat = df_filtered.iloc[:, columns_to_keep].rename(columns=dnames)
        cat["InitialPhase"] *= -1.

        numpy_cat = cat.to_numpy()
        dtype = np.dtype([(param, '<f8') for param in dnames.values()])

        ldc_chain = np.empty(numpy_cat.shape[0], dtype=dtype)
        for j, col_name in enumerate(cat.columns):
            ldc_chain[col_name] = numpy_cat[:, j]

        if ldc_chain.size > 0:
            return ldc_chain


                    
    def plot_posteriors(self, gb_objects, i_inj, save_path=None, close=True):
        """
        Plot posterior distributions for multiple teams, including AEI.

        Parameters:
        - gb_objects: dict, mapping team names to their GBEval objects.
        - i_inj: int, index of the injection to plot.
        - save_path: str, optional path to save the plot.

        This method generates scatter plots comparing pairs of posterior parameters 
        across multiple teams. It handles the specific case of AEI by loading its 
        posterior data via `_load_aei_posteriors`. For other teams, posterior data 
        is loaded using the GBEval object.

        Returns:
        - None
        """
        for team, gb in gb_objects.items():
            if not gb.is_loaded():
                print(f"Loading workspace for {team}...")
                gb.load_from_workspace()

            if gb_objects["apc-l2it"].get_pdf(i_inj=i_inj) is None:
                print(f"No posterior data found for injection index {i_inj}")
                return
            truth = np.array([gb_objects["apc-l2it"].inj_cat[n][i_inj] for n in self.params_full])
            fig, axs = plt.subplots(2, 2, figsize=(16, 20))
            axs = axs.ravel()

            for j, (n1, n2) in enumerate([('Amplitude', 'Inclination'),
                                          ('EclipticLatitude', 'EclipticLongitude'),
                                          ('Frequency', 'FrequencyDerivative'),
                                          ('InitialPhase', 'Polarization')]):
                
                post_data = gb.get_pdf(i_inj=i_inj)
                if post_data is None:
                    continue

                if isinstance(post_data, pd.DataFrame):
                    if n1 not in post_data.columns or n2 not in post_data.columns:
                        continue
                    data_array = post_data[[n1, n2]].to_numpy()
                elif isinstance(post_data, np.ndarray):
                    if len(post_data.shape) < 2:
                        continue
                    data_array = post_data
                else:
                    continue 

                axs[j].scatter(data_array[:, 0], data_array[:, 1], alpha=0.5, label=team, color=self.colorsub(team))

                axs[j].set_title(f"{n1} vs {n2}")
                axs[j].legend()
                axs[j].set_xlabel(n1)
                axs[j].set_ylabel(n2)
                axs[j].grid(True)

            plt.tight_layout()
            
            plt.savefig(self.src_folder+f"/{team}_Cross_parameters.png")
            if close: plt.close()
        
    def shapiro_wilk(self, gb, params, index):
        """
        Perform the Shapiro-Wilk test for a set of parameters on a specific injection.

        Parameters:
        - gb: GBEval, the team-specific evaluator object.
        - params: list of str, parameter names to evaluate.
        - index: int, index of the injection.

        Returns:
        - tuple: (list of statistics, list of p-values)
        """
        posteriors = gb.get_pdf(i_sub=index)
        shap_stats, shap_pvalues = [], []
        for param in params:
            if posteriors is None or len(posteriors[param]) == 0:
                shap_stats.append(None)
                shap_pvalues.append(None)
            else:
                shap = shapiro(posteriors[param])
                shap_stats.append(shap.statistic)
                shap_pvalues.append(shap.pvalue)
        return shap_stats, shap_pvalues

    def shapiro_wilk_aei(self, posteriors):
        """
        Perform the Shapiro-Wilk test for AEI-specific data.

        Parameters:
        - posteriors: dict, posterior data for AEI.

        Returns:
        - tuple: (list of statistics, list of p-values)
        """
        shap_stats, shap_pvalues = [], []
        params = ['Frequency', 'Amplitude', 'FrequencyDerivative', 'EclipticLatitude', 
                  'EclipticLongitude', 'Inclination', 'InitialPhase', 'Polarization']
        for param in params:
            if posteriors is None or len(posteriors[param]) == 0:
                shap_stats.append(None)
                shap_pvalues.append(None)
            else:
                shap = shapiro(posteriors[param])
                shap_stats.append(shap.statistic)
                shap_pvalues.append(shap.pvalue)
        return shap_stats, shap_pvalues

    def agostino_pearson(self, gb, params, index):
        """
        Perform the Agostino-Pearson test for a set of parameters on a specific injection.

        Parameters:
        - gb: GBEval, the team-specific evaluator object.
        - params: list of str, parameter names to evaluate.
        - index: int, index of the injection.

        Returns:
        - tuple: (list of statistics, list of p-values)
        """
        posteriors = gb.get_pdf(i_sub=index)
        agos_stats, agos_pvalues = [], []
        for param in params:
            if posteriors is None or len(posteriors[param]) == 0:
                agos_stats.append(None)
                agos_pvalues.append(None)
            else:
                agos = normaltest(posteriors[param])
                agos_stats.append(agos.statistic)
                agos_pvalues.append(agos.pvalue)
        return agos_stats, agos_pvalues

    def agostino_pearson_aei(self, posteriors):
        """
        Perform the Agostino-Pearson test for AEI-specific data.

        Parameters:
        - posteriors: dict, posterior data for AEI.

        Returns:
        - tuple: (list of statistics, list of p-values)
        """
        agos_stats, agos_pvalues = [], []
        for param in self.params_full:
            if posteriors is None or len(posteriors[param]) == 0:
                agos_stats.append(None)
                agos_pvalues.append(None)
            else:
                agos = normaltest(posteriors[param])
                agos_stats.append(agos.statistic)
                agos_pvalues.append(agos.pvalue)
        return agos_stats, agos_pvalues
        
    def kolmogorov_smirnov(self, gb, params, index):
        """
        Perform the Kolmogorov-Smirnov test for a set of parameters on a specific injection.

        Parameters:
        - gb: GBEval, the team-specific evaluator object.
        - params: list of str, parameter names to evaluate.
        - index: int, index of the injection.

        Returns:
        - tuple: (list of statistics, list of p-values)
        """
        posteriors = gb.get_pdf(i_sub=index)
        kolmo_stats, kolmo_pvalues = [], []
        for param in params:
            if posteriors is None:
                kolmo_stats.append(None)
                kolmo_pvalues.append(None)
            else:
                kolmo = kstest(posteriors[param], 'norm')
                kolmo_stats.append(kolmo.statistic)
                kolmo_pvalues.append(kolmo.pvalue)
        return kolmo_stats, kolmo_pvalues

    def kolmogorov_smirnov_aei(self, posteriors):
        """
        Perform the Kolmogorov-Smirnov test for AEI-specific data.

        Parameters:
        - posteriors: dict, posterior data for AEI.

        Returns:
        - tuple: (list of statistics, list of p-values)
        """
        kolmo_stats, kolmo_pvalues = [], []
        for param in self.params_full:
            if posteriors is None or len(posteriors[param]) == 0:
                kolmo_stats.append(None)
                kolmo_pvalues.append(None)
            else:
                kolmo = kstest(posteriors[param], 'norm')
                kolmo_stats.append(kolmo.statistic)
                kolmo_pvalues.append(kolmo.pvalue)
        return kolmo_stats, kolmo_pvalues        

    def process_shapiro(self, gb, df, team_name):
        """
        Perform Shapiro-Wilk test for a submission and save results.

        Parameters:
        - gb: GBEval, evaluation object for the team.
        - df: DataFrame, data to process.
        - team_name: str, name of the team.

        Returns:
        - DataFrame: Updated DataFrame with Shapiro-Wilk statistics and p-values.
        """
        stats = {param: [] for param in self.params_full}
        pvalues = {param: [] for param in self.params_full}

        if team_name in ["AEI", "erebor"]:
            for i in tqdm(range(1, len(df) + 1), desc=f"Shapiro-Wilk test for {team_name}"):
                row = self._load_aei_posterior_by_index(i, gb)

                for param in self.params_full:
                    data = row[param]

                    if isinstance(data, (float, int)):
                        data = [data]

                    if not isinstance(data, list):
                        data = []

                    if len(data) == 0:
                        stats[param].append(None)
                        pvalues[param].append(None)
                    else:
                        test_result = shapiro(data)
                        stats[param].append(test_result.statistic)
                        pvalues[param].append(test_result.pvalue)
        else:
            for i in tqdm(range(len(df)), desc=f"Shapiro-Wilk test for {team_name}"):
                ldc_chain = gb.get_pdf(i_sub=i)

                for param in self.params_full:
                    if ldc_chain is None or ldc_chain[param].size == 0:
                        stats[param].append(None)
                        pvalues[param].append(None)
                    else:
                        test_result = shapiro(ldc_chain[param])
                        stats[param].append(test_result.statistic)
                        pvalues[param].append(test_result.pvalue)

        for param in self.params_full:
            df[f'Shapiro_stats_{param}'] = stats[param]
            df[f'Shapiro_pvalue_{param}'] = pvalues[param]

        return df
        
    def process_kolmogorov(self, gb, df, team_name):
        """
        Performs the Kolmogorov-Smirnov test for a submission and saves the results.

        Parameters:
        - gb: GBEval, evaluation object for the team.
        - df: DataFrame, data to process.
        - team_name: str, name of the team.

        Returns:
        - DataFrame: Updated DataFrame with Kolmogorov-Smirnov statistics and p-values.
        """
        stats = {param: [] for param in self.params_full}
        pvalues = {param: [] for param in self.params_full}

        if team_name in ["AEI", "erebor"]:
        
            for i in tqdm(range(1, len(df) + 1), desc=f"Kolmogorov-Smirnov test for {team_name}"):
                row = self._load_aei_posterior_by_index(i, gb)
                for param in self.params_full:
                    data = row[param]

                    if isinstance(data, (float, int)):
                        data = [data]

                    if not isinstance(data, list):
                        data = []

                    if len(data) == 0:
                        stats[param].append(None)
                        pvalues[param].append(None)
                    else:
                        test_result = kstest(data, 'norm')
                        stats[param].append(test_result.statistic)
                        pvalues[param].append(test_result.pvalue)
        else:
            for i in tqdm(range(len(df)), desc=f"Kolmogorov-Smirnov test for {team_name}"):
                ldc_chain = gb.get_pdf(i_sub=i)

                for param in self.params_full:
                    if ldc_chain is None or ldc_chain[param].size == 0:
                        stats[param].append(None)
                        pvalues[param].append(None)
                    else:
                        test_result = kstest(ldc_chain[param], 'norm')
                        stats[param].append(test_result.statistic)
                        pvalues[param].append(test_result.pvalue)

        for param in self.params_full:
            df[f'Kolmogorov_stats_{param}'] = stats[param]
            df[f'Kolmogorov_pvalue_{param}'] = pvalues[param]

        return df

              
    def process_agostino(self, gb, df, team_name):
        """
        Perform Agostino-Pearson test for a submission and save results.

        Parameters:
        - gb: GBEval, evaluation object for the team.
        - df: DataFrame, data to process.
        - team_name: str, name of the team.

        Returns:
        - DataFrame: Updated DataFrame with Agostino-Pearson statistics and p-values.
        """    
        stats = {param: [] for param in self.params_full}
        pvalues = {param: [] for param in self.params_full}

        if team_name in ["AEI", "erebor"]:
            for i in tqdm(range(1, len(df) + 1), desc=f"Agostino-Pearson test for {team_name}"):
                row = self._load_aei_posterior_by_index(i, gb)

                for param in self.params_full:
                    data = row[param]

                    if isinstance(data, (float, int)):
                        data = [data]

                    if not isinstance(data, list):
                        data = []

                    if len(data) == 0:
                        stats[param].append(None)
                        pvalues[param].append(None)
                    else:
                        test_result = normaltest(data)
                        stats[param].append(test_result.statistic)
                        pvalues[param].append(test_result.pvalue)
        else:
            for i in tqdm(range(len(df)), desc=f"Agostino-Pearson test for {team_name}"):
                ldc_chain = gb.get_pdf(i_sub=i)

                for param in self.params_full:
                    if ldc_chain is None or ldc_chain[param].size == 0:
                        stats[param].append(None)
                        pvalues[param].append(None)
                    else:
                        test_result = normaltest(ldc_chain[param])
                        stats[param].append(test_result.statistic)
                        pvalues[param].append(test_result.pvalue)

        for param in self.params_full:
            df[f'Agostino_stats_{param}'] = stats[param]
            df[f'Agostino_pvalue_{param}'] = pvalues[param]

        return df
 
    def process_submission(self, gb, team_name):
        """
        Process a single submission: load data, compute statistics, and save results.

        Parameters:
        - gb: GBEval, team-specific evaluation object.
        - team_name: str, name of the team.

        Returns:
        - DataFrame: Processed results with computed statistics.
        """
        print(f"Processing team: {team_name}")  
        
        try:
            df = self.load_submission_data(team_name)
            print(f"Loaded data type for {team_name}: {type(df)}") 
            
            output_path = os.path.join(self.workdir, f"{team_swapping[team_name]}_full.csv")
        except FileNotFoundError:
            print(f"Creating dataset for {team_name}")

            if team_name in ["AEI", "erebor"]:
                print(f"Calling _create_aei_catalog for {team_name}")
                df = self._create_aei_catalog(gb)
            else:
                df = self._create_submission_catalog(gb)
            
            print(f"Created dataset type: {type(df)}")
            output_path = os.path.join(self.workdir, "DATA_error_from_posterior", f"{team_swapping[team_name]}_full.csv")

        try:
            if not isinstance(df, pd.DataFrame):  
                raise TypeError(f"Expected DataFrame, but got {type(df)}")

            if not any("Shapiro" in col for col in df.columns):
                print(f"Computing Shapiro test for {team_name}")
                df = self.process_shapiro(gb, df, team_name)
                df.to_csv(output_path, index=False)

            if not any("Kolmogorov" in col for col in df.columns):
                print(f"Computing Kolmogorov test for {team_name}")
                df = self.process_kolmogorov(gb, df, team_name)
                df.to_csv(output_path, index=False)

            if not any("Agostino" in col for col in df.columns):
                print(f"Computing Agostino test for {team_name}")
                df = self.process_agostino(gb, df, team_name)
                df.to_csv(output_path, index=False)

            print(f"Processed results for {team_name} saved to {output_path}")

        except Exception as e:
            print(f"Error processing {team_name}: {e}, Type: {type(e)}")

        return df

        
    def data_set_stat(self, cat, index_cat, name):
        """
        Extract and organize statistical test results into a DataFrame.

        Parameters:
        - cat: DataFrame, dataset containing statistical test results.
        - index_cat: int, index of the dataset to extract statistics for.
        - name: str, name of the dataset or team.

        This method retrieves statistics and p-values for Shapiro-Wilk, Kolmogorov-Smirnov, 
        and Agostino-Pearson tests, and organizes them in a structured DataFrame.

        Returns:
        - DataFrame: A structured DataFrame with statistical test results.
        """
        shapiro_stats = [cat[f'Shapiro_stats_{key}'][index_cat] for key in self.params_full]
        kolmogorov_stats = [cat[f'Kolmogorov_stats_{key}'][index_cat] for key in self.params_full]
        agostino_stats = [cat[f'Agostino_stats_{key}'][index_cat] for key in self.params_full]

        shapiro_pvalue = [cat[f'Shapiro_pvalue_{key}'][index_cat] for key in self.params_full]
        kolmogorov_pvalue = [cat[f'Kolmogorov_pvalue_{key}'][index_cat] for key in self.params_full]
        agostino_pvalue = [cat[f'Agostino_pvalue_{key}'][index_cat] for key in self.params_full]

        data_set = {
            name: self.string_params,
            r'$W$': shapiro_stats,
            r'$D$': kolmogorov_stats,
            r'$K^2$': agostino_stats,
            r'$P$-value $W$': shapiro_pvalue,
            r'$P$-value $D$': kolmogorov_pvalue,
            r'$P$-value $K^2$': agostino_pvalue
        }

        return pd.DataFrame(data_set)  
        
    def posteriors(self, latex_params, index1, gb1, cat1, name1, index2, gb2, cat2, name2, savefolders=None, close=True):
        """
        Generate and save plots comparing posterior distributions for two datasets.

        Parameters:
        - latex_params: str, parameter set in LaTeX format for the title.
        - index1: int, index of the first dataset.
        - gb1: GBEval, evaluator for the first dataset.
        - cat1: DataFrame, data for the first dataset.
        - name1: str, name of the first dataset or team.
        - index2: int, index of the second dataset.
        - gb2: GBEval, evaluator for the second dataset.
        - cat2: DataFrame, data for the second dataset.
        - name2: str, name of the second dataset or team.
        - savefolders: str, optional folder to save the plot.

        This method compares posterior distributions between two datasets, including 
        the specific case where one dataset represents injection data. It generates 
        histograms, KDE plots, and tables summarizing statistical test results.

        Returns:
        - None
        """
        idx_params = self.latex_Params_sets.index(latex_params)
        injection = name2 == 'Injection'

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"{name1} Vs {name2} | Case: {latex_params}", fontsize=40)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]

            pdf1 = gb1.get_pdf(i_sub=index1)[self.params_full[i]]
            hist1 = ax.hist(pdf1, color=self.colorsub(name1), histtype='stepfilled',
                            alpha=0.3, density=True, bins=50, ec=self.colorsub(name1), label=f"{name1}: Nb {index1}")

            mean1, std1 = cat1[self.params[i]][index1], cat1[f"Error_{self.params[i]}"][index1]
            ax.axvline(mean1, color=self.colorsub(name1), linestyle='--', linewidth=2)
            ax.axvline(mean1 + std1, color=self.colorsub(name1), linestyle='-', linewidth=2)
            ax.axvline(mean1 - std1, color=self.colorsub(name1), linestyle='-', linewidth=2)
            ax.axvline(mean1 + 2 * std1, color=self.colorsub(name1), linestyle=':', linewidth=2)
            ax.axvline(mean1 - 2 * std1, color=self.colorsub(name1), linestyle=':', linewidth=2)
            ax.axvline(mean1 + 3 * std1, color=self.colorsub(name1), linestyle='-.', linewidth=2)
            ax.axvline(mean1 - 3 * std1, color=self.colorsub(name1), linestyle='-.', linewidth=2)
            ax.axvline(mean1 + 5 * std1, color=self.colorsub(name1), linestyle='-', linewidth=2)
            ax.axvline(mean1 - 5 * std1, color=self.colorsub(name1), linestyle='-', linewidth=2)

            df_set1 = self.data_set_stat(cat1, index1, name1)

            if not injection:
                pdf2 = gb2.get_pdf(i_sub=index2)[self.params_full[i]]
                hist2 = ax.hist(pdf2, color=self.colorsub(name2), histtype='stepfilled',
                                alpha=0.3, density=True, bins=50, ec=self.colorsub(name2), label=f"{name2}: Nb {index2}")

                mean2, std2 = cat2[self.params[i]][index2], cat2[f"Error_{self.params[i]}"][index2]
                ax.axvline(mean2, color=self.colorsub(name2), linestyle='--', linewidth=2)
                ax.axvline(mean2 + std2, color=self.colorsub(name2), linestyle='-', linewidth=2)
                ax.axvline(mean2 - std2, color=self.colorsub(name2), linestyle='-', linewidth=2)
                ax.axvline(mean2 + 2 * std2, color=self.colorsub(name2), linestyle=':', linewidth=2)
                ax.axvline(mean2 - 2 * std2, color=self.colorsub(name2), linestyle=':', linewidth=2)
                ax.axvline(mean2 + 3 * std2, color=self.colorsub(name2), linestyle='-.', linewidth=2)
                ax.axvline(mean2 - 3 * std2, color=self.colorsub(name2), linestyle='-.', linewidth=2)
                ax.axvline(mean2 + 5 * std2, color=self.colorsub(name2), linestyle='-', linewidth=2)
                ax.axvline(mean2 - 5 * std2, color=self.colorsub(name2), linestyle='-', linewidth=2)

                df_set2 = self.data_set_stat(cat2, index2, name2)

            if injection:
                mean2 = cat2[self.params[i]][index2]
                ax.axvline(mean2, color='black', linestyle='--', linewidth=2, label='Injected')

            ax.legend()
            ax.set_title(f"Parameters: {self.string_params[i]}")
            ax.set_xlabel(self.string_params[i], fontsize=20)
            ax.grid(True, which="both", ls="-")

            if self.params[i] in ['Frequency', 'Amplitude']:
                ax.set_xscale('log')
                ax.set_yscale('log')

            if not injection and max(hist1[0]) / max(hist2[0]) >= 5:
                ax.set_yscale('log')

        axs[2, 2].axis('tight')
        axs[2, 2].axis('off')

        if injection:
            table_set1 = axs[2, 2].table(cellText=df_set1.values, colLabels=df_set1.columns, loc='center')
            table_set1.auto_set_font_size(False)
            table_set1.set_fontsize(8)
            table_set1.auto_set_column_width(col=list(range(len(df_set1.columns))))
        else:
            table_set1 = axs[2, 2].table(cellText=df_set1.values, colLabels=df_set1.columns, loc='upper center')
            table_set2 = axs[2, 2].table(cellText=df_set2.values, colLabels=df_set2.columns, loc='lower center')
            for table in [table_set1, table_set2]:
                table.auto_set_font_size(False)
                table.set_fontsize(8)
                table.auto_set_column_width(col=list(range(len(df_set1.columns))))

        plt.tight_layout()
        save_path = savefolders or self.src_folder+ "/test.png"
        print(save_path)
        plt.savefig(save_path)
        if close: plt.close()           

    def traces(self, latex_params, index1, gb1, cat1, name1, index2, gb2, cat2, name2, savefolders=None, close=True):
        """
        Generate and save line plots comparing posterior distributions for two datasets.

        Parameters:
        - latex_params: str, parameter set in LaTeX format for the title.
        - index1: int, index of the first dataset.
        - gb1: GBEval, evaluator for the first dataset.
        - cat1: DataFrame, data for the first dataset.
        - name1: str, name of the first dataset or team.
        - index2: int, index of the second dataset.
        - gb2: GBEval, evaluator for the second dataset.
        - cat2: DataFrame, data for the second dataset.
        - name2: str, name of the second dataset or team.
        - savefolders: str, folder to save the plot.

        This method compares posterior traces between two datasets, including the 
        specific case where one dataset represents injection data. It generates 
        line plots and tables summarizing statistical test results.

        Returns:
        - None
        """
        idx_params = self.latex_Params_sets.index(latex_params)
        injection = name2 == 'Injection'

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"{name1} Vs {name2} | Case: {latex_params}", fontsize=40)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]

            pdf1 = gb1.get_pdf(i_sub=index1)[self.params_full[i]]
            ax.plot(pdf1, color=self.colorsub(name1), alpha=0.3, label=f"{name1}: Nb {index1}")

            mean1, std1 = cat1[self.params[i]][index1], cat1[f"Error_{self.params[i]}"][index1]
            ax.axhline(mean1, color=self.colorsub(name1), linestyle='--', linewidth=2)
            ax.axhline(mean1 + std1, color=self.colorsub(name1), linestyle='-', linewidth=2)
            ax.axhline(mean1 - std1, color=self.colorsub(name1), linestyle='-', linewidth=2)
            ax.axhline(mean1 + 2 * std1, color=self.colorsub(name1), linestyle=':', linewidth=2)
            ax.axhline(mean1 - 2 * std1, color=self.colorsub(name1), linestyle=':', linewidth=2)
            ax.axhline(mean1 + 3 * std1, color=self.colorsub(name1), linestyle='-.', linewidth=2)
            ax.axhline(mean1 - 3 * std1, color=self.colorsub(name1), linestyle='-.', linewidth=2)
            ax.axhline(mean1 + 5 * std1, color=self.colorsub(name1), linestyle='-', linewidth=2)
            ax.axhline(mean1 - 5 * std1, color=self.colorsub(name1), linestyle='-', linewidth=2)

            df_set1 = self.data_set_stat(cat1, index1, name1)

            if not injection:
                pdf2 = gb2.get_pdf(i_sub=index2)[self.params_full[i]]
                ax.plot(pdf2, color=self.colorsub(name2), alpha=0.3, label=f"{name2}: Nb {index2}")

                mean2, std2 = cat2[self.params[i]][index2], cat2[f"Error_{self.params[i]}"][index2]
                ax.axhline(mean2, color=self.colorsub(name2), linestyle='--', linewidth=2)
                ax.axhline(mean2 + std2, color=self.colorsub(name2), linestyle='-', linewidth=2)
                ax.axhline(mean2 - std2, color=self.colorsub(name2), linestyle='-', linewidth=2)
                ax.axhline(mean2 + 2 * std2, color=self.colorsub(name2), linestyle=':', linewidth=2)
                ax.axhline(mean2 - 2 * std2, color=self.colorsub(name2), linestyle=':', linewidth=2)
                ax.axhline(mean2 + 3 * std2, color=self.colorsub(name2), linestyle='-.', linewidth=2)
                ax.axhline(mean2 - 3 * std2, color=self.colorsub(name2), linestyle='-.', linewidth=2)
                ax.axhline(mean2 + 5 * std2, color=self.colorsub(name2), linestyle='-', linewidth=2)
                ax.axhline(mean2 - 5 * std2, color=self.colorsub(name2), linestyle='-', linewidth=2)

                df_set2 = self.data_set_stat(cat2, index2, name2)

            if injection:
                mean2 = cat2[self.params[i]][index2]
                ax.axhline(mean2, color='black', linestyle='--', linewidth=2, label='Injected')

            ax.legend()
            ax.set_title(f"Parameters: {self.string_params[i]}")
            ax.set_xlabel(self.string_params[i], fontsize=20)
            ax.grid(True, which="both", ls="-")

            if self.params[i] in ['Frequency', 'Amplitude']:
                                ax.set_yscale('log')
            elif self.params[i] in ['fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']:
                ax.set_xscale('linear')

        axs[2, 2].axis('tight')
        axs[2, 2].axis('off')

        if injection:
            table_set1 = axs[2, 2].table(cellText=df_set1.values, colLabels=df_set1.columns, loc='center')
            table_set1.auto_set_font_size(False)
            table_set1.set_fontsize(8)
            table_set1.auto_set_column_width(col=list(range(len(df_set1.columns))))
        else:
            table_set1 = axs[2, 2].table(cellText=df_set1.values, colLabels=df_set1.columns, loc='upper center')
            table_set2 = axs[2, 2].table(cellText=df_set2.values, colLabels=df_set2.columns, loc='lower center')
            for table in [table_set1, table_set2]:
                table.auto_set_font_size(False)
                table.set_fontsize(8)
                table.auto_set_column_width(col=list(range(len(df_set1.columns))))

        plt.tight_layout()
        save_path = savefolders or self.src_folder + "/trace_plot.png"
        plt.savefig(save_path)
        if close: plt.close()         
            
    def paramsposterior(self, nstd, name1, name2, params_set_index, index_cat_1_2):
        """
        Generate posterior parameters and save the corresponding plots.

        Parameters:
        - nstd: int
            Standard deviation level (1, 2, 3, or 5).
        - name1: str
            Name of the first submission ('APC', 'USA', 'ETH', or 'INJ').
        - name2: str
            Name of the second submission ('APC', 'USA', 'ETH', or 'INJ').
        - params_set_index: int
            Index of the parameter set (e.g., [0:r'$[f, {\cal A}]$', 1:r'$[f, {\cal A}, \dot{f}]$', ...]).
        - index_cat_1_2: int
            Index of the catalog to process.

        Returns:
        - None
        """
        print(name1)
        gb1 = self.nametogb(name1)
        gb2 = gb1 if name2 == 'INJ' else self.nametogb(name2)
        name1_team, name2_team = self.nametoTeamname(name1), self.nametoTeamname(name2)
        cat1, cat2 = self.nametocat(name1), self.nametocat(name2)

        params_set = self.Params_sets[params_set_index]
        save_string = '_'.join([param[:3] for param in params_set]) + '_' + name1_team + '_' + name2_team
        srcload = os.path.join(self.workdir, f"Figures/Fusion/{nstd}STD/{name1}_{name2}/Data/{save_string}.csv")
        df = pd.read_csv(srcload)
        latex_params = self.latex_Params_sets[params_set_index]

        print('Params set :', latex_params, ', Nstd = ', str(nstd), name1_team + '_' + name2_team, 'Index : ', index_cat_1_2)

        output_folder = os.path.join(self.workdir, f"Figures/Fusion/{nstd}STD/{name1}_{name2}/MatchPosteriors/")
        if not os.path.exists(output_folder):
            os.makedirs(output_folder)

        savefigpos = os.path.join(output_folder, f"{save_string}Nb_{index_cat_1_2}.png")
        self.posteriors(latex_params, df['Index_cat_1'][index_cat_1_2], gb1, cat1, name1_team, df['Index_cat_2'][index_cat_1_2], gb2, cat2, name2_team, savefigpos)

        print(df['Index_cat_1'][index_cat_1_2], df['Index_cat_2'][index_cat_1_2])
        print('nautilus ' + os.path.join(self.workdir, output_folder))

    def paramsposterior_withhtmlplot(self, name1, index1, name2, index2):
        """
        Generate posterior parameters with HTML plot.

        Parameters:
        - name1: str
            Name of the first submission ('APC', 'USA', or 'ETH').
        - index1: int
            Index of the first submission.
        - name2: str
            Name of the second submission ('APC', 'USA', or 'ETH').
        - index2: int
            Index of the second submission.

        Returns:
        - None
        """
        gb1 = self.nametogb(name1)
        gb2 = self.nametogb(name2)
        name1_team, name2_team = self.nametoTeamname(name1), self.nametoTeamname(name2)
        cat1, cat2 = self.nametocat(name1), self.nametocat(name2)
        latex_params = self.latex_Params_sets[0]

        print(f"{name1_team}_{name2_team}, Index 1: {index1}, Index 2: {index2}")

        output_folder = os.path.join(self.src_folder, "Check_posterior")
        if not os.path.exists(output_folder):
            os.makedirs(output_folder)

        savefigpos = os.path.join(output_folder, f"Posterior_{name1_team}_{index1}_{name2_team}_{index2}.png")
        self.posteriors(latex_params, index1, gb1, cat1, name1_team, index2, gb2, cat2, name2_team, savefigpos)

        print(f"nautilus {output_folder}")

    def params_trace(self, nstd, name1, name2, params_set_index, index_cat_1_2):
        """
        Generate trace parameters and save the corresponding plots.

        Parameters:
        - nstd: int
            Standard deviation level (1, 2, 3, or 5).
        - name1: str
            Name of the first submission ('APC', 'USA', 'ETH', or 'INJ').
        - name2: str
            Name of the second submission ('APC', 'USA', 'ETH', or 'INJ').
        - params_set_index: int
            Index of the parameter set (e.g., [0:r'$[f, {\cal A}]$', 1:r'$[f, {\cal A}, \dot{f}]$', ...]).
        - index_cat_1_2: int
            Index of the catalog to process.

        Returns:
        - None
        """
        gb1 = self.nametogb(name1)
        gb2 = gb1 if name2 == 'INJ' else self.nametogb(name2)
        name1_team, name2_team = self.nametoTeamname(name1), self.nametoTeamname(name2)
        cat1, cat2 = self.nametocat(name1), self.nametocat(name2)
        params_set = self.Params_sets[params_set_index]

        save_string = '_'.join([param[:3] for param in params_set]) + '_' + name1_team + '_' + name2_team
        srcload = os.path.join(self.workdir, f"Figures/Fusion/{nstd}STD/{name1}_{name2}/Data/{save_string}.csv")
        df = pd.read_csv(srcload)
        latex_params = self.latex_Params_sets[params_set_index]

        print(f"Params set: {latex_params}, Nstd = {nstd}, {name1_team}_{name2_team}, Index: {index_cat_1_2}")

        output_folder = os.path.join(self.workdir, f"Figures/Fusion/{nstd}STD/{name1}_{name2}/MatchTraces/")
        if not os.path.exists(output_folder):
            os.makedirs(output_folder)

        savefigpos = os.path.join(output_folder, f"{save_string}Nb_{index_cat_1_2}.png")
        self.traces(latex_params, df['Index_cat_1'][index_cat_1_2], gb1, cat1, name1_team,
                    df['Index_cat_2'][index_cat_1_2], gb2, cat2, name2_team, savefigpos)

        print(df['Index_cat_1'][index_cat_1_2], df['Index_cat_2'][index_cat_1_2])
        print(f"nautilus {os.path.join(self.workdir, output_folder)}")
        
    def params_trace_withhtmlplot(self, name1, index1, name2, index2):
        """
        Generate trace parameters and save the corresponding plots with HTML format.

        Parameters:
        - name1: str
            Name of the first submission ('APC', 'USA', or 'ETH').
        - index1: int
            Index of the first submission.
        - name2: str
            Name of the second submission ('APC', 'USA', or 'ETH').
        - index2: int
            Index of the second submission.

        Returns:
        - None
        """
        gb1 = self.nametogb(name1)
        gb2 = self.nametogb(name2)
        name1_team, name2_team = self.nametoTeamname(name1), self.nametoTeamname(name2)
        cat1, cat2 = self.nametocat(name1), self.nametocat(name2)
        latex_params = self.latex_Params_sets[0]

        print(f"{name1_team}_{name2_team}, Index 1: {index1}, Index 2: {index2}")

        output_folder = os.path.join(self.src_folder, "Check_Trace")
        if not os.path.exists(output_folder):
            os.makedirs(output_folder)

        savefigpos = os.path.join(output_folder, f"Trace_{name1_team}_{index1}_{name2_team}_{index2}.png")
        self.traces(latex_params, index1, gb1, cat1, name1_team, index2, gb2, cat2, name2_team, savefigpos)

        print(f"nautilus {output_folder}")

    def plot_mean_over_std(self, gb, dataframe, save_folder, close=True):
        """
        Generate scatter plots for parameters and their mean over standard deviation for a single submission.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        color = self.colorsub(gb.team)

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Mean over standard deviation {gb.team}", fontsize=30)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            ax.scatter(dataframe[self.params[i]], abs(dataframe[self.params[i]] / dataframe[f'Error_{self.params[i]}']), color=color, marker='x')
            ax.set_title(f"Parameters : {self.short_string_params[i]}")
            ax.set_xlabel(f"Parameters : {self.short_string_params[i]}", fontsize=20)
            ax.set_ylabel(r"$\left|\frac{\mu}{\sigma}\right|$", fontsize=20)
            ax.grid(True, which="both", ls="-")
            ax.set_yscale('log')
            if self.params[i] in ['Frequency', 'Amplitude', 'fdot']:
                ax.set_xscale('log')

        plt.tight_layout()
        fig.delaxes(axs[2, 2])
        fig.legend(loc='lower right', fontsize=30)

        save_path = os.path.join(save_folder, f"Mu_sigma_{gb.team}.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()
        
    def plot_shapiro_test(self, gb, stats, pvalues, save_folder, close=True):
        """
        Generate Shapiro-Wilk test plots for a single submission.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - stats: list, Shapiro-Wilk statistics for the submission.
        - pvalues: list, p-values for the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        color = self.colorsub(gb.team)

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Shapiro-Wilk test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            ax.scatter(stats[i], pvalues[i], color=color, marker='x')
            ax.set_title(f"Parameters : {self.short_string_params[i]}")
            ax.set_xlabel(r"Shapiro-Wilk statistic test $W$", fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color='black', linestyle='--')
            ax.grid(True, which="both", ls="-")
            ax.set_yscale('log')
            ax.set_xlim((0.93, 1.01))

        plt.tight_layout()
        axs[0, 0].axhline(y=0.05, color='black', linestyle='--', label=r"$p$ value = $0.05$")
        fig.delaxes(axs[2, 2])
        fig.legend(loc='lower right', fontsize=30)

        save_path = os.path.join(save_folder, f"Shapiro_{gb.team}.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()

    def plot_shapiro_with_snr(self, gb, stats, pvalues, snr, save_folder, close=True):
        """
        Generate Shapiro-Wilk test plots with SNR color coding for a single submission.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - stats: list, Shapiro-Wilk statistics for the submission.
        - pvalues: list, p-values for the submission.
        - snr: list, Signal-to-Noise Ratio (SNR) for the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Shapiro-Wilk test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            sc = ax.scatter(stats[i], pvalues[i], c=np.log10(snr), cmap='plasma', alpha=0.7)
            ax.set_title(f"Parameters : {self.short_string_params[i]}")
            ax.set_xlabel(r"Shapiro-Wilk statistic test $W$", fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color='black', linestyle='--')
            ax.grid(True, which="both", ls="-")
            ax.set_yscale('log')
            ax.set_xlim((0.93, 1.01))

        plt.tight_layout()
        axs[0, 0].axhline(y=0.05, color='black', linestyle='--', label=r"$p$ value = $0.05$")
        cbar = fig.colorbar(sc, ax=axs[:, :], location='right')
        cbar.set_label(r"$\log_{10}$SNR")
        fig.delaxes(axs[2, 2])
        fig.legend(loc='lower right', fontsize=30)

        save_path = os.path.join(save_folder, f"Shapiro_{gb.team}_SNR.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()
        
    def plot_shapiro_above_threshold(self, gb, dataframe, save_folder, close=True):
        """
        Generate Shapiro-Wilk test plots for values above a p-value threshold.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - np.ndarray: The count of candidates with p-values above the threshold for each parameter.
        """
        stats = [dataframe[f"Shapiro_stats_{param}"].to_numpy() for param in self.params_full]
        pvalues = [dataframe[f"Shapiro_pvalue_{param}"].to_numpy() for param in self.params_full]
        color = self.colorsub(gb.team)

        nb_shap = np.zeros((8))

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Shapiro-Wilk test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            valid_indices = pvalues[i] >= 0.05
            ax.scatter(stats[i][valid_indices], pvalues[i][valid_indices], color=color, marker='x')
            ax.set_title(f"Parameters : {self.short_string_params[i]} - nb: {sum(valid_indices)}")
            ax.set_xlabel(r"Shapiro-Wilk statistic test $W$", fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color='black', linestyle='--')
            ax.grid(True, which="both", ls="-")
            ax.set_yscale('log')
            nb_shap[i] = sum(valid_indices)

        plt.tight_layout()
        axs[0, 0].axhline(y=0.05, color='black', linestyle='--', label=r"$p$ value = $0.05$")
        fig.delaxes(axs[2, 2])
        fig.legend(loc='lower right', fontsize=30)

        save_path = os.path.join(save_folder, f"Shapiro_Up005_{gb.team}.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()

        return nb_shap       

    def plot_shapiro_above_threshold_with_snr(self, gb, dataframe, save_folder, close=True):
        """
        Generate Shapiro-Wilk test plots with SNR color coding for values above a p-value threshold.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Shapiro_stats_{param}"].to_numpy() for param in self.params_full]
        pvalues = [dataframe[f"Shapiro_pvalue_{param}"].to_numpy() for param in self.params_full]
        snr = dataframe["SNR"].to_numpy()

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Shapiro-Wilk test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            valid_indices = pvalues[i] >= 0.05
            sc = ax.scatter(
                stats[i][valid_indices],
                pvalues[i][valid_indices],
                c=np.log10(snr[valid_indices]),
                cmap="plasma",
                alpha=0.7
            )
            ax.set_title(f"Parameters : {self.short_string_params[i]}")
            ax.set_xlabel(r"Shapiro-Wilk statistic test $W$", fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color="black", linestyle="--")
            ax.grid(True, which="both", ls="-")
            ax.set_yscale("log")

        plt.tight_layout()
        axs[0, 0].axhline(y=0.05, color="black", linestyle="--", label=r"$p$ value = $0.05$")
        cbar = fig.colorbar(sc, ax=axs[:, :], location="right")
        cbar.set_label(r"$\log_{10}$SNR")
        fig.delaxes(axs[2, 2])
        fig.legend(loc="lower right", fontsize=30)

        save_path = os.path.join(save_folder, f"Shapiro_Up005_{gb.team}_SNR.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()
            
    def plot_shapiro_params_above_threshold(self, gb, dataframe, save_folder, close=True):
        """
        Generate Shapiro-Wilk test plots for parameters above a p-value threshold.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        pvalues = [dataframe[f"Shapiro_pvalue_{param}"].to_numpy() for param in self.params_full]
        color = self.colorsub(gb.team)

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Shapiro-Wilk test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            valid_indices = pvalues[i] >= 0.05
            if self.params[i] in ["Frequency", "Amplitude", "fdot"]:
                ax.scatter(
                    abs(dataframe[self.params[i]][valid_indices]),
                    pvalues[i][valid_indices],
                    color=color,
                    marker="x",
                )
                ax.set_xscale("log")
            else:
                ax.scatter(
                    dataframe[self.params[i]][valid_indices],
                    pvalues[i][valid_indices],
                    color=color,
                    marker="x",
                )
            ax.set_title(f"Parameters : {self.short_string_params[i]} - nb: {sum(valid_indices)}")
            ax.set_xlabel(self.short_string_params[i], fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color="black", linestyle="--")
            ax.grid(True, which="both", ls="-")
            ax.set_yscale("log")

        plt.tight_layout()
        axs[0, 0].axhline(y=0.05, color="black", linestyle="--", label=r"$p$ value = $0.05$")
        fig.delaxes(axs[2, 2])
        fig.legend(loc="lower right", fontsize=30)

        save_path = os.path.join(save_folder, f"Shapiro_Up005_params_{gb.team}.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()      
        
    def plot_kolmogorov_smirnov(self, gb, dataframe, save_folder, close=True):
        """
        Generate Kolmogorov-Smirnov test plots for a single submission.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Kolmogorov_stats_{param}"].to_numpy() for param in self.params_full]
        pvalues = [dataframe[f"Kolmogorov_pvalue_{param}"].to_numpy() for param in self.params_full]
        color = self.colorsub(gb.team)

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Kolmogorov-Smirnov test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            valid_indices = ~np.isnan(stats[i])
            ax.scatter(
                stats[i][valid_indices],
                pvalues[i][valid_indices],
                color=color,
                marker="x"
            )
            ax.set_title(f"Parameters : {self.short_string_params[i]}")
            ax.set_xlabel(r"Kolmogorov-Smirnov statistic test $D$", fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color="black", linestyle="--")
            ax.grid(True, which="both", ls="-")

            if np.max(pvalues[i][valid_indices]) > 0:
                ax.set_yscale("log")
            else:
                ax.set_yscale("linear")

        plt.tight_layout()
        axs[0, 0].axvline(x=0.05, color="black", linestyle="--", label=r"$p$ value = $0.05$")
        fig.delaxes(axs[2, 2])
        fig.legend(loc="lower right", fontsize=30)

        save_path = os.path.join(save_folder, f"Kolmogorov_{gb.team}.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()               
        
    def plot_kolmogorov_above_threshold(self, gb, dataframe, save_folder, close=True):
        """
        Generate Kolmogorov-Smirnov test plots for values above a p-value threshold.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - np.ndarray: Array containing the number of candidates above the threshold for each parameter.
        """
        stats = [dataframe[f"Kolmogorov_stats_{param}"].to_numpy() for param in self.params_full]
        pvalues = [dataframe[f"Kolmogorov_pvalue_{param}"].to_numpy() for param in self.params_full]
        color = self.colorsub(gb.team)

        nb_kolmo = np.zeros(8)

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Kolmogorov-Smirnov test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            valid_indices = pvalues[i] >= 0.05
            ax.scatter(
                stats[i][valid_indices],
                pvalues[i][valid_indices],
                color=color,
                marker="x"
            )
            ax.set_title(f"Parameters : {self.short_string_params[i]} - nb: {sum(valid_indices)}")
            ax.set_xlabel(r"Kolmogorov-Smirnov statistic test $D$", fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color="black", linestyle="--")
            ax.grid(True, which="both", ls="-")
            ax.set_yscale("log")
            nb_kolmo[i] = sum(valid_indices)

        plt.tight_layout()
        axs[0, 0].axhline(y=0.05, color="black", linestyle="--", label=r"$p$ value = $0.05$")
        fig.delaxes(axs[2, 2])
        fig.legend(loc="lower right", fontsize=30)

        save_path = os.path.join(save_folder, f"Kolmogorov_Up005_{gb.team}.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()

        return nb_kolmo        
   
    def plot_kolmogorov_with_snr(self, gb, dataframe, save_folder, close=True):
        """
        Generate Kolmogorov-Smirnov test plots for a single submission with SNR coloring.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Kolmogorov_stats_{param}"].to_numpy() for param in self.params_full]
        pvalues = [dataframe[f"Kolmogorov_pvalue_{param}"].to_numpy() for param in self.params_full]
        snr = np.log10(dataframe["SNR"].to_numpy())

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Kolmogorov-Smirnov test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]

            mask = ~np.isnan(stats[i])
            sc = ax.scatter(
                stats[i][mask],
                pvalues[i][mask],
                c=snr[mask],
                cmap="plasma",
                alpha=0.7
            )

            ax.set_title(f"Parameters : {self.short_string_params[i]}")
            ax.set_xlabel(r"Kolmogorov-Smirnov statistic test $D$", fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color="black", linestyle="--")
            ax.grid(True, which="both", ls="-")

            if max(pvalues[i][mask]) <= 0:
                ax.set_yscale("linear")
            else:
                ax.set_yscale("log")

        axs[0, 0].axhline(y=0.05, color="black", linestyle="--", label=r"$p$ value = $0.05$")
        cbar = fig.colorbar(sc, ax=axs[:, :], location="right")
        cbar.set_label(r"$\log_{10}$SNR")
        fig.delaxes(axs[2, 2])
        fig.legend(loc="lower right", fontsize=30)

        save_path = os.path.join(save_folder, f"Kolmogorov_{gb.team}_SNR.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()        
    
    def plot_kolmogorov_params_above_threshold(self, gb, dataframe, save_folder, close=True):
        """
        Generate Kolmogorov-Smirnov test plots for parameters above a p-value threshold.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        pvalues = [dataframe[f"Kolmogorov_pvalue_{param}"].to_numpy() for param in self.params_full]
        stats = [dataframe[f"Kolmogorov_stats_{param}"].to_numpy() for param in self.params_full]
        color = self.colorsub(gb.team)

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Kolmogorov-Smirnov test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            valid_indices = pvalues[i] >= 0.05
            if self.params[i] in ["Frequency", "Amplitude", "fdot"]:
                ax.scatter(
                    abs(stats[i][valid_indices]),
                    pvalues[i][valid_indices],
                    color=color,
                    marker="x"
                )
                ax.set_xscale("log")
            else:
                ax.scatter(
                    stats[i][valid_indices],
                    pvalues[i][valid_indices],
                    color=color,
                    marker="x"
                )
            ax.set_title(f"Parameters : {self.short_string_params[i]} - nb: {sum(valid_indices)}")
            ax.set_xlabel(self.short_string_params[i], fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color="black", linestyle="--")
            ax.grid(True, which="both", ls="-")
            ax.set_yscale("log")

        plt.tight_layout()
        axs[0, 0].axhline(y=0.05, color="black", linestyle="--", label=r"$p$ value = $0.05$")
        fig.delaxes(axs[2, 2])
        fig.legend(loc="lower right", fontsize=30)

        save_path = os.path.join(save_folder, f"Kolmogorov_Up005_params_{gb.team}.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()        
        
            
    def plot_agostino_pearson(self, gb, dataframe, save_folder, close=True):
        """
        Generate Agostino-Pearson test plots for a single submission.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Agostino_stats_{param}"].to_numpy() for param in self.params_full]
        pvalues = [dataframe[f"Agostino_pvalue_{param}"].to_numpy() for param in self.params_full]
        color = self.colorsub(gb.team)

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Agostino-Pearson test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            ax.scatter(
                stats[i],
                pvalues[i],
                color=color,
                marker="x"
            )
            ax.set_title(f"Parameters : {self.short_string_params[i]}")
            ax.set_xlabel(r"Agostino-Pearson statistic test $K^2$", fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color="black", linestyle="--")
            ax.grid(True, which="both", ls="-")
            ax.set_yscale("log")
            ax.set_xscale("log")

        plt.tight_layout()
        axs[0, 0].axhline(y=0.05, color="black", linestyle="--", label=r"$p$ value = $0.05$")
        fig.delaxes(axs[2, 2])
        fig.legend(loc="lower right", fontsize=30)

        save_path = os.path.join(save_folder, f"Agostino_{gb.team}.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()        
        
    def plot_agostino_pvalues(self, gb, dataframe, save_folder, close=True):
        """
        Generate Agostino-Pearson test plots for a single submission.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Agostino_stats_{param}"].to_numpy() for param in self.params_full]
        pvalues = [dataframe[f"Agostino_pvalue_{param}"].to_numpy() for param in self.params_full]
        color = self.colorsub(gb.team)
        nb_agostino = np.zeros((8))

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Agostino-Pearson test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            ax.scatter(
                stats[i][pvalues[i] >= 0.05],
                pvalues[i][pvalues[i] >= 0.05],
                color=color,
                marker="x"
            )
            nb_agostino[i] = sum(pvalues[i] >= 0.05)
            ax.set_title(f"Parameters : {self.short_string_params[i]} nb : {int(nb_agostino[i])}")
            ax.set_xlabel(r"Agostino-Pearson statistic test $K^2$", fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color="black", linestyle="--")
            ax.grid(True, which="both", ls="-")
            ax.set_yscale("log")

        plt.tight_layout()
        axs[0, 0].axhline(y=0.05, color="black", linestyle="--", label=r"$p$ value = $0.05$")
        fig.delaxes(axs[2, 2])
        fig.legend(loc="lower right", fontsize=30)

        save_path = os.path.join(save_folder, f"Agostino_Up005_{gb.team}.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()
     
    def plot_agostino_with_params(self, gb, dataframe, save_folder, close=True):
        """
        Generate Agostino-Pearson test plots for a single submission with specific parameters.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Agostino_stats_{param}"].to_numpy() for param in self.params_full]
        pvalues = [dataframe[f"Agostino_pvalue_{param}"].to_numpy() for param in self.params_full]
        color = self.colorsub(gb.team)

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Agostino-Pearson test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]

            if self.params[i] in ["Frequency", "Amplitude", "fdot"]:
                ax.scatter(
                    abs(dataframe[self.params[i]][pvalues[i] >= 0.05]),
                    pvalues[i][pvalues[i] >= 0.05],
                    color=color,
                    marker="x"
                )
                ax.set_xscale("log")
            else:
                ax.scatter(
                    dataframe[self.params[i]][pvalues[i] >= 0.05],
                    pvalues[i][pvalues[i] >= 0.05],
                    color=color,
                    marker="x"
                )

            ax.set_title(
                f"Parameters : {self.short_string_params[i]} nb : {int(sum(pvalues[i] >= 0.05))}"
            )
            ax.set_xlabel(self.short_string_params[i], fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color="black", linestyle="--")
            ax.grid(True, which="both", ls="-")
            ax.set_yscale("log")

        plt.tight_layout()
        axs[0, 0].axhline(y=0.05, color="black", linestyle="--", label=r"$p$ value = $0.05$")
        fig.delaxes(axs[2, 2])
        fig.legend(loc="lower right", fontsize=30)

        save_path = os.path.join(save_folder, f"Agostino_Up005_params_{gb.team}.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()        
        
    def plot_agostino_snr(self, gb, dataframe, save_folder, close=True):
        """
        Generate Agostino-Pearson test plots for a single submission with SNR coloring.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Agostino_stats_{param}"].to_numpy() for param in self.params_full]
        pvalues = [dataframe[f"Agostino_pvalue_{param}"].to_numpy() for param in self.params_full]
        snr = np.log10(dataframe["SNR"].to_numpy())

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Agostino-Pearson test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            sc = ax.scatter(
                stats[i],
                pvalues[i],
                c=snr,
                cmap="plasma",
                alpha=0.7
            )
            ax.set_title(f"Parameters : {self.short_string_params[i]}")
            ax.set_xlabel(r"Agostino-Pearson statistic test $K^2$", fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color="black", linestyle="--")
            ax.grid(True, which="both", ls="-")
            ax.set_yscale("log")
            ax.set_xscale("log")

        axs[0, 0].axhline(y=0.05, color="black", linestyle="--", label=r"$p$ value = $0.05$")
        cbar = fig.colorbar(sc, ax=axs[:, :], location="right")
        cbar.set_label(r"$\log_{10} SNR$")

        fig.delaxes(axs[2, 2])
        fig.legend(loc="lower right", fontsize=30)

        save_path = os.path.join(save_folder, f"Agostino_{gb.team}_SNR.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()        
            
    def plot_agostino_with_snr(self, gb, dataframe, save_folder, close=True):
        """
        Generate Agostino-Pearson test plots for a single submission with SNR coloring.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Agostino_stats_{param}"].to_numpy() for param in self.params_full]
        pvalues = [dataframe[f"Agostino_pvalue_{param}"].to_numpy() for param in self.params_full]
        snr = np.log10(dataframe["SNR"].to_numpy())
        nb_agostino = np.zeros(8)

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"Agostino-Pearson test {gb.team}", fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            mask = pvalues[i] >= 0.05
            sc = ax.scatter(
                stats[i][mask],
                pvalues[i][mask],
                c=snr[mask],
                cmap="plasma",
                alpha=0.7
            )
            ax.set_title(f"Parameters : {self.short_string_params[i]} nb: {sum(mask)}")
            ax.set_xlabel(r"Agostino-Pearson statistic test $K^2$", fontsize=20)
            ax.set_ylabel(r"$p$ value", fontsize=20)
            ax.axhline(y=0.05, color="black", linestyle="--")
            ax.grid(True, which="both", ls="-")
            ax.set_yscale("log")
            nb_agostino[i] = sum(mask)

        axs[0, 0].axhline(y=0.05, color="black", linestyle="--", label=r"$p$ value = $0.05$")
        cbar = fig.colorbar(sc, ax=axs[:, :], location="right")
        cbar.set_label(r"$\log_{10}$SNR")
        fig.delaxes(axs[2, 2])
        fig.legend(loc="lower right", fontsize=30)

        save_path = os.path.join(save_folder, f"Agostino_Up005_{gb.team}_SNR.png")
        os.makedirs(os.path.dirname(save_path), exist_ok=True)
        plt.savefig(save_path)
        if close: plt.close()

        return nb_agostino        
                  
