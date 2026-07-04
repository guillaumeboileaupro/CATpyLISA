import os
import warnings
import pandas as pd
from GalacticBinaries.gbeval import GBEval
import numpy as np
from tqdm import tqdm
import matplotlib.pyplot as plt
from ldc.common.series import XYZ2AET
#import Fusion.FusionProcessor# import find_duplicates, check_overlap
import yaml

"""
CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")
"""

cmap = plt.get_cmap("tab10")
warnings.filterwarnings("ignore", category=UserWarning)
plt.rcParams.update({'font.size': 18})
plt.rcParams['text.latex.preamble'] = [r'\usepackage{calrsfs}']
plt.rcParams['text.usetex'] = True
plt.rcParams['figure.figsize'] = (20, 12)
plt.rcParams['tk.window_focus'] = False

class FusionVGBProcessor:
    def __init__(self, config): #workdir, src_folder, fusion_folder):
        """
        Initializes the FusionVGBProcessor with the working directories and common parameters.

        Parameters:
        - workdir (str): Path to the working directory.
        - src_folder (str): Path to the source folder for input data.
        - fusion_folder (str): Path to the folder where fusion results will be saved.
        """
    
        self.workdir = config.get('data_dir')
        self.src_folder = config.get('product_dir')
        self.fusion_folder = os.path.join(self.src_folder, 'Fusion')

        self.Nb_std = [5, 3, 2, 1]
        self.Params = ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']
        self.StringParams = [
            r'Frequency in Hz', r'${\cal A}$', r'$\dot{f}$ in Hz.s$^{-1}$',
            r'Ecliptic Latitude $\lambda$ in rad', r'Ecliptic Longitude $\beta$ in rad',
            r'$\iota$ in rad', r'Initial Phase $\phi_0$', r'Polarization $\Psi$'
        ]
        self.ShortStringParams = [r'f', r'${\cal A}$', r'$\dot{f}$', r'$\lambda$', r'$\beta$', r'$\iota$', r'$\phi_0$', r'$\Psi$']
        self.Colors = ['C0', 'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7']
        
        dfVGB = pd.read_csv(self.workdir+"/DATA_error_from_posterior/VGB_full.csv")
        #dfVGB['SNR'] = dfVGB['snr']
        dfVGB['snr'] = dfVGB['SNR']
        self.dfVGB = dfVGB
        
    def load_catalog(self, team_name, gbeval, filename):
        """
        Loads or generates a VGB catalog for the specified team.
        
        Parameters:
        - team_name (str): Name of the team (e.g., "APC", "USA").
        - gbeval (GBEval): GBEval object for accessing the team's data.
        - filename (str): Path to the CSV file for saving/loading the catalog.
        
        Returns:
        - DataFrame: The catalog loaded or generated.
        """
        catalog_path = os.path.join(self.workdir, filename)
        
        if os.path.exists(catalog_path):
            return pd.read_csv(catalog_path)
        else:
            catalog = self._generate_catalog(gbeval)
            pd.DataFrame(catalog).to_csv(catalog_path, index=False)
            return pd.DataFrame(catalog)

    def process_submission(self, folder,  gbeval, submission_name):
        """
        Processes a submission and generates its catalog.

        Parameters:
        - submission_name (str): Name of the submission to process.
        - gbeval (GBEval): Instance of GBEval for the submission.

        Returns:
        - pd.DataFrame: DataFrame representing the catalog for the submission.
        """
        catalog_file = os.path.join(folder, f"{submission_name.upper()}_full.csv")
        if os.path.exists(catalog_file):
            npz_file = pd.read_csv(catalog_file)
            freq = npz_file['Frequency']
            freq_err = npz_file['Error_Frequency']
            amp = npz_file['Amplitude']
            amp_err = npz_file['Error_Amplitude']
            fdot = npz_file['fdot']
            fdot_err = npz_file['Error_fdot']
            lat = npz_file['lat']
            lat_err = npz_file['Error_lat']
            lon = npz_file['lon']
            lon_err = npz_file['Error_lon']
            iota = npz_file['iota']
            iota_err = npz_file['Error_iota']
            phi = npz_file['phi']
            phi_err = npz_file['Error_phi']
            pol = npz_file['Pol']
            pol_err = npz_file['Error_Pol']
            if 'SNR' not in npz_file.keys():
                snr = gbeval.sub_cat['snr']
            else:
                snr = npz_file['SNR']
        else:
            freq = gbeval.sub_cat['Frequency']
            freq_err = gbeval.sub_cat['Frequency_error']
            amp = gbeval.sub_cat['Amplitude']
            amp_err = gbeval.sub_cat['Amplitude_error']
            fdot = gbeval.sub_cat['FrequencyDerivative']
            fdot_err = gbeval.sub_cat['FrequencyDerivative_error']
            lat = gbeval.sub_cat['EclipticLatitude']
            lat_err = gbeval.sub_cat['EclipticLatitude_error']
            lon = gbeval.sub_cat['EclipticLongitude']
            lon_err = gbeval.sub_cat['EclipticLongitude_error']
            iota = gbeval.sub_cat['Inclination']
            iota_err = gbeval.sub_cat['Inclination_error']
            phi = gbeval.sub_cat['InitialPhase']
            phi_err = gbeval.sub_cat['InitialPhase_error']
            pol = gbeval.sub_cat['Polarization']
            pol_err = gbeval.sub_cat['Polarization_error']
            snr = gbeval.sub_cat['snr']
        catalog = [{'Frequency': freq[i],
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
                    'SNR': snr[i],} for i in range(len(freq))]
        df_catalog = pd.DataFrame(catalog)
        if not os.path.exists(catalog_file) or not any("Shapiro" in key for key in npz_file.keys()):
            df_catalog.to_csv(catalog_file, index=False)
        return catalog
    
    def _generate_catalog(self, gbeval, team_name):
        """
        Generates a catalog from GBEval data, including errors and SNR.

        Parameters:
        - gbeval (GBEval): GBEval object for accessing the team's data.
        - team_name (str): Name of the team.

        Returns:
        - list: A list of dictionaries representing the catalog.
        """
        data = []
        for i in tqdm(range(len(gbeval.sub_cat)), desc=f"Processing {team_name}"):
            posterior = gbeval.get_pdf(i_sub=i)
            entry = {
                'Frequency': gbeval.sub_cat['Frequency'][i],
                'Amplitude': gbeval.sub_cat['Amplitude'][i],
                'fdot': gbeval.sub_cat['FrequencyDerivative'][i],
                'lon': gbeval.sub_cat['EclipticLongitude'][i],
                'lat': gbeval.sub_cat['EclipticLatitude'][i],
                'iota': gbeval.sub_cat['Inclination'][i],
                'phi': gbeval.sub_cat['InitialPhase'][i],
                'Pol': gbeval.sub_cat['Polarization'][i],
                'Error_Frequency': np.std(posterior['Frequency']),
                'Error_Amplitude': np.std(posterior['Amplitude']),
                'Error_fdot': np.std(posterior['FrequencyDerivative']),
                'Error_lon': np.std(posterior['EclipticLongitude']),
                'Error_lat': np.std(posterior['EclipticLatitude']),
                'Error_iota': np.std(posterior['Inclination']),
                'Error_phi': np.std(posterior['InitialPhase']),
                'Error_Pol': np.std(posterior['Polarization']),
                'SNR': gbeval.sub_cat['snr'][i]
            }
            data.append(entry)
        return data   

    def _format_catalog_vgb(self, npz_file_vgb):
        """
        Formats the VGB catalog into a structured DataFrame.

        Parameters:
        - npz_file_vgb (DataFrame): Raw VGB data.

        Returns:
        - DataFrame: Structured VGB catalog.
        """
        catalogue_vgb = [
            {
                'Frequency': npz_file_vgb['Frequency'][i],
                'Amplitude': npz_file_vgb['Amplitude'][i],
                'fdot': npz_file_vgb['fdot'][i],
                'lon': npz_file_vgb['lon'][i],
                'lat': npz_file_vgb['lat'][i],
                'iota': npz_file_vgb['iota'][i],
                'phi': npz_file_vgb['phi'][i],
                'Pol': npz_file_vgb['Pol'][i],
                'Error_Frequency': npz_file_vgb['Error_Frequency'][i],
                'Error_Amplitude': npz_file_vgb['Error_Amplitude'][i],
                'Error_fdot': npz_file_vgb['Error_fdot'][i],
                'Error_lon': npz_file_vgb['Error_lon'][i],
                'Error_lat': npz_file_vgb['Error_lat'][i],
                'Error_iota': npz_file_vgb['Error_iota'][i],
                'Error_phi': npz_file_vgb['Error_phi'][i],
                'Error_Pol': npz_file_vgb['Error_Pol'][i],
                'Name': npz_file_vgb['Name'][i],
                'Distance': npz_file_vgb['Distance'][i],
                'Error_Distance': npz_file_vgb['Error_Distance'][i],
                'Drift': npz_file_vgb['Drift'][i],
                'Mass1': npz_file_vgb['Mass1'][i],
                'Mass2': npz_file_vgb['Mass2'][i],
                'Error_Mass1': npz_file_vgb['Error_Mass1'][i],
                'Error_Mass2': npz_file_vgb['Error_Mass2'][i],
                'Glat': npz_file_vgb['Glat'][i],
                'Glon': npz_file_vgb['Glon'][i],
                'Period': npz_file_vgb['Period'][i],
                'MassChirp': npz_file_vgb['MassChirp'][i],
                'Error_MassChirp': npz_file_vgb['Error_MassChirp'][i],
                'SNR': npz_file_vgb['SNR'][i]
            }
            for i in range(npz_file_vgb.shape[0])
        ]
        return catalogue_vgb  
            
    def S2forVGB(self, index):
        """
        Extracts specific parameters for a given index from the VGB catalog.
        
        Parameters:
        - index (int): Index of the entry in the VGB DataFrame.
        
        Returns:
        - dict: Dictionary of parameters for the specified entry.
        """
        return {
            'Amplitude': self.dfVGB['Amplitude'][index],
            'EclipticLatitude': self.dfVGB['lat'][index],
            'EclipticLongitude': self.dfVGB['lon'][index],
            'Frequency': self.dfVGB['Frequency'][index],
            'FrequencyDerivative': self.dfVGB['fdot'][index],
            'Inclination': self.dfVGB['iota'][index],
            'InitialPhase': self.dfVGB['phi'][index],
            'Polarization': self.dfVGB['Pol'][index],
            'type': 'vgb',
            'snr': self.dfVGB['SNR'][index]
        }     

    def latex_from_parameter_name(self, params_string):
        """
        Converts a parameter name to its LaTeX representation.
        
        Parameters:
        - params_string (str): Name of the parameter.
        
        Returns:
        - str: LaTeX representation of the parameter.
        """
        ip = self.Params.index(params_string)
        return self.ShortStringParams[ip]
        
            
    def scale_params_error_rel(self, params):
        """
        Adjusts the axis scales for error plots based on parameter type.
        
        Parameters:
        - params (str): Name of the parameter.
        """
        if params in ['fdot', 'Frequency', 'Amplitude']:
            plt.xscale('log')
            plt.yscale('log')
        elif params in ['lat', 'lon', 'iota', 'phi', 'Pol']:
            plt.xscale('linear')
            plt.yscale('log')
        if params == 'Amplitude':
            plt.xlim((1e-26, 1e-19))  
                
    def scale_params(self, params):
        """
        Adjusts the axis scales for simple parameter plots.
        
        Parameters:
        - params (str): Name of the parameter.
        """
        if params in ['fdot', 'Frequency', 'Amplitude']:
            plt.xscale('log')
            plt.yscale('log')
        elif params in ['lat', 'lon', 'iota', 'phi', 'Pol']:
            plt.xscale('linear')
            plt.yscale('linear')
        if params == 'Amplitude':
            plt.xlim((1e-26, 1e-19))
            plt.ylim((1e-26, 1e-19))       

    def find_duplicates(self, lst):
        """
        Identifies duplicate values in a list and returns their indices.

        Parameters:
        - lst (list): A list of values to check for duplicates.

        Returns:
        - dict: A dictionary where each key is a duplicate value, 
                and the value is a list of indices where the duplicate occurs.
        """
        duplicates = {}
        for i, number in enumerate(lst):
            if lst.count(number) > 1:
                if number not in duplicates:
                    duplicates[number] = [i]
                else:
                    duplicates[number].append(i)
        return duplicates       

    def delatedmultiple(self, srcload, levelFusion):        
        """
        Cleans a catalog by removing duplicate entries based on overlap scores.

        Parameters:
        - srcload (str): Path to the CSV file containing the catalog.
        - levelFusion (str): Specifies the level of fusion ('1_2' or '12_3').

        Returns:
        - None. The cleaned catalog is saved to the same file.
        """
        Cat = pd.read_csv(srcload)
        if levelFusion == '1_2':
            Index = list(Cat['Index_cat_2'])        
            Overlap = list(Cat['Overlap_1_2'])
        elif levelFusion == '12_3':
            Index = list(Cat['Index_cat_3'])        
            Overlap = list(Cat['Overlap_12_3'])
        multiple = self.find_duplicates(Index)
        if not Index:
            print(f"No indices found in {srcload} for levelFusion {levelFusion}. Skipping deduplication.")
            return
        for i in tqdm(range(max(Index)), desc="Processing duplicates", unit="index"):
            if i in multiple:
                valeur = multiple[i]
                Overlap_Valeur = []
                for j in valeur:
                    Overlap_Valeur.append(Overlap[j])
                if levelFusion == '12_3' and max(Overlap_Valeur)==0: 
                    Overlap2 = list(Cat['Overlap_1_2'])
                    Overlap_Valeur2 = []
                    for j in valeur:
                        Overlap_Valeur2.append(Overlap2[j])
                    index_max_Overlap_Valeur = Overlap_Valeur2.index(max(Overlap_Valeur2))
                else:       
                    index_max_Overlap_Valeur = Overlap_Valeur.index(max(Overlap_Valeur))
                for j in valeur:
                    if j!= valeur[index_max_Overlap_Valeur]:
                        Cat = Cat.drop(j)   
        Cat.to_csv(srcload, index=False)    


    def make_plot_1_2(self, srcsave, catalogue_1, name_1, catalogue_2, name_2, catalogue_1_2, save_string, close=True):
        """
        Generates and saves various visualizations comparing two catalogs.

        Parameters:
        - srcsave (str): Directory where plots will be saved.
        - catalogue_1 (list): First catalog for comparison.
        - name_1 (str): Name of the first catalog.
        - catalogue_2 (list): Second catalog for comparison.
        - name_2 (str): Name of the second catalog.
        - catalogue_1_2 (DataFrame): Merged results of the two catalogs.
        - save_string (str): Identifier for saving the plots.

        Returns:
        - None.
        """
        df = pd.DataFrame(catalogue_1_2)
        
        if df.shape[1] < 4:
            print(f"No overlap between {name_1} and {name_2}. No plots generated.")
            return
                
        freq_1_2 = list(df['Frequency'])
        Amp_1_2 = list(df['Amplitude'])

        freq_1 = [entry['Frequency'] for entry in catalogue_1]
        Amp_1 = [entry['Amplitude'] for entry in catalogue_1]

        freq_2 = [entry['Frequency'] for entry in catalogue_2]
        Amp_2 = [entry['Amplitude'] for entry in catalogue_2]

        Index_1 = df['Index_cat_1']
        Index_2 = df['Index_cat_2']
        colors = df['Overlap_1_2']

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(freq_1, Amp_1, marker='.', color='r', label=f"{name_1} Nb: {len(freq_1)}")
        plt.scatter(freq_2, Amp_2, marker='.', color='b', label=f"{name_2} Nb: {len(freq_2)}")
        plt.scatter(freq_1_2, Amp_1_2, marker='x', color='g', label=f"{name_1} and {name_2} Nb: {len(freq_1_2)}")
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'Frequency [Hz]')
        plt.ylabel(r'${\cal A}$')
        plt.legend()
        plt.savefig(f"{srcsave}/Figure/{save_string}.png")
        if close: plt.close()

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(freq_1, Amp_1, marker='.', color='r', label=f"{name_1} Nb: {len(freq_1)}")
        plt.scatter(freq_2, Amp_2, marker='.', color='b', label=f"{name_2} Nb: {len(freq_2)}")
        if len(df) != 0:
            scatter = plt.scatter(df['Frequency'], df['Amplitude'], c=colors, cmap='viridis', alpha=0.7, vmin=0, vmax=1,label=f"{name_1} and {name_2} Nb: {len(freq_1_2)}")
            cbar = plt.colorbar(scatter)
            cbar.set_label(r'${\cal O}$('+name_1 +', '+name_2 +r')')
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'Frequency [Hz]')
        plt.ylabel(r'${\cal A}$')
        plt.legend()
        plt.savefig(f"{srcsave}/Overlap/Overlap_{save_string}.png")
        if close: plt.close()

        if len(df) != 0:
            fig, axs = plt.subplots(3, 3, figsize=(30, 20))
            plt.suptitle(f"{name_1} and {name_2} Nb: {len(freq_1_2)}", fontsize=20)
            for i in range(8):
                row, col = i // 3, i % 3
                params_1 = np.array([[entry[self.Params[i]] for entry in catalogue_1][j] for j in Index_1])
                Delta_params_1 = np.array([[entry[f'Error_{self.Params[i]}'] for entry in catalogue_1][j] for j in Index_1])
                params_2 = np.array([[entry[self.Params[i]] for entry in catalogue_2][j] for j in Index_2])
                Delta_params_2 = np.array([[entry[f'Error_{self.Params[i]}'] for entry in catalogue_2][j] for j in Index_2])
                if self.Params[i] == 'fdot':
                    axs[row, col].errorbar(abs(params_1), abs(params_2), xerr=Delta_params_1, yerr=Delta_params_2, fmt='.', color=self.Colors[i], markersize=2, capsize=3, label=self.StringParams[i])
                else:
                    axs[row, col].errorbar(params_1, params_2, xerr=Delta_params_1, yerr=Delta_params_2, fmt='.', color=self.Colors[i], markersize=2, capsize=3, label=self.StringParams[i])
                if self.Params[i] in ['fdot', 'Frequency', 'Amplitude']:
                    axs[row, col].set_xscale('log')
                    axs[row, col].set_yscale('log')
                elif self.Params[i] in ['lat', 'lon', 'iota', 'phi', 'Pol']:
                    axs[row, col].set_xscale('linear')
                    axs[row, col].set_yscale('linear')
                if self.Params[i] == 'Amplitude':
                    axs[row, col].set_xlim((1e-26, 1e-19))
                    axs[row, col].set_ylim((1e-26, 1e-19))
                axs[row, col].set_title(f'Parameters : {self.Params[i]}')
                axs[row, col].set_xlabel(self.StringParams[i] + f" {name_1}", fontsize=20)
                axs[row, col].set_ylabel(self.StringParams[i] + f" {name_2}", fontsize=20)
                axs[row, col].grid(True, which="both", ls="-")

            fig.delaxes(axs[2, 2])
            fig.legend(loc='lower right', fontsize=30)
            plt.tight_layout()
            plt.savefig(f"{srcsave}/VSparams/VSparams_{save_string}.png")
            if close: plt.close()

            fig, axs = plt.subplots(3, 3, figsize=(40, 20))
            plt.suptitle(f"{name_1} and {name_2} Nb: {len(freq_1_2)}", fontsize=20)
            for i in range(8):
                row, col = i // 3, i % 3
                params_1 = np.array([[entry[self.Params[i]] for entry in catalogue_1][j] for j in Index_1])
                params_2 = np.array([[entry[self.Params[i]] for entry in catalogue_2][j] for j in Index_2])
                if self.Params[i] == 'fdot':
                    sc = axs[row, col].scatter(abs(params_1), abs((params_1 - params_2) / params_1), c=colors, cmap='viridis', alpha=0.7,  vmin=0, vmax=1, label=self.StringParams[i])
                else:
                    sc = axs[row, col].scatter(params_1, abs((params_1 - params_2) / params_1), c=colors, cmap='viridis', alpha=0.7, label=self.StringParams[i])
                if self.Params[i] in ['fdot', 'Frequency', 'Amplitude']:
                    axs[row, col].set_xscale('log')
                    axs[row, col].set_yscale('log')
                elif self.Params[i] in ['lat', 'lon', 'iota', 'phi', 'Pol']:
                    axs[row, col].set_xscale('linear')
                    axs[row, col].set_yscale('log')
                if self.Params[i] == 'Amplitude':
                    axs[row, col].set_xlim((1e-26, 1e-19))
                axs[row, col].set_title(f'Parameters : {self.Params[i]}')
                axs[row, col].set_xlabel(self.StringParams[i], fontsize=20)
                axs[row, col].set_ylabel(r'Relative error ' + self.StringParams[i])
                axs[row, col].grid(True, which="both", ls="-")
            plt.tight_layout()
            cbar = fig.colorbar(sc, ax=axs[0:, :], location='right')
            cbar.set_label(r'${\cal O}$('+name_1 +', '+name_2 +r')')
            fig.delaxes(axs[2, 2])

            plt.savefig(f"{srcsave}/Error/Error_{save_string}.png")
            if close: plt.close()

    def check_overlap(self, interval1, interval2):
        """
        Checks if two intervals overlap based on their centers and errors.

        Parameters:
        - interval1 (tuple): Center and error of the first interval.
        - interval2 (tuple): Center and error of the second interval.

        Returns:
        - bool: True if the intervals overlap, False otherwise.
        """
        center1, error1 = interval1
        center2, error2 = interval2
        return ((center1 + error1) >= (center2 - error2)) and ((center2 + error2) >= (center1 - error1))

    def compare_catalogs_overlap(self, catalogue_1, name_1, gb1, catalogue_2, name_2, gb2, Params_set, Nb_std, save_name, segment_cat_1=None, thresh=0.1):
        """
        Compares two catalogs and identifies overlapping entries based on specified parameters.

        Parameters:
        - catalogue_1 (list): First catalog for comparison.
        - name_1 (str): Name of the first catalog.
        - gb1 (object): Metadata object for the first catalog.
        - catalogue_2 (list): Second catalog for comparison.
        - name_2 (str): Name of the second catalog.
        - gb2 (object): Metadata object for the second catalog.
        - Params_set (list): Parameters for comparison.
        - Nb_std (int): Number of standard deviations for overlap threshold.
        - save_name (str): Name of the directory to save the results.
        - segment_cat_1 (tuple, optional): Subset of indices for the first catalog.
        - thresh (float): Overlap threshold.

        Returns:
        - None. Results are saved to a CSV file.
        """
        if segment_cat_1 is None:
            min_segment_cat_1 = 0
            max_segment_cat_1 = len(catalogue_1)
        else:
            min_segment_cat_1 = segment_cat_1[0]
            max_segment_cat_1 = segment_cat_1[1]

        catalogue_1 = catalogue_1[min_segment_cat_1:max_segment_cat_1]

        if name_2 == 'Injection':
            injection = True
        else:
            injection = False
        if name_1 == 'Verification':
            Verification1 = True
        else:
            Verification1 = False
            
        if name_2 == 'Verification':
            Verification2 = True
        else:
            Verification2 = False  

        Overlap_1_2, Index_cat_1, Index_cat_2, catalogue_1_2 = [], [], [], []

        for i1, input_cat1 in enumerate(tqdm(catalogue_1, desc=f'Comparing {name_1} with {name_2}')):
            pGB1 = self.S2forVGB(i1) if Verification1 else dict(zip(gb1.sub_cat.dtype.names, gb1.sub_cat[i1]))
            A, E, T = XYZ2AET(*gb1.GB.get_fd_tdixyz(template=pGB1, oversample=2))

            list_2, Overlap2, Cat_1_2_k = [], [], []
            for i2, input_cat2 in enumerate(catalogue_2):
                conditions_met = all(
                    self.check_overlap(
                        [input_cat1[param], Nb_std * input_cat1[f'Error_{param}']],
                        [input_cat2[param], Nb_std * input_cat2[f'Error_{param}']]
                    )
                    for param in Params_set
                )
                if conditions_met:
                    list_2.append(i2)
                    Cat_1_2_k.append(input_cat2)

            for k in list_2:
                pGB2 = self.S2forVGB(k) if Verification2 else dict(zip(gb2.sub_cat.dtype.names, gb2.sub_cat[k]))
                olap = gb1.compute_overlap(pGB1, pGB2, A1=A, E1=E, oversample=2)
                Overlap2.append(olap)

            if Overlap2:
                max_overlap_index = Overlap2.index(max(Overlap2))
                max_overlap_value = max(Overlap2)
                if max_overlap_value >= thresh:
                    Overlap_1_2.append(max_overlap_value)
                    Index_cat_1.append(i1)
                    Index_cat_2.append(list_2[max_overlap_index])
                    catalogue_1_2.append(Cat_1_2_k[max_overlap_index])

        df = pd.DataFrame(catalogue_1_2)
        df['Overlap_1_2'] = Overlap_1_2
        df['Index_cat_1'] = Index_cat_1
        df['Index_cat_2'] = Index_cat_2
        output_path = os.path.join(self.fusion_folder, f"{Nb_std}STD", save_name, "Data", f"{'_'.join([param[:3] for param in Params_set])}_{name_1}_{name_2}.csv")
        os.makedirs(os.path.dirname(output_path), exist_ok=True)
        df.to_csv(output_path, index=False)
    
    def compare_catalogs_overlap_Only(self, catalogue_1, name_1, gb1, catalogue_2, name_2, gb2, Params_set, save_name, snrthresh=0, thresh=0.1):
    
        """
        Compares two catalogs, applying SNR and overlap thresholds.

        Parameters:
        - catalogue_1 (list): First catalog for comparison.
        - name_1 (str): Name of the first catalog.
        - gb1 (object): Metadata object for the first catalog.
        - catalogue_2 (list): Second catalog for comparison.
        - name_2 (str): Name of the second catalog.
        - gb2 (object): Metadata object for the second catalog.
        - Params_set (list): Parameters for comparison.
        - save_name (str): Directory to save the results.
        - snrthresh (float): Signal-to-noise ratio threshold.
        - thresh (float): Overlap threshold.

        Returns:
        - None. Saves the results as a CSV file.
        """
        delta_f = 1e-5
        if name_2 == 'Injection':
            injection = True
        else:
            injection = False
        if name_1 == 'Verification':
            Verification1 = True
        else:
            Verification1 = False
        if name_2 == 'Verification':
            Verification2 = True
        else:
            Verification2 = False  
        if snrthresh==0:
            Info_save=''
        else:
            Info_save='SNR_'

        Overlap_1_2 = []
        Index_cat_1, Index_cat_2 = [], []
        save_string = Info_save + '_'.join([params[:3] for params in Params_set]) + '_' + name_1 + '_' + name_2
        catalogue_1_2 = []
        for i1, input_cat1 in enumerate(tqdm(catalogue_1, desc=f'Comparing {name_1} with {name_2}')):
            pGB1 = self.S2forVGB(i1) if Verification1 else dict(zip(gb1.sub_cat.dtype.names, gb1.sub_cat[i1]))
            A, E, T = XYZ2AET(*gb1.GB.get_fd_tdixyz(template=pGB1, oversample=2))

            list_2, Overlap2, Cat_1_2_k = [], [], []
            for i2, input_cat2 in enumerate(catalogue_2):
                conditions_met = (input_cat1['SNR'] >= snrthresh) and (input_cat2['SNR'] >= snrthresh)
                if conditions_met:
                    for params in Params_set:
                        condition = self.check_overlap(
                            [input_cat1[params], delta_f],
                            [input_cat2[params], delta_f]
                        )
                        conditions_met = conditions_met and condition
                if conditions_met:
                    list_2.append(i2)
                    Cat_1_2_k.append(input_cat2)

            for k in list_2:
                pGB2 = self.S2forINJ(k) if injection else self.S2forVGB(k) if Verification2 else dict(zip(gb2.sub_cat.dtype.names, gb2.sub_cat[k]))
                olap = gb1.compute_overlap(pGB1, pGB2, A1=A, E1=E, oversample=2)
                Overlap2.append(olap)

            if Overlap2:
                max_overlap_index = Overlap2.index(max(Overlap2))
                max_overlap_value = max(Overlap2)
                if max_overlap_value >= thresh:
                    Overlap_1_2.append(max_overlap_value)
                    Index_cat_1.append(i1)
                    Index_cat_2.append(list_2[max_overlap_index])
                    catalogue_1_2.append(Cat_1_2_k[max_overlap_index])

        df = pd.DataFrame(catalogue_1_2)
        df['Overlap_1_2'] = Overlap_1_2
        df['Index_cat_1'] = Index_cat_1
        df['Index_cat_2'] = Index_cat_2

        output_path = os.path.join(self.fusion_folder, 'Only', save_name, 'Data', f'{save_string}.csv')
        os.makedirs(os.path.dirname(output_path), exist_ok=True)
        df.to_csv(output_path, index=False)    
            
    def generate_vgb_plots(self, Nb_binaries_vgb, Only_value_vgb, Only_value_vgb_SNR, X_tick, Max_candidate_vgb, Name_subplot_vgb, output_folder, close=True):
        """
        Generates and saves plots for VGB comparisons.

        Parameters:
        - Nb_binaries_vgb (np.ndarray): Number of binaries for each standard deviation and team.
        - Only_value_vgb (np.ndarray): Reference values for comparisons without SNR threshold.
        - Only_value_vgb_SNR (np.ndarray): Reference values for comparisons with SNR threshold.
        - X_tick (list): Labels for the x-axis.
        - Max_candidate_vgb (list): Maximum number of candidates for normalization.
        - Name_subplot_vgb (list): Titles for each subplot.
        - output_folder (str): Path to the folder where plots will be saved.

        Returns:
        - None.
        """        
        fig, axs = plt.subplots(len(Name_subplot_vgb), figsize=(15, 30))
        for i in range(len(Name_subplot_vgb)):
            for j in range(len(self.Nb_std)):
                axs[i].plot(X_tick, Nb_binaries_vgb[j, i], ls='--', marker='x', markersize=10, color=self.Colors[j], label=f'$N_\\sigma = {self.Nb_std[j]}$')
            axs[i].axhline(y=Only_value_vgb[i], color='black', linestyle='-.', label=r'$\Delta f = 1\times 10^{-5}$ Hz')
            axs[i].axhline(y=Only_value_vgb_SNR[i], color='purple', linestyle='-.', label=r'$\Delta f = 1\times 10^{-5}$ Hz and SNR$\geq 8$')
            axs[i].set_title(Name_subplot_vgb[i])
            axs[i].set_ylabel('Nb Candidate', fontsize=30)
            axs[i].grid(True, which="both", ls="-")
            axs[i].legend(fontsize=20)
        plt.tight_layout()
        plt.savefig(f"{output_folder}/Compile_vgb_Nb_candidate.png")
        if close: plt.close()

        fig, axs = plt.subplots(len(Name_subplot_vgb), 1, figsize=(20, 30))
        for i in range(len(Name_subplot_vgb)):
            for j in range(len(self.Nb_std)):
                axs[i].plot(X_tick, Nb_binaries_vgb[j, i] / Max_candidate_vgb[i] * 100, ls='--', marker='x', markersize=10, color=self.Colors[j], label=f'$N_\\sigma = {self.Nb_std[j]}$')
            axs[i].axhline(y=Only_value_vgb[i] / Max_candidate_vgb[i] * 100, color='black', linestyle='-.', label=r'$\Delta f = 1\times 10^{-5}$ Hz')
            axs[i].axhline(y=Only_value_vgb_SNR[i] / Max_candidate_vgb[i] * 100, color='purple', linestyle='-.', label=r'$\Delta f = 1\times 10^{-5}$ Hz and SNR$\geq 8$')
            axs[i].set_title(Name_subplot_vgb[i])
            axs[i].set_ylabel('Rate recovery in %', fontsize=30)
            axs[i].grid(True, which="both", ls="-")
            axs[i].legend(fontsize=20)
        plt.tight_layout()
        plt.savefig(f"{output_folder}/Compile_vgb_Relatif.png")
        if close: plt.close()        
            
