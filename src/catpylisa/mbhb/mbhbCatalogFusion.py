import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from tqdm import tqdm
from .mbhbeval import MBHBEval
from .mbhb_catalog_handler import MBHBCatalogHandler
from ldc.common.series import XYZ2AET
import os
import yaml 
import warnings
import logging
logging.getLogger("matplotlib").setLevel(logging.ERROR)

from ..config import legacy_config_file
CONFIG_FILE = str(legacy_config_file())  # same file as before the src/ move: <project root>/config.yaml
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

warnings.filterwarnings("ignore", category=UserWarning)

class MBHBCatalogProcessor:
    """
    A class for processing and analyzing Massive Black Hole Binary (MBHB) catalogs.

    Attributes:
    ----------
    workdir : str
        Directory where processing takes place.
    savedata : str
        Path where processed data will be saved.
    src_folder : str
        Folder containing source data.
    fusion_folder : str
        Folder where fused data will be stored.
    params : list of str
        List of parameter names for analysis.
    string_params : list of str
        Display-friendly parameter names with units.
    colors : list of str
        Colors used for plotting.
    """
    def __init__(self, workdir, close = True, savefig = True):
        """
        Initializes the MBHBCatalogProcessor with directory and configuration settings.

        Parameters:
        ----------
        workdir : str
            Working directory for processing.
        src_folder : str
            Source folder for input data.
        fusion_folder : str
            Destination folder for fused data.
        """
        self.workdir = workdir
        self.close = close
        self.savefig = savefig
        self.params = ['Deltat', 'dist', 'beta', 'lambda', 'inc', 'm1', 'm2', 'phi', 'psi', 'chi1', 'chi2']
        self.string_params = [
            r'$\Delta_t$ in s', r'Distance in Mpc', r'Ecliptic Latitude $\beta$ in rad',
            r'Ecliptic Longitude $\lambda$ in rad', r'$\iota$ in rad', r'$M_1$ in $M_{\odot}$',
            r'$M_2$ in $M_{\odot}$', r'Initial Phase $\phi$', r'Polarization $\psi$',
            r'Spin 1 $\chi_1$ in rad', r'Spin 2 $\chi_2$ in rad'
        ]
        self.colors = ['C0', 'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8', 'C9', 'navy']
        src_inj = os.path.join(self.workdir, "DATA_error_from_posterior", "INJ_MBHB.csv")
        if os.path.exists(src_inj): 
            self.dfINJ = pd.read_csv(os.path.join(self.workdir, "DATA_error_from_posterior", "INJ_MBHB.csv"))
        else:
            mbhb_apc = MBHBEval('apc-l2it', self.workdir+"/apc-l2it/APC_L2IT_noise_MBHBs/Noise_MBHBs/", submitted_noise=True)
            mbhb_apc.load_from_workspace()
            self.dfINJ = self.process_single_mbhb(mbhb_apc, "APC")
            

    @staticmethod
    def scale_param_error(params):
        """
        Sets the scale for parameter error plots to linear x-axis and logarithmic y-axis.

        Parameters:
        ----------
        params : list
            Parameters to be plotted.
        """    
        plt.xscale('linear')
        plt.yscale('log')

    @staticmethod
    def scale_params(params):
        """
        Adjusts the scale for parameter plots based on parameter types.

        Parameters:
        ----------
        params : list
            List of parameters to determine the scale.
        """
        if params in []:
            plt.xscale('log')
            plt.yscale('log')
        else:
            plt.xscale('linear')
            plt.yscale('linear')

    @staticmethod
    def check_overlap(interval1, interval2):
        """
        Checks if two intervals overlap.

        Parameters:
        ----------
        interval1 : tuple
            (Center, Error) for the first interval.
        interval2 : tuple
            (Center, Error) for the second interval.

        Returns:
        -------
        bool
            True if intervals overlap, False otherwise.
        """
        center1, error1 = interval1
        center2, error2 = interval2
        return ((center1 + error1) >= (center2 - error2)) and ((center2 + error2) >= (center1 - error1))

    @staticmethod
    def find_duplicates(lst):
        """
        Identifies duplicate elements in a list.

        Parameters:
        ----------
        lst : list
            List to check for duplicates.

        Returns:
        -------
        dict
            Dictionary where keys are duplicate elements and values are their indices.
        """
        duplicates = {}
        for i, number in enumerate(lst):
            if lst.count(number) > 1:
                if number not in duplicates:
                    duplicates[number] = [i]
                else:
                    duplicates[number].append(i)
        return duplicates

    @staticmethod
    def chirp_mass(M1, M2):
        """
        Calculates the chirp mass of a binary system.

        Parameters:
        ----------
        M1 : float
            Mass of the first object (in solar masses).
        M2 : float
            Mass of the second object (in solar masses).

        Returns:
        -------
        float
            Chirp mass.
        """
        return (M1 * M2)**(3/5) / (M1 + M2)**(1/5)

    @staticmethod
    def combine_errors(std1, std2):
        """
        Combines errors from two standard deviations using the root mean square method.

        Parameters:
        ----------
        std1 : float
            First standard deviation.
        std2 : float
            Second standard deviation.

        Returns:
        -------
        float
            Combined standard deviation.
        """
        return np.sqrt(std1**2 + std2**2) / np.sqrt(2)

    @staticmethod
    def upper_limit(mean1, std1, mean2, std2):
        """
        Calculates the upper limit between two distributions.

        Parameters:
        ----------
        mean1, mean2 : float
            Means of the distributions.
        std1, std2 : float
            Standard deviations of the distributions.

        Returns:
        -------
        float
            Upper limit value.
        """
        return max(mean1 + std1, mean2 + std2)

    @staticmethod
    def lower_limit(mean1, std1, mean2, std2):
        """
        Calculates the lower limit between two distributions.

        Parameters:
        ----------
        mean1, mean2 : float
            Means of the distributions.
        std1, std2 : float
            Standard deviations of the distributions.

        Returns:
        -------
        float
            Lower limit value.
        """
        return min(mean1 - std1, mean2 - std2)

    def process_mean_std_catalog(self, input_cat1, input_cat2, injection=False):
        """
        Combines two catalogs by calculating the mean and standard deviation for each parameter.

        Parameters:
        ----------
        input_cat1 : dict
            First catalog as a dictionary.
        input_cat2 : dict
            Second catalog as a dictionary.
        injection : bool, optional
            Whether the catalog involves injection data (default is False).

        Returns:
        -------
        dict
            Combined catalog with means and standard deviations for parameters.
        """
        if injection:
            snr = input_cat1['SNR']
        else:
            snr = np.mean([input_cat1['SNR'], input_cat2['SNR']])

        combined_catalog = {'Deltat': np.mean([input_cat1['Deltat'], input_cat2['Deltat']]),
                            'dist': np.mean([input_cat1['dist'], input_cat2['dist']]),
                            'inc': np.mean([input_cat1['inc'], input_cat2['inc']]),
                            'beta': np.mean([input_cat1['beta'], input_cat2['beta']]),
                            'lambda': np.mean([input_cat1['lambda'], input_cat2['lambda']]),
                            'phi': np.mean([input_cat1['phi'], input_cat2['phi']]),
                            'psi': np.mean([input_cat1['psi'], input_cat2['psi']]),
                            'm1': np.mean([input_cat1['m1'], input_cat2['m1']]),
                            'm2': np.mean([input_cat1['m2'], input_cat2['m2']]),
                            'chi1': np.mean([input_cat1['chi1'], input_cat2['chi1']]),
                            'chi2': np.mean([input_cat1['chi2'], input_cat2['chi2']]),
                            'Error_Deltat': self.combine_errors(input_cat1['Error_Deltat'], input_cat2['Error_Deltat']),
                            'Error_dist': self.combine_errors(input_cat1['Error_dist'], input_cat2['Error_dist']),
                            'Error_inc': self.combine_errors(input_cat1['Error_inc'], input_cat2['Error_inc']),
                            'Error_beta': self.combine_errors(input_cat1['Error_beta'], input_cat2['Error_beta']),
                            'Error_lambda': self.combine_errors(input_cat1['Error_lambda'], input_cat2['Error_lambda']),
                            'Error_phi': self.combine_errors(input_cat1['Error_phi'], input_cat2['Error_phi']),
                            'Error_psi': self.combine_errors(input_cat1['Error_psi'], input_cat2['Error_psi']),
                            'Error_m1': self.combine_errors(input_cat1['Error_m1'], input_cat2['Error_m1']),
                            'Error_m2': self.combine_errors(input_cat1['Error_m2'], input_cat2['Error_m2']),
                            'Error_chi1': self.combine_errors(input_cat1['Error_chi1'], input_cat2['Error_chi1']),
                            'Error_chi2': self.combine_errors(input_cat1['Error_chi2'], input_cat2['Error_chi2']),}

        return combined_catalog

    def get_error_value(self, df, std_name, alt_name):
        """
        Return the appropriate error array from the catalog fields.
    
        Parameters
        ----------
        df : recarray or DataFrame
            Catalog containing the parameter errors.
        std_name : str
            Field name in old-style catalogs.
        alt_name : str
            Field name in new-style catalogs.
    
        Returns
        -------
        array
            The selected error array.
        """
        if std_name in df.dtype.names:
            return df[std_name]
        return df[alt_name]

    def process_single_mbhb(self, mbhb, name):
        """
        Processes and returns a single MBHB catalog as a list of dictionaries.

        Parameters:
        ----------
        savedata : str
            Path where the processed MBHB file will be saved.
        mbhb : object
            MBHB instance containing the dataset.
        name : str
            Name of the MBHB dataset (e.g., "APC", "USA").

        Returns:
        --------
        catalogue : list of dict
            Processed MBHB catalog.
        """
        output_dir = os.path.join(self.workdir, "DATA_error_from_posterior")
        os.makedirs(output_dir, exist_ok=True)

        Cat = mbhb.sub_cat
        df = mbhb.sub_cat_df

        file_path = os.path.join(output_dir, f"{name}_MBHB.csv")

        if os.path.exists(file_path):
            npz_file = pd.read_csv(file_path)
            Deltat = npz_file['Deltat']
            Deltat_err = npz_file['Error_Deltat']
            dist = npz_file['dist']
            dist_err = npz_file['Error_dist']
            beta = npz_file['beta']
            beta_err = npz_file['Error_beta']
            lambda_ = npz_file['lambda']
            lambda_err = npz_file['Error_lambda']
            inc = npz_file['inc']
            inc_err = npz_file['Error_inc']
            m1 = npz_file['m1']
            m1_err = npz_file['Error_m1']
            m2 = npz_file['m2']
            m2_err = npz_file['Error_m2']
            phi = npz_file['phi']
            phi_err = npz_file['Error_phi']
            psi = npz_file['psi']
            psi_err = npz_file['Error_psi']
            chi1 = npz_file['chi1']
            chi1_err = npz_file['Error_chi1']
            chi2 = npz_file['chi2']
            chi2_err = npz_file['Error_chi2']
            snr = npz_file['SNR']
            index = npz_file['index']
        else:
            Deltat = Cat['Deltat']
            Deltat_err = self.get_error_value(df, 'Std_CoalescenceTime', 'coalescence_time_error')
            dist = Cat['dist']
            dist_err = self.get_error_value(df, 'Std_Distance', 'distance_error')
            beta = Cat['beta']
            beta_err = self.get_error_value(df, 'Std_EclipticLatitude', 'ecliptic_latitude_error')
            lambda_ = Cat['lambda']
            lambda_err = self.get_error_value(df, 'Std_EclipticLongitude', 'ecliptic_longitude_error')
            inc = Cat['inc']
            inc_err = self.get_error_value(df, 'Std_Inclination', 'inclination_error')
            m1 = Cat['m1']
            m1_err = self.get_error_value(df, 'Std_Mass1', 'mass_1_error')
            m2 = Cat['m2']
            m2_err = self.get_error_value(df, 'Std_Mass2', 'mass_2_error')
            phi = Cat['phi']
            phi_err = self.get_error_value(df, 'Std_PhaseAtCoalescence', 'phase_at_coalescence_error')
            psi = Cat['psi']
            psi_err = self.get_error_value(df, 'Std_Polarization', 'polarization_error')
            chi1 = Cat['chi1']
            chi1_err = self.get_error_value(df, 'Std_ProjectedSpin1', 'projected_spin_1_error')
            chi2 = Cat['chi2']
            chi2_err = self.get_error_value(df, 'Std_ProjectedSpin2', 'projected_spin_2_error')
            snr = Cat['snr']
            index = Cat['index']
    
        catalogue = [{'Deltat': Deltat[i],
                      'Error_Deltat': Deltat_err[i],
                      'dist': dist[i],
                      'Error_dist': dist_err[i],
                      'beta': beta[i],
                      'Error_beta': beta_err[i],
                      'lambda': lambda_[i],
                      'Error_lambda': lambda_err[i],
                      'inc': inc[i],
                      'Error_inc': inc_err[i],
                      'm1': m1[i],
                      'Error_m1': m1_err[i],
                      'm2': m2[i],
                      'Error_m2': m2_err[i],
                      'phi': phi[i],
                      'Error_phi': phi_err[i],
                      'psi': psi[i],
                      'Error_psi': psi_err[i],
                      'chi1': chi1[i],
                      'Error_chi1': chi1_err[i],
                      'chi2': chi2[i],
                      'Error_chi2': chi2_err[i],
                      'SNR': snr[i],
                      'index': index[i]} for i in range(len(index))]
    
        df_catalogue = pd.DataFrame(catalogue)
        df_catalogue.to_csv(file_path, index=False)
    
        return catalogue

    def process_injection_mbhb(self, mbhb):
        """
        Processes and returns the MBHB injection dataset as a list of dictionaries.
    
        Parameters:
        ----------
        savedata : str
            Path where the processed MBHB injection file will be saved.
        mbhb : object
            MBHB instance containing the dataset.
    
        Returns:
        --------
        catalogue : list of dict
            Processed MBHB injection dataset.
        """
        output_dir = os.path.join(self.workdir, "DATA_error_from_posterior")
        os.makedirs(output_dir, exist_ok=True)
    
        Cat_INJ = mbhb.inj_cat
        file_path = os.path.join(output_dir, "INJ_MBHB.csv")
    
        if os.path.exists(file_path):
            npz_file = pd.read_csv(file_path)
            Deltat = npz_file['Deltat']
            dist = npz_file['dist']
            beta = npz_file['beta']
            lambda_ = npz_file['lambda']
            inc = npz_file['inc']
            m1 = npz_file['m1']
            m2 = npz_file['m2']
            phi = npz_file['phi']
            psi = npz_file['psi']
            chi1 = npz_file['chi1']
            chi2 = npz_file['chi2']
            Deltat_err = npz_file['Error_Deltat']
            dist_err = npz_file['Error_dist']
            beta_err = npz_file['Error_beta']
            lambda_err = npz_file['Error_lambda']
            inc_err = npz_file['Error_inc']
            m1_err = npz_file['Error_m1']
            m2_err = npz_file['Error_m2']
            phi_err = npz_file['Error_phi']
            psi_err = npz_file['Error_psi']
            chi1_err = npz_file['Error_chi1']
            chi2_err = npz_file['Error_chi2']
            snr = npz_file['SNR']
        else:
            Deltat = Cat_INJ['Deltat']
            dist = Cat_INJ['dist']
            beta = Cat_INJ['beta']
            lambda_ = Cat_INJ['lambda']
            inc = np.zeros(len(Cat_INJ))
            m1 = Cat_INJ['m1']
            m2 = Cat_INJ['m2']
            phi = Cat_INJ['phi']
            psi = np.zeros(len(Cat_INJ))
            chi1 = Cat_INJ['chi1']
            chi2 = Cat_INJ['chi2']
            Deltat_err = self.get_error_value(Cat_INJ, 'Std_Deltat', 'coalescence_time_error')
            dist_err = self.get_error_value(Cat_INJ, 'Std_dist', 'distance_error')
            beta_err = self.get_error_value(Cat_INJ, 'Std_beta', 'ecliptic_latitude_error')
            lambda_err = self.get_error_value(Cat_INJ, 'Std_lambda', 'ecliptic_longitude_error')
            inc_err = np.zeros(len(Cat_INJ))
            m1_err = self.get_error_value(Cat_INJ, 'Std_m1', 'mass_1_error')
            m2_err = self.get_error_value(Cat_INJ, 'Std_m2', 'mass_2_error')
            phi_err = self.get_error_value(Cat_INJ, 'Std_phi', 'phase_at_coalescence_error')
            psi_err = np.zeros(len(Cat_INJ))
            chi1_err = self.get_error_value(Cat_INJ, 'Std_chi1', 'projected_spin_1_error')
            chi2_err = self.get_error_value(Cat_INJ, 'Std_chi2', 'projected_spin_2_error')
            snr = np.full(len(Cat_INJ), 10000)
    
        catalogue = [{'Deltat': Deltat[i],
                      'dist': dist[i],
                      'beta': beta[i],
                      'lambda': lambda_[i],
                      'inc': inc[i],
                      'm1': m1[i],
                      'm2': m2[i],
                      'phi': phi[i],
                      'psi': psi[i],
                      'chi1': chi1[i],
                      'chi2': chi2[i],
                      'Error_Deltat': Deltat_err[i],
                      'Error_dist': dist_err[i],
                      'Error_beta': beta_err[i],
                      'Error_lambda': lambda_err[i],
                      'Error_inc': inc_err[i],
                      'Error_m1': m1_err[i],
                      'Error_m2': m2_err[i],
                      'Error_phi': phi_err[i],
                      'Error_psi': psi_err[i],
                      'Error_chi1': chi1_err[i],
                      'Error_chi2': chi2_err[i],
                      'SNR': snr[i]} for i in range(len(Deltat))]
        df_catalogue = pd.DataFrame(catalogue)
        df_catalogue.to_csv(file_path, index=False)
    
        return catalogue
    
    def S2forINJ(self, index):
        """
        Extracts specific parameters from the injection dataset for a given index.

        Parameters:
        ----------
        index : int
            Index of the entry to extract.

        Returns:
        --------
        Dic : dict
            Dictionary containing selected parameters for the given index.
        """
        Dic = dict({'Deltat': self.dfINJ['Deltat'][index],
                    'dist': self.dfINJ['dist'][index],
                    'beta': self.dfINJ['beta'][index],
                    'lambda': self.dfINJ['lambda'][index],
                    'm1': self.dfINJ['m1'][index],
                    'm2': self.dfINJ['m2'][index],
                    'chi1': self.dfINJ['chi1'][index],
                    'chi2': self.dfINJ['chi2'][index],  
                    'psi': self.dfINJ['psi'][index],
                    'inc': self.dfINJ['inc'][index],
                    'phi': self.dfINJ['phi'][index]})
        return Dic

    def S2forCat(self, Cat, index):
        """
        Extracts specific parameters from a general MBHB catalog for a given index.

        Parameters:
        ----------
        Cat : dict
            MBHB catalog from which to extract data.
        index : int
            Index of the entry to extract.

        Returns:
        --------
        Dic : dict
            Dictionary containing selected parameters for the given index.
        """
        Dic = dict({'Deltat': Cat['Deltat'][index],
                    'dist': Cat['dist'][index],
                    'beta': Cat['beta'][index],
                    'lambda': Cat['lambda'][index],
                    'm1': Cat['m1'][index],
                    'm2': Cat['m2'][index],
                    'chi1': Cat['chi1'][index],
                    'chi2': Cat['chi2'][index],  
                    'psi': Cat['psi'][index],
                    'inc': Cat['inc'][index],
                    'phi': Cat['phi'][index]})
        return Dic  

    def find_duplicates(self, lst):
        """
        Identifies duplicate values in a list and returns their indices.

        Parameters:
        ----------
        lst : list
            A list of values to check for duplicates.

        Returns:
        --------
        duplicates : dict
            A dictionary where keys are duplicate values and values are lists of their indices.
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
        Removes duplicate entries based on their index and overlap values.

        Parameters:
        ----------
        srcload : str
            Path to the CSV file to be processed.
        levelFusion : str
            Fusion level ('1_2' or '12_3').

        Returns:
        --------
        None
            The modified CSV is saved back to the original path.
        """
        Cat = pd.read_csv(srcload)

        if levelFusion == '1_2':
            Index = list(Cat['Index_cat_2'])        
            Overlap = list(Cat['Overlap_1_2'])
        elif levelFusion == '12_3':
            Index = list(Cat['Index_cat_3'])
            Overlap = list(Cat['Overlap_12_3'])
            Overlap2 = list(Cat['Overlap_1_2'])

        if not Index:  
            return  

        multiple = self.find_duplicates(Index)

        for i in range(max(Index) + 1): 
            if i in multiple:
                valeur = multiple[i]
                Overlap_Valeur = [Overlap[j] for j in valeur]

                if levelFusion == '12_3' and max(Overlap_Valeur) == 0: 
                    Overlap_Valeur2 = [Overlap2[j] for j in valeur]
                    index_max_Overlap_Valeur = Overlap_Valeur2.index(max(Overlap_Valeur2))
                else:       
                    index_max_Overlap_Valeur = Overlap_Valeur.index(max(Overlap_Valeur))

                for j in valeur:
                    if j != valeur[index_max_Overlap_Valeur]:
                        Cat = Cat.drop(j)

        Cat.to_csv(srcload, index=False)


    def remove_duplicates(self, src_load, level_fusion):
        """
        Removes duplicate entries from a catalog based on overlap levels.

        Parameters:
        ----------
        src_load : str
            Path to the source catalog.
        level_fusion : str
            Fusion level ('1_2' or '12_3').
        """    
        cat = pd.read_csv(src_load)
        if level_fusion == '1_2':
            index = list(cat['Index_cat_2'])
            overlap = list(cat['Overlap_1_2'])
        elif level_fusion == '12_3':
            index = list(cat['Index_cat_3'])
            overlap = list(cat['Overlap_12_3'])
            overlap2 = list(cat['Overlap_1_2'])

        multiple = self.find_duplicates(index)
        for i in range(max(index)):
            if i in multiple:
                values = multiple[i]
                overlap_values = [overlap[j] for j in values]
                if level_fusion == '12_3' and max(overlap_values) == 0:
                    overlap_values2 = [overlap2[j] for j in values]
                    max_index = overlap_values2.index(max(overlap_values2))
                else:
                    max_index = overlap_values.index(max(overlap_values))

                for j in values:
                    if j != values[max_index]:
                        cat = cat.drop(j)

        cat.to_csv(src_load, index=False)

    def plot_overlap(self, save_path, catalog1, catalog2, combined_catalog):
        """
        Plots the overlaps between two catalogs and their combined catalog.

        Parameters:
        ----------
        save_path : str
            Path to save the plot.
        catalog1 : list
            First catalog as a list of dictionaries.
        catalog2 : list
            Second catalog as a list of dictionaries.
        combined_catalog : list
            Combined catalog as a list of dictionaries.
        """
        plt.figure(figsize=(15, 10))
        deltat_combined = [entry['Deltat'] for entry in combined_catalog]
        mc_combined = [self.chirp_mass(entry['m1'], entry['m2']) for entry in combined_catalog]

        deltat1 = [entry['Deltat'] for entry in catalog1]
        mc1 = [self.chirp_mass(entry['m1'], entry['m2']) for entry in catalog1]

        deltat2 = [entry['Deltat'] for entry in catalog2]
        mc2 = [self.chirp_mass(entry['m1'], entry['m2']) for entry in catalog2]

        plt.scatter(deltat1, mc1, marker='.', color='r', label='Catalog 1')
        plt.scatter(deltat2, mc2, marker='.', color='b', label='Catalog 2')
        plt.scatter(deltat_combined, mc_combined, marker='x', color='g', label='Combined')
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$\Delta_t$ [s]')
        plt.ylabel(r'${\cal M}_c [M_{\odot}]$')
        plt.legend()
        plt.grid(True, which="both", ls="-")
        if self.savefig: plt.savefig(f"{save_path}/overlap_plot.png")
        if self.close: plt.close()

    def make_plot_1_2(self, srcsave, catalogue_1, name_1, catalogue_2, name_2, catalogue_1_2, save_string):
        """
        Creates plots for the comparison of two catalogs (1 and 2).

        Parameters:
        ----------
        srcsave : str
            Path to save the plot.
        catalogue_1 : list
            First catalog as a list of dictionaries.
        name_1 : str
            Name of the first catalog.
        catalogue_2 : list
            Second catalog as a list of dictionaries.
        name_2 : str
            Name of the second catalog.
        catalogue_1_2 : list
            Combined catalog (1 and 2).
        save_string : str
            File name for saving the plot.
        """
        df = pd.DataFrame(catalogue_1_2)

        deltat_1_2 = list(df['Deltat'])
        mc_1_2 = list(self.chirp_mass(df['m1'], df['m2']))

        deltat_1 = [entry['Deltat'] for entry in catalogue_1]
        mc_1 = [self.chirp_mass(entry['m1'], entry['m2']) for entry in catalogue_1]

        deltat_2 = [entry['Deltat'] for entry in catalogue_2]
        mc_2 = [self.chirp_mass(entry['m1'], entry['m2']) for entry in catalogue_2]

        index_1 = df['Index_cat_1']
        index_2 = df['Index_cat_2']
        colors = df['Overlap_1_2']

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(deltat_1, mc_1, marker='.', color='r', label=name_1 + " Nb: " + str(len(deltat_1)))
        plt.scatter(deltat_2, mc_2, marker='.', color='b', label=name_2 + " Nb: " + str(len(deltat_2)))
        plt.scatter(deltat_1_2, mc_1_2, marker='x', color='g', label=name_1 + ' and ' + name_2 + " Nb: " + str(len(deltat_1_2)))
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$\Delta_t$  [s]')
        plt.ylabel(r'${\cal M}_c [M_{\odot}]$ ')
        plt.legend()
        if self.savefig: plt.savefig(srcsave + '/Figure/' + save_string + '.png')
        if self.close: plt.close()

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(deltat_1, mc_1, marker='.', color='r', label=name_1 + " Nb: " + str(len(deltat_1)))
        plt.scatter(deltat_2, mc_2, marker='.', color='b', label=name_2 + " Nb: " + str(len(deltat_2)))
        if len(df) != 0:
            plt.scatter(df['Deltat'], self.chirp_mass(df['m1'], df['m2']), c=colors, cmap='viridis', alpha=0.7, label=name_1 + ' and ' + name_2 + " Nb: " + str(len(mc_1_2)))
            cbar = plt.colorbar()
            cbar.set_label(r'${\cal O}$('+name_1 +', '+name_2 +r')')
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$\Delta_t$  [s]')
        plt.ylabel(r'${\cal M}_c [M_{\odot}]$ ')
        plt.legend()
        if self.savefig: plt.savefig(srcsave + '/Overlap/Overlap_' + save_string + '.png')
        if self.close: plt.close()

        if len(df) != 0:
            fig, axs = plt.subplots(4, 3, figsize=(30, 30))
            plt.suptitle(name_1 + ' and ' + name_2 + " Nb: " + str(len(deltat_1_2)), fontsize = 20)
            for i in range(len(self.params)):
                row, col = i // 3, i % 3
                params_1 = np.array([[entry[self.params[i]] for entry in catalogue_1][j] for j in index_1])
                delta_params_1 = np.array([[entry[f'Error_{self.params[i]}'] for entry in catalogue_1][j] for j in index_1])
                params_2 = np.array([[entry[self.params[i]] for entry in catalogue_2][j] for j in index_2])
                delta_params_2 = np.array([[entry[f'Error_{self.params[i]}'] for entry in catalogue_2][j] for j in index_2])
                axs[row, col].errorbar(params_1, params_2, xerr=delta_params_1, yerr=delta_params_2, fmt='.', color=self.colors[i], markersize=2, capsize=3, label=self.string_params[i])
                axs[row, col].set_xscale('linear')
                axs[row, col].set_yscale('linear')
                axs[row, col].set_title(f'Parameters : {self.params[i]}')
                axs[row, col].set_xlabel(self.string_params[i]+' '+name_1, fontsize = 20)
                axs[row, col].set_ylabel(self.string_params[i]+' '+name_2, fontsize = 20)
                axs[row, col].grid(True, which="both", ls="-")

            fig.delaxes(axs[3, 2])
            fig.legend(loc='lower right', fontsize = 30)
            plt.tight_layout()
            if self.savefig: plt.savefig(srcsave + '/VSparams/VSparams_'+ save_string + '.png')
            if self.close: plt.close()

            fig, axs = plt.subplots(4, 3, figsize=(40, 20))
            plt.suptitle(name_1 + ' and ' + name_2 + " Nb: " + str(len(mc_1_2)), fontsize= 20)
            for i in range(len(self.params)):
                row, col = i // 3, i % 3
                params_1 = np.array([[entry[self.params[i]] for entry in catalogue_1][j] for j in index_1])
                params_2 = np.array([[entry[self.params[i]] for entry in catalogue_2][j] for j in index_2])
                sc = axs[row, col].scatter(params_1, abs((params_1-params_2)/params_1),c=colors, cmap='viridis', alpha=0.7, label=self.string_params[i])
                axs[row, col].set_xscale('linear')
                axs[row, col].set_yscale('log')
                axs[row, col].set_title(f'Parameters : {self.params[i]}')
                axs[row, col].set_xlabel(self.string_params[i], fontsize = 20)
                axs[row, col].set_ylabel(r'Relative error '+ self.string_params[i])
                axs[row, col].grid(True, which="both", ls="-")
            plt.tight_layout()
            cbar = fig.colorbar(sc, ax=axs[0:, :], location='right')    
            cbar.set_label(r'${\cal O}$('+name_1 +', '+name_2 +r')')
            fig.delaxes(axs[3, 2])
            if self.savefig: plt.savefig(srcsave + '/Error/Error_'+ save_string + '.png')
            if self.close: plt.close()
            
    def patch_index_overlap(self, src_catalogue_12, src_catalogue_12_3):
        """
        Updates overlaps and indices in the combined catalog (12 and 3).

        Parameters:
        ----------
        src_catalogue_12 : str
            Path to the combined catalog (12).
        src_catalogue_12_3 : str
            Path to the combined catalog (12 and 3).
        """
        npz_file_12 = pd.read_csv(src_catalogue_12)
        npz_file_12_3 = pd.read_csv(src_catalogue_12_3)
        overlap_1_2 = npz_file_12['Overlap_1_2']
        index_cat_1 = npz_file_12['Index_cat_1']
        index_cat_2 = npz_file_12['Index_cat_2']
        index_cat_12 = npz_file_12_3['Index_cat_12']

        npz_file_12_3['Overlap_1_2'] = np.array(overlap_1_2)[index_cat_12]
        npz_file_12_3['Index_cat_1'] = np.array(index_cat_1)[index_cat_12]
        npz_file_12_3['Index_cat_2'] = np.array(index_cat_2)[index_cat_12]
        npz_file_12_3.to_csv(src_catalogue_12_3, index=False)
        
    def make_plot_12_3(self, srcsave, src_catalogue_12, name_12, catalogue_3, name_3, catalogue_12_3, save_string):
        """
        Creates plots for the comparison of combined catalogs (12 and 3).

        Parameters:
        ----------
        srcsave : str
            Path to save the plot.
        src_catalogue_12 : str
            Path to the source catalog combining 1 and 2.
        name_12 : str
            Name of the combined catalog (12).
        catalogue_3 : list
            Third catalog as a list of dictionaries.
        name_3 : str
            Name of the third catalog.
        catalogue_12_3 : list
            Combined catalog (12 and 3).
        save_string : str
            File name for saving the plot.
        """    
        pos_ = name_12.index('_')
        name_1 = name_12[:pos_]
        name_2 = name_12[(pos_ + 1):]
        df = pd.DataFrame(catalogue_12_3)
        df12 = pd.read_csv(src_catalogue_12)

        Deltat_12_3 = list(df['Deltat'])
        Mc_12_3 = list(self.chirp_mass(df['m1'], df['m2']))

        Deltat_12 = list(df12['Deltat'])
        Mc_12 = list(self.chirp_mass(df12['m1'], df12['m2']))

        Deltat_3 = [entry['Deltat'] for entry in catalogue_3]
        Mc_3 = [self.chirp_mass(entry['m1'], entry['m2']) for entry in catalogue_3]

        Index_12 = df['Index_cat_12']
        Index_3 = df['Index_cat_3']
        colors = df['Overlap_12_3']

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(Deltat_12, Mc_12, marker='.', color='r', label=name_12 + " Nb: " + str(len(Deltat_12)))
        plt.scatter(Deltat_3, Mc_3, marker='.', color='b', label=name_3 + " Nb: " + str(len(Deltat_3)))
        plt.scatter(Deltat_12_3, Mc_12_3, marker='x', color='g', label=name_12 + ' and ' + name_3 + " Nb: " + str(len(Deltat_12_3)))
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$\Delta_t$  [s]')
        plt.ylabel(r'${\cal M}_c [M_{\odot}]$ ')
        plt.legend()
        if self.savefig: plt.savefig(srcsave + '/Figure/' + save_string + '.png')
        if self.close: plt.close()

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(Deltat_12, Mc_12, marker='.', color='r', label=name_12 + " Nb: " + str(len(Deltat_12)))
        plt.scatter(Deltat_3, Mc_3, marker='.', color='b', label=name_3 + " Nb: " + str(len(Deltat_3)))
        plt.scatter(df['Deltat'], self.chirp_mass(df['m1'], df['m2']), c=colors, cmap='viridis', alpha=0.7, label=name_1 + ' and ' + name_2 + " Nb: " + str(len(Deltat_12_3)))
        cbar = plt.colorbar()
        cbar.set_label(r'${\cal O}$(' + name_12 + ', ' + name_3 + r')')
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$\Delta_t$  [s]')
        plt.ylabel(r'${\cal M}_c [M_{\odot}]$ ')
        plt.legend()
        if self.savefig: plt.savefig(srcsave + '/Overlap/Overlap_' + save_string + '.png')
        if self.close: plt.close()

        fig, axs = plt.subplots(4, 3, figsize=(30, 20))
        plt.suptitle(name_12 + ' and ' + name_3 + " Nb: " + str(len(Mc_12_3)), fontsize=20)
        for i in range(len(self.params)):
            row, col = i // 3, i % 3
            params_12 = df12[self.params[i]][Index_12]
            delta_params_12 = df12[f'Error_{self.params[i]}'][Index_12]
            params_3 = np.array([[entry[self.params[i]] for entry in catalogue_3][j] for j in Index_3])
            delta_params_3 = np.array([[entry[f'Error_{self.params[i]}'] for entry in catalogue_3][j] for j in Index_3])
            axs[row, col].errorbar(params_12, params_3, xerr=delta_params_12, yerr=delta_params_3, fmt='.', color=self.colors[i], markersize=2, capsize=3, label=self.string_params[i])
            axs[row, col].set_xscale('linear')
            axs[row, col].set_yscale('linear')
            axs[row, col].set_title(f'Parameters : {self.params[i]}')
            axs[row, col].set_xlabel(self.string_params[i] + ' ' + name_12, fontsize=20)
            axs[row, col].set_ylabel(self.string_params[i] + ' ' + name_3, fontsize=20)
            axs[row, col].grid(True, which="both", ls="-")

        fig.delaxes(axs[3, 2])
        fig.legend(loc='lower right', fontsize=30)
        plt.tight_layout()
        if self.savefig: plt.savefig(srcsave + '/VSparams/VSparams_' + save_string + '.png')
        if self.close: plt.close()

        fig, axs = plt.subplots(4, 3, figsize=(40, 20))
        plt.suptitle(name_12 + ' and ' + name_3 + " Nb: " + str(len(Mc_12_3)), fontsize=20)
        for i in range(len(self.params)):
            row, col = i // 3, i % 3
            params_12 = df12[self.params[i]][Index_12]
            params_3 = np.array([[entry[self.params[i]] for entry in catalogue_3][j] for j in Index_3])
            sc = axs[row, col].scatter(params_12, abs((params_12 - params_3) / params_12), c=colors, cmap='viridis', alpha=0.7, label=self.string_params[i])
            axs[row, col].set_xscale('linear')
            axs[row, col].set_yscale('log')
            axs[row, col].set_title(f'Parameters : {self.params[i]}')
            axs[row, col].set_xlabel(self.string_params[i], fontsize=20)
            axs[row, col].set_ylabel(r'Relative error ' + self.string_params[i])
            axs[row, col].grid(True, which="both", ls="-")
        plt.tight_layout()
        cbar = fig.colorbar(sc, ax=axs[0:, :], location='right')
        cbar.set_label(r'${\cal O}$(' + name_12 + ', ' + name_3 + r')')
        fig.delaxes(axs[3, 2])
        if self.savefig: plt.savefig(srcsave + '/Error/Error_' + save_string + '.png')
        if self.close: plt.close()
    
    def compare_catalogs_overlap(self, catalogue_1, name_1, mbhb1, catalogue_2, name_2, mbhb2, params_set, nb_std, save_name, src_folder, segment_cat_1=None, thresh=0.1):
        """
        Compares two catalogs and identifies overlaps based on parameter thresholds.

        Parameters:
        ----------
        catalogue_1 : list
            First catalog as a list of dictionaries.
        name_1 : str
            Name of the first catalog.
        mbhb1 : object
            Evaluation object for the first catalog.
        catalogue_2 : list
            Second catalog as a list of dictionaries.
        name_2 : str
            Name of the second catalog.
        mbhb2 : object
            Evaluation object for the second catalog.
        params_set : list
            List of parameters to consider for overlap.
        nb_std : float
            Number of standard deviations to use for overlap conditions.
        save_name : str
            Name for saving results.
        segment_cat_1 : tuple, optional
            Segment of the first catalog to consider (default is None).
        thresh : float, optional
            Overlap threshold (default is 0.1).
        """
        if segment_cat_1 is None:
            min_segment_cat_1 = 0
            max_segment_cat_1 = len(catalogue_1)
        else:
            min_segment_cat_1, max_segment_cat_1 = segment_cat_1

        catalogue_1 = catalogue_1[min_segment_cat_1:max_segment_cat_1]
        df_cat1 = pd.DataFrame(catalogue_1)
        df_cat2 = pd.DataFrame(catalogue_2)
        injection = name_2 == 'Injection'

        overlap_1_2, index_cat_1, index_cat_2, snr_1_2 = [], [], [], []
        save_string = '_'.join([params[:3] for params in params_set]) + f'_{name_1}_{name_2}'
        catalogue_1_2 = []

        for i1, input_cat1 in enumerate(tqdm(catalogue_1, desc=f'Comparing {name_1} with {name_2}')):
            pmbhb1 = self.S2forCat(df_cat1, i1)
            A, E, T = XYZ2AET(*mbhb1.BHB.get_fd_tdixyz(template=pmbhb1))

            list_2, overlap2, cat_1_2_k, snr_values = [], [], [], []

            for i2, input_cat2 in enumerate(catalogue_2):
                conditions_met = all(
                    self.check_overlap(
                        [input_cat1[params], nb_std * input_cat1[f'Error_{params}']],
                        [input_cat2[params], nb_std * input_cat2[f'Error_{params}']]
                    )
                    for params in params_set
                )

                if conditions_met:
                    list_2.append(i2)
                    cat_1_2_k.append(self.process_mean_std_catalog(input_cat1, input_cat2, injection))
                    snr_values.append(max(input_cat1['SNR'], input_cat2['SNR']))

            for k in list_2:
                pmbhb2 = self.S2forCat(df_cat2, k) if not injection else self.S2forINJ(k)
                olap = mbhb1.compute_overlap(pmbhb1, pmbhb2, A1=A, E1=E)
                overlap2.append(olap)

            if overlap2:
                max_overlap_index = overlap2.index(max(overlap2))
                max_overlap_value = max(overlap2)

                if max_overlap_value >= thresh:
                    overlap_1_2.append(max_overlap_value)
                    index_cat_1.append(i1)
                    index_cat_2.append(list_2[max_overlap_index])
                    snr_1_2.append(snr_values[max_overlap_index])
                    catalogue_1_2.append(cat_1_2_k[max_overlap_index])

        src_save = f"{src_folder}/{nb_std}STD/{save_name}"
        df = pd.DataFrame(catalogue_1_2)
        df["Overlap_1_2"] = overlap_1_2
        df["Index_cat_1"] = index_cat_1
        df["Index_cat_2"] = index_cat_2
        df["SNR"] = snr_1_2 
        df.to_csv(f"{src_save}/Data/{save_string}.csv", index=False)

    def compare_catalogs_overlap_day(self, catalogue_1, name_1, mbhb1, catalogue_2, name_2, mbhb2, params_set, save_name, src_folder, snr_thresh=0, thresh=0.1):
        """
        Compares two catalogs over a single day, identifying overlaps based on specific parameters.

        Parameters:
        ----------
        catalogue_1 : list
            First catalog as a list of dictionaries.
        name_1 : str
            Name of the first catalog.
        mbhb1 : object
            Evaluation object for the first catalog.
        catalogue_2 : list
            Second catalog as a list of dictionaries.
        name_2 : str
            Name of the second catalog.
        mbhb2 : object
            Evaluation object for the second catalog.
        params_set : list
            List of parameters to consider for overlap.
        save_name : str
            Name for saving results.
        snr_thresh : float, optional
            Threshold for signal-to-noise ratio (default is 0).
        thresh : float, optional
            Overlap threshold (default is 0.1).
        """    
    
        df_cat1 = pd.DataFrame(catalogue_1)
        df_cat2 = pd.DataFrame(catalogue_2)
        day = 3600 * 24
        injection = name_2 == 'Injection'

        info_save = 'SNR_' if snr_thresh else ''
        overlap_1_2, index_cat_1, index_cat_2, snr_1_2, catalogue_1_2 = [], [], [], [], []
        save_string = info_save + '_'.join([params[:3] for params in params_set]) + f'_{name_1}_{name_2}'

        for i1, input_cat1 in enumerate(tqdm(catalogue_1, desc=f'Comparing {name_1} with {name_2}')):
            if input_cat1['SNR'] < snr_thresh:
                continue

            pmbhb1 = self.S2forCat(df_cat1, i1)
            A, E, T = XYZ2AET(*mbhb1.BHB.get_fd_tdixyz(template=pmbhb1))

            list_2, overlap2, cat_1_2_k = [], [], []

            for i2, input_cat2 in enumerate(catalogue_2):
                if input_cat2['SNR'] < snr_thresh:
                    continue

                conditions_met = all(
                    self.check_overlap([input_cat1[params], day], [input_cat2[params], day]) for params in params_set)
                if conditions_met:
                    list_2.append(i2)
                    cat_1_2_k.append(self.process_mean_std_catalog(input_cat1, input_cat2, injection))

            for k in list_2:
                pmbhb2 = self.S2forCat(df_cat2, k) if not injection else self.S2forINJ(k)
                olap = mbhb1.compute_overlap(pmbhb1, pmbhb2, A1=A, E1=E)
                overlap2.append(olap)

            if overlap2:
                max_overlap_index = np.argmax(overlap2)
                max_overlap_value = max(overlap2)

                if max_overlap_value >= thresh:
                    overlap_1_2.append(max_overlap_value)
                    index_cat_1.append(i1)
                    index_cat_2.append(list_2[max_overlap_index])
                    catalogue_1_2.append(cat_1_2_k[max_overlap_index])
                    snr_1_2.append(max(input_cat1['SNR'], catalogue_2[list_2[max_overlap_index]]['SNR']))

        src_save = f"{src_folder}/1Day/{save_name}"
        df = pd.DataFrame(catalogue_1_2)
        df['Overlap_1_2'] = overlap_1_2
        df['Index_cat_1'] = index_cat_1
        df['Index_cat_2'] = index_cat_2
        df['SNR'] = snr_1_2
        df.to_csv(f"{src_save}/Data/{save_string}.csv", index=False)

    def compare_catalogs_overlap_Day_Combine(self, name_1, mbhb1, name_2, catalogue_3, name_3, mbhb3, Params_set, load_name, save_name, snrthresh=0, thresh=0.1):
        """
        Compares catalogs and computes overlaps for Day-level combination.

        Parameters:
        ----------
        name_1 : str
            Name of the first team.
        mbhb1 : object
            First MBHB object.
        name_2 : str
            Name of the second team.
        catalogue_3 : list of dict
            Third catalog dataset.
        name_3 : str
            Name of the third team.
        mbhb3 : object
            Third MBHB object.
        Params_set : list
            List of parameters to compare.
        load_name : str
            Name of the first two teams combined.
        save_name : str
            Name for saving results.
        snrthresh : float, optional
            Signal-to-noise ratio threshold (default is 0).
        thresh : float, optional
            Overlap threshold (default is 0.1).

        Returns:
        --------
        None
            The processed catalog is saved as a CSV file.
        """
        dfCat3 = pd.DataFrame(catalogue_3)
        Day = 3600 * 24
        name_12 = f"{name_1}_{name_2}"

        Info_save = '' if snrthresh == 0 else 'SNR_'
        load_string = Info_save + '_'.join([params[:3] for params in Params_set]) + '_' + name_12

        src_catalogue_12 = os.path.join(self.workdir, "Figures/FusionMBHB", "1Day", load_name, "Data", f"{load_string}.csv")
        save_string = Info_save + '_'.join([params[:3] for params in Params_set]) + '_' + name_12 + '_' + name_3

        npz_file_12 = pd.read_csv(src_catalogue_12)
        Overlap_1_2 = npz_file_12['Overlap_1_2']
        Index_cat_1 = npz_file_12['Index_cat_1']
        Index_cat_2 = npz_file_12['Index_cat_2']
        SNR_1_2 = npz_file_12['SNR']
        catalogue_12 = npz_file_12.to_dict(orient="records")

        injection = name_3 == 'Injection'
        Overlap_12_3, Index_cat_12, Index_cat_3, catalogue_12_3, SNR_12_3 = [], [], [], [], []

        for i12, input_cat12 in enumerate(tqdm(catalogue_12, desc=f'Comparing {name_12} with {name_3}')):
            pMBHB12 = self.S2forCat(npz_file_12, i12)
            A, E, T = XYZ2AET(*mbhb1.BHB.get_fd_tdixyz(template=pMBHB12))
            list_3, Overlap3, Cat_12_3_k, SNR_values = [], [], [], [] 
            
            for i3, input_cat3 in enumerate(catalogue_3):
                conditions_met = (input_cat12['SNR'] >= snrthresh) and (input_cat3['SNR'] >= snrthresh)
                if conditions_met:    
                    for params in Params_set:
                        condition = self.check_overlap([input_cat12[params], Day], [input_cat3[params], Day])
                        conditions_met = conditions_met and condition
                if conditions_met:
                    list_3.append(i3)
                    Cat_12_3_k.append(self.process_mean_std_catalog(input_cat12, input_cat3, injection))  

            for k in list_3:
                pMBHB3 = self.S2forINJ(k) if injection else self.S2forCat(dfCat3, k)
                olap = mbhb1.compute_overlap(pMBHB12, pMBHB3, A1=A, E1=E)
                Overlap3.append(olap)

            if list_3:
                max_overlap_index = np.argmax(Overlap3)
                max_overlap_value = max(Overlap3)
                if max_overlap_value >= thresh:
                    Overlap_12_3.append(max_overlap_value)
                    Index_cat_12.append(i12)
                    Index_cat_3.append(list_3[max_overlap_index])
                    catalogue_12_3.append(Cat_12_3_k[max_overlap_index])
                    SNR_12_3.append(max(input_cat12['SNR'], catalogue_3[list_3[max_overlap_index]]['SNR']))

        df = pd.DataFrame(catalogue_12_3)
        df['Overlap_1_2'] = np.array(Overlap_1_2)[Index_cat_12]
        df['Index_cat_1'] = np.array(Index_cat_1)[Index_cat_12]
        df['Index_cat_2'] = np.array(Index_cat_2)[Index_cat_12] 
        df['Overlap_12_3'] = Overlap_12_3
        df['Index_cat_12'] = Index_cat_12
        df['Index_cat_3'] = Index_cat_3
        df['SNR'] = SNR_12_3  # `SNR` suit exactement `Overlap_12_3`

        output_path = os.path.join(self.workdir, "Figures/FusionMBHB", "1Day", save_name, "Data", f"{save_string}.csv")
        df.to_csv(output_path, index=False)

    def compare_catalogs_overlap(self, catalogue_1, name_1, mbhb1, catalogue_2, name_2, mbhb2, params_set, nb_std, save_name, src_folder, segment_cat_1=None, thresh=0.1):
        """
        Compares two catalogs and identifies overlaps based on parameter thresholds.

        Parameters:
        ----------
        catalogue_1 : list
            First catalog as a list of dictionaries.
        name_1 : str
            Name of the first catalog.
        mbhb1 : object
            Evaluation object for the first catalog.
        catalogue_2 : list
            Second catalog as a list of dictionaries.
        name_2 : str
            Name of the second catalog.
        mbhb2 : object
            Evaluation object for the second catalog.
        params_set : list
            List of parameters to consider for overlap.
        nb_std : float
            Number of standard deviations to use for overlap conditions.
        save_name : str
            Name for saving results.
        segment_cat_1 : tuple, optional
            Segment of the first catalog to consider (default is None).
        thresh : float, optional
            Overlap threshold (default is 0.1).
        """
        if segment_cat_1 is None:
            min_segment_cat_1 = 0
            max_segment_cat_1 = len(catalogue_1)
        else:
            min_segment_cat_1, max_segment_cat_1 = segment_cat_1

        catalogue_1 = catalogue_1[min_segment_cat_1:max_segment_cat_1]
        df_cat1 = pd.DataFrame(catalogue_1)
        df_cat2 = pd.DataFrame(catalogue_2)
        injection = name_2 == 'Injection'

        overlap_1_2, index_cat_1, index_cat_2, snr_1_2, catalogue_1_2 = [], [], [], [], []

        save_string = '_'.join([params[:3] for params in params_set]) + f'_{name_1}_{name_2}'

        for i1, input_cat1 in enumerate(tqdm(catalogue_1, desc=f'Comparing {name_1} with {name_2}')):
            pmbhb1 = self.S2forCat(df_cat1, i1)
            A, E, T = XYZ2AET(*mbhb1.BHB.get_fd_tdixyz(template=pmbhb1))

            list_2, overlap2, cat_1_2_k = [], [], []

            for i2, input_cat2 in enumerate(catalogue_2):
                conditions_met = all(
                    self.check_overlap(
                        [input_cat1[params], nb_std * input_cat1[f'Error_{params}']],
                        [input_cat2[params], nb_std * input_cat2[f'Error_{params}']]
                    )
                    for params in params_set
                )

                if conditions_met:
                    list_2.append(i2)
                    cat_1_2_k.append(self.process_mean_std_catalog(input_cat1, input_cat2, injection))

            for k in list_2:
                pmbhb2 = self.S2forCat(df_cat2, k) if not injection else self.S2forINJ(k)
                olap = mbhb1.compute_overlap(pmbhb1, pmbhb2, A1=A, E1=E)
                overlap2.append(olap)

            if overlap2:
                max_overlap_index = np.argmax(overlap2)
                max_overlap_value = max(overlap2)

                if max_overlap_value >= thresh:
                    overlap_1_2.append(max_overlap_value)
                    index_cat_1.append(i1)
                    index_cat_2.append(list_2[max_overlap_index])
                    catalogue_1_2.append(cat_1_2_k[max_overlap_index])
                    snr_1_2.append(max(input_cat1['SNR'], catalogue_2[list_2[max_overlap_index]]['SNR']))

        src_save = f"{src_folder}/{nb_std}STD/{save_name}"
        df = pd.DataFrame(catalogue_1_2)
        df['Overlap_1_2'] = overlap_1_2
        df['Index_cat_1'] = index_cat_1
        df['Index_cat_2'] = index_cat_2
        df['SNR'] = snr_1_2
        df.to_csv(f"{src_save}/Data/{save_string}.csv", index=False)

    def compare_catalogs_overlap_Combine(self, name_1, mbhb1, name_2, catalogue_3, name_3, mbhb3, Params_set, Nb_std, load_name, save_name, snr_thresh=0, thresh=0.1):
        """
        Compares and combines three catalogs by computing overlaps.

        Parameters:
        ----------
        name_1 : str
            Name of the first catalog.
        mbhb1 : object
            First MBHB evaluation object.
        name_2 : str
            Name of the second catalog.
        catalogue_3 : list of dict
            Third catalog dataset.
        name_3 : str
            Name of the third catalog.
        mbhb3 : object
            Third MBHB evaluation object.
        Params_set : list
            List of parameters to compare.
        Nb_std : float
            Number of standard deviations for overlap condition.
        load_name : str
            Name of the combined catalog (1 and 2).
        save_name : str
            Name for saving results.
        snr_thresh : float, optional
            Signal-to-noise ratio threshold (default is 0).
        thresh : float, optional
            Overlap threshold (default is 0.1).

        Returns:
        --------
        None
            The processed catalog is saved as a CSV file.
        """
        dfCat3 = pd.DataFrame(catalogue_3)
        name_12 = f"{name_1}_{name_2}"

        load_string = '_'.join([params[:3] for params in Params_set]) + '_' + name_12
        src_catalogue_12 = os.path.join(self.workdir, "Figures/FusionMBHB", f"{Nb_std}STD", load_name, "Data", f"{load_string}.csv")
        save_string = '_'.join([params[:3] for params in Params_set]) + '_' + name_12 + '_' + name_3
        output_path = os.path.join(self.workdir, "Figures/FusionMBHB", f"{Nb_std}STD", save_name, "Data", f"{save_string}.csv")

        npz_file_12 = pd.read_csv(src_catalogue_12)
        
        Overlap_1_2 = npz_file_12['Overlap_1_2']
        Index_cat_1 = npz_file_12['Index_cat_1']
        Index_cat_2 = npz_file_12['Index_cat_2']
        
        catalogue_12 = npz_file_12.to_dict(orient="records")

        injection = name_3 == 'Injection'
        Overlap_12_3, Index_cat_12, Index_cat_3, catalogue_12_3, SNR_12_3 = [], [], [], [], []

        for i12, input_cat12 in enumerate(tqdm(catalogue_12, desc=f'Comparing {name_12} with {name_3}')):
            if input_cat12['SNR'] < snr_thresh:
                continue

            pMBHB12 = self.S2forCat(npz_file_12, i12)
            A, E, T = XYZ2AET(*mbhb1.BHB.get_fd_tdixyz(template=pMBHB12))
            list_3, Overlap3, Cat_12_3_k, SNR_values = [], [], [], [] 
            
            for i3, input_cat3 in enumerate(catalogue_3):
                if input_cat3['SNR'] < snr_thresh:
                    continue
                
                conditions_met = all(
                    self.check_overlap(
                        [input_cat12[params], Nb_std * input_cat12[f'Error_{params}']],
                        [input_cat3[params], Nb_std * input_cat3[f'Error_{params}']]
                    ) for params in Params_set
                )

                if conditions_met:
                    list_3.append(i3)
                    Cat_12_3_k.append(self.process_mean_std_catalog(input_cat12, input_cat3, injection))

            for k in list_3:
                pMBHB3 = self.S2forINJ(k) if injection else self.S2forCat(dfCat3, k)
                olap = mbhb1.compute_overlap(pMBHB12, pMBHB3, A1=A, E1=E)
                Overlap3.append(olap)

            if list_3:
                max_overlap_index = np.argmax(Overlap3)
                max_overlap_value = max(Overlap3)
                if max_overlap_value >= thresh:
                    Overlap_12_3.append(max_overlap_value)
                    Index_cat_12.append(i12)
                    Index_cat_3.append(list_3[max_overlap_index])
                    catalogue_12_3.append(Cat_12_3_k[max_overlap_index])
                    SNR_12_3.append(max(input_cat12['SNR'], catalogue_3[list_3[max_overlap_index]]['SNR']))

        df = pd.DataFrame(catalogue_12_3)
        df['Overlap_1_2'] = np.array(Overlap_1_2)[Index_cat_12]
        df['Index_cat_1'] = np.array(Index_cat_1)[Index_cat_12]
        df['Index_cat_2'] = np.array(Index_cat_2)[Index_cat_12] 
        df['Overlap_12_3'] = Overlap_12_3
        df['Index_cat_12'] = Index_cat_12
        df['Index_cat_3'] = Index_cat_3
        df['SNR'] = SNR_12_3  

        df.to_csv(output_path, index=False)

        self.patch_index_overlap(src_catalogue_12, output_path)


    def compare_catalogs_overlap_day(self, catalogue_1, name_1, mbhb1, catalogue_2, name_2, mbhb2, params_set, save_name, src_folder, snr_thresh=0, thresh=0.1):
        """
        Compares two catalogs over a single day, identifying overlaps based on specific parameters.

        Parameters:
        ----------
        catalogue_1 : list
            First catalog as a list of dictionaries.
        name_1 : str
            Name of the first catalog.
        mbhb1 : object
            Evaluation object for the first catalog.
        catalogue_2 : list
            Second catalog as a list of dictionaries.
        name_2 : str
            Name of the second catalog.
        mbhb2 : object
            Evaluation object for the second catalog.
        params_set : list
            List of parameters to consider for overlap.
        save_name : str
            Name for saving results.
        snr_thresh : float, optional
            Threshold for signal-to-noise ratio (default is 0).
        thresh : float, optional
            Overlap threshold (default is 0.1).

        Returns:
        --------
        None
            The processed catalog is saved as a CSV file.
        """    
        df_cat1 = pd.DataFrame(catalogue_1)
        df_cat2 = pd.DataFrame(catalogue_2)
        day = 3600 * 24
        injection = name_2 == 'Injection'

        info_save = 'SNR_' if snr_thresh else ''
        overlap_1_2, index_cat_1, index_cat_2, snr_combined = [], [], [], []
        save_string = info_save + '_'.join([params[:3] for params in params_set]) + f'_{name_1}_{name_2}'
        catalogue_1_2 = []

        for i1, input_cat1 in enumerate(tqdm(catalogue_1, desc=f'Comparing {name_1} with {name_2}')):
            if 'SNR' not in input_cat1 or input_cat1['SNR'] < snr_thresh:
                continue

            pmbhb1 = self.S2forCat(df_cat1, i1)
            A, E, T = XYZ2AET(*mbhb1.BHB.get_fd_tdixyz(template=pmbhb1))
    
            list_2, overlap2, cat_1_2_k, snr_values = [], [], [], []
            for i2, input_cat2 in enumerate(catalogue_2):
                if 'SNR' not in input_cat2 or input_cat2['SNR'] < snr_thresh:
                    continue

                conditions_met = all(
                    self.check_overlap(
                        [input_cat1[params], day],
                        [input_cat2[params], day]
                    )
                    for params in params_set
                )
                if conditions_met:
                    list_2.append(i2)
                    snr_values.append(max(input_cat1['SNR'], input_cat2['SNR']))  # On garde le SNR max
                    cat_1_2_k.append(self.process_mean_std_catalog(input_cat1, input_cat2, injection))

            for k in list_2:
                pmbhb2 = self.S2forCat(df_cat2, k) if not injection else self.S2forINJ(k)
                olap = mbhb1.compute_overlap(pmbhb1, pmbhb2, A1=A, E1=E)
                overlap2.append(olap)

            if overlap2:
                max_overlap_index = np.argmax(overlap2)
                max_overlap_value = max(overlap2)
                if max_overlap_value >= thresh:
                    overlap_1_2.append(max_overlap_value)
                    index_cat_1.append(i1)
                    index_cat_2.append(list_2[max_overlap_index])
                    snr_combined.append(snr_values[max_overlap_index]) 
                    catalogue_1_2.append(cat_1_2_k[max_overlap_index])

        src_save = f"{src_folder}/1Day/{save_name}"
        df = pd.DataFrame(catalogue_1_2)
        df['Overlap_1_2'] = overlap_1_2
        df['Index_cat_1'] = index_cat_1
        df['Index_cat_2'] = index_cat_2
        df['SNR'] = snr_combined
        df.to_csv(f"{src_save}/Data/{save_string}.csv", index=False)



    def plot_nb_candidates(self, Nb_binaries, Nb_std, X_tick, Day1_value, Day1_value_SNR, Name_subplot, Color, output_path):
        """
        Generates and saves the plot for the number of candidates per overlap.

        Parameters:
        ----------
        Nb_binaries : ndarray
            Array containing the number of binary candidates for each case.
        Nb_std : list
            List of standard deviation thresholds.
        X_tick : list
            Labels for the x-axis.
        Day1_value : list
            Values for 1-day threshold.
        Day1_value_SNR : list
            Values for 1-day + SNR≥8 threshold.
        Name_subplot : list
            Titles for each subplot.
        Color : list
            Colors used for different thresholds.
        output_path : str
            Path to save the generated plot.
        """
        fig, axs = plt.subplots(5, 2, figsize=(50, 40))
        
        for i in range(10):
            row, col = i // 2, i % 2
            for j in range(len(Nb_std)):
                axs[row, col].plot(X_tick, Nb_binaries[j, i], ls='--', marker='x', markersize=10, color=Color[j], label=r'$N_{\sigma} = $'+str(Nb_std[j]))

            axs[row, col].axhline(y=Day1_value[i], color='black', linestyle='-.', label=r'$\Delta t = 1$ day')
            axs[row, col].axhline(y=Day1_value_SNR[i], color='purple', linestyle='-.', label=r'$\Delta t = 1$ day and SNR$\geq 8$')

            axs[row, col].set_title(Name_subplot[i])
            axs[row, col].set_ylabel('Nb Candidate', fontsize=20)
            axs[row, col].grid(True, which="both", ls="-")
            axs[row, col].legend()
            
            if row == 2:
                axs[row, col].set_xticks(X_tick)
                axs[row, col].set_xticklabels(X_tick, rotation=90)
            else:
                axs[row, col].set_xticklabels([])

        plt.tight_layout()
        if self.savefig: plt.savefig(os.path.join(output_path, "Compile_Nb_candidate.png"))
        if self.close: plt.close()

    def plot_relative_recovery(self, Nb_binaries, Max_candidate, Nb_std, X_tick, Day1_value, Day1_value_SNR, Name_subplot, Color, output_path):
        """
        Generates and saves the plot for the relative recovery rate.

        Parameters:
        ----------
        Nb_binaries : ndarray
            Array containing the number of binary candidates for each case.
        Max_candidate : list
            Maximum number of candidates for normalization.
        Nb_std : list
            List of standard deviation thresholds.
        X_tick : list
            Labels for the x-axis.
        Day1_value : list
            Values for 1-day threshold.
        Day1_value_SNR : list
            Values for 1-day + SNR≥8 threshold.
        Name_subplot : list
            Titles for each subplot.
        Color : list
            Colors used for different thresholds.
        output_path : str
            Path to save the generated plot.
        """
        fig, axs = plt.subplots(5, 2, figsize=(50, 40))
        
        for i in range(10):
            row, col = i // 2, i % 2
            for j in range(len(Nb_std)):
                axs[row, col].plot(X_tick, (Nb_binaries[j, i] / Max_candidate[i]) * 100, ls='--', marker='x', markersize=10, color=Color[j], label=r'$N_{\sigma} = $'+str(Nb_std[j]))

            axs[row, col].axhline(y=(Day1_value[i] / Max_candidate[i]) * 100, color='black', linestyle='-.', label=r'$\Delta t = 1$ day')
            axs[row, col].axhline(y=(Day1_value_SNR[i] / Max_candidate[i]) * 100, color='purple', linestyle='-.', label=r'$\Delta t = 1$ day and SNR$\geq 8$')

            axs[row, col].set_title(Name_subplot[i])
            axs[row, col].set_ylabel('Rate recovery in %', fontsize=20)
            axs[row, col].grid(True, which="both", ls="-")
            axs[row, col].legend()

            if row == 2:
                axs[row, col].set_xticks(X_tick)
                axs[row, col].set_xticklabels(X_tick, rotation=90)
            else:
                axs[row, col].set_xticklabels([])

        plt.tight_layout()
        if self.savefig: plt.savefig(os.path.join(output_path, "Compile_Relatif.png"))
        if self.close: plt.close()



    def plot_3sub_nb_candidates(self, Nb_binaries_3SUB, Nb_std, X_tick, Day1_value_3SUB, Day1_value_3SUB_SNR, Name_subplot_3SUB, Color, output_path):
        """
        Generates and saves the plot for the number of candidates in three-catalog comparisons.

        Parameters:
        ----------
        Nb_binaries_3SUB : ndarray
            Array containing the number of binary candidates for each case.
        Nb_std : list
            List of standard deviation thresholds.
        X_tick : list
            Labels for the x-axis.
        Day1_value_3SUB : list
            Values for the 1-day threshold.
        Day1_value_3SUB_SNR : list
            Values for the 1-day + SNR≥8 threshold.
        Name_subplot_3SUB : list
            Titles for each subplot.
        Color : list
            Colors used for different thresholds.
        output_path : str
            Path to save the generated plot.
        """
        fig, axs = plt.subplots(3, figsize=(40, 20))

        for i in range(len(Name_subplot_3SUB)):
            for j in range(len(Nb_std)):
                axs[i].plot(X_tick, Nb_binaries_3SUB[j, i], ls="--", marker="x", markersize=10, color=Color[j], label=r"$N_{\sigma} = $" + str(Nb_std[j]))

            axs[i].axhline(y=Day1_value_3SUB[i], color="black", linestyle="-.", label=r"$\Delta t = 1$ day")
            axs[i].axhline(y=Day1_value_3SUB_SNR[i], color="purple", linestyle="-.", label=r"$\Delta t = 1$ day and SNR$\geq 8$")

            axs[i].set_title(Name_subplot_3SUB[i])
            axs[i].set_ylabel("Nb Candidate", fontsize=20)
            axs[i].grid(True, which="both", ls="-")
            axs[i].legend()

            if i == 2:
                axs[i].set_xticks(X_tick)
                axs[i].set_xticklabels(X_tick, rotation=90)
            else:
                axs[i].set_xticklabels([])  

        plt.tight_layout()
        if self.savefig: plt.savefig(os.path.join(output_path, "3Sub_Compile_Nb_candidate.png"))
        if self.close: plt.close()

    def plot_3sub_relative_recovery(self, Nb_binaries_3SUB, Max_candidate_3SUB, Nb_std, X_tick, Day1_value_3SUB, Day1_value_3SUB_SNR, Name_subplot_3SUB, Color, output_path):
        """
        Generates and saves the plot for the relative recovery rate in three-catalog comparisons.

        Parameters:
        ----------
        Nb_binaries_3SUB : ndarray
            Array containing the number of binary candidates for each case.
        Max_candidate_3SUB : list
            Maximum number of candidates for normalization.
        Nb_std : list
            List of standard deviation thresholds.
        X_tick : list
            Labels for the x-axis.
        Day1_value_3SUB : list
            Values for the 1-day threshold.
        Day1_value_3SUB_SNR : list
            Values for the 1-day + SNR≥8 threshold.
        Name_subplot_3SUB : list
            Titles for each subplot.
        Color : list
            Colors used for different thresholds.
        output_path : str
            Path to save the generated plot.
        """
        fig, axs = plt.subplots(3, 1, figsize=(40, 20))

        for i in range(len(Name_subplot_3SUB)):
            for j in range(len(Nb_std)):
                axs[i].plot(X_tick, (Nb_binaries_3SUB[j, i] / Max_candidate_3SUB[i]) * 100, ls="--", marker="x", markersize=10, color=Color[j], label=r"$N_{\sigma} = $" + str(Nb_std[j]))

            axs[i].axhline(y=(Day1_value_3SUB[i] / Max_candidate_3SUB[i]) * 100, color="black", linestyle="-.", label=r"$\Delta t = 1$ day")
            axs[i].axhline(y=(Day1_value_3SUB_SNR[i] / Max_candidate_3SUB[i]) * 100, color="purple", linestyle="-.", label=r"$\Delta t = 1$ day and SNR$\geq 8$")

            axs[i].set_title(Name_subplot_3SUB[i])
            axs[i].set_ylabel("Rate recovery in %", fontsize=20)
            axs[i].grid(True, which="both", ls="-")
            axs[i].legend()

            if i == 2:  
                axs[i].set_xticks(X_tick)
                axs[i].set_xticklabels(X_tick, rotation=90)
            else:
                axs[i].set_xticklabels([])  

        plt.tight_layout()
        if self.savefig: plt.savefig(os.path.join(output_path, "3Sub_Compile_Relatif.png"))
        if self.close: plt.close()
        
    def plot_3sub_inj_nb_candidates(self, Nb_binaries_3SUB_INJ, Nb_std, X_tick, Day1_value_3SUB_INJ, Day1_value_3SUB_INJ_SNR, Name_subplot_3SUB_INJ, Color, output_path):
        """
        Generates and saves the plot for the number of candidates in three-catalog injection comparisons.

        Parameters:
        ----------
        Nb_binaries_3SUB_INJ : ndarray
            Array containing the number of binary candidates for each case.
        Nb_std : list
            List of standard deviation thresholds.
        X_tick : list
            Labels for the x-axis.
        Day1_value_3SUB_INJ : list
            Values for the 1-day threshold.
        Day1_value_3SUB_INJ_SNR : list
            Values for the 1-day + SNR≥8 threshold.
        Name_subplot_3SUB_INJ : list
            Titles for each subplot.
        Color : list
            Colors used for different thresholds.
        output_path : str
            Path to save the generated plot.
        """
        fig, axs = plt.subplots(3, figsize=(40, 20))

        for i in range(len(Name_subplot_3SUB_INJ)):
            for j in range(len(Nb_std)):
                axs[i].plot(X_tick, Nb_binaries_3SUB_INJ[j, i], ls="--", marker="x", markersize=10, color=Color[j], label=r"$N_{\sigma} = $" + str(Nb_std[j]))

            axs[i].axhline(y=Day1_value_3SUB_INJ[i], color="black", linestyle="-.", label=r"$\Delta t = 1$ day")
            axs[i].axhline(y=Day1_value_3SUB_INJ_SNR[i], color="purple", linestyle="-.", label=r"$\Delta t = 1$ day and SNR$\geq 8$")

            axs[i].set_title(Name_subplot_3SUB_INJ[i])
            axs[i].set_ylabel("Nb Candidate", fontsize=20)
            axs[i].grid(True, which="both", ls="-")
            axs[i].legend()

            if i == 2: 
                axs[i].set_xticks(X_tick)
                axs[i].set_xticklabels(X_tick, rotation=90)
            else:
                axs[i].set_xticklabels([]) 

        plt.tight_layout()
        if self.savefig: plt.savefig(os.path.join(output_path, "3Sub_INJ_Compile_Nb_candidate.png"))
        if self.close: plt.close()

    def plot_3sub_inj_relative_recovery(self, Nb_binaries_3SUB_INJ, Max_candidate_3SUB_INJ, Nb_std, X_tick, Day1_value_3SUB_INJ, Day1_value_3SUB_INJ_SNR, Name_subplot_3SUB_INJ, Color, output_path):
        """
        Generates and saves the plot for the relative recovery rate in three-catalog injection comparisons.

        Parameters:
        ----------
        Nb_binaries_3SUB_INJ : ndarray
            Array containing the number of binary candidates for each case.
        Max_candidate_3SUB_INJ : list
            Maximum number of candidates for normalization.
        Nb_std : list
            List of standard deviation thresholds.
        X_tick : list
            Labels for the x-axis.
        Day1_value_3SUB_INJ : list
            Values for the 1-day threshold.
        Day1_value_3SUB_INJ_SNR : list
            Values for the 1-day + SNR≥8 threshold.
        Name_subplot_3SUB_INJ : list
            Titles for each subplot.
        Color : list
            Colors used for different thresholds.
        output_path : str
            Path to save the generated plot.
        """
        fig, axs = plt.subplots(3, 1, figsize=(40, 20))

        for i in range(len(Name_subplot_3SUB_INJ)):
            for j in range(len(Nb_std)):
                axs[i].plot(X_tick, (Nb_binaries_3SUB_INJ[j, i] / Max_candidate_3SUB_INJ[i]) * 100, ls="--", marker="x", markersize=10, color=Color[j], label=r"$N_{\sigma} = $" + str(Nb_std[j]))

            axs[i].axhline(y=(Day1_value_3SUB_INJ[i] / Max_candidate_3SUB_INJ[i]) * 100, color="black", linestyle="-.", label=r"$\Delta t = 1$ day")
            axs[i].axhline(y=(Day1_value_3SUB_INJ_SNR[i] / Max_candidate_3SUB_INJ[i]) * 100, color="purple", linestyle="-.", label=r"$\Delta t = 1$ day and SNR$\geq 8$")

            axs[i].set_title(Name_subplot_3SUB_INJ[i])
            axs[i].set_ylabel("Rate recovery in %", fontsize=20)
            axs[i].grid(True, which="both", ls="-")
            axs[i].legend()

            if i == 2:
                axs[i].set_xticks(X_tick)
                axs[i].set_xticklabels(X_tick, rotation=90)
            else:
                axs[i].set_xticklabels([])  

        plt.tight_layout()
        if self.savefig: plt.savefig(os.path.join(output_path, "3Sub_INJ_Compile_Relatif.png"))
        if self.close: plt.close()        
