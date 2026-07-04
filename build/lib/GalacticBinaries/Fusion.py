import os
import pandas as pd
import numpy as np
import warnings
import matplotlib.pyplot as plt
from gbeval import GBEval
from numpy import array as ar
from numpy import sqrt 
from tqdm import tqdm
from ldc.common.series import XYZ2AET
from ldc.lisa.noise import AnalyticNoise
from ldc.waveform.fastGB import FastGB

class FusionProcessor:
    """
    A class to process, compare, and save fusion catalogs.
    """

    def __init__(self, workdir, src_folder, fusion_folder):
        """
        Initialize directories, configurations, and visualization settings.

        Parameters:
            workdir (str): Main working directory.
            src_folder (str): Source folder for figures.
            fusion_folder (str): Folder for fusion results.
        """
        self.workdir = workdir
        self.src_folder = src_folder
        self.fusion_folder = fusion_folder
        self.load_data_folder = os.path.join(workdir, "DATA_error_from_posterior")

        self._set_visualization_params()

        self.nb_std = [5, 3, 2, 1]
        self.params = ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']
        self.string_params = [
            r'Frequency in Hz', r'${\\cal A}$', r'$\\dot{f}$ in Hz.s$^{-1}$',
            r'Ecliptic Latitude $\\lambda$ in rad', r'Ecliptic Longitude $\\beta$ in rad',
            r'$\\iota$ in rad', r'Initial Phase $\\phi_0$', r'Polarization $\\Psi$'
        ]
        self.short_string_params = [r'f', r'${\\cal A}$', r'$\\dot{f}$', r'$\\lambda$', r'$\\beta$', r'$\\iota$', r'$\\phi_0$', r'$\\Psi$']
        self.colors = ['C0', 'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7']

    def _set_visualization_params(self):
        """
        Set up default visualization parameters for plots.
        """
        cmap = plt.get_cmap("tab10")
        warnings.filterwarnings("ignore", category=UserWarning)
        plt.rcParams.update({'font.size': 18})
        plt.rcParams['text.latex.preamble'] = [r'\\usepackage{calrsfs}']
        plt.rcParams['text.usetex'] = True
        plt.rcParams['figure.figsize'] = (20, 12)
        plt.rcParams['tk.window_focus'] = False
        plt.ion()

    def load_catalog(self, filename, evaluator):
        """
        Load or generate a catalog from a CSV file.

        Parameters:
            filename (str): Name of the CSV file.
            evaluator (GBEval): Evaluator for loading data if the file doesn't exist.

        Returns:
            pd.DataFrame: Catalog data.
        """
        filepath = os.path.join(self.load_data_folder, filename)
        if os.path.exists(filepath):
            return pd.read_csv(filepath)
        data = evaluator.sub_cat
        catalog = [
            {
                'Frequency': data['Frequency'][i],
                'Amplitude': data['Amplitude'][i],
                'fdot': data['FrequencyDerivative'][i],
                'lat': data['EclipticLatitude'][i],
                'lon': data['EclipticLongitude'][i],
                'iota': data['Inclination'][i],
                'phi': data['InitialPhase'][i],
                'Pol': data['Polarization'][i],
                'Error_Frequency': data['Frequency_error'][i],
                'Error_Amplitude': data['Amplitude_error'][i],
                'Error_fdot': data['FrequencyDerivative_error'][i],
                'Error_lat': data['EclipticLatitude_error'][i],
                'Error_lon': data['EclipticLongitude_error'][i],
                'Error_iota': data['Inclination_error'][i],
                'Error_phi': data['InitialPhase_error'][i],
                'Error_Pol': data['Polarization_error'][i],
                'SNR': data['snr'][i]
            } for i in range(len(data['Frequency']))
        ]
        catalog.to_csv(filepath, index=False)
        return catalog
        
    def load_catalog_injection(self, filename, evaluator):
        """
        Load or generate injection catalog from a CSV file.

        Parameters:
            filename (str): Name of the CSV file.
            evaluator (GBEval): Evaluator for loading data if the file doesn't exist.

        Returns:
            pd.DataFrame: Catalog data.
        """
        filepath = os.path.join(self.load_data_folder, filename)
        if os.path.exists(filepath):
            return pd.read_csv(filepath)
        data = evaluator.sub_cat
        catalog = [
            {
                'Frequency': data['Frequency'][i],
                'Amplitude': data['Amplitude'][i],
                'fdot': data['FrequencyDerivative'][i],
                'lat': data['EclipticLatitude'][i],
                'lon': data['EclipticLongitude'][i],
                'iota': data['Inclination'][i],
                'phi': data['InitialPhase'][i],
                'Pol': data['Polarization'][i],
                'Error_Frequency': 0,
                'Error_Amplitude': 0,
                'Error_fdot': 0,
                'Error_lat': 0,
                'Error_lon': 0,
                'Error_iota': 0,
                'Error_phi': 0,
                'Error_Pol': 0,
                'SNR': data['snr'][i]
            } for i in range(len(data['Frequency']))
        ]
        catalog.to_csv(filepath, index=False)
        return catalog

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
                    'SNR': snr[i]} for i in range(len(freq))]
        df_catalog = pd.DataFrame(catalog)
        if not os.path.exists(catalog_file) or not any("Shapiro" in key for key in npz_file.keys()):
            df_catalog.to_csv(catalog_file, index=False)
        return catalog

    def process_injection(self, folder):
        """
        Process injection data from a given folder.

        Parameters:
        - data_folder (str): Path to the folder containing injection data.

        Returns:
        - list: A catalogue of injection data as a list of dictionaries.
        """
        injection_file = os.path.join(folder, 'Full_SNR_reduce.csv')
        if os.path.exists(injection_file):
            npz_file_INJ = pd.read_csv(injection_file)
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
            print("Injection data not found!")
            return []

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

        return catalogue_INJ
        
    def S2forINJ(self, index, dfINJ):
        """
        Convert data for an injection at a specific index.

        Parameters:
            index (int): Index of the data in the injection DataFrame.
            dfINJ (pd.DataFrame): DataFrame containing injection data.

        Returns:
            dict: Converted data for the specified injection.
        """
        return {
            'Amplitude': dfINJ['Amplitude'][index],
            'EclipticLatitude': dfINJ['lat'][index],
            'EclipticLongitude': dfINJ['lon'][index],
            'Frequency': dfINJ['Frequency'][index],
            'FrequencyDerivative': dfINJ['fdot'][index],
            'Inclination': dfINJ['iota'][index],
            'InitialPhase': dfINJ['phi'][index],
            'Polarization': dfINJ['Pol'][index],
            'type': 'inj',
            'snr': dfINJ['SNR'][index]
        }

    def S2forCat(self, Cat, index):
        """
        Convert data for a catalog entry at a specific index.

        Parameters:
            Cat (pd.DataFrame): DataFrame containing catalog data.
            index (int): Index of the data in the catalog.

        Returns:
            dict: Converted data for the specified catalog entry.
        """
        return {
            'Amplitude': Cat['Amplitude'][index],
            'EclipticLatitude': Cat['lat'][index],
            'EclipticLongitude': Cat['lon'][index],
            'Frequency': Cat['Frequency'][index],
            'FrequencyDerivative': Cat['fdot'][index],
            'Inclination': Cat['iota'][index],
            'InitialPhase': Cat['phi'][index],
            'Polarization': Cat['Pol'][index],
            'type': 'Cat',
            'snr': Cat['SNR'][index]
        }


    def compare_catalogs(self, catalog1, catalog2, params, nb_std):
        """
        Compare two catalogs based on given parameters and threshold.

        Parameters:
            catalog1 (pd.DataFrame): First catalog.
            catalog2 (pd.DataFrame): Second catalog.
            params (list): List of parameters to compare.
            nb_std (int): Number of standard deviations for the threshold.

        Returns:
            pd.DataFrame: Comparison results.
        """
        results = []
        for _, row1 in catalog1.iterrows():
            for _, row2 in catalog2.iterrows():
                if all(self._check_overlap(row1[param], row1[f"Error_{param}"], row2[param], row2[f"Error_{param}"], nb_std) for param in params):
                    results.append(self._average_rows(row1, row2))
        return pd.DataFrame(results)

    def _check_overlap(self, val1, err1, val2, err2, nb_std):
        """
        Check if two values with their respective errors overlap.

        Parameters:
            val1, val2 (float): Central values.
            err1, err2 (float): Associated errors.
            nb_std (int): Standard deviation multiplier.

        Returns:
            bool: True if overlap exists, otherwise False.
        """
        return abs(val1 - val2) <= nb_std * (err1 + err2) / 2

    def _average_rows(self, row1, row2):
        """
        Compute the average of parameters from two rows.

        Parameters:
            row1, row2 (pd.Series): Rows to merge.

        Returns:
            dict: Merged row parameters.
        """
        return {
            param: (row1[param] + row2[param]) / 2 for param in row1.index if not param.startswith('Error_')
        } | {
            f"Error_{param}": (row1[f"Error_{param}"] + row2[f"Error_{param}"]) / 2 for param in row1.index if param.startswith('Error_')
        }

    def latex_from_parameter_name(self, param_string):
        """
        Get the LaTeX representation of a parameter.

        Parameters:
            param_string (str): Parameter name.

        Returns:
            str: LaTeX representation.
        """
        index = self.params.index(param_string)
        return self.short_string_params[index]

    def name_to_df(self, name):
        """
        Map a name to the corresponding DataFrame.

        Parameters:
            name (str): Name of the dataset.

        Returns:
            pd.DataFrame: Corresponding dataset.
        """
        if name == 'ETH':
            return self.df_eth
        elif name == 'APC':
            return self.df_apc
        elif name == 'USA':
            return self.df_usa
        elif name == 'AEI':
            return self.df_aei
        elif name == 'GEE':
            return self.df_gee
        else:
            print('Undefined')

    def team_to_name(self, team):
        """
        Map a team to its name.

        Parameters:
            team (str): Team identifier.

        Returns:
            str: Team name.
        """
        if team == self.gb_eth.team:
            return 'ETH'
        elif team == self.gb_apc.team:
            return 'APC'
        elif team == self.gb_usa.team:
            return 'USA'
        elif team == self.gb_aei.team:
            return 'AEI'
        elif team == self.gb_gee.team:
            return 'GEE'
        else:
            print('Undefined')

    def scale_params_error(self, param):
        """
        Set the scale for plots based on the parameter type.

        Parameters:
            param (str): Parameter name.
        """
        if param in ['fdot', 'Frequency', 'Amplitude']:
            plt.xscale('log')
            plt.yscale('log')
        elif param in ['lat', 'lon', 'iota', 'phi', 'Pol']:
            plt.xscale('linear')
            plt.yscale('log')
        if param == 'Amplitude':
            plt.xlim((1e-26, 1e-19))

    def scale_params(self, param):
        """
        Set the scale for both axes based on the parameter type.

        Parameters:
            param (str): Parameter name.
        """
        if param in ['fdot', 'Frequency', 'Amplitude']:
            plt.xscale('log')
            plt.yscale('log')
        elif param in ['lat', 'lon', 'iota', 'phi', 'Pol']:
            plt.xscale('linear')
            plt.yscale('linear')
        if param == 'Amplitude':
            plt.xlim((1e-26, 1e-19))
            plt.ylim((1e-26, 1e-19))

    def check_overlap(self, interval1, interval2):
        """
        Check if two intervals overlap.

        Parameters:
            interval1 (tuple): Center and error of the first interval.
            interval2 (tuple): Center and error of the second interval.

        Returns:
            bool: True if intervals overlap, otherwise False.
        """
        center1, error1 = interval1
        center2, error2 = interval2
        return ((center1 + error1) >= (center2 - error2)) and ((center2 + error2) >= (center1 - error1))
        
    def find_duplicates(self, lst):
        """
        Find duplicate elements in a list and their indices.

        Parameters:
            lst (list): List of elements.

        Returns:
            dict: A dictionary where keys are duplicate elements and values are lists of their indices.
        """
        duplicates = {}
        for i, number in enumerate(lst):
            if lst.count(number) > 1:
                if number not in duplicates:
                    duplicates[number] = [i]
                else:
                    duplicates[number].append(i)
        return duplicates           
                    
    def STD12(self, STD1, STD2):
        """
        Calculate the combined standard deviation of two values.

        Parameters:
            STD1 (float): Standard deviation of the first value.
            STD2 (float): Standard deviation of the second value.

        Returns:
            float: Combined standard deviation.
        """
        return np.sqrt(STD1**2 + STD2**2) / np.sqrt(2)    
        
    def upperlimit(self, mean1, std1, mean2, std2):
        """
        Calculate the lower limit of two intervals.

        Parameters:
            mean1, mean2 (float): Means of the two intervals.
            std1, std2 (float): Standard deviations of the two intervals.

        Returns:
            float: Lower limit.
        """
        return max(mean1 - std1, mean2 - std2)     
                   
    def lowerlimit(self, mean1, std1, mean2, std2):
        """
        Calculate the upper limit of two intervals.

        Parameters:
            mean1, mean2 (float): Means of the two intervals.
            std1, std2 (float): Standard deviations of the two intervals.

        Returns:
            float: Upper limit.
        """
        return max(mean1 + std1, mean2 + std2)    
                                          
    def Mean_STD_Cat(self, input_cat1, input_cat2):
        """
        Calculate the mean and combined standard deviations of two catalogs.

        Parameters:
            input_cat1 (dict): First catalog entry with its parameters and errors.
            input_cat2 (dict): Second catalog entry with its parameters and errors.

        Returns:
            dict: Merged catalog entry with mean values, combined errors, and limits.
        """
        return {
            'Frequency': np.mean([input_cat1['Frequency'], input_cat2['Frequency']]), 
            'Amplitude': np.mean([input_cat1['Amplitude'], input_cat2['Amplitude']]), 
            'fdot': np.mean([input_cat1['fdot'], input_cat2['fdot']]), 
            'lon': np.mean([input_cat1['lon'], input_cat2['lon']]), 
            'lat': np.mean([input_cat1['lat'], input_cat2['lat']]), 
            'iota': np.mean([input_cat1['iota'], input_cat2['iota']]), 
            'phi': np.mean([input_cat1['phi'], input_cat2['phi']]), 
            'Pol': np.mean([input_cat1['Pol'], input_cat2['Pol']]), 
            'Error_Frequency': self.STD12(input_cat1['Error_Frequency'], input_cat2['Error_Frequency']),
            'Error_Amplitude': self.STD12(input_cat1['Error_Amplitude'], input_cat2['Error_Amplitude']),
            'Error_fdot': self.STD12(input_cat1['Error_fdot'], input_cat2['Error_fdot']), 
            'Error_lon': self.STD12(input_cat1['Error_lon'], input_cat2['Error_lon']),
            'Error_lat': self.STD12(input_cat1['Error_lat'], input_cat2['Error_lat']), 
            'Error_iota': self.STD12(input_cat1['Error_iota'], input_cat2['Error_iota']),
            'Error_phi': self.STD12(input_cat1['Error_phi'], input_cat2['Error_phi']),
            'Error_Pol': self.STD12(input_cat1['Error_Pol'], input_cat2['Error_Pol']),
            'upperlimit_Frequency': self.upperlimit(input_cat1['Frequency'], input_cat1['Error_Frequency'], input_cat2['Frequency'], input_cat2['Error_Frequency']), 
            'upperlimit_Amplitude': self.upperlimit(input_cat1['Amplitude'], input_cat1['Error_Amplitude'], input_cat2['Amplitude'], input_cat2['Error_Amplitude']), 
            'upperlimit_fdot': self.upperlimit(input_cat1['fdot'], input_cat1['Error_fdot'], input_cat2['fdot'], input_cat2['Error_fdot']),
            'upperlimit_lon': self.upperlimit(input_cat1['lon'], input_cat1['Error_lon'], input_cat2['lon'], input_cat2['Error_lon']),
            'upperlimit_lat': self.upperlimit(input_cat1['lat'], input_cat1['Error_lat'], input_cat2['lat'], input_cat2['Error_lat']),
            'upperlimit_iota': self.upperlimit(input_cat1['iota'], input_cat1['Error_iota'], input_cat2['iota'], input_cat2['Error_iota']),
            'upperlimit_phi': self.upperlimit(input_cat1['phi'], input_cat1['Error_phi'], input_cat2['phi'], input_cat2['Error_phi']),
            'upperlimit_Pol': self.upperlimit(input_cat1['Pol'], input_cat1['Error_Pol'], input_cat2['Pol'], input_cat2['Error_Pol']),
            'lowerlimit_Frequency': self.lowerlimit(input_cat1['Frequency'], input_cat1['Error_Frequency'], input_cat2['Frequency'], input_cat2['Error_Frequency']), 
            'lowerlimit_Amplitude': self.lowerlimit(input_cat1['Amplitude'], input_cat1['Error_Amplitude'], input_cat2['Amplitude'], input_cat2['Error_Amplitude']), 
            'lowerlimit_fdot': self.lowerlimit(input_cat1['fdot'], input_cat1['Error_fdot'], input_cat2['fdot'], input_cat2['Error_fdot']),
            'lowerlimit_lon': self.lowerlimit(input_cat1['lon'], input_cat1['Error_lon'], input_cat2['lon'], input_cat2['Error_lon']),
            'lowerlimit_lat': self.lowerlimit(input_cat1['lat'], input_cat1['Error_lat'], input_cat2['lat'], input_cat2['Error_lat']),
            'lowerlimit_iota': self.lowerlimit(input_cat1['iota'], input_cat1['Error_iota'], input_cat2['iota'], input_cat2['Error_iota']),
            'lowerlimit_phi': self.lowerlimit(input_cat1['phi'], input_cat1['Error_phi'], input_cat2['phi'], input_cat2['Error_phi']),
            'lowerlimit_Pol': self.lowerlimit(input_cat1['Pol'], input_cat1['Error_Pol'], input_cat2['Pol'], input_cat2['Error_Pol']),
            'SNR': np.mean([input_cat1['SNR'], input_cat2['SNR']])
        }

                
    def delatedmultiple(self, srcload, levelFusion):
        """
        Remove duplicate entries from the catalog based on overlap criteria.

        Parameters:
            srcload (str): Path to the catalog file.
            levelFusion (str): Fusion level ('1_2' or '12_3').

        The modified catalog is saved back to the same file.
        """
        Cat = pd.read_csv(srcload)
        if levelFusion == '1_2':
            Index = list(Cat['Index_cat_2'])
            Overlap = list(Cat['Overlap_1_2'])
        elif levelFusion == '12_3':
            Index = list(Cat['Index_cat_3'])
            Overlap = list(Cat['Overlap_12_3'])
            Overlap2 = list(Cat['Overlap_1_2'])
        else:
            raise ValueError("Invalid levelFusion. Expected '1_2' or '12_3'.")

        multiple = self.find_duplicates(Index)
        for i in tqdm(range(len(Cat)), desc="Processing duplicates"):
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
                    
    def make_plot_1_2(self, srcsave, catalogue_1, name_1, catalogue_2, name_2, catalogue_1_2, save_string):      
        """
        Generate and save plots comparing two catalogs and their fusion results.

        Parameters:
            srcsave (str): Path to save the plots.
            catalogue_1 (list): First catalog.
            name_1 (str): Name of the first catalog.
            catalogue_2 (list): Second catalog.
            name_2 (str): Name of the second catalog.
            catalogue_1_2 (list): Fused catalog.
            save_string (str): Suffix for saved plot filenames.
        """
        df = pd.DataFrame(catalogue_1_2)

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
        plt.scatter(freq_1, Amp_1, marker='.', color='r', label=name_1 + " Nb: " + str(len(freq_1)))
        plt.scatter(freq_2, Amp_2, marker='.', color='b', label=name_2 + " Nb: " + str(len(freq_2)))
        plt.scatter(freq_1_2, Amp_1_2, marker='x', color='g', label=name_1 + ' and ' + name_2 + " Nb: " + str(len(freq_1_2)))
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'Frequency [Hz]')
        plt.ylabel(r'${\cal A}$')
        plt.legend()
        plt.savefig(srcsave + '/Figure/' + save_string + '.png')
        plt.close()
        
        fig = plt.figure(figsize=(15, 10))
        plt.scatter(freq_1, Amp_1, marker='.', color='r', label=name_1 + " Nb: " + str(len(freq_1)))
        plt.scatter(freq_2, Amp_2, marker='.', color='b', label=name_2 + " Nb: " + str(len(freq_2)))
        if len(df) != 0:
            plt.scatter(df['Frequency'], df['Amplitude'], c=colors, cmap='viridis', alpha=0.7, label=name_1 + ' and ' + name_2 + " Nb: " + str(len(freq_1_2)))
            cbar = plt.colorbar()
            cbar.set_label(r'${\cal O}$('+name_1 +', '+name_2 +r')')
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'Frequency [Hz]')
        plt.ylabel(r'${\cal A}$')
        plt.legend()
        plt.savefig(srcsave + '/Overlap/Overlap_' + save_string + '.png')
        plt.close()

        if len(df) != 0:
            fig, axs = plt.subplots(3, 3, figsize=(30, 20))
            plt.suptitle(name_1 + ' and ' + name_2 + " Nb: " + str(len(freq_1_2)), fontsize=20)
            for i in range(8):
                row, col = i // 3, i % 3
                params_1 = np.array([[entry[self.params[i]] for entry in catalogue_1][j] for j in Index_1])
                Delta_params_1 = np.array([[entry[f'Error_{self.params[i]}'] for entry in catalogue_1][j] for j in Index_1])
                params_2 = np.array([[entry[self.params[i]] for entry in catalogue_2][j] for j in Index_2])
                Delta_params_2 = np.array([[entry[f'Error_{self.params[i]}'] for entry in catalogue_2][j] for j in Index_2])
                if self.params[i] == 'fdot':
                    axs[row, col].errorbar(abs(params_1), abs(params_2), xerr=Delta_params_1, yerr=Delta_params_2, fmt='.', color=self.colors[i], markersize=2, capsize=3, label=self.string_params[i])
                else:
                    axs[row, col].errorbar(params_1, params_2, xerr=Delta_params_1, yerr=Delta_params_2, fmt='.', color=self.colors[i], markersize=2, capsize=3, label=self.string_params[i])
                if self.params[i] in ['fdot', 'Frequency', 'Amplitude']:
                    axs[row, col].set_xscale('log')
                    axs[row, col].set_yscale('log')
                elif self.params[i] in ['lat', 'lon', 'iota', 'phi', 'Pol']:
                    axs[row, col].set_xscale('linear')
                    axs[row, col].set_yscale('linear')
                if self.params[i] == 'Amplitude':
                    axs[row, col].set_xlim((1e-26, 1e-19))
                    axs[row, col].set_ylim((1e-26, 1e-19))
                axs[row, col].set_title(f'Parameters : {self.params[i]}')
                axs[row, col].set_xlabel(self.string_params[i] + ' ' + name_1, fontsize=20)
                axs[row, col].set_ylabel(self.string_params[i] + ' ' + name_2, fontsize=20)
                axs[row, col].grid(True, which="both", ls="-")

            fig.delaxes(axs[2, 2])
            fig.legend(loc='lower right', fontsize=30)
            plt.tight_layout()
            plt.savefig(srcsave + '/VSparams/VSparams_' + save_string + '.png')
            plt.close()

            fig, axs = plt.subplots(3, 3, figsize=(40, 20))
            plt.suptitle(name_1 + ' and ' + name_2 + " Nb: " + str(len(freq_1_2)), fontsize=20)
            for i in range(8):
                row, col = i // 3, i % 3
                params_1 = np.array([[entry[self.params[i]] for entry in catalogue_1][j] for j in Index_1])
                params_2 = np.array([[entry[self.params[i]] for entry in catalogue_2][j] for j in Index_2])
                if self.params[i] == 'fdot':
                    sc = axs[row, col].scatter(abs(params_1), abs((params_1 - params_2) / params_1), c=colors, cmap='viridis', alpha=0.7, label=self.string_params[i])
                else:
                    sc = axs[row, col].scatter(params_1, abs((params_1 - params_2) / params_1), c=colors, cmap='viridis', alpha=0.7, label=self.string_params[i])
                if self.params[i] in ['fdot', 'Frequency', 'Amplitude']:
                    axs[row, col].set_xscale('log')
                    axs[row, col].set_yscale('log')
                elif self.params[i] in ['lat', 'lon', 'iota', 'phi', 'Pol']:
                    axs[row, col].set_xscale('linear')
                    axs[row, col].set_yscale('log')
                if self.params[i] == 'Amplitude':
                    axs[row, col].set_xlim((1e-26, 1e-19))
                axs[row, col].set_title(f'Parameters : {self.params[i]}')
                axs[row, col].set_xlabel(self.string_params[i], fontsize=20)
                axs[row, col].set_ylabel(r'Relative error ' + self.string_params[i])
                axs[row, col].grid(True, which="both", ls="-")
            plt.tight_layout()
            cbar = fig.colorbar(sc, ax=axs[0:, :], location='right')
            cbar.set_label(r'${\cal O}$(' + name_1 + ', ' + name_2 + r')')
            fig.delaxes(axs[2, 2])
            plt.savefig(srcsave + '/Error/Error_' + save_string + '.png')
            plt.close()                    
                    
    def Patch_Index_Overlap(self, src_catalogue_12, src_catalogue_12_3):
        """
        Update the overlap and index data in the secondary catalog based on the primary catalog.

        Parameters:
            src_catalogue_12 (str): Path to the primary catalog (12).
            src_catalogue_12_3 (str): Path to the secondary catalog (12_3).
        """
        npz_file_12 = pd.read_csv(src_catalogue_12)
        npz_file_12_3 = pd.read_csv(src_catalogue_12_3)

        Overlap_1_2 = npz_file_12['Overlap_1_2']
        Index_cat_1 = npz_file_12['Index_cat_1']
        Index_cat_2 = npz_file_12['Index_cat_2']

        Index_cat_12 = npz_file_12_3['Index_cat_12']

        npz_file_12_3['Overlap_1_2'] = np.array(Overlap_1_2)[Index_cat_12]
        npz_file_12_3['Index_cat_1'] = np.array(Index_cat_1)[Index_cat_12]
        npz_file_12_3['Index_cat_2'] = np.array(Index_cat_2)[Index_cat_12]

        npz_file_12_3.to_csv(src_catalogue_12_3, index=False)                

    def make_plot_12_3(self, srcsave, src_catalogue_12, name_12, catalogue_3, name_3, catalogue_12_3, save_string):    
        """
        Generate and save plots comparing the fused catalog with a third catalog.

        Parameters:
            srcsave (str): Path to save the plots.
            src_catalogue_12 (str): Path to the primary fused catalog.
            name_12 (str): Combined name of the first two catalogs.
            catalogue_3 (list): Third catalog.
            name_3 (str): Name of the third catalog.
            catalogue_12_3 (list): Combined catalog after fusion with the third catalog.
            save_string (str): Suffix for saved plot filenames.
        """
        pos_ = name_12.index('_')
        name_1 = name_12[:pos_]
        name_2 = name_12[(pos_ + 1):]
        df = pd.DataFrame(catalogue_12_3)
        df12 = pd.read_csv(src_catalogue_12)
        
        freq_12_3 = list(df['Frequency'])
        Amp_12_3 = list(df['Amplitude'])

        freq_12 = list(df12['Frequency'])
        Amp_12 = list(df12['Amplitude'])

        freq_3 = [entry['Frequency'] for entry in catalogue_3]
        Amp_3 = [entry['Amplitude'] for entry in catalogue_3]

        Index_12 = df['Index_cat_12']
        Index_3 = df['Index_cat_3']
        colors = df['Overlap_12_3']

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(freq_12, Amp_12, marker='.', color='r', label=name_12 + " Nb: " + str(len(freq_12)))
        plt.scatter(freq_3, Amp_3, marker='.', color='b', label=name_3 + " Nb: " + str(len(freq_3)))
        plt.scatter(freq_12_3, Amp_12_3, marker='x', color='g', label=name_12 + ' and ' + name_3 + " Nb: " + str(len(freq_12_3)))
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'Frequency [Hz]')
        plt.ylabel(r'${\\cal A}$')
        plt.legend()
        plt.savefig(srcsave + '/Figure/' + save_string + '.png')
        plt.close()

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(freq_12, Amp_12, marker='.', color='r', label=name_12 + " Nb: " + str(len(freq_12)))
        plt.scatter(freq_3, Amp_3, marker='.', color='b', label=name_3 + " Nb: " + str(len(freq_3)))
        plt.scatter(df['Frequency'], df['Amplitude'], c=colors, cmap='viridis', alpha=0.7, label=name_1 + ' and ' + name_2 + " Nb: " + str(len(freq_12_3)))
        cbar = plt.colorbar()
        cbar.set_label(r'${\\cal O}$(' + name_12 + ', ' + name_3 + r')')
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'Frequency [Hz]')
        plt.ylabel(r'${\\cal A}$')
        plt.legend()
        plt.savefig(srcsave + '/Overlap/Overlap_' + save_string + '.png')
        plt.close()

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(name_12 + ' and ' + name_3 + " Nb: " + str(len(freq_12_3)), fontsize=20)
        for i in range(8):
            row, col = i // 3, i % 3
            params_12 = df12[self.params[i]][Index_12]
            Delta_params_12 = df12[f'Error_{self.params[i]}'][Index_12]
            params_3 = np.array([[entry[self.params[i]] for entry in catalogue_3][j] for j in Index_3])
            Delta_params_3 = np.array([[entry[f'Error_{self.params[i]}'] for entry in catalogue_3][j] for j in Index_3])
            axs[row, col].errorbar(params_12, params_3, xerr=Delta_params_12, yerr=Delta_params_3, fmt='.', color=self.colors[i], markersize=2, capsize=3, label=self.string_params[i])
            if self.params[i] in ['fdot', 'Frequency', 'Amplitude']:
                axs[row, col].set_xscale('log')
                axs[row, col].set_yscale('log')
            elif self.params[i] in ['lat', 'lon', 'iota', 'phi', 'Pol']:
                axs[row, col].set_xscale('linear')
                axs[row, col].set_yscale('linear')
            if self.params[i] == 'Amplitude':
                axs[row, col].set_xlim((1e-26, 1e-19))
                axs[row, col].set_ylim((1e-26, 1e-19))
            axs[row, col].set_title(f'Parameters : {self.params[i]}')
            axs[row, col].set_xlabel(self.string_params[i] + ' ' + name_12, fontsize=20)
            axs[row, col].set_ylabel(self.string_params[i] + ' ' + name_3, fontsize=20)
            axs[row, col].grid(True, which="both", ls="-")

        fig.delaxes(axs[2, 2])
        fig.legend(loc='lower right', fontsize=30)
        plt.tight_layout()
        plt.savefig(srcsave + '/VSparams/VSparams_' + save_string + '.png')
        plt.close()

        fig, axs = plt.subplots(3, 3, figsize=(40, 20))
        plt.suptitle(name_12 + ' and ' + name_3 + " Nb: " + str(len(freq_12_3)), fontsize=20)
        for i in range(8):
            row, col = i // 3, i % 3
            params_12 = df12[self.params[i]][Index_12]
            params_3 = np.array([[entry[self.params[i]] for entry in catalogue_3][j] for j in Index_3])
            sc = axs[row, col].scatter(params_12, abs((params_12 - params_3) / params_12), c=colors, cmap='viridis', alpha=0.7, label=self.string_params[i])
            if self.params[i] in ['fdot', 'Frequency', 'Amplitude']:
                axs[row, col].set_xscale('log')
                axs[row, col].set_yscale('log')
            elif self.params[i] in ['lat', 'lon', 'iota', 'phi', 'Pol']:
                axs[row, col].set_xscale('linear')
                axs[row, col].set_yscale('log')
            if self.params[i] == 'Amplitude':
                axs[row, col].set_xlim((1e-26, 1e-19))
            axs[row, col].set_title(f'Parameters : {self.params[i]}')
            axs[row, col].set_xlabel(self.string_params[i], fontsize=20)
            axs[row, col].set_ylabel(r'Relative error ' + self.string_params[i])
            axs[row, col].grid(True, which="both", ls="-")
        plt.tight_layout()
        cbar = fig.colorbar(sc, ax=axs[0:, :], location='right')
        cbar.set_label(r'${\\cal O}$(' + name_12 + ', ' + name_3 + r')')
        fig.delaxes(axs[2, 2])
        plt.savefig(srcsave + '/Error/Error_' + save_string + '.png')
        plt.close()


    def compare_catalogs_overlap(self, catalogue_1, name_1, gb1, catalogue_2, name_2, gb2, Params_set, Nb_std, save_name, segment_cat_1=None, thresh=0.1):
        """
        Compare two catalogs based on specified parameters and thresholds, and save the resulting data.

        Parameters:
            catalogue_1 (list): First catalog.
            name_1 (str): Name of the first catalog.
            gb1 (object): GB object associated with the first catalog.
            catalogue_2 (list): Second catalog.
            name_2 (str): Name of the second catalog.
            gb2 (object): GB object associated with the second catalog.
            Params_set (list): List of parameters for comparison.
            Nb_std (int): Number of standard deviations for the comparison threshold.
            save_name (str): Name for saving the resulting file.
            segment_cat_1 (tuple, optional): Segment range for the first catalog. Defaults to None.
            thresh (float, optional): Overlap threshold. Defaults to 0.1.
        """
        if segment_cat_1 is None:
            min_segment_cat_1 = 0
            max_segment_cat_1 = len(catalogue_1) + 1
        else:
            min_segment_cat_1 = segment_cat_1[0]
            max_segment_cat_1 = segment_cat_1[1]

        catalogue_1 = catalogue_1[min_segment_cat_1:max_segment_cat_1]
        dfCat1 = pd.DataFrame(catalogue_1)
        dfCat2 = pd.DataFrame(catalogue_2)
        injection = name_2 == 'Injection'
        Verification = name_2 == 'Verification'

        Overlap_1_2 = []
        Index_cat_1, Index_cat_2 = [], []
        save_string = '_'.join([params[:3] for params in Params_set]) + '_' + name_1 + '_' + name_2
        catalogue_1_2 = []
        i1 = 0

        for input_cat1 in tqdm(catalogue_1, desc='Comparing ' + name_1 + ' with ' + name_2):
            pGB1 = self.S2forCat(dfCat1, i1)
            A, E, T = XYZ2AET(*gb1.GB.get_fd_tdixyz(template=pGB1, oversample=2))
            list_2, Overlap2, Cat_1_2_k = [], [], []
            i2 = 0

            for input_cat2 in catalogue_2:
                conditions_met = all(
                    self.check_overlap(
                        [input_cat1[params], Nb_std * input_cat1[f'Error_{params}']],
                        [input_cat2[params], Nb_std * input_cat2[f'Error_{params}']]
                    ) for params in Params_set
                )
                if conditions_met:
                    list_2.append(i2)
                    Cat_1_2_k.append(self.Mean_STD_Cat(input_cat1, input_cat2))
                i2 += 1

            for k in list_2:
                if injection:
                    pGB2 = self.S2forINJ(k, dfCat2)
                elif Verification:
                    pGB2 = self.S2forVGB(k)
                else:
                    pGB2 = self.S2forCat(dfCat2, k)

                olap = gb1.compute_overlap(pGB1, pGB2, A1=A, E1=E, oversample=2)
                Overlap2.append(olap)

            if len(list_2) != 0:
                max_overlap_index = Overlap2.index(max(Overlap2))
                max_overlap_value = max(Overlap2)
                if max_overlap_value >= thresh:
                    Overlap_1_2.append(max_overlap_value)
                    Index_cat_1.append(i1)
                    Index_cat_2.append(list_2[max_overlap_index])
                    catalogue_1_2.append(Cat_1_2_k[max_overlap_index])
            i1 += 1

        srcsave = self.fusion_folder + '/' + str(Nb_std) + 'STD/' + save_name
        df = pd.DataFrame(catalogue_1_2)
        df['Overlap_1_2'] = Overlap_1_2
        df['Index_cat_1'] = Index_cat_1
        df['Index_cat_2'] = Index_cat_2
        df.to_csv(srcsave + '/Data/' + save_string + '.csv', index=False)

    def compare_catalogs_overlap_Only(self, catalogue_1, name_1, gb1, catalogue_2, name_2, gb2, Params_set, save_name, snrthresh=0, thresh=0.1):
        """
        Compare two catalogs with specific parameters and thresholds, saving the results.

        Parameters:
            catalogue_1 (list): First catalog.
            name_1 (str): Name of the first catalog.
            gb1 (object): GB object for the first catalog.
            catalogue_2 (list): Second catalog.
            name_2 (str): Name of the second catalog.
            gb2 (object): GB object for the second catalog.
            Params_set (list): Parameters to compare.
            save_name (str): Name for saving the results.
            snrthresh (int, optional): Minimum SNR threshold. Defaults to 0.
            thresh (float, optional): Overlap threshold. Defaults to 0.1.
        """
        dfCat1 = pd.DataFrame(catalogue_1)
        dfCat2 = pd.DataFrame(catalogue_2)
        delta_f = 1e-5
        injection = name_2 == 'Injection'
        Verification = name_2 == 'Verification'
        Info_save = '' if snrthresh == 0 else 'SNR_'
        
        Overlap_1_2 = []
        Index_cat_1, Index_cat_2 = [], []
        save_string = Info_save + '_'.join([params[:3] for params in Params_set]) + '_' + name_1 + '_' + name_2
        catalogue_1_2 = []
        i1 = 0

        for input_cat1 in tqdm(catalogue_1, desc='Comparing ' + name_1 + ' with ' + name_2):
            pGB1 = self.S2forCat(dfCat1, i1)
            A, E, T = XYZ2AET(*gb1.GB.get_fd_tdixyz(template=pGB1, oversample=2))
            list_2, Overlap2, Cat_1_2_k = [], [], []
            i2 = 0

            for input_cat2 in catalogue_2:
                conditions_met = (input_cat1['SNR'] >= snrthresh) and (input_cat2['SNR'] >= snrthresh)
                for params in Params_set:
                    condition = self.check_overlap(
                        [input_cat1[params], delta_f],
                        [input_cat2[params], delta_f]
                    )
                    conditions_met = conditions_met and condition
                if conditions_met:
                    list_2.append(i2)
                    Cat_1_2_k.append(self.Mean_STD_Cat(input_cat1, input_cat2))
                i2 += 1

            for k in list_2:
                if injection:
                    pGB2 = self.S2forINJ(k, dfCat2)
                elif Verification:
                    pGB2 = self.S2forVGB(k)
                else:
                    pGB2 = self.S2forCat(dfCat2, k)
                
                olap = gb1.compute_overlap(pGB1, pGB2, A1=A, E1=E, oversample=2)
                Overlap2.append(olap)

            if len(list_2) != 0:
                max_overlap_index = Overlap2.index(max(Overlap2))
                max_overlap_value = max(Overlap2)
                if max_overlap_value >= thresh:
                    Overlap_1_2.append(max_overlap_value)
                    Index_cat_1.append(i1)
                    Index_cat_2.append(list_2[max_overlap_index])
                    catalogue_1_2.append(Cat_1_2_k[max_overlap_index])
            i1 += 1

        srcsave = self.fusion_folder + '/Only/' + save_name
        df = pd.DataFrame(catalogue_1_2)
        df['Overlap_1_2'] = Overlap_1_2
        df['Index_cat_1'] = Index_cat_1
        df['Index_cat_2'] = Index_cat_2
        df.to_csv(srcsave + '/Data/' + save_string + '.csv', index=False)   
        
    def compare_catalogs_overlap_Only_Combine(self, name_1, gb1, name_2, catalogue_3, name_3, gb3, Params_set, load_name, save_name, snrthresh=0, thresh=0.1):
        """
        Compare the fused catalog of two datasets with a third catalog and save the results.

        Parameters:
            name_1 (str): Name of the first dataset.
            gb1 (object): GB object for the first dataset.
            name_2 (str): Name of the second dataset.
            catalogue_3 (list): Third catalog.
            name_3 (str): Name of the third catalog.
            gb3 (object): GB object for the third catalog.
            Params_set (list): Parameters to compare.
            load_name (str): Name of the directory containing the fused catalog of the first two datasets.
            save_name (str): Name of the directory to save the results.
            snrthresh (int, optional): Minimum SNR threshold. Defaults to 0.
            thresh (float, optional): Overlap threshold. Defaults to 0.1.
        """
        dfCat3 = pd.DataFrame(catalogue_3)
        delta_f = 1e-5
        name_12 = name_1 + '_' + name_2
        Info_save = '' if snrthresh == 0 else 'SNR_'
        
        load_string = Info_save + '_'.join([params[:3] for params in Params_set]) + '_' + name_12       
        src_catalogue_12 = self.fusion_folder + '/Only/' + load_name + '/Data/' + load_string + '.csv'
        save_string = Info_save + '_'.join([params[:3] for params in Params_set]) + '_' + name_12 + '_' + name_3
        npz_file_12 = pd.read_csv(src_catalogue_12)
        
        Overlap_1_2 = npz_file_12['Overlap_1_2']
        Index_cat_1 = npz_file_12['Index_cat_1']
        Index_cat_2 = npz_file_12['Index_cat_2']
        catalogue_12 = [
            {key: npz_file_12[key][i] for key in npz_file_12.keys()}
            for i in range(len(npz_file_12))
        ]

        injection = name_3 == 'Injection'
        Overlap_12_3 = []
        Index_cat_12, Index_cat_3 = [], []
        catalogue_12_3 = []
        i12 = 0

        for input_cat12 in tqdm(catalogue_12, desc='Comparing ' + name_12 + ' with ' + name_3):
            pGB12 = self.S2forCat(npz_file_12, i12)
            A, E, T = XYZ2AET(*gb1.GB.get_fd_tdixyz(template=pGB12, oversample=2))
            list_3, Overlap3, Cat_12_3_k = [], [], []
            i3 = 0

            for input_cat3 in catalogue_3:
                conditions_met = (input_cat12['SNR'] >= snrthresh) and (input_cat3['SNR'] >= snrthresh)
                for params in Params_set:
                    condition = self.check_overlap(
                        [input_cat12[params], delta_f],
                        [input_cat3[params], delta_f]
                    )
                    conditions_met = conditions_met and condition
                if conditions_met:
                    list_3.append(i3)
                    Cat_12_3_k.append(self.Mean_STD_Cat(input_cat12, input_cat3))
                i3 += 1

            for k in list_3:
                if injection:
                    s3 = gb1.inj_cat[k]
                    pGB3 = dict(zip(s3.dtype.names, s3))
                else:
                    pGB3 = self.S2forCat(dfCat3, k)

                olap = gb1.compute_overlap(pGB12, pGB3, A1=A, E1=E, oversample=2)
                Overlap3.append(olap)

            if len(list_3) != 0:
                max_overlap_index = Overlap3.index(max(Overlap3))
                max_overlap_value = max(Overlap3)
                if max_overlap_value >= thresh:
                    Overlap_12_3.append(max_overlap_value)
                    Index_cat_12.append(i12)
                    Index_cat_3.append(list_3[max_overlap_index])
                    catalogue_12_3.append(Cat_12_3_k[max_overlap_index])
            i12 += 1

        df = pd.DataFrame(catalogue_12_3)
        df['Overlap_1_2'] = np.array(Overlap_1_2)[Index_cat_12]
        df['Index_cat_1'] = np.array(Index_cat_1)[Index_cat_12]
        df['Index_cat_2'] = np.array(Index_cat_2)[Index_cat_12]
        df['Overlap_12_3'] = Overlap_12_3
        df['Index_cat_12'] = Index_cat_12
        df['Index_cat_3'] = Index_cat_3
        df.to_csv(self.fusion_folder + '/Only/' + save_name + '/Data/' + save_string + '.csv', index=False)        

    def compare_catalogs_overlap_Combine(self, name_1, gb1, name_2, catalogue_3, name_3, gb3, Params_set, Nb_std, load_name, save_name, thresh=0.1):
        """
        Compare a fused catalog with a third catalog and save the results.

        Parameters:
            name_1 (str): Name of the first dataset.
            gb1 (object): GB object for the first dataset.
            name_2 (str): Name of the second dataset.
            catalogue_3 (list): Third catalog.
            name_3 (str): Name of the third catalog.
            gb3 (object): GB object for the third catalog.
            Params_set (list): Parameters to compare.
            Nb_std (int): Number of standard deviations for thresholds.
            load_name (str): Directory name to load the fused catalog.
            save_name (str): Directory name to save the results.
            thresh (float, optional): Overlap threshold. Defaults to 0.1.
        """
        dfCat3 = pd.DataFrame(catalogue_3)
        name_12 = name_1 + '_' + name_2
        load_string = '_'.join([params[:3] for params in Params_set]) + '_' + name_12
        src_catalogue_12 =self.fusion_folder + '/' + str(Nb_std) + 'STD/' + load_name + '/Data/' + load_string + '.csv'
        save_string = '_'.join([params[:3] for params in Params_set]) + '_' + name_12 + '_' + name_3
        npz_file_12 = pd.read_csv(src_catalogue_12)

        Overlap_1_2 = npz_file_12['Overlap_1_2']
        Index_cat_1 = npz_file_12['Index_cat_1']
        Index_cat_2 = npz_file_12['Index_cat_2']
        catalogue_12 = [
            {key: npz_file_12[key][i] for key in npz_file_12.keys()}
            for i in range(len(npz_file_12))
        ]

        injection = name_3 == 'Injection'
        Overlap_12_3 = []
        Index_cat_12, Index_cat_3 = [], []
        catalogue_12_3 = []
        i12 = 0

        for input_cat12 in tqdm(catalogue_12, desc='Comparing ' + name_12 + ' with ' + name_3):
            pGB12 = self.S2forCat(npz_file_12, i12)
            A, E, T = XYZ2AET(*gb1.GB.get_fd_tdixyz(template=pGB12, oversample=2))
            list_3, Overlap3, Cat_12_3_k = [], [], []
            i3 = 0

            for input_cat3 in catalogue_3:
                conditions_met = all(
                    self.check_overlap(
                        [input_cat12[params], Nb_std * input_cat12[f'Error_{params}']],
                        [input_cat3[params], Nb_std * input_cat3[f'Error_{params}']]
                    ) for params in Params_set
                )
                if conditions_met:
                    list_3.append(i3)
                    Cat_12_3_k.append(self.Mean_STD_Cat(input_cat12, input_cat3))
                i3 += 1

            for k in list_3:
                if injection:
                    s3 = gb1.inj_cat[k]
                    pGB3 = dict(zip(s3.dtype.names, s3))
                else:
                    pGB3 = self.S2forCat(dfCat3, k)

                olap = gb1.compute_overlap(pGB12, pGB3, A1=A, E1=E, oversample=2)
                Overlap3.append(olap)

            if len(list_3) != 0:
                if len(list_3) == 1:
                    if Overlap3[0] >= thresh:
                        Overlap_12_3.append(Overlap3[0])
                        Index_cat_12.append(i12)
                        Index_cat_3.append(list_3[0])
                        catalogue_12_3.append(catalogue_12[i12])
                else:
                    max_overlap_index = Overlap3.index(max(Overlap3))
                    max_overlap_value = max(Overlap3)
                    if max_overlap_value >= thresh:
                        Overlap_12_3.append(max_overlap_value)
                        Index_cat_12.append(i12)
                        Index_cat_3.append(list_3[max_overlap_index])
                        catalogue_12_3.append(Cat_12_3_k[max_overlap_index])

            i12 += 1

        df = pd.DataFrame(catalogue_12_3)
        df['Overlap_1_2'] = np.array(Overlap_1_2)[Index_cat_12]
        df['Index_cat_1'] = np.array(Index_cat_1)[Index_cat_12]
        df['Index_cat_2'] = np.array(Index_cat_2)[Index_cat_12]
        df['Overlap_12_3'] = Overlap_12_3
        df['Index_cat_12'] = Index_cat_12
        df['Index_cat_3'] = Index_cat_3
        df.to_csv(self.fusion_folder + '/' + str(Nb_std) + 'STD/' + save_name + '/Data/' + save_string + '.csv', index=False)

    def generate_plots(self, Nb_binaries, Max_candidate, Only_value, Only_value_SNR, X_tick, Name_subplot, Nb_std, save_path):
        """
        Generate and save comparison plots for the number of candidates and recovery rates.

        Parameters:
            Nb_binaries (np.ndarray): Number of candidates for each combination of parameters.
            Max_candidate (list): Maximum number of candidates for each subplot.
            Only_value (list): Values corresponding to delta f without SNR threshold.
            Only_value_SNR (list): Values corresponding to delta f with SNR threshold.
            X_tick (list): Labels for the x-axis.
            Name_subplot (list): Titles for each subplot.
            Nb_std (list): List of standard deviations used.
            Color (list): List of colors for the plots.
            save_path (str): Path to save the plots.
        """
        fig, axs = plt.subplots(3, 2, figsize=(20, 20))
        for i in range(len(Name_subplot)):
            row, col = i // 2, i % 2
            for j in range(len(Nb_std)):
                axs[row, col].plot(X_tick, Nb_binaries[j, i], ls='--', marker='x', markersize=10, color=self.colors[j], label=r'$N_{\sigma} = $' + str(Nb_std[j]))
            axs[row, col].axhline(y=Only_value[i], color='black', linestyle='-.', label=r'$\Delta f = 1\times 10^{-5}$ Hz')   
            axs[row, col].axhline(y=Only_value_SNR[i], color='purple', linestyle='-.', label=r'$\Delta f = 1\times 10^{-5}$ Hz and SNR$\geq 8$')        
            axs[row, col].set_title(Name_subplot[i])
            axs[row, col].set_ylabel('Nb Candidate', fontsize=20)
            axs[row, col].grid(True, which="both", ls="-")
            axs[row, col].legend(fontsize=20)
        plt.tight_layout()
        plt.savefig(f"{save_path}/Compile_Nb_candidate.png")
        plt.close()

        fig, axs = plt.subplots(3, 2, figsize=(20, 20))
        for i in range(len(Name_subplot)):
            row, col = i // 2, i % 2
            for j in range(len(Nb_std)):
                axs[row, col].plot(X_tick, Nb_binaries[j, i] / Max_candidate[i] * 100, ls='--', marker='x', markersize=10, color=self.colors[j], label=r'$N_{\sigma} = $' + str(Nb_std[j]))
            axs[row, col].axhline(y=Only_value[i] / Max_candidate[i] * 100, color='black', linestyle='-.', label=r'$\Delta f = 1\times 10^{-5}$ Hz')   
            axs[row, col].axhline(y=Only_value_SNR[i] / Max_candidate[i] * 100, color='purple', linestyle='-.', label=r'$\Delta f = 1\times 10^{-5}$ Hz and SNR$\geq 8$')  
            axs[row, col].set_title(Name_subplot[i])
            axs[row, col].set_ylabel('Rate recovery in %', fontsize=20)
            axs[row, col].grid(True, which="both", ls="-")
            axs[row, col].legend(fontsize=12)
        plt.tight_layout()
        plt.savefig(f"{save_path}/Compile_Relatif.png")
        plt.close()            
        
    def generate_3sub_plots(self, Nb_binaries_3SUB, Max_candidate_3SUB, Only_value_3SUB, Only_value_3SUB_SNR, X_tick, Name_subplot_3SUB, Nb_std, save_path):
        """
        Generate and save plots for 3-sub comparisons.

        Parameters:
            Nb_binaries_3SUB (np.ndarray): Number  of candidates for each combination.
            Max_candidate_3SUB (list): Maximum number of candidates for each subplot.
            Only_value_3SUB (list): Values for delta f without SNR threshold.
            Only_value_3SUB_SNR (list): Values for delta f with SNR threshold.
            X_tick (list): Labels for x-axis.
            Name_subplot_3SUB (list): Titles for each subplot.
            Nb_std (list): List of standard deviations used.
            Color (list): List of colors for the plots.
            save_path (str): Path to save the plots.
        """
        fig, axs = plt.subplots(3, figsize=(10, 15))
        for i in range(len(Name_subplot_3SUB)):
            for j in range(len(Nb_std)):
                axs[i].plot(X_tick, Nb_binaries_3SUB[j, i], ls='--', marker='x', markersize=10, color=self.colors[j], label=r'$N_{\sigma} = $' + str(Nb_std[j]))
            axs[i].axhline(y=Only_value_3SUB[i], color='black', linestyle='-.', label=r'$\Delta f = 1\times 10^{-5}$ Hz')   
            axs[i].axhline(y=Only_value_3SUB_SNR[i], color='purple', linestyle='-.', label=r'$\Delta f = 1\times 10^{-5}$ Hz and SNR$\geq 8$')         
            axs[i].set_title(Name_subplot_3SUB[i])
            axs[i].set_ylabel('Nb Candidate', fontsize=20)
            axs[i].grid(True, which="both", ls="-")
            axs[i].legend()
        plt.tight_layout()
        plt.savefig(f"{save_path}/3Sub_Compile_Nb_candidateposter.png")
        plt.close()

        fig, axs = plt.subplots(3, 1, figsize=(10, 12))
        for i in range(len(Name_subplot_3SUB)):
            for j in range(len(Nb_std)):
                axs[i].plot(X_tick, Nb_binaries_3SUB[j, i] / Max_candidate_3SUB[i] * 100, ls='--', marker='x', markersize=10, color=self.colors[j], label=r'$N_{\sigma} = $' + str(Nb_std[j]))
            axs[i].axhline(y=Only_value_3SUB[i] / Max_candidate_3SUB[i] * 100, color='black', linestyle='-.', label=r'$\Delta f = 1\times 10^{-5}$ Hz')   
            axs[i].axhline(y=Only_value_3SUB_SNR[i] / Max_candidate_3SUB[i] * 100, color='purple', linestyle='-.', label=r'$\Delta f = 1\times 10^{-5}$ Hz and SNR$\geq 8$') 
            axs[i].set_title(Name_subplot_3SUB[i])
            axs[i].set_ylabel('Rate recovery in %', fontsize=20)
            axs[i].grid(True, which="both", ls="-")
            axs[i].legend(fontsize=12)
        plt.tight_layout()
        plt.savefig(f"{save_path}/3Sub_Compile_Relatifposter.png")
        plt.close()        

    def plot_kolmogorov_smirnov(self, gb, dataframe, save_folder):
        """
        Generate Kolmogorov-Smirnov test plots for a single submission.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Kolmogorov_stats_{param}"].to_numpy() for param in self.params]
        pvalues = [dataframe[f"Kolmogorov_pvalue_{param}"].to_numpy() for param in self.params]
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
        plt.close()               
        
    def plot_kolmogorov_above_threshold(self, gb, dataframe, save_folder):
        """
        Generate Kolmogorov-Smirnov test plots for values above a p-value threshold.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - np.ndarray: Array containing the number of candidates above the threshold for each parameter.
        """
        stats = [dataframe[f"Kolmogorov_stats_{param}"].to_numpy() for param in self.params]
        pvalues = [dataframe[f"Kolmogorov_pvalue_{param}"].to_numpy() for param in self.params]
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
        plt.close()

        return nb_kolmo        
   
    def plot_kolmogorov_with_snr(self, gb, dataframe, save_folder):
        """
        Generate Kolmogorov-Smirnov test plots for a single submission with SNR coloring.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Kolmogorov_stats_{param}"].to_numpy() for param in self.params]
        pvalues = [dataframe[f"Kolmogorov_pvalue_{param}"].to_numpy() for param in self.params]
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
        plt.close()        
    
    def plot_kolmogorov_params_above_threshold(self, gb, dataframe, save_folder):
        """
        Generate Kolmogorov-Smirnov test plots for parameters above a p-value threshold.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        pvalues = [dataframe[f"Kolmogorov_pvalue_{param}"].to_numpy() for param in self.params]
        stats = [dataframe[param].to_numpy() for param in self.params]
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
        plt.close()        
        
            
    def plot_agostino_pearson(self, gb, dataframe, save_folder):
        """
        Generate Agostino-Pearson test plots for a single submission.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Agostino_stats_{param}"].to_numpy() for param in self.params]
        pvalues = [dataframe[f"Agostino_pvalue_{param}"].to_numpy() for param in self.params]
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
        plt.close()        
        
    def plot_agostino_pvalues(self, gb, dataframe, save_folder):
        """
        Generate Agostino-Pearson test plots for a single submission.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Agostino_stats_{param}"].to_numpy() for param in self.params]
        pvalues = [dataframe[f"Agostino_pvalue_{param}"].to_numpy() for param in self.params]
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
        plt.close()
     
    def plot_agostino_with_params(self, gb, dataframe, save_folder):
        """
        Generate Agostino-Pearson test plots for a single submission with specific parameters.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Agostino_stats_{param}"].to_numpy() for param in self.params]
        pvalues = [dataframe[f"Agostino_pvalue_{param}"].to_numpy() for param in self.params]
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
        plt.close()        
        
    def plot_agostino_snr(self, gb, dataframe, save_folder):
        """
        Generate Agostino-Pearson test plots for a single submission with SNR coloring.

        Parameters:
        - gb: GBEval, the evaluator object for the submission.
        - dataframe: DataFrame, data corresponding to the submission.
        - save_folder: str, folder to save the plot.

        Returns:
        - None
        """
        stats = [dataframe[f"Agostino_stats_{param}"].to_numpy() for param in self.params]
        pvalues = [dataframe[f"Agostino_pvalue_{param}"].to_numpy() for param in self.params]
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
        plt.close()        
            
def plot_agostino_with_snr(self, gb, dataframe, save_folder):
    """
    Generate Agostino-Pearson test plots for a single submission with SNR coloring.

    Parameters:
    - gb: GBEval, the evaluator object for the submission.
    - dataframe: DataFrame, data corresponding to the submission.
    - save_folder: str, folder to save the plot.

    Returns:
    - None
    """
    stats = [dataframe[f"Agostino_stats_{param}"].to_numpy() for param in self.params]
    pvalues = [dataframe[f"Agostino_pvalue_{param}"].to_numpy() for param in self.params]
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
    plt.close()

    return nb_agostino        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
