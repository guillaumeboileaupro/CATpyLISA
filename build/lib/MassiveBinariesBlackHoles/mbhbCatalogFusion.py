import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from tqdm import tqdm
from mbhbeval import MBHBEval
from mbhb_catalog_handler import MBHBCatalogHandler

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
    def __init__(self, workdir, savedata, src_folder, fusion_folder):
        """
        Initializes the MBHBCatalogProcessor with directory and configuration settings.

        Parameters:
        ----------
        workdir : str
            Working directory for processing.
        savedata : str
            Path for saving output data.
        src_folder : str
            Source folder for input data.
        fusion_folder : str
            Destination folder for fused data.
        """
        self.workdir = workdir
        self.savedata = savedata
        self.src_folder = src_folder
        self.fusion_folder = fusion_folder

        self.params = ['Deltat', 'dist', 'beta', 'lambda', 'inc', 'm1', 'm2', 'phi', 'psi', 'chi1', 'chi2']
        self.string_params = [
            r'$\Delta_t$ in s', r'Distance in Mpc', r'Ecliptic Latitude $\beta$ in rad',
            r'Ecliptic Longitude $\lambda$ in rad', r'$\iota$ in rad', r'$M_1$ in $M_{\odot}$',
            r'$M_2$ in $M_{\odot}$', r'Initial Phase $\phi$', r'Polarization $\psi$',
            r'Spin 1 $\chi_1$ in rad', r'Spin 2 $\chi_2$ in rad'
        ]
        self.colors = ['C0', 'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8', 'C9', 'navy']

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

        combined_catalog = {
            'Deltat': np.mean([input_cat1['Deltat'], input_cat2['Deltat']]),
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
            'Error_chi2': self.combine_errors(input_cat1['Error_chi2'], input_cat2['Error_chi2']),
        }

        return combined_catalog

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
        plt.savefig(f"{save_path}/overlap_plot.png")
        plt.close()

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
        plt.savefig(srcsave + '/Figure/' + save_string + '.png')
        plt.close()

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
        plt.savefig(srcsave + '/Overlap/Overlap_' + save_string + '.png')
        plt.close()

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
            plt.savefig(srcsave + '/VSparams/VSparams_'+ save_string + '.png')
            plt.close()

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
            plt.savefig(srcsave + '/Error/Error_'+ save_string + '.png')
            plt.close()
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
        plt.savefig(srcsave + '/Figure/' + save_string + '.png')
        plt.close()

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
        plt.savefig(srcsave + '/Overlap/Overlap_' + save_string + '.png')
        plt.close()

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
        plt.savefig(srcsave + '/VSparams/VSparams_' + save_string + '.png')
        plt.close()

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
        plt.savefig(srcsave + '/Error/Error_' + save_string + '.png')
        plt.close()
    
    def compare_catalogs_overlap(self, catalogue_1, name_1, mbhb1, catalogue_2, name_2, mbhb2, params_set, nb_std, save_name, segment_cat_1=None, thresh=0.1):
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

        overlap_1_2, index_cat_1, index_cat_2 = [], [], []
        save_string = '_'.join([params[:3] for params in params_set]) + f'_{name_1}_{name_2}'
        catalogue_1_2 = []

        for i1, input_cat1 in enumerate(tqdm(catalogue_1, desc=f'Comparing {name_1} with {name_2}')):
            pmbhb1 = self.s2_for_cat(df_cat1, i1)
            a, e, _ = self.xyz2aet(*mbhb1.BHB.get_fd_tdixyz(template=pmbhb1))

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
                pmbhb2 = self.s2_for_cat(df_cat2, k) if not injection else self.s2_for_inj(k)
                olap = mbhb1.compute_overlap(pmbhb1, pmbhb2, A1=a, E1=e)
                overlap2.append(olap)

            if overlap2:
                max_overlap_index = overlap2.index(max(overlap2))
                max_overlap_value = max(overlap2)
                if max_overlap_value >= thresh:
                    overlap_1_2.append(max_overlap_value)
                    index_cat_1.append(i1)
                    index_cat_2.append(list_2[max_overlap_index])
                    catalogue_1_2.append(cat_1_2_k[max_overlap_index])

        src_save = f"{self.src_folder}/{self.fusion_folder}/{nb_std}STD/{save_name}"
        df = pd.DataFrame(catalogue_1_2)
        df['Overlap_1_2'] = overlap_1_2
        df['Index_cat_1'] = index_cat_1
        df['Index_cat_2'] = index_cat_2
        df.to_csv(f"{src_save}/Data/{save_string}.csv", index=False)

    def compare_catalogs_overlap_day(self, catalogue_1, name_1, mbhb1, catalogue_2, name_2, mbhb2, params_set, save_name, snr_thresh=0, thresh=0.1):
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
        overlap_1_2, index_cat_1, index_cat_2 = [], [], []
        save_string = info_save + '_'.join([params[:3] for params in params_set]) + f'_{name_1}_{name_2}'
        catalogue_1_2 = []

        for i1, input_cat1 in enumerate(tqdm(catalogue_1, desc=f'Comparing {name_1} with {name_2}')):
            if input_cat1['SNR'] < snr_thresh:
                continue

            pmbhb1 = self.s2_for_cat(df_cat1, i1)
            a, e, _ = self.xyz2aet(*mbhb1.BHB.get_fd_tdixyz(template=pmbhb1))

            list_2, overlap2, cat_1_2_k = [], [], []
            for i2, input_cat2 in enumerate(catalogue_2):
                if input_cat2['SNR'] < snr_thresh:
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
                    cat_1_2_k.append(self.process_mean_std_catalog(input_cat1, input_cat2, injection))

            for k in list_2:
                pmbhb2 = self.s2_for_cat(df_cat2, k) if not injection else self.s2_for_inj(k)
                olap = mbhb1.compute_overlap(pmbhb1, pmbhb2, A1=a, E1=e)
                overlap2.append(olap)

            if overlap2:
                max_overlap_index = overlap2.index(max(overlap2))
                max_overlap_value = max(overlap2)
                if max_overlap_value >= thresh:
                    overlap_1_2.append(max_overlap_value)
                    index_cat_1.append(i1)
                    index_cat_2.append(list_2[max_overlap_index])
                    catalogue_1_2.append(cat_1_2_k[max_overlap_index])

        src_save = f"{self.src_folder}/{self.fusion_folder}/1Day/{save_name}"
        df = pd.DataFrame(catalogue_1_2)
        df['Overlap_1_2'] = overlap_1_2
        df['Index_cat_1'] = index_cat_1
        df['Index_cat_2'] = index_cat_2
        df.to_csv(f"{src_save}/Data/{save_string}.csv", index=False)

    def compare_catalogs_overlap(self, catalogue_1, name_1, mbhb1, catalogue_2, name_2, mbhb2, params_set, nb_std, save_name, segment_cat_1=None, thresh=0.1):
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

        overlap_1_2, index_cat_1, index_cat_2 = [], [], []
        save_string = '_'.join([params[:3] for params in params_set]) + f'_{name_1}_{name_2}'
        catalogue_1_2 = []

        for i1, input_cat1 in enumerate(tqdm(catalogue_1, desc=f'Comparing {name_1} with {name_2}')):
            pmbhb1 = self.s2_for_cat(df_cat1, i1)
            a, e, _ = self.xyz2aet(*mbhb1.BHB.get_fd_tdixyz(template=pmbhb1))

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
                pmbhb2 = self.s2_for_cat(df_cat2, k) if not injection else self.s2_for_inj(k)
                olap = mbhb1.compute_overlap(pmbhb1, pmbhb2, A1=a, E1=e)
                overlap2.append(olap)

            if overlap2:
                max_overlap_index = overlap2.index(max(overlap2))
                max_overlap_value = max(overlap2)
                if max_overlap_value >= thresh:
                    overlap_1_2.append(max_overlap_value)
                    index_cat_1.append(i1)
                    index_cat_2.append(list_2[max_overlap_index])
                    catalogue_1_2.append(cat_1_2_k[max_overlap_index])

        src_save = f"{self.src_folder}/{self.fusion_folder}/{nb_std}STD/{save_name}"
        df = pd.DataFrame(catalogue_1_2)
        df['Overlap_1_2'] = overlap_1_2
        df['Index_cat_1'] = index_cat_1
        df['Index_cat_2'] = index_cat_2
        df.to_csv(f"{src_save}/Data/{save_string}.csv", index=False)

    def compare_catalogs_overlap_day(self, catalogue_1, name_1, mbhb1, catalogue_2, name_2, mbhb2, params_set, save_name, snr_thresh=0, thresh=0.1):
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
        overlap_1_2, index_cat_1, index_cat_2 = [], [], []
        save_string = info_save + '_'.join([params[:3] for params in params_set]) + f'_{name_1}_{name_2}'
        catalogue_1_2 = []

        for i1, input_cat1 in enumerate(tqdm(catalogue_1, desc=f'Comparing {name_1} with {name_2}')):
            if input_cat1['SNR'] < snr_thresh:
                continue

            pmbhb1 = self.s2_for_cat(df_cat1, i1)
            a, e, _ = self.xyz2aet(*mbhb1.BHB.get_fd_tdixyz(template=pmbhb1))

            list_2, overlap2, cat_1_2_k = [], [], []
            for i2, input_cat2 in enumerate(catalogue_2):
                if input_cat2['SNR'] < snr_thresh:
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
                    cat_1_2_k.append(self.process_mean_std_catalog(input_cat1, input_cat2, injection))

            for k in list_2:
                pmbhb2 = self.s2_for_cat(df_cat2, k) if not injection else self.s2_for_inj(k)
                olap = mbhb1.compute_overlap(pmbhb1, pmbhb2, A1=a, E1=e)
                overlap2.append(olap)

            if overlap2:
                max_overlap_index = overlap2.index(max(overlap2))
                max_overlap_value = max(overlap2)
                if max_overlap_value >= thresh:
                    overlap_1_2.append(max_overlap_value)
                    index_cat_1.append(i1)
                    index_cat_2.append(list_2[max_overlap_index])
                    catalogue_1_2.append(cat_1_2_k[max_overlap_index])

        src_save = f"{self.src_folder}/{self.fusion_folder}/1Day/{save_name}"
        df = pd.DataFrame(catalogue_1_2)
        df['Overlap_1_2'] = overlap_1_2
        df['Index_cat_1'] = index_cat_1
        df['Index_cat_2'] = index_cat_2
        df.to_csv(f"{src_save}/Data/{save_string}.csv", index=False)
        
# Example usage
if __name__ == "__main__":
    processor = MBHBCatalogProcessor(
        workdir="/home/user/workdir",
        savedata="/home/user/savedata",
        src_folder="src_folder",
        fusion_folder="fusion_folder"
    )

    # Process example
    # Add initialization and usage here
