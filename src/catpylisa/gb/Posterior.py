import numpy as np
import matplotlib.pyplot as plt
import corner
import matplotlib.patches as mpatches
from .gbeval import GBEval
from tqdm import tqdm
import pandas as pd
import os 
import yaml
import matplotlib
matplotlib.rcParams['axes.unicode_minus'] = False
import warnings
warnings.filterwarnings("ignore", category=UserWarning, module="matplotlib")
warnings.filterwarnings("ignore", message="Too few points to create valid contours", category=UserWarning, module="corner")

from ..config import legacy_config_file
CONFIG_FILE = str(legacy_config_file())  # same file as before the src/ move: <project root>/config.yaml
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")
    
tobs = 365.25*24*3600
class PosteriorAnalyzer:
    def __init__(self, workdir, src_folder, close=True):
        """
        Initialize the PosteriorAnalyzer class with paths and configurations.
        
        Parameters:
            workdir (str): Working directory for data files.
            src_folder (str): Directory for saving output plots.
            close (bool): Whether to close plots automatically after saving.
        """
        self.workdir = workdir
        self.src_folder = src_folder
        self.close = close
        self.f_bin_1year = 1 / tobs

    def convert_to_array(self, quantity):
        """
        Convert a list to a NumPy array if necessary.
        
        Parameters:
            quantity (list or ndarray): Input data to be converted.
        
        Returns:
            ndarray or None: Converted data or None if input is invalid.
        """
        if isinstance(quantity, list):
            return np.array(quantity)
        elif isinstance(quantity, np.ndarray):
            return quantity
        else:
            return None
            
    def build_dataset(self, data, keys, conditions=None):
        """
        Build a dataset by extracting specified keys and applying optional conditions.
        
        Parameters:
            data (dict or DataFrame): Source data for building the dataset.
            keys (list): List of keys to extract from the data.
            conditions (array-like, optional): Boolean mask to filter data.

        Returns:
            ndarray: A constructed dataset with selected keys and optional filtering.
        """
        if conditions is not None:
            return np.array([np.log10(data[key][conditions]) if "sigma" not in key else np.log10(data[key][conditions]) for key in keys]).T
        return np.array([np.log10(data[key]) if "sigma" not in key else np.log10(data[key]) for key in keys]).T
        
        
    def apply_mask_after_removal(self, input_array1, input_array2, i, mask):
        """
        Apply a mask after removing specific indices from arrays.

        Parameters:
            input_array1 (pd.Series or np.ndarray): First input array.
            input_array2 (pd.Series or np.ndarray): Second input array.
            i (int): Index to remove.
            mask (array-like): Boolean mask to apply.

        Returns:
            tuple: Filtered arrays.
        """
        input_array1 = input_array1.to_numpy() if isinstance(input_array1, pd.Series) else input_array1
        input_array2 = input_array2.to_numpy() if isinstance(input_array2, pd.Series) else input_array2
        modified_array1 = np.delete(input_array1, i)
        modified_array2 = np.delete(input_array2, i)
        modified_mask = np.delete(mask, i)
        return modified_array1[modified_mask], modified_array2[modified_mask]
        
    def frequency_near(self, ar_freq, freq):
        """
        Check for frequencies near a specific value within a defined threshold.
        
        Parameters:
            ar_freq (ndarray): Array of frequencies.
            freq (float): Reference frequency.
        
        Returns:
            list: Boolean mask indicating nearby frequencies.
        """
        f_bin_1year = 1 / (365.25 * 24 * 3600)  # One-year frequency bin
        return list(abs(ar_freq - freq) <= f_bin_1year)

    def observe_true(self, freq, amplitude, snr_criteria, ampl_rate):
        """
        Determine observability based on frequencies, amplitudes, and SNR criteria.
        
        Parameters:
            freq (ndarray): Array of frequencies.
            amplitude (ndarray): Array of amplitudes.
            snr_criteria (array-like): Boolean mask indicating SNR criteria.
            ampl_rate (float): Amplitude ratio threshold.
        
        Returns:
            list: Boolean mask indicating observable frequencies.
        """
        mask = []
        for i in tqdm(range(len(snr_criteria)), desc="Processing Observable Criteria"):
            if snr_criteria[i]:
                mask_i = self.frequency_near(freq, freq[i])
                freq_fi, ampl_fi = self.apply_mask_after_removal(freq, amplitude, i, mask_i)
                if freq_fi.size == 0:
                    mask.append(True)
                elif freq_fi.size == 1:
                    mask.append(amplitude[i] / ampl_fi[0] >= ampl_rate)
                else:
                    mask.append(sum(amplitude[i] >= ampl_rate * ampl_fi) == freq_fi.size)
            else:
                mask.append(False)
        return mask

    def plot_corner_combine(self, datasets, names, colors, param_name, labels=None, loc_legend=(0, 2)):
        """
        Dynamically generate a corner plot for multiple datasets.
        
        Parameters:
            datasets (list of ndarray): List of datasets to plot.
            names (list of str): Names for the datasets.
            colors (list of str): Colors for the datasets.
            param_name (str): Parameter name for saving the plot.
            labels (list of str, optional): Labels for the axes.
            loc_legend (tuple, optional): Location of the legend on the plot.
        """
        #print(f"Number of datasets: {len(datasets)}")
        #print(f"Number of names: {len(names)}")
        #print(f"Number of colors: {len(colors)}")
        if len(datasets) != len(names) or len(datasets) != len(colors):
            raise ValueError("The number of datasets, names, and colors must match.")   
        
        fig = corner.corner(datasets[0], bins=50, labels=labels, quiet=True, plot_density=True, show_titles=True, title_fmt=".2f", color=colors[0], data_kwargs={"alpha": 0.2}, label_kwargs={"fontsize": 14})
    
        for i in range(1, len(datasets)):
            corner.corner(datasets[i], bins=50, fig=fig, color=colors[i], labels=labels, quiet=True, plot_density=True, plot_contours=True, data_kwargs={"alpha": 0.2})

        patches = [mpatches.Patch(color=colors[i], label=f"{names[i]} (Nb: {len(datasets[i])})") for i in range(len(names))]
        plt.legend(handles=patches, bbox_to_anchor=loc_legend, loc='upper left', fontsize=14)
        plt.savefig(self.src_folder + f'CornerPlot_{param_name}_' + '_'.join(names) + '.png', dpi=300, bbox_inches='tight')

        if self.close:
            plt.close()

    def plot_with_variations(self, datasets_info, param_name, labels, loc_legend=(0, 2)):
        """
        Dynamically handle the plotting for datasets with different configurations.
        
        Parameters:
            datasets_info (list of dict): Each dict contains 'datasets', 'names', 'colors', and optionally 'sizes'.
            param_name (str): Name of the parameter for saving the plot.
            labels (list of str): Axis labels for the plot.
            loc_legend (tuple, optional): Location of the legend on the plot.
        """
        datasets = []
        names = []
        colors = []
        sizes = []

        for info in datasets_info:
            datasets.append(info['datasets'])
            names.append(info['names'])
            colors.append(info['colors'])
            sizes.append(info.get('sizes', len(info['datasets'])))

        fig = corner.corner(datasets[0], bins=50, labels=labels, quiet=True, plot_density=True, show_titles=True, title_fmt=".2f", color=colors[0], data_kwargs={"alpha": 0.2}, label_kwargs={"fontsize": 14})

        for i in range(1, len(datasets)):
            corner.corner(datasets[i], bins=50, fig=fig, color=colors[i], labels=labels, quiet=True, plot_density=True, plot_contours=True, data_kwargs={"alpha": 0.2})

        patches = [mpatches.Patch(color=colors[i], label=f"{names[i]} (Nb: {sizes[i]})") for i in range(len(names))]
        plt.legend(handles=patches, bbox_to_anchor=loc_legend, loc='upper left', fontsize=14)
        plt.savefig(self.src_folder + f'CornerPlot_{param_name}_' + '_'.join(names) + '.png', dpi=300, bbox_inches='tight')

        if self.close:
            plt.close()

