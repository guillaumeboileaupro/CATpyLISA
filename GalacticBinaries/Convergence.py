from GalacticBinaries.gbeval import GBEval
import pandas as pd
import numpy as np
from tqdm.auto import tqdm
from scipy.interpolate import interp1d
from GalacticBinaries.compute_overlap_statistics import OverlapEvaluator
from GalacticBinaries.Fusion import FusionProcessor
import os
import h5py
import matplotlib.pyplot as plt
from matplotlib import rc, rcParams
import logging
import yaml

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

rc('text', usetex=True)
rc('font', family='serif', serif=['Computer Modern Roman'])
logging.getLogger('matplotlib.mathtext').setLevel(logging.ERROR)

team_swapping = {"apc-l2it":"APC",
                 "msfc-montana":"USA",
                 "eth":"ETH",
                 "erebor":"AEI",
                 "Gee-moo": "GEE"}
                 
class ConvergenceAnalysis:
    """
    Handles data loading, parameter configurations, and computations for multiple teams using GBEval.
    """

    def __init__(self, workdir, Nb_std=5, Npart=5, window_size=20):
        """
        Initializes the ConvergenceAnalysis with the working directory and default configurations.

        Parameters:
        - workdir (str): Path to the working directory.
        - Nb_std (int): Number of standard deviations for thresholding.
        - Npart (int): Number of parts to split the trace.
        - window_size (int): Size of the moving window for calculations.
        """
        self.workdir = workdir
        self.LoadDATAFolder = workdir + "/DATA_error_from_posterior/"
        self.Nb_std = Nb_std
        self.Npart = Npart
        self.window_size = window_size
        self.team_mapping = {'APC': 'apc-l2it', 'USA': 'msfc-montana', 'ETH': 'eth', 'AEI': 'erebor', 'GEE': 'Gee-moo'}
        self.Name_keys = ['Frequency', 'Amplitude', 'FrequencyDerivative', 'EclipticLatitude', 'EclipticLongitude', 'Inclination', 'InitialPhase', 'Polarization']
        self.Name_OnOFF = [1, 1, 1, 1, 1, 1, 0, 0]
        self.Name_Jumps_OnOFF = [1, 1, 1, 1, 1, 1, 1, 1]
        self.Params = ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']
        self.StringParams = [r'Frequency in Hz', r'${\cal A}$', r'$\dot{f}$ in Hz.s$^{-1}$', 
                             r'Ecliptic Latitude $\lambda$ in rad', r'Ecliptic Longitude $\beta$ in rad', 
                             r'$\iota$ in rad', r'Initial Phase $\phi_0$', r'Polarization $\Psi$']
        self.ShortStringParams = [r'f', r'${\cal A}$', r'$\dot{f}$', r'$\lambda$', r'$\beta$', 
                                  r'$\iota$', r'$\phi_0$', r'$\Psi$']
        self.Colors = ['C0', 'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7']
        self.Name_keys = ['Frequency', 'Amplitude', 'FrequencyDerivative', 
                          'EclipticLatitude', 'EclipticLongitude', 'Inclination', 
                          'InitialPhase', 'Polarization']
        self.StringParamsTitle = ['Frequency', 'Amplitude', 'Frequency Derivative', 
                                  'Ecliptic Latitude', 'Ecliptic Longitude', 
                                  'Inclination', 'Initial Phase', 'Polarization']
        self.dataframes = {}
        self.gb_instances = {}

    #def load_team_data(self, team_name, file_name, submitted_noise=True):
    def load_team_data(self, team_name, file_name, inj_bridge,cat_bridge,submitted_noise=True):
        """
        Loads data for a specific team.

        Parameters:
        - team_name (str): Name of the team.
        - file_name (str): CSV file containing the team's data.
        - submitted_noise (bool): Whether to use submitted noise data.

        Returns:
        - pd.DataFrame: Data loaded from the CSV file.
        """
        gb_instance = GBEval(inj_bridge = inj_bridge, cat_bridge = cat_bridge)
        #gb_instance = GBEval(team_name, self.workdir, submitted_noise=submitted_noise)
        #gb_instance.load_from_workspace()
        self.gb_instances[team_name] = gb_instance

        overlap_instance = OverlapEvaluator(team_name=team_swapping[team_name], workdir=self.workdir, submitted_noise=submitted_noise)
        self.gb_instances[f"{team_name}_overlap"] = overlap_instance
    
        filepath = f"{self.LoadDATAFolder}/{file_name}"
        if not os.path.exists(filepath):
            fusion = FusionProcessor(self.workdir, None, None)
            fusion.process_submission(self.LoadDATAFolder, gb_instance, team_name)
        df = pd.read_csv(filepath)
        self.dataframes[team_name] = df
        return df


    def set_window_size(self, window_size):
        """
        Sets a new value for the moving window size.

        Parameters:
        - window_size (int): New window size for calculations.
        """
        self.window_size = window_size
        print(f"Window size updated to {self.window_size}")

    def set_Nb_std(self, Nb_std):
        """
        Sets a new value for the standard deviation threshold.

        Parameters:
        - Nb_std (int): New standard deviation threshold.
        """
        self.Nb_std = Nb_std
        print(f"Nb_std updated to {self.Nb_std}")
        
    def set_Npart(self, Npart):
        """
        Sets a new value for the number of parts to split the trace.

        Parameters:
        - Npart (int): New number of parts.
        """
        self.Npart = Npart
        print(f"Npart updated to {self.Npart}")

    def set_name_onoff(self, new_name_onoff):
        """
        Update the Name_OnOFF attribute.

        Parameters:
        - new_name_onoff (list): New list of 8 binary values (0 or 1) for issues.

        Raises:
        - ValueError: If the list is not of length 8 or contains values other than 0 or 1.
        """
        if not isinstance(new_name_onoff, list) or len(new_name_onoff) != 8:
            raise ValueError("Name_OnOFF must be a list of 8 elements.")
        if not all(val in [0, 1] for val in new_name_onoff):
            raise ValueError("Name_OnOFF must contain only 0s and 1s.")
        self.Name_OnOFF = new_name_onoff

    def set_name_jumps_onoff(self, new_name_jumps_onoff):
        """
        Update the Name_Jumps_OnOFF attribute.

        Parameters:
        - new_name_jumps_onoff (list): New list of 8 binary values (0 or 1) for jumps.

        Raises:
        - ValueError: If the list is not of length 8 or contains values other than 0 or 1.
        """
        if not isinstance(new_name_jumps_onoff, list) or len(new_name_jumps_onoff) != 8:
            raise ValueError("Name_Jumps_OnOFF must be a list of 8 elements.")
        if not all(val in [0, 1] for val in new_name_jumps_onoff):
            raise ValueError("Name_Jumps_OnOFF must contain only 0s and 1s.")
        self.Name_Jumps_OnOFF = new_name_jumps_onoff

    def check_missing_posteriors(self, team_name, save_path):
        """
        Checks if posteriors exist for each submission and saves the indices 
        of missing entries into a text file.

        Parameters:
        - team_name (str): Name of the team whose data needs verification.
        - save_path (str): Path where the results will be saved.

        Returns:
        - list: Indices of submissions where posteriors are missing.
        """
        if team_name not in self.gb_instances:
            raise ValueError(f"GBEval instance not found for team: {team_name}")

        gb_instance = self.gb_instances[team_name]
        total_submissions = gb_instance.sub_cat.shape[0]

        if team_name == "erebor":
            submission_path = os.path.join(gb_instance.teamdir, "team_erebor_LDC_submission_Sangria.h5")
            with h5py.File(submission_path, 'r') as f:
                samples_group = f['dgb']['samples']
                df = np.array(samples_group[:])[:, 0] - 1  

            existing_indices = set(df) 
            missing_indices = [i for i in range(total_submissions) if i not in existing_indices]

        else:
            missing_indices = [i for i in tqdm(range(total_submissions), desc=f"Checking {team_name}", leave=False) if gb_instance.get_pdf(i_sub=i) is None]

        file_path = os.path.join(save_path, f"{team_name}_missing_posteriors.txt")
        np.savetxt(file_path, missing_indices, fmt='%d')

        return missing_indices

            
    def moving_covariance(self, data):
        """
        Calculates the moving covariance between multiple series of data.

        Parameters:
        - data (list of list of float): Multiple series of data to analyze.

        Returns:
        - list of float: Moving covariances for the data.
        """
        num_series = len(data)
        moving_covariances = []
        for i in tqdm(range(len(data[0]) - self.window_size + 1)):
            window = [series[i:i + self.window_size] for series in data]
            means = [sum(window[j][k] for j in range(num_series)) / num_series for k in range(self.window_size)]
            cov_matrix = [[(window[j][k] - means[k]) * (window[j][l] - means[l]) for k in range(self.window_size) for l in range(self.window_size)] for j in range(num_series)]
            covariance = sum(cov_matrix[j][k] for j in range(num_series) for k in range(num_series)) / (num_series ** 2)
            moving_covariances.append(covariance)
        return moving_covariances

    def check_convergence(self, posteriors, threshold=0.1):
        """
        Checks convergence of posterior distributions based on standard deviation differences.

        Parameters:
        - posteriors (list of np.ndarray): List of posterior distributions.
        - threshold (float): Threshold for convergence.

        Returns:
        - bool: True if convergence is detected, False otherwise.
        """
        std_devs = [np.std(posterior) for posterior in posteriors]
        diffs = np.diff(std_devs)
        max_diff = np.max(np.abs(diffs))
        return max_diff < threshold

    def moving_std(self, data):
        """
        Calculates the moving standard deviation of a sequence of data.

        Parameters:
        - data (array-like): Input data.

        Returns:
        - numpy.ndarray: Array containing the moving standard deviations.
        """
        return np.sqrt(self.moving_variance(data))

    def moving_average(self, data):
        """
        Calculate the moving average of a sequence of data.

        Parameters:
        - data (array-like): Input data.

        Returns:
        - numpy.ndarray: Array containing the moving averages.
        """
        return np.convolve(data, np.ones(self.window_size), 'valid') / self.window_size


    def moving_variance(self, data):
        """
        Calculates the moving variance of a sequence of data.

        Parameters:
        - data (array-like): Input data.

        Returns:
        - numpy.ndarray: Array containing the moving variances.
        """
        data = np.asarray(data)
        data_sq = np.square(data)
        cumsum = np.cumsum(data)
        cumsum_sq = np.cumsum(data_sq)
        return (cumsum_sq[self.window_size:] - cumsum_sq[:-self.window_size]) / self.window_size - ((cumsum[self.window_size:] - cumsum[:-self.window_size]) / self.window_size) ** 2
        
    def split_list(self, lst):
        """
        Splits a list into approximately equal parts.

        Parameters:
        - lst (list): The list to split.

        Returns:
        - list of lists: The split parts.
        """
        part_length = len(lst) // self.Npart
        remainder = len(lst) % self.Npart
        parts = [lst[i * part_length:(i + 1) * part_length] for i in range(self.Npart)]
        #parts[-1] += lst[self.Npart * part_length:]
        parts[-1] = list(parts[-1])

        if remainder > 0:
            parts[-1].extend(lst[-remainder:])  # Utilisation de extend() pour éviter le broadcasting error

        return parts
        #if remainder > 0:
        #    parts[-1] += lst[-remainder:]         
        
        #return parts

    def interpol(self, x, new_x, Y):
        """
        Performs cubic interpolation on given data.

        Parameters:
        - x (array-like): Original x-coordinates.
        - new_x (array-like): New x-coordinates for interpolation.
        - Y (array-like): Y-values corresponding to x.

        Returns:
        - numpy.ndarray: Interpolated Y-values.
        """
        
        interp_func = interp1d(x, Y, kind='cubic')
        return interp_func(new_x)

    def rescaleX(self, Y_old, N):
        """
        Rescales an array to a new length.

        Parameters:
        - Y_old (array-like): Original array.
        - N (int): New length for rescaling.

        Returns:
        - numpy.ndarray: Rescaled array.
        """
        N_old = len(Y_old)
        return np.arange(N_old) / N_old * N

    def check_consecutive_pairs(self, integer_list):
        """
        Checks if the list contains no consecutive odd numbers and no pair of consecutive even numbers.

        Parameters:
        - integer_list (list of int): List of integers to check.

        Returns:
        - bool: True if conditions are met, False otherwise.
        """
        if len(integer_list) < 2:
            return False
        if all(x % 2 == 0 for x in integer_list):
            return False
        for i in range(len(integer_list) - 1):
            if integer_list[i] + 1 == integer_list[i + 1]:
                return False
        return True


    def check_consecutive_group(self, integer_list):
        """
        Checks for consecutive groups in the list.

        Parameters:
        - integer_list (list of int): List of integers to check.

        Returns:
        - list: List of colors ('black' for groups, 'grey' for others).
        """
        result = []
        i = 0
        while i < len(integer_list):
            j = i + 1
            while j < len(integer_list) and integer_list[j] == integer_list[j - 1] + 1:
                j += 1
            if j - i >= 3:
                result.extend(['black'] * (j - i))
                i = j
            else:
                result.append('grey')
                i += 1
        return result


    def detect_changepoints_with_threshold(self, trace):
        """
        Detect abrupt changepoints in a trace based on a threshold, split into multiple parts.

        Parameters:
        - trace (list or numpy.ndarray): Trace of MCMC samples.

        Returns:
        - list: Detected changepoints.
        - list: Moving average for the trace.
        """
        Traces = self.split_list(trace)
        N = len(trace)
        part_length = N // self.Npart
        changepoints = []
        Moving_std_dev = self.moving_std(trace)
        Rescale = self.split_list(list(Moving_std_dev))

        for i in range(self.Npart):
            moving_avg = self.moving_average(Traces[i])
            moving_std_dev = self.moving_std(Traces[i])
            changepoints += list(np.where(abs(np.array(Rescale[i])) > abs(np.mean(moving_std_dev) + self.Nb_std * np.std(moving_std_dev)))[0] + i * part_length)

        return np.array(changepoints), moving_avg


    def nametogb(self, name):
        """
        Maps a name to the corresponding GBEval instance.

        Parameters:
        - name (str): Team name.

        Returns:
        - GBEval: Corresponding GBEval instance.
        """
        Name = ['APC', 'USA', 'ETH', 'AEI', 'GEE', 'INJ', 'VGB']
        GB = [self.gb_instances['apc-l2it'], self.gb_instances['msfc-montana'], 
              self.gb_instances['eth'], self.gb_instances['erebor'], 
              self.gb_instances['Gee-moo'], 'injection', 'vgb']
        return GB[Name.index(name)]


    def nametoTeamname(self, name):
        """
        Maps a name to the corresponding team name.

        Parameters:
        - name (str): Team name.

        Returns:
        - str: Corresponding team name.
        """
        Name = ['APC', 'USA', 'ETH', 'AEI', 'GEE', 'INJ', 'VGB']
        GB = ['apc-l2it', 'msfc-montana', 'eth', 'erebor', 'Gee-moo', 'Injection', 'vgb']
        return GB[Name.index(name)]


    def nametocat(self, name):
        """
        Maps a name to the corresponding data catalog (DataFrame).

        Parameters:
        - name (str): Team name.

        Returns:
        - pd.DataFrame: Corresponding data catalog.
        """
        Name = ['APC', 'USA', 'ETH', 'AEI', 'GEE', 'INJ', 'VGB']
        CAT = [self.dataframes['apc-l2it'], self.dataframes['msfc-montana'], 
               self.dataframes['eth'], self.dataframes['erebor'], 
               self.dataframes['Gee-moo'], 'dfINJ', 'dfVGB']
        return CAT[Name.index(name)]


    def colorsub(self, namesub):
        """
        Maps a team name to its associated color.

        Parameters:
        - namesub (str): Team name.

        Returns:
        - str: Color associated with the team.
        """
        colors = {
            'apc-l2it': 'b',
            'msfc-montana': 'r',
            'eth': 'g',
            'erebor': 'Tab:orange',
            'Gee-moo': 'Tab:purple'
        }
        return colors.get(namesub, 'k')


    def plot_with_threshold(self, trace=None, Name='APC', i_sub=0, IndexName=0, save_path=None, close=True):
        """
        Plot MCMC trace along with the moving average and threshold.

        Parameters:
        - trace (list or numpy.ndarray): Trace of MCMC samples.
        - Name (str): Name of the team (e.g., 'APC', 'USA').
        - i_sub (int): Index of the submission.
        - IndexName (int): Index of the parameter in the trace.
        - save_path (str, optional): Path to save the plot. If None, the plot will not be saved.
        """
        gb = self.nametogb(Name)
        if trace is None:
            trace = gb.get_pdf(i_sub=i_sub)[self.Name_keys[IndexName]]
            trace = trace[~np.isnan(trace)]
            ParName = self.StringParamsTitle[IndexName]
            Plot = True
        else:
            trace = np.array(trace)
            trace = trace[~np.isnan(trace)]
            ParName = 'unspecified'
            Plot = False
        
        N = len(trace)
        indices_of_changepoints = self.detect_changepoints_with_threshold(trace)[0] + int(self.window_size / 2)
        moving_avg = self.moving_average(trace)
        moving_std_dev = self.moving_std(trace)

        fig, axs = plt.subplots(2, 1, figsize=(20, 12))
        plt.suptitle(f"{self.nametoTeamname(Name)} | $i_{{sub}} = $ {i_sub} | {ParName}")
        ax0, ax1 = axs

        color = self.check_consecutive_group(indices_of_changepoints)
        for i, changepoint in enumerate(indices_of_changepoints):
            ax0.axvline(changepoint, ls='--', c=color[i])
            ax1.axvline(changepoint, ls='--', c=color[i])

        ax0.plot(trace, label='Trace', color='blue')
        ax0.plot(self.rescaleX(moving_avg, N), moving_avg, label=f'Moving Average (window={self.window_size})', color='green')
        ax0.set_ylabel(f'Trace : {self.StringParams[IndexName]}')
        ax0.legend()

        X = np.arange(len(trace))
        Yred = []
        Yorange = []
        Traces = self.split_list(trace)
        part_length = N // self.Npart
        remainder = N % self.Npart

        for i in range(self.Npart):
            moving_avg = self.moving_average(list(np.array(Traces[i])[~np.isnan(Traces[i])]))
            moving_avg = list(np.array(moving_avg)[~np.isnan(moving_avg)])
            moving_std_dev = self.moving_std(list(np.array(Traces[i])[~np.isnan(Traces[i])]))
            moving_std_dev = list(np.array(moving_std_dev)[~np.isnan(moving_std_dev)])

            if i == self.Npart - 1:
                Yred += list(np.mean(moving_std_dev) * np.ones(part_length + remainder))
                Yorange += list(abs(np.mean(moving_std_dev) + self.Nb_std * np.std(moving_std_dev)) * np.ones(part_length + remainder))
            else:
                Yred += list(np.mean(moving_std_dev) * np.ones(part_length))
                Yorange += list(abs(np.mean(moving_std_dev) + self.Nb_std * np.std(moving_std_dev)) * np.ones(part_length))

        ax1.plot(X, Yred, color='purple', label=f'STD Average on Npart = {self.Npart}')
        ax1.plot(X, Yorange, color='orange', label=f'Threshold ({self.Nb_std}x rolling std) on Npart = {self.Npart}')
        ax1.set_xlabel('Steps')
        ax1.set_ylabel(f'STD : {self.StringParams[IndexName]}')
        ax1.legend()

        if save_path:
            save_file = f"{save_path}/{Name}_{i_sub}_{self.Name_keys[IndexName]}_STD{self.Nb_std}_win{self.window_size}_Npart{self.Npart}.png"
            plt.savefig(save_file)
        if close: plt.close()

    def check_overlap(self, interval1, interval2):
        """
        Checks if two intervals overlap.

        Parameters:
        - interval1 (tuple): First interval as (center, error).
        - interval2 (tuple): Second interval as (center, error).

        Returns:
        - bool: True if the intervals overlap, False otherwise.
        """
        center1, error1 = interval1
        center2, error2 = interval2
        return ((center1 + error1) >= (center2 - error2)) and ((center2 + error2) >= (center1 - error1))


    def nametogb(self, name):
        """
        Maps a name to the corresponding GBEval instance.

        Parameters:
        - name (str): Team name.

        Returns:
        - GBEval: Corresponding GBEval instance.
        """
        name_to_key = {"APC": "apc-l2it",
                       "USA": "msfc-montana",
                       "ETH": "eth",
                       "AEI": "erebor",
                       "GEE": "Gee-moo"}

        key = name_to_key.get(name)
        if key is None:
            raise ValueError(f"Unknown team name: {name}")

        if key not in self.gb_instances:
            gb = GBEval(key, self.workdir)
            gb.load_from_workspace()
            self.gb_instances[key] = gb

        return self.gb_instances[key]



    def nametocat(self, name):
        """
        Maps a name to the corresponding data catalog.

        Parameters:
        - name (str): Team name.

        Returns:
        - pd.DataFrame: Corresponding data catalog.
        """
        name_to_key = {"APC": "apc-l2it",
                       "USA": "msfc-montana",
                       "ETH": "eth",
                       "AEI": "erebor",
                       "GEE": "Gee-moo"}
        key = name_to_key.get(name)
        if key is None:
            raise ValueError(f"Unknown team name: {name}")
        
        if key not in self.dataframes:
            self.load_team_data(key, f"{name}_full.csv")
        
        return self.dataframes[key]

    def colorsub(self, namesub):
        """
        Maps a team name to its associated color.

        Parameters:
        - namesub (str): Team name.

        Returns:
        - str: Color associated with the team.
        """
        colors = {
            'apc-l2it': 'b',
            'msfc-montana': 'r',
            'eth': 'g',
            'erebor': 'Tab:orange',
            'Gee-moo': 'Tab:purple'
        }
        return colors.get(namesub, 'k')


    def plot_chains_GB(self, index, name, residual=False, save_path=None, close=True):
        """
        Plot MCMC chains for a specific Galactic Binary and parameter set.

        Parameters:
        - index (int): Index of the submission.
        - name (str): Team name (e.g., 'APC', 'USA').
        - residual (bool): If True, plot residuals instead of absolute values.
        - save_path (str, optional): Path to save the plot. If None, plot is not saved.
        """
        Name = self.nametoTeamname(name)
        gb = self.nametogb(name)
        cat = self.nametocat(name)

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f'| {Name} : Nb {index} |', fontsize=40)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            pdf = gb.get_pdf(i_sub=index)[self.Name_keys[i]]

            mean, std = cat[self.Params[i]][index], cat['Error_' + self.Params[i]][index]
            mean_pdf, std_pdf = np.mean(pdf), np.std(pdf)

            if residual:
                ax.plot(pdf - mean, color=self.colorsub(Name), alpha=0.3, label=f'{Name}: Nb {index}')
                ax.axhline(mean_pdf - mean, color='k', linestyle='--', linewidth=2)
            else:
                ax.plot(pdf, color=self.colorsub(Name), alpha=0.3, label=f'{Name}: Nb {index}')
                ax.axhline(mean_pdf, color='k', linestyle='--', linewidth=2)
                ax.axhline(mean, color=self.colorsub(Name), linestyle='--', linewidth=2)
                ax.axhline(mean + 5 * std, color=self.colorsub(Name), linestyle='-', linewidth=2)
                ax.axhline(mean - 5 * std, color=self.colorsub(Name), linestyle='-', linewidth=2)

            ax.set_title(f'Parameter: {self.StringParams[i]}')
            ax.set_xlabel(self.StringParams[i], fontsize=30)
            ax.grid(True, which="both", ls="-")

        axs[2, 2].axis('tight')
        axs[2, 2].axis('off')

        plt.tight_layout()

        if save_path:
            full_path = f"{save_path}/{name}/{index}.png"
            os.makedirs(os.path.dirname(full_path), exist_ok=True)
            plt.savefig(full_path)
        else:
            plt.show()

        if close: plt.close()


    def new_Name_keys(self, Name_keys, Name_OnOFF):
        """
        Filters Name_keys based on the binary list Name_OnOFF.

        Parameters:
        - Name_keys (list of str): List of parameter names.
        - Name_OnOFF (list of int): Binary list indicating which keys to keep (1) or discard (0).

        Returns:
        - list of str: Filtered Name_keys.
        """
        return [Name_keys[k] for k in range(len(Name_OnOFF)) if Name_OnOFF[k] == 1]


    def stack_hist(self, N):
        """
        Computes a stacked histogram for the given data.

        Parameters:
        - N (np.ndarray): 2D array of shape (8, M), where 8 is the number of parameters,
          and M is the number of data points per parameter.

        Returns:
        - np.ndarray: Array of shape (8, 3) containing stacked counts for each parameter.
        """
        Bar = []
        for j in range(8):
            Bar_j = np.zeros(3)  
            for i in range(N.shape[1]):
                Bar_j[int(N[j, i])] += 1
            Bar.append(Bar_j)
        return np.asarray(Bar)

    def process_team_data(self, team_name, df_team, gb_instance, save_path):
        """
        Process and analyze data for a specific team.

        Parameters:
        - team_name (str): Name of the team (e.g., 'APC', 'USA').
        - df_team (pd.DataFrame): DataFrame containing the team's data.
        - gb_instance (GBEval): Instance of GBEval for the team.
        - save_path (str): Path to save the mismatch data.

        Returns:
        - np.ndarray: Stacked histogram of mismatches.
        """
        file_path = f"{save_path}/{team_name}_dismatch_Post_Sub.txt"
        
        if not os.path.exists(file_path):
            L_team = np.zeros((gb_instance.sub_cat.shape[0], len(self.Name_keys)))
            for i in tqdm(range(gb_instance.sub_cat.shape[0]), desc=f'Processing: {gb_instance.team}'):
                pst = gb_instance.get_pdf(i_sub=i)
                if pst is not None:
                    for j in range(len(self.Name_keys)):
                        pdf = pst[self.Name_keys[j]]
                        mean_pdf = np.mean(pdf)
                        condition = self.check_overlap(
                            [df_team[self.Params[j]][i], df_team[f'Error_{self.Params[j]}'][i]],
                            [mean_pdf, 0]
                        )
                        if not condition:
                            L_team[i, j] = 1
                else:
                    L_team[i] -= 1
            
            np.savetxt(file_path, L_team)
        else:
            L_team = np.loadtxt(file_path)
        
        return self.stack_hist(L_team.T + 1)
        
    def process_aei_data(self, df_team, gb_instance, save_path):
        """
        Process and analyze data for AEI with specific handling of submission files.

        Parameters:
        - df_team (pd.DataFrame): DataFrame containing AEI's data.
        - gb_instance (GBEval): Instance of GBEval for AEI.
        - save_path (str): Path to save the mismatch data.

        Returns:
        - np.ndarray: Stacked histogram of mismatches.
        """
        file_path = os.path.join(save_path, "AEI_dismatch_Post_Sub.txt")
        
        if not os.path.exists(file_path):
            submission = os.path.join(gb_instance.teamdir, "team_erebor_LDC_submission_Sangria.h5")
            with h5py.File(submission, 'r') as f:
                samples_group = f['dgb']['samples']
                df = pd.DataFrame(samples_group[:])
            
            L_AEI = np.zeros((gb_instance.sub_cat.shape[0], len(self.Name_keys)))
            
            for i in tqdm(range(gb_instance.sub_cat.shape[0]), desc=f'Processing: {gb_instance.team}'):
                i_sub = i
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
                cat = df_filtered.iloc[:, columns_to_keep]
                cat = cat.rename(columns=dnames)
                cat["InitialPhase"] *= -1.
                cat.index = [i for i in range(len(cat))]
                
                numpy_cat = cat.to_numpy()
                dtype = np.dtype([('Frequency', '<f8'), 
                                  ('Amplitude', '<f8'), 
                                  ('FrequencyDerivative', '<f8'), 
                                  ('EclipticLongitude', '<f8'), 
                                  ('InitialPhase', '<f8'), 
                                  ('Polarization', '<f8'), 
                                  ('EclipticLatitude', '<f8'), 
                                  ('Inclination', '<f8')])
                
                ldc_chain = np.empty(numpy_cat.shape[0], dtype=dtype)
                for j, col_name in enumerate(cat.columns):
                    ldc_chain[col_name] = numpy_cat[:, j]
                ldc_chain = np.array(ldc_chain, dtype=dtype)
                
                pst = ldc_chain
                if pst is not None:
                    for j in range(len(self.Name_keys)):
                        pdf = pst[self.Name_keys[j]]
                        mean_pdf = np.mean(pdf)
                        condition = self.check_overlap(
                            [df_team[self.Params[j]][i], df_team[f'Error_{self.Params[j]}'][i]],
                            [mean_pdf, 0]
                        )
                        if not condition:
                            L_AEI[i, j] = 1
                else:
                    L_AEI[i] -= 1
            
            np.savetxt(file_path, L_AEI)
        else:
            L_AEI = np.loadtxt(file_path)
        
        return self.stack_hist(L_AEI.T + 1)


    def plot_issues(self, data_dict, save_path, log_scale=False, close=True):
        """
        Generate bar plots for issues with posteriors across multiple submissions.

        Parameters:
        - data_dict (dict): Dictionary where keys are team names (e.g., 'APC', 'USA') and values are data arrays (e.g., Tab_APC, Tab_USA, ...).
        - save_path (str): Path to save the generated plots.
        - log_scale (bool): If True, apply logarithmic scale to the y-axis.
        """
        alpha = 1
        bar_width = 0.15
        space = 0.2
        n_teams = len(data_dict)
        bar_positions = np.array([i * (n_teams * bar_width + space) for i in range(3)])

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle('Issue with posteriors', fontsize=35)
        fig.delaxes(axs[2, 2])

        team_keys = list(data_dict.keys())

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]

            for t, team in enumerate(team_keys):
                full_name = self.team_mapping.get(team, team)
                team_data = data_dict[team]
                color = self.colorsub(full_name)
                ax.bar(bar_positions + (t - (n_teams - 1) / 2) * bar_width, team_data[i], color=color, alpha=alpha, width=bar_width)

                for j in range(len(bar_positions)):
                    ax.text(bar_positions[j] + (t - (n_teams - 1) / 2) * bar_width, team_data[i][j], str(int(team_data[i][j])), color=color, ha='center', va='bottom')

            ax.set_title(f'Parameters: {self.ShortStringParams[i]}', fontsize=30)
            if row == 2:
                ax.set_xlabel('Convergence', fontsize=30)
            if col == 0:
                ax.set_ylabel('Count', fontsize=30)
            ax.grid(True, which="both", ls="-")
            ax.set_xticks(bar_positions)
            ax.set_xticklabels(['No posteriors', r'$\mu_{pst} \in \mu_{sub} \pm \sigma_{sub}$', r'$\mu_{pst} \notin \mu_{sub} \pm \sigma_{sub}$'], fontsize=22)

            if log_scale:
                ax.set_yscale('log')

        for j in range(len(team_keys)):
            full_name = self.team_mapping.get(team_keys[j], team_keys[j])
            color = self.colorsub(full_name)
            axs[0, 0].bar(0, 0, color=color, alpha=alpha, width=bar_width, label=self.nametoTeamname(team_keys[j]))
            
        fig.legend(loc='lower right', fontsize=40)

        if not os.path.exists(save_path):
            os.makedirs(save_path)

        plot_name = f"{save_path}/Issue{'_log' if log_scale else ''}.png"
        plt.tight_layout()
        plt.savefig(plot_name)
        if close: plt.close()
        print(f"Plot saved to: {plot_name}")

    def plot_issues_rate(self, data_dict, submission_instances, save_path, log_scale=False, close=True):
        """
        Generate bar plots for normalized issues with posteriors across multiple submissions.

        Parameters:
        - data_dict (dict): Dictionary where keys are team names (e.g., 'APC', 'USA') and values are data arrays (e.g., Tab_APC, Tab_USA, ...).
        - submission_instances (dict): Dictionary mapping team names to their GBEval instances.
        - save_path (str): Path to save the generated plots.
        - log_scale (bool): If True, apply logarithmic scale to the y-axis.
        """
        alpha = 1
        bar_width = 0.15
        space = 0.2
        n_teams = len(data_dict)
        bar_positions = np.array([i * (n_teams * bar_width + space) for i in range(3)])

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle('Normalized Issue Rates with Posteriors', fontsize=35)
        fig.delaxes(axs[2, 2])

        team_keys = list(data_dict.keys())
        submission_sizes = {team: submission_instances[self.team_mapping[team]].sub_cat.shape[0] / 100 for team in team_keys}

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]

            for t, team in enumerate(team_keys):
                full_name = self.team_mapping.get(team, team)
                team_data = data_dict[team]
                normalized_data = team_data[i] / submission_sizes[team]
                color = self.colorsub(full_name)
                ax.bar(bar_positions + (t - (n_teams - 1) / 2) * bar_width, normalized_data, color=color, alpha=alpha, width=bar_width)

                for j in range(len(bar_positions)):
                    ax.text(bar_positions[j] + (t - (n_teams - 1) / 2) * bar_width, normalized_data[j], f"{round(normalized_data[j], 1)}%", color=color, ha='center', va='bottom', fontsize=18)

            ax.set_title(f'Parameters: {self.ShortStringParams[i]}', fontsize=30)
            if row == 2:
                ax.set_xlabel('Convergence', fontsize=30)
            if col == 0:
                ax.set_ylabel('% per category', fontsize=30)
            ax.grid(True, which="both", ls="-")
            ax.set_xticks(bar_positions)
            ax.set_xticklabels(['No posteriors', r'$\mu_{pst} \in \mu_{sub} \pm \sigma_{sub}$', r'$\mu_{pst} \notin \mu_{sub} \pm \sigma_{sub}$'], fontsize=25)

            if log_scale:
                ax.set_yscale('log')

        for j in range(len(team_keys)):
            full_name = self.team_mapping.get(team_keys[j], team_keys[j])
            color = self.colorsub(full_name)
            axs[0, 0].bar(0, 0, color=color, alpha=alpha, width=bar_width, label=self.nametoTeamname(team_keys[j]))

        fig.legend(loc='lower right', fontsize=40)

        if not os.path.exists(save_path):
            os.makedirs(save_path)

        plot_name = f"{save_path}/IssueRate{'_log' if log_scale else ''}.png"
        plt.savefig(plot_name)
        if close: plt.close()
        print(f"Plot saved to: {plot_name}")


    def plot_distribution_issues(self, team_name, L_team, gb_instance, save_path, log_scale=False, close=True):
        """
        Generate histograms for parameter distributions and their issues for a specific team.

        Parameters:
        - team_name (str): Name of the team (e.g., 'APC', 'USA', 'ETH').
        - L_team (np.ndarray): Array indicating parameter issues for each submission.
        - gb_instance (GBEval): GBEval instance for the team.
        - save_path (str): Path to save the generated plots.
        - log_scale (bool): If True, apply logarithmic scale to the y-axis.
        """
        N_Good_channel = 0
        Pb_Conv = []
        color = self.colorsub(self.team_mapping.get(team_name, team_name))
        for i in range(len(L_team)):
            if list(L_team[i][0:6]) == [0.0] * 6:
                N_Good_channel += 1
            else:
                if L_team[i][0] != -1.0:
                    Pb_Conv.append(i)

        Where_team = [list(np.where(L_team.T[i] == 1)[0]) for i in range(len(self.Name_keys))]

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            data = gb_instance.sub_cat[self.Name_keys[i]]
            valid_indices = np.array(Where_team[i])[np.array(Where_team[i]) < len(data)]

            if self.Name_keys[i] in ['Frequency', 'Amplitude', 'FrequencyDerivative']:
                data = np.log10(np.abs(data))
                filtered_data = data[valid_indices]
            else:
                filtered_data = data[valid_indices]
            
            ax.hist(data, bins=100, color=color, alpha=0.2)
            ax.hist(filtered_data, bins=100, color=color)
            ax.set_title(f'Parameters: {self.ShortStringParams[i]}', fontsize=30)
            ax.set_xlabel(self.StringParams[i], fontsize=30)
            ax.set_ylabel('Count', fontsize=30)
            ax.grid(True, which="both", ls="-")

            if log_scale:
                ax.set_yscale('log')

        plt.tight_layout()
        axs[0, 0].hist([], color=color, alpha=0.2, label='All submission')
        axs[0, 0].hist([], color=color, label=r'$\mu_{pst} \notin \mu_{sub} \pm \sigma_{sub}$')
        fig.legend(loc='lower right', fontsize=30)
        fig.delaxes(axs[2, 2])

        plot_name = f"{save_path}/Distrib_issue_{team_name}{'_log' if log_scale else ''}.png"
        plt.savefig(plot_name)
        if close: plt.close()

    def plot_team_distributions(self, team_name, gb_instance, Where_team, save_path, close=True):
        """
        Plot histograms for each parameter of a specific team.

        Parameters:
        - team_name (str): Name of the team (e.g., 'APC', 'USA').
        - gb_instance (GBEval): Instance of GBEval for the team.
        - Where_team (list): List of indices where issues were detected for each parameter.
        - save_path (str): Path to save the generated plots.
        """
        color = self.colorsub(self.team_mapping.get(team_name, team_name))
        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            data = gb_instance.sub_cat[self.Name_keys[i]]
            valid_indices = np.array(Where_team[i])[np.array(Where_team[i]) < len(data)]
            
            if self.Name_keys[i] in ['Frequency', 'Amplitude', 'FrequencyDerivative']:
                data = np.log10(np.abs(data))
                filtered_data = data[valid_indices]
            else:
                filtered_data = data[valid_indices]

            ax.hist(data, bins=100, color=color, alpha=0.2)
            ax.hist(filtered_data, bins=100, color=color)
            ax.set_title(f'Parameters: {self.ShortStringParams[i]}', fontsize=20)
            ax.set_xlabel(self.StringParams[i], fontsize=30)
            ax.set_ylabel('Count', fontsize=30)
            ax.grid(True, which="both", ls="-")

        plt.tight_layout()
        axs[0, 0].hist([], color=color, alpha=0.2, label='All submission')
        axs[0, 0].hist([], color=color, label=r'$\mu_{pst} \notin \mu_{sub} \pm \sigma_{sub}$')
        fig.legend(loc='lower right', fontsize=30)
        fig.delaxes(axs[2, 2])

        save_file = f"{save_path}/Distrib_issue_{team_name}.png"
        plt.savefig(save_file)
        if close: plt.close()



    def calculate_team_issues(self, L_team):
        """
        Calculate the number of good channels, problematic submissions, and issue locations for a team.

        Parameters:
        - L_team (np.ndarray): Array of issues for the team.

        Returns:
        - tuple: (N_Good_channel, Pb_Conv, Where_team)
            N_Good_channel (int): Number of good channels.
            Pb_Conv (list): Indices of problematic submissions.
            Where_team (list): Indices where issues were detected for each parameter.
        """
        N_Good_channel = 0
        Pb_Conv = []
        for i in range(len(L_team)):
            if list(L_team[i][0:6]) == [0.0] * 6:
                N_Good_channel += 1
            else:
                if L_team[i][0] != -1.0:
                    Pb_Conv.append(i)
        Where_team = [list(np.where(L_team.T[i] == 1)[0]) for i in range(len(self.Name_keys))]
        return N_Good_channel, Pb_Conv, Where_team

    def process_jumps(self, team_name, gb_instance, save_path):
        """
        Process and analyze jumps for a specific team and save the results.

        Parameters:
        - team_name (str): Name of the team (e.g., 'APC').
        - gb_instance (GBEval): Instance of GBEval for the team.
        - save_path (str): Path where the results will be saved.

        Returns:
        - np.ndarray: Stacked histogram of jumps.
        """
        file_path = f"{save_path}/{team_name}_Jumps_Post_Sub_{self.Nb_std}.txt"

        if not os.path.exists(file_path):
            L_team = np.zeros((gb_instance.sub_cat.shape[0], len(self.Name_keys)))
            for i in tqdm(range(gb_instance.sub_cat.shape[0]), desc=f'Processing jumps for: {gb_instance.team}'):
                pst = gb_instance.get_pdf(i_sub=i)
                if pst is not None:
                    for j in range(len(self.Name_keys)):
                        if self.Name_Jumps_OnOFF[j] == 1:
                            pdf = pst[self.Name_keys[j]]
                            indices_of_changepoints = self.detect_changepoints_with_threshold(list(pdf))[0]
                            if self.check_consecutive_pairs(indices_of_changepoints):
                                L_team[i, j] = 1
                else:
                    L_team[i] -= 1
            
            np.savetxt(file_path, L_team)
        else:
            L_team = np.loadtxt(file_path)

        return L_team
        
    def calculate_jumps_issues(self, L_team):
        """
        Calculate jump-related metrics for a team.

        Parameters:
        - L_team (np.ndarray): Matrix indicating jumps for each parameter and submission.

        Returns:
        - tuple: (N_Good_channel, Pb_Jumps, Where)
            - N_Good_channel (int): Number of submissions with no jumps.
            - Pb_Jumps (list): List of indices with problematic jumps.
            - Where (list): Indices of jumps for each parameter.
        """
        N_Good_channel = 0
        Pb_Jumps = []
        for i in range(len(L_team)):
            if list(L_team[i][0:6]) == [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]:
                N_Good_channel += 1
            else:
                if L_team[i][0] != -1.0:
                    Pb_Jumps.append(i)
        
        Where = [list(np.where(L_team.T[i] == 1)[0]) for i in range(len(self.Name_keys))]
        return N_Good_channel, Pb_Jumps, Where        

    def process_aei_jumps(self, gb_instance, save_path):
        """
        Process AEI-specific jump data, detect changepoints, and save results.

        Parameters:
        - gb_instance (GBEval): Instance of GBEval for AEI.
        - save_path (str): Path for saving results.

        Returns:
        - np.ndarray: Processed jump data for AEI.
        """
        file_path = os.path.join(save_path, f"AEI_Jumps_Post_Sub_{self.Nb_std}.txt")
        
        if not os.path.exists(file_path):
            L_AEI = np.zeros((gb_instance.sub_cat.shape[0], len(self.Name_keys)))
            submission_path = os.path.join(gb_instance.teamdir, "team_erebor_LDC_submission_Sangria.h5")
            
            with h5py.File(submission_path, 'r') as f:
                samples_group = f['dgb']['samples']
                df = pd.DataFrame(samples_group[:])
            
            for i in tqdm(range(gb_instance.sub_cat.shape[0]), desc=f'Processing: {gb_instance.team}'):
                i_sub = i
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
                cat["InitialPhase"] *= -1
                cat.index = range(len(cat))
                
                numpy_cat = cat.to_numpy()
                dtype = np.dtype([(key, '<f8') for key in self.Name_keys])
                ldc_chain = np.empty(numpy_cat.shape[0], dtype=dtype)
                
                for j, col_name in enumerate(cat.columns):
                    ldc_chain[col_name] = numpy_cat[:, j]
                
                pst = ldc_chain
                
                if pst is not None:
                    for j, key in enumerate(self.Name_keys):
                        pdf = pst[key]
                        indices = self.detect_changepoints_with_threshold(list(pdf))[0]
                        L_AEI[i, j] = 1 if self.check_consecutive_pairs(indices) else 0
                else:
                    L_AEI[i] -= 1
            
            np.savetxt(file_path, L_AEI)
        else:
            L_AEI = np.loadtxt(file_path)
        
        return L_AEI

    def plot_jumps(self, data_dict, save_path, log_scale=False, close=True):
        """
        Generate bar plots for jumps or discontinuities in posteriors across multiple submissions.

        Parameters:
        - data_dict (dict): Dictionary where keys are team names and values are data arrays (e.g., Tab_APC, Tab_USA, ...).
        - save_path (str): Path to save the generated plots.
        - log_scale (bool): If True, apply logarithmic scale to the y-axis.
        """
        alpha = 1
        bar_width = 0.25
        space = 0.2
        n_teams = len(data_dict)
        bar_positions = np.array([i * (n_teams * bar_width + space) for i in range(3)])

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle('Jumps or discontinuity with posteriors', fontsize=35)
        fig.delaxes(axs[2, 2])

        team_keys = list(data_dict.keys())

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]

            for t, team in enumerate(team_keys):
                full_name = self.team_mapping.get(team, team)
                team_data = data_dict[team]
                color = self.colorsub(full_name)
                ax.bar(bar_positions + (t - (n_teams - 1) / 2) * bar_width, team_data[i], color=color, alpha=alpha, width=bar_width)

                for j in range(len(bar_positions)):
                    ax.text(bar_positions[j] + (t - (n_teams - 1) / 2) * bar_width, team_data[i][j], str(int(team_data[i][j])), color=color, ha='center', va='bottom')

            ax.set_title(f'Parameters: {self.ShortStringParams[i]}', fontsize=30)
            if row == 2:
                ax.set_xlabel('Convergence', fontsize=30)
            if col == 0:
                ax.set_ylabel('Count', fontsize=30)
            ax.grid(True, which="both", ls="-")
            ax.set_xticks(bar_positions)
            ax.set_xticklabels(['No posteriors', r'Good convergence', r'Jumps or discontinuity'], fontsize=22)

            if log_scale:
                ax.set_yscale('log')

        for j in range(len(team_keys)):
            full_name = self.team_mapping.get(team_keys[j], team_keys[j])
            color = self.colorsub(full_name)
            axs[0, 0].bar(0, 0, color=color, alpha=alpha, width=bar_width, label=self.nametoTeamname(team_keys[j]))

        fig.legend(loc='lower right', fontsize=40)

        if not os.path.exists(save_path):
            os.makedirs(save_path)

        plot_name = f"{save_path}/Jumps{'_log' if log_scale else ''}.png"
        plt.tight_layout()
        plt.savefig(plot_name)
        if close: plt.close()
        print(f"Plot saved to: {plot_name}")

    def plot_jumps_rate(self, data_dict, submission_instances, save_path, log_scale=False, close=True):
        """
        Generates normalized bar plots for jumps or discontinuities per category in posteriors.

        Parameters:
        - data_dict (dict): Dictionary where keys are team names (e.g., 'APC', 'USA') and values are data arrays (e.g., Tab_APC, Tab_USA, ...).
        - submission_instances (dict): Dictionary mapping team names to their corresponding GBEval instances.
        - save_path (str): Path to save the generated plots.
        - log_scale (bool): If True, applies logarithmic scale to the y-axis.

        Example:
        .. code-block:: python

            analysis.plot_jumps_rate(data_dict, submission_instances, save_path, log_scale=False)
        """
        alpha = 1
        bar_width = 0.25
        space = 0.2
        n_teams = len(data_dict)
        bar_positions = np.array([i * (n_teams * bar_width + space) for i in range(3)])

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle('Jumps or Discontinuities - Normalized Rate', fontsize=35)
        fig.delaxes(axs[2, 2])

        team_keys = list(data_dict.keys())
        submission_sizes = {team: submission_instances[self.team_mapping.get(team, team)].sub_cat.shape[0] / 100 for team in team_keys}

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]

            for t, team in enumerate(team_keys):
                normalized_data = data_dict[team][i] / submission_sizes[team]
                full_name = self.team_mapping.get(team, team)
                color = self.colorsub(full_name)

                ax.bar(bar_positions + (t - (n_teams - 1) / 2) * bar_width, normalized_data, color=color, alpha=alpha, width=bar_width)

                for j in range(len(bar_positions)):
                    ax.text(
                        bar_positions[j] + (t - (n_teams - 1) / 2) * bar_width,
                        normalized_data[j],
                        f"{normalized_data[j]:.1f}%",
                        color=color,
                        ha='center',
                        va='bottom'
                    )

            ax.set_title(f'Parameters: {self.ShortStringParams[i]}', fontsize=20)
            if row == 2:
                ax.set_xlabel('Convergence', fontsize=25)
            if col == 0:
                ax.set_ylabel('Percentage per Category', fontsize=25)
            ax.grid(True, which="both", ls="-")
            ax.set_xticks(bar_positions)
            ax.set_xticklabels(['No posteriors', r'Good convergence', r'Jumps'], fontsize=22)

            if log_scale:
                ax.set_yscale('log')

        for j in range(len(team_keys)):
            full_name = self.team_mapping.get(team_keys[j], team_keys[j])
            color = self.colorsub(full_name)
            axs[0, 0].bar(0, 0, color=color, alpha=alpha, width=bar_width, label=self.nametoTeamname(team_keys[j]))

        fig.legend(loc='lower right', fontsize=20)

        if not os.path.exists(save_path):
            os.makedirs(save_path)

        plot_name = f"{save_path}/JumpsRate{'_log' if log_scale else ''}.png"
        plt.tight_layout()
        plt.savefig(plot_name)
        if close: plt.close()
        print(f"Plot saved to: {plot_name}")
            
    def process_team_jumps(self, L_team, Name_keys):
        """
        Processes jumps or discontinuities for a specific team.

        Parameters:
        - L_team (np.ndarray): Array containing jump data for the team.
        - team_name (str): Name of the team (e.g., 'APC', 'USA').
        - Name_keys (list): List of parameter names.

        Returns:
        - tuple: (N_Good_channel, Pb_Jumps, Where)
            - N_Good_channel (int): Number of good channels.
            - Pb_Jumps (list): Indices of problematic jumps.
            - Where (list): Indices where jumps occur for each parameter.
        """
        N_Good_channel = 0
        Pb_Jumps = []

        for i in range(len(L_team)):
            if list(L_team[i][0:6]) == [0.0] * 6:
                N_Good_channel += 1
            else:
                if L_team[i][0] != -1.0:
                    Pb_Jumps.append(i)

        Where = [list(np.where(L_team.T[i] == 1)[0]) for i in range(len(Name_keys))]
        return N_Good_channel, Pb_Jumps, Where
                       
