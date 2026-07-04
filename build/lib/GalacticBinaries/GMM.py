import numpy as np
import matplotlib.pyplot as plt
import os
import pandas as pd
import warnings
from sklearn.mixture import GaussianMixture
from tqdm import tqdm
import h5py
from gbeval import GBEval

class GMManalyse:
    """
    A class to handle operations related to Gaussian Mixture Models and posterior data processing.
    """

class GMManalyse:
    def __init__(self, workdir, src_folder, load_data_folder, df):
        """
        Initialize the GMManalyse class with working directories and configuration.

        Parameters:
        workdir (str): Path to the working directory.
        src_folder (str): Path to the source folder for figures.
        load_data_folder (str): Path to the folder containing data to load.
        df (pd.DataFrame): DataFrame containing the sample data (optional for AEI).
        """
        self.workdir = workdir
        self.src_folder = src_folder
        self.load_data_folder = load_data_folder
        self.df = df

        self.params = ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']
        self.string_params = [r'Frequency in Hz', r'${\cal A}$', r'$\dot{f}$ in Hz.s$^{-1}$',
                              r'Ecliptic Latitude $\lambda$ in rad', r'Ecliptic Longitude $\beta$ in rad',
                              r'$\iota$ in rad', r'Initial Phase $\phi_0$', r'Polarization $\Psi$']
        self.short_string_params = [r'f', r'${\cal A}$', r'$\dot{f}$', r'$\lambda$', r'$\beta$', r'$\iota$', r'$\phi_0$', r'$\Psi$']
        self.colors = ['C0', 'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7']
        self.name_keys = ['Frequency', 'Amplitude', 'FrequencyDerivative', 'EclipticLatitude',
                          'EclipticLongitude', 'Inclination', 'InitialPhase', 'Polarization']

        self.gmm_paths = {
            "APC": os.path.join(workdir, "GMM/APC/"),
            "USA": os.path.join(workdir, "GMM/USA/"),
            "ETH": os.path.join(workdir, "GMM/ETH/"),
            "AEI": os.path.join(workdir, "GMM/AEI/"),
            "GEE": os.path.join(workdir, "GMM/GEE/")
        }

    def stack_hist(self, N_GMM):
        """
        Generate a histogram of the number of Gaussian components for each parameter.

        Parameters:
        N_GMM (np.ndarray): 2D array where each row represents a subset and each column represents a parameter.

        Returns:
        np.ndarray: Histogram data for each parameter.
        """
        Bar_GMM = []
        for j in range(8):
            Bar_GMM_j = np.zeros((21))
            for i in range(N_GMM.shape[1]):
                Bar_GMM_j[int(N_GMM[j, i])] += 1
            Bar_GMM.append(Bar_GMM_j)
        return np.asarray(Bar_GMM)

    def posterior_aei(self, i_sub):
        """
        Process posterior data for a specific subset index.

        Parameters:
        i_sub (int): Subset index to filter the data.

        Returns:
        np.ndarray: Structured array containing the filtered and processed posterior data.
        """
        df_filtered = self.df[self.df[0] - 1 == i_sub]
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
        cat["InitialPhase"] *= -1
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
        return ldc_chain
    def colorsub(self, namesub):
        """
        Determine the color associated with a given team.

        Parameters:
        namesub (str): The team identifier.

        Returns:
        str: The color corresponding to the team.
        """
        if namesub == 'apc-l2it':
            return 'b'
        elif namesub == 'msfc-montana':
            return 'r'
        elif namesub == 'eth':
            return 'g'
        return 'k'
        
    def get_median(self, lst):
        """
        Calculate the median of a list.

        Parameters:
        lst (list): A list of numerical values.

        Returns:
        float: The median of the list.
        """
        lst_cnt = len(lst)
        mid_idx = int(lst_cnt / 2)
        if lst_cnt % 2 != 0:
            return lst[mid_idx]
        return (lst[mid_idx - 1] + lst[mid_idx]) / 2

    def get_lower_half(self, lst):
        """
        Get the lower half of a sorted list.

        Parameters:
        lst (list): A list of numerical values.

        Returns:
        list: The lower half of the list.
        """
        mid_idx = math.floor(len(lst) / 2)
        return lst[0:mid_idx]

    def get_upper_half(self, lst):
        """
        Get the upper half of a sorted list.

        Parameters:
        lst (list): A list of numerical values.

        Returns:
        list: The upper half of the list.
        """
        mid_idx = math.ceil(len(lst) / 2)
        return lst[mid_idx:]

    def show_results(self, lst):
        """
        Calculate the quartiles and interquartile range of a list.

        Parameters:
        lst (list): A list of numerical values.

        Returns:
        tuple: The first quartile (Q1), median (Q2), and third quartile (Q3).
        """
        lst.sort()
        q1 = self.get_median(self.get_lower_half(lst))
        q2 = self.get_median(lst)
        q3 = self.get_median(self.get_upper_half(lst))
        return q1, q2, q3

    def show_results2(self, lst):
        """
        Display and calculate the quartiles and interquartile range of a list.

        Parameters:
        lst (list): A list of numerical values.

        Returns:
        tuple: The first quartile (Q1), median (Q2), and third quartile (Q3).
        """
        lst.sort()
        q1 = self.get_median(self.get_lower_half(lst))
        q2 = self.get_median(lst)
        q3 = self.get_median(self.get_upper_half(lst))
        qr = q3 - q1

        print(f"Q1: {q1}")
        print(f"Q2: {q2}")
        print(f"Q3: {q3}")
        print(f"Interquartile Range: {qr}")
        return q1, q2, q3

    def gmm_data(self, data, n_gauss=9):
        """
        Perform Gaussian Mixture Modeling on the given data.

        Parameters:
        data (np.ndarray): The data to model.
        n_gauss (int): The maximum number of Gaussians to fit.

        Returns:
        tuple: Best model, sorted indices, PDF, individual PDFs, Q1, Q2, Q3.
        """
        mindata, maxdata = min(data), max(data)
        dist = abs(maxdata - mindata)
        coefmin, coefmax = 1 - np.sign(mindata) * 0.05 * dist, 1 + np.sign(mindata) * 0.05 * dist
        
        number_points = len(data)
        weights = np.ones_like(data) / float(len(data))
        
        cc = np.histogram(data, bins=np.arange(coefmin * min(data), coefmax * max(data), 
                          (coefmax * max(data) - coefmin * min(data)) / 35), weights=weights)
        area = np.sum(cc[0]) * (cc[1][2] - cc[1][1])

        data = np.reshape(data, (number_points, 1))
        k = np.arange(1, n_gauss + 1)
        models = [GaussianMixture(k[i], max_iter=500, reg_covar=0.00001).fit(data) for i in range(len(k))]

        aic = [m.bic(data) for m in models]
        m_best = models[np.argmin(aic)]

        x = np.reshape(np.linspace(coefmin * min(data), coefmax * max(data), 1000), (1000, 1))
        logproba = m_best.score_samples(x)
        responsibilities = m_best.predict_proba(x)
        pdf = np.exp(logproba) * area
        pdf_individual = responsibilities * pdf[:, np.newaxis]
        indo = np.argsort(m_best.means_.flatten())

        q1, q2, q3 = self.show_results(data.flatten())
        return m_best, indo, pdf, pdf_individual, q1, q2, q3

    def plot_gmm(self, m_best, indo, pdf, pdf_individual, q1, q2, q3, data, param):
        """
        Plot the Gaussian Mixture Model results.

        Parameters:
        m_best (GaussianMixture): The best GMM model.
        indo (np.ndarray): Indices of sorted components.
        pdf (np.ndarray): Probability density function.
        pdf_individual (np.ndarray): Individual PDFs for each component.
        q1 (float): First quartile.
        q2 (float): Median.
        q3 (float): Third quartile.
        data (np.ndarray): The data used for modeling.
        param (str): The parameter name corresponding to the data.
        """
        mindata, maxdata = min(data), max(data)
        weights = np.ones_like(data) / float(len(data))
        cc = np.histogram(data, bins=np.arange(min(data), max(data), (max(data) - min(data)) / 35), weights=weights)
        x = np.reshape(np.linspace(min(data), max(data), 1000), (1000, 1))
        fig = plt.figure(1, figsize=(10, 4), tight_layout=True, facecolor="white")
        ax1 = fig.add_subplot(111)
        ax1.set_xlabel(self.string_params[self.name_keys.index(param)])
        ax1.set_ylabel("Posterior Distribution")
        ax1.bar(cc[1][:-1], cc[0], alpha=0.2, width=cc[1][1] - cc[1][0], color='b')
        xl = ax1.get_xlim()
        yl = ax1.get_ylim()
        ax1.text(xl[0] + 0.10 * (xl[1] - xl[0]), yl[0] + 0.5 * (yl[1] - yl[0]), f"Q1: {round(q1, 2)}", color='b', fontsize=13)
        ax1.text(xl[0] + 0.10 * (xl[1] - xl[0]), yl[0] + 0.4 * (yl[1] - yl[0]), f"Q2: {round(q2, 2)}", color='b', fontsize=13)
        ax1.text(xl[0] + 0.10 * (xl[1] - xl[0]), yl[0] + 0.3 * (yl[1] - yl[0]), f"Q3: {round(q3, 2)}", color='b', fontsize=13)
        ax1.plot(x, pdf, color='b', lw=1.2, label=f" (N : {len(data)})")
        ax1.plot(x, pdf_individual, ls='--', color='r', lw=1.1)
        ax1.text(xl[0] + 0.10 * (xl[1] - xl[0]), yl[0] + 0.8 * (yl[1] - yl[0]), f"centroids: = {m_best.means_.flatten()[indo]}", color='b', fontsize=14)
        ax1.text(xl[0] + 0.10 * (xl[1] - xl[0]), yl[0] + 0.7 * (yl[1] - yl[0]), f"dispersions = {np.sqrt(m_best.covariances_.flatten()[indo])}", color='b', fontsize=14)

        print(f"Distribution mean : {np.mean(data)} +/- {np.std(data) / np.sqrt(len(data))}")
        print(f"Component centroids: = {m_best.means_.flatten()[indo]}")
        print(f"Components dispersions = {np.sqrt(m_best.covariances_.flatten()[indo])}")
        print(f"(N : {len(data)})")
        fig.savefig(f"{param}_GMM.png", dpi=160)
        plt.close()

        linsal = "".join([f" ({w:.3f}, {m:.3f}, {s:.3f} )" for w, m, s in zip(m_best.weights_[indo], m_best.means_.flatten()[indo], np.sqrt(m_best.covariances_.flatten()[indo]))])
        print(linsal)
        with open("results.dat", "a") as salida:
            salida.write(linsal + "\n")


    def transform_data(self, post, param):
        """
        Transform data based on parameter type.

        Parameters:
        post (np.ndarray): The posterior data.
        param (str): The parameter name.

        Returns:
        np.ndarray: Transformed data.
        """
        if param in ['Amplitude', 'Frequency']:
            return np.log10(post).transpose()
        elif param == 'FrequencyDerivative':
            return np.log10(abs(post)).transpose()
        return post.transpose()
            
    def save_results(self, m_best, indo, pdf, pdf_individual, q1, q2, q3, strGMM_team, param, team, i):
        """
        Save GMM results to files.

        Parameters:
        m_best (GaussianMixture): The best GMM model.
        indo (np.ndarray): Sorted indices of components.
        pdf (np.ndarray): Probability density function.
        pdf_individual (np.ndarray): Individual PDFs for components.
        q1, q2, q3 (float): Quartile values.
        strGMM_team (str): Directory for saving results.
        param (str): Parameter name.
        team (str): Team name.
        i (int): Subset index.
        """
        np.savetxt(f"{strGMM_team}M_best/{param}/M_best_{team}_{param}_N_sub{i}.txt", np.asarray([m_best.means_.T[0], m_best.covariances_.T[0, 0], m_best.weights_]))
        #np.savetxt(f"{strGMM_team}Indo/{param}/indo_{team}_{param}_N_sub{i}.txt", np.array(indo))
        #np.savetxt(f"{strGMM_team}pdf/{param}/pdf_{team}_{param}_N_sub{i}.txt", np.array(pdf))
        #np.savetxt(f"{strGMM_team}pdf_individual/{param}/pdf_individual_{team}_{param}_N_sub{i}.txt", np.array(pdf_individual))
        #np.savetxt(f"{strGMM_team}Q/{param}/Q_{team}_{param}_N_sub{i}.txt", np.array([q1, q2, q3]))



    def index_m(self, lst, m):
        """
        Find indices in the list where the value equals m.

        Parameters:
        lst (list or np.ndarray): The list to search.
        m (int): The value to match.

        Returns:
        list: Indices where the value equals m.
        """
        indices = []
        for i in range(len(lst)):
            if lst[i] == m:
                indices.append(i)
        return indices

    def get_posterior(self, team, gb_eval, i):
        """
        Retrieve posterior data for a given team and index.

        Parameters:
        team (str): Name of the team.
        gb_eval (GBEval): GBEval object for the team.
        i (int): Subset index.

        Returns:
        dict: Posterior data for the specified subset.
        """
        if team == "AEI":
            return self.posterior_aei(i)
        return gb_eval.get_pdf(i_sub=i)

    def process_selected_parameters(self, N_GMM, data_folder, team_name, Name_keys, Name_OnOFF, N_bin, param_specific_function=None):
        """
        Process selected parameters based on user-defined Name_OnOFF.

        Parameters:
        N_GMM (np.ndarray): Matrix containing the number of GMM components for each subset and parameter.
        data_folder (str): Base folder for saving results.
        team_name (str): Name of the team.
        Name_keys (list): List of parameter names.
        Name_OnOFF (list): List of 1 or 0 indicating which parameters to process.
        N_bin (int): Specific number of Gaussian components to process.
        param_specific_function (function): Optional function to process specific parameters differently.
        """
        for j, param in enumerate(Name_keys):
            if Name_OnOFF[j] == 1:
                indices = self.index_m(N_GMM.T[j], N_bin)
                for i in tqdm(indices, desc=f"{team_name} - {param}, N_bin = {N_bin}"):
                    pst = self.get_posterior(team_name, i)
                    if pst is not None and N_GMM[i, j] == N_bin:
                        post = pst[param]
                        if param in ['Amplitude', 'Frequency']:
                            data = np.log10(post).transpose()
                        elif param == 'FrequencyDerivative':
                            data = np.log10(abs(post)).transpose()
                        else:
                            data = post.transpose()

                        data = np.array(data)[~np.isnan(np.array(data))]
                        M_best, indo, pdf, pdf_individual, Q1, Q2, Q3 = self.gmm_data(data)
                        self.save_results(M_best, indo, pdf, pdf_individual, Q1, Q2, Q3, data_folder, param, team_name, i)


    def process_all_submissions(self, data, strGMM_base, max_n_gmm):
        """
        Process GMM data dynamically for multiple submissions using preloaded data.
        Progressively increase the number of GMM components and display computation time.

        Parameters:
        data (dict): A dictionary with team names as keys and tuples of (GBEval, DataFrame).
        strGMM_base (str): Base directory for saving GMM results.
        max_n_gmm (int): Maximum number of Gaussian components to compute.
        """
        for team, content in data.items():
            gb_eval, df = content[:2]
            self.df = df

            if team == "AEI":
                self.df = content[2]

            strGMM_team = strGMM_base + f"{team}/"

            for n_gauss in range(1, max_n_gmm + 1):
                start_time = time.time()
                print(f"Processing {team} with N_GMM = {n_gauss}...")

                for j, param in enumerate(self.name_keys):
                    indices = self.index_m(N_GMM_ETH.T[j], n_gauss) if team == "ETH" else self.index_m(N_GMM_USA.T[j], n_gauss)

                    for i in tqdm(indices, desc=f"Processing {team} - {param} with N_GMM = {n_gauss}"):
                        pst = self.get_posterior(team, gb_eval, i)

                        if pst is not None:
                            post = pst[param]
                            data = self.transform_data(post, param)
                            m_best, indo, pdf, pdf_individual, q1, q2, q3 = self.gmm_data(data, n_gauss)
                            self.save_results(m_best, indo, pdf, pdf_individual, q1, q2, q3, strGMM_team, param, team, i)


                elapsed_time = time.time() - start_time
                print(f"Completed {team} with N_GMM = {n_gauss} in {elapsed_time:.2f} seconds.")
                
    def compute_n_gmm_and_hist(self, data, strGMM_base):
        """
        Compute N_GMM matrices and histograms for each team based on saved GMM results.

        Parameters:
        data (dict): A dictionary with team names as keys and tuples of (GBEval, DataFrame).
        strGMM_base (str): Base directory for saving GMM results.

        Returns:
        dict: N_GMM matrices for each team.
        dict: Histograms of Gaussian components for each team.
        """
        N_GMM = {}
        Hist_N_GMM = {}

        for team, gb_eval in data.items():
            strGMM_team = os.path.join(strGMM_base, team)
            N_GMM[team] = np.zeros((len(gb_eval[0].sub_cat), 8))

            for i in tqdm(range(len(gb_eval[0].sub_cat)), desc=f"Processing {team}"):
                for j, param in enumerate(self.name_keys):
                    str_file = os.path.join(strGMM_team, f'M_best/{param}/M_best_{team}_{param}_N_sub{i}.txt')
                    if os.path.exists(str_file):
                        M_best = np.loadtxt(str_file)
                        if M_best.shape == (3,):
                            N_GMM[team][i, j] = 1
                        else:
                            N_GMM[team][i, j] = len(M_best[0])
                    else:
                        N_GMM[team][i, j] = 0

            Hist_N_GMM[team] = self.stack_hist(N_GMM[team].T)

        return N_GMM, Hist_N_GMM                
        
    def compute_tabular_distribution(self, N_GMM, max_n_gmm):
        """
        Compute the tabular distribution of Gaussian components for each parameter.

        Parameters:
        N_GMM (np.ndarray): Matrix representing the number of Gaussian components per subset and parameter.
        max_n_gmm (int): Maximum number of Gaussian components to consider.

        Returns:
        np.ndarray: Tabular distribution of Gaussian components for each parameter.
        """
        return np.array([[len(self.index_m(N_GMM.T[i], j)) for i in range(8)] for j in range(max_n_gmm + 1)])

    def plot_gmm_histogram(self, Hist_N_GMM, ShortStringParams, teams, save_path, bar_width=0.25, alpha=1, max_n_gmm=20, log_scale=False):
        """
        Plot histograms for Gaussian Mixture Models for each parameter.

        Parameters:
        Hist_N_GMM (dict): Dictionary of histograms for each team.
        ShortStringParams (list): List of short parameter names.
        teams (dict): Dictionary with team names and their colors.
        save_path (str): Path to save the generated plots.
        bar_width (float): Width of the bars.
        alpha (float): Transparency of the bars.
        max_n_gmm (int): Maximum number of Gaussian components to plot.
        log_scale (bool): If True, set y-axis to log scale.
        """
        bar_positions = np.arange(max_n_gmm + 1)
        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle('Gaussian Mixture Model', fontsize=20)
        
        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            offset = -bar_width * (len(teams) - 1) / 2
            for idx, (team, color) in enumerate(teams.items()):
                ax.bar(bar_positions + offset + idx * bar_width, Hist_N_GMM[team][i], color=color, alpha=alpha, width=bar_width, label=team)
            ax.set_title(f'Parameters: {ShortStringParams[i]}')
            ax.set_xlabel(r'Nb Gaussian Mixture Model', fontsize=20)
            ax.set_ylabel(r'Count', fontsize=20)
            ax.grid(True, which="both", ls="-")
            ax.set_xticks(np.arange(0, max_n_gmm + 1, 2))
            if log_scale:
                ax.set_yscale('log')

        fig.delaxes(axs[2, 2])
        axs[0, 0].legend(loc='lower right', fontsize=15)
        plt.tight_layout(rect=[0, 0, 1, 0.95])
        plt.savefig(save_path)
        plt.close()

    def plot_single_team_histogram(self, Hist_N_GMM_team, ShortStringParams, team, color, save_path, bar_width=0.25, alpha=1, max_n_gmm=20, log_scale=False):
        """
        Plot histograms for a single team.

        Parameters:
        Hist_N_GMM_team (np.ndarray): Histogram data for the team.
        ShortStringParams (list): List of short parameter names.
        team (str): Name of the team.
        color (str): Color for the bars.
        save_path (str): Path to save the plot.
        bar_width (float): Width of the bars.
        alpha (float): Transparency of the bars.
        max_n_gmm (int): Maximum number of Gaussian components to plot.
        log_scale (bool): If True, set y-axis to log scale.
        """
        bar_positions = np.arange(max_n_gmm + 1)
        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f'{team} Gaussian Mixture Model', fontsize=20)
        
        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            ax.bar(bar_positions, Hist_N_GMM_team[i], color=color, alpha=alpha, width=bar_width)
            ax.set_title(f'Parameters: {ShortStringParams[i]}')
            ax.set_xlabel(r'Nb Gaussian Mixture Model', fontsize=20)
            ax.set_ylabel(r'Count', fontsize=20)
            ax.grid(True, which="both", ls="-")
            ax.set_xticks(np.arange(0, max_n_gmm + 1, 1))
            if log_scale:
                ax.set_yscale('log')

        fig.delaxes(axs[2, 2])
        plt.tight_layout(rect=[0, 0, 1, 0.95])
        plt.savefig(save_path)
        plt.close()

    def plot_density_histogram(self, Hist_N_GMM, N_GMM, ShortStringParams, teams, save_path, bar_width=0.25, alpha=1, max_n_gmm=20, log_scale=False):
        """
        Plot density histograms for Gaussian Mixture Models for each parameter.

        Parameters:
        Hist_N_GMM (dict): Dictionary of histograms for each team.
        N_GMM (dict): Dictionary of N_GMM matrices for each team.
        ShortStringParams (list): List of short parameter names.
        teams (dict): Dictionary with team names and their colors.
        save_path (str): Path to save the generated plots.
        bar_width (float): Width of the bars.
        alpha (float): Transparency of the bars.
        max_n_gmm (int): Maximum number of Gaussian components to plot.
        log_scale (bool): If True, set y-axis to log scale.
        """
        bar_positions = np.arange(max_n_gmm + 1)
        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle('Gaussian Mixture Model - Density', fontsize=20)

        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            offset = -bar_width * (len(teams) - 1) / 2
            for idx, (team, color) in enumerate(teams.items()):
                density = Hist_N_GMM[team][i] / N_GMM[team].shape[0]
                ax.bar(bar_positions + offset + idx * bar_width, density, color=color, alpha=alpha, width=bar_width, label=team)
            ax.set_title(f'Parameters: {ShortStringParams[i]}')
            ax.set_xlabel(r'Nb Gaussian Mixture Model', fontsize=20)
            ax.set_ylabel(r'Density', fontsize=20)
            ax.grid(True, which="both", ls="-")
            ax.set_xticks(np.arange(0, max_n_gmm + 1, 1))
            if log_scale:
                ax.set_yscale('log')

        fig.delaxes(axs[2, 2])
        axs[0, 0].legend(loc='lower right', fontsize=15)
        plt.tight_layout(rect=[0, 0, 1, 0.95])
        plt.savefig(save_path)
        plt.close()

    def plot_density_single_team_histogram(self, Hist_N_GMM_team, N_GMM_team, ShortStringParams, team_name, team_color, save_path, bar_width=0.25, alpha=1, max_n_gmm=20, log_scale=False):
        """
        Plot density histogram for a single team.

        Parameters:
        Hist_N_GMM_team (np.ndarray): Histogram data for the team.
        N_GMM_team (np.ndarray): N_GMM matrix for the team.
        ShortStringParams (list): List of short parameter names.
        team_name (str): Name of the team.
        team_color (str): Color of the bars for the team.
        save_path (str): Path to save the plot.
        bar_width (float): Width of the bars.
        alpha (float): Transparency of the bars.
        max_n_gmm (int): Maximum number of Gaussian components to plot.
        log_scale (bool): If True, set y-axis to log scale.
        """
        bar_positions = np.arange(max_n_gmm + 1)
        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f'{team_name} Gaussian Mixture Model - Density', fontsize=20)
        
        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]
            density = Hist_N_GMM_team[i] / N_GMM_team.shape[0]
            ax.bar(bar_positions, density, color=team_color, alpha=alpha, width=bar_width)
            ax.set_title(f'Parameters: {ShortStringParams[i]}')
            ax.set_xlabel(r'Nb Gaussian Mixture Model', fontsize=20)
            ax.set_ylabel(r'Density', fontsize=20)
            ax.grid(True, which="both", ls="-")
            ax.set_xticks(np.arange(0, max_n_gmm + 1, 1))
            if log_scale:
                ax.set_yscale('log')

        fig.delaxes(axs[2, 2])
        plt.tight_layout(rect=[0, 0, 1, 0.95])
        plt.savefig(save_path)
        plt.close()


