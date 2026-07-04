import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
#import yaml
from gbeval import GBEval

class SubmissionMerger:
    """
    Handles the merging of two submissions by adjusting posteriors with priors
    and computing the combined posterior distribution.
    """

    def __init__(self, workdir, saveFolder):
        """
        Initializes the merger with prior parameters and working directory.

        :param workdir: Path to the working directory.
        :param saveFolder: Path where results (CSV, plots) will be saved.
        :param prior_params: Dictionary containing prior distributions.
        """
        self.workdir = workdir
        self.saveFolder = saveFolder
        
        self.src_folder = os.path.join(self.workdir, "Figures")
        self.fusion_folder = os.path.join(self.src_folder, "Fusion")
        self.fusionvgb_folder = os.path.join(self.src_folder, "FusionVGB")
        
        self.params_pdf = ['Frequency', 'Amplitude', 'FrequencyDerivative', 'EclipticLatitude','EclipticLongitude', 'Inclination', 'InitialPhase', 'Polarization']
        self.params = ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']
        self.string_params = [r'Frequency in Hz', r'${\\cal A}$', r'$\\dot{f}$ in Hz.s$^{-1}$',
            r'Ecliptic Latitude $\\lambda$ in rad', r'Ecliptic Longitude $\\beta$ in rad', r'$\\iota$ in rad', r'Initial Phase $\\phi_0$', r'Polarization $\\Psi$']
        self.short_string_params = [r'f', r'${\\cal A}$', r'$\\dot{f}$', r'$\\lambda$', r'$\\beta$', r'$\\iota$', r'$\\phi_0$', r'$\\Psi$']


    def load_fusion_data(self, nstd, params_set, gb_1, gb_2, folder, save_name, fusion_type, is_fusionvgb=False):
        """
        Loads the correct fusion catalog file based on fusion parameters.

        :param nstd: Number of standard deviations used for filtering.
        :param params_set: List of parameters used in the fusion.
        :param gb_1: First submission GBEval object.
        :param gb_2: Second submission GBEval object.
        :param folder: Name of the fusion folder.
        :param save_name: Name of the dataset to load.
        :param fusion_type: Type of fusion file to load ('Only' or 'STD').
        :param is_fusionvgb: Boolean indicating if the fusion is from FusionVGB.
        :return: DataFrame containing the loaded fusion results.
        """
        param_str = '_'.join([p[:3] for p in params_set])
        save_string = f"{param_str}_{gb_1.team}_{gb_2.team}"

        base_folder = self.fusionvgb_folder if is_fusionvgb else self.fusion_folder

        if fusion_type == "Only":
            filepath = os.path.join(base_folder, "Only", save_name, "Data", f"{save_string}.csv")
        elif fusion_type == "STD":
            filepath = os.path.join(base_folder, f"{nstd}STD", save_name, "Data", f"{save_string}.csv")
        else:
            raise ValueError("Invalid fusion_type. Choose 'Only' or 'STD'.")

        if os.path.exists(filepath):
            return pd.read_csv(filepath)
        else:
            raise FileNotFoundError(f"File not found: {filepath}")

    def get_prior_params(self, submission_name):
        """
        Returns the prior parameters for a given submission.
        
        :param submission_name: Name of the submission.
        :return: Dictionary of prior functions.
        
        TODO: Implement the correct prior distributions for each submission.
        """
        return {}  # Placeholder, to be filled with actual priors


    @staticmethod
    def uniform_prior(x):
        """
        Returns a uniform prior over the given range.

        :param x: Array of values where the prior is evaluated.
        :return: Array of ones, representing a uniform distribution.
        """
        return np.ones_like(x) 

    def reweight_posteriors(self, posteriors, prior):
        """
        Reweights the posteriors using the prior distribution (Bayesian updating).

        :param posteriors: List of posterior samples.
        :param prior: Prior probability density function (PDF).
        :return: Reweighted posterior samples.
        """
        weights = prior(posteriors)  
        weights /= np.sum(weights)  
        return np.random.choice(posteriors, size=len(posteriors), p=weights)


    def combine_posteriors(self, post_a, post_b):
        """
        Combines two posterior distributions, handling different sizes by interpolation.

        :param post_a: Samples from posterior A.
        :param post_b: Samples from posterior B.
        :return: Combined posterior samples.
        """
        if len(post_a) == 0 or len(post_b) == 0:
            raise ValueError("One of the posterior distributions is empty.")

        kde_a = gaussian_kde(post_a)
        kde_b = gaussian_kde(post_b)

        x_grid = np.linspace(min(post_a.min(), post_b.min()), max(post_a.max(), post_b.max()), 10000)
        pdf_a = kde_a(x_grid)
        pdf_b = kde_b(x_grid)

        combined_pdf = pdf_a * pdf_b
        sum_combined_pdf = np.sum(combined_pdf)

        if np.any(np.isnan(combined_pdf)) or sum_combined_pdf == 0:
            return np.random.choice(x_grid, size=max(len(post_a), len(post_b)))

        combined_pdf /= sum_combined_pdf

        sample_size = max(len(post_a), len(post_b))
        return np.random.choice(x_grid, size=sample_size, p=combined_pdf)

                
    def merge_submissions(self, submission_a, submission_b, apply_reweighting=False):
        """
        Merges two submissions using Bayesian inference.

        :param submission_a: Dict containing posterior samples for 8 parameters.
        :param submission_b: Dict containing posterior samples for 8 parameters.
        :param apply_reweighting: Boolean flag to apply reweighting.
        :return: Dictionary with merged posteriors.
        """
        results = {"original_a": {}, "original_b": {}, "combined": {}}

        if apply_reweighting:
            results["reweighted_a"] = {}
            results["reweighted_b"] = {}

        for param in self.params_pdf:
            if param not in submission_a or param not in submission_b:
                raise KeyError(f"Missing parameter {param} in submissions.")

            post_a = np.array(submission_a[param])
            post_b = np.array(submission_b[param])

            results["original_a"][param] = post_a
            results["original_b"][param] = post_b

            if apply_reweighting:
                prior = self.get_prior_params(param)
                results["reweighted_a"][param] = self.reweight_posteriors(post_a, prior)
                results["reweighted_b"][param] = self.reweight_posteriors(post_b, prior)
                results["combined"][param] = self.combine_posteriors(results["reweighted_a"][param], results["reweighted_b"][param])
            else:
                results["combined"][param] = self.combine_posteriors(post_a, post_b)

        return results

    def merge_submissions(self, submission_a, submission_b, apply_reweighting=False):
        """
        Merges two submissions using Bayesian inference.

        :param submission_a: Dict containing posterior samples.
        :param submission_b: Dict containing posterior samples.
        :param apply_reweighting: Boolean flag to apply reweighting.
        :return: Dictionary with merged posteriors.
        """
        results = {"original_a": {}, "original_b": {}, "combined": {}}

        if apply_reweighting:
            results["reweighted_a"] = {}
            results["reweighted_b"] = {}

        for param in self.params_pdf:
            if param not in submission_a or param not in submission_b:
                raise KeyError(f"Missing parameter {param} in submissions.")

            post_a = np.array(submission_a[param])  
            post_b = np.array(submission_b[param])  

            results["original_a"][param] = post_a
            results["original_b"][param] = post_b

            if apply_reweighting:
                prior = self.get_prior_params(param)
                results["reweighted_a"][param] = self.reweight_posteriors(post_a, prior)
                results["reweighted_b"][param] = self.reweight_posteriors(post_b, prior)
                results["combined"][param] = self.combine_posteriors(results["reweighted_a"][param], results["reweighted_b"][param])
            else:
                results["combined"][param] = self.combine_posteriors(post_a, post_b)

        return results
            
    def compile_results(self, results, nstd, fusion_index, submission_a, submission_b, apply_reweighting=False):
        """
        Compiles the final results into a structured DataFrame and saves it into a hierarchical directory structure.

        :param results: Dictionary containing original, reweighted, and combined posteriors.
        :param nstd: Number of standard deviations used for filtering.
        :param fusion_index: Index of the fusion catalog being processed.
        :param submission_a: Name of the first submission.
        :param submission_b: Name of the second submission.
        :param apply_reweighting: Boolean flag indicating whether reweighting was applied.
        :return: DataFrame with compiled results.
        """
        folder_name = f"{nstd}STD/{fusion_index}/{submission_a}_{submission_b}"
        self.save_results(results, folder_name)
        self.save_figures(results, folder_name)

        df_results_data = {"Method": ["Submission A", "Submission B", "Mean Combined", "Std Combined"]}

        for param in self.params:
            post_a = results["original_a"][param]
            post_b = results["original_b"][param]
            combined_post = results["combined"][param]

            df_results_data[f"Mean {param}"] = [np.mean(post_a), np.mean(post_b), np.mean(combined_post), np.std(combined_post)]
            df_results_data[f"Std {param}"] = [np.std(post_a), np.std(post_b), np.std(combined_post), np.std(combined_post)]

        if apply_reweighting and "reweighted_a" in results and results["reweighted_a"]:
            df_results_data["Method"].extend(["Mean Combined Reweighted", "Std Combined Reweighted"])
            
            for param in self.params:
                post_a_rw = results["reweighted_a"][param]
                post_b_rw = results["reweighted_b"][param]

                df_results_data[f"Mean {param}"].extend([np.mean(post_a_rw), np.std(post_a_rw)])
                df_results_data[f"Std {param}"].extend([np.std(post_a_rw), np.std(post_a_rw)])

        df_results = pd.DataFrame(df_results_data)

        result_csv_path = os.path.join(self.compile_results_folder, folder_name, "posterior_results.csv")
        os.makedirs(os.path.dirname(result_csv_path), exist_ok=True)
        df_results.to_csv(result_csv_path, index=False)

        return df_results
        
 

    def save_results(self, results, folder_name):
        """
        Saves the merged posterior samples into a structured directory.

        :param results: Dictionary containing merged posterior samples.
        :param folder_name: Path structure that includes nstd, fusion index, and submission names.
        """
        base_path = os.path.join(self.compile_results_folder, folder_name)
        os.makedirs(base_path, exist_ok=True)

        for param in self.params:
            param_folder = os.path.join(base_path, param)
            os.makedirs(param_folder, exist_ok=True)

            filepath = os.path.join(param_folder, f"{param}_posterior.csv")
            pd.DataFrame({param: results["combined"][param]}).to_csv(filepath, index=False)

    def save_results(self, results, folder_name, nstd, params_set, i_sub1, i_sub2):
        """
        Saves the merged posterior samples into a single CSV file with correct naming convention.

        :param results: Dictionary containing merged posterior samples.
        :param folder_name: Name of the folder where results should be saved.
        :param nstd: Number of standard deviations used for filtering.
        :param params_set: Name of the parameter set used for the fusion.
        :param i_sub1: Index of the submission 1.
        :param i_sub2: Index of the submission 2.
        """
        param_str = '_'.join([p[:3] for p in params_set])
        base_path = os.path.join(self.saveFolder, "Results", folder_name, f"{nstd}STD", param_str)
        os.makedirs(base_path, exist_ok=True)

        filename = f"{folder_name}_{i_sub1}_{i_sub2}.csv"
        filepath = os.path.join(base_path, filename)

        df_results = pd.DataFrame({param: results["combined"][param] for param in results["combined"]})
        df_results.to_csv(filepath, index=False)

    def save_figures(self, results, folder_name, nstd, params_set):
        """
        Saves posterior density plots into structured directories with correct hierarchy.

        :param results: Dictionary containing merged posterior samples.
        :param folder_name: Name of the folder where figures should be saved.
        :param nstd: Number of standard deviations used for filtering.
        :param params_set: Name of the parameter set used for the fusion.
        """
        param_str = '_'.join([p[:3] for p in params_set])
        base_path = os.path.join(self.saveFolder, "Plots", folder_name, f"{nstd}STD", param_str)
        os.makedirs(base_path, exist_ok=True)

        for param in results["combined"]:
            param_folder = os.path.join(base_path, param)
            os.makedirs(param_folder, exist_ok=True)

            plt.figure(figsize=(8, 5))

            kde_combined = gaussian_kde(results["combined"][param])
            x_grid = np.linspace(results["combined"][param].min(), results["combined"][param].max(), 1000)

            plt.plot(x_grid, kde_combined(x_grid), label="Combined Posterior", color="red")

            plt.xlabel(param)
            plt.ylabel("Density")
            plt.legend()

            figure_path = os.path.join(param_folder, f"{param}_density.png")
            plt.savefig(figure_path, dpi=300)
            plt.close()

    def plot_density(self, results, param, prior, title, filename):
        """
        Plots and saves density functions.

        :param results: Dictionary with merged posteriors.
        :param param: Parameter to plot.
        :param prior: Prior function.
        :param title: Title for the plot.
        :param filename: File path to save the figure.
        """
        plt.figure(figsize=(8, 5))

        kde_combined = gaussian_kde(results["combined"][param])
        x_grid = np.linspace(results["combined"][param].min(), results["combined"][param].max(), 1000)

        plt.plot(x_grid, kde_combined(x_grid), label="Combined Posterior", color="red")

        prior_values = prior(x_grid)
        prior_values /= np.max(prior_values)
        plt.plot(x_grid, prior_values, label="Prior", linestyle="dotted", color="black")

        plt.title(title)
        plt.xlabel(param)
        plt.ylabel("Density")
        plt.legend()
        plt.savefig(filename, dpi=300)
        plt.close()       
        
        
    def plot_histogram(self, original_a, original_b, reweighted_a, reweighted_b, combined_post, prior, apply_reweighting, nstd, fusion_index, submission_a, submission_b, param):
        """
        Plots and saves histograms of the posteriors with prior (only if apply_reweighting=True).

        :param original_a: Original Posterior samples from submission A.
        :param original_b: Original Posterior samples from submission B.
        :param reweighted_a: Reweighted Posterior samples from submission A.
        :param reweighted_b: Reweighted Posterior samples from submission B.
        :param combined_post: Combined posterior samples.
        :param prior: Prior function.
        :param apply_reweighting: Boolean indicating whether reweighting was applied.
        :param nstd: Number of standard deviations used for filtering.
        :param fusion_index: Index of the fusion catalog being processed.
        :param submission_a: Name of the first submission.
        :param submission_b: Name of the second submission.
        :param param: The parameter being plotted.
        """
        folder_name = f"{nstd}STD/{fusion_index}/{submission_a}_{submission_b}/{param}"
        base_path = os.path.join(self.compile_plots_folder, folder_name)
        os.makedirs(base_path, exist_ok=True)

        plt.figure(figsize=(8, 5))
        
        plt.hist(original_a, bins=30, alpha=0.3, label="Original A", color="blue", density=True)
        plt.hist(original_b, bins=30, alpha=0.3, label="Original B", color="orange", density=True)
        plt.hist(reweighted_a, bins=30, alpha=0.5, label="Reweighted A", color="blue", edgecolor="black", density=True)
        plt.hist(reweighted_b, bins=30, alpha=0.5, label="Reweighted B", color="orange", edgecolor="black", density=True)
        plt.hist(combined_post, bins=30, alpha=0.7, label="Combined", color="red", edgecolor="black", density=True)

        if apply_reweighting:
            x_grid = np.linspace(min(original_a.min(), original_b.min(), combined_post.min()), 
                                 max(original_a.max(), original_b.max(), combined_post.max()), 1000)
            prior_values = prior(x_grid)
            prior_values /= np.max(prior_values) 
            plt.plot(x_grid, prior_values, label="Prior", linestyle="dotted", color="black")

        plt.title(self.string_params[self.params.index(param)])
        plt.xlabel(self.short_string_params[self.params.index(param)])
        plt.ylabel("Density")
        plt.legend()

        figure_path = os.path.join(base_path, f"{param}_histogram.png")
        plt.savefig(figure_path, dpi=300)
        plt.close()


    def plot_density(self, original_a, original_b, reweighted_a, reweighted_b, combined_post, prior, apply_reweighting, nstd, fusion_index, submission_a, submission_b, param):
        """
        Plots and saves the density functions of the priors and posteriors (only if apply_reweighting=True).

        :param original_a: Original Posterior A.
        :param original_b: Original Posterior B.
        :param reweighted_a: Reweighted Posterior A.
        :param reweighted_b: Reweighted Posterior B.
        :param combined_post: Combined posterior samples.
        :param prior: Prior function.
        :param apply_reweighting: Boolean indicating whether reweighting was applied.
        :param nstd: Number of standard deviations used for filtering.
        :param fusion_index: Index of the fusion catalog being processed.
        :param submission_a: Name of the first submission.
        :param submission_b: Name of the second submission.
        :param param: The parameter being plotted.
        """
        folder_name = f"{nstd}STD/{fusion_index}/{submission_a}_{submission_b}/{param}"
        base_path = os.path.join(self.compile_plots_folder, folder_name)
        os.makedirs(base_path, exist_ok=True)

        plt.figure(figsize=(8, 5))

        kde_orig_a = gaussian_kde(original_a)
        kde_orig_b = gaussian_kde(original_b)
        kde_rw_a = gaussian_kde(reweighted_a)
        kde_rw_b = gaussian_kde(reweighted_b)
        kde_combined = gaussian_kde(combined_post)

        x_grid = np.linspace(min(original_a.min(), original_b.min(), combined_post.min()), 
                             max(original_a.max(), original_b.max(), combined_post.max()), 1000)

        plt.plot(x_grid, kde_orig_a(x_grid), label="Original A", linestyle="dashed", color="blue")
        plt.plot(x_grid, kde_orig_b(x_grid), label="Original B", linestyle="dashed", color="orange")
        plt.plot(x_grid, kde_rw_a(x_grid), label="Reweighted A", linestyle="solid", color="blue")
        plt.plot(x_grid, kde_rw_b(x_grid), label="Reweighted B", linestyle="solid", color="orange")
        plt.plot(x_grid, kde_combined(x_grid), label="Combined Posterior", color="red")

        if apply_reweighting:
            prior_values = prior(x_grid)
            prior_values /= np.max(prior_values) 
            plt.plot(x_grid, prior_values, label="Prior", linestyle="dotted", color="black")

        plt.title(self.string_params[self.params.index(param)])
        plt.xlabel(self.short_string_params[self.params.index(param)])
        plt.ylabel("Density")
        plt.legend()

        figure_path = os.path.join(base_path, f"{param}_density.png")
        plt.savefig(figure_path, dpi=300)
        plt.close()

        
    def plot_histogram(self, original_a, original_b, reweighted_a, reweighted_b, combined_post, prior, title, filename):
        """
        Plots and saves histograms of the posteriors with prior.

        :param original_a: Original Posterior samples from submission A.
        :param original_b: Original Posterior samples from submission B.
        :param reweighted_a: Reweighted Posterior samples from submission A.
        :param reweighted_b: Reweighted Posterior samples from submission B.
        :param combined_post: Combined posterior samples.
        :param prior: Prior function.
        :param title: Title for the plot.
        :param filename: File path to save the figure.
        """
        plt.figure(figsize=(8, 5))
        
        plt.hist(original_a, bins=30, alpha=0.3, label="Original A", color="blue", density=True)
        plt.hist(original_b, bins=30, alpha=0.3, label="Original B", color="orange", density=True)
        plt.hist(reweighted_a, bins=30, alpha=0.5, label="Reweighted A", color="blue", edgecolor="black", density=True)
        plt.hist(reweighted_b, bins=30, alpha=0.5, label="Reweighted B", color="orange", edgecolor="black", density=True)
        plt.hist(combined_post, bins=30, alpha=0.7, label="Combined", color="red", edgecolor="black", density=True)

        x_grid = np.linspace(min(original_a.min(), original_b.min(), combined_post.min()), 
                             max(original_a.max(), original_b.max(), combined_post.max()), 1000)
        
        prior_values = prior(x_grid)
        prior_values /= np.max(prior_values) 
        plt.plot(x_grid, prior_values, label="Prior", linestyle="dotted", color="black")

        plt.title(title)
        plt.xlabel("Parameter Value")
        plt.ylabel("Density")
        plt.legend()
        plt.savefig(filename, dpi=300)
        plt.close()
            
    def plot_density(self, original_a, original_b, reweighted_a, reweighted_b, combined_post, prior, title, filename):
        """
        Plots and saves the density functions of the priors and posteriors.

        :param original_a: Original Posterior A.
        :param original_b: Original Posterior B.
        :param reweighted_a: Reweighted Posterior A.
        :param reweighted_b: Reweighted Posterior B.
        :param combined_post: Combined posterior samples.
        :param prior: Prior function.
        :param title: Title for the plot.
        :param filename: File path to save the figure.
        """
        plt.figure(figsize=(8, 5))

        kde_orig_a = gaussian_kde(original_a)
        kde_orig_b = gaussian_kde(original_b)
        kde_rw_a = gaussian_kde(reweighted_a)
        kde_rw_b = gaussian_kde(reweighted_b)
        kde_combined = gaussian_kde(combined_post)

        x_grid = np.linspace(min(original_a.min(), original_b.min(), combined_post.min()), 
                             max(original_a.max(), original_b.max(), combined_post.max()), 1000)

        plt.plot(x_grid, kde_orig_a(x_grid), label="Original A", linestyle="dashed", color="blue")
        plt.plot(x_grid, kde_orig_b(x_grid), label="Original B", linestyle="dashed", color="orange")
        plt.plot(x_grid, kde_rw_a(x_grid), label="Reweighted A", linestyle="solid", color="blue")
        plt.plot(x_grid, kde_rw_b(x_grid), label="Reweighted B", linestyle="solid", color="orange")
        plt.plot(x_grid, kde_combined(x_grid), label="Combined Posterior", color="red")

        prior_values = prior(x_grid)
        prior_values /= np.max(prior_values) 
        plt.plot(x_grid, prior_values, label="Prior", linestyle="dotted", color="black")

        plt.title(title)
        plt.xlabel("Parameter Value")
        plt.ylabel("Density")
        plt.legend()
        plt.savefig(filename, dpi=300)
        plt.close()


    def plot_histogram(self, results, folder_name, nstd, params_set, i_sub_aei, i_sub_usa, apply_reweighting=False):
        """
        Plots and saves histograms of the posteriors in a single figure with subplots.

        :param results: Dictionary containing posterior samples.
        :param folder_name: Name of the folder where figures should be saved.
        :param nstd: Number of standard deviations used for filtering.
        :param params_set: List of parameters used in the fusion.
        :param i_sub_aei: Index of the AEI submission.
        :param i_sub_usa: Index of the USA submission.
        :param apply_reweighting: Boolean flag indicating whether reweighting was applied.
        """
        param_str = '_'.join([p[:3] for p in params_set])
        plots_path = os.path.join(self.saveFolder, "Plots", folder_name, f"{nstd}STD", param_str)
        os.makedirs(plots_path, exist_ok=True)

        fig, axes = plt.subplots(2, 4, figsize=(16, 8))
        axes = axes.flatten()

        for idx, param in enumerate(self.params_pdf):
            ax = axes[idx]
            ax.hist(results["original_a"][param], bins=30, alpha=0.3, label="Original A", color="blue", density=True)
            ax.hist(results["original_b"][param], bins=30, alpha=0.3, label="Original B", color="orange", density=True)

            if apply_reweighting:
                ax.hist(results["reweighted_a"][param], bins=30, alpha=0.5, label="Reweighted A", color="blue", edgecolor="black", density=True)
                ax.hist(results["reweighted_b"][param], bins=30, alpha=0.5, label="Reweighted B", color="orange", edgecolor="black", density=True)

            ax.hist(results["combined"][param], bins=30, alpha=0.7, label="Combined", color="red", edgecolor="black", density=True)
            ax.set_title(param)
            ax.set_xlabel("Value")
            ax.set_ylabel("Density")
            ax.legend()

        plt.tight_layout()
        filename = f"Histogram_{folder_name}_{i_sub_aei}_{i_sub_usa}.png"
        figure_path = os.path.join(plots_path, filename)
        plt.savefig(figure_path, dpi=300)
        plt.close()


    def plot_density(self, results, folder_name, nstd, params_set, i_sub_aei, i_sub_usa, apply_reweighting=False):
        """
        Plots and saves the density functions of the posteriors in a single figure with subplots.

        :param results: Dictionary containing posterior samples.
        :param folder_name: Name of the folder where figures should be saved.
        :param nstd: Number of standard deviations used for filtering.
        :param params_set: List of parameters used in the fusion.
        :param i_sub_aei: Index of the AEI submission.
        :param i_sub_usa: Index of the USA submission.
        :param apply_reweighting: Boolean flag indicating whether reweighting was applied.
        """
        param_str = '_'.join([p[:3] for p in params_set])
        plots_path = os.path.join(self.saveFolder, "Plots", folder_name, f"{nstd}STD", param_str)
        os.makedirs(plots_path, exist_ok=True)

        fig, axes = plt.subplots(2, 4, figsize=(16, 8))
        axes = axes.flatten()

        for idx, param in enumerate(self.params_pdf):
            ax = axes[idx]
            kde_orig_a = gaussian_kde(results["original_a"][param])
            kde_orig_b = gaussian_kde(results["original_b"][param])
            kde_combined = gaussian_kde(results["combined"][param])

            x_grid = np.linspace(min(results["original_a"][param].min(), results["original_b"][param].min(), results["combined"][param].min()), 
                                 max(results["original_a"][param].max(), results["original_b"][param].max(), results["combined"][param].max()), 1000)

            ax.plot(x_grid, kde_orig_a(x_grid), label="Original A", linestyle="dashed", color="blue")
            ax.plot(x_grid, kde_orig_b(x_grid), label="Original B", linestyle="dashed", color="orange")
            ax.plot(x_grid, kde_combined(x_grid), label="Combined Posterior", color="red")

            if apply_reweighting:
                kde_rw_a = gaussian_kde(results["reweighted_a"][param])
                kde_rw_b = gaussian_kde(results["reweighted_b"][param])

                ax.plot(x_grid, kde_rw_a(x_grid), label="Reweighted A", linestyle="solid", color="blue")
                ax.plot(x_grid, kde_rw_b(x_grid), label="Reweighted B", linestyle="solid", color="orange")

            ax.set_title(param)
            ax.set_xlabel("Value")
            ax.set_ylabel("Density")
            ax.legend()

        plt.tight_layout()
        filename = f"Density_{folder_name}_{i_sub_aei}_{i_sub_usa}.png"
        figure_path = os.path.join(plots_path, filename)
        plt.savefig(figure_path, dpi=300)
        plt.close()

    def compile_results(self, results, folder_name, nstd, params_set, i_sub_aei, i_sub_usa, apply_reweighting=False):
        """
        Compiles the final results into a DataFrame and saves it in the correct directory.

        :param results: Dictionary containing original, reweighted, and combined posteriors.
        :param folder_name: Name of the folder where results should be saved.
        :param nstd: Number of standard deviations used for filtering.
        :param params_set: List of parameters used in the fusion.
        :param i_sub_aei: Index of the AEI submission.
        :param i_sub_usa: Index of the USA submission.
        :param apply_reweighting: Boolean flag indicating whether reweighting was applied.
        :return: DataFrame with compiled results.
        """
        param_str = '_'.join([p[:3] for p in params_set])
        results_path = os.path.join(self.saveFolder, "Results", folder_name, f"{nstd}STD", param_str)
        os.makedirs(results_path, exist_ok=True)

        df_results_data = {"Method": ["Submission A", "Submission B", "Mean Combined", "Std Combined"]}

        for param in self.params_pdf:
            post_a = results["original_a"][param]
            post_b = results["original_b"][param]
            combined_post = results["combined"][param]

            df_results_data[f"Mean {param}"] = [np.mean(post_a), np.mean(post_b), np.mean(combined_post), np.std(combined_post)]
            df_results_data[f"Std {param}"] = [np.std(post_a), np.std(post_b), np.std(combined_post), np.std(combined_post)]

        if apply_reweighting and "reweighted_a" in results and results["reweighted_a"]:
            df_results_data["Method"].extend(["Mean Combined Reweighted", "Std Combined Reweighted"])

            for param in self.params_pdf:
                post_a_rw = results["reweighted_a"][param]
                post_b_rw = results["reweighted_b"][param]

                df_results_data[f"Mean {param}"].extend([np.mean(post_a_rw), np.std(post_a_rw)])
                df_results_data[f"Std {param}"].extend([np.std(post_a_rw), np.std(post_a_rw)])

        df_results = pd.DataFrame(df_results_data)
        summary_filepath = os.path.join(results_path, "summary_results.csv")
        df_results.to_csv(summary_filepath, index=False)

        return df_results

    def save_results_to_csv(self, results, folder_name, nstd, params_set, i_sub_aei, i_sub_usa, apply_reweighting=False):
        """
        Saves the merged posterior samples into a CSV file with correct naming convention.

        :param results: Dictionary containing merged posterior samples.
        :param folder_name: Name of the folder where results should be saved.
        :param nstd: Number of standard deviations used for filtering.
        :param params_set: List of parameters used in the fusion.
        :param i_sub_aei: Index of the AEI submission.
        :param i_sub_usa: Index of the USA submission.
        :param apply_reweighting: Boolean flag indicating whether reweighting was applied.
        """
        param_str = '_'.join([p[:3] for p in params_set])
        results_path = os.path.join(self.saveFolder, "Results", folder_name, f"{nstd}STD", param_str)
        os.makedirs(results_path, exist_ok=True)

        reweighting_label = "with_reweighting" if apply_reweighting else "without_reweighting"
        filename = f"{folder_name}_{i_sub_aei}_{i_sub_usa}_{reweighting_label}.csv"
        filepath = os.path.join(results_path, filename)

        df_results = pd.DataFrame({param: results[param] for param in results})
        df_results.to_csv(filepath, index=False)
