import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
#import yaml
from GalacticBinaries.gbeval import GBEval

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

    def get_prior_params(self, param):
        """
        Returns the prior function for a given parameter.

        :param param: Name of the parameter.
        :return: Function representing the prior distribution.
        """
        priors = {
            "Frequency": lambda x: np.ones_like(x),  
            "Amplitude": lambda x: np.ones_like(x),
            "FrequencyDerivative": lambda x: np.ones_like(x),
            "EclipticLatitude": lambda x: np.ones_like(x),
            "EclipticLongitude": lambda x: np.ones_like(x),
            "Inclination": lambda x: np.ones_like(x),
            "InitialPhase": lambda x: np.ones_like(x),
            "Polarization": lambda x: np.ones_like(x)
        }
        return priors.get(param, lambda x: np.ones_like(x))

    def get_prior_params(self, param_name, post_a=None, from_submission_a=False):
        """
        Returns the prior function for a given parameter.

        :param param_name: Name of the parameter.
        :param post_a: Samples from submission A (used only if from_submission_a is True).
        :param from_submission_a: If True, return a Gaussian prior centered on submission A.
        :return: Prior function.
        """
        if from_submission_a and post_a is not None:
            mu = np.mean(post_a)
            sigma = np.std(post_a)
            if sigma == 0 or np.isnan(sigma):
                return lambda x: np.ones_like(x)
            sigma *= 0.1
            return lambda x: np.exp(-0.5 * ((x - mu) / sigma) ** 2)

        priors = {
            "Frequency": lambda x: np.ones_like(x),
            "Amplitude": lambda x: np.ones_like(x),
            "FrequencyDerivative": lambda x: np.ones_like(x),
            "EclipticLatitude": lambda x: np.ones_like(x),
            "EclipticLongitude": lambda x: np.ones_like(x),
            "Inclination": lambda x: np.ones_like(x),
            "InitialPhase": lambda x: np.ones_like(x),
            "Polarization": lambda x: np.ones_like(x)
        }
        return priors.get(param_name, lambda x: np.ones_like(x))

    def reweight_posteriors(self, posteriors, prior):
        """
        Reweights posterior samples using the given prior distribution.
        
        If the prior contains invalid values (NaN or Inf) or the resulting weights sum to zero,
        the original posteriors are returned without reweighting.

        :param posteriors: Array of posterior samples.
        :param prior: Function that returns a prior probability for each value in posteriors.
        :return: Array of posterior samples reweighted according to the prior.
        """
        weights = prior(posteriors)
        weights = np.nan_to_num(weights, nan=0.0, posinf=0.0, neginf=0.0)
        total = np.sum(weights)
        if total == 0:
            return posteriors
        weights /= total
        return np.random.choice(posteriors, size=len(posteriors), p=weights)


    @staticmethod
    def uniform_prior(x):
        """
        Returns a uniform prior over the given range.

        :param x: Array of values where the prior is evaluated.
        :return: Array of ones, representing a uniform distribution.
        """
        return np.ones_like(x) 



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

                
    def merge_submissions(self, submission_a, submission_b, apply_reweighting=True, use_dynamic_prior=False):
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
                prior = self.get_prior_params(param_name=param, post_a=post_a, from_submission_a=use_dynamic_prior)
                results["reweighted_a"][param] = self.reweight_posteriors(post_a, prior)
                results["reweighted_b"][param] = self.reweight_posteriors(post_b, prior)
                results["combined"][param] = self.combine_posteriors(results["reweighted_a"][param], results["reweighted_b"][param])
            else:
                results["combined"][param] = self.combine_posteriors(post_a, post_b)

        return results
        
    def merge_submissions(self, submission_a, submission_b, apply_reweighting=True, use_dynamic_prior=False):
        """
        Merges two submissions and optionally reweights using priors.

        :param submission_a: Dict of posteriors from submission A.
        :param submission_b: Dict of posteriors from submission B.
        :param apply_reweighting: Apply Bayesian reweighting or not.
        :param use_dynamic_prior: Use a Gaussian prior centered on submission A.
        :return: Dict with original, reweighted, combined posteriors and priors.
        """
        results = {
            "original_a": {}, "original_b": {},
            "reweighted_a": {}, "reweighted_b": {},
            "combined": {}, "priors": {}
        }

        for param in self.params_pdf:
            post_a = np.array(submission_a[param])
            post_b = np.array(submission_b[param])

            results["original_a"][param] = post_a
            results["original_b"][param] = post_b

            if apply_reweighting:
                prior = self.get_prior_params(param_name=param, post_a=post_a, from_submission_a=use_dynamic_prior)
                results["priors"][param] = prior
                post_a_rw = self.reweight_posteriors(post_a, prior)
                post_b_rw = self.reweight_posteriors(post_b, prior)
            else:
                prior = self.uniform_prior
                results["priors"][param] = prior
                post_a_rw = post_a
                post_b_rw = post_b

            results["reweighted_a"][param] = post_a_rw
            results["reweighted_b"][param] = post_b_rw
            results["combined"][param] = self.combine_posteriors(post_a_rw, post_b_rw)

        return results   
                 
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
    
    def plot_density(self, results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting, prior_label, close=True):
        """
        Plots and saves density curves for all parameters using original, reweighted,
        and combined posteriors, as well as the prior. All densities are normalized to integrate to 1.

        :param results: Dictionary containing posterior samples and priors.
        :param folder_name: Folder name for figure storage.
        :param nstd: Standard deviation threshold.
        :param params_set: List of parameters used.
        :param i_sub1: Index of first submission.
        :param i_sub2: Index of second submission.
        :param apply_reweighting: Whether to include reweighted posteriors.
        :param prior_label: Text label describing the prior (used in filename).
        """
        param_str = '_'.join([p[:3] for p in params_set])
        plots_path = os.path.join(self.saveFolder, "Plots", folder_name, f"{nstd}STD", param_str)
        os.makedirs(plots_path, exist_ok=True)

        suffix = f"_{prior_label}"
        fig, axes = plt.subplots(2, 4, figsize=(16, 8))
        axes = axes.flatten()

        for idx, param in enumerate(self.params_pdf):
            ax = axes[idx]
            post_a = results["original_a"][param]
            post_b = results["original_b"][param]
            combined = results["combined"][param]

            x_grid = np.linspace(min(post_a.min(), post_b.min(), combined.min()),
                                 max(post_a.max(), post_b.max(), combined.max()), 1000)

            kde_combined = gaussian_kde(combined)
            density_combined = kde_combined(x_grid)
            density_combined /= np.trapz(density_combined, x_grid)
            ax.plot(x_grid, density_combined, label="Combined Posterior", color="red")

            ax.plot(x_grid, gaussian_kde(post_a)(x_grid) / np.trapz(gaussian_kde(post_a)(x_grid), x_grid), linestyle="dashed", color="blue", label="Original A")
            ax.plot(x_grid, gaussian_kde(post_b)(x_grid) / np.trapz(gaussian_kde(post_b)(x_grid), x_grid), linestyle="dashed", color="orange", label="Original B")

            if apply_reweighting:
                rw_a = results["reweighted_a"][param]
                rw_b = results["reweighted_b"][param]
                ax.plot(x_grid, gaussian_kde(rw_a)(x_grid) / np.trapz(gaussian_kde(rw_a)(x_grid), x_grid), color="blue", label="Reweighted A")
                ax.plot(x_grid, gaussian_kde(rw_b)(x_grid) / np.trapz(gaussian_kde(rw_b)(x_grid), x_grid), color="orange", label="Reweighted B")

                prior_func = results["priors"][param]
                prior_vals = prior_func(x_grid)
                prior_vals /= np.trapz(prior_vals, x_grid)
                ax.plot(x_grid, prior_vals, linestyle="dotted", color="black", label="Prior")

            ax.set_title(param)
            ax.set_xlabel("Value")
            ax.set_ylabel("Density")
            ax.grid(True)
            ax.legend()

        plt.tight_layout()
        filename = f"Density_{folder_name}_{i_sub1}_{i_sub2}{suffix}.png"
        plt.savefig(os.path.join(plots_path, filename), dpi=300)
        if close: plt.close()
        
    def plot_histogram(self, results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting, prior_label, close=True):
        """
        Plots and saves histograms of posterior samples and prior curves for each parameter.

        :param results: Dictionary containing posterior samples and priors.
        :param folder_name: Folder name for figure storage.
        :param nstd: Standard deviation threshold.
        :param params_set: List of parameters used.
        :param i_sub1: Index of first submission.
        :param i_sub2: Index of second submission.
        :param apply_reweighting: Whether to include reweighted posteriors.
        :param prior_label: Text label describing the prior (used in filename).
        """
        param_str = '_'.join([p[:3] for p in params_set])
        plots_path = os.path.join(self.saveFolder, "Plots", folder_name, f"{nstd}STD", param_str)
        os.makedirs(plots_path, exist_ok=True)

        suffix = f"_{prior_label}"
        fig, axes = plt.subplots(2, 4, figsize=(16, 8))
        axes = axes.flatten()

        for idx, param in enumerate(self.params_pdf):
            ax = axes[idx]
            ax.hist(results["original_a"][param], bins=30, alpha=0.3, label="Original A", color="blue", density=True)
            ax.hist(results["original_b"][param], bins=30, alpha=0.3, label="Original B", color="orange", density=True)
            ax.hist(results["combined"][param], bins=30, alpha=0.7, label="Combined", color="red", edgecolor="black", density=True)

            if apply_reweighting:
                ax.hist(results["reweighted_a"][param], bins=30, alpha=0.5, label="Reweighted A", color="blue", edgecolor="black", density=True)
                ax.hist(results["reweighted_b"][param], bins=30, alpha=0.5, label="Reweighted B", color="orange", edgecolor="black", density=True)

                x_grid = np.linspace(
                    min(results["reweighted_a"][param].min(), results["reweighted_b"][param].min()),
                    max(results["reweighted_a"][param].max(), results["reweighted_b"][param].max()), 1000)
                prior_vals = results["priors"][param](x_grid)
                prior_vals /= np.trapz(prior_vals, x_grid)
                ax.plot(x_grid, prior_vals, linestyle="dotted", color="black", label="Prior")

            ax.set_title(param)
            ax.set_xlabel("Value")
            ax.set_ylabel("Density")
            ax.grid(True)
            ax.legend()

        plt.tight_layout()
        filename = f"Histogram_{folder_name}_{i_sub1}_{i_sub2}{suffix}.png"
        plt.savefig(os.path.join(plots_path, filename), dpi=300)
        if close: plt.close()
            

    def save_figures(self, results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting, prior_label, close=True):
        """
        Saves summary density figures showing combined posterior and prior per parameter.

        :param results: Dictionary with posterior samples and priors.
        :param folder_name: Output folder name.
        :param nstd: Standard deviation threshold.
        :param params_set: List of parameters to plot.
        :param i_sub1: Index of first submission.
        :param i_sub2: Index of second submission.
        :param apply_reweighting: Whether to include reweighted posteriors and prior.
        :param prior_label: Short identifier for prior type (used in filenames).
        """
        param_str = '_'.join([p[:3] for p in params_set])
        plots_path = os.path.join(self.saveFolder, "Plots", folder_name, f"{nstd}STD", param_str)
        os.makedirs(plots_path, exist_ok=True)

        suffix = f"_{prior_label}"
        fig, axes = plt.subplots(2, 4, figsize=(16, 8))
        axes = axes.flatten()

        for idx, param in enumerate(self.params_pdf):
            ax = axes[idx]
            combined = results["combined"][param]
            x_grid = np.linspace(combined.min(), combined.max(), 1000)
            kde_combined = gaussian_kde(combined)
            density = kde_combined(x_grid)
            density /= np.trapz(density, x_grid)
            ax.plot(x_grid, density, label="Combined Posterior", color="red")

            if apply_reweighting and param in results["priors"]:
                prior_vals = results["priors"][param](x_grid)
                prior_vals /= np.trapz(prior_vals, x_grid)
                ax.plot(x_grid, prior_vals, label="Prior", linestyle="dotted", color="black")

            ax.set_title(param)
            ax.set_xlabel("Value")
            ax.set_ylabel("Density")
            ax.grid(True)
            ax.legend()

        plt.tight_layout()
        filename = f"{folder_name}_{i_sub1}_{i_sub2}{suffix}.png"
        plt.savefig(os.path.join(plots_path, filename), dpi=300)
        if close: plt.close()


    def compile_results(self, results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting=False):
        """
        Compiles the final results into a DataFrame and saves it in the correct directory.

        :param results: Dictionary containing original, reweighted, and combined posteriors.
        :param folder_name: Name of the folder where results should be saved.
        :param nstd: Number of standard deviations used for filtering.
        :param params_set: List of parameters used in the fusion.
        :param i_sub1: Index of the AEI submission.
        :param i_sub2: Index of the USA submission.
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
        summary_filepath = os.path.join(results_path, f"summary_results_{folder_name}_{i_sub1}_{i_sub2}.csv")
        df_results.to_csv(summary_filepath, index=False)

        return df_results

    def save_results_to_csv(self, results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting=False):
        """
        Saves the merged posterior samples into a CSV file with correct naming convention.

        :param results: Dictionary containing merged posterior samples.
        :param folder_name: Name of the folder where results should be saved.
        :param nstd: Number of standard deviations used for filtering.
        :param params_set: List of parameters used in the fusion.
        :param i_sub1: Index of the AEI submission.
        :param i_sub2: Index of the USA submission.
        :param apply_reweighting: Boolean flag indicating whether reweighting was applied.
        """
        param_str = '_'.join([p[:3] for p in params_set])
        results_path = os.path.join(self.saveFolder, "Results", folder_name, f"{nstd}STD", param_str)
        os.makedirs(results_path, exist_ok=True)

        reweighting_label = "with_reweighting" if apply_reweighting else "without_reweighting"
        filename = f"{folder_name}_{i_sub1}_{i_sub2}_{reweighting_label}.csv"
        filepath = os.path.join(results_path, filename)

        df_results = pd.DataFrame({param: results[param] for param in results})
        df_results.to_csv(filepath, index=False)
