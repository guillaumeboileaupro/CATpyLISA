import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
import pandas as pd

class SubmissionMerger:
    """
    Handles the merging of two submissions by adjusting posteriors with priors 
    and computing the combined posterior distribution.
    """

    def __init__(self, prior_params):
        """
        Initializes the merger with prior parameters.

        :param prior_params: Dictionary containing prior distributions.
        """
        self.prior_params = prior_params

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
        kde_a = gaussian_kde(post_a)
        kde_b = gaussian_kde(post_b)

        min_val = min(post_a.min(), post_b.min())
        max_val = max(post_a.max(), post_b.max())

        x_grid = np.linspace(min_val, max_val, 1000)
        pdf_a = kde_a(x_grid)
        pdf_b = kde_b(x_grid)

        combined_pdf = pdf_a * pdf_b  
        combined_pdf /= np.trapz(combined_pdf, x_grid)  

        sample_size = max(len(post_a), len(post_b))  
        combined_samples = np.random.choice(x_grid, size=sample_size, p=combined_pdf / np.sum(combined_pdf))

        return combined_samples


    def merge_submissions(self, submission_a, submission_b, apply_reweighting=True):
        """
        Merges two submissions by reweighting posteriors and combining them.

        :param submission_a: Dict containing posterior samples for param1 and param2.
        :param submission_b: Dict containing posterior samples for param1 and param2.
        :param apply_reweighting: Boolean flag to apply reweighting or not.
        :return: Dictionary with all posteriors (original, reweighted, combined).
        """
        post_a1, post_a2 = np.array(submission_a["post_param1"]), np.array(submission_a["post_param2"])
        post_b1, post_b2 = np.array(submission_b["post_param1"]), np.array(submission_b["post_param2"])

        if apply_reweighting:
            post_a1_rw = self.reweight_posteriors(post_a1, self.prior_params["prior_param1"])
            post_a2_rw = self.reweight_posteriors(post_a2, self.prior_params["prior_param2"])
            post_b1_rw = self.reweight_posteriors(post_b1, self.prior_params["prior_param1"])
            post_b2_rw = self.reweight_posteriors(post_b2, self.prior_params["prior_param2"])
        else:
            post_a1_rw, post_a2_rw = post_a1, post_a2
            post_b1_rw, post_b2_rw = post_b1, post_b2

        combined_post1 = self.combine_posteriors(post_a1_rw, post_b1_rw)
        combined_post2 = self.combine_posteriors(post_a2_rw, post_b2_rw)

        return {
            "original_a": {"param1": post_a1, "param2": post_a2},
            "original_b": {"param1": post_b1, "param2": post_b2},
            "reweighted_a": {"param1": post_a1_rw, "param2": post_a2_rw},
            "reweighted_b": {"param1": post_b1_rw, "param2": post_b2_rw},
            "combined": {"param1": combined_post1, "param2": combined_post2} 
        }

    def plot_histogram(self, post_a, post_b, combined_post, title, filename):
        """
        Plots and saves histograms of the posteriors.

        :param post_a: Posterior samples from submission A.
        :param post_b: Posterior samples from submission B.
        :param combined_post: Combined posterior samples.
        :param title: Title for the plot.
        :param filename: File path to save the figure.
        """
        plt.figure(figsize=(8, 5))
        plt.hist(post_a, bins=30, alpha=0.5, label="Submission A", density=True)
        plt.hist(post_b, bins=30, alpha=0.5, label="Submission B", density=True)
        plt.hist(combined_post, bins=30, alpha=0.5, label="Combined", color="red", density=True)

        plt.title(title)
        plt.xlabel("Parameter Value")
        plt.ylabel("Density")
        plt.legend()
        plt.savefig(filename, dpi=300)
        plt.close()

    def plot_histogram(self, original_a, original_b, reweighted_a, reweighted_b, combined_post, title, filename):
        """
        Plots and saves histograms of the posteriors.

        :param original_a: Original Posterior samples from submission A.
        :param original_b: Original Posterior samples from submission B.
        :param reweighted_a: Reweighted Posterior samples from submission A.
        :param reweighted_b: Reweighted Posterior samples from submission B.
        :param combined_post: Combined posterior samples.
        :param title: Title for the plot.
        :param filename: File path to save the figure.
        """
        plt.figure(figsize=(8, 5))
        
        plt.hist(original_a, bins=30, alpha=0.3, label="Original A", color="blue", density=True)
        plt.hist(original_b, bins=30, alpha=0.3, label="Original B", color="orange", density=True)
        plt.hist(reweighted_a, bins=30, alpha=0.5, label="Reweighted A", color="blue", edgecolor="black", density=True)
        plt.hist(reweighted_b, bins=30, alpha=0.5, label="Reweighted B", color="orange", edgecolor="black", density=True)
        plt.hist(combined_post, bins=30, alpha=0.7, label="Combined", color="red", edgecolor="black", density=True)

        plt.title(title)
        plt.xlabel("Parameter Value")
        plt.ylabel("Density")
        plt.legend()
        plt.savefig(filename, dpi=300)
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
            

    def plot_density(self, post_a, post_b, combined_post, title, filename):
        """
        Plots and saves the density functions of the posteriors.

        :param post_a: Posterior samples from submission A.
        :param post_b: Posterior samples from submission B.
        :param combined_post: Combined posterior samples.
        :param title: Title for the plot.
        :param filename: File path to save the figure.
        """
        plt.figure(figsize=(8, 5))

        kde_a = gaussian_kde(post_a)
        kde_b = gaussian_kde(post_b)
        kde_combined = gaussian_kde(combined_post)

        x_grid = np.linspace(min(post_a.min(), post_b.min(), combined_post.min()), 
                             max(post_a.max(), post_b.max(), combined_post.max()), 1000)

        plt.plot(x_grid, kde_a(x_grid), label="Submission A", linestyle="dashed")
        plt.plot(x_grid, kde_b(x_grid), label="Submission B", linestyle="dashed")
        plt.plot(x_grid, kde_combined(x_grid), label="Combined Posterior", color="red")

        plt.title(title)
        plt.xlabel("Parameter Value")
        plt.ylabel("Density")
        plt.legend()
        plt.savefig(filename, dpi=300)
        plt.close()

    def plot_density(self, original_a, original_b, reweighted_a, reweighted_b, combined_post, title, filename):
        """
        Plots and saves the density functions of the posteriors.

        :param original_a: Original Posterior A.
        :param original_b: Original Posterior B.
        :param reweighted_a: Reweighted Posterior A.
        :param reweighted_b: Reweighted Posterior B.
        :param combined_post: Combined posterior samples.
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

        # Ajout du prior en pointillé noir
        prior_values = prior(x_grid)
        prior_values /= np.max(prior_values)  # Normalisation pour mise à l'échelle
        plt.plot(x_grid, prior_values, label="Prior", linestyle="dotted", color="black")

        plt.title(title)
        plt.xlabel("Parameter Value")
        plt.ylabel("Density")
        plt.legend()
        plt.savefig(filename, dpi=300)
        plt.close()


    def save_results_to_csv(self, results, filename):
        """
        Saves the merged posterior samples to a CSV file.

        :param results: Dictionary with merged posterior samples.
        :param filename: File path to save the CSV.
        """
        df = pd.DataFrame({
            "param1_samples": results["param1"],
            "param2_samples": results["param2"]
        })
        df.to_csv(filename, index=False)
