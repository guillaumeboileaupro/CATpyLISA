import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import norm
import pandas as pd

def compute_prior(theta, mu_prior, sigma_prior):
    return np.prod(norm.pdf(theta, mu_prior, sigma_prior), axis=-1)

def reweight_posteriors(samples, prior_params, common_prior_params):
    original_prior = compute_prior(samples, *prior_params)
    common_prior = compute_prior(samples, *common_prior_params)
    weights = common_prior / original_prior
    return weights / np.sum(weights)

def combine_posteriors(samples1, samples2, weights1=None, weights2=None):
    samples_combined = np.vstack([samples1, samples2])
    if weights1 is None or weights2 is None:
        weights_combined = np.ones(samples_combined.shape[0]) / samples_combined.shape[0]
    else:
        weights_combined = np.concatenate([weights1, weights2])
        weights_combined /= np.sum(weights_combined)

    mean_combined = np.average(samples_combined, axis=0, weights=weights_combined)
    var_combined = np.average((samples_combined - mean_combined)**2, axis=0, weights=weights_combined)
    std_combined = np.sqrt(var_combined)

    return mean_combined, std_combined, samples_combined, weights_combined

np.random.seed(0)
num_candidates = 5000

samples_A = np.random.normal([1.002, 5.0], [0.005, 0.2], size=(num_candidates, 2))
samples_B = np.random.normal([1.000, 4.9], [0.003, 0.1], size=(num_candidates, 2))

prior_A_params = ([1.0, 5.0], [0.05, 0.5])
prior_B_params = ([1.0, 4.9], [0.02, 0.3])
common_prior_params = ([1.0, 5.0], [0.1, 0.7])

weights_A = reweight_posteriors(samples_A, prior_A_params, common_prior_params)
weights_B = reweight_posteriors(samples_B, prior_B_params, common_prior_params)

mean_rw, std_rw, samples_rw, weights_rw = combine_posteriors(samples_A, samples_B, weights_A, weights_B)
mean_simple, std_simple, samples_simple, weights_simple = combine_posteriors(samples_A, samples_B)

mean_A = np.mean(samples_A, axis=0)
std_A = np.std(samples_A, axis=0)
mean_B = np.mean(samples_B, axis=0)
std_B = np.std(samples_B, axis=0)

samples_simple_flat = samples_simple.flatten()
samples_rw_flat = samples_rw.flatten()
weights_simple_flat = np.repeat(weights_simple, samples_simple.shape[1])
weights_rw_flat = np.repeat(weights_rw, samples_rw.shape[1])

final_mean_simple = np.average(samples_simple_flat, weights=weights_simple_flat)
final_std_simple = np.sqrt(np.average((samples_simple_flat - final_mean_simple)**2, weights=weights_simple_flat))

final_mean_rw = np.average(samples_rw_flat, weights=weights_rw_flat)
final_std_rw = np.sqrt(np.average((samples_rw_flat - final_mean_rw)**2, weights=weights_rw_flat))

# Recalcul des valeurs finales correctement définies

df_results = pd.DataFrame({
    "Method": ["Submission A", "Submission B", "Mean Combined", "Std Combined", "Mean Combined Reweighted", "Std Combined Reweighted"],
    "Mean Param 1": [mean_A[0], mean_B[0], mean_simple[0], std_simple[0], mean_rw[0], std_rw[0]],
    "Std Param 1": [std_A[0], std_B[0], std_simple[0], std_simple[0], std_rw[0], std_rw[0]],
    "Mean Param 2": [mean_A[1], mean_B[1], mean_simple[1], std_simple[1], mean_rw[1], std_rw[1]],
    "Std Param 2": [std_A[1], std_B[1], std_simple[1], std_simple[1], std_rw[1], std_rw[1]],
    "Final Mean": [final_mean_simple, final_mean_simple, final_mean_simple, final_std_simple, final_mean_rw, final_std_rw],
    "Final Std": [final_std_simple, final_std_simple, final_std_simple, final_std_simple, final_std_rw, final_std_rw]
})

print(df_results)

# Correction des visualisations
fig, axes = plt.subplots(2, 2, figsize=(16, 12))

x_range_1 = np.linspace(min(samples_A[:, 0].min(), samples_B[:, 0].min()), max(samples_A[:, 0].max(), samples_B[:, 0].max()), 100)
x_range_2 = np.linspace(min(samples_A[:, 1].min(), samples_B[:, 1].min()), max(samples_A[:, 1].max(), samples_B[:, 1].max()), 100)

axes[0, 0].hist(samples_A[:, 0], bins=50, alpha=0.5, density=True, label='Submission A')
axes[0, 0].hist(samples_B[:, 0], bins=50, alpha=0.5, density=True, label='Submission B')
axes[0, 0].plot(x_range_1, norm.pdf(x_range_1, common_prior_params[0][0], common_prior_params[1][0]), 'b--', linewidth=2, label='Common Prior')
axes[0, 0].set_title('Initial Posterior Distributions - Parameter 1')
axes[0, 0].legend()

axes[0, 1].hist(samples_A[:, 1], bins=50, alpha=0.5, density=True, label='Submission A')
axes[0, 1].hist(samples_B[:, 1], bins=50, alpha=0.5, density=True, label='Submission B')
axes[0, 1].plot(x_range_2, norm.pdf(x_range_2, common_prior_params[0][1], common_prior_params[1][1]), 'b--', linewidth=2, label='Common Prior')
axes[0, 1].set_title('Initial Posterior Distributions - Parameter 2')
axes[0, 1].legend()

axes[1, 0].hist(samples_simple[:, 0], bins=50, weights=weights_simple, alpha=0.7, density=True, label='Mean Combined')
axes[1, 0].hist(samples_rw[:, 0], bins=50, weights=weights_rw, density=True, alpha=0.7, label='Mean Combined Reweighted')
axes[1, 0].plot(x_range_1, norm.pdf(x_range_1, common_prior_params[0][0], common_prior_params[1][0]), 'b--', linewidth=2, label='Common Prior')
axes[1, 0].set_title('Final Posterior Distributions - Parameter 1')
axes[1, 0].legend()

axes[1, 1].hist(samples_simple[:, 1], bins=50, weights=weights_simple, alpha=0.7, density=True, label='Mean Combined')
axes[1, 1].hist(samples_rw[:, 1], bins=50, weights=weights_rw, density=True, alpha=0.7, label='Mean Combined Reweighted')
axes[1, 1].plot(x_range_2, norm.pdf(x_range_2, common_prior_params[0][1], common_prior_params[1][1]), 'b--', linewidth=2, label='Common Prior')
axes[1, 1].set_title('Final Posterior Distributions - Parameter 2')
axes[1, 1].legend()

plt.tight_layout()
plt.savefig('./final_posterior_corrected_plots.png')
plt.show()




