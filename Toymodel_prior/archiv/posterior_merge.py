import numpy as np
from scipy.stats import norm

def prior(theta, mu_prior, sigma_prior):
    """
    Exemple : prior gaussien indépendant pour chaque paramètre.
    """
    return np.prod(norm.pdf(theta, mu_prior, sigma_prior), axis=-1)

def combine_posteriors_with_prior_reweighting(
    samples1, samples2, 
    prior1_params, prior2_params, prior_ref_params
):
    """
    Combine deux postérieurs en intégrant un prior reweighting.

    Parameters
    ----------
    samples1, samples2 : ndarray
        Échantillons des postérieurs à combiner (shape: [N_samples, N_params]).
    prior1_params, prior2_params, prior_ref_params : tuple
        Paramètres (mu, sigma) des priors gaussiens (pour cet exemple simplifié).

    Returns
    -------
    mean_combined, std_combined : ndarray
        Moyennes et écarts-types après combinaison.
    """

    # Évaluer les priors originaux et référence sur les échantillons
    prior1_vals = prior(samples1, *prior1_params)
    prior2_vals = prior(samples2, *prior2_params)

    prior_ref1_vals = prior(samples1, *prior_ref_params)
    prior_ref2_vals = prior(samples2, *prior_ref_params)

    # Correction des poids par rapport au prior commun
    weights1 = prior_ref1_vals / prior1_vals
    weights2 = prior_ref2_vals / prior2_vals

    # Fusion des échantillons et poids corrigés
    combined_samples = np.vstack([samples1, samples2])
    combined_weights = np.concatenate([weights1, weights2])

    # Normalisation des poids corrigés
    combined_weights /= np.sum(combined_weights)

    # Calcul des moyennes et écarts-types pondérés corrigés
    mean_combined = np.average(combined_samples, axis=0, weights=combined_weights)
    var_combined = np.average((combined_samples - mean_combined)**2, axis=0, weights=combined_weights)
    std_combined = np.sqrt(var_combined)

    return mean_combined, std_combined

# === Exemple pratique ===

np.random.seed(0)

# Postérieur 1 centré sur [1.002, 5.0]
samples1 = np.random.normal([1.002, 5.0], [0.005, 0.2], size=(5000,2))

# Postérieur 2 centré sur [1.000, 4.9]
samples2 = np.random.normal([1.000, 4.9], [0.003, 0.1], size=(8000,2))

# Priors utilisés dans les analyses initiales :
prior1_params = ([1.0, 5.0], [0.05, 0.5])  # analyse 1 (prior large)
prior2_params = ([1.0, 4.9], [0.02, 0.3])  # analyse 2 (prior plus contraignant)

# Prior commun de référence pour la combinaison :
prior_ref_params = ([1.0, 5.0], [0.1, 0.7])  # prior référence intermédiaire

# Combiner avec prior reweighting :
mean_final, std_final = combine_posteriors_with_prior_reweighting(
    samples1, samples2, prior1_params, prior2_params, prior_ref_params
)

print("Paramètres finaux (avec prior reweighting):", mean_final)
print("Incertitudes finales:", std_final)


import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import norm

def gaussian_prior(theta, mu, sigma):
    """
    Gaussian prior evaluation.

    Parameters
    ----------
    theta : ndarray
        Parameter samples.
    mu : float
        Mean of the Gaussian prior.
    sigma : float
        Standard deviation of the Gaussian prior.

    Returns
    -------
    ndarray
        Evaluated prior probabilities.
    """
    return norm.pdf(theta, mu, sigma)

def posterior_reweighting(samples, original_prior, reference_prior):
    """
    Compute weights for prior reweighting.

    Parameters
    ----------
    samples : ndarray
        Samples from posterior distribution.
    original_prior : tuple
        Mean and standard deviation of the original prior.
    reference_prior : tuple
        Mean and standard deviation of the reference prior.

    Returns
    -------
    ndarray
        Normalized weights after reweighting.
    """
    weights = gaussian_prior(samples, *reference_prior) / gaussian_prior(samples, *original_prior)
    return weights / np.sum(weights)

np.random.seed(42)

samples_1 = np.random.normal(1.002, 0.005, 5000)
samples_2 = np.random.normal(1.000, 0.003, 8000)

weights_1 = posterior_reweighting(samples_1, (1.0, 0.05), (1.0, 0.01))
weights_2 = posterior_reweighting(samples_2, (1.0, 0.01), (1.0, 0.02))

samples_combined = np.concatenate([samples_1, samples_2])
weights_combined = np.concatenate([weights_1, weights_2])
weights_combined /= np.sum(weights_combined)

mean_combined = np.average(samples_combined, weights=weights_combined)
std_combined = np.sqrt(np.average((samples_combined - mean_combined)**2, weights=weights_combined))

import matplotlib.pyplot as plt

plt.figure(figsize=(10, 6))
plt.hist(samples_1, bins=50, density=True, alpha=0.5, label='Posterior 1')
plt.hist(samples_2, bins=50, alpha=0.5, density=True, label='Posterior 2')
plt.hist(samples_combined, bins=50, weights=weights_combined, density=True, alpha=0.7, label='Combined Posterior')

plt.xlabel('Parameter')
plt.ylabel('Probability Density')
plt.legend()

# Sauvegarde correcte avec le nom spécifié explicitement '.'
correct_path = './combined_posterior_with_reweighting.png'
plt.figure(figsize=(10, 6))
plt.hist(samples_1, bins=50, density=True, alpha=0.5, label='Posterior 1')
plt.hist(samples_2, bins=50, alpha=0.5, density=True, label='Posterior 2')
plt.hist(samples_combined, bins=50, weights=weights_combined, density=True, alpha=0.7, label='Combined Posterior')

plt.xlabel('Parameter')
plt.ylabel('Density')
plt.legend()

plt.savefig(correct_path)




