import os
import numpy as np
import pandas as pd
import yaml 
import sympy as sp
from numpy import cos, pi, sin, sqrt
import matplotlib.patches as patches
import matplotlib.pyplot as plt

from ..constants import C, G as G_SI, MSUN, PC
from ..config import legacy_config_file
CONFIG_FILE = str(legacy_config_file())  # same file as before the src/ move: <project root>/config.yaml
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

def average_snr(amplitude, frequency, noise, observation_time, fstar):
    """
    Signal-to-noise ratio of a galactic binary, averaged over its geometry.

    Root mean square over sky position, polarization and inclination, for the
    channels A and E together (first-generation TDI):

        rho = 4.8 A x sin(x) sqrt(T / (S_A (1 + 0.6 x^2))),  x = f / fstar

    See "Average signal-to-noise ratio" in docs/source/methods.rst.

    Parameters:
        amplitude (float or array): Strain amplitude.
        frequency (float or array): Frequency in Hz.
        noise (float or array): One-sided noise density of the channel A, in
            fractional frequency (1/Hz), as given by ``GBEval.noise``.
        observation_time (float): Observation time in seconds.
        fstar (float): Transfer frequency c / (2 pi L) in Hz.

    Returns:
        float or array: Signal-to-noise ratio.
    """
    x = frequency / fstar
    return 4.8 * amplitude * x * sin(x) * sqrt(observation_time / (noise * (1 + 0.6 * x**2)))


class Prior:
    """
    Handles prior calculations and evaluations for multiple GBEval submissions.
    """

    def __init__(self, workdir, src_folder, close_plots=False):
        """
        Initialize directories, configurations, and relevant constants.

        Parameters:
            workdir (str): Main working directory.
            src_folder (str): Source folder for data and outputs.
            close_plots (bool): Whether to automatically close plots after generation.
        """
        self.workdir = workdir
        self.src_folder = src_folder
        self.close_plots = close_plots
        self.constants = self._initialize_constants()

    def _initialize_constants(self):
        """
        Initialize a dictionary of physical constants for use across calculations.

        Returns:
            dict: A dictionary containing the following constants:
                - c (float): Speed of light in m/s.
                - G (float): Gravitational constant in m^3/kg/s^2.
                - Msun (float): Solar mass in kg.
                - pc (float): Parsec in meters.
                - Tobs (float): Observation time in seconds.
                - A (float): Scaling constant for noise models.
        """
        c = C
        G = G_SI
        Msun = MSUN
        pc = PC
        Tobs = 365.25 * 24 * 3600
        A = 9e-45
        Nacc = 1.44e-48
        Npos = 3.6e-41
        L = 2.5e9 
        fstar = c / (2 * pi * L)
        f_bin_1year = 1/Tobs
        return {"c": c,
                "G": G,
                "Msun": Msun,
                "pc": pc,
                "Tobs": Tobs,
                "f_bin_1year": f_bin_1year,
                "A": A,
                "Nacc": Nacc,
                "Npos": Npos,
                "L": L,
                "fstar": fstar}


    def update_constants(self, updates):
        """
        Update specific constants dynamically.

        Parameters:
            updates (dict): Dictionary containing the constants to update
                            with their new values. Keys should match the
                            existing constant names in `self.constants`.

        Raises:
            KeyError: If a constant name in `updates` does not exist in `self.constants`.
        """
        for key, value in updates.items():
            if key in self.constants:
                self.constants[key] = value
            else:
                raise KeyError(f"Constant '{key}' does not exist in the initialized constants.")

    def calculate_physical_properties(self, freq, freq_derivative, amplitude):
        """
        Calculate chirp mass, luminosity distance, and related properties.

        Parameters:
            freq (array): Frequency array.
            freq_derivative (array): Frequency derivative array.
            amplitude (array): Amplitude array.

        Returns:
            dict: Dictionary with computed properties.
        """
        c = self.constants["c"]
        G = self.constants["G"]
        Msun = self.constants["Msun"]

        m_chirp = (c**3 / G) * ((5 / 96) * (np.pi**(-8 / 3)) * (freq**(-11 / 3)) * abs(freq_derivative))**(3 / 5) / Msun
        d_luminosity = 5 * abs(freq_derivative) * c / (48 * amplitude * np.pi**2 * freq**3)

        return {"chirp_mass": m_chirp,
                "luminosity_distance": d_luminosity}

    def Amp_SNR(self, SNR, f0, S_A):
        """
        Calculate amplitude based on SNR.

        Parameters:
            SNR (float): Signal-to-noise ratio.
            f0 (float): Central frequency.
            S_A (float): Noise density of the channel A in fractional
                frequency (1/Hz), as given by ``GBEval.noise``.

        Returns:
            float: Amplitude.
        """
        Tobs = self.constants["Tobs"]
        fstar = self.constants["fstar"]
        return SNR / average_snr(1, f0, S_A, Tobs, fstar)

    def SNR_Amp(self, Amp, f0, S_A):
        """
        Compute the Signal-to-Noise Ratio (SNR) from amplitude.

        Parameters:
            Amp (array): Amplitude of the signal.
            f0 (array): Frequency of the signal.
            S_A (array): Noise density of the channel A in fractional
                frequency (1/Hz), as given by ``GBEval.noise``.

        Returns:
            array: Computed SNR values.
        """
        fstar = self.constants["fstar"]
        Tobs = self.constants["Tobs"]
        return average_snr(Amp, f0, S_A, Tobs, fstar)

    def amplitude_prior(self, rho, rho_star):
        """
        Compute the prior distribution for amplitude given the SNR.

        Parameters:
            rho (array): SNR values.
            rho_star (float): Reference SNR.

        Returns:
            array: Computed amplitude prior values.
        """
        return 3 * rho / (4 * rho_star * rho_star * (1 + rho / (4 * rho_star)) ** 5)


    def SA(self, f):
        """
        Calculate SA(f), related to NA(f) and RA(f).

        Parameters:
            f (float): Frequency.

        Returns:
            float: SA value.
        """
        return sqrt(self.NA(f) / self.RA(f))

    def NA(self, f):
        """
        Calculate NA(f) using SX(f) and SXY(f).

        Parameters:
            f (float): Frequency.

        Returns:
            float: NA value.
        """
        return self.SX(f) - self.SXY(f)

    def RA(self, f):
        """
        Calculate RA(f) using the response function.

        Parameters:
            f (float): Frequency.

        Returns:
            float: RA value.
        """
        fstar = self.constants["fstar"]
        return (9 / 10) * abs(self.W(f)) ** 2 * (1 + (3 * f / (4 * fstar)) ** 2) ** -1

    def Sa(self, f):
        """
        Calculate Sa(f) using acceleration noise.

        Parameters:
            f (float): Frequency.

        Returns:
            float: Sa value.
        """
        Nacc = self.constants["Nacc"]
        return Nacc / (2 * pi * f) ** 4 * (1 + (0.4e-3 / f) ** 2)

    def Ss(self, f):
        """
        Calculate Ss(f) using position noise.

        Parameters:
            f (float): Frequency.

        Returns:
            float: Ss value.
        """
        Npos = self.constants["Npos"]
        return Npos * (1 + 0 * f)

    def W(self, f):
        """
        Calculate W(f), the transfer function.

        Parameters:
            f (float): Frequency.

        Returns:
            complex: W value.
        """
        fstar = self.constants["fstar"]
        return 1 - np.exp(-2j * f / fstar)

    def SX(self, f):
        """
        Calculate SX(f) using Ss(f) and Sa(f).

        Parameters:
            f (float): Frequency.

        Returns:
            float: SX value.
        """
        return (4 * self.Ss(f) + 8 * (1 + cos(f / self.constants["fstar"]) ** 2) * self.Sa(f)) * abs(self.W(f)) ** 2

    def SXY(self, f):
        """
        Calculate SXY(f), the cross-spectrum.

        Parameters:
            f (float): Frequency.

        Returns:
            float: SXY value.
        """
        return -(2 * self.Ss(f) + 8 * self.Sa(f)) * cos(f / self.constants["fstar"]) * abs(self.W(f)) ** 2

    def Square_SNR_t_phi(self, amplitude, ecliptic_lat, inclination, noise_spectrum):
        """
        Calculate the squared SNR with time and phi dependence.

        Parameters:
            amplitude (array): Amplitude of the sources.
            ecliptic_lat (array): Ecliptic latitude values.
            inclination (array): Inclination values.
            noise_spectrum (array): Noise spectrum values.

        Returns:
            array: Squared SNR values.
        """
        Tobs = self.constants["Tobs"]
        return (3 * amplitude**2 * Tobs) / (4096 * noise_spectrum) * (443 - 78 * np.sin(ecliptic_lat)**2 - 37 * np.sin(ecliptic_lat)**4) * (1 + 6 * np.cos(inclination)**2 + np.cos(inclination)**4)

    def Square_SNR_t_phi_iota(self, amplitude, ecliptic_lat, noise_spectrum):
        """
        Calculate the squared SNR with time, phi, and iota dependence.

        Parameters:
            amplitude (array): Amplitude of the sources.
            ecliptic_lat (array): Ecliptic latitude values.
            noise_spectrum (array): Noise spectrum values.

        Returns:
            array: Squared SNR values.
        """
        Tobs = self.constants["Tobs"]
        return (3 * amplitude**2 * Tobs) / (4096 * noise_spectrum) * (443 - 78 * np.sin(ecliptic_lat)**2 - 37 * np.sin(ecliptic_lat)**4)

    def Square_SNR_t_phi_b(self, amplitude, inclination, noise_spectrum):
        """
        Calculate the squared SNR with time, phi, and b dependence.

        Parameters:
            amplitude (array): Amplitude of the sources.
            inclination (array): Inclination values.
            noise_spectrum (array): Noise spectrum values.

        Returns:
            array: Squared SNR values.
        """
        Tobs = self.constants["Tobs"]
        return (3 * amplitude**2 * Tobs) / (4096 * noise_spectrum) * (1 + 6 * np.cos(inclination)**2 + np.cos(inclination)**4)

    def Square_SNR_t_phi_b_iota(self, amplitude, noise_spectrum):
        """
        Calculate the squared SNR with time, phi, b, and iota dependence.

        Parameters:
            amplitude (array): Amplitude of the sources.
            noise_spectrum (array): Noise spectrum values.

        Returns:
            array: Squared SNR values.
        """
        Tobs = self.constants["Tobs"]
        return (3 * amplitude**2 * Tobs) / (4096 * noise_spectrum)

    def hc_approx(self, amplitude, ecliptic_lat, inclination, freq):
        """
        Approximate the characteristic strain.

        Parameters:
            amplitude (array): Amplitude of the sources.
            ecliptic_lat (array): Ecliptic latitude values.
            inclination (array): Inclination values.
            freq (array): Frequency array.

        Returns:
            array: Characteristic strain values.
        """
        Tobs = self.constants["Tobs"]
        return (3 * amplitude * Tobs * freq) / (4096) * (443 - 78 * np.sin(ecliptic_lat)**2 - 37 * np.sin(ecliptic_lat)**4) * (1 + 6 * np.cos(inclination)**2 + np.cos(inclination)**4)

    def Observe_true(self, frequency, amplitude, SNR_criteria, Ampl_rate):
        """
        Evaluate whether sources are observable based on SNR and amplitude threshold.

        Parameters:
            frequency (array): Frequency of the sources.
            amplitude (array): Amplitude of the sources.
            SNR_criteria (list): Boolean criteria for SNR threshold.
            Ampl_rate (float): Amplitude ratio threshold.
            Tobs (float): Observation time in seconds.

        Returns:
            list: Boolean list indicating observability.
        """
        observable = []
        for i, snr in enumerate(SNR_criteria):
            if snr:
                Mask_i = self.frequency_near(frequency, frequency[i])
                Freq_Fi, Ampl_Fi = self.apply_mask_after_removal(frequency, amplitude, i, Mask_i)

                if Freq_Fi.size == 0:
                    observable.append(True)
                elif Freq_Fi.size == 1:
                    observable.append(amplitude[i] / Ampl_Fi[0] >= Ampl_rate)
                else:
                    observable.append(sum(amplitude[i] >= Ampl_rate * Ampl_Fi) == Freq_Fi.size)
            else:
                observable.append(False)

        return observable

    def convert_to_array(self, quantity):
        """
        Convert a given quantity to a numpy array if it is a list.
        
        Parameters:
            quantity (list, np.ndarray): The quantity to convert.

        Returns:
            np.ndarray: Converted array if the input is a list or already an ndarray.
            None: If the input type is unsupported.
        """
        if isinstance(quantity, list):
            return np.array(quantity)
        elif isinstance(quantity, np.ndarray):
            return quantity
        else:
            return None

    def frequency_near(self, ar_Freq, freq):
        """
        Determine which frequencies in `ar_Freq` are close to `freq` within a specific range.

        Parameters:
            ar_Freq (array): Array of frequencies.
            freq (float): Target frequency.

        Returns:
            list: Boolean mask indicating which frequencies are close to `freq`.
        """
        ar_Freq = self.convert_to_array(ar_Freq)
        Ab_dif_ar_freq = abs(ar_Freq - freq)
        Mask = list(Ab_dif_ar_freq <= self.constants["f_bin_1year"])
        return Mask

    def apply_mask_after_removal(self, input_array1, input_array2, i, mask):
        """
        Remove an element at index `i` from two arrays and apply a boolean mask.

        Parameters:
            input_array1 (array): First array (e.g., frequency).
            input_array2 (array): Second array (e.g., amplitude).
            i (int): Index of the element to remove.
            mask (array): Boolean mask to apply after removal.

        Returns:
            tuple: Filtered versions of `input_array1` and `input_array2`.
        """
        modified_array1 = np.delete(input_array1, i)
        modified_array2 = np.delete(input_array2, i)
        modified_mask = np.delete(mask, i)
        return modified_array1[modified_mask], modified_array2[modified_mask]
        
    def apply_prior_bounds(self, freq, freq_derivative, team_constants):
        """
        Apply prior bounds to evaluate valid data ranges.

        Parameters:
            freq (array): Frequency array.
            freq_derivative (array): Frequency derivative array.
            team_constants (dict): Dictionary containing specific constants for the submission.

        Returns:
            dict: Results of prior bounds application.
        """
        c_fdot_lower = team_constants["C_fdot_Lower"]
        c_fdot_upper = team_constants["C_fdot_Upper"]

        fdot_lowerbound = abs(c_fdot_lower * freq**(15 / 3))
        fdot_upperbound = abs(c_fdot_upper * freq**(11 / 3))

        mask_fdot_low = (freq_derivative <= fdot_lowerbound)
        mask_fdot_up = (freq_derivative >= fdot_upperbound)

        return {"fdot_bounds": {"lower": fdot_lowerbound,
                                "upper": fdot_upperbound},
                "mask_fdot_low": mask_fdot_low,
                "mask_fdot_up": mask_fdot_up}
                    
    def process_submission(self, gb, freq, freq_derivative, amplitude, submission_constants):
        """
        Process a single gb, performing prior calculations.

        Parameters:
            gb (GBEval): Instance of GBEval for the submission.
            freq (array): Frequency array.
            freq_derivative (array): Frequency derivative array.
            amplitude (array): Amplitude array.
            submission_constants (dict): Dictionary containing specific constants for the submission.

        Returns:
            dict: Results of prior processing.
        """
        properties = self.calculate_physical_properties(freq, freq_derivative, amplitude)
        prior_bounds = self.apply_prior_bounds(freq, freq_derivative, submission_constants)

        return {"properties": properties,
                "prior_bounds": prior_bounds}        
        
        
    def apply_snr_criteria(self, gb, snr_threshold):
        """
        Evaluate SNR criteria for observability.

        Parameters:
            gb (GBEval): GBEval instance to access data.
            snr_threshold (float): Minimum SNR threshold.

        Returns:
            dict: Results of SNR criteria evaluation.
        """
        snr_values = gb.inj_cat["snr"]
        snr_criteria = snr_values >= snr_threshold
        return {"snr_criteria": list(snr_criteria)}
            

    def calculate_snr_and_hc(self, amplitude, ecliptic_latitude, inclination, freq, noise):
        """
        Calculate the Signal-to-Noise Ratio (SNR) and characteristic strain (hc).

        Parameters:
            amplitude (array): Amplitude of the sources.
            ecliptic_latitude (array): Ecliptic latitude values (radians).
            inclination (array): Inclination values (radians).
            freq (array): Frequency array (Hz).
            noise (array): Noise spectrum values.

        Returns:
            dict: A dictionary with calculated values:
                - snr (array): Signal-to-noise ratio for each source.
                - hc (array): Characteristic strain for each source.
        """
        Tobs = self.constants["Tobs"]
        snr = (3 * amplitude**2 * Tobs) / (4096 * noise) * (443 - 78 * np.sin(ecliptic_latitude)**2 - 37 * np.sin(ecliptic_latitude)**4) * (1 + 6 * np.cos(inclination)**2 + np.cos(inclination)**4)
        hc = (3 * amplitude * Tobs * freq) / (4096 * noise) * (443 - 78 * np.sin(ecliptic_latitude)**2 - 37 * np.sin(ecliptic_latitude)**4) * (1 + 6 * np.cos(inclination)**2 + np.cos(inclination)**4)

        return {"snr": snr, "hc": hc}        
        
    def calculate_fdoubledot_and_noise(self, freq, freq_derivative, gb):
        """
        Calculate fdoubledot and noise spectrum for a submission.

        Parameters:
            freq (array): Frequency array for the submission.
            freq_derivative (array): Frequency derivative array for the submission.
            gb (GBEval): GBEval instance for the submission.

        Returns:
            dict: A dictionary containing:
                - fdoubledot (array): Calculated second derivative of frequency.
                - noise_spectrum (array): Noise spectrum values.
        """
        fdoubledot = 11 / 3 * abs(freq_derivative)**2 / freq
        noise_spectrum = gb.noise(freq)
        return {"fdoubledot": fdoubledot, "noise_spectrum": noise_spectrum}    
        
    def calculate_snr_and_hc(self, amplitude, ecliptic_lat, inclination, freq, noise_spectrum):
        """
        Calculate SNR and characteristic strain (hc) for a submission.

        Parameters:
            amplitude (array): Amplitude array for the submission.
            ecliptic_lat (array): Ecliptic latitude array for the submission.
            inclination (array): Inclination array for the submission.
            freq (array): Frequency array for the submission.
            noise_spectrum (array): Noise spectrum values.

        Returns:
            dict: A dictionary containing:
                - SNR values for different scenarios.
                - hc (array): Characteristic strain.
        """
        SNR_t_phi = self.Square_SNR_t_phi(amplitude, ecliptic_lat, inclination, noise_spectrum)
        SNR_t_phi_iota = self.Square_SNR_t_phi_iota(amplitude, ecliptic_lat, noise_spectrum)
        SNR_t_phi_b = self.Square_SNR_t_phi_b(amplitude, inclination, noise_spectrum)
        SNR_t_phi_b_iota = self.Square_SNR_t_phi_b_iota(amplitude, noise_spectrum)
        hc = self.hc_approx(amplitude, ecliptic_lat, inclination, freq)

        return {"SNR_t_phi": SNR_t_phi,
                "SNR_t_phi_iota": SNR_t_phi_iota,
                "SNR_t_phi_b": SNR_t_phi_b,
                "SNR_t_phi_b_iota": SNR_t_phi_b_iota,
                "hc": hc}        
                    
    def evaluate_observability(self, gb, snr_threshold=7):
        """
        Evaluate SNR and observable criteria for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            snr_threshold (float): Minimum SNR threshold for observability.

        Returns:
            dict: A dictionary containing:
                - SNR_criteria (list): Boolean list for SNR threshold.
                - Observable_criteria (list): Boolean list for observability.
        """
        snr_values = gb.inj_cat['snr']
        SNR_criteria = list(snr_values >= snr_threshold)
        Observable_criteria = self.Observe_true(gb.inj_cat['Frequency'], gb.inj_cat['Amplitude'], SNR_criteria, snr_threshold)
        
        return {"SNR_criteria": SNR_criteria, "Observable_criteria": Observable_criteria}

    def check_prior_fdot_bounds(self, Freq, freq, freq_derivative, team_constants):
        """
        Check prior bounds for frequency derivatives (fdot) and calculate masks for validation.

        Parameters:
            Freq (array): Frequency range array.
            freq (array): Frequency array for the submission.
            freq_derivative (array): Frequency derivative array for the submission.
            team_constants (dict): Team-specific constants containing:
                - C_fdot_Lower (float): Scaling constant for lower fdot bound.
                - C_fdot_Upper (float): Scaling constant for upper fdot bound.
                - fdot_slope_lower (float): Exponent for the lower fdot bound.
                - fdot_slope_upper (float): Exponent for the upper fdot bound.

        Returns:
            dict: A dictionary containing:
                - fdot_Lowerbound (array): Calculated lower bounds for fdot.
                - fdot_Upperbound (array): Calculated upper bounds for fdot.
                - Masks (dict): Boolean masks for prior validation.
                - LaTeX representation of constants for reporting.
        """
        C_fdot_Lower = team_constants["C_fdot_Lower"]
        C_fdot_Upper = team_constants["C_fdot_Upper"]
        fdot_slope_lower = team_constants["fdot_slope_lower"]
        fdot_slope_upper = team_constants["fdot_slope_upper"]

        fdot_Lowerbound = abs(C_fdot_Lower * freq**fdot_slope_lower)
        fdot_Upperbound = abs(C_fdot_Upper * freq**fdot_slope_upper)

        C_m_fdot_low = team_constants.get("C_m_fdot_low", 0.98)
        C_p_fdot_low = team_constants.get("C_p_fdot_low", 1.02)

        C_m_fdot_up = team_constants.get("C_m_fdot_up", 0.98)
        C_p_fdot_up = team_constants.get("C_p_fdot_up", 1.02)        
        
        Mask_prior_fdot_low = []
        Mask_prior_fdot_up = []

        for i in range(len(freq)):
            Mask_prior_fdot_low.append((freq_derivative[i] <= C_fdot_Lower * freq[i]**(15/3) * C_m_fdot_low) & (freq_derivative[i] >= C_fdot_Lower * freq[i]**(15/3) * C_p_fdot_low))
            Mask_prior_fdot_up.append((freq_derivative[i] >= C_fdot_Upper * freq[i]**(11/3) * C_m_fdot_up) & (freq_derivative[i] <= C_fdot_Upper * freq[i]**(11/3) * C_p_fdot_up))

        Mask_prior_fdot_up = [not mask for mask in Mask_prior_fdot_up]
        Mask_prior_fdot_low = [not mask for mask in Mask_prior_fdot_low]
        Mask_prior_fdot = [low or up for low, up in zip(Mask_prior_fdot_low, Mask_prior_fdot_up)]

        invers_Mask_prior_fdot = [not mask for mask in Mask_prior_fdot]

        return {"fdot_Lowerbound": fdot_Lowerbound,
                "fdot_Upperbound": fdot_Upperbound,
                "fdot_Lowerbound_bound": abs(C_fdot_Lower * Freq**fdot_slope_lower),
                "fdot_Upperbound_bound": abs(C_fdot_Upper * Freq**fdot_slope_upper),
                "Masks": {"Mask_prior_fdot_low": Mask_prior_fdot_low,
                          "Mask_prior_fdot_up": Mask_prior_fdot_up,
                          "Mask_prior_fdot": Mask_prior_fdot,
                          "invers_Mask_prior_fdot": invers_Mask_prior_fdot},
                "LaTeX": {"C_fdot_Lower": sp.latex(sp.Float(C_fdot_Lower)),
                          "C_fdot_Upper": sp.latex(sp.Float(C_fdot_Upper))}}

            
    def process_submission(self, gb, freq, freq_derivative, amplitude, team_constants):
        """
        Process submission dynamically for any team.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            freq (array): Frequency array.
            freq_derivative (array): Frequency derivative array.
            amplitude (array): Amplitude array.
            team_constants (dict): Team-specific constants.

        Returns:
            dict: Consolidated results for the submission.
        """
        noise_and_fdoubledot = self.calculate_fdoubledot_and_noise(freq, freq_derivative, gb)
        snr_and_hc = self.calculate_snr_and_hc(amplitude, gb.sub_cat["EclipticLatitude"], gb.sub_cat["Inclination"], freq, noise_and_fdoubledot["noise_spectrum"])
        observability = self.evaluate_observability(gb)
        prior_bounds = self.check_prior_bounds(freq, freq_derivative, team_constants)

        return {"noise_and_fdoubledot": noise_and_fdoubledot,
                "snr_and_hc": snr_and_hc,
                "observability": observability,
                "prior_bounds": prior_bounds}           
        
    def check_amplitude_and_parameter_bounds(self, freq, amplitude, gb, team_constants, snr_thresold = 7):
        """
        Check amplitude and additional parameter bounds for a submission.

        Parameters:
            freq (array): Frequency array for the submission.
            amplitude (array): Amplitude array for the submission.
            gb (GBEval): GBEval instance for the submission.
            team_constants (dict): Team-specific constants containing:
                - C_A_Lower (float): Lower scaling constant for amplitude.
                - C_A_Upper (float): Upper scaling constant for amplitude.
                - f_lim_p (float): Frequency limit for the upper bounds.

        Returns:
            dict: A dictionary containing:
                - Amplitude bounds and masks.
                - Parameter bounds and masks for `sinbeta`, `lambda`, `cosiota`, and `psi`.
                - Combined masks for all prior checks.
        """
        C_A_Lower = team_constants.get("C_A_Lower", 0.9)
        C_A_Upper = team_constants.get("C_A_Upper", 1.1)
        f_lim_p = team_constants.get("f_lim_p", 0.023)

        A_Lowerbound = self.Amp_SNR(snr_thresold, freq, gb.noise(freq))
        A_Upperbound = self.Amp_SNR(1000, freq, gb.noise(freq))

        Mask_prior_A_low = []
        Mask_prior_A_up = []
        
        Freq_sub = gb.sub_cat['Frequency']
        
        for i in range(len(Freq_sub)):
            Mask_prior_A_low.append((Freq_sub[i] > f_lim_p) or ((amplitude[i] >= self.Amp_SNR(snr_thresold * 0.99999999, Freq_sub[i], gb.noise(Freq_sub[i]))) & (amplitude[i] <= self.Amp_SNR(snr_thresold * 1.00000001, Freq_sub[i], gb.noise(Freq_sub[i])))))
            Mask_prior_A_up.append((amplitude[i] >= self.Amp_SNR(1000 * C_A_Lower, Freq_sub[i], gb.noise(Freq_sub[i]))) & (amplitude[i] <= self.Amp_SNR(1000 * C_A_Upper, Freq_sub[i], gb.noise(Freq_sub[i]))) & (Freq_sub[i] > f_lim_p))

        Mask_prior_A_up = [not mask for mask in Mask_prior_A_up]
        Mask_prior_A_low = [not mask for mask in Mask_prior_A_low]
        Mask_prior_A = [low or up for low, up in zip(Mask_prior_A_low, Mask_prior_A_up)]

        sinbeta_Lowerbound = -1 + 0 * freq
        sinbeta_Upperbound = 1 + 0 * freq

        lambda_Lowerbound = -np.pi + 0 * freq
        lambda_Lowerbound_2 = -np.pi / 2 + 0 * freq
        lambda_Upperbound = np.pi + 0 * freq
        lambda_Upperbound_2 = np.pi / 2 + 0 * freq

        cosiota_Lowerbound = -1 + 0 * freq
        cosiota_Upperbound = 1 + 0 * freq

        psi_Lowerbound = 0 + 0 * freq
        psi_Upperbound = np.pi + 0 * freq

        Mask_combined = Mask_prior_A

        return {"Amplitude_Bounds": {"A_Lowerbound": A_Lowerbound,
                                     "A_Upperbound": A_Upperbound,
                                     "Mask_prior_A_low": Mask_prior_A_low,
                                     "Mask_prior_A_up": Mask_prior_A_up,
                                     "Mask_prior_A": Mask_prior_A},
                "Parameter_Bounds": {"sinbeta_Lowerbound": sinbeta_Lowerbound,
                                     "sinbeta_Upperbound": sinbeta_Upperbound,
                                     "lambda_Lowerbound": lambda_Lowerbound,
                                     "lambda_Lowerbound_2": lambda_Lowerbound_2,
                                     "lambda_Upperbound": lambda_Upperbound,
                                     "lambda_Upperbound_2": lambda_Upperbound_2,
                                     "cosiota_Lowerbound": cosiota_Lowerbound,
                                     "cosiota_Upperbound": cosiota_Upperbound,
                                     "psi_Lowerbound": psi_Lowerbound,
                                     "psi_Upperbound": psi_Upperbound},
                "Combined_Mask": Mask_combined}      

    def generate_plots(self, gb, team_name, results, snr_threshold,  close=True):
        """
        Generate and save amplitude vs frequency plots for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing amplitude and frequency bounds and masks.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        Freq = results["Freq"]
        frequencies = gb.inj_cat["Frequency"]
        amplitudes = gb.inj_cat["Amplitude"]
        frequencies_sub = gb.sub_cat["Frequency"]
        amplitudes_sub = gb.sub_cat["Amplitude"]
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior = results["prior_bounds_amplitude"]["Combined_Mask"]

        A_Lowerbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Lowerbound"]
        A_Upperbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Upperbound"]

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\cal{A}$ vs $f$, ${\cal A}(\rho) = \frac{\rho}{4.8\,x\sin x}\sqrt{\frac{S_A(f_0)(1+0.6x^2)}{T_{obs}(=1{\rm yr})}}$, $x=f_0/f_*$')
        plt.scatter(frequencies, amplitudes, marker='+', color='k', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], amplitudes[observable_criteria], marker='+', alpha =0.5, color = 'c', label=r'Observable Criteria')
        plt.scatter(frequencies_sub, amplitudes_sub, marker='.', color=gb.colorsub(team_name), label=team_name)
        plt.scatter(frequencies_sub[mask_prior], amplitudes_sub[mask_prior], marker='.', color='Tab:olive', alpha =0.3, label=f'Cleaning Nb: {sum(mask_prior)}')
        plt.plot(Freq, A_Lowerbound, color='black', ls='--', label = f"$\\mathcal{{A}}$ Lower bound $\\mathcal{{A}}(\\rho={snr_threshold})$")
        plt.plot(Freq, A_Upperbound, color='black', label=r'$\cal{A}$ Upper bound ${\cal A}(\rho=1000)$')
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\cal{A}$')
        plt.legend()
        save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Cleanning_Amplvsf_{team_name}.png")
        plt.savefig(save_path)
        if close:
            plt.close()
        else:
            plt.show()          
            
    def generate_fdot_vs_frequency_plot(self, gb, team_name, results, submission_constants, close=True):
        """
        Generate and save $\dot{f}$ vs $f$ plots for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing frequency derivatives, bounds, and masks.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        Freq = results["Freq"]
        frequencies = gb.inj_cat["Frequency"]
        freq_derivative = gb.inj_cat["FrequencyDerivative"]
        observable_criteria = results["observability"]["Observable_criteria"]
        frequencies_sub = gb.sub_cat["Frequency"]
        freq_derivative_sub = gb.sub_cat["FrequencyDerivative"]
        mask_prior_fdot = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        fdot_Lowerbound = results["prior_bounds_fdot"]["fdot_Lowerbound_bound"]
        fdot_Upperbound = results["prior_bounds_fdot"]["fdot_Upperbound_bound"]

        Mask_prior_fdot_low = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot_low"]
        Mask_prior_fdot_up = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot_up"]

        C_m_fdot_low = results.get("C_m_fdot_low", 0.98)
        C_p_fdot_low = results.get("C_p_fdot_low", 1.02)
        C_m_fdot_up = results.get("C_m_fdot_up", 0.98)
        C_p_fdot_up = results.get("C_p_fdot_up", 1.02)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\dot{f}$ vs $f$ ')
        plt.scatter(frequencies, freq_derivative, marker='+', color='k', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], freq_derivative[observable_criteria], marker='+', alpha =0.5, color = 'Tab:cyan', label=r'Observable Criteria')
        plt.plot(Freq, fdot_Lowerbound, color='black', ls='--', label=f'$\dot{{f}}$ Lower bound')
        plt.plot(Freq, fdot_Upperbound, color='black', label=f'$\dot{{f}}$ Upper bound')        
        plt.scatter(frequencies_sub, abs(freq_derivative_sub), marker='.', color=gb.colorsub(team_name), label=team_name)
        plt.fill_between(Freq, fdot_Lowerbound * C_m_fdot_low, fdot_Lowerbound * C_p_fdot_low, color='black', alpha=0.3)
        plt.fill_between(Freq, fdot_Upperbound * C_m_fdot_up, fdot_Upperbound * C_p_fdot_up, color='b', alpha=0.3)
        
        legend_label_low = r'$[{:.2f}, {:.2f}]$ Lower bound : Nb {}'.format(C_m_fdot_low, C_p_fdot_low, sum(Mask_prior_fdot_low))
        legend_label_up = r'$[{:.2f}, {:.2f}]$ Upper bound : Nb {}'.format(C_m_fdot_up, C_p_fdot_up, sum(Mask_prior_fdot_up))
        plt.scatter(frequencies_sub[Mask_prior_fdot_up], abs(freq_derivative_sub[Mask_prior_fdot_up]), marker='.', color='Tab:olive', alpha =0.3, label=legend_label_low)
        plt.scatter(frequencies_sub[Mask_prior_fdot_low], abs(freq_derivative_sub[Mask_prior_fdot_low]), marker='.', color='Tab:pink', alpha =0.3, label=legend_label_up)
        
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\dot{f}$')
        plt.legend()
        save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Select_fdotvsf_{team_name}.png")
        plt.savefig(save_path)
        if close:
            plt.close()
        else:
            plt.show()

    def generate_fdot_overview_plot(self, gb, team_name, results, missing, partial_detection, true_detection, close=True):
        """
        Generate and save an overview $\dot{f}$ vs $f$ plot for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing frequency derivatives, bounds, and masks.
            missing (pd.DataFrame): Missing sources.
            partial_detection (pd.DataFrame): Partial detection sources.
            true_detection (pd.DataFrame): True detection sources.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        Freq = results["Freq"]
        frequencies = gb.inj_cat["Frequency"]
        freq_derivative = gb.inj_cat["FrequencyDerivative"]
        observable_criteria = results["observability"]["Observable_criteria"]
        frequencies_sub = gb.sub_cat["Frequency"]
        freq_derivative_sub = gb.sub_cat["FrequencyDerivative"]        
        mask_prior_fdot = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        fdot_Lowerbound = results["prior_bounds_fdot"]["fdot_Lowerbound_bound"]
        fdot_Upperbound = results["prior_bounds_fdot"]["fdot_Upperbound_bound"]
        
        Mask_prior_fdot_low = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot_low"]
        Mask_prior_fdot_up = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot_up"]
        C_m_fdot_low = results.get("C_m_fdot_low", 0.98)
        C_p_fdot_low = results.get("C_p_fdot_low", 1.02)
        C_m_fdot_up = results.get("C_m_fdot_up", 0.98)
        C_p_fdot_up = results.get("C_p_fdot_up", 1.02)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\dot{f}$ vs $f$ ')
        plt.scatter(frequencies, freq_derivative, marker='+', color='k', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], freq_derivative[observable_criteria], marker='+', alpha =0.5, color = 'Tab:cyan', label=r'Observable Criteria')
        
        plt.scatter(frequencies_sub, abs(freq_derivative_sub), marker = '.', color=gb.colorsub(team_name), label=f'{team_name} All Nb: {len(freq_derivative_sub)}')
        
        plt.scatter(frequencies_sub[mask_prior_fdot], abs(freq_derivative_sub[mask_prior_fdot]), marker = '.', color='coral', label=f'Cleaning Nb: {sum(mask_prior_fdot)}')
        
        plt.scatter(missing["Frequency"], missing["FrequencyDerivative"], color="plum", marker="+", label=f'{len(missing)} missing')
        plt.scatter(true_detection["Frequency"], true_detection["FrequencyDerivative"], color="cadetblue", marker="+", label=f'{len(true_detection)} full recovery')
        plt.scatter(partial_detection["Frequency"], partial_detection["FrequencyDerivative"], color="olivedrab", marker="+", alpha=0.5, label=f'{len(partial_detection)} partial recovery')

        plt.plot(Freq, fdot_Lowerbound, color='black', ls='--', label=f'$\dot{{f}}$ Lower bound')
        plt.plot(Freq, fdot_Upperbound, color='black', label=f'$\dot{{f}}$ Upper bound')

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\dot{f}$')
        plt.legend()
        save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Overview_fdotvsf_{team_name}.png")
        plt.savefig(save_path)
        if close:
            plt.close()
        else:
            plt.show()

    def generate_fdot_vs_f_plot(self, gb, team_name, results, close=True):
        """
        Generate and save $\dot{f}$ vs $f$ plots for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing frequency derivatives, bounds, and masks.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        frequencies = gb.inj_cat["Frequency"]
        freq_derivative = gb.inj_cat["FrequencyDerivative"]
        frequencies_sub = gb.sub_cat["Frequency"]
        freq_derivative_sub = gb.sub_cat["FrequencyDerivative"]
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior_fdot = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\dot{f}$ vs $f$ ')
        plt.scatter(frequencies, freq_derivative, marker='+', color='k', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], freq_derivative[observable_criteria], marker='+', alpha =0.5, color = 'Tab:cyan', label=r'Observable Criteria')
        plt.scatter(frequencies_sub[mask_prior_fdot], abs(freq_derivative_sub[mask_prior_fdot]), marker='.', color=gb.colorsub(team_name), alpha =0.5, label=f'{team_name} All Nb: {len(freq_derivative_sub)}')
        plt.scatter(frequencies_sub[mask_prior_fdot], abs(freq_derivative_sub[mask_prior_fdot]), marker='.', color='Tab:olive', label=f'Cleaning Nb: {sum(mask_prior_fdot)}')

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\dot{f}$')
        plt.legend()
        save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/fdotvsf_{team_name}.png")
        plt.savefig(save_path)
        if close:
            plt.close()
        else:
            plt.show()     
            
    def generate_amplitude_vs_frequency_plot(self, gb, team_name, results, f_lim_p, snr_threshold, close=True):
        """
        Generate and save $\cal{A}$ vs $f$ plots for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing amplitude bounds, masks, and observable criteria.
            f_lim_p (float): Frequency limit parameter.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        Freq = results["Freq"]
        frequencies = gb.inj_cat["Frequency"]
        amplitudes = gb.inj_cat["Amplitude"]
        frequencies_sub = gb.sub_cat["Frequency"]
        amplitudes_sub = gb.sub_cat["Amplitude"]        
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior_amplitude = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["Mask_prior_A"]
        A_Lowerbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Lowerbound"]
        A_Upperbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Upperbound"]

        Mask_prior_A_low = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["Mask_prior_A_low"]
        Mask_prior_A_up = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["Mask_prior_A_up"]

        C_A_Lower = results.get("C_A_Lower", 0.9)
        C_A_Upper = results.get("C_A_Upper", 1.1)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\cal{A}$ vs $f$, ${\cal A}(\rho) = \frac{\rho}{4.8\,x\sin x}\sqrt{\frac{S_A(f_0)(1+0.6x^2)}{T_{obs}(=1{\rm yr})}}$, $x=f_0/f_*$')
        plt.scatter(frequencies, amplitudes, marker='+', color='k', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], amplitudes[observable_criteria], marker='+', alpha =0.5, color = 'Tab:cyan', label=r'Observable Criteria')
        plt.scatter(frequencies_sub, amplitudes_sub, marker = '.', color=gb.colorsub(team_name), label=gb.team)
       
        legend_A_low = r'$[{:.2f}, {:.2f}]$ Lower bound : Nb {}'.format(C_A_Lower, C_A_Upper, sum(Mask_prior_A_low))
        legend_A_up = r'$[{:.2f}, {:.2f}]$ Lower bound : Nb {}'.format(C_A_Upper, C_A_Upper, sum(Mask_prior_A_up))
        plt.scatter(frequencies_sub[Mask_prior_A_up], amplitudes_sub[Mask_prior_A_up], marker = '.', color='Tab:olive', alpha =0.3, label=legend_A_low )
        plt.scatter(frequencies_sub[Mask_prior_A_low], amplitudes_sub[Mask_prior_A_low], marker = '.', color='Tab:pink', alpha =0.3, label=legend_A_up )
        plt.plot(Freq, A_Lowerbound, color='black', ls='--', label=rf"$\mathcal{{A}}$ Lower bound $\mathcal{{A}}(\rho={snr_threshold})$")
        plt.plot(Freq, A_Upperbound, color='black', label=r'$\cal{A}$ Upper bound ${\cal A}(\rho=1000)$')
        plt.fill_between(Freq, A_Lowerbound * C_A_Lower, A_Lowerbound * C_A_Upper, color='black', alpha=0.5)
        plt.fill_between(Freq, A_Upperbound * C_A_Lower, A_Upperbound * C_A_Upper, color='b', alpha=0.5)

        rect = patches.Rectangle((f_lim_p, 3e-24), 0.5, 2e-18, color='black', alpha=0.2, label=r'$[0.023, \infty)$')
        plt.gca().add_patch(rect)

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlim((7e-5, 0.15))
        plt.ylim((4e-24, 1e-18))
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\cal{A}$')
        plt.legend()
        save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Select_Amplvsf_{team_name}_cleaning.png")
        plt.savefig(save_path)
        if close:
            plt.close()
        else:
            plt.show()

    def generate_amplitude_cleaned_vs_frequency_plot(self, gb, team_name, results, snr_threshold, close=True):
        """
        Generate and save $\cal{A}$ vs $f$ plots with cleaning criteria for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing amplitude bounds, masks, and observable criteria.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        Freq = results["Freq"]
        frequencies = gb.inj_cat["Frequency"]
        amplitudes = gb.inj_cat["Amplitude"]
        frequencies_sub = gb.sub_cat["Frequency"]
        amplitudes_sub = gb.sub_cat["Amplitude"]         
        observable_criteria = results["observability"]["Observable_criteria"]
        invers_mask_prior_fdot = results["prior_bounds_fdot"]["Masks"]["invers_Mask_prior_fdot"]
        mask_prior_amplitude_low = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["Mask_prior_A_low"]
        mask_prior_amplitude_up = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["Mask_prior_A_up"]
        A_Lowerbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Lowerbound"]
        A_Upperbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Upperbound"]

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\cal{A}$ vs $f$, ${\cal A}(\rho) = \frac{\rho}{4.8\,x\sin x}\sqrt{\frac{S_A(f_0)(1+0.6x^2)}{T_{obs}(=1{\rm yr})}}$, $x=f_0/f_*$')
        plt.scatter(frequencies, amplitudes, marker='+', color='k', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], amplitudes[observable_criteria], marker='+', alpha =0.5, color = 'Tab:cyan', label=r'Observable Criteria')
        plt.scatter(frequencies_sub, amplitudes_sub, marker = '.', color=gb.colorsub(team_name), label=gb.team)
        
        plt.scatter(frequencies_sub[invers_mask_prior_fdot], amplitudes_sub[invers_mask_prior_fdot], marker='.', color='cadetblue',alpha=.2, label=r'Cleaning: $\dot{f}$')
        plt.scatter(frequencies_sub[mask_prior_amplitude_low], amplitudes_sub[mask_prior_amplitude_low], marker='.', color='plum',alpha=.2, label=r'Cleaning: $\mathcal{A}$')

        plt.plot(Freq, A_Lowerbound, color='black', ls='--', label=rf"$\mathcal{{A}}$ Lower bound $\mathcal{{A}}(\rho={snr_threshold})$")
        plt.plot(Freq, A_Upperbound, color='black', label=r'$\mathcal{A}$ Upper bound ${\cal A}(\rho=1000)$')

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\mathcal{A}$')
        plt.legend()
        save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Amplvsf_{team_name}.png")
        plt.savefig(save_path)
        if close:
            plt.close()
        else:
            plt.show()

    def generate_sinbeta_vs_frequency_plot(self, gb, team_name, results, close=True):
        """
        Generate and save $\sin{\beta}$ vs $f$ plots for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing bounds and masks.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        Freq = results["Freq"]
        frequencies = gb.inj_cat["Frequency"]
        ecliptic_longitudes = gb.inj_cat["EclipticLongitude"]
        frequencies_sub = gb.sub_cat["Frequency"]
        ecliptic_longitudes_sub = gb.sub_cat["EclipticLongitude"]        
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        sinbeta_Lowerbound = results["prior_bounds_fdot"].get("sinbeta_Lowerbound", -1 + 0 * Freq)
        sinbeta_Upperbound = results["prior_bounds_fdot"].get("sinbeta_Upperbound", 1 + 0 * Freq)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\sin{\beta}$ vs $f$ ')
        plt.scatter(frequencies, sin(ecliptic_longitudes), marker='+', color='k', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], sin(ecliptic_longitudes[observable_criteria]), marker='+', color='c', alpha = 0.5, label=r'Observable Criteria')
        plt.scatter(frequencies_sub, sin(ecliptic_longitudes_sub), marker = '.', color=gb.colorsub(team_name), label=gb.team)
        plt.scatter(frequencies_sub[mask_prior], sin(ecliptic_longitudes_sub[mask_prior]), marker='.', color='plum',alpha =0.2, label=f"Mask {team_name}")
        plt.plot(Freq, sinbeta_Lowerbound, color='black', ls='--', label=r'$\sin{\beta}$ Lower bound $\sin\beta = -1$')
        plt.plot(Freq, sinbeta_Upperbound, color='black', label=r'$\sin{\beta}$ Upper bound $\sin\beta = 1$')

        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\sin{\beta}$')
        plt.xscale('log')
        plt.legend()
        save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Cleanning_sinbetavsf_{team_name}.png")
        plt.savefig(save_path)
        if close:
            plt.close()
        else:
            plt.show() 
                   
    def generate_lambda_vs_frequency_plot(self, gb, team_name, results, close=True):
        """
        Generate and save $\lambda$ vs $f$ plots for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing bounds, masks, and observable criteria.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        Freq = results["Freq"]
        frequencies = gb.inj_cat["Frequency"]
        ecliptic_latitudes = gb.inj_cat["EclipticLatitude"]
        frequencies_sub = gb.sub_cat["Frequency"]
        ecliptic_latitudes_sub = gb.sub_cat["EclipticLatitude"]
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        lambda_Lowerbound = results["prior_bounds_fdot"].get("lambda_Lowerbound", -np.pi + 0 * Freq)
        lambda_Lowerbound_2 = results["prior_bounds_fdot"].get("lambda_Lowerbound_2", -np.pi / 2 + 0 * Freq)
        lambda_Upperbound = results["prior_bounds_fdot"].get("lambda_Upperbound", np.pi + 0 * Freq)
        lambda_Upperbound_2 = results["prior_bounds_fdot"].get("lambda_Upperbound_2", np.pi / 2 + 0 * Freq)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\lambda$ vs $f$ ')
        plt.scatter(frequencies, ecliptic_latitudes, marker='+', color='k', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], ecliptic_latitudes[observable_criteria], marker='+', color='c', alpha = 0.5, label=r'Observable Criteria')
        plt.scatter(frequencies_sub, ecliptic_latitudes_sub, marker = '.', color=gb.colorsub(team_name), label=gb.team)
        plt.scatter(frequencies_sub[mask_prior], ecliptic_latitudes_sub[mask_prior], marker='.', color='plum', alpha = 0.2, label=team_name)

        plt.plot(Freq, lambda_Lowerbound_2, color='brown', ls='--', label=r'half $\lambda$ Lower bound $\lambda = -\frac{\pi}{2}$')
        plt.plot(Freq, lambda_Lowerbound, color='black', ls='--', label=r'$\lambda$ Lower bound $\lambda = -\pi$')
        plt.plot(Freq, lambda_Upperbound_2, color='brown', label=r'half $\lambda$ Upper bound $\lambda = \frac{\pi}{2}$')
        plt.plot(Freq, lambda_Upperbound, color='black', label=r'$\lambda$ Upper bound $\lambda = \pi$')

        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\lambda$')
        plt.xscale('log')
        plt.legend()
        save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Cleanning_lambdavsf_{team_name}.png")
        plt.savefig(save_path)
        if close:
            plt.close()
        else:
            plt.show() 
            
            
    def generate_cosiota_vs_frequency_plot(self, gb, team_name, results, close=True):
        """
        Generate and save $\cos{\iota}$ vs $f$ plots for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing bounds, masks, and observable criteria.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        Freq = results["Freq"]
        frequencies = gb.inj_cat["Frequency"]
        inclinations = gb.inj_cat["Inclination"]
        frequencies_sub = gb.sub_cat["Frequency"]
        inclinations_sub = gb.sub_cat["Inclination"]        
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        cosiota_Lowerbound = results["prior_bounds_fdot"].get("cosiota_Lowerbound", -1 + 0 * Freq)
        cosiota_Upperbound = results["prior_bounds_fdot"].get("cosiota_Upperbound", 1 + 0 * Freq)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\cos{\iota}$ vs $f$ ')
        plt.scatter(frequencies, cos(inclinations), marker='+', color='k', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], cos(inclinations[observable_criteria]), marker='+', color='c', alpha = 0.5, label=r'Observable Criteria')
        plt.scatter(frequencies_sub, cos(inclinations_sub), marker='.', color=gb.colorsub(team_name), label=team_name)
        plt.scatter(frequencies_sub[mask_prior], cos(inclinations_sub[mask_prior]), marker='.', color='plum', alpha = 0.2, label=f"Mask {team_name}")

        plt.plot(Freq, cosiota_Lowerbound, color='black', ls='--', label=r'$\cos{\iota}$ Lower bound $\cos\iota = -1$')
        plt.plot(Freq, cosiota_Upperbound, color='black', label=r'$\cos{\iota}$ Upper bound $\cos\iota = 1$')

        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\cos{\iota}$')
        plt.xscale('log')
        plt.legend()
        save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Cleanning_cosiotavsf_{team_name}.png")
        plt.savefig(save_path)
        if close:
            plt.close()
        else:
            plt.show()           

    def generate_psi_vs_frequency_plot(self, gb, team_name, results, close=True):
        """
        Generate and save $\psi$ vs $f$ plots for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing bounds, masks, and observable criteria.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        Freq = results["Freq"]
        frequencies = gb.inj_cat["Frequency"]
        polarizations = gb.inj_cat["Polarization"]
        frequencies_sub = gb.sub_cat["Frequency"]
        polarizations_sub = gb.sub_cat["Polarization"]
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        psi_Lowerbound = results["prior_bounds_fdot"].get("psi_Lowerbound", 0 + 0 * Freq)
        psi_Upperbound = results["prior_bounds_fdot"].get("psi_Upperbound", np.pi + 0 * Freq)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\psi$ vs $f$ ')
        plt.scatter(frequencies, polarizations, marker='+', color='k', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], polarizations[observable_criteria], marker='+', color='c', alpha = 0.5, label=r'Observable Criteria')
        plt.scatter(frequencies_sub, polarizations_sub, marker = '.', color=gb.colorsub(team_name), label=gb.team)
        plt.scatter(frequencies_sub[mask_prior], polarizations_sub[mask_prior], marker='.', color='plum', alpha = 0.2, label=f"Mask {team_name}")

        plt.plot(Freq, psi_Lowerbound, color='black', ls='--', label=r'$\psi$ Lower bound $\psi = 0$')
        plt.plot(Freq, psi_Upperbound, color='black', label=r'$\psi$ Upper bound $\psi = \pi$')

        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\psi$')
        plt.xscale('log')
        plt.legend()
        save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Cleanning_psivsf_{team_name}.png")
        plt.savefig(save_path)
        if close:
            plt.close()
        else:
            plt.show()


    def generate_snr_vs_frequency_plot(self, gb, team_name, results, missing, partial_detection, true_detection, close=True):
        """
        Generate and save SNR vs $f$ plots for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing observable criteria and other metrics.
            missing (pd.DataFrame): Missing sources.
            partial_detection (pd.DataFrame): Partial detection sources.
            true_detection (pd.DataFrame): True detection sources.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        Freq = results["Freq"]
        frequencies = gb.inj_cat["Frequency"]
        snr_values = gb.inj_cat["snr"]
        observable_criteria = results["observability"]["Observable_criteria"]

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'SNR vs $f$ ')
        plt.scatter(frequencies, snr_values, marker='.', color='k', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], snr_values[observable_criteria], marker='+',color='c', alpha = 0.5, label=r'Observable Criteria')
        plt.scatter(missing["Frequency"], missing["snr"], color="plum", marker="+", label=f'{len(missing)} missing')
        plt.scatter(true_detection["Frequency"], true_detection["snr"], color="cadetblue", marker="+", alpha=0.5, label=f'{len(true_detection)} full recovery')
        plt.scatter(partial_detection["Frequency"], partial_detection["snr"], color="olivedrab", marker="+", alpha=0.5, label=f'{len(partial_detection)} partial recovery')
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$f$')
        plt.ylabel(r'SNR')
        plt.xscale('log')
        plt.yscale('log')
        plt.legend()
        save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Cleanning_snrvsf_{team_name}.png")
        plt.savefig(save_path)
        if close:
            plt.close()
        else:
            plt.show()

    def generate_snr_amplitude_prior_subplot(self, gbs, results_by_team, close=True):
        """
        Generate and save combined subplots for Prior SNR vs Amplitude.

        Parameters:
            gbs (dict): Dictionary of GBEval instances for each team.
            results_by_team (dict): Dictionary containing results for each team.
            close (bool): Whether to close the plots after saving.
        """
        snr = np.linspace(0, 1000, 10000)
        fig, axs = plt.subplots(len(gbs), 1, figsize=(15, 5 * len(gbs)))
        fig.suptitle(r'$p(\rho)$ prior on Amplitude, $\rho_*=10$', fontsize=16)

        for ax, (team_name, submission) in zip(axs, gbs.items()):
            results = results_by_team[team_name]
            observable_criteria = results["observability"]["Observable_criteria"]
            SNR = gbs[team_name].inj_cat["snr"]
            freq = gbs[team_name].inj_cat["Frequency"]
            SNR_sub = gbs[team_name].sub_cat["snr"]
            freq_sub = gbs[team_name].sub_cat["Frequency"]  
            Amp_sub = gbs[team_name].sub_cat["Amplitude"]            
            mask_prior = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["Mask_prior_A"]
            A_Lowerbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Lowerbound"]
            ax.hist(SNR, bins=100, density=True, color='k', alpha=0.5, label=r'SNR from injection')
            ax.hist(SNR[observable_criteria], color='c', bins=100, density=True, alpha=0.5, label=r'SNR from Observable Criteria')
            ax.hist(SNR_sub, bins=100, density=True, color=gbs[team_name].colorsub(team_name), alpha=0.5, label=r'SNR from submission')
            ax.hist(self.SNR_Amp(Amp_sub[mask_prior], freq_sub[mask_prior], gbs[team_name].noise(freq_sub[mask_prior])), bins=100, density=True, color='plum', alpha=0.5, label=r'$\rho = 4.8\,{\cal A}\,x\sin x\sqrt{\frac{T_{obs}(=1{\rm yr})}{S_A(f_0)(1+0.6x^2)}}$, $x=f_0/f_*$')
            ax.scatter(SNR_sub[mask_prior], self.amplitude_prior(SNR_sub[mask_prior], 10), marker='.', color=gbs[team_name].colorsub(team_name), label=team_name)
            ax.plot(snr, self.amplitude_prior(snr, 10), color='black', ls='--', label=r'$p(\rho)$')
            ax.grid(True, which="both", ls="-")
            ax.set_xlabel(r'$SNR$')
            ax.set_ylabel(r'$p(\rho)=\frac{3\rho}{4\rho_*^2(1+\rho/(4\rho_*))^5}$')
            ax.legend()
            ax.set_xscale('log')
            ax.set_yscale('log')

        save_path = os.path.join(self.src_folder, 'Combined_Cleaning_Prior_Amplitude.png')
        plt.savefig(save_path)
        if close:
            plt.close()
        else:
            plt.show()

    def generate_amplitude_prior_plots(self, gb, team_name, results, close=True):
        """
        Generate and save amplitude prior plots (normal, log, and log-log) for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing prior bounds, SNR values, and masks.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)

        snr = np.linspace(0, 1000, 10000)
        SNR = gb.inj_cat["snr"]
        freq = gb.inj_cat["Frequency"]
        SNR_sub = gb.sub_cat["snr"]
        freq_sub = gb.sub_cat["Frequency"]
        Amp_sub = gb.sub_cat["Amplitude"] 
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["Mask_prior_A"]
        if sum(mask_prior) == 0:
            print(f"Warning: No elements in mask_prior for {team_name}. Skipping plot generation.")
            return

        amplitude_prior_values = self.amplitude_prior(SNR_sub[mask_prior], 10)

        hist_data = self.SNR_Amp(Amp_sub[mask_prior], freq_sub[mask_prior], gb.noise(freq_sub[mask_prior]))
        
        save_paths = [os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Cleanning_prior_ampl_{team_name}.png"),
                      os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Cleanning_prior_ampl_{team_name}_log.png"),
                      os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Cleanning_prior_ampl_{team_name}_loglog.png")]

        scales = [("linear", "linear"), ("linear", "log"), ("log", "log")]

        for save_path, (xscale, yscale) in zip(save_paths, scales):
            fig = plt.figure(figsize=(15, 8))
            plt.title(r"$p(\rho)$ prior on Amplitude, $\rho_*=10$")
            plt.hist(SNR_sub, bins=100, density=True, color=gb.colorsub(team_name), alpha=0.5, label=r'SNR from submission')
            plt.hist(hist_data, bins=100, density=True, color='plum', alpha=0.5, label=r'$\rho = 4.8\,{\cal A}\,x\sin x\sqrt{\frac{T_{obs}(=1{\rm yr})}{S_A(f_0)(1+0.6x^2)}}$, $x=f_0/f_*$')
            plt.scatter(SNR_sub[mask_prior], amplitude_prior_values, marker='.', color=gb.colorsub(team_name), label=team_name)
            plt.plot(snr, self.amplitude_prior(snr, 10), color='black', ls='--', label=r"$p(\rho)$")
            plt.grid(True, which="both", ls="-")
            plt.xlabel(r"$SNR$")
            plt.ylabel(r"$p(\rho)=\frac{3\rho}{4\rho_*^2(1+\rho/(4\rho_*))^5}$")
            plt.legend()
            plt.xscale(xscale)
            plt.yscale(yscale)
            plt.savefig(save_path)
            if close:
                plt.close()
                     
