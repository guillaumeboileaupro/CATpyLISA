import os
import numpy as np
import pandas as pd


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
        c = 299792458
        G = 6.67430e-11
        Msun = 1.98847e30
        pc = 3.086e16
        Tobs = 365.25 * 24 * 3600
        A = 9e-45

        return {
            "c": c,
            "G": G,
            "Msun": Msun,
            "pc": pc,
            "Tobs": Tobs,
            "A": A
        }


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

        return {
            "chirp_mass": m_chirp,
            "luminosity_distance": d_luminosity
        }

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
        return (3 * amplitude**2 * Tobs) / (4096 * noise_spectrum) * \
               (443 - 78 * np.sin(ecliptic_lat)**2 - 37 * np.sin(ecliptic_lat)**4) * \
               (1 + 6 * np.cos(inclination)**2 + np.cos(inclination)**4)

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
        return (3 * amplitude**2 * Tobs) / (4096 * noise_spectrum) * \
               (443 - 78 * np.sin(ecliptic_lat)**2 - 37 * np.sin(ecliptic_lat)**4)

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
        return (3 * amplitude**2 * Tobs) / (4096 * noise_spectrum) * \
               (1 + 6 * np.cos(inclination)**2 + np.cos(inclination)**4)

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
        return (3 * amplitude * Tobs * freq) / (4096) * \
               (443 - 78 * np.sin(ecliptic_lat)**2 - 37 * np.sin(ecliptic_lat)**4) * \
               (1 + 6 * np.cos(inclination)**2 + np.cos(inclination)**4)

    def Observe_true(self, frequency, amplitude, SNR_criteria, snr_threshold):
        """
        Evaluate whether sources are observable based on SNR and thresholds.

        Parameters:
            frequency (array): Frequency of the sources.
            amplitude (array): Amplitude of the sources.
            SNR_criteria (list): Boolean criteria for SNR threshold.
            snr_threshold (float): SNR threshold.

        Returns:
            list: Boolean list indicating observability.
        """
        observable = []
        for f, a, snr in zip(frequency, amplitude, SNR_criteria):
            observable.append(f > snr_threshold and snr)
        return observable

    def frequency_near(self, freq, freq_target, tolerance=1e-4):
        """
        Check if a frequency is near a target value.

        Parameters:
            freq (array): Frequency array.
            freq_target (float): Target frequency.
            tolerance (float): Allowed tolerance for "near" evaluation.

        Returns:
            list: Boolean mask indicating proximity.
        """
        return abs(freq - freq_target) < tolerance

    def apply_mask_after_removal(self, data, mask):
        """
        Apply a mask to data after removing specific entries.

        Parameters:
            data (pd.DataFrame): Data to mask.
            mask (array): Boolean mask.

        Returns:
            pd.DataFrame: Masked data.
        """
        return data[mask]
        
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

        return {
            "fdot_bounds": {
                "lower": fdot_lowerbound,
                "upper": fdot_upperbound,
            },
            "mask_fdot_low": mask_fdot_low,
            "mask_fdot_up": mask_fdot_up
        }
                    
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

        return {
            "properties": properties,
            "prior_bounds": prior_bounds,
        }        
        
        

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
        return {
            "snr_criteria": list(snr_criteria),
        }
            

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
        snr = (3 * amplitude**2 * Tobs) / (4096 * noise) * \
              (443 - 78 * np.sin(ecliptic_latitude)**2 - 37 * np.sin(ecliptic_latitude)**4) * \
              (1 + 6 * np.cos(inclination)**2 + np.cos(inclination)**4)
        hc = (3 * amplitude * Tobs * freq) / (4096 * noise) * \
             (443 - 78 * np.sin(ecliptic_latitude)**2 - 37 * np.sin(ecliptic_latitude)**4) * \
             (1 + 6 * np.cos(inclination)**2 + np.cos(inclination)**4)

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

        return {
            "SNR_t_phi": SNR_t_phi,
            "SNR_t_phi_iota": SNR_t_phi_iota,
            "SNR_t_phi_b": SNR_t_phi_b,
            "SNR_t_phi_b_iota": SNR_t_phi_b_iota,
            "hc": hc
        }        
                    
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
        Observable_criteria = self.Observe_true(
            gb.inj_cat['Frequency'],
            gb.inj_cat['Amplitude'],
            SNR_criteria,
            snr_threshold
        )
        return {"SNR_criteria": SNR_criteria, "Observable_criteria": Observable_criteria}

    def check_prior_fdot_bounds(self, freq, freq_derivative, team_constants):
        """
        Check prior bounds for frequency derivatives (fdot) and calculate masks for validation.

        Parameters:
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

        Mask_prior_fdot_low = []
        Mask_prior_fdot_up = []

        for i in range(len(freq)):
            Mask_prior_fdot_low.append(
                (freq_derivative[i] <= fdot_Lowerbound[i]) & (freq_derivative[i] >= -fdot_Lowerbound[i])
            )
            Mask_prior_fdot_up.append(
                (freq_derivative[i] >= fdot_Upperbound[i]) & (freq_derivative[i] <= -fdot_Upperbound[i])
            )

        Mask_prior_fdot_up = [not mask for mask in Mask_prior_fdot_up]
        Mask_prior_fdot_low = [not mask for mask in Mask_prior_fdot_low]
        Mask_prior_fdot = [low or up for low, up in zip(Mask_prior_fdot_low, Mask_prior_fdot_up)]

        invers_Mask_prior_fdot = [not mask for mask in Mask_prior_fdot]

        return {
            "fdot_Lowerbound": fdot_Lowerbound,
            "fdot_Upperbound": fdot_Upperbound,
            "Masks": {
                "Mask_prior_fdot_low": Mask_prior_fdot_low,
                "Mask_prior_fdot_up": Mask_prior_fdot_up,
                "Mask_prior_fdot": Mask_prior_fdot,
                "invers_Mask_prior_fdot": invers_Mask_prior_fdot,
            },
            "LaTeX": {
                "C_fdot_Lower": sp.latex(sp.Float(C_fdot_Lower)),
                "C_fdot_Upper": sp.latex(sp.Float(C_fdot_Upper)),
            },
        }

            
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

        return {
            "noise_and_fdoubledot": noise_and_fdoubledot,
            "snr_and_hc": snr_and_hc,
            "observability": observability,
            "prior_bounds": prior_bounds,
        }           
        
    def check_amplitude_and_parameter_bounds(self, freq, amplitude, inclination, gb, team_constants):
        """
        Check amplitude and additional parameter bounds for a submission.

        Parameters:
            freq (array): Frequency array for the submission.
            amplitude (array): Amplitude array for the submission.
            inclination (array): Inclination array for the submission.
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

        A_Lowerbound = self.Amp_SNR(7, freq, gb.noise(freq))
        A_Upperbound = self.Amp_SNR(1000, freq, gb.noise(freq))

        Mask_prior_A_low = []
        Mask_prior_A_up = []

        for i in range(len(freq)):
            Mask_prior_A_low.append(
                (freq[i] > f_lim_p) or (
                    (amplitude[i] >= self.Amp_SNR(7 * 0.99999999, freq[i], gb.noise(freq[i]))) &
                    (amplitude[i] <= self.Amp_SNR(7 * 1.00000001, freq[i], gb.noise(freq[i])))
                )
            )
            Mask_prior_A_up.append(
                (amplitude[i] >= self.Amp_SNR(1000 * C_A_Lower, freq[i], gb.noise(freq[i]))) &
                (amplitude[i] <= self.Amp_SNR(1000 * C_A_Upper, freq[i], gb.noise(freq[i]))) &
                (freq[i] > f_lim_p)
            )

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

        return {
            "Amplitude_Bounds": {
                "A_Lowerbound": A_Lowerbound,
                "A_Upperbound": A_Upperbound,
                "Mask_prior_A_low": Mask_prior_A_low,
                "Mask_prior_A_up": Mask_prior_A_up,
                "Mask_prior_A": Mask_prior_A,
            },
            "Parameter_Bounds": {
                "sinbeta_Lowerbound": sinbeta_Lowerbound,
                "sinbeta_Upperbound": sinbeta_Upperbound,
                "lambda_Lowerbound": lambda_Lowerbound,
                "lambda_Lowerbound_2": lambda_Lowerbound_2,
                "lambda_Upperbound": lambda_Upperbound,
                "lambda_Upperbound_2": lambda_Upperbound_2,
                "cosiota_Lowerbound": cosiota_Lowerbound,
                "cosiota_Upperbound": cosiota_Upperbound,
                "psi_Lowerbound": psi_Lowerbound,
                "psi_Upperbound": psi_Upperbound,
            },
            "Combined_Mask": Mask_combined
        }      

    def generate_plots(self, gb, team_name, results, close=True):
        """
        Generate and save amplitude vs frequency plots for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing amplitude and frequency bounds and masks.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        frequencies = gb.inj_cat["Frequency"]
        amplitudes = gb.inj_cat["Amplitude"]
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior = results["prior_bounds_amplitude"]["Combined_Mask"]

        A_Lowerbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Lowerbound"]
        A_Upperbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Upperbound"]

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\cal{A}$ vs $f$, ${\cal A}(\rho) = 2\rho\sqrt{\frac{S_A(f_0)}{T_{obs}(=1{\rm yr})\sin^2\left(\frac{f_0}{f_*}\right)}}$')
        plt.scatter(frequencies, amplitudes, marker='+', color='Tab:orange', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], amplitudes[observable_criteria], marker='+', label=r'Observable Criteria')
        plt.scatter(results["fdoubledot_and_noise"]["fdot_Frequencies"], results["fdoubledot_and_noise"]["fdot_Amplitudes"], marker='.', color='b', label=team_name)
        plt.scatter(frequencies[mask_prior], amplitudes[mask_prior], marker='.', color='c', label=f'Cleaning Nb: {sum(mask_prior)}')
        plt.plot(frequencies, A_Lowerbound, color='black', ls='--', label=r'$\cal{A}$ Lower bound ${\cal A}(\rho=7)$')
        plt.plot(frequencies, A_Upperbound, color='black', label=r'$\cal{A}$ Upper bound ${\cal A}(\rho=1000)$')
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
            
    def generate_fdot_vs_frequency_plot(self, gb, team_name, results, close=True):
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
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior_fdot = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        fdot_Lowerbound = results["prior_bounds_fdot"]["fdot_Lowerbound"]
        fdot_Upperbound = results["prior_bounds_fdot"]["fdot_Upperbound"]

        C_m_fdot_low = gb.constants.get("C_m_fdot_low", 0.98)
        C_p_fdot_low = gb.constants.get("C_p_fdot_low", 1.02)
        C_m_fdot_up = gb.constants.get("C_m_fdot_up", 0.98)
        C_p_fdot_up = gb.constants.get("C_p_fdot_up", 1.02)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\dot{f}$ vs $f$ ')
        plt.scatter(frequencies, freq_derivative, marker='+', color='Tab:orange', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], freq_derivative[observable_criteria], marker='+', label=r'Observable Criteria')
        plt.scatter(results["fdoubledot_and_noise"]["fdot_Frequencies"], abs(results["fdoubledot_and_noise"]["fdot_Derivatives"]), marker='.', color='b', label=team_name)
        plt.fill_between(frequencies, fdot_Lowerbound * C_m_fdot_low, fdot_Lowerbound * C_p_fdot_low, color='black', alpha=0.3)
        plt.fill_between(frequencies, fdot_Upperbound * C_m_fdot_up, fdot_Upperbound * C_p_fdot_up, color='b', alpha=0.3)

        plt.plot(frequencies, fdot_Lowerbound, color='black', ls='--', label=f'$\dot{{f}}$ Lower bound')
        plt.plot(frequencies, fdot_Upperbound, color='black', label=f'$\dot{{f}}$ Upper bound')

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
        frequencies = gb.inj_cat["Frequency"]
        freq_derivative = gb.inj_cat["FrequencyDerivative"]
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior_fdot = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        fdot_Lowerbound = results["prior_bounds_fdot"]["fdot_Lowerbound"]
        fdot_Upperbound = results["prior_bounds_fdot"]["fdot_Upperbound"]

        C_m_fdot_low = gb.constants.get("C_m_fdot_low", 0.98)
        C_p_fdot_low = gb.constants.get("C_p_fdot_low", 1.02)
        C_m_fdot_up = gb.constants.get("C_m_fdot_up", 0.98)
        C_p_fdot_up = gb.constants.get("C_p_fdot_up", 1.02)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\dot{f}$ vs $f$ ')
        plt.scatter(frequencies, freq_derivative, marker='+', color='Tab:orange', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], freq_derivative[observable_criteria], marker='+', label=r'Observable Criteria')
        plt.scatter(results["fdoubledot_and_noise"]["fdot_Frequencies"], abs(results["fdoubledot_and_noise"]["fdot_Derivatives"]), marker='.', color='b', label=f'{team_name} All Nb: {len(freq_derivative)}')
        plt.scatter(frequencies[mask_prior_fdot], abs(freq_derivative[mask_prior_fdot]), marker='.', color='c', label=f'Cleaning Nb: {sum(mask_prior_fdot)}')

        plt.loglog(missing["Frequency"], missing["FrequencyDerivative"], "k+", label=f'{len(missing)} missing')
        plt.loglog(true_detection["Frequency"], true_detection["FrequencyDerivative"], "b+", label=f'{len(true_detection)} full recovery')
        plt.loglog(partial_detection["Frequency"], partial_detection["FrequencyDerivative"], "r+", alpha=0.5, label=f'{len(partial_detection)} partial recovery')

        plt.plot(frequencies, fdot_Lowerbound, color='black', ls='--', label=f'$\dot{{f}}$ Lower bound')
        plt.plot(frequencies, fdot_Upperbound, color='black', label=f'$\dot{{f}}$ Upper bound')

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
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior_fdot = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\dot{f}$ vs $f$ ')
        plt.scatter(frequencies, freq_derivative, marker='+', color='Tab:orange', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], freq_derivative[observable_criteria], marker='+', label=r'Observable Criteria')
        plt.scatter(results["fdoubledot_and_noise"]["fdot_Frequencies"], abs(results["fdoubledot_and_noise"]["fdot_Derivatives"]), marker='.', color='b', label=f'{team_name} All Nb: {len(freq_derivative)}')
        plt.scatter(frequencies[mask_prior_fdot], abs(freq_derivative[mask_prior_fdot]), marker='.', color='c', label=f'Cleaning Nb: {sum(mask_prior_fdot)}')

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
            
    def generate_amplitude_vs_frequency_plot(self, gb, team_name, results, f_lim_p, close=True):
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
        frequencies = gb.inj_cat["Frequency"]
        amplitudes = gb.inj_cat["Amplitude"]
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior_amplitude = results["prior_bounds_amplitude"]["Mask_prior_A"]
        A_Lowerbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Lowerbound"]
        A_Upperbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Upperbound"]

        C_A_Lower = gb.constants.get("C_A_Lower", 0.9)
        C_A_Upper = gb.constants.get("C_A_Upper", 1.1)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\cal{A}$ vs $f$, ${\cal A}(\rho) = 2\rho\sqrt{\frac{S_A(f_0)}{T_{obs}(=1{\rm yr})\sin^2\left(\frac{f_0}{f_*}\right)}}$')
        plt.scatter(frequencies, amplitudes, marker='+', color='Tab:orange', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], amplitudes[observable_criteria], marker='+', label=r'Observable Criteria')
        plt.scatter(results["fdoubledot_and_noise"]["fdot_Frequencies"], results["fdoubledot_and_noise"]["fdot_Amplitudes"], marker='.', color='b', label=team_name)

        legend_A_low = r'$[{:.2f}, {:.2f}]$ Lower bound : Nb {}'.format(C_A_Lower, C_A_Upper, sum(mask_prior_amplitude))
        plt.scatter(frequencies[mask_prior_amplitude], amplitudes[mask_prior_amplitude], marker='.', color='c', label=legend_A_low)

        plt.plot(frequencies, A_Lowerbound, color='black', ls='--', label=r'$\cal{A}$ Lower bound ${\cal A}(\rho=7)$')
        plt.plot(frequencies, A_Upperbound, color='black', label=r'$\cal{A}$ Upper bound ${\cal A}(\rho=1000)$')
        plt.fill_between(frequencies, A_Lowerbound * C_A_Lower, A_Lowerbound * C_A_Upper, color='black', alpha=0.5)
        plt.fill_between(frequencies, A_Upperbound * C_A_Lower, A_Upperbound * C_A_Upper, color='b', alpha=0.5)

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

    def generate_amplitude_cleaned_vs_frequency_plot(self, gb, team_name, results, close=True):
        """
        Generate and save $\cal{A}$ vs $f$ plots with cleaning criteria for a submission.

        Parameters:
            gb (GBEval): GBEval instance for the submission.
            team_name (str): Name of the team.
            results (dict): Results containing amplitude bounds, masks, and observable criteria.
            close (bool): Whether to close the plots after saving.
        """
        os.makedirs(os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning"), exist_ok=True)
        frequencies = gb.inj_cat["Frequency"]
        amplitudes = gb.inj_cat["Amplitude"]
        observable_criteria = results["observability"]["Observable_criteria"]
        invers_mask_prior_fdot = results["prior_bounds_fdot"]["Masks"]["invers_Mask_prior_fdot"]
        mask_prior_amplitude_low = results["prior_bounds_amplitude"]["Masks"]["Mask_prior_A_low"]

        A_Lowerbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Lowerbound"]
        A_Upperbound = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Upperbound"]

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\cal{A}$ vs $f$, ${\cal A}(\rho) = 2\rho\sqrt{\frac{S_A(f_0)}{T_{obs}(=1{\rm yr})\sin^2\left(\frac{f_0}{f_*}\right)}}$')
        plt.scatter(frequencies, amplitudes, marker='+', color='Tab:orange', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], amplitudes[observable_criteria], marker='+', label=r'Observable Criteria')
        plt.scatter(results["fdoubledot_and_noise"]["fdot_Frequencies"], results["fdoubledot_and_noise"]["fdot_Amplitudes"], marker='.', color='b', label=team_name)
        plt.scatter(frequencies[invers_mask_prior_fdot], amplitudes[invers_mask_prior_fdot], marker='.', color='c', label=r'Cleaning: $\dot{f}$')
        plt.scatter(frequencies[mask_prior_amplitude_low], amplitudes[mask_prior_amplitude_low], marker='.', color='black', label=r'Cleaning: ${\cal A}$')

        plt.plot(frequencies, A_Lowerbound, color='black', ls='--', label=r'$\cal{A}$ Lower bound ${\cal A}(\rho=7)$')
        plt.plot(frequencies, A_Upperbound, color='black', label=r'$\cal{A}$ Upper bound ${\cal A}(\rho=1000)$')

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$f$')
        plt.ylabel(r'$\cal{A}$')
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
        frequencies = gb.inj_cat["Frequency"]
        ecliptic_longitudes = gb.inj_cat["EclipticLongitude"]
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        sinbeta_Lowerbound = results["prior_bounds_fdot"].get("sinbeta_Lowerbound", -1 + 0 * frequencies)
        sinbeta_Upperbound = results["prior_bounds_fdot"].get("sinbeta_Upperbound", 1 + 0 * frequencies)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\sin{\beta}$ vs $f$ ')
        plt.scatter(frequencies, sin(ecliptic_longitudes), marker='+', color='Tab:orange', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], sin(ecliptic_longitudes[observable_criteria]), marker='+', label=r'Observable Criteria')
        plt.scatter(results["fdoubledot_and_noise"]["fdot_Frequencies"], sin(results["fdoubledot_and_noise"]["Ecliptic_Longitudes"]), marker='.', color='b', label=team_name)
        plt.scatter(frequencies[mask_prior], sin(ecliptic_longitudes[mask_prior]), marker='.', color='c', label=team_name)

        plt.plot(frequencies, sinbeta_Lowerbound, color='black', ls='--', label=r'$\sin{\beta}$ Lower bound $\sin\beta = -1$')
        plt.plot(frequencies, sinbeta_Upperbound, color='black', label=r'$\sin{\beta}$ Upper bound $\sin\beta = 1$')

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
        frequencies = gb.inj_cat["Frequency"]
        ecliptic_latitudes = gb.inj_cat["EclipticLatitude"]
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        lambda_Lowerbound = results["prior_bounds_fdot"].get("lambda_Lowerbound", -np.pi + 0 * frequencies)
        lambda_Lowerbound_2 = results["prior_bounds_fdot"].get("lambda_Lowerbound_2", -np.pi / 2 + 0 * frequencies)
        lambda_Upperbound = results["prior_bounds_fdot"].get("lambda_Upperbound", np.pi + 0 * frequencies)
        lambda_Upperbound_2 = results["prior_bounds_fdot"].get("lambda_Upperbound_2", np.pi / 2 + 0 * frequencies)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\lambda$ vs $f$ ')
        plt.scatter(frequencies, ecliptic_latitudes, marker='+', color='Tab:orange', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], ecliptic_latitudes[observable_criteria], marker='+', label=r'Observable Criteria')
        plt.scatter(results["fdoubledot_and_noise"]["fdot_Frequencies"], results["fdoubledot_and_noise"]["Ecliptic_Latitudes"], marker='.', color='b', label=team_name)
        plt.scatter(frequencies[mask_prior], ecliptic_latitudes[mask_prior], marker='.', color='c', label=team_name)

        plt.plot(frequencies, lambda_Lowerbound_2, color='b', ls='--', label=r'half $\lambda$ Lower bound $\lambda = -\frac{\pi}{2}$')
        plt.plot(frequencies, lambda_Lowerbound, color='black', ls='--', label=r'$\lambda$ Lower bound $\lambda = -\pi$')
        plt.plot(frequencies, lambda_Upperbound_2, color='b', label=r'half $\lambda$ Upper bound $\lambda = \frac{\pi}{2}$')
        plt.plot(frequencies, lambda_Upperbound, color='black', label=r'$\lambda$ Upper bound $\lambda = \pi$')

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
        frequencies = gb.inj_cat["Frequency"]
        inclinations = gb.inj_cat["Inclination"]
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        cosiota_Lowerbound = results["prior_bounds_fdot"].get("cosiota_Lowerbound", -1 + 0 * frequencies)
        cosiota_Upperbound = results["prior_bounds_fdot"].get("cosiota_Upperbound", 1 + 0 * frequencies)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\cos{\iota}$ vs $f$ ')
        plt.scatter(frequencies, cos(inclinations), marker='+', color='Tab:orange', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], cos(inclinations[observable_criteria]), marker='+', label=r'Observable Criteria')
        plt.scatter(results["fdoubledot_and_noise"]["fdot_Frequencies"], cos(results["fdoubledot_and_noise"]["Inclinations"]), marker='.', color='b', label=team_name)
        plt.scatter(frequencies[mask_prior], cos(inclinations[mask_prior]), marker='.', color='c', label=team_name)

        plt.plot(frequencies, cosiota_Lowerbound, color='black', ls='--', label=r'$\cos{\iota}$ Lower bound $\cos\iota = -1$')
        plt.plot(frequencies, cosiota_Upperbound, color='black', label=r'$\cos{\iota}$ Upper bound $\cos\iota = 1$')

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
        frequencies = gb.inj_cat["Frequency"]
        polarizations = gb.inj_cat["Polarization"]
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior = results["prior_bounds_fdot"]["Masks"]["Mask_prior_fdot"]

        psi_Lowerbound = results["prior_bounds_fdot"].get("psi_Lowerbound", 0 + 0 * frequencies)
        psi_Upperbound = results["prior_bounds_fdot"].get("psi_Upperbound", np.pi + 0 * frequencies)

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'$\psi$ vs $f$ ')
        plt.scatter(frequencies, polarizations, marker='+', color='Tab:orange', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], polarizations[observable_criteria], marker='+', label=r'Observable Criteria')
        plt.scatter(results["fdoubledot_and_noise"]["fdot_Frequencies"], results["fdoubledot_and_noise"]["Polarizations"], marker='.', color='b', label=team_name)
        plt.scatter(frequencies[mask_prior], polarizations[mask_prior], marker='.', color='c', label=team_name)

        plt.plot(frequencies, psi_Lowerbound, color='black', ls='--', label=r'$\psi$ Lower bound $\psi = 0$')
        plt.plot(frequencies, psi_Upperbound, color='black', label=r'$\psi$ Upper bound $\psi = \pi$')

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
        frequencies = gb.inj_cat["Frequency"]
        snr_values = gb.inj_cat["snr"]
        observable_criteria = results["observability"]["Observable_criteria"]

        fig = plt.figure(figsize=(15, 8))
        plt.title(r'SNR vs $f$ ')
        plt.loglog(missing["Frequency"], missing["snr"], "k+", label=f'{len(missing)} missing')
        plt.loglog(true_detection["Frequency"], true_detection["snr"], "b+", label=f'{len(true_detection)} full recovery')
        plt.loglog(partial_detection["Frequency"], partial_detection["snr"], "r+", alpha=0.5, label=f'{len(partial_detection)} partial recovery')
        plt.scatter(frequencies, snr_values, marker='.', color='Tab:blue', label=r'Injection')
        plt.scatter(frequencies[observable_criteria], snr_values[observable_criteria], marker='+', label=r'Observable Criteria')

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

    def generate_snr_amplitude_prior_subplot(self, submissions, results_by_team, close=True):
        """
        Generate and save combined subplots for Prior SNR vs Amplitude.

        Parameters:
            submissions (dict): Dictionary of GBEval instances for each team.
            results_by_team (dict): Dictionary containing results for each team.
            close (bool): Whether to close the plots after saving.
        """
        snr = np.linspace(0, 1000, 10000)
        fig, axs = plt.subplots(len(submissions), 1, figsize=(15, 5 * len(submissions)))
        fig.suptitle(r'$p(\rho)$ prior on Amplitude, $\rho_*=10$', fontsize=16)

        for ax, (team_name, submission) in zip(axs, submissions.items()):
            results = results_by_team[team_name]
            observable_criteria = results["observability"]["Observable_criteria"]
            SNR = gb.inj_cat["snr"]
            freq = gb.inj_cat["Frequency"]
            mask_prior = results["prior_bounds_amplitude"]["Mask_prior_A"]

            ax.hist(SNR, bins=100, density=True, color='Tab:blue', alpha=0.5, label=r'SNR from injection')
            ax.hist(SNR[observable_criteria], bins=100, density=True, alpha=0.5, label=r'SNR from Observable Criteria')
            ax.hist(SNR, bins=100, density=True, color='b', alpha=0.5, label=r'SNR from submission')
            ax.hist(
                self.SNR_Amp(
                    results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Lowerbound"][mask_prior],
                    freq[mask_prior],
                    gb.noise(freq[mask_prior]),
                    Tobs=365.25 * 24 * 3600,
                ),
                bins=100,
                density=True,
                color='c',
                alpha=0.5,
                label=r'$\rho = \frac{{\cal A}}{2}\sqrt{\frac{T_{obs}(=1{\rm yr})\sin^2\left(\frac{f_0}{f_*}\right)}{S_A(f_0)}}$',
            )
            ax.scatter(SNR[mask_prior], self.amplitude_prior(SNR[mask_prior], 10), marker='.', color='b', label=team_name)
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
        observable_criteria = results["observability"]["Observable_criteria"]
        mask_prior = results["prior_bounds_amplitude"]["Mask_prior_A"]
        amplitude_prior_values = self.amplitude_prior(SNR[mask_prior], 10)

        snr_submission = results["prior_bounds_amplitude"]["Amplitude_Bounds"]["A_Lowerbound"][mask_prior]
        hist_data = self.SNR_Amp(
            snr_submission,
            freq[mask_prior],
            gb.noise(freq[mask_prior]),
            Tobs=365.25 * 24 * 3600,
        )

        fig = plt.figure(figsize=(15, 8))
        plt.title(r"$p(\rho)$ prior on Amplitude, $\rho_*=10$")
        plt.hist(SNR, bins=100, density=True, color='b', alpha=0.5, label=r'SNR from submission')
        plt.hist(hist_data, bins=100, density=True, color='c', alpha=0.5, label=r'$\rho = \frac{{\cal A}}{2}\sqrt{\frac{T_{obs}(=1{\rm yr})\sin^2\left(\frac{f_0}{f_*}\right)}{S_A(f_0)}}$')
        plt.scatter(SNR[mask_prior], amplitude_prior_values, marker='.', color='b', label=team_name)
        plt.plot(snr, self.amplitude_prior(snr, 10), color='black', ls='--', label=r"$p(\rho)$")
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r"$SNR$")
        plt.ylabel(r"$p(\rho)=\frac{3\rho}{4\rho_*^2(1+\rho/(4\rho_*))^5}$")
        plt.legend()
        normal_save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Cleanning_prior_ampl_{team_name}.png")
        plt.savefig(normal_save_path)
        if close:
            plt.close()

        fig = plt.figure(figsize=(15, 8))
        plt.title(r"$p(\rho)$ prior on Amplitude, $\rho_*=10$")
        plt.hist(SNR, bins=100, density=True, color='b', alpha=0.5, label=r'SNR from submission')
        plt.hist(hist_data, bins=100, density=True, color='c', alpha=0.5, label=r'$\rho = \frac{{\cal A}}{2}\sqrt{\frac{T_{obs}(=1{\rm yr})\sin^2\left(\frac{f_0}{f_*}\right)}{S_A(f_0)}}$')
        plt.scatter(SNR[mask_prior], amplitude_prior_values, marker='.', color='b', label=team_name)
        plt.plot(snr, self.amplitude_prior(snr, 10), color='black', ls='--', label=r"$p(\rho)$")
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r"$SNR$")
        plt.ylabel(r"$p(\rho)$")
        plt.yscale('log')
        plt.legend()
        log_save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Cleanning_prior_ampl_{team_name}_log.png")
        plt.savefig(log_save_path)
        if close:
            plt.close()

        fig = plt.figure(figsize=(15, 8))
        plt.title(r"$p(\rho)$ prior on Amplitude, $\rho_*=10$")
        plt.hist(SNR, bins=100, density=True, color='b', alpha=0.5, label=r'SNR from submission')
        plt.hist(hist_data, bins=100, density=True, color='c', alpha=0.5, label=r'$\rho = \frac{{\cal A}}{2}\sqrt{\frac{T_{obs}(=1{\rm yr})\sin^2\left(\frac{f_0}{f_*}\right)}{S_A(f_0)}}$')
        plt.scatter(SNR[mask_prior], amplitude_prior_values, marker='.', color='b', label=team_name)
        plt.plot(snr, self.amplitude_prior(snr, 10), color='black', ls='--', label=r"$p(\rho)$")
        plt.grid(True, which="both", ls="-")
        plt.xlabel(r"$SNR$")
        plt.ylabel(r"$p(\rho)$")
        plt.xscale('log')
        plt.yscale('log')
        plt.legend()
        loglog_save_path = os.path.join(self.src_folder, f"{team_name}_Prior_issue/Cleaning/Cleanning_prior_ampl_{team_name}_loglog.png")
        plt.savefig(loglog_save_path)
        if close:
            plt.close()
                 
