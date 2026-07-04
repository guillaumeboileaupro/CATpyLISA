import os
from gbeval import GBEval
from Prior import Prior

if __name__ == "__main__":
    """
    Main script showing usage of Prior for multiple GBEval teams.
    """
    workdir = "/home/gboileau/Documents/Postdoc/Data"
    src_folder = f"{workdir}/Figures/Prior"
    
    if not os.path.exists(src_folder):
        os.makedirs(src_folder)
    
    pr = Prior(workdir, src_folder)

    """
    pr.update_constants({
                            "Tobs": 86400, 
                            "A": 1e-44    
                        })
    """                    
    gb_submissions = {
        "apc-l2it": GBEval('apc-l2it', workdir),
        "eth": GBEval('eth', workdir),
        "msfc-montana": GBEval('msfc-montana', workdir),
        "erebor": GBEval('erebor', workdir),
        "Gee-moo": GBEval('Gee-moo', workdir),
    }
      
    gb_submissions = {
        "apc-l2it": GBEval('apc-l2it', workdir),
        "eth": GBEval('eth', workdir),
        "msfc-montana": GBEval('msfc-montana', workdir),
        "erebor": GBEval('erebor', workdir),
        "Gee-moo": GBEval('Gee-moo', workdir)
    }

    submission_constants = {
        "apc-l2it": {"C_fdot_Lower": 1e-5, "C_fdot_Upper": 1.25e-6, "snr_threshold": 7, "fdot_slope_lower": 15 / 3, "fdot_slope_upper": 11 / 3},
        "eth": {"C_fdot_Lower": -5e-6, "C_fdot_Upper": 0.82e-6, "snr_threshold": 7, "fdot_slope_lower": 13 / 3, "fdot_slope_upper": 11 / 3},
        "Gee-moo": {"C_fdot_Lower": 1e-5, "C_fdot_Upper": 1.25e-6, "snr_threshold": 7, "fdot_slope_lower": 13 / 3, "fdot_slope_upper": 11 / 3},
        "msfc-montana": {"C_fdot_Lower": -5e-6, "C_fdot_Upper": 1.0e-6, "snr_threshold": 7, "fdot_slope_lower": 13 / 3, "fdot_slope_upper": 11 / 3},
        "erebor": {"C_fdot_Lower": 1.2e-5, "C_fdot_Upper": 1.35e-6, "snr_threshold": 7, "fdot_slope_lower": 15 / 3, "fdot_slope_upper": 11 / 3}
    }

    results_by_team = {}
    for team_name, gb in gb_submissions.items():
        freq = gb.sub_cat["Frequency"]
        freq_derivative = gb.sub_cat["FrequencyDerivative"]
        amplitude = gb.sub_cat["Amplitude"]
        inclination = gb.sub_cat["Inclination"]
        ecliptic_latitude = gb.sub_cat["EclipticLatitude"]
        intrinsic_snr = gb.sub_cat["IntrinsicSNR"] if team_name == "eth" else None
        team_constants = submission_constants[team_name]

        fdoubledot_and_noise = pr.calculate_fdoubledot_and_noise(freq, freq_derivative, gb)

        snr_and_hc = pr.calculate_snr_and_hc(
            amplitude,
            ecliptic_latitude,
            inclination,
            freq,
            fdoubledot_and_noise["noise_spectrum"],
        )

        observability = pr.evaluate_observability(gb, snr_threshold=team_constants["snr_threshold"])

        prior_bounds_fdot = pr.check_prior_fdot_bounds(
            freq, freq_derivative, team_constants
        )

        prior_bounds_amplitude = pr.check_amplitude_and_parameter_bounds(
            freq, amplitude, inclination, gb, team_constants
        )
        
        missing = gb.get_missing(thresh=0.1)
        partial_detection = gb.get_partial_detection(thresh=0.9, injection=True)
        true_detection = gb.get_true_detection(injection=True)

        results_by_team[team_name] = {
            "fdoubledot_and_noise": fdoubledot_and_noise,
            "snr_and_hc": snr_and_hc,
            "observability": observability,
            "prior_bounds_fdot": prior_bounds_fdot,
            "prior_bounds_amplitude": prior_bounds_amplitude,
            "intrinsic_snr": intrinsic_snr
        }
        
        pr.generate_plots(gb, team_name, results_by_team[team_name], close=True)
        pr.generate_fdot_vs_frequency_plot(gb, team_name, results_by_team[team_name], close=True)
        pr.generate_fdot_overview_plot(gb, team_name, results_by_team[team_name], missing, partial_detection, true_detection, close=True)
        pr.generate_fdot_vs_f_plot(gb, team_name, results_by_team[team_name], close=True)
        pr.generate_amplitude_vs_frequency_plot(gb, team_name, results_by_team[team_name], f_lim_p=0.023, close=True)
        pr.generate_amplitude_cleaned_vs_frequency_plot(gb, team_name, results_by_team[team_name], close=True)
        pr.generate_sinbeta_vs_frequency_plot(gb, team_name, results_by_team[team_name], close=True)
        pr.generate_lambda_vs_frequency_plot(gb, team_name, results_by_team[team_name], close=True)
        pr.generate_cosiota_vs_frequency_plot(gb, team_name, results_by_team[team_name], close=True)
        pr.generate_psi_vs_frequency_plot(gb, team_name, results_by_team[team_name], close=True)
        pr.generate_snr_vs_frequency_plot(gb, team_name, results_by_team[team_name], missing, partial_detection, true_detection, close=True)
        pr.generate_snr_amplitude_prior_subplot(gb_submissions, results_by_team, close=True)
        pr.generate_amplitude_prior_plots(gb, team_name, results_by_team[team_name], close=True)






        print(f"Processed {team_name}: {results_by_team[team_name]}")
