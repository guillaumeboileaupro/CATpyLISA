from Visualization import Visualizer
from gbeval import GBEval
import numpy as np
from numpy import log10 as l10
import os
from numpy import pi
import yaml
from catpylisa.config import load_config
from catpylisa.scientific_config import parse_bool, parse_lines, workflow_overrides
import sys
import pandas as pd
from tqdm import tqdm

APP_CONFIG = load_config()
WORKDIR = str(APP_CONFIG.workdir)
PROJECT_ROOT = str(APP_CONFIG.project_root)
print(f"Project root: {PROJECT_ROOT}")
print(f"Workdir: {WORKDIR}")

team_mapping = {"APC": "apc-l2it",
                "USA": "msfc-montana",
                "ETH": "eth",
                "AEI": "erebor",
                "GEE": "Gee-moo"}

if __name__ == "__main__":
    overrides = workflow_overrides("gb-visualization")

    workdir = WORKDIR
    src_data = f"{workdir}/DATA_error_from_posterior"
    src_figures = f"{workdir}/Figures/Vizualisation"
    if not os.path.exists(src_figures):
        os.makedirs(src_figures)    
    
    print("Initializing Visualizer...")
    visualizer = Visualizer(workdir, src_data, src_figures)

    print("Loading injected and vgb data...")
    injected_reduce_data = visualizer.injected_reduce_data
    injected_data = visualizer.injected_data
    vgb_catalog = visualizer.vgb_catalog

    print("Initializing GBEval instances...")
    submitted_noise = parse_bool(overrides.get("submitted_noise"), True)
    requested_teams = parse_lines((overrides.get("active_teams") or "").replace(",", "\n")) or ["APC", "USA", "ETH", "AEI"]
    gb_lookup = {
        "APC": GBEval('apc-l2it', workdir, submitted_noise=submitted_noise),
        "USA": GBEval('msfc-montana', workdir, submitted_noise=submitted_noise),
        "ETH": GBEval('eth', workdir, submitted_noise=submitted_noise),
        "AEI": GBEval('erebor', workdir, submitted_noise=submitted_noise),
        "GEE": GBEval('Gee-moo', workdir, submitted_noise=submitted_noise),
    }

    GBs = [gb_lookup[team] for team in requested_teams if team in gb_lookup]
    #visualizer.plot_comparison_histograms_injection(GBs, close=True)
    #short_team_name = ['USA']#['APC', 'USA', 'ETH', 'AEI', 'GEE']
    """
    N_sub = range(0,31)
    contour_save_path = f"{src_figures}/Contours"
    teams = ['apc-l2it', 'msfc-montana', 'eth', 'erebor', 'Gee-moo']
    #team_name = "apc-l2it"
    for team_name in teams:
        for nsub in N_sub:
            visualizer.plot_confidence_contours(team_name, nsub, save_path=contour_save_path)
    
    
    N_cat = range(0,31)
    contour_save_path = f"{src_figures}/Contours_Injection"
    for team in short_team_name:
        src_cat = f"/home/gboileau/Documents/Postdoc/Test_GB_Eval_Maude/Figure/Compared_plots/Mean_FusionL3_Me_Injection/1STD/Without_thresh_{team}_INJ/Data/Fre_Amp_fdo_lat_lon_iot_{team_mapping[team]}_Injection.csv"
        for ncat in N_cat:
            visualizer.plot_confidence_contours_injection(team_mapping[team], ncat, src_cat, contour_save_path)

    contour_save_path = f"{src_figures}/Contours_VGB"
    for team in short_team_name:
        src_cat = f"{workdir}/Figures/FusionVGB/5STD/{team}_VGB/Data/Fre_Verification_{team_mapping[team]}.csv"
        Cat = pd.read_csv(src_cat)
        for ncat in tqdm(range(Cat.shape[0]), desc=f"Processing {team}", unit="entry"):
            visualizer.plot_confidence_contours_vgb(team_mapping[team], ncat, Cat, contour_save_path)
    """ 

    #visualizer.plot_cdf_survival_by_submission(GBs, snr_thresholds=[6, 8, 10])
    if parse_bool(overrides.get("run_completeness"), True):
        visualizer.plot_completeness_vs_snr(
            GBs,
            close=parse_bool(overrides.get("plot_completeness_close"), False),
        )
    #visualizer.plot_nsigma_histograms(GBs, output_folder="NSigma_Histograms", thresh=0.9, close=True)


    sys.exit()
       
    print("Testing team colors:")
    teams = ['apc-l2it', 'msfc-montana', 'eth', 'erebor', 'Gee-moo', 'unknown']
    for team in teams:
        print(f"Team: {team}, Color: {visualizer.colorsub(team)}")

    MChirp_data = {'APC': visualizer.MChirp(gb_apc),
                   'USA': visualizer.MChirp(gb_usa),
                   'ETH': visualizer.MChirp(gb_eth),
                   'AEI': visualizer.MChirp(gb_aei),
                   'GEE': visualizer.MChirp(gb_gee)}

    Cst_fdot = {'APC': {'C_fdot_Lower': 1.25e-6,
                        'C_fdot_Upper': 1e-5,
                        'power_Lower': 15/3,
                        'power_Upper': 11/3},
                'USA': {'C_fdot_Lower': -5e-6,
                        'C_fdot_Upper': 1e-6,
                        'power_Lower': 13/3,
                        'power_Upper': 11/3},
                'ETH': {'C_fdot_Lower': -5e-6,
                        'C_fdot_Upper': 0.82e-6,
                        'power_Lower': 13/3,
                        'power_Upper': 11/3},
                'AEI': {'C_fdot_Lower': -5e-6,
                        'C_fdot_Upper': 1e-6,
                        'power_Lower': 13/3,
                        'power_Upper': 11/3},
                'GEE': {'C_fdot_Lower': 1.25e-6,
                        'C_fdot_Upper': 1e-5,
                        'power_Lower': 15/3,
                        'power_Upper': 11/3}}

    frequencies = np.logspace(-4., l10(.3), 10000)
    
    A_bounds = {'APC': {'Lowerbound': visualizer.Amp_SNR(7, frequencies, gb_apc.noise(frequencies)),
                        'Upperbound': visualizer.Amp_SNR(1000, frequencies, gb_apc.noise(frequencies))},
                'USA': {'Lowerbound': visualizer.Amp_SNR(7, frequencies, gb_usa.noise(frequencies)),
                        'Upperbound': visualizer.Amp_SNR(1000, frequencies, gb_usa.noise(frequencies))},
                'ETH': {'Lowerbound': visualizer.Amp_SNR(7, frequencies, gb_eth.noise(frequencies)),
                        'Upperbound': visualizer.Amp_SNR(1000, frequencies, gb_eth.noise(frequencies))},
                'AEI': {'Lowerbound': visualizer.Amp_SNR(5, frequencies, gb_aei.noise(frequencies)),
                        'Upperbound': visualizer.Amp_SNR(1000, frequencies, gb_aei.noise(frequencies))},
                'GEE': {'Lowerbound': visualizer.Amp_SNR(7, frequencies, gb_gee.noise(frequencies)),
                        'Upperbound': visualizer.Amp_SNR(1000, frequencies, gb_gee.noise(frequencies))}}

    A_Lowerbounds={'APC': A_bounds['APC']['Lowerbound'],
                   'USA': A_bounds['USA']['Lowerbound'],
                   'ETH': A_bounds['ETH']['Lowerbound'],
                   'AEI': A_bounds['AEI']['Lowerbound'],
                   'GEE': A_bounds['GEE']['Lowerbound']}

    A_Upperbounds={'APC': A_bounds['APC']['Upperbound'],
                   'USA': A_bounds['USA']['Upperbound'],
                   'ETH': A_bounds['ETH']['Upperbound'],
                   'AEI': A_bounds['AEI']['Upperbound'],
                   'GEE': A_bounds['GEE']['Upperbound']}

    beta_bounds = {'APC': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies},
                   'USA': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies},
                   'ETH': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies},
                   'AEI': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies},
                   'GEE': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies}}

    beta_Lowerbounds={'APC': beta_bounds['APC']['Lowerbound'],
                      'USA': beta_bounds['USA']['Lowerbound'],
                      'ETH': beta_bounds['ETH']['Lowerbound'],
                      'AEI': beta_bounds['AEI']['Lowerbound'],
                      'GEE': beta_bounds['GEE']['Lowerbound']}

    beta_Upperbounds={'APC': beta_bounds['APC']['Upperbound'],
                      'USA': beta_bounds['USA']['Upperbound'],
                      'ETH': beta_bounds['ETH']['Upperbound'],
                      'AEI': beta_bounds['AEI']['Upperbound'],
                      'GEE': beta_bounds['GEE']['Upperbound']}

    lambda_bounds = {'APC': {'Lowerbound': -pi + 0*frequencies,
                             'Upperbound': pi + 0*frequencies,
                             'Lowerbound2': -pi/2 + 0*frequencies,
                             'Upperbound2': pi/2 + 0*frequencies},
                     'USA': {'Lowerbound': -pi + 0*frequencies,
                             'Upperbound': pi + 0*frequencies,
                             'Lowerbound2': -pi/2 + 0*frequencies,
                             'Upperbound2': pi/2 + 0*frequencies},
                     'ETH': {'Lowerbound': -pi + 0*frequencies,
                             'Upperbound': pi + 0*frequencies,
                             'Lowerbound2': -pi/2 + 0*frequencies,
                             'Upperbound2': pi/2 + 0*frequencies},
                     'AEI': {'Lowerbound': -pi + 0*frequencies,
                             'Upperbound': pi + 0*frequencies,
                             'Lowerbound2': -pi/2 + 0*frequencies,
                             'Upperbound2': pi/2 + 0*frequencies},
                     'GEE': {'Lowerbound': -pi + 0*frequencies,
                             'Upperbound': pi + 0*frequencies,
                             'Lowerbound2': -pi/2 + 0*frequencies,
                             'Upperbound2': pi/2 + 0*frequencies}}

    lambda_Lowerbounds={'APC': lambda_bounds['APC']['Lowerbound'],
                        'USA': lambda_bounds['USA']['Lowerbound'],
                        'ETH': lambda_bounds['ETH']['Lowerbound'],
                        'AEI': lambda_bounds['AEI']['Lowerbound'],
                        'GEE': lambda_bounds['GEE']['Lowerbound']}

    lambda_Upperbounds={'APC': lambda_bounds['APC']['Upperbound'],
                        'USA': lambda_bounds['USA']['Upperbound'],
                        'ETH': lambda_bounds['ETH']['Upperbound'],
                        'AEI': lambda_bounds['AEI']['Upperbound'],
                        'GEE': lambda_bounds['GEE']['Upperbound']}

    lambda_Lowerbounds2={'APC': lambda_bounds['APC']['Lowerbound2'],
                         'USA': lambda_bounds['USA']['Lowerbound2'],
                         'ETH': lambda_bounds['ETH']['Lowerbound2'],
                         'AEI': lambda_bounds['AEI']['Lowerbound2'],
                         'GEE': lambda_bounds['GEE']['Lowerbound2']}

    lambda_Upperbounds2={'APC': lambda_bounds['APC']['Upperbound2'],
                         'USA': lambda_bounds['USA']['Upperbound2'],
                         'ETH': lambda_bounds['ETH']['Upperbound2'],
                         'AEI': lambda_bounds['AEI']['Upperbound2'],
                         'GEE': lambda_bounds['GEE']['Upperbound2']}

    psi_bounds = {'APC': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': pi + 0*frequencies},
                  'USA': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': pi + 0*frequencies},
                  'ETH': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': pi + 0*frequencies},
                  'AEI': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': pi + 0*frequencies},
                  'GEE': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': pi + 0*frequencies}}

    psi_Lowerbounds={'APC': psi_bounds['APC']['Lowerbound'],
                     'USA': psi_bounds['USA']['Lowerbound'],
                     'ETH': psi_bounds['ETH']['Lowerbound'],
                     'AEI': psi_bounds['AEI']['Lowerbound'],
                     'GEE': psi_bounds['GEE']['Lowerbound']}

    psi_Upperbounds={'APC': psi_bounds['APC']['Upperbound'],
                     'USA': psi_bounds['USA']['Upperbound'],
                     'ETH': psi_bounds['ETH']['Upperbound'],
                     'AEI': psi_bounds['AEI']['Upperbound'],
                     'GEE': psi_bounds['GEE']['Upperbound']}

    phi_bounds = {'APC': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': 2*pi + 0*frequencies},
                  'USA': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': 2*pi + 0*frequencies},
                  'ETH': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': 2*pi + 0*frequencies},
                  'AEI': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': 2*pi + 0*frequencies},
                  'GEE': {'Lowerbound': 0 + 0*frequencies,
                          'Upperbound': 2*pi + 0*frequencies}}

    phi_Lowerbounds={'APC': phi_bounds['APC']['Lowerbound'],
                     'USA': phi_bounds['USA']['Lowerbound'],
                     'ETH': phi_bounds['ETH']['Lowerbound'],
                     'AEI': phi_bounds['AEI']['Lowerbound'],
                     'GEE': phi_bounds['GEE']['Lowerbound']}

    phi_Upperbounds={'APC': phi_bounds['APC']['Upperbound'],
                     'USA': phi_bounds['USA']['Upperbound'],
                     'ETH': phi_bounds['ETH']['Upperbound'],
                     'AEI': phi_bounds['AEI']['Upperbound'],
                     'GEE': phi_bounds['GEE']['Upperbound']}

    iota_bounds = {'APC': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies},
                   'USA': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies},
                   'ETH': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies},
                   'AEI': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies},
                   'GEE': {'Lowerbound': -1 + 0*frequencies,
                           'Upperbound': 1 + 0*frequencies}}

    iota_Lowerbounds={'APC': iota_bounds['APC']['Lowerbound'],
                      'USA': iota_bounds['USA']['Lowerbound'],
                      'ETH': iota_bounds['ETH']['Lowerbound'],
                      'AEI': iota_bounds['AEI']['Lowerbound'],
                      'GEE': iota_bounds['GEE']['Lowerbound']}

    iota_Upperbounds={'APC': iota_bounds['APC']['Upperbound'],
                      'USA': iota_bounds['USA']['Upperbound'],
                      'ETH': iota_bounds['ETH']['Upperbound'],
                      'AEI': iota_bounds['AEI']['Upperbound'],
                      'GEE': iota_bounds['GEE']['Upperbound']}    

    linthresh_value = 7.45681722992e-22
    print("Calculating fdot bounds for each team...")
    fdot_bounds = {}
    for team_name, constants in Cst_fdot.items():
        fdot_bounds[team_name] = visualizer.calculate_fdot_bounds(team_name, frequencies, Cst_fdot)
    
    output_path = f"{src_figures}/IotavsA.png"
    visualizer.plot_iota_vs_amplitude(GBs, subdir_name="plots", close=True)
    
    output_path = f"{src_figures}/Prior_fdotvsf.png"
    visualizer.plot_fdot_vs_frequency(GBs, frequencies, fdot_bounds, linthresh_value, subdir_name="plots", Cst_fdot=Cst_fdot, close=True)
    visualizer.plot_symlog_fdot_vs_frequency(GBs, frequencies, fdot_bounds, linthresh_value, subdir_name=src_figures, Cst_fdot=Cst_fdot, close=True)
    
    output_path_vgb = f"{src_figures}/Prior_fdotvsf_VGB.png"
    visualizer.plot_fdot_with_vgb(frequencies, fdot_bounds, GBs, output_path_vgb, Cst_fdot, close=True)
    output_file = os.path.join(visualizer.src_figures, "fdot_vs_frequency_subplot.png")
    visualizer.plot_fdot_vs_frequencysubplot(GBs, output_file, close=True)
    output_file = os.path.join(visualizer.src_figures, "iota_vs_amplitude_subplot.png")
    visualizer.plot_iota_vs_amplitudesubplot(GBs, output_file, close=True)
    
    output_path_ampl = f"{src_figures}/Prior_Amplvsf.png"
    visualizer.plot_amplitude_vs_frequency(frequencies, A_Lowerbounds, A_Upperbounds, GBs, output_path_ampl, close=True)
    output_path_vgb = f"{src_figures}/Prior_Amplvsf_VGB.png"
    visualizer.plot_amplitude_with_VGB(frequencies, A_Lowerbounds, A_Upperbounds, GBs, output_path_vgb, close=True)     
    
    output_path_ampl = f"{src_figures}/Prior_sinbetavsf.png"
    visualizer.plot_beta_vs_frequency(frequencies, beta_Lowerbounds, beta_Upperbounds, GBs, output_path_ampl, close=True)
    output_path_vgb = f"{src_figures}/Prior_sinbetavsf_VGB.png"
    visualizer.plot_beta_with_VGB(frequencies, beta_Lowerbounds, beta_Upperbounds, GBs, output_path_vgb, close=True)  
    
    output_path_ampl = f"{src_figures}/Prior_lambdavsf.png"
    visualizer.plot_lambda_vs_frequency(frequencies, lambda_Lowerbounds, lambda_Upperbounds, lambda_Lowerbounds2, lambda_Upperbounds2, GBs, output_path_ampl, close=True)
    output_path_vgb = f"{src_figures}/Prior_lambdavsf_VGB.png"
    visualizer.plot_lambda_with_VGB(frequencies, lambda_Lowerbounds, lambda_Upperbounds, GBs, output_path_vgb, close=True)       

    output_path_ampl = f"{src_figures}/Prior_cosiotavsf.png"
    visualizer.plot_iota_vs_frequency(frequencies, iota_Lowerbounds, iota_Upperbounds, GBs, output_path_ampl, close=True)
    output_path_vgb = f"{src_figures}/Prior_cosiotavsf_VGB.png"
    visualizer.plot_iota_with_VGB(frequencies, iota_Lowerbounds, iota_Upperbounds, GBs, output_path_vgb, close=True)     
       
    output_path_ampl = f"{src_figures}/Prior_psivsf.png"
    visualizer.plot_psi_vs_frequency(frequencies, psi_Lowerbounds, psi_Upperbounds, GBs, output_path_ampl, close=True)
    output_path_vgb = f"{src_figures}/Prior_psivsf_VGB.png"
    visualizer.plot_psi_with_VGB(frequencies, psi_Lowerbounds, psi_Upperbounds, GBs, output_path_vgb, close=True) 
    
    output_path_ampl = f"{src_figures}/Prior_phivsf.png"
    visualizer.plot_phi_vs_frequency(frequencies, phi_Lowerbounds, phi_Upperbounds, GBs, output_path_ampl, close=True)
    output_path_vgb = f"{src_figures}/Prior_phivsf_VGB.png"
    visualizer.plot_phi_with_VGB(frequencies, phi_Lowerbounds, phi_Upperbounds, GBs, output_path_vgb, close=True)     

    output_path_histogram = f"{src_figures}/HistMassChirp.png"
    visualizer.plot_histogram_mass_chirp(MChirp_data, GBs, output_path_histogram, close=True)
    visualizer.plot_comparison_histograms(GBs, close=True)          
 
    sources_inj = visualizer.create_injection_source()  
    sources_GBs = visualizer.construct_individual_sources(GBs)
    #print('sources_GBs:',sources_GBs)
    if not os.path.exists(f"{src_figures}/Bokeh_Plot"):
        os.makedirs(f"{src_figures}/Bokeh_Plot")    
    output_file_path = f"{src_figures}/Bokeh_Plot/SNR_vs_freq.html"
    visualizer.plot_snr_vs_frequency(sources_GBs, output_file_path)
    
    output_file_path = f"{src_figures}/Bokeh_Plot/Amplitude_Recoveries.html"
    visualizer.plot_amplitude_recoveries(sources_GBs, sources_inj, output_file_path)
    
    output_file_path = f"{src_figures}/fdoubledotvsf.png"
    visualizer.plot_fdoubledot_vs_frequency(GBs, output_file_path, close=True)
    output_file_path = f"{src_figures}/fdoubledotvsfdot.png"
    visualizer.plot_fdoubledot_vs_fdot(GBs, output_file_path, close=True)        

    
    overlaps = {gb.team: gb.get_max_overlap() for gb in GBs}
    output_folder = f"{src_figures}/SNR/"
    if not os.path.exists(f"{src_figures}/SNR"):
        os.makedirs(f"{src_figures}/SNR")   
    visualizer.plot_snr_levels(GBs, output_folder, close=True)
    visualizer.plot_snr_scatter(GBs, output_folder, close=True)    

    output_folder = f"{src_figures}/SNR/Overlap_thresh/"
    if not os.path.exists(output_folder): os.makedirs(output_folder)
    thresh = [0.1, 0.5, 0.75, 0.9, 0.99, 0.999]
    name_thresh = ['0.1', '0.5', '0.75', '0.9', '0.99', '0.999']
    SNR_Overlap = visualizer.plot_snr_overlap(GBs, output_folder, thresh, close=True)
    output_folder = f"{src_figures}/SNR/Hist"
    if not os.path.exists(output_folder): os.makedirs(output_folder)
    visualizer.plot_snr_overlap_histograms(SNR_Overlap, output_folder, name_thresh, GBs, close=True)



        
        
