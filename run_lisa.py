#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May 22 16:50:57 2025
@author: dsalabert
"""
import matplotlib
matplotlib.use('Agg')  # Generate figures without displaying them

#import argparse
#import inspect
import logging
import os
import pandas as pd
import sys
import time
import yaml

import numpy as np
from numpy import log10 as l10

from datetime import datetime
#from config.config import config
from GalacticBinaries.Fusion import FusionProcessor
from GalacticBinaries.Fusion_VGB import FusionVGBProcessor
from GalacticBinaries.gbeval import GBEval
from GalacticBinaries.Visualization import Visualizer
from tqdm import tqdm
#from utils.path_utils import get_main_script_path, get_main_script_dir
from utils.logger_utils import LoggerFormatter

"""
# TODO?
# --- Project setup with Python config file ---
project_dir = config.PROJECTDIR
submission_dir = config.SUBMISSION_DIR
product_dir = config.PRODUCT_DIR
submission_constants = config.SUBMISSION_CONSTANTS
list_of_teams = config.TEAMS if config.TEAMS else None
print(project_dir, submission_dir, product_dir, list_of_teams)
"""

# --- Main logic ---
def main(paths_file, config_file):
    #if TEAMS is None:
        #parser = argparse.ArgumentParser()
        #parser.add_argument('--teams', nargs='+', required=True,
        #                    help='List of teams to process')
        #args = parser.parse_args()
        #list_of_teams = args.list_of_teams
    
    # --- Load configuration from YAML ---
    with open(config_file, "r", encoding="utf-8") as file:
        config = yaml.safe_load(file)
    
    # --- Check if required_configuration keys in YAML ---
    required_keys = ["teams", "sources"]
    for key in required_keys:
        if key not in config or config[key] is None:
            raise ValueError(f"Missing required config key: {key}")
    
    # --- Load paths from YAML ---
    with open(paths_file, "r", encoding="utf-8") as file:
        paths = yaml.safe_load(file)

    # --- Check if required_path keys in YAML ---
    required_keys = ["data_dir", "product_dir"]
    for key in required_keys:
        if key not in paths or paths[key] is None:
            raise ValueError(f"Missing required config key: {key}")
 
    # --- Initialization of the different paths ---
    workdir = paths['data_dir']
    productdir = paths['product_dir']
    load_folder = os.path.join(workdir, 'DATA_error_from_posterior')
    
    # --- Config variable for inline or saved png plots (False or True, default True) ---
    png_plots = config['png_plots'] 
    
    # --- Create the output directory for the figures ---
    src_figures = os.path.join(productdir, 'Figures', 'Vizualisation')
    os.makedirs(src_figures, exist_ok=True)    
        
    # --- Initialization of configuration values ---
    teams = config['teams']
    sources = config['sources']
    submission_constants = config.get('submission_constants', {})
    
    # --- Logger infos ---
    logger.info(f'The data_dir is: {config}')
    logger.info(f'The product_dir is: {productdir}')
    logger.info(f'The analyzed submissions/teams are: {teams}')
    logger.info(f'The analyzed sources are: {sources}')
    logger.info(f'The constants values are: {submission_constants}')
    
    # --- Mapping between teams and names of the submissions ---
    mapping = {
        'apc': 'apc-l2it',
        'aei': 'erebor',
        'gee': 'Gee-moo',
        'eth': 'eth',
        'usa': 'msfc-montana'
        }   
    
    # --- Get the reverse mapping ---
    reverse_mapping = {v: k for k, v in mapping.items()}
    
    # --- Analyze of the sources (GB, MHBH, ?) ---
    if 'gb' in sources:
        # --- Logger info ---
        logger.info('Start the analysis of the GB (sources)')
    
        # --- Instantiate Visualizer ---
        visualizer = Visualizer(teams, workdir, load_folder, src_figures)
            
        # --- Classes for GB analysis ---
        combined_config = {**paths, **config}
        fusion = FusionProcessor(combined_config)
        fusion_vgb = FusionVGBProcessor(combined_config)
        
        # --- Load injected and vgb data ---
        injected_reduce_data = visualizer.injected_reduce_data
        injected_data = visualizer.injected_data
        vgb_catalog = visualizer.vgb_catalog
    
        gb_instances = {}
        catalogs = {}
        
        vgb_file = os.path.join(load_folder, 'VGB_full.csv')  
        npz_vgb_file = pd.read_csv(vgb_file)
        catalog_vgb = fusion_vgb._format_catalog_vgb(npz_vgb_file)   
    
        # --- Loop the analysis over the submission teams (teams from config.yaml) ---
        for name_team in teams:
            submission_name = mapping.get(name_team, 'unkown')
            
            # --- Initializing GBEval instances ---
            gb_instances[name_team] = GBEval(submission_name, workdir, version='old')
        
            # --- Load the GB submissions of teams ---
            catalogs[name_team.upper()] = fusion.process_submission(load_folder, gb_instances[name_team], name_team.upper())
        
        # --- Load the GB injection (sangria) ---  
        catalogs['INJ'] = fusion.process_injection(load_folder)
        
        # --- Load catalogue VGB ---
        #vgb_file = os.path.join(load_folder, 'VGB_full.csv')  
        #catalog_vgb = fusion_vgb._format_catalog_vgb(vgb_file)   

        # --- Convert in a list of instances GBEval to be used by visualizer ---  
        GBs = list(gb_instances.values())
    
        # --- Plot comparison histograms between injected and recovered data ---
        ldc_sangria_folder = os.path.join(src_figures, 'LDC_sangria_plots')
        os.makedirs(ldc_sangria_folder, exist_ok=True)
        logger.info(f'plot_comparison_histograms_injection for {teams}')
        visualizer.plot_comparison_histograms_injection(GBs, close=png_plots)

        # --- Plot confidence contours for submissions, injections, and VGB sources ---
        N_sub = range(0, 0) #31)
        contour_folder = os.path.join(src_figures, 'Contours')
        os.makedirs(contour_folder, exist_ok=True)
        logger.info(f'plot_confidence_contours for {teams}')
        for team_name in teams:
            submission_name = mapping.get(team_name, 'unkown')
            for nsub in N_sub:
                logger.info(f'plot_confidence_contours for {submission_name} at Nsub = {nsub}')
                visualizer.plot_confidence_contours(submission_name, nsub, save_path=contour_folder)
        
        # TBD for the VGB
        """
        N_cat = range(0,31)
        contour_injection_folder = f"{src_figures}/Contours_Injection"
        os.makedirs(contour_injection_folder, exist_ok=True)
        for name_team in teams:
            submission_name = mapping.get(name_team, 'unkown')
            src_cat = f"/home/gboileau/Documents/Postdoc/Test_GB_Eval_Maude/Figure/Compared_plots/Mean_FusionL3_Me_Injection/1STD/Without_thresh_{team}_INJ/Data/Fre_Amp_fdo_lat_lon_iot_{team_mapping[team]}_Injection.csv"
            for ncat in N_cat:
                visualizer.plot_confidence_contours_injection(submission_name, ncat, src_cat, contour_save_path)
        """
        
        contour_vgb_folder = os.path.join(src_figures, 'Contours_VGB')
        os.makedirs(contour_vgb_folder, exist_ok=True)
        logger.info(f'plot_confidence_contours_vgb for {teams}')
        for team in teams:
            submission_name = mapping.get(team, 'unkown')
            team = team.upper()
            src_cat = os.path.join(workdir, 'Figures', 'FusionVGB', '5STD', 
                                   f'{team}_VGB', 'Data', f'Fre_Verification_{submission_name}.csv')
            Cat = pd.read_csv(src_cat)
            for ncat in tqdm(range(Cat.shape[0]), desc=f'Processing {team}', unit='entry'):
                visualizer.plot_confidence_contours_vgb(submission_name, ncat, Cat, contour_vgb_folder)
                
        # --- Plot performance metrics: overlap distribution, completeness, and NSigma histograms ---
        logger.info(f'plot_cdf_survival_by_submission for {teams}')
        visualizer.plot_cdf_survival_by_submission(GBs, snr_thresholds=[6, 8, 10], close=png_plots)
        logger.info(f'plot_completeness_vs_snr for {teams}')
        visualizer.plot_completeness_vs_snr(GBs, close=png_plots)
        logger.info(f'plot_nsigma_histograms for {teams}')
        visualizer.plot_nsigma_histograms(GBs, output_folder="NSigma_Histograms", thresh=0.9, close=png_plots)
              
        # --- Prepare physical bounds and constants for all parameters ---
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
                            'power_Upper': 11/3}
                    }
        
        frequencies = np.logspace(-4., l10(.3), 10000)
        
        # --- Compute fdot bounds per team using configured constants ---
        logger.info(f'calculate_fdot_bounds for {teams}')
        fdot_bounds = {}
        for team_name, constants in Cst_fdot.items():
            if team_name.lower() in teams:
                fdot_bounds[team_name] = visualizer.calculate_fdot_bounds(team_name, frequencies, Cst_fdot)
        # TODO: Use constants instead of cst_fdot when calling the def calculate_fdot_bounds
        # TODO: Put Cst_fdot in a config file with all the LISA constants
       
        # --- Plot iota vs amplitude ---
        # TODO: rm output_path = f"{src_figures}/IotavsA.png"
        logger.info(f'plot_iota_vs_amplitude for {teams}')
        visualizer.plot_iota_vs_amplitude(GBs, subdir_name="plots", close=False)
        
        # --- Plot fdot vs frequency (linear-log and symlog scales) ---
        # TODO: rm output_path = f"{src_figures}/Prior_fdotvsf.png"
        linthresh_value = 7.45681722992e-22
        logger.info(f'plot_fdot_vs_frequency for {teams}')
        visualizer.plot_fdot_vs_frequency(GBs, frequencies, fdot_bounds, linthresh_value, subdir_name="plots", Cst_fdot=Cst_fdot, close=False)
        logger.info(f'plot_symlog_fdot_vs_frequency for {teams}')
        visualizer.plot_symlog_fdot_vs_frequency(GBs, frequencies, fdot_bounds, linthresh_value, subdir_name=src_figures, Cst_fdot=Cst_fdot, close=False)
        
        # --- Plot fdot and iota summary views (VGB overlay and subplots) ---
        output_path_vgb = os.path.join(src_figures, 'Prior_fdotvsf_VGB.png')
        logger.info(f'plot_fdot_with_vgb for {teams}')
        visualizer.plot_fdot_with_vgb(frequencies, fdot_bounds, GBs, output_path_vgb, Cst_fdot, close=False)
        output_file = os.path.join(visualizer.src_figures, 'fdot_vs_frequency_subplot.png')
        logger.info(f'plot_fdot_vs_frequencysubplot for {teams}')
        visualizer.plot_fdot_vs_frequencysubplot(GBs, output_file, close=False)
        logger.info(f'plot_iota_vs_amplitudesubplot for {teams}')
        output_file = os.path.join(visualizer.src_figures, 'iota_vs_amplitude_subplot.png')
        visualizer.plot_iota_vs_amplitudesubplot(GBs, output_file, close=False)

        # --- Plot amplitude vs frequency (standard and VGB overlay) ---
        thresholds = {  
            'apc': (7, 1000),
            'usa': (7, 1000),
            'eth': (7, 1000),
            'aei': (5, 1000),
            'gee': (7, 1000)
        }
    
        A_bounds = {}
        for gb in GBs:
            team_name = reverse_mapping.get(gb.team, 'unkown')
            noise = gb.noise(frequencies)
            lower_thresh = thresholds[team_name][0]
            upper_thresh = thresholds[team_name][1]       
            
            lower_val = visualizer.Amp_SNR(lower_thresh, frequencies, noise)
            upper_val = visualizer.Amp_SNR(upper_thresh, frequencies, noise)
         
            A_bounds[team_name.upper()] = {
                'Lowerbound': lower_val,
                'Upperbound': upper_val
            }
            
        A_Lowerbounds = {team: bounds['Lowerbound'] for team, bounds in A_bounds.items()}
        A_Upperbounds = {team: bounds['Upperbound'] for team, bounds in A_bounds.items()}

        output_path_ampl = os.path.join(src_figures, 'Prior_Amplvsf.png')
        logger.info(f'plot_amplitude_vs_frequency for {teams}')
        visualizer.plot_amplitude_vs_frequency(frequencies, A_Lowerbounds, A_Upperbounds, GBs, output_path_ampl, close=False)
        output_path_vgb = os.path.join(src_figures, 'Prior_Amplvsf_VGB.png')
        logger.info(f'plot_amplitude_with_VGB for {teams}')
        visualizer.plot_amplitude_with_VGB(frequencies, A_Lowerbounds, A_Upperbounds, GBs, output_path_vgb, close=False)     

        # --- Plot mass chirp histogram and posterior comparison histogram ---
        MChirp_data = {
            reverse_mapping.get(gb.team, 'unknown').upper(): visualizer.MChirp(gb)
            for gb in GBs
        }
    
        output_path_histogram = os.path.join(src_figures, 'HistMassChirp.png')
        logger.info(f'plot_histogram_mass_chirp for {teams}')
        visualizer.plot_histogram_mass_chirp(MChirp_data, GBs, output_path_histogram, close=False)
        logger.info(f'plot_comparison_histograms for {teams}')
        visualizer.plot_comparison_histograms(GBs, close=False)         

         # --- Create Bokeh source objects and plot SNR vs frequency ---
        sources_inj = visualizer.create_injection_source()  
        sources_GBs = visualizer.construct_individual_sources(GBs)
        bokeh_folder = os.path.join(src_figures, 'Bokeh_Plot')
        os.makedirs(bokeh_folder, exist_ok=True)    
        output_file_path = os.path.join(src_figures, 'Bokeh_Plot', 'SNR_vs_freq.html')
        logger.info(f'plot_snr_vs_frequency (bokeh) for {teams}')
        visualizer.plot_snr_vs_frequency(sources_GBs, output_file_path)
        
        # --- Plot amplitude recoveries (Bokeh visualization) ---
        output_file_path = os.path.join(src_figures, 'Bokeh_Plot', 'Amplitude_Recoveries.html')
        logger.info(f'plot_amplitude_recoveries (bokeh) for {teams}')
        visualizer.plot_amplitude_recoveries(sources_GBs, sources_inj, output_file_path)
        
        # --- Plot fdot-dot vs frequency and fdot ---
        fdoubledot_fname = os.path.join(src_figures, 'fdoubledotvsf.png')
        logger.info(f'plot_fdoubledot_vs_frequency for {teams}')
        visualizer.plot_fdoubledot_vs_frequency(GBs, fdoubledot_fname, close=False)
        fdoubledot_fname = os.path.join(src_figures, 'fdoubledotvsfdot.png')
        logger.info(f'plot_fdoubledot_vs_fdot for {teams}')
        visualizer.plot_fdoubledot_vs_fdot(GBs,fdoubledot_fname, close=False)  

        # --- Plot SNR levels and SNR scatter by team ---
        overlaps = {gb.team: gb.get_max_overlap() for gb in GBs}
        snr_folder = os.path.join(src_figures, 'SNR')
        os.makedirs(snr_folder, exist_ok=True)   
        logger.info(f'plot_snr_levels for {teams}')
        visualizer.plot_snr_levels(GBs, snr_folder, close=False)
        logger.info(f'plot_snr_scatter for {teams}')
        visualizer.plot_snr_scatter(GBs, snr_folder, close=False)
        
        # --- Plot SNR-overlap thresholds and corresponding histograms ---
        snr_overlap_folder = os.path.join(src_figures, 'SNR', 'Overlap_thresh')
        os.makedirs(snr_overlap_folder, exist_ok=True)
        thresh = [0.1, 0.5, 0.75, 0.9, 0.99, 0.999]
        name_thresh = ['0.1', '0.5', '0.75', '0.9', '0.99', '0.999']
        logger.info(f'plot_snr_overlap for {teams}')
        SNR_Overlap = visualizer.plot_snr_overlap(GBs, snr_overlap_folder, thresh, close=False)
        
        snr_hist_folder = os.path.join(src_figures, 'SNR', 'Hist')
        os.makedirs(snr_hist_folder, exist_ok=True)
        logger.info(f'plot_snr_overlap_histograms for {teams}')
        visualizer.plot_snr_overlap_histograms(SNR_Overlap, snr_hist_folder, name_thresh, GBs, close=False)
        
    if 'mbhb' in sources:
        logger.info('Start the analysis of the MBHB (sources)')
        logger.warning('Nothing done yet for the sources MBHB. Come back soon.')
    
    
if __name__ == "__main__":
    logger_lisa = LoggerFormatter()
    logger_lisa.setup_logging()
    logger = logger_lisa.logger
   
    logger.info(f'🚀 Running {__file__}')
    ENV = os.getenv("ENV")
    logger.info(f"🚀 ENV is set to: {ENV}")

    args = sys.argv
    if len(args)!=3:
        logging.error("Two arguments should be provided: paths_filename.yaml and config_filename.yaml")
        sys.exit(1)
        
    tic = time.time()
    now = datetime.now()

    #try:
    main(args[1], args[2])
    #except Exception as e:
    #    logging.error(f"❌ An error occurred: {e}")
    
    toc = time.time()
    logger.info("✅ Script run_lisa.py finished successfully.")
    logger.info(f"Total execution time: {toc - tic:0.4f} seconds")
