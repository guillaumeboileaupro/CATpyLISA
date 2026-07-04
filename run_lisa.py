#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May 22 16:50:57 2025
@author: dsalabert
"""

import argparse
import logging
import os
import time
import yaml
from datetime import datetime
#from config.config import config
#from GalacticBinaries.Fusion_sandbox import FusionProcessor
from GalacticBinaries.Fusion import FusionProcessor
from GalacticBinaries.gbeval import GBEval
from GalacticBinaries.Visualization import Visualizer

from utils.path_utils import get_main_script_path, get_main_script_dir
import inspect

import pdb

"""
# --- Paths ---
BASE_DIR = get_main_script_dir()
CONFIG_FILE = os.path.join(BASE_DIR, "config", "config.yaml")
PATHS_FILES= os.path.join(BASE_DIR, "config", "config.yaml")

LOG_DIR = os.path.join(BASE_DIR, "log")
os.makedirs(LOG_DIR, exist_ok=True)
LOG_FILE = os.path.join(LOG_DIR, "lisaCatpyLisa.log")

# --- Logging ---
for handler in logging.root.handlers[:]:
    logging.root.removeHandler(handler)

logging.basicConfig(
    filename=LOG_FILE,
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S"
)

logging.info(f'🚀 Running {__file__}')
ENV = os.getenv("ENV")
logging.info(f"🚀 ENV is set to: {ENV}")

# --- Config from YAML ---
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
    



PROJECT_ROOT = config.get("project_root")
WORKDIR = config.get("workdir")
TEAMS= config.get("teams")
SUBMISSION_CONSTANTS = config.get("submission_constants", {})
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")
print(f"Project root: {PROJECT_ROOT}")
print(f"Workdir: {WORKDIR}")
print(f"Teams: {TEAMS}")
print(f'Constants: {SUBMISSION_CONSTANTS}')
"""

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


    with open(config_file, "r", encoding="utf-8") as file:
        config = yaml.safe_load(file)

    with open(paths_file, "r", encoding="utf-8") as file:
        paths = yaml.safe_load(file)

    
    pdb.set_trace()

    workdir = paths.get('data_dir')
    productdir = paths.get('product_dir')
    load_folder = os.path.join(workdir, 'DATA_error_from_posterior')
    teams = config.get('teams')
    
    fusion = FusionProcessor(config)
   
    mapping = {
        'apc': 'apc-l2it',
        'aei': 'erebor'
        }   
    
    
    gb_instances = {}
    catalogues = {}
   
    for name_team in teams:
        submission_name = mapping.get(name_team, 'unkown')
        
        ## Initializing GBEval instance
        gb_instances[name_team] = GBEval(submission_name, workdir, version='old')
        
        catalogues[name_team.upper()] = fusion.process_submission(load_folder, gb_instances[name_team], name_team.upper())
        
    catalogues['INJ'] = fusion.process_injection(load_folder)
    
    src_figures = os.path.join(productdir, 'Figures', 'Vizualisation')
    os.makedirs(src_figures, exist_ok=True)    
    
    
    ### Instantiate Visualizer
    visualizer = Visualizer(workdir, load_folder, src_figures)

    print("Loading injected and vgb data...")
    injected_reduce_data = visualizer.injected_reduce_data
    injected_data = visualizer.injected_data
    vgb_catalog = visualizer.vgb_catalog
    breakpoint()
    visualizer.plot_comparison_histograms_injection(gb_instance, close=False)
    
    
    
    breakpoint()
        
    
    #fp = FusionProcessor(config)
    #fp.run()
    
    print("Teams:", TEAMS)
    breakpoint()

if __name__ == "__main__":
    
    import sys
    
    args=sys.argv

    if len(args)!=3:
        login.fatal("two arguments should provided: paths_filename.yaml and config_filename.yaml")

    tic = time.time()
    now = datetime.now()

    #try:
    main(args[1], args[2])
    #except Exception as e:
    #    logging.error(f"An error occurred: {e}")
    breakpoint()
    
    toc = time.time()
    logging.info(f"Total execution time: {toc - tic:0.4f} seconds")
    logging.info("✅ Script finished successfully.\n")
