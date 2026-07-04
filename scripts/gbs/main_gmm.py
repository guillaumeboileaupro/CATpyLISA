from  catpylisa.gbs.gbeval import GBEval
from  catpylisa.gbs.GMM import GMManalyse
import pandas as pd
import os
import h5py
import yaml 
import numpy as np

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")
    
team_mapping = {"APC": "apc-l2it",
                "USA": "msfc-montana",
                "ETH": "eth",
                "AEI": "erebor",
                "GEE": "Gee-moo"}
                
team_swapping = {"apc-l2it":"APC",
                 "msfc-montana":"USA",
                 "eth":"ETH",
                 "erebor":"AEI",
                 "Gee-moo": "GEE"}
def main():
    """
    Main function to initialize data and load submissions.
    """
    workdir = WORKDIR
    load_data_folder = workdir + "/DATA_error_from_posterior/"
    strGMM_base = workdir + "/Figures/"
    strGMM_savepng = strGMM_base + 'GMM/'
    
    gb_apc = GBEval('apc-l2it', workdir, submitted_noise=True)
    dfAPC = pd.read_csv(load_data_folder + 'APC_full.csv')
    """
    gb_usa = GBEval('msfc-montana', workdir, submitted_noise=True)
    dfUSA = pd.read_csv(load_data_folder + 'USA_full.csv')

    gb_eth = GBEval('eth', workdir, submitted_noise=True)
    dfETH = pd.read_csv(load_data_folder + 'ETH_full.csv')

    gb_aei = GBEval('erebor', workdir, submitted_noise=True)
    dfAEI = pd.read_csv(load_data_folder + 'AEI_full.csv')

    gb_gee = GBEval('Gee-moo', workdir, submitted_noise=True)
    dfGEE = pd.read_csv(load_data_folder + 'GEE_full.csv')

    submission = os.path.join(gb_aei.teamdir, "team_erebor_LDC_submission_Sangria.h5")
    with h5py.File(submission, 'r') as f:
        samples_group = f['dgb']['samples']
        df = pd.DataFrame(samples_group[:])
    """
    data = {"APC": (gb_apc, dfAPC),
            #"USA": (gb_usa, dfUSA),
            #"ETH": (gb_eth, dfETH),
            #"AEI": (gb_aei, dfAEI, df),
            #"GEE": (gb_gee, dfGEE)
            
            }

    teams = {"APC": 'b',
             "USA": 'r',
             "ETH": 'g',
             "AEI": 'orange',
             "GEE": 'purple'}
    
    gmm_analyser = GMManalyse(workdir, strGMM_base, load_data_folder, None)
    
    current_name_onoff = gmm_analyser.get_Name_OnOFF()
    print("Initial Name_OnOFF:", current_name_onoff)

    gmm_analyser.set_Name_OnOFF([1, 0, 1, 0, 1, 0, 1, 0])

    updated_name_onoff = gmm_analyser.get_Name_OnOFF()
    print("Updated Name_OnOFF:", updated_name_onoff)
    
    gmm_analyser.reset_Name_OnOFF()
    print("Reset Name_OnOFF:", gmm_analyser.get_Name_OnOFF()) 
    
    max_n_gmm = 20
    ShortStringParams = [r'f', r'${\cal A}$', r'$\dot{f}$', r'$\lambda$', r'$\beta$', r'$\iota$', r'$\phi_0$', r'$\Psi$']
    
    gmm_analyser.N_GMM = {team: np.ones((len(content[0].sub_cat), 8)) for team, content in data.items()}
    gmm_analyser.set_submission_onoff("APC", 1)
    gmm_analyser.set_Name_OnOFF([0, 0, 0, 0, 0, 1, 1, 1])

    
    gmm_analyser.process_all_submissions(data, max_n_gmm)
    
    N_GMM, Hist_N_GMM = gmm_analyser.compute_n_gmm_and_hist(data)
    print("N_GMM matrices and histograms computed for all teams.")


    TAB_APC = gmm_analyser.compute_tabular_distribution(N_GMM["APC"], max_n_gmm)
    #TAB_USA = gmm_analyser.compute_tabular_distribution(N_GMM["USA"], max_n_gmm)
    #TAB_ETH = gmm_analyser.compute_tabular_distribution(N_GMM["ETH"], max_n_gmm)
    #TAB_AEI = gmm_analyser.compute_tabular_distribution(N_GMM["AEI"], max_n_gmm)
    #TAB_GEE = gmm_analyser.compute_tabular_distribution(N_GMM["GEE"], max_n_gmm)
    
    print("Tabular distributions computed for all teams.")
    
    gmm_analyser.plot_gmm_histogram(Hist_N_GMM, ShortStringParams, teams, os.path.join(strGMM_savepng, "GMM_stats_combined.png"), max_n_gmm=max_n_gmm)
    gmm_analyser.plot_gmm_histogram(Hist_N_GMM, ShortStringParams, teams, os.path.join(strGMM_savepng, "GMM_stats_combined_log.png"), max_n_gmm=max_n_gmm, log_scale=True)
    
    gmm_analyser.plot_density_histogram(Hist_N_GMM, N_GMM, ShortStringParams, teams, os.path.join(strGMM_savepng, "GMM_density_combined.png"), max_n_gmm=max_n_gmm)
    gmm_analyser.plot_density_histogram(Hist_N_GMM, N_GMM, ShortStringParams, teams, os.path.join(strGMM_savepng, "GMM_density_combined_log.png"), max_n_gmm=max_n_gmm, log_scale=True)


    for team, color in teams.items():
        gmm_analyser.plot_single_team_histogram(Hist_N_GMM[team], ShortStringParams, team, color, os.path.join(strGMM_savepng, f"GMM_stats_{team}.png"), max_n_gmm=max_n_gmm)
        gmm_analyser.plot_single_team_histogram(Hist_N_GMM[team], ShortStringParams, team, color, os.path.join(strGMM_savepng, f"GMM_stats_{team}_log.png"), max_n_gmm=max_n_gmm, log_scale=True)
        gmm_analyser.plot_density_single_team_histogram(Hist_N_GMM[team], N_GMM[team], ShortStringParams, team, color, os.path.join(strGMM_savepng, f"GMM_density_{team}.png"), max_n_gmm=max_n_gmm)
        gmm_analyser.plot_density_single_team_histogram(Hist_N_GMM[team], N_GMM[team], ShortStringParams, team, color, os.path.join(strGMM_savepng, f"GMM_density_{team}_log.png"), max_n_gmm=max_n_gmm, log_scale=True)


    teams = {"APC": ('b', "GMM_stats_APC_20.png", "GMM_stats_APC_20log.png"),
             #"USA": ('r', "GMM_stats_USA_20.png", "GMM_stats_USA_20log.png"),
             #"ETH": ('g', "GMM_stats_ETH_20.png", "GMM_stats_ETH_20log.png"),
             #"AEI": ('orange', "GMM_stats_AEI_20.png", "GMM_stats_AEI_20log.png"),
             #"GEE": ('purple', "GMM_stats_GEE_20.png", "GMM_stats_GEE_20log.png")
             }
    
    for team, (color, linear_path, log_path) in teams.items():
        gmm_analyser.plot_team_histogram(Hist_N_GMM[team], ShortStringParams, team, color, os.path.join(strGMM_savepng, linear_path), max_n_gmm=max_n_gmm)
        gmm_analyser.plot_team_histogram(Hist_N_GMM[team], ShortStringParams, team, color, os.path.join(strGMM_savepng, log_path), max_n_gmm=max_n_gmm, log_scale=True)

    teams = {"APC": ('b', "GMM_stats_APC_Density_20.png", "GMM_stats_APC_Density_20log.png"),
             #"USA": ('r', "GMM_stats_USA_Density_20.png", "GMM_stats_USA_Density_20log.png"),
             #"ETH": ('g', "GMM_stats_ETH_Density_20.png", "GMM_stats_ETH_Density_20log.png"),
             #"AEI": ('orange', "GMM_stats_AEI_Density_20.png", "GMM_stats_AEI_Density_20log.png"),
             #"GEE": ('purple', "GMM_stats_GEE_Density_20.png", "GMM_stats_GEE_Density_20log.png")
             }

    for team, (color, linear_path, log_path) in teams.items():
        gmm_analyser.plot_team_histogram_density(Hist_N_GMM[team], N_GMM[team], ShortStringParams, team, color, os.path.join(strGMM_savepng, linear_path), max_n_gmm=max_n_gmm)
        gmm_analyser.plot_team_histogram_density(Hist_N_GMM[team], N_GMM[team], ShortStringParams, team, color, os.path.join(strGMM_savepng, linear_path), max_n_gmm=max_n_gmm, log_scale=True)
        
    Name_keys = ['Frequency', 'Amplitude', 'FrequencyDerivative', 'EclipticLatitude', 'EclipticLongitude', 'Inclination', 'InitialPhase', 'Polarization']
    
    gmm_analyser.set_Name_OnOFF([0, 0, 0, 0, 0, 0, 1, 1])
    updated_name_onoff = gmm_analyser.get_Name_OnOFF()
    print("Updated Name_OnOFF:", updated_name_onoff)
 
    N_bin = 2
    for team_name, (gb_eval, _) in data.items():
        #gmm_analyser.process_selected_parameters(N_GMM[team_name], strGMM_base + f"{team_name}/", team_name, Name_keys, Name_OnOFF, N_bin)
        gmm_analyser.process_selected_parameters(N_GMM[team_name], data, strGMM_base + f"{team_name}/", team_name, Name_keys, N_bin)



if __name__ == "__main__":
    main()
