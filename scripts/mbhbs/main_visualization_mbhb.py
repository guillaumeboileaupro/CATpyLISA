import os
import yaml
import traceback
from tqdm import tqdm
from catpylisa.mbhbs.visualization_mbhb import VisualizationMBHB

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")

with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)

WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")

if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

if __name__ == "__main__":    
    """
    Main function to generate plots for MBHB data visualizations.
    Iterates over teams, processes their data, and generates plots.
    """
    workdir = WORKDIR
    src_apc_data = src_apc_data = "/apc-l2it/APC_L2IT_noise_MBHBs/Noise_MBHBs/"
    sangria_file = os.path.join(WORKDIR, "LDC2_sangria_training_v2.h5")
    figures_src = os.path.join(WORKDIR, "Figures", "MBHB")
    viz = VisualizationMBHB(workdir, src_apc_data, sangria_file, figures_src)

    teams = ["APC", "USA", "AEI", "GEE"]
    data_dict = {}
    for team in teams:
        viz.plot_violin_mass_spin_from_posteriors(team)
        viz.plot_violin_sky_position_from_posteriors(team)
     
    for team in teams:
        sorted_inj, sorted_cat, sorted_data, conversions, new_indices, new_index, keys, derived_values = viz.get_data(team)
        data_dict[team] = {"data": sorted_data, "keys": keys, "derived": derived_values}          
       
        for N_sub in tqdm(range(len(sorted_cat)), desc=f"Processing {team}", unit="entry"):
            viz.plot_confidence_contours(team, N_sub, derived_values)

        os.makedirs(os.path.join(figures_src, team), exist_ok=True)
        viz.plot_chirp_mass_team(derived_values, team)
        viz.plot_mass_correlation_team(derived_values, team)
        viz.plot_sky_position_team(derived_values, team)
        viz.plot_sky_position_ellipse_team(derived_values, team)
        viz.plot_spin_projection_team(derived_values, team)
        viz.plot_inclination_vs_coalescence_team(derived_values, team)
        viz.plot_polarization_vs_coalescence_team(derived_values, team)
        viz.plot_phase_vs_coalescence_team(derived_values, team)
        

        
        viz.plot_mass_distributions(sorted_data, keys, team)
        viz.plot_sky_position(sorted_data, keys, team)
        viz.plot_spin_projection(derived_values, team)
        viz.plot_mass_ratio_vs_spin(derived_values, team)

    viz.plot_chirp_mass_global(data_dict, teams)
    viz.plot_mass_correlation_global(data_dict, teams)
    viz.plot_sky_position_global(data_dict, teams)
    viz.plot_sky_position_ellipse_global(data_dict, teams)
    viz.plot_spin_projection_global(data_dict, teams)
    viz.plot_inclination_vs_coalescence_global(data_dict, teams)
    viz.plot_polarization_vs_coalescence_global(data_dict, teams)
    viz.plot_phase_vs_coalescence_global(data_dict, teams)
    
    viz.plot_cross_submissions_team(teams) 
    viz.plot_global_cross_submissions(teams)
    print(f"All plots have been generated and saved to: {os.path.join(WORKDIR, 'Figures')}")


