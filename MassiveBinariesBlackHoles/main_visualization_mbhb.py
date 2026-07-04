import os
import yaml
from catpylisa.config import load_config
import traceback
from tqdm import tqdm
from visualization_mbhb import VisualizationMBHB
from catpylisa.scientific_config import parse_bool, parse_lines, workflow_overrides

APP_CONFIG = load_config()
WORKDIR = str(APP_CONFIG.workdir)
PROJECT_ROOT = str(APP_CONFIG.project_root)

if __name__ == "__main__":    
    """
    Main function to generate plots for MBHB data visualizations.
    Iterates over teams, processes their data, and generates plots.
    """
    overrides = workflow_overrides("mbhb-visualization")
    workdir = WORKDIR
    src_apc_data = src_apc_data = "/apc-l2it/APC_L2IT_noise_MBHBs/Noise_MBHBs/"
    sangria_file = os.path.join(WORKDIR, "LDC2_sangria_training_v2.h5")
    figures_src = os.path.join(WORKDIR, "Figures", "MBHB")
    viz = VisualizationMBHB(workdir, src_apc_data, sangria_file, figures_src)

    teams = parse_lines((overrides.get("teams") or "").replace(",", "\n")) or ["APC", "USA", "AEI", "GEE"]
    data_dict = {}
    for team in teams:
        viz.plot_violin_mass_spin_from_posteriors(team)
        viz.plot_violin_sky_position_from_posteriors(team)
     
    for team in teams:
        sorted_inj, sorted_cat, sorted_data, conversions, new_indices, new_index, keys, derived_values = viz.get_data(team)
        data_dict[team] = {"data": sorted_data, "keys": keys, "derived": derived_values}          
       
        if parse_bool(overrides.get("run_confidence_contours"), True):
            for N_sub in tqdm(range(len(sorted_cat)), desc=f"Processing {team}", unit="entry"):
                viz.plot_confidence_contours(team, N_sub, derived_values)

        os.makedirs(os.path.join(figures_src, team), exist_ok=True)
        if parse_bool(overrides.get("run_team_plots"), True):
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

    if parse_bool(overrides.get("run_global_plots"), True):
        viz.plot_chirp_mass_global(data_dict, teams)
        viz.plot_mass_correlation_global(data_dict, teams)
        viz.plot_sky_position_global(data_dict, teams)
        viz.plot_sky_position_ellipse_global(data_dict, teams)
        viz.plot_spin_projection_global(data_dict, teams)
        viz.plot_inclination_vs_coalescence_global(data_dict, teams)
        viz.plot_polarization_vs_coalescence_global(data_dict, teams)
        viz.plot_phase_vs_coalescence_global(data_dict, teams)
    
    if parse_bool(overrides.get("run_cross_submission_plots"), True):
        viz.plot_cross_submissions_team(teams) 
        viz.plot_global_cross_submissions(teams)
    print(f"All plots have been generated and saved to: {os.path.join(WORKDIR, 'Figures')}")

