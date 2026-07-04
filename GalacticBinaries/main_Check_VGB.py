from Check_VGB import CheckVBFusion
from Sky_map import get_full_name
from gbeval import GBEval
import pandas as pd
import os 
import h5py
from catpylisa.config import load_config
from catpylisa.scientific_config import parse_bool, parse_lines, workflow_overrides

APP_CONFIG = load_config()
WORKDIR = str(APP_CONFIG.workdir)
PROJECT_ROOT = str(APP_CONFIG.project_root)

custom_error_data = [5.245322425425597e-23, 3.160691124108175e-23, 1.842267292830303e-23,
                     7.671337040998922e-24, 7.735919387656336e-23, 9.105412884757315e-24,
                     2.7567265970639115e-23, 8.766419517809539e-25, 0.0,
                     4.963986894736001e-23, 1.0482863543568534e-23, 1.78118279261074e-23,
                     8.776091819361775e-24, 1.2589557829393973e-23, 1.2669761322406757e-23,
                     4.9344430823761904e-23, 3.5229385515450924e-23, 7.501014080998484e-24,
                     4.350716105225079e-23, 5.865553415780258e-23, 2.8273205070626857e-23,
                     1.3474546280510754e-23, 1.8305407271297835e-23, 5.2898655350635923e-23,
                     3.481902306018069e-23, 1.2170669993834549e-24, 2.926628972745739e-23,
                     8.614067266759775e-23, 2.1566980537769454e-23]

def safe_load_csv(file_path):
    if os.path.exists(file_path):
        return pd.read_csv(file_path)
    print(f"Warning: File {file_path} not found. Skipping.")
    return None
    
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
    Main function for analyzing Verification Binaries (VB) data.
    This script uses the CheckVBFusion class to process team submissions,
    generate reports, compare performance, and create visualizations.
    """
    print("Starting the script...")
    overrides = workflow_overrides("gb-check-vgb")

    print("Defining paths and initializing variables.")
    workdir = WORKDIR
    SrcFolder = workdir+'/Figures/CheckVBFusion/'
    load_data_folder = workdir + "/DATA_error_from_posterior/"
    SrcFusionVGB = workdir+ "/Figures/FusionVGB/"
    
    print(f"Ensuring SrcFolder exists: {SrcFolder}")
    if not os.path.exists(SrcFolder):
        os.makedirs(SrcFolder)
        print(f"Directory created: {SrcFolder}")
    else:
        print(f"Directory already exists: {SrcFolder}")

    teams = parse_lines((overrides.get("teams") or "").replace(",", "\n")) or ["APC", "USA", "ETH", "AEI", "GEE"]
    full_team_names = [get_full_name(team) for team in teams]

    gb_apc = GBEval('apc-l2it', workdir, submitted_noise=True)
    dfAPC = pd.read_csv(load_data_folder + 'APC_full.csv')
    gb_usa = GBEval('msfc-montana', workdir, submitted_noise=True)
    dfUSA = pd.read_csv(load_data_folder + 'USA_full.csv')
    gb_eth = GBEval('eth', workdir, submitted_noise=True)
    dfETH = pd.read_csv(load_data_folder + 'ETH_full.csv')
    gb_aei = GBEval('erebor', workdir, submitted_noise=True)
    dfAEI = pd.read_csv(load_data_folder + 'AEI_full.csv')
    gb_gee = GBEval('Gee-moo', workdir, submitted_noise=True)
    dfGEE = pd.read_csv(load_data_folder + 'GEE_full.csv')
    
    GBs = [gb_apc, gb_usa, gb_eth, gb_aei, gb_gee]
    dfs = [dfAPC, dfUSA, dfETH, dfAEI, dfGEE]
    GB_dict = {team: gb for team, gb in zip(teams, GBs)}

    df_dict = {team: df for team, df in zip(teams, dfs)}

    
    print(f"Full team names: {full_team_names}")

    fusion_checker = CheckVBFusion(workdir, SrcFolder, GB_dict, df_dict, full_team_names)

    dfVGB = fusion_checker.load_vgb_data()
    cases = parse_lines((overrides.get("comparison_cases") or "").replace(",", "\n")) or ["f_A", "f"]
    only_cases = parse_lines((overrides.get("only_cases") or "").replace(",", "\n")) or ["Only_SNR", "Only"]

    for team in full_team_names:
        short_team_name = fusion_checker.long_to_short(team) if fusion_checker.long_to_short(team) else team
        if short_team_name not in fusion_checker.processed_data:
            fusion_checker.processed_data[short_team_name] = {}
        file_mapping = {"f_A": os.path.join(SrcFusionVGB, '5STD', short_team_name + '_VGB', "Data", f"Fre_Amp_Verification_{team}.csv"),
                        "f": os.path.join(SrcFusionVGB, '5STD', short_team_name + '_VGB', "Data", f"Fre_Verification_{team}.csv")}

        Only_mapping = {"Only_SNR": os.path.join(SrcFusionVGB, "Only", short_team_name + '_VGB', "Data", f"SNR_Fr_Verificatione_{team}.csv"),
                        "Only": os.path.join(SrcFusionVGB, "Only", short_team_name + '_VGB', "Data",  f"SNR_Fre_Verification_{team}.csv")}
        
        """
        for case, file_path in file_mapping.items():
            cat_data = safe_load_csv(file_path)
            if cat_data is not None:
                name_data = fusion_checker.get_Name_Cat(cat_data)#, dfVGB["Frequency"], dfVGB["Name"])
                fusion_checker.processed_data[short_team_name][case] = {"cat": cat_data, "name": name_data}
        for Only_case, file_path in Only_mapping.items():
            cat_data = safe_load_csv(file_path)
            if cat_data is not None:
                name_data = fusion_checker.get_Name_Cat(cat_data)#, dfVGB["Frequency"], dfVGB["Name"])
                fusion_checker.processed_data[short_team_name][Only_case] = {"cat": cat_data, "name": name_data}
        if team == "AEI" and "Only" in fusion_checker.processed_data[short_team_name]:
            fusion_checker.processed_data[short_team_name]["Only"]["cat"]["Error_Amplitude"] = custom_error_data
        print("All teams processed successfully.")
        """
    
        for case in cases:
            file_path = file_mapping[case]
            if os.path.exists(file_path):
                cat_data = pd.read_csv(file_path)
                if "Error_Frequency" not in cat_data.columns:
                    print(f"Warning: 'Error_Frequency' missing in {file_path}. Keeping submission values.")
                    cat_data["Error_Frequency"] = 0.0                 
                if {"Frequency", "Amplitude", "Error_Frequency"}.issubset(cat_data.columns):
                    name_data = fusion_checker.get_Name_Cat(cat_data)#, dfVGB["Frequency"], dfVGB["Name"])
                    fusion_checker.processed_data[short_team_name][case] = {"cat": cat_data, "name": name_data}

        for Only_case in only_cases:
            file_path = Only_mapping[Only_case]
            if os.path.exists(file_path):
                cat_data = pd.read_csv(file_path)
                if "Error_Frequency" not in cat_data.columns:
                    print(f"Warning: 'Error_Frequency' missing in {file_path}. Keeping submission values.")
                    cat_data["Error_Frequency"] = 0.0  
                
                if {"Frequency", "Amplitude", "Error_Frequency"}.issubset(cat_data.columns):
                    name_data = fusion_checker.get_Name_Cat(cat_data)#, dfVGB["Frequency"], dfVGB["Name"])
                    fusion_checker.processed_data[short_team_name][Only_case] = {"cat": cat_data, "name": name_data}

        if team == "AEI" and "Only" in fusion_checker.processed_data[short_team_name]:
            fusion_checker.processed_data[short_team_name]["Only"]["cat"]["Error_Amplitude"] = custom_error_data

    team_data = fusion_checker.processed_data

    src_vgb_comparison = f"{SrcFolder}/vgb_comparison"
    if not os.path.exists(src_vgb_comparison):
        os.makedirs(src_vgb_comparison)
   
    for team in full_team_names:
        output_file = f"{src_vgb_comparison}/vgb_comparison_{team}.png"
        fusion_checker.plot_vgb_for_submission(team, dfVGB, output_file)

        data_set_name = f"{team}_Statistics"
        print(f"Extracting statistics for {team}...")
        df_stats = fusion_checker.data_set_stat(team, data_set_name)
        output_file = f"{src_vgb_comparison}/stats_{team}.csv"
        df_stats.to_csv(output_file, index=False)
        print(f"Statistics for {team} saved to {output_file}.")

    if parse_bool(overrides.get("run_team_vs_vgb_posteriors"), True):
        for team1 in teams:
            for team2 in ['VGB', 'INJ']:
                gb1 = fusion_checker.nametogb(team1)
                cat1 = fusion_checker.nametocat(team1)
                cat2 = fusion_checker.nametocat(team2)
                Namevgb = f"VGB_{team1}_Comparison"

                save_path = f"{SrcFolder}/{team1}_vs_{team2}_{Namevgb}_posterior.png"
                fusion_checker.plot_posteriors_VGB(0, gb1, cat1, team1, 0, gb1, cat2, team2, Namevgb, savefolders=save_path)

    if parse_bool(overrides.get("run_team_vs_vgb_chains"), True):
        for team1 in teams:
            for team2 in ['VGB', 'INJ']:
                gb1 = fusion_checker.nametogb(team1)
                cat1 = fusion_checker.nametocat(team1)
                cat2 = fusion_checker.nametocat(team2)
                Namevgb = f"VGB_{team1}_Comparison"

                save_path = f"{SrcFolder}/{team1}_vs_{team2}_{Namevgb}_chains.png"
                fusion_checker.plot_chains_VGB(0, gb1, cat1, team1, 0, gb1, cat2, team2, Namevgb, savefolders=save_path)

   
    print("Comparing performances between APC and ETH...")
    src_Match_VGB_Subs = f"{SrcFolder}/Match_VGB_Subs"
    if not os.path.exists(src_Match_VGB_Subs):
        os.makedirs(src_Match_VGB_Subs)
    if parse_bool(overrides.get("run_team_comparisons"), True):
        for team1 in teams:
            for team2 in teams:
                if team1 != team2:
                    comparison_output = f"{src_Match_VGB_Subs}/comparison_{team1}_{team2}.png"
                    fusion_checker.plot_team_comparison(team1, team2, comparison_output)


    sangria_fn = os.path.join(workdir, "LDC2_sangria_training_v2.h5")
    sangria_f5 = h5py.File(sangria_fn, 'r')
    group_hdf5 = sangria_f5['sky/vgb/cat/']
    
    print("Generating VGB catalog...")
    if not os.path.exists(src_Match_VGB_Subs):
        os.makedirs(src_Match_VGB_Subs)
    output_csv = f"{SrcFolder}/vgb_catalog.csv"
    fusion_checker.sangria.generate_vgb_catalog(sangria_fn, output_csv)
    print(f"VGB catalog successfully saved to {output_csv}.")

    src_sky_map = f"{SrcFolder}/Sky_Map"
    if not os.path.exists(src_sky_map):
        os.makedirs(src_sky_map)
        
    if parse_bool(overrides.get("run_sky_maps"), True):
        print("Plotting sky position errors...")
        global_sky_output_file = f"{src_sky_map}/sky_position_errors.png"
        fusion_checker.plot_global_sky_position_errors(global_sky_output_file)
        global_sky_output_file = f"{src_sky_map}/sky_position_ellipse_errors.png"
        fusion_checker.plot_all_sky_positions_with_ellipses(global_sky_output_file)

    for team_name in teams:
        team_output_file = f"{src_sky_map}/sky_position_{team_name}.png"
        fusion_checker.plot_team_sky_position_errors(team_name, team_output_file)
        team_output_file = f"{src_sky_map}/sky_position_ellipse_{team_name}.png"
        fusion_checker.plot_team_sky_position_with_ellipses(team_name, team_output_file)
    print(f"Sky position errors plot saved to {src_sky_map}.") 

    print("Plotting SNR distribution...")
    src_SNR = f"{SrcFolder}/SNR"
    if not os.path.exists(src_SNR):
        os.makedirs(src_SNR)
    snr_distribution_output = f"{src_SNR}/snr_distribution.png"
    fusion_checker.plot_snr_distribution(snr_distribution_output)
    snr_distribution_output_log = f"{src_SNR}/snr_distribution_log.png"
    fusion_checker.plot_snr_distribution(snr_distribution_output_log, log_scale = True)
    for team_name in teams:
        snr_distribution_output = f"{src_SNR}/snr_distribution_{team_name}.png"
        fusion_checker.plot_snr_team_distribution(snr_distribution_output, team_name)
        snr_distribution_output_log = f"{src_SNR}/snr_distribution_{team_name}_log.png"
        fusion_checker.plot_snr_team_distribution(snr_distribution_output_log, team_name, log_scale = True)
    print(f"SNR distribution plot saved to {snr_distribution_output}.")

    print("Plotting overlap distribution for APC...")
    src_Overlap = f"{SrcFolder}/Overlap"
    if not os.path.exists(src_Overlap):
        os.makedirs(src_Overlap)
    overlap_output = f"{src_Overlap}/overlap_distribution.png"
    fusion_checker.plot_overlap_distribution(overlap_output)
    for team_name in teams:
        overlap_output = f"{src_Overlap}/overlap_distribution_{team_name}.png"
        fusion_checker.plot_overlap_team_distribution(team_name, overlap_output)
    print(f"Overlap distribution plot saved to {overlap_output}.")

    print("Plotting sky positions ...")
    src_Sky_Positions = f"{SrcFolder}/Sky_Positions"
    if not os.path.exists(src_Sky_Positions):
        os.makedirs(src_Sky_Positions)
    for team_name in teams:   
        src_Sky_Positions_output = f"{src_Sky_Positions}/sky_positions_{team_name}.png"
        fusion_checker.plot_sky_positions(team_mapping[team_name], src_Sky_Positions_output)
    print(f"Sky positions plot saved.")

    
    print("Plotting posterior distributions...")
    fusion_checker.generate_team_posteriors_and_traces(SrcFolder)
 
    print("Checking missing detections for all teams...")
    for team in teams:
        missing_detections = fusion_checker.list_missing_detections(team)
        print(f"Missing detections for {team}")

    print("Listing partial detections for APC...")
    partial_detections_apc = fusion_checker.list_partial_detections("APC")
    print(f"Partial detections for APC: {partial_detections_apc}")

    print("Generating detailed report for USA...")
    detailed_report_output = f"{SrcFolder}/detailed_report_usa.txt"
    fusion_checker.generate_detailed_report("USA", detailed_report_output)
    print(f"Detailed report for USA saved to {detailed_report_output}.")


if __name__ == "__main__":
    main()
