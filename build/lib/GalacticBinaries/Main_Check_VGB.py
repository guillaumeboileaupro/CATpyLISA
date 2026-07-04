from Check_VGB import CheckVBFusion
from Sky_map import get_full_name
import os 
import h5py

def main():
    """
    Main function for analyzing Verification Binaries (VB) data.
    This script uses the CheckVBFusion class to process team submissions,
    generate reports, compare performance, and create visualizations.
    """
    print("Starting the script...")

    print("Defining paths and initializing variables.")
    workdir = "/home/gboileau/Documents/Postdoc/Data"
    SrcFolder = workdir+'/Figures/CheckVBFusion/'
    
    print(f"Ensuring SrcFolder exists: {SrcFolder}")
    if not os.path.exists(SrcFolder):
        os.makedirs(SrcFolder)
        print(f"Directory created: {SrcFolder}")
    else:
        print(f"Directory already exists: {SrcFolder}")

    teams = ["APC", "USA", "ETH", "AEI", "GEE"]
    full_team_names = [get_full_name(team) for team in teams]


    print(f"Full team names: {full_team_names}")

    fusion_checker = CheckVBFusion(workdir, SrcFolder, full_team_names)

    cases = ["SNR", "f_A", "f"]
    maude_cases = ["maude_SNR", "maude"]

    for team in full_team_names:
        file_mapping = {
            "SNR": os.path.join(workdir, "Compared_plots", "FusionL3", team, "Data", f"SNR_Fre_{team.lower()}_Verification.csv"),
            "f_A": os.path.join(workdir, "Compared_plots", "FusionL3", team, "Data", f"Fre_Amp_{team.lower()}_Verification.csv"),
            "f": os.path.join(workdir, "Compared_plots", "FusionL3", team, "Data", f"Fre_{team.lower()}_Verification.csv")
        }

        maude_mapping = {
            "maude_SNR": os.path.join(workdir, "Compared_plots", "FusionL3", "Maude", team, "Data", f"SNR_Fre_{team.lower()}_Verification.csv"),
            "maude": os.path.join(workdir, "Compared_plots", "FusionL3", "Maude", team, "without_SNR", f"SNR_Fre_{team.lower()}_Verification.csv")
        }

        for case in cases:
            custom_error_data = None
            if team == "AEI" and case == "SNR":
                custom_error_data = [
                    5.245322425425597e-23, 3.160691124108175e-23, 1.842267292830303e-23,
                    7.671337040998922e-24, 7.735919387656336e-23, 9.105412884757315e-24,
                    2.7567265970639115e-23, 8.766419517809539e-25, 0.0,
                    4.963986894736001e-23, 1.0482863543568534e-23, 1.78118279261074e-23,
                    8.776091819361775e-24, 1.2589557829393973e-23, 1.2669761322406757e-23,
                    4.9344430823761904e-23, 3.5229385515450924e-23, 7.501014080998484e-24,
                    4.350716105225079e-23, 5.865553415780258e-23, 2.8273205070626857e-23,
                    1.3474546280510754e-23, 1.8305407271297835e-23, 5.2898655350635923e-23,
                    3.481902306018069e-23, 1.2170669993834549e-24, 2.926628972745739e-23,
                    8.614067266759775e-23, 2.1566980537769454e-23
                ]

            data = fusion_checker.process_submission_data(team, case, file_mapping, custom_error_data)
            if data:
                print(f"Processed data for team {team}, case {case}.")

        for maude_case in maude_cases:
            data = fusion_checker.process_submission_data(team, maude_case, maude_mapping)
            if data:
                print(f"Processed maude data for team {team}, case {maude_case}.")

    for team in full_team_names:
        output_file = f"{SrcFolder}/{team}_Amplitude_vs_Frequency.png"
        fusion_checker.plot_amplitude_vs_frequency(team, dfVGB, output_file)
        output_file = f"{SrcFolder}/{team}_Amplitude_vs_Frequency_with_Ellipses.png"
        fusion_checker.plot_amplitude_vs_frequency_with_ellipses(team, dfVGB, output_file)
        output_file = f"{SrcFolder}/sky_position_{team}.png"
        fusion_checker.plot_sky_positions(team, dfVGB, output_file)
        output_file = f"{SrcFolder}/sky_position_ellipse_{team}.png"
        fusion_checker.plot_sky_positions_with_ellipses(team, dfVGB, output_file)            

    nstd = 2  
    for name1 in ['APC', 'USA', 'ETH', 'AEI', 'GEE']:
        for name2 in ['VGB', 'INJ']:
            Params_set_index = 0 
            index_cat_1_2 = 5  
            print(f"Generating posterior plot for {name1} vs {name2}...")
            fusion_checker.ParamsposteriorVGB(nstd, name1, name2, Params_set_index, index_cat_1_2)

    
    print("Loading team data...")
    fusion_checker.load_team_data()
    
    dfVGB = fusion_checker.load_or_generate_vgb()

    for team in full_team_names:
        output_file = f"{SrcFolder}/vgb_comparison_{team}.png"
        fusion_checker.plot_vgb_for_submission(team, dfVGB, output_file)
        sky_output_file = f"{SrcFolder}/sky_position_{team}.png"
        fusion_checker.plot_sky_positions(team, dfVGB, sky_output_file)        
        data_set_name = f"{team}_Statistics"
        print(f"Extracting statistics for {team}...")
        df_stats = fusion_checker.data_set_stat(team, data_set_name)
        print(df_stats)

        output_file = f"{SrcFolder}/stats_{team}.csv"
        df_stats.to_csv(output_file, index=False)
        print(f"Statistics for {team} saved to {output_file}.")

    for team1 in ['APC', 'USA', 'ETH']:
        for team2 in ['VGB', 'INJ']:
            Name1 = fusion_checker.nametoTeamname(team1)
            Name2 = fusion_checker.nametoTeamname(team2)
            gb1 = fusion_checker.nametogb(team1)
            gb2 = fusion_checker.nametogb(team2)
            cat1 = fusion_checker.nametocat(team1)
            cat2 = fusion_checker.nametocat(team2)
            Namevgb = f"VGB_{team1}_Comparison"

            save_path = f"{SrcFolder}/{team1}_vs_{team2}_{Namevgb}_posterior.png"
            fusion_checker.plot_posteriors_VGB(0, gb1, cat1, team1, 0, gb2, cat2, team2, Namevgb, savefolders=save_path)

    for team1 in ['APC', 'USA', 'ETH']:
        for team2 in ['VGB', 'INJ']:
            Name1 = fusion_checker.nametoTeamname(team1)
            Name2 = fusion_checker.nametoTeamname(team2)
            gb1 = fusion_checker.nametogb(team1)
            gb2 = fusion_checker.nametogb(team2)
            cat1 = fusion_checker.nametocat(team1)
            cat2 = fusion_checker.nametocat(team2)
            Namevgb = f"VGB_{team1}_Comparison"

            save_path = f"{SrcFolder}/{team1}_vs_{team2}_{Namevgb}_chains.png"
            fusion_checker.plot_chains_VGB(0, gb1, cat1, team1, 0, gb2, cat2, team2, Namevgb, savefolders=save_path)


        
    print("Generating reports for each team...")
    for team, full_team_name in zip(teams, full_team_names):
        output_file = f"{SrcFolder}/{team}_report.txt"
        fusion_checker.generate_report(full_team_name, output_file)



    print("Comparing performances between APC and ETH...")
    comparison_output = f"{SrcFolder}/comparison_apc_eth.png"
    fusion_checker.plot_team_comparison(get_full_name("APC"), get_full_name("ETH"), comparison_output)


    sangria_fn = '/home/gboileau/Documents/Postdoc/Data/LDC2_sangria_training_v2.h5'
    sangria_f5 = h5py.File(sangria_fn, 'r')
    group_hdf5 = sangria_f5['sky/vgb/cat/']
    
    print("Generating VGB catalog...")
    output_csv = f"{SrcFolder}/vgb_catalog.csv"
    fusion_checker.sangria.generate_vgb_catalog(output_csv)
    print(f"VGB catalog successfully saved to {output_csv}.")

    print("Plotting sky position errors...")
    sky_error_output = f"{SrcFolder}/sky_position_errors.png"
    fusion_checker.plot_sky_position_errors(sky_error_output)
    print(f"Sky position errors plot saved to {sky_error_output}.")

    print("Plotting SNR distribution...")
    snr_distribution_output = f"{SrcFolder}/snr_distribution.png"
    fusion_checker.plot_snr_distribution(snr_distribution_output)
    print(f"SNR distribution plot saved to {snr_distribution_output}.")

    print("Plotting scalar errors...")
    scalar_error_output = f"{SrcFolder}/scalar_errors.png"
    fusion_checker.plot_scalar_errors(scalar_error_output)
    print(f"Scalar errors plot saved to {scalar_error_output}.")

    print("Plotting overlap distribution for APC...")
    overlap_output = f"{SrcFolder}/overlap_distribution_apc.png"
    fusion_checker.plot_overlap_distribution("APC", overlap_output)
    print(f"Overlap distribution plot saved to {overlap_output}.")

    print("Plotting sky positions for ETH...")
    sky_positions_output = f"{SrcFolder}/sky_positions_eth.png"
    fusion_checker.plot_sky_positions("ETH", sky_positions_output)
    print(f"Sky positions plot saved to {sky_positions_output}.")

    print("Checking missing detections for all teams...")
    for team in teams:
        missing_detections = fusion_checker.list_missing_detections(team)
        print(f"Missing detections for {team}: {missing_detections}")

    print("Listing partial detections for APC...")
    partial_detections_apc = fusion_checker.list_partial_detections("APC")
    print(f"Partial detections for APC: {partial_detections_apc}")

    print("Generating detailed report for USA...")
    detailed_report_output = f"{SrcFolder}/detailed_report_usa.txt"
    fusion_checker.generate_detailed_report("USA", detailed_report_output)
    print(f"Detailed report for USA saved to {detailed_report_output}.")

    print("Plotting posterior distributions for APC...")
    posterior_plot_output = f"{SrcFolder}/posteriors_vgb_apc"
    fusion_checker.plot_posteriors_VGB("APC", posterior_plot_output)
    print(f"Posterior distributions plot saved to {posterior_plot_output}.")

    print("Plotting MCMC chains for ETH...")
    mcmc_chains_output = f"{SrcFolder}/mcmc_chains_eth.png"
    fusion_checker.plot_chains_VGB("ETH", mcmc_chains_output)
    print(f"MCMC chains plot saved to {mcmc_chains_output}.")

if __name__ == "__main__":
    main()
