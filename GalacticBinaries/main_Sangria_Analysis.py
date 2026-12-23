from Sangria_Analysis import SangriaAnalysis
import numpy as np
import pandas as pd
import os 
import yaml
from catpylisa.config import load_config
from catpylisa.scientific_config import parse_int, parse_lines, workflow_overrides
APP_CONFIG = load_config()
WORKDIR = str(APP_CONFIG.workdir)
PROJECT_ROOT = str(APP_CONFIG.project_root)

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
    Main program for processing Galactic Binary data with SangriaAnalysis.
    Steps:
    1. Load team submissions and initialize resources.
    2. Generate and save catalogs for VGB, IGB, and DGB sources.
    3. Plot team submissions, frequency-amplitude, and Verification GB data.
    4. Fit power-law models for VGB, IGB, and DGB, and save the plots.
    5. Generate additional visualizations for SNR and sky positions.
    """
    
    overrides = workflow_overrides("gb-sangria-analysis")
    workdir = WORKDIR
    load_data_folder = workdir + "/DATA_error_from_posterior/"
    submissions = ["APC", "USA", "ETH", "GEE", "AEI"]
    sub_long_name = [team_mapping[sub] for sub in submissions]
    src_folder = workdir + "/Figures/Sangria/"
    os.makedirs(os.path.dirname(src_folder), exist_ok=True)
    analysis = SangriaAnalysis(workdir=workdir, src_folder=src_folder, submissions=sub_long_name)

    analysis.load_gb_teams()

    hdf5_file =  workdir+"/LDC2_sangria_training_v2.h5"
    vgb_catalog_csv = load_data_folder + "VGB_full.csv"
    igb_catalog_csv = load_data_folder + "IGB_SNR_reduce.csv"
    dgb_catalog_csv = load_data_folder + "DGB_SNR_reduce.csv"

    vgb_catalog = analysis.generate_vgb_catalog(hdf5_file, vgb_catalog_csv)
    igb_catalog = analysis.generate_igb_catalog(hdf5_file, igb_catalog_csv)
    dgb_catalog = analysis.generate_dgb_catalog(
        hdf5_file,
        dgb_catalog_csv,
        snr_threshold=parse_int(overrides.get("dgb_snr_threshold"), 7),
    )
    
    team_plot_file = src_folder + "/team_submissions.png"
    freq_amp_plot_file = src_folder + "/frequencies_amplitudes.png"
    analysis.plot_team_submissions(df_vgb=vgb_catalog, df_igb=igb_catalog, df_dgb=dgb_catalog, output_file=team_plot_file)
    freq_amp_plot_file = src_folder + "/frequencies_strain.png"
    analysis.plot_team_submissions_stain(df_vgb=vgb_catalog, df_igb=igb_catalog, df_dgb=dgb_catalog, output_file=team_plot_file)
    analysis.plot_team_submissions_subplots(igb_data=igb_catalog, dgb_data=dgb_catalog, vgb_data=vgb_catalog)
    analysis.plot_team_submissions_subplots_strain(igb_data=igb_catalog, dgb_data=dgb_catalog, vgb_data=vgb_catalog)
    freq_amp_plot_file = src_folder + "/frequencies_Srain_injection.png"
    analysis.plot_frequencies_strain_injection(df_vgb=vgb_catalog, df_igb=igb_catalog, df_dgb=dgb_catalog, output_file=freq_amp_plot_file)
    
    fre_vgb, fdot_vgb, amp_vgb, names_vgb = (vgb_catalog["Frequency"], vgb_catalog["fdot"], vgb_catalog["Amplitude"], vgb_catalog["Name"])
    fre_igb, fdot_igb = (igb_catalog["Frequency"], igb_catalog["fdot"])
    fre_dgb, fdot_dgb = (dgb_catalog["Frequency"], dgb_catalog["fdot"])

    vgb_fit_file = src_folder + "f_fdot_fit_vgb.png"
    igb_fit_file = src_folder + "f_fdot_fit_igb.png"
    dgb_fit_file = src_folder + "f_fdot_fit_dgb.png"
    all_sources_fit_file = src_folder + "/FIT_symlog_f_fdot.png"
    os.makedirs(os.path.dirname(all_sources_fit_file), exist_ok=True)

    exclusions_vgb = parse_lines(overrides.get("vgb_exclusions")) or ["4U1820-30", "ESCet", "ZTFj2243"]

    analysis.fit_and_plot_power_law_vgb(fre_vgb=fre_vgb, fdot_vgb=fdot_vgb, names_vgb=names_vgb, exclusions=exclusions_vgb, output_path=vgb_fit_file)
    analysis.fit_and_plot_power_law_igb(fre_igb=fre_igb, fdot_igb=fdot_igb, output_path=igb_fit_file)    
    analysis.fit_and_plot_power_law_dgb(fre_dgb=fre_dgb, fdot_dgb=fdot_dgb, output_path=dgb_fit_file)    
    analysis.fit_and_plot_all_sources(fre_dgb=fre_dgb, fdot_dgb=fdot_dgb, fre_igb=fre_igb, fdot_igb=fdot_igb, fre_vgb=fre_vgb, fdot_vgb=fdot_vgb, names_vgb=names_vgb, exclusions=exclusions_vgb, output_path=all_sources_fit_file)

    vgb_visualization_file = "Freq_Amp_VGB.png"
    source_types = ["AMCVn", "DWD", "sdB", "UCXB"]
    source_markers = ["x", "o", "*", "s"]
    source_colors = ["blue", "green", "orange", "purple"]

    if "Type" in vgb_catalog.columns:
        type_vgb = vgb_catalog["Type"]
    else:
        type_vgb = np.array(['AMCVn', 'DWD', 'DWD', 'AMCVn', 'AMCVn', 'DWD', 'DWD', 'DWD', 'DWD', 'UCXB', 'AMCVn', 'AMCVn', 'DWD', 'sdB', 'sdB', 'sdB', 'DWD', 'DWD', 'DWD', 'sdB', 'DWD', 'sdB', 'AMCVn', 'DWD', 'sdB', 'AMCVn', 'DWD', 'DWD', 'DWD', 'AMCVn', 'AMCVn', 'AMCVn', 'DWD', 'DWD', 'DWD', 'AMCVn'])
        vgb_catalog["Type"] = type_vgb[:len(vgb_catalog)]    
    vgb_catalog.to_csv(vgb_catalog_csv, index=False)

    analysis.plot_vgb_frequency_amplitude(Fre_vgb=fre_vgb, Amp_vgb=amp_vgb, Name_vgb=names_vgb, Type_vgb=type_vgb, Source_type=source_types, Markers=source_markers, Color=source_colors, output_file=vgb_visualization_file)
    vgb_characteristic_strain_file = "Strain_VGB.png"
    analysis.plot_characteristic_strain(Fre_vgb=fre_vgb, Amp_vgb=amp_vgb, Name_vgb=names_vgb, SNR_vgb=vgb_catalog['SNR'], Sn=analysis.Sn, output_file=vgb_characteristic_strain_file)
    vgb_snr_file = "SNR_VGB.png"
    analysis.plot_snr_vs_frequency(Fre_vgb=fre_vgb, SNR_vgb=vgb_catalog["SNR"], Name_vgb=names_vgb, output_file=vgb_snr_file)
    vgb_snr_by_type_file = "SNR_by_Type.png"
    analysis.plot_snr_vs_frequency_by_type(Fre_vgb=fre_vgb, SNR_vgb=vgb_catalog["SNR"], Name_vgb=names_vgb, Type_vgb=type_vgb, Source_type=source_types, Markers=source_markers, output_file=vgb_snr_by_type_file)
    vgb_sky_positions_file = "sky_positions_VGB.png"
    analysis.plot_sky_positions(Lon_vgb=vgb_catalog["lon"], Lat_vgb=vgb_catalog["lat"], Name_vgb=names_vgb, Type_vgb=type_vgb, Source_type=source_types, Markers=source_markers, output_file=vgb_sky_positions_file)   
    vgb_frequency_derivative_file = "f_fdot.png"
    analysis.plot_frequency_derivative(Fre_vgb=vgb_catalog["Frequency"], Fdo_vgb=vgb_catalog["fdot"], Name_vgb=vgb_catalog["Name"], Type_vgb=vgb_catalog["Type"], Source_type=["AMCVn", "DWD", "sdB", "UCXB"], Markers=["x", "o", "*", "s"], output_file=vgb_frequency_derivative_file)
    analysis.plot_sky_positions_inj_sub(Lon_dgb=dgb_catalog["lon"], Lat_dgb=dgb_catalog["lat"], Lon_igb=igb_catalog["lon"], Lat_igb=igb_catalog["lat"], Lon_vgb=vgb_catalog["lon"], Lat_vgb=vgb_catalog["lat"], Name_vgb=names_vgb, Source_type=source_types, Markers=source_markers, output_file="sky_positions_inj_sub.png")
    analysis.plot_sky_positions_igb_vgb(Lon_igb=igb_catalog["lon"], Lat_igb=igb_catalog["lat"], Lon_vgb=vgb_catalog["lon"], Lat_vgb=vgb_catalog["lat"], Name_vgb=names_vgb, Source_type=source_types, Markers=source_markers, output_file="sky_position_igb_vgb.png")
    analysis.plot_snr_vs_frequency(Fre_dgb=dgb_catalog["Frequency"], SNR_dgb=dgb_catalog["SNR"], Fre_igb=igb_catalog["Frequency"], SNR_igb=igb_catalog["SNR"], Fre_vgb=vgb_catalog["Frequency"], SNR_vgb=vgb_catalog["SNR"], Name_vgb=names_vgb, Source_type=source_types, Markers=source_markers, output_file="SNR.png")
    analysis.plot_snr_vs_strain(df_vgb=vgb_catalog, df_igb=igb_catalog, df_dgb=dgb_catalog, Name_vgb=names_vgb, output_file="SNR_Strain.png")

    analysis.plot_frequency_derivative(df_vgb=vgb_catalog, df_igb=igb_catalog, df_dgb=dgb_catalog, Name_vgb=names_vgb, Markers=source_markers, output_file="symlog_f_fdot.png")

    
if __name__ == "__main__":
    main()
