from Sangria_Analysis import SangriaAnalysis
import numpy as np
import pandas as pd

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

    submissions = ["APC", "USA", "ETH", "GEE", "AEI"]
    analysis = SangriaAnalysis(
        workdir="/home/gboileau/Documents/Postdoc/Data",
        src_folder="Figure/",
        submissions=submissions
    )

    analysis.load_gb_teams()

    hdf5_file = "/home/gboileau/Documents/Postdoc/Data/LDC2_sangria_training_v2.h5"
    vgb_catalog_csv = "Figure/VGB_catalog.csv"
    igb_catalog_csv = "Figure/IGB_catalog.csv"
    dgb_catalog_csv = "Figure/DGB_catalog.csv"

    vgb_catalog = analysis.generate_vgb_catalog(hdf5_file, vgb_catalog_csv)
    igb_catalog = analysis.generate_igb_catalog(hdf5_file, igb_catalog_csv)
    dgb_catalog = analysis.generate_dgb_catalog(hdf5_file, dgb_catalog_csv, snr_threshold=7)

    team_plot_file = "Figure/team_submissions.png"
    freq_amp_plot_file = "Figure/frequencies_amplitudes.png"
    analysis.plot_team_submissions(output_file=team_plot_file)
    analysis.plot_frequencies_amplitudes(
        df=pd.concat([vgb_catalog, igb_catalog, dgb_catalog]),
        noise_curve=analysis.Sn,
        output_file=freq_amp_plot_file
    )

    fre_vgb, fdot_vgb, amp_vgb, names_vgb = (
        vgb_catalog["Frequency"],
        vgb_catalog["fdot"],
        vgb_catalog["Amplitude"],
        vgb_catalog["Name"],
    )
    fre_igb, fdot_igb = (
        igb_catalog["Frequency"],
        igb_catalog["fdot"],
    )
    fre_dgb, fdot_dgb = (
        dgb_catalog["Frequency"],
        dgb_catalog["fdot"],
    )

    vgb_fit_file = "Figure/f_fdot_fit_vgb.png"
    igb_fit_file = "Figure/f_fdot_fit_igb.png"
    dgb_fit_file = "Figure/f_fdot_fit_dgb.png"
    all_sources_fit_file = "Figure/FIT_symlog_f_fdot.png"

    exclusions_vgb = ["4U1820-30", "ESCet", "ZTFj2243"]
    analysis.fit_and_plot_power_law_vgb(
        fre_vgb=fre_vgb,
        fdot_vgb=fdot_vgb,
        names_vgb=names_vgb,
        exclusions=exclusions_vgb,
        output_path=vgb_fit_file,
    )
    analysis.fit_and_plot_power_law_igb(
        fre_igb=fre_igb, fdot_igb=fdot_igb, output_path=igb_fit_file
    )
    analysis.fit_and_plot_power_law_dgb(
        fre_dgb=fre_dgb, fdot_dgb=fdot_dgb, output_path=dgb_fit_file
    )
    analysis.fit_and_plot_all_sources(
        GB=analysis.teams,
        fre_dgb=fre_dgb,
        fdot_dgb=fdot_dgb,
        fre_igb=fre_igb,
        fdot_igb=fdot_igb,
        fre_vgb=fre_vgb,
        fdot_vgb=fdot_vgb,
        names_vgb=names_vgb,
        output_path=all_sources_fit_file,
    )

    vgb_visualization_file = "Figure/Freq_Amp_VGB.png"
    source_types = ["AMCVn", "DWD", "sdB", "UCXB"]
    source_markers = ["x", "o", "*", "s"]
    source_colors = ["blue", "green", "orange", "purple"]

    if "Type" in vgb_catalog.columns:
        type_vgb = vgb_catalog["Type"]
    else:
        raise ValueError("Column 'Type' is missing in the VGB catalog.")

    analysis.plot_vgb_frequency_amplitude(
        GB=analysis.teams,
        Fre_vgb=fre_vgb,
        Amp_vgb=amp_vgb,
        Name_vgb=names_vgb,
        Type_vgb=type_vgb,
        Source_type=source_types,
        Markers=source_markers,
        Colors=source_colors,
        SrcFolder="Figure/",
        output_file=vgb_visualization_file,
    )

    vgb_characteristic_strain_file = "Figure/Strain_VGB.png"
    analysis.plot_characteristic_strain(
        GB=analysis.teams,
        Fre_vgb=fre_vgb,
        Amp_vgb=amp_vgb,
        Name_vgb=names_vgb,
        SNR_vgb=vgb_catalog["SNR"],
        SrcFolder="Figure/",
        Sn=analysis.Sn,
        output_file=vgb_characteristic_strain_file,
    )

    vgb_snr_file = "Figure/SNR_VGB.png"
    analysis.plot_snr_vs_frequency(
        GB=analysis.teams,
        Fre_vgb=fre_vgb,
        SNR_vgb=vgb_catalog["SNR"],
        Name_vgb=names_vgb,
        SrcFolder="Figure/",
        output_file=vgb_snr_file,
    )

    vgb_snr_by_type_file = "Figure/SNR_by_Type.png"
    analysis.plot_snr_vs_frequency_by_type(
        GB=analysis.teams,
        Fre_vgb=fre_vgb,
        SNR_vgb=vgb_catalog["SNR"],
        Name_vgb=names_vgb,
        Type_vgb=type_vgb,
        Source_type=source_types,
        Markers=source_markers,
        Colors=source_colors,
        SrcFolder="Figure/",
        output_file=vgb_snr_by_type_file,
    )

    vgb_sky_positions_file = "Figure/sky_positions_VGB.png"
    analysis.plot_sky_positions(
        GB=analysis.teams,
        Lon_vgb=vgb_catalog["Longitude"],
        Lat_vgb=vgb_catalog["Latitude"],
        Name_vgb=names_vgb,
        Type_vgb=type_vgb,
        Source_type=source_types,
        Markers=source_markers,
        Colors=source_colors,
        SrcFolder="Figure/",
        output_file=vgb_sky_positions_file,
    )
    
    vgb_frequency_derivative_file = "Figure/f_fdot.png"
    analysis.plot_frequency_derivative(
        GB=analysis.teams,
        Fre_vgb=vgb_catalog["Frequency"],
        Fdo_vgb=vgb_catalog["fdot"],
        Name_vgb=vgb_catalog["Name"],
        Type_vgb=vgb_catalog["Type"],
        Source_type=["AMCVn", "DWD", "sdB", "UCXB"],
        Markers=["x", "o", "*", "s"],
        SrcFolder="Figure/",
        output_file=vgb_frequency_derivative_file,
    )
   

if __name__ == "__main__":
    main()
