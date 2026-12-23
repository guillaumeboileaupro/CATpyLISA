from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class ScientificField:
    key: str
    label: str
    field_type: str
    default: str
    help_text: str
    group: str = ""


@dataclass(frozen=True)
class WorkflowDoc:
    target: str
    title: str
    domain: str
    summary: str
    source_file: str
    primary_class: str
    output_root: str
    doc_page: str
    required_inputs: list[str]
    scientific_notes: list[str]
    supported_overrides: bool = False
    scientific_fields: list[ScientificField] = field(default_factory=list)


WORKFLOW_DOCS: dict[str, WorkflowDoc] = {
    "gb-fusion": WorkflowDoc(
        target="gb-fusion",
        title="Galactic Binary Fusion",
        domain="Galactic Binaries",
        summary="Compare submission catalogs, compute overlaps, and produce fusion outputs for the selected team pairs.",
        source_file="GalacticBinaries/main_fusion.py",
        primary_class="FusionProcessor",
        output_root="Figures/Fusion",
        doc_page="workflow.html",
        required_inputs=[
            "DATA_error_from_posterior/APC_full.csv",
            "DATA_error_from_posterior/USA_full.csv",
            "DATA_error_from_posterior/ETH_full.csv",
            "DATA_error_from_posterior/AEI_full.csv",
            "DATA_error_from_posterior/GEE_full.csv",
            "DATA_error_from_posterior/Full_SNR_reduce.csv",
        ],
        scientific_notes=[
            "The legacy script compares selected team pairs together with the injection catalog.",
            "It produces overlaps on frequency alone and then on frequency plus amplitude.",
            "The original script uses SNR thresholds 0 and 8 for the 'Only' comparisons.",
        ],
        supported_overrides=True,
        scientific_fields=[
            ScientificField("nstd_values", "STD levels", "text", "5,3,2,1", "Comma-separated list of sigma levels to compute.", group="thresholds"),
            ScientificField("only_params", "Only comparison parameters", "text", "Frequency", "Comma-separated parameter list used in the 'Only' branch.", group="parameters"),
            ScientificField("std_param_sets", "STD parameter sets", "textarea", "Frequency\nFrequency,Amplitude", "One parameter set per line, comma-separated.", group="parameters"),
            ScientificField("folder_pairs", "Pair folders", "textarea", "AEI_USA\nAEI_ETH\nAEI_INJ", "One pair folder per line, in execution order.", group="pairing"),
            ScientificField("name_pairs", "Pair labels", "textarea", "AEI,USA\nAEI,ETH\nAEI,Injection", "One label pair per line, matching the folders.", group="pairing"),
            ScientificField("only_snr_threshold", "Only SNR threshold", "text", "8", "SNR threshold used for the second 'Only' pass.", group="thresholds"),
            ScientificField("overlap_threshold", "Overlap threshold", "text", "0", "Threshold passed to compare_catalogs_overlap_Only.", group="thresholds"),
        ],
    ),
    "gb-fusion-vgb": WorkflowDoc(
        target="gb-fusion-vgb",
        title="Galactic Binary VGB Fusion",
        domain="Galactic Binaries",
        summary="Build VGB-focused fusion outputs by combining team submissions with verification binaries.",
        source_file="GalacticBinaries/main_fusion_vgb.py",
        primary_class="FusionProcessorVGB",
        output_root="Figures/FusionVGB",
        doc_page="workflow.html",
        required_inputs=[
            "DATA_error_from_posterior/APC_full.csv",
            "DATA_error_from_posterior/USA_full.csv",
            "DATA_error_from_posterior/ETH_full.csv",
            "DATA_error_from_posterior/AEI_full.csv",
            "DATA_error_from_posterior/GEE_full.csv",
            "DATA_error_from_posterior/VGB_full.csv",
        ],
        scientific_notes=[
            "This workflow focuses on verification-binary matching and the associated figures.",
            "The legacy script still keeps several scientific choices hard-coded.",
        ],
    ),
    "gb-visualization": WorkflowDoc(
        target="gb-visualization",
        title="Galactic Binary Visualization",
        domain="Galactic Binaries",
        summary="Generate the main recovery, completeness, contour, and cross-team visualization figures.",
        source_file="GalacticBinaries/main_visualization.py",
        primary_class="Visualization",
        output_root="Figures/Vizualisation",
        doc_page="GalacticBinaries/Visualization.html",
        required_inputs=[
            "DATA_error_from_posterior/APC_full.csv",
            "DATA_error_from_posterior/USA_full.csv",
            "DATA_error_from_posterior/ETH_full.csv",
            "DATA_error_from_posterior/AEI_full.csv",
            "DATA_error_from_posterior/GEE_full.csv",
        ],
        scientific_notes=[
            "The visualization workflow is broad and produces many plotting branches.",
            "Thresholds and plotted subsets are still mostly fixed in the legacy script.",
        ],
        supported_overrides=True,
        scientific_fields=[
            ScientificField("active_teams", "Active teams", "text", "APC,USA,ETH,AEI", "Comma-separated short team names used to build the evaluator list.", group="scope"),
            ScientificField("submitted_noise", "Submitted noise", "boolean", "true", "Boolean flag passed when creating GBEval instances.", group="switches"),
            ScientificField("run_completeness", "Run completeness plot", "boolean", "true", "Enable `plot_completeness_vs_snr`.", group="switches"),
            ScientificField("plot_completeness_close", "Close completeness figure", "boolean", "false", "Boolean flag forwarded to `plot_completeness_vs_snr`.", group="switches"),
        ],
    ),
    "gb-check-vgb": WorkflowDoc(
        target="gb-check-vgb",
        title="Verification Binary Checking",
        domain="Galactic Binaries",
        summary="Audit VGB recovery, compare teams against VGB and injection catalogs, and generate sky and posterior diagnostics.",
        source_file="GalacticBinaries/main_Check_VGB.py",
        primary_class="CheckVBFusion",
        output_root="Figures/CheckVBFusion",
        doc_page="GalacticBinaries/Check_VGB.html",
        required_inputs=[
            "DATA_error_from_posterior/APC_full.csv",
            "DATA_error_from_posterior/USA_full.csv",
            "DATA_error_from_posterior/ETH_full.csv",
            "DATA_error_from_posterior/AEI_full.csv",
            "DATA_error_from_posterior/GEE_full.csv",
            "LDC2_sangria_training_v2.h5",
        ],
        scientific_notes=[
            "The workflow combines VGB catalogs, posteriors, chains, sky maps, and team-to-team comparisons.",
            "It also reloads precomputed FusionVGB outputs when they exist.",
        ],
        supported_overrides=True,
        scientific_fields=[
            ScientificField("teams", "Teams", "text", "APC,USA,ETH,AEI,GEE", "Comma-separated short team names used throughout the workflow.", group="scope"),
            ScientificField("comparison_cases", "Comparison cases", "text", "f_A,f", "Comma-separated comparison cases loaded from FusionVGB outputs.", group="scope"),
            ScientificField("only_cases", "Only cases", "text", "Only_SNR,Only", "Comma-separated `Only` cases loaded from FusionVGB outputs.", group="scope"),
            ScientificField("run_team_vs_vgb_posteriors", "Run team vs VGB posteriors", "boolean", "true", "Enable posterior comparison plots.", group="switches"),
            ScientificField("run_team_vs_vgb_chains", "Run team vs VGB chains", "boolean", "true", "Enable chain comparison plots.", group="switches"),
            ScientificField("run_team_comparisons", "Run team comparisons", "boolean", "true", "Enable cross-team comparison plots.", group="switches"),
            ScientificField("run_sky_maps", "Run sky maps", "boolean", "true", "Enable sky-position figures.", group="switches"),
        ],
    ),
    "gb-convergence": WorkflowDoc(
        target="gb-convergence",
        title="Convergence Analysis",
        domain="Galactic Binaries",
        summary="Check posterior availability, convergence diagnostics, thresholds, and missing-posterior reports.",
        source_file="GalacticBinaries/main_convergence.py",
        primary_class="ConvergenceAnalysis",
        output_root="Missing_Posteriors",
        doc_page="GalacticBinaries/Convergence.html",
        required_inputs=[
            "DATA_error_from_posterior/APC_full.csv",
            "DATA_error_from_posterior/USA_full.csv",
            "DATA_error_from_posterior/ETH_full.csv",
            "DATA_error_from_posterior/AEI_full.csv",
            "DATA_error_from_posterior/GEE_full.csv",
        ],
        scientific_notes=[
            "The script initializes a convergence analysis and then overrides its parameters before processing.",
            "It checks moving windows, covariance, variance, and convergence thresholds.",
        ],
        supported_overrides=True,
        scientific_fields=[
            ScientificField("initial_nb_std", "Initial Nb_std", "text", "5", "Initial sigma level passed to the constructor.", group="initialization"),
            ScientificField("initial_npart", "Initial Npart", "text", "5", "Initial partition count passed to the constructor.", group="initialization"),
            ScientificField("initial_window_size", "Initial window size", "text", "30", "Initial moving-window size.", group="initialization"),
            ScientificField("analysis_nb_std", "Analysis Nb_std", "text", "3", "Sigma level used after initialization.", group="analysis"),
            ScientificField("analysis_npart", "Analysis Npart", "text", "10", "Partition count used after initialization.", group="analysis"),
            ScientificField("analysis_window_size", "Analysis window size", "text", "50", "Window size used after initialization.", group="analysis"),
            ScientificField("convergence_threshold", "Convergence threshold", "text", "0.1", "Threshold passed to check_convergence.", group="thresholds"),
        ],
    ),
    "gb-gmm": WorkflowDoc(
        target="gb-gmm",
        title="GMM Analysis",
        domain="Galactic Binaries",
        summary="Run Gaussian mixture modeling on selected submission catalogs.",
        source_file="GalacticBinaries/main_gmm.py",
        primary_class="GMM",
        output_root="Figures",
        doc_page="GalacticBinaries/GMM.html",
        required_inputs=["DATA_error_from_posterior/APC_full.csv"],
        scientific_notes=[
            "The current legacy script mainly exercises the APC branch; the other teams are still largely commented out.",
        ],
    ),
    "gb-map-sky": WorkflowDoc(
        target="gb-map-sky",
        title="Sky Map",
        domain="Galactic Binaries",
        summary="Generate sky-localization summaries and map-oriented products across multiple submissions.",
        source_file="GalacticBinaries/main_map_sky.py",
        primary_class="MapSky",
        output_root="Figures",
        doc_page="GalacticBinaries/Map_Sky.html",
        required_inputs=[
            "DATA_error_from_posterior/APC_full.csv",
            "DATA_error_from_posterior/USA_full.csv",
            "DATA_error_from_posterior/ETH_full.csv",
            "DATA_error_from_posterior/AEI_full.csv",
            "DATA_error_from_posterior/GEE_full.csv",
        ],
        scientific_notes=[
            "The script builds a csv_data structure over all five teams and then drives the sky-map routines.",
        ],
    ),
    "gb-normal-test": WorkflowDoc(
        target="gb-normal-test",
        title="Normality Test",
        domain="Galactic Binaries",
        summary="Run normality diagnostics on posterior errors and injection comparisons.",
        source_file="GalacticBinaries/main_normal_test.py",
        primary_class="NormalTestProcessor",
        output_root="Figures",
        doc_page="GalacticBinaries/Normal_Test.html",
        required_inputs=[
            "DATA_error_from_posterior/APC_full.csv",
            "DATA_error_from_posterior/USA_full.csv",
            "DATA_error_from_posterior/ETH_full.csv",
            "DATA_error_from_posterior/AEI_full.csv",
            "DATA_error_from_posterior/INJ_full.csv",
        ],
        scientific_notes=[
            "The script uses selected submission catalogs and injection data to assess distributional behavior.",
        ],
    ),
    "gb-overlap-distrib": WorkflowDoc(
        target="gb-overlap-distrib",
        title="Overlap Distribution",
        domain="Galactic Binaries",
        summary="Generate overlap-distribution figures and the associated summary products.",
        source_file="GalacticBinaries/main_overlap_distrib.py",
        primary_class="OverlapDistribution",
        output_root="Figures/Overlap_distrib",
        doc_page="workflow.html",
        required_inputs=["Figures"],
        scientific_notes=[
            "This workflow writes overlap-distribution outputs under a dedicated figure subdirectory.",
        ],
    ),
    "gb-posterior": WorkflowDoc(
        target="gb-posterior",
        title="Posterior Analysis",
        domain="Galactic Binaries",
        summary="Process posterior chains and compare submissions against reduced IGB/DGB catalogs and injections.",
        source_file="GalacticBinaries/main_posterior.py",
        primary_class="Posterior",
        output_root="Figures",
        doc_page="GalacticBinaries/Posterior.html",
        required_inputs=[
            "DATA_error_from_posterior/APC_full.csv",
            "DATA_error_from_posterior/USA_full.csv",
            "DATA_error_from_posterior/ETH_full.csv",
            "DATA_error_from_posterior/AEI_full.csv",
            "DATA_error_from_posterior/GEE_full.csv",
            "DATA_error_from_posterior/IGB_SNR_7.csv",
            "DATA_error_from_posterior/DGB_SNR_7.csv",
            "Injection/snrmin.npz",
        ],
        scientific_notes=[
            "The workflow couples posterior summaries with reduced IGB/DGB source sets and injection products.",
        ],
    ),
    "gb-prior": WorkflowDoc(
        target="gb-prior",
        title="Prior Analysis",
        domain="Galactic Binaries",
        summary="Generate prior-related analyses and visual summaries from evaluator objects.",
        source_file="GalacticBinaries/main_prior.py",
        primary_class="Prior",
        output_root="Figures",
        doc_page="GalacticBinaries/Prior.html",
        required_inputs=["Figures"],
        scientific_notes=[
            "The entrypoint mostly relies on prior construction derived from evaluator objects inside the script.",
        ],
    ),
    "gb-residual": WorkflowDoc(
        target="gb-residual",
        title="Residual Dashboard",
        domain="Galactic Binaries",
        summary="Build residual dashboards and frequency-domain residual products from Sangria data.",
        source_file="GalacticBinaries/main_residual.py",
        primary_class="ResidualAnalyzer",
        output_root="Figures",
        doc_page="workflow.html",
        required_inputs=["LDC2_sangria_training_v2.h5"],
        scientific_notes=[
            "The workflow is tightly coupled to the Sangria training HDF5 content and residual plotting routines.",
        ],
    ),
    "gb-sangria-analysis": WorkflowDoc(
        target="gb-sangria-analysis",
        title="Sangria Analysis",
        domain="Galactic Binaries",
        summary="Generate VGB, IGB, and DGB catalogs from Sangria and then produce strain, SNR, sky, and fdot visual analyses.",
        source_file="GalacticBinaries/main_Sangria_Analysis.py",
        primary_class="SangriaAnalysis",
        output_root="Figures/Sangria",
        doc_page="workflow.html",
        required_inputs=[
            "LDC2_sangria_training_v2.h5",
            "DATA_error_from_posterior/VGB_full.csv",
            "DATA_error_from_posterior/IGB_SNR_reduce.csv",
            "DATA_error_from_posterior/DGB_SNR_reduce.csv",
        ],
        scientific_notes=[
            "The script builds reduced DGB and IGB catalogs and then runs several source-population visualizations.",
            "The VGB power-law fits exclude selected source names by default.",
        ],
        supported_overrides=True,
        scientific_fields=[
            ScientificField("dgb_snr_threshold", "DGB SNR threshold", "text", "7", "Threshold used when reducing the DGB catalog from Sangria.", group="thresholds"),
            ScientificField("vgb_exclusions", "Excluded VGB names", "textarea", "4U1820-30\nESCet\nZTFj2243", "One excluded VGB name per line for the power-law fit.", group="scope"),
        ],
    ),
    "gb-submission": WorkflowDoc(
        target="gb-submission",
        title="Submission Merger",
        domain="Galactic Binaries",
        summary="Merge and reweight submission posteriors into combined outputs.",
        source_file="GalacticBinaries/main_submission.py",
        primary_class="SubmissionMerger",
        output_root="Figures/Merge",
        doc_page="workflow.html",
        required_inputs=["DATA_error_from_posterior"],
        scientific_notes=[
            "The notebook-driven workflow starts from an existing Fusion match table, selects one row, extracts the two posterior PDFs, and only then performs the merge.",
            "The reference notebook uses folder_name='APC_USA', nstd=1, params_set=['Frequency', 'Amplitude'], and row 57 of the STD fusion table.",
            "Outputs are written under Figures/Merge for results, summaries, density plots, histograms, and combined figures.",
        ],
        supported_overrides=True,
        scientific_fields=[
            ScientificField("team_a", "GBEval A team", "text", "APC", "Team loaded as gb1 before reading the fusion row and the posterior PDF.", group="scope"),
            ScientificField("team_b", "GBEval B team", "text", "USA", "Team loaded as gb2 before reading the fusion row and the posterior PDF.", group="scope"),
            ScientificField("folder_name", "Fusion folder name", "text", "APC_USA", "Folder used both to load the Fusion STD table and to save the merged outputs.", group="scope"),
            ScientificField("nstd", "Fusion STD level", "text", "1", "STD level used in merger.load_fusion_data(..., 'STD').", group="thresholds"),
            ScientificField("params_set", "Fusion parameter set", "text", "Frequency,Amplitude", "Parameter set used to build the Fusion CSV filename before extracting Index_cat_1 and Index_cat_2.", group="parameters"),
            ScientificField("fusion_row_index", "Selected fusion row", "text", "57", "Row of the Fusion STD dataframe. The workflow reads Index_cat_1 and Index_cat_2 from this row.", group="analysis"),
            ScientificField("run_unweighted", "Run notebook flat branch", "boolean", "true", "Run the baseline branch with apply_reweighting=False and prior_label='flat'.", group="switches"),
            ScientificField("run_reweighted", "Run notebook reweighted branch", "boolean", "true", "Run the second notebook branch with apply_reweighting=True.", group="switches"),
            ScientificField("use_dynamic_prior", "Use submission-A dynamic prior", "boolean", "true", "When enabled, merge_submissions(..., use_dynamic_prior=True) builds the Gaussian prior from submission A.", group="switches"),
            ScientificField("save_density_plot", "Write density figure", "boolean", "true", "Call merger.plot_density for the active branch.", group="switches"),
            ScientificField("save_histogram_plot", "Write histogram figure", "boolean", "true", "Call merger.plot_histogram for the active branch.", group="switches"),
            ScientificField("save_combined_figures", "Write combined summary figure", "boolean", "true", "Call merger.save_figures for the active branch.", group="switches"),
        ],
    ),
    "mbhb-catalog": WorkflowDoc(
        target="mbhb-catalog",
        title="MBHB Catalog Builder",
        domain="Massive Black Hole Binaries",
        summary="Load MBHB team catalogs, save them into the workdir, and manage injection-catalog augmentation.",
        source_file="MassiveBinariesBlackHoles/main_mbhb_catalog.py",
        primary_class="MBHBCatalogHandler",
        output_root="DATA_error_from_posterior",
        doc_page="MassiveBinariesBlackHoles/mbhb_catalog_handler.html",
        required_inputs=["DATA_error_from_posterior"],
        scientific_notes=[
            "The current script also builds a synthetic FAKE catalog for handler tests.",
            "It injects placeholder parameters and appends a synthetic binary to the injection catalog.",
        ],
    ),
    "mbhb-fusion": WorkflowDoc(
        target="mbhb-fusion",
        title="MBHB Fusion",
        domain="Massive Black Hole Binaries",
        summary="Compare MBHB catalogs across team pairs and injections, at 1-day and multi-sigma levels, then plot recovery summaries.",
        source_file="MassiveBinariesBlackHoles/main_mbhb_fusion.py",
        primary_class="MBHBCatalogProcessor",
        output_root="Figures/FusionMBHB",
        doc_page="MassiveBinariesBlackHoles/mbhbCatalogFusion.html",
        required_inputs=["Figures"],
        scientific_notes=[
            "The workflow first compares Deltat-based products at 1 day and then runs overlaps on larger parameter sets.",
            "The legacy script uses SNR thresholds 0 and 8 at 1 day and a multi-parameter overlap threshold of -0.1.",
        ],
        supported_overrides=True,
        scientific_fields=[
            ScientificField("nstd_values", "STD levels", "text", "1,2,3,5", "Comma-separated list of sigma levels to compute.", group="thresholds"),
            ScientificField("day1_params", "1-day parameters", "text", "Deltat", "Comma-separated parameter list for the 1-day comparison.", group="parameters"),
            ScientificField("day1_snr_threshold", "1-day SNR threshold", "text", "8", "Threshold for the SNR-tagged 1-day comparison.", group="thresholds"),
            ScientificField("overlap_threshold", "Overlap threshold", "text", "-0.1", "Threshold passed to compare_catalogs_overlap.", group="thresholds"),
            ScientificField("folder_pairs", "Pair folders", "textarea", "APC_USA\nAPC_AEI\nAPC_INJ\nAEI_INJ\nUSA_AEI\nUSA_INJ\nGEE_INJ\nGEE_APC\nGEE_USA\nGEE_AEI", "One pair folder per line.", group="pairing"),
            ScientificField("name_pairs", "Pair labels", "textarea", "APC,USA\nAPC,AEI\nAPC,Injection\nAEI,Injection\nUSA,AEI\nUSA,Injection\nGEE,Injection\nGEE,APC\nGEE,USA\nGEE,AEI", "One label pair per line, matching the folders.", group="pairing"),
            ScientificField("param_sets", "Parameter sets", "textarea", "Deltat\nDeltat,dist\nDeltat,beta\nDeltat,lambda\nDeltat,beta,lambda\nDeltat,m1\nDeltat,m2\nDeltat,m1,m2\nDeltat,chi1\nDeltat,chi2\nDeltat,chi1,chi2\nDeltat,beta,lambda,m1,m2\nDeltat,beta,lambda,chi1,chi2\nDeltat,beta,lambda,m1,m2,chi1,chi2\nDeltat,dist,beta,lambda,m1,m2,chi1,chi2\nDeltat,m1,m2,chi1,chi2", "One parameter set per line, comma-separated.", group="parameters"),
        ],
    ),
    "mbhb-visualization": WorkflowDoc(
        target="mbhb-visualization",
        title="MBHB Visualization",
        domain="Massive Black Hole Binaries",
        summary="Generate MBHB visualization suites for masses, spins, sky position, phase, polarization, and cross-submission comparisons.",
        source_file="MassiveBinariesBlackHoles/main_visualization_mbhb.py",
        primary_class="VisualizationMBHB",
        output_root="Figures/MBHB",
        doc_page="MassiveBinariesBlackHoles/visualization_mbhb.html",
        required_inputs=["LDC2_sangria_training_v2.h5", "Figures/MBHB"],
        scientific_notes=[
            "The workflow iterates over APC, USA, AEI, and GEE and builds both team-level and global visual summaries.",
        ],
        supported_overrides=True,
        scientific_fields=[
            ScientificField("teams", "Teams", "text", "APC,USA,AEI,GEE", "Comma-separated short team names used in the visualization loop.", group="scope"),
            ScientificField("run_confidence_contours", "Run confidence contours", "boolean", "true", "Enable the per-source contour generation loop.", group="switches"),
            ScientificField("run_team_plots", "Run team plots", "boolean", "true", "Enable team-level mass, sky, spin, and phase plots.", group="switches"),
            ScientificField("run_global_plots", "Run global plots", "boolean", "true", "Enable global MBHB summary plots.", group="switches"),
            ScientificField("run_cross_submission_plots", "Run cross-submission plots", "boolean", "true", "Enable team and global cross-submission plots.", group="switches"),
        ],
    ),
}


def workflow_doc(target: str) -> WorkflowDoc | None:
    return WORKFLOW_DOCS.get(target)
