from Normal_Test import NormalTestProcessor
from gbeval import GBEval

if __name__ == "__main__":

    workdir = "/home/gboileau/Documents/Postdoc/Data"
    src_folder = f"{workdir}/Figures/Normal"
    load_data_folder = f"{workdir}/DATA_error_from_posterior/"
    if not os.path.exists(src_folder): os.makedirs(src_folder)
    if not os.path.exists(load_data_folder): os.makedirs(load_data_folder)
        
    processor = NormalTestProcessor(workdir, src_folder, load_data_folder)

    teams = ["apc-l2it", "msfc-montana", "eth", "erebor", "Gee-moo"]
    gb_objects = {team: GBEval(team, workdir, submitted_noise=True) for team in teams}

    for team, gb in gb_objects.items():
        processor.process_submission(gb, team)

    i_inj = 0 
    processor.plot_posteriors(i_inj, gb_objects)
    
    gb_apc = gb_objects["apc-l2it"]
    df_inj = processor.process_injection_data(gb_apc)
    
    team_name = "apc-l2it"
    cat = pd.read_csv(f"{load_data_folder}/{team_name}_full.csv")
    index_cat = 0
    stats_df = processor.data_set_stat(cat, index_cat, team_name)
    print(stats_df)

    i_inj = 0
    processor.posteriors("Frequency", 0, gb_objects["apc-l2it"], pd.read_csv(f"{load_data_folder}/apc-l2it_full.csv"),
                         "apc-l2it", i_inj, None, pd.read_csv(f"{load_data_folder}/INJ_full.csv"), "Injection", src_folder)

    processor.traces("Frequency", 0, gb_objects["apc-l2it"], pd.read_csv(f"{load_data_folder}/apc-l2it_full.csv"),
                     "apc-l2it", i_inj, None, pd.read_csv(f"{load_data_folder}/INJ_full.csv"), "Injection", src_folder)
    processor.paramsposterior(1, "APC", "USA", 0, 1220)  
    processor.paramsposterior_withhtmlplot("USA", 7683, "ETH", 5564)
    processor.paramsposterior_withhtmlplot("APC", 5279, "APC", 5279)
    processor.params_trace(1, "APC", "USA", 0, 1220)
    processor.params_trace_withhtmlplot("USA", 7683, "ETH", 5564)            

    dataframes = [
        pd.read_csv(f"{load_data_folder}/{team}_full.csv") for team in ["APC", "USA", "ETH", "AEI"]
    ]

    for gb, dataframe in zip(gb_objects.values(), dataframes):
        processor.plot_mean_over_std(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Recommendation")
        )
        processor.plot_shapiro_test(
            gb=gb,
            stats=[dataframe[f'Shapiro_stats_{param}'] for param in processor.params],
            pvalues=[dataframe[f'Shapiro_pvalue_{param}'] for param in processor.params],
            save_folder=os.path.join(src_folder, "Shapiro")
        ) 
        processor.plot_shapiro_with_snr(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Shapiro_SNR")
        )
        nb_shap = processor.plot_shapiro_above_threshold(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Shapiro_Up005")
        )
        print(f"Submission {gb.team}: Candidates above threshold per parameter: {nb_shap}")
        processor.plot_shapiro_above_threshold_with_snr(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Shapiro_Up005_SNR")
        )
        processor.plot_shapiro_params_above_threshold(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Shapiro_Up005_Params")
        )
        processor.plot_kolmogorov_smirnov(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Kolmogorov")
        )   
        processor.plot_kolmogorov_with_snr(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Kolmogorov")
        )        
        nb_kolmo = processor.plot_kolmogorov_above_threshold(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Kolmogorov_Up005")
        )
        print(f"Submission {gb.team}: Candidates above threshold per parameter: {nb_kolmo}")
        processor.plot_kolmogorov_params_above_threshold(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Kolmogorov_Up005_Params")
        )        
        processor.plot_agostino_pearson(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Agostino")
        )  
        processor.plot_agostino_pvalues(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Agostino")
        )        
        processor.plot_agostino_with_params(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Agostino")
        )        
        processor.plot_agostino_snr(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Agostino")
        )        
        nb_agostino = processor.plot_agostino_with_snr(
            gb=gb,
            dataframe=dataframe,
            save_folder=os.path.join(src_folder, "Agostino")
        )
        print(f"Nb candidates passing Agostino-Pearson test for {gb.team}: {nb_agostino}")
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
        
                  
