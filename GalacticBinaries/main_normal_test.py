from GalacticBinaries.Normal_Test import NormalTestProcessor
from GalacticBinaries.gbeval import GBEval
import pandas as pd
import os
import yaml 

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

if __name__ == "__main__":

    workdir = WORKDIR
    src_folder = f"{workdir}/Figures/Normal"
    load_data_folder = f"{workdir}/DATA_error_from_posterior/"
    if not os.path.exists(src_folder): os.makedirs(src_folder)
    if not os.path.exists(load_data_folder): os.makedirs(load_data_folder)
        
    processor = NormalTestProcessor(workdir, src_folder, load_data_folder, True)

    teams = ["apc-l2it", "msfc-montana", "eth", "erebor", "Gee-moo"]
    gb_objects = {team: GBEval(team, workdir, submitted_noise=True) for team in teams}

    for team in teams:
        gb_objects[team].load_from_workspace()

        if not gb_objects[team].is_loaded:
            raise RuntimeError(f"Workspace loading failed for {team}. Data is missing or corrupted.")

    for team, gb in gb_objects.items():
        processor.process_submission(gb, team)

    i_inj = 0 
    processor.plot_posteriors(gb_objects, i_inj)
    
    gb_apc = gb_objects["apc-l2it"]
    df_inj = processor.process_injection_data(gb_apc)
    
    team_name = "APC"
    
    cat = pd.read_csv(f"{load_data_folder}{team_name}_full.csv")
    catinj = pd.read_csv(f"{load_data_folder}/INJ_full.csv")
    index_cat = 0
    stats_df = processor.data_set_stat(cat, index_cat, team_name)

    i_inj = 0
    save_src = src_folder + '/Posteriors_apc-l2it_Injection_0_Frequency.png'
    processor.posteriors(r'$[f]$', 0, gb_objects["apc-l2it"], cat, "apc-l2it", i_inj, None, catinj, "Injection", save_src)
    save_src = src_folder + '/Trace_apc-l2it_Injection_0_Frequency.png'
    processor.traces(r'$[f]$', 0, gb_objects["apc-l2it"], cat, "apc-l2it", i_inj, None, catinj, "Injection", save_src)
    
    processor.paramsposterior(1, "APC", "USA", 0, 1220)  
    processor.paramsposterior_withhtmlplot("USA", 7683, "ETH", 5564)
    processor.paramsposterior_withhtmlplot("APC", 5279, "APC", 5279)
    processor.params_trace(1, "APC", "USA", 0, 1220)
    processor.params_trace_withhtmlplot("USA", 7683, "ETH", 5564)            

    dataframes = [pd.read_csv(f"{load_data_folder}/{team}_full.csv") for team in ["APC", "USA", "ETH", "AEI"]]

    for gb, dataframe in zip(gb_objects.values(), dataframes):
    
        processor.plot_mean_over_std(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Recommendation"))
        
        processor.plot_shapiro_test(gb=gb, stats=[dataframe[f'Shapiro_stats_{param}'] for param in processor.params_full], pvalues=[dataframe[f'Shapiro_pvalue_{param}'] for param in processor.params_full], save_folder=os.path.join(src_folder, "Shapiro")) 

        processor.plot_shapiro_with_snr(gb=gb, stats=[dataframe[f'Shapiro_stats_{param}'] for param in processor.params_full], pvalues=[dataframe[f'Shapiro_pvalue_{param}'] for param in processor.params_full], snr = dataframe['SNR'], save_folder=os.path.join(src_folder, "Shapiro_SNR"))
        
        nb_shap = processor.plot_shapiro_above_threshold(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Shapiro_Up005"))
        
        print(f"Submission {gb.team}: Candidates above threshold per parameter: {nb_shap}")
        
        processor.plot_shapiro_above_threshold_with_snr(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Shapiro_Up005_SNR"))
            
        processor.plot_shapiro_params_above_threshold(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Shapiro_Up005_Params"))
            
        #processor.plot_kolmogorov_smirnov(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Kolmogorov"))    
            
        #p#rocessor.plot_kolmogorov_with_snr(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Kolmogorov"))    
            
        #nb_kolmo = processor.plot_kolmogorov_above_threshold(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Kolmogorov_Up005"))
            
        #print(f"Submission {gb.team}: Candidates above threshold per parameter: {nb_kolmo}")
        
        processor.plot_kolmogorov_params_above_threshold(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Kolmogorov_Up005_Params"))    
                
        processor.plot_agostino_pearson(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Agostino"))  
            
        processor.plot_agostino_pvalues(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Agostino"))        
            
        processor.plot_agostino_with_params(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Agostino"))   
                 
        processor.plot_agostino_snr(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Agostino"))   
                 
        nb_agostino = processor.plot_agostino_with_snr(gb=gb, dataframe=dataframe, save_folder=os.path.join(src_folder, "Agostino"))
        print(f"Nb candidates passing Agostino-Pearson test for {gb.team}: {nb_agostino}")
         
