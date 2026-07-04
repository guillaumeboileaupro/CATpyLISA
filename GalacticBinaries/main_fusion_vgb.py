from GalacticBinaries.Fusion_VGB import FusionVGBProcessor
from GalacticBinaries.gbeval import GBEval
import os
import pandas as pd
import numpy as np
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
    src_folder = os.path.join(workdir, "Figures")
    fusion_folder = os.path.join(src_folder, "Mean_FusionL3_Me_Injection")
    SrcFolder = workdir + 'Figures/'
    Fusion_Folder = workdir + '/Figures/FusionVGB'
    output_folder = f"{Fusion_Folder}/Compile_plots"
    fusion_vgb = FusionVGBProcessor(workdir, src_folder, Fusion_Folder)
    Data_folder = workdir+"/DATA_error_from_posterior/"
    os.makedirs(output_folder, exist_ok=True)

    gb_aei = GBEval('erebor', workdir, submitted_noise=True)
    gb_apc = GBEval('apc-l2it', workdir, submitted_noise=True)
    gb_eth = GBEval('eth', workdir, submitted_noise=True)
    gb_usa = GBEval('msfc-montana', workdir, submitted_noise=True)
    gb_gee = GBEval('Gee-moo', workdir, submitted_noise=True)

    npz_file_VGB = pd.read_csv(Data_folder+"VGB_full.csv")  
    catalogue_vgb = fusion_vgb._format_catalog_vgb(npz_file_VGB)    
    catalogue_gee = fusion_vgb.process_submission(Data_folder, gb_gee, "GEE")
    catalogue_apc = fusion_vgb.process_submission(Data_folder, gb_apc, "APC")
    catalogue_usa = fusion_vgb.process_submission(Data_folder, gb_usa, "USA")
    catalogue_eth = fusion_vgb.process_submission(Data_folder, gb_eth, "ETH")
    catalogue_aei = fusion_vgb.process_submission(Data_folder, gb_aei, "AEI")


    """  
    catalogue_vgb = pd.read_csv(workdir+"/DATA_error_from_posterior/VGB_full.csv")
    catalogue_vgb['SNR'] = catalogue_vgb['snr']
    catalogue_aei = fusion_vgb._generate_catalog(gb_aei, 'AEI') #pd.read_csv(workdir+"/DATA_error_from_posterior/AEI_full.csv")
    catalogue_apc = fusion_vgb._generate_catalog(gb_apc, 'apc-l2it') #pd.read_csv(workdir+"/DATA_error_from_posterior/APC_full.csv")
    catalogue_eth = fusion_vgb._generate_catalog(gb_eth, 'eth') #pd.read_csv(workdir+"/DATA_error_from_posterior/ETH_full.csv")
    catalogue_usa = fusion_vgb._generate_catalog(gb_usa, 'msfc-montana') #pd.read_csv(workdir+"/DATA_error_from_posterior/USA_full.csv")
    catalogue_gee = fusion_vgb._generate_catalog(gb_gee, 'Gee-moo') #pd.read_csv(workdir+"/DATA_error_from_posterior/GEE_full.csv")
    print(catalogue_vgb.columns)
    """
    
    Nb_std = [5, 3, 2, 1]

    for nstd in Nb_std:
        output_path = os.path.join(Fusion_Folder, f'{nstd}STD')
        os.makedirs(output_path, exist_ok=True)

    Params_sets = [
        ['Frequency'],
        ['Frequency', 'Amplitude'],
        ['Frequency', 'lat', 'lon'],
        ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota']
    ]

    Folders = ['AEI_VGB',
               'APC_VGB',
               'ETH_VGB',
               'USA_VGB',
               'GEE_VGB']
            
    Names = [['Verification', gb_aei.team],
             ['Verification', gb_apc.team],
             ['Verification', gb_eth.team],
             ['Verification', gb_usa.team],
             ['Verification', gb_gee.team]]

    GB = [[gb_aei,  gb_aei],
          [gb_apc,  gb_apc],
          [gb_eth,  gb_eth],
          [gb_usa,  gb_usa],
          [gb_gee,  gb_gee]] 

    Catalogue = [[catalogue_vgb, catalogue_aei],
                 [catalogue_vgb, catalogue_apc],
                 [catalogue_vgb, catalogue_eth],
                 [catalogue_vgb, catalogue_usa],
                 [catalogue_vgb, catalogue_gee]]
    
        
    SubFolder = ['Data', 'Error', 'Overlap', 'Figure', 'VSparams']

    for nstd in Nb_std:
        for folder in Folders:
            base_path = os.path.join(Fusion_Folder, f'{nstd}STD', folder)
            if not os.path.exists(base_path):
                os.makedirs(base_path)
            for subfolder in SubFolder:
                subfolder_path = os.path.join(base_path, subfolder)
                if not os.path.exists(subfolder_path):
                    os.makedirs(subfolder_path)

    for folder in Folders:
        base_path = os.path.join(Fusion_Folder, 'Only', folder)
        if not os.path.exists(base_path):
            os.makedirs(base_path)
        for subfolder in SubFolder:
            subfolder_path = os.path.join(base_path, subfolder)
            if not os.path.exists(subfolder_path):
                os.makedirs(subfolder_path)    
                
    Only_value_vgb = np.zeros((len(Names)))
    Only_value_vgb_SNR = np.zeros((len(Names)))

    for l in range(len(Folders)):
        save_string = '' + '_'.join([params[:3] for params in ['Frequency']]) + '_' + Names[l][0] + '_' + Names[l][1]
        srcload = f"{Fusion_Folder}/Only/{Folders[l]}/Data/{save_string}.csv"
        srcsave = f"{Fusion_Folder}/Only/{Folders[l]}"
        figure_path = f"{srcsave}/Figure/{save_string}.png"

        print('Only:', Folders[l], ':', 'Frequency')

        run_compare = not os.path.exists(srcload)

        if run_compare:
            fusion_vgb.compare_catalogs_overlap_Only(
                Catalogue[l][0], Names[l][0], GB[l][0],
                Catalogue[l][1], Names[l][1], GB[l][1],
                ['Frequency'], Folders[l], snrthresh=0, thresh=0)
            #fusion_vgb.delatedmultiple(srcload, '1_2')

        fusion_vgb.delatedmultiple(srcload, '1_2')
        fusion_vgb.Cat_1_2 = pd.read_csv(srcload)
        Cat_1_2 = pd.read_csv(srcload)
        if run_compare or not os.path.exists(figure_path):
            fusion_vgb.make_plot_1_2(srcsave, Catalogue[l][0], Names[l][0], Catalogue[l][1], Names[l][1], Cat_1_2, save_string)

        Only_value_vgb[l] = len(Cat_1_2)

    for l in range(len(Folders)):
        save_string = 'SNR_' + '_'.join([params[:3] for params in ['Frequency']]) + '_' + Names[l][0] + '_' + Names[l][1]
        srcload = f"{Fusion_Folder}/Only/{Folders[l]}/Data/{save_string}.csv"
        srcsave = f"{Fusion_Folder}/Only/{Folders[l]}"
        figure_path = f"{srcsave}/Figure/{save_string}.png"

        print('Only (SNR threshold):', Folders[l], ':', 'Frequency')

        run_compare = not os.path.exists(srcload)

        if run_compare:
            fusion_vgb.compare_catalogs_overlap_Only(
                Catalogue[l][0], Names[l][0], GB[l][0],
                Catalogue[l][1], Names[l][1], GB[l][1],
                ['Frequency'], Folders[l], snrthresh=8, thresh=0
            )
            #fusion_vgb.delatedmultiple(srcload, '1_2')
        fusion_vgb.delatedmultiple(srcload, '1_2')
        Cat_1_2 = pd.read_csv(srcload)

        if run_compare or not os.path.exists(figure_path):
            fusion_vgb.make_plot_1_2(srcsave, Catalogue[l][0], Names[l][0], Catalogue[l][1], Names[l][1], Cat_1_2, save_string)

        Only_value_vgb_SNR[l] = len(Cat_1_2)                
                    
    Nb_binaries_vgb = np.zeros((len(Nb_std), len(Names), len(Params_sets)))

    i = 0
    for nstd in Nb_std:           
        for l in range(len(Names)):
            for m in range(len(Params_sets)):
                print('N_STD =', nstd, Folders[l], '; :', Params_sets[m], '                            ', end="\r")
                
                save_string = '_'.join([params[:3] for params in Params_sets[m]]) + '_' + Names[l][0] + '_' + Names[l][1]
                srcload = f"{Fusion_Folder}/{str(nstd)}STD/{Folders[l]}/Data/{save_string}.csv"
                srcsave = f"{Fusion_Folder}/{str(nstd)}STD/{Folders[l]}"
                figure_path = f"{srcsave}/Figure/{save_string}.png"
                
                run_compare = not os.path.exists(srcload)

                if run_compare:
                    fusion_vgb.compare_catalogs_overlap(
                        Catalogue[l][0], Names[l][0], GB[l][0],
                        Catalogue[l][1], Names[l][1], GB[l][1],
                        Params_sets[m], nstd, Folders[l], thresh=-0.1)
                    #fusion_vgb.delatedmultiple(srcload, '1_2')
                fusion_vgb.delatedmultiple(srcload, '1_2')
                Cat_1_2 = pd.read_csv(srcload)

                if run_compare or not os.path.exists(figure_path):
                    fusion_vgb.make_plot_1_2(srcsave, Catalogue[l][0], Names[l][0], Catalogue[l][1], Names[l][1], Cat_1_2, save_string)

                Nb_binaries_vgb[i, l, m] = len(Cat_1_2)

        i += 1          
    """
    X_tick = [r'$[f, {\cal A}]$',
              r'$[f, {\cal A}, \dot{f}]$',
              r'$[f, {\cal A}, \dot{f}, \lambda, \beta]$',
              r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota]$',
              r'$[f]$',
              r'$[f, \lambda, \beta]$',
              r'$[f, \dot{f}]$',
              r'$[f, \lambda]$',
              r'$[f, \beta]$',
              r'$[f, \iota]$',
              #r'$[f, \phi_0]$',
              #r'$[f, \Psi]$',
              #r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota, \phi_0]$',
              #r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota, \phi_0, \Psi]$'
              ] 
    """        
    X_tick = [r'$[f]$',
              r'$[f, {\cal A}]$',
              r'$[f, \lambda, \beta]$',
              r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota]$',] 
    
    Name_subplot_vgb = [r'AEI $\cap$ VGB', r'APC $\cap$ VGB',r'ETH $\cap$ VGB', r'USA $\cap$ VGB', r'GEE $\cap$ VGB']

    Max_candidate_vgb = [36, 36, 36, 36, 36]
    
    fusion_vgb.generate_vgb_plots(Nb_binaries_vgb=Nb_binaries_vgb, Only_value_vgb=Only_value_vgb, Only_value_vgb_SNR=Only_value_vgb_SNR, X_tick=X_tick, Max_candidate_vgb=Max_candidate_vgb, Name_subplot_vgb=Name_subplot_vgb, output_folder=output_folder)

        
              
