from GalacticBinaries.Fusion_sandbox import FusionProcessor
from Fusion import FusionProcessor
from gbeval import GBEval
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
print(f"Project root: {PROJECT_ROOT}")
print(f"Workdir: {WORKDIR}")

if __name__ == "__main__":
    workdir = WORKDIR
    src_folder = f"{workdir}/Figures"
    fusion_folder = f"{src_folder}/Fusion"
    load_folder = f"{workdir}/DATA_error_from_posterior"
    output_folder = f"{fusion_folder}/Compile_plots"
    
    
    if not os.path.exists(fusion_folder):
        os.makedirs(fusion_folder)
    
        
    if not os.path.exists(output_folder):
        os.makedirs(output_folder)
        
    Fusion_Folder = fusion_folder#"FusionResults"
    fusion = FusionProcessor(workdir, src_folder, fusion_folder)

    gb_eth = GBEval('eth', workdir)
    breakpoint()
    gb_apc = GBEval('apc-l2it', workdir)
    gb_usa = GBEval('msfc-montana', workdir)
    #gb_aei = GBEval('erebor', workdir)
    #gb_gee = GBEval('Gee-moo', workdir)
    
    #catalogue_GEE = fusion.process_submission(load_folder, gb_gee, "GEE")
    catalogue_APC = fusion.process_submission(load_folder, gb_apc, "APC")
    catalogue_USA = fusion.process_submission(load_folder, gb_usa, "USA")
    catalogue_ETH = fusion.process_submission(load_folder, gb_eth, "ETH")
    #catalogue_AEI = fusion.process_submission(load_folder, gb_aei, "AEI")
    catalogue_INJ = fusion.process_injection(load_folder)
    """
    catalogue_AEI = fusion.load_catalog("AEI_full.csv", gb_aei)
    catalogue_USA = fusion.load_catalog("USA_full.csv", gb_usa)
    catalogue_ETH = fusion.load_catalog("ETH_full.csv", gb_eth)
    catalogue_APC = fusion.load_catalog("APC_full.csv", gb_apc)
    catalogue_GEE = fusion.load_catalog("GEE_full.csv", gb_gee)
    catalogue_INJ = fusion.load_catalog_injection("Full_SNR_reduce.csv", gb_aei)
    """
    
    Nb_std = [5, 3, 2, 1]
    for nstd in Nb_std:   
        path = f"{Fusion_Folder}/{nstd}STD"
        if not os.path.exists(path):
            os.makedirs(path)
    
    Params_sets = [['Frequency'], 
                   ['Frequency', 'Amplitude'],
                   #['Frequency', 'lat', 'lon'],
                   #['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota'],
                   #['Frequency', 'phi'],
                   #['Frequency', 'Pol'],
                   #['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi'],
                   #['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']
                   ]
    
    Folders = ['AEI_USA',
               'AEI_ETH',
               'AEI_INJ',
               #'AEI_APC',
               #'APC_USA',
               #'APC_ETH',
               #'APC_INJ',
               #'ETH_INJ',
               #'USA_ETH',
               #'USA_INJ',
               #'GEE_INJ',
               #'GEE_APC',
               #'GEE_USA',
               #'GEE_ETH',
               #'GEE_AEI'
               ]
            
    Names = [[gb_aei.team, gb_usa.team], 
             [gb_aei.team, gb_eth.team],
             [gb_aei.team, 'Injection'],
             #[gb_aei.team, gb_apc.team],
             #[gb_apc.team, gb_usa.team], 
             #[gb_apc.team, gb_eth.team],
             #[gb_apc.team, 'Injection'],
             #[gb_eth.team, 'Injection'],
             #[gb_usa.team, gb_eth.team],
             #[gb_usa.team, 'Injection'],
             #[gb_gee.team, 'Injection'],
             #[gb_gee.team, gb_apc.team],
             #[gb_gee.team, gb_usa.team],
             #[gb_gee.team, gb_eth.team],
             #[gb_gee.team, gb_aei.team]
             ]

    GB = [[gb_aei, gb_usa],
          [gb_aei, gb_eth],
          [gb_aei, gb_aei],
          #[gb_aei, gb_apc],
          #[gb_apc, gb_usa],
          #[gb_apc, gb_eth],
          #[gb_apc, gb_apc],
          #[gb_eth, gb_eth],
          #[gb_usa, gb_eth],
          #[gb_usa, gb_usa],
          #[gb_gee, gb_gee],
          #[gb_gee, gb_apc],
          #[gb_gee, gb_usa],
          #[gb_gee, gb_eth],
          #[gb_gee, gb_aei]
          ]

    Catalogue = [[catalogue_AEI, catalogue_USA],
                 [catalogue_AEI, catalogue_ETH],
                 [catalogue_AEI, catalogue_INJ],
                 #[catalogue_AEI, catalogue_APC],
                 #[catalogue_APC, catalogue_USA],
                 #[catalogue_APC, catalogue_ETH],
                 #[catalogue_APC, catalogue_INJ],
                 #[catalogue_ETH, catalogue_INJ],
                 #[catalogue_USA, catalogue_ETH],
                 #[catalogue_USA, catalogue_INJ],
                 #[catalogue_GEE, catalogue_INJ],
                 #[catalogue_GEE, catalogue_APC],
                 #[catalogue_GEE, catalogue_USA],
                 #[catalogue_GEE, catalogue_ETH],
                 #[catalogue_GEE, catalogue_AEI]
                 ]

    SubFolder = ['Data', 'Error', 'Overlap', 'Figure', 'VSparams']    

    for nstd in Nb_std:         
        for folder in Folders:
            if not os.path.exists(Fusion_Folder + f'/{nstd}STD/' + folder):
                os.makedirs(Fusion_Folder + f'/{nstd}STD/' + folder)
            for subfolder in SubFolder:
                if not os.path.exists(Fusion_Folder + f'/{nstd}STD/' + folder + '/' + subfolder):
                    os.makedirs(Fusion_Folder + f'/{nstd}STD/' + folder + '/' + subfolder)

    for folder in Folders:
        if not os.path.exists(Fusion_Folder + '/Only/' + folder):
            os.makedirs(Fusion_Folder + '/Only/' + folder)
        for subfolder in SubFolder:
            if not os.path.exists(Fusion_Folder + '/Only/' + folder + '/' + subfolder):
                os.makedirs(Fusion_Folder + '/Only/' + folder + '/' + subfolder)

    Only_value = np.zeros((len(Names)))
    Only_value_SNR = np.zeros((len(Names)))

    for l in range(len(Folders)):
        save_string = '_'.join([params[:3] for params in ['Frequency']]) + '_' + Names[l][0] + '_' + Names[l][1]
        srcload = f"{Fusion_Folder}/Only/{Folders[l]}/Data/{save_string}.csv"
        srcsave = f"{Fusion_Folder}/Only/{Folders[l]}"
        figure_path = f"{srcsave}/Figure/{save_string}.png"
        print('Processing:', Folders[l], ' - Parameter:', 'Frequency')
        print(srcload)
        run_compare = not os.path.exists(srcload)

        if run_compare:
            fusion.compare_catalogs_overlap_Only(
                Catalogue[l][0], Names[l][0], GB[l][0],
                Catalogue[l][1], Names[l][1], GB[l][1],
                ['Frequency'], Folders[l], snrthresh=0, thresh=0
            )
    
            fusion.delatedmultiple(srcload, '1_2')

        Cat_1_2 = pd.read_csv(srcload)

        if run_compare or not os.path.exists(figure_path):
            fusion.make_plot_1_2(srcsave, Catalogue[l][0], Names[l][0], Catalogue[l][1], Names[l][1], Cat_1_2, save_string)

        Only_value[l] = len(Cat_1_2)

    for l in range(len(Folders)):
        save_string = 'SNR_' + '_'.join([params[:3] for params in ['Frequency']]) + '_' + Names[l][0] + '_' + Names[l][1]
        srcload = f"{Fusion_Folder}/Only/{Folders[l]}/Data/{save_string}.csv"
        srcsave = f"{Fusion_Folder}/Only/{Folders[l]}"
        figure_path = f"{srcsave}/Figure/{save_string}.png"

        print('Processing with SNR threshold:', Folders[l], ' - Parameter:', 'Frequency')

        run_compare = not os.path.exists(srcload)

        if run_compare:
            fusion.compare_catalogs_overlap_Only(
                Catalogue[l][0], Names[l][0], GB[l][0],
                Catalogue[l][1], Names[l][1], GB[l][1],
                ['Frequency'], Folders[l], snrthresh=8, thresh=0
            )
            fusion.delatedmultiple(srcload, '1_2')

        Cat_1_2 = pd.read_csv(srcload)

        if run_compare or not os.path.exists(figure_path):
            fusion.make_plot_1_2(srcsave, Catalogue[l][0], Names[l][0], Catalogue[l][1], Names[l][1], Cat_1_2, save_string)

        Only_value_SNR[l] = len(Cat_1_2)

    Nb_binaries = np.zeros((len(Nb_std), len(Names), len(Params_sets)))
    i = 0

    for nstd in Nb_std:           
        for l in range(len(Names)):
            for m in range(len(Params_sets)):
                print(f"N_STD = {nstd}, {Folders[l]} ; : {Params_sets[m]}                            ", end="\r")

                injection = Names[l][1] == 'Injection'
                save_string = '_'.join([params[:3] for params in Params_sets[m]]) + f"_{Names[l][0]}_{Names[l][1]}"
                srcload = f"{Fusion_Folder}/{nstd}STD/{Folders[l]}/Data/{save_string}.csv"
                srcsave = f"{Fusion_Folder}/{nstd}STD/{Folders[l]}"
                figure_path = f"{srcsave}/Figure/{save_string}.png"

                run_compare = not os.path.exists(srcload)

                if run_compare:
                    fusion.compare_catalogs_overlap(
                        Catalogue[l][0], Names[l][0], GB[l][0],
                        Catalogue[l][1], Names[l][1], GB[l][1],
                        Params_sets[m], nstd, Folders[l], thresh=-0.1
                    )
                    fusion.delatedmultiple(srcload, '1_2')

                Cat_1_2 = pd.read_csv(srcload)

                if run_compare or not os.path.exists(figure_path):
                    fusion.make_plot_1_2(srcsave, Catalogue[l][0], Names[l][0], Catalogue[l][1], Names[l][1], Cat_1_2, save_string)

                Nb_binaries[i, l, m] = len(Cat_1_2)
        i += 1

    X_tick = [
        r'$[f, {\cal A}]$',
        r'$[f, {\cal A}, \dot{f}]$',
        r'$[f, {\cal A}, \dot{f}, \lambda, \beta]$',
        r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota]$',
        r'$[f]$',
        r'$[f, \lambda, \beta]$',
        r'$[f, \dot{f}]$',
        r'$[f, \lambda]$',
        r'$[f, \beta]$',
        r'$[f, \iota]$',
        r'$[f, \phi_0]$',
        r'$[f, \Psi]$',
        r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota, \phi_0]$',
        r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota, \phi_0, \Psi]$'
    ]

    X_tick = [
        r'$[f]$',
        r'$[f, {\cal A}]$',
        #r'$[f, \lambda, \beta]$',
        #r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota]$'
    ]

    Max_candidate = [
        len(gb_aei.sub_cat), len(gb_aei.sub_cat), len(gb_aei.sub_cat),
        #len(gb_apc.sub_cat), len(gb_apc.sub_cat), len(gb_apc.sub_cat),
        #len(gb_apc.sub_cat), len(gb_eth.sub_cat), len(gb_usa.sub_cat),
        #len(gb_usa.sub_cat)
    ]
    """
    Max_candidate = [
        len(gb_gee.sub_cat), len(gb_gee.sub_cat), len(gb_gee.sub_cat),
        len(gb_gee.sub_cat), len(gb_gee.sub_cat)
    ]
    """
    Name_subplot = [r'AEI $\cap$ USA',
                    r'AEI $\cap$ ETH',
                    r'AEI $\cap$ INJ',
                    #r'AEI $\cap$ APC',
                    #r'APC $\cap$ USA',
                    #r'APC $\cap$ ETH',
                    #r'APC $\cap$ INJ',
                    #r'ETH $\cap$ INJ',
                    #r'USA $\cap$ ETH',
                    #r'USA $\cap$ INJ',
                    #r'GEE $\cap$ INJ',
                    #r'GEE $\cap$ APC',
                    #r'GEE $\cap$ USA',
                    #r'GEE $\cap$ ETH',
                    #r'GEE $\cap$ AEI'
                    ]   
    fusion.generate_plots(Nb_binaries=Nb_binaries, Max_candidate=Max_candidate, Only_value=Only_value, Only_value_SNR=Only_value_SNR, X_tick=X_tick, Name_subplot=Name_subplot, Nb_std=Nb_std, save_path=output_folder)
    
    Folders = ['AEI_USA_ETH',
               'AEI_ETH_USA'
        #'APC_USA_ETH', 
        #'APC_ETH_USA',
        #'USA_ETH_APC'
    ]

    LoadName = ['AEI_USA',
                'AEI_ETH'
        #'APC_USA', 
        #'APC_ETH',
        #'USA_ETH'
    ]

    GB = [[gb_aei, gb_usa, gb_eth],
          [gb_aei, gb_eth, gb_usa],
        #[gb_apc, gb_usa, gb_eth],
        #[gb_apc, gb_eth, gb_usa],
        #[gb_usa, gb_eth, gb_apc]
    ]

    Names = [[gb_aei.team, gb_usa.team, gb_eth.team],
             [gb_aei.team, gb_eth.team, gb_usa.team],
        #[gb_apc.team, gb_usa.team, gb_eth.team],
        #[gb_apc.team, gb_eth.team, gb_usa.team],
        #[gb_usa.team, gb_eth.team, gb_apc.team]
    ]

    Catalogue = [[catalogue_AEI, catalogue_USA, catalogue_ETH],
                 [catalogue_AEI, catalogue_ETH, catalogue_USA],
        #[catalogue_APC, catalogue_USA, catalogue_ETH],
        #[catalogue_APC, catalogue_ETH, catalogue_USA],
        #[catalogue_USA, catalogue_ETH, catalogue_APC]
    ]
            
    for nstd in Nb_std:         
        for folder in Folders:
            if not os.path.exists(Fusion_Folder + f'/{nstd}STD/{folder}'):
                os.makedirs(Fusion_Folder + f'/{nstd}STD/{folder}')
            for subfolder in SubFolder:
                if not os.path.exists(Fusion_Folder + f'/{nstd}STD/{folder}/{subfolder}'):
                    os.makedirs(Fusion_Folder + f'/{nstd}STD/{folder}/{subfolder}')

    for folder in Folders:
        if not os.path.exists(Fusion_Folder + '/Only/' + folder):
            os.makedirs(Fusion_Folder + '/Only/' + folder)
        for subfolder in SubFolder:
            if not os.path.exists(Fusion_Folder + '/Only/' + folder + '/' + subfolder):
                os.makedirs(Fusion_Folder + '/Only/' + folder + '/' + subfolder)

    Only_value_3SUB = np.zeros((len(Names)))
    Only_value_3SUB_SNR = np.zeros((len(Names)))        
                
    for l in range(len(Folders)):
        name_12 = Names[l][0] + '_' + Names[l][1]
        save_string = '_'.join([params[:3] for params in ['Frequency']]) + '_' + name_12 + '_' + Names[l][2]
        srcload = f"{Fusion_Folder}/Only/{Folders[l]}/Data/{save_string}.csv"
        srcsave = f"{Fusion_Folder}/Only/{Folders[l]}"
        src_catalogue_12 = f"{srcsave[:-4]}/Data/" + '_'.join([params[:3] for params in ['Frequency']]) + f"_{name_12}.csv"
        
        
        print('Only:', Folders[l], ': Frequency')

        if not os.path.exists(srcload):
            fusion.compare_catalogs_overlap_Only_Combine(
                Names[l][0], GB[l][0], Names[l][1], Catalogue[l][2], Names[l][2], GB[l][2],
                ['Frequency'], LoadName[l], Folders[l], snrthresh=0, thresh=0)
        fusion.delatedmultiple(srcload, '12_3')

        Cat_12_3 = pd.read_csv(srcload)
        fusion.make_plot_12_3(srcsave, src_catalogue_12, name_12, Catalogue[l][2], Names[l][2], Cat_12_3, save_string)
        Only_value_3SUB[l] = len(Cat_12_3)

    for l in range(len(Folders)):
        name_12 = Names[l][0] + '_' + Names[l][1]
        save_string = 'SNR_' + '_'.join([params[:3] for params in ['Frequency']]) + '_' + name_12 + '_' + Names[l][2]
        srcload = f"{Fusion_Folder}/Only/{Folders[l]}/Data/{save_string}.csv"
        srcsave = f"{Fusion_Folder}/Only/{Folders[l]}"
        src_catalogue_12 = f"{srcsave[:-4]}/Data/" + 'SNR_' + '_'.join([params[:3] for params in ['Frequency']]) + f"_{name_12}.csv"

        print('Only:', Folders[l], ': Frequency')

        if not os.path.exists(srcload):
            fusion.compare_catalogs_overlap_Only_Combine(
                Names[l][0], GB[l][0], Names[l][1], Catalogue[l][2], Names[l][2], GB[l][2],
                ['Frequency'], LoadName[l], Folders[l], snrthresh=8, thresh=0)
        fusion.delatedmultiple(srcload, '12_3')
        Cat_12_3 = pd.read_csv(srcload)
        fusion.make_plot_12_3(srcsave, src_catalogue_12, name_12, Catalogue[l][2], Names[l][2], Cat_12_3, save_string)
        Only_value_3SUB_SNR[l] = len(Cat_12_3)
            
    Nb_binaries_3SUB = np.zeros((len(Nb_std), len(Names), len(Params_sets)))

    i = 0
    for nstd in Nb_std:           
        for l in range(len(Names)):
            for m in range(len(Params_sets)):
                print(f"N_STD = {nstd}, {Folders[l]} ; : {Params_sets[m]}                            ", end="\r")           
                name_12 = Names[l][0] + '_' + Names[l][1]
                str_param_sets = '_'.join([params[:3] for params in Params_sets[m]])
                save_string = f"{str_param_sets}_{Names[l][0]}_{Names[l][1]}_{Names[l][2]}"
                srcload = f"{Fusion_Folder}/{nstd}STD/{Folders[l]}/Data/{save_string}.csv"
                srcsave = f"{Fusion_Folder}/{nstd}STD/{Folders[l]}"
                src_catalogue_12 = f"{srcsave[:-4]}/Data/{str_param_sets}_{name_12}.csv"
                if not os.path.exists(srcload):
                    fusion.compare_catalogs_overlap_Combine(Names[l][0], GB[l][0], Names[l][1], Catalogue[l][2], Names[l][2], GB[l][2], Params_sets[m], nstd, LoadName[l], Folders[l], 0)
                fusion.delatedmultiple(srcload, '12_3')
                Cat_12_3 = pd.read_csv(srcload)
                fusion.make_plot_12_3(srcsave, src_catalogue_12, name_12, Catalogue[l][2], Names[l][2], Cat_12_3, save_string)

                Nb_binaries_3SUB[i, l, m] = len(Cat_12_3)

        i += 1    
        
    Name_subplot_3SUB = [r'APC $\cap$ USA $\cap$ ETH',
                         r'APC $\cap$ ETH $\cap$ USA',
                         #r'USA $\cap$ ETH $\cap$ APC'
                        ]

    Max_candidate_3SUB = [len(gb_apc.sub_cat),len(gb_apc.sub_cat)]#,len(gb_apc.sub_cat)]     
        
    if not os.path.exists(output_folder): os.makedirs(output_folder)
    fusion.generate_3sub_plots(Nb_binaries_3SUB=Nb_binaries_3SUB, Max_candidate_3SUB=Max_candidate_3SUB, Only_value_3SUB=Only_value_3SUB, Only_value_3SUB_SNR=Only_value_3SUB_SNR, X_tick=X_tick, Name_subplot_3SUB=Name_subplot_3SUB, Nb_std=Nb_std, save_path=output_folder)

    
    
    
    
    
    
