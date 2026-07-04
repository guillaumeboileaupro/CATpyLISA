import os
import yaml
import numpy as np
import pandas as pd
from catpylisa.mbhbs.mbhbCatalogFusion import MBHBCatalogProcessor
from catpylisa.mbhbs.mbhbeval import MBHBEval
import logging
logging.getLogger("matplotlib").setLevel(logging.ERROR)

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")

with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)

WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")

if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

Nb_std = [1, 2, 3, 5]
Folders = ['APC_USA', 'APC_AEI', 'APC_INJ', 'AEI_INJ', 'USA_AEI', 'USA_INJ', 'GEE_INJ', 'GEE_APC', 'GEE_USA', 'GEE_AEI']
SubFolder = ['Data', 'Error', 'Overlap', 'Figure', 'VSparams']
src_apc_data = "/apc-l2it/APC_L2IT_noise_MBHBs/Noise_MBHBs/"
mbhb_apc = MBHBEval('apc-l2it', WORKDIR+src_apc_data, submitted_noise=True)
mbhb_apc.load_from_workspace()
mbhb_usa = MBHBEval('msfc-montana', WORKDIR, submitted_noise=True)
mbhb_usa.load_from_workspace()
mbhb_aei = MBHBEval('erebor', WORKDIR, submitted_noise=True)
mbhb_aei.load_from_workspace()
mbhb_gee = MBHBEval('Gee-moo', WORKDIR, submitted_noise=True)
mbhb_gee.load_from_workspace()

Names = [[mbhb_apc.team, mbhb_usa.team], 
         [mbhb_apc.team, mbhb_aei.team], 
         [mbhb_apc.team, 'Injection'],
         [mbhb_aei.team, 'Injection'], 
         [mbhb_usa.team, mbhb_aei.team], 
         [mbhb_usa.team, 'Injection'],
         [mbhb_gee.team, 'Injection'], 
         [mbhb_gee.team, mbhb_apc.team], 
         [mbhb_gee.team, mbhb_usa.team], 
         [mbhb_gee.team, mbhb_aei.team]]

MBHB = [[mbhb_apc, mbhb_usa], 
        [mbhb_apc, mbhb_aei], 
        [mbhb_apc, mbhb_apc], 
        [mbhb_aei, mbhb_aei], 
        [mbhb_usa, mbhb_aei], 
        [mbhb_usa, mbhb_usa], 
        [mbhb_gee, mbhb_gee], 
        [mbhb_gee, mbhb_apc], 
        [mbhb_gee, mbhb_usa], 
        [mbhb_gee, mbhb_aei]] 

Params_sets = [['Deltat'], 
               ['Deltat', 'dist'],
               ['Deltat', 'beta'],
               ['Deltat', 'lambda'],                               
               ['Deltat', 'beta', 'lambda'],
               ['Deltat', 'm1'], 
               ['Deltat', 'm2'],  
               ['Deltat', 'm1', 'm2'],                 
               ['Deltat', 'chi1'], 
               ['Deltat', 'chi2'],      
               ['Deltat', 'chi1','chi2'], 
               ['Deltat', 'beta', 'lambda', 'm1', 'm2'],
               ['Deltat', 'beta', 'lambda', 'chi1', 'chi2'], 
               ['Deltat', 'beta', 'lambda', 'm1', 'm2', 'chi1', 'chi2'],   
               ['Deltat', 'dist', 'beta', 'lambda', 'm1', 'm2', 'chi1', 'chi2'],
               ['Deltat', 'm1', 'm2', 'chi1', 'chi2'],]
               

if __name__ == "__main__":
    print(f"Project root: {PROJECT_ROOT}")
    print(f"Workdir: {WORKDIR}")

    processor = MBHBCatalogProcessor(workdir=WORKDIR)

    Catalogue_APC = processor.process_single_mbhb(mbhb_apc, "APC")
    Catalogue_USA = processor.process_single_mbhb(mbhb_usa, "USA")
    Catalogue_AEI = processor.process_single_mbhb(mbhb_aei, "AEI")
    Catalogue_GEE = processor.process_single_mbhb(mbhb_gee, "GEE")
    Catalogue_INJ = processor.process_injection_mbhb(mbhb_apc)

    Catalogue = [[Catalogue_APC, Catalogue_USA],
                 [Catalogue_APC, Catalogue_AEI],
                 [Catalogue_APC, Catalogue_INJ],
                 [Catalogue_AEI, Catalogue_INJ],
                 [Catalogue_USA, Catalogue_AEI],
                 [Catalogue_USA, Catalogue_INJ],
                 [Catalogue_GEE, Catalogue_INJ],
                 [Catalogue_GEE, Catalogue_APC],
                 [Catalogue_GEE, Catalogue_USA],
                 [Catalogue_GEE, Catalogue_AEI]]


    for nstd in Nb_std:
        fusion_path = os.path.join(WORKDIR, 'Figures/FusionMBHB', f"{nstd}STD")
        if not os.path.exists(fusion_path):
            os.makedirs(fusion_path)

        for folder in Folders:
            folder_path = os.path.join(fusion_path, folder)
            if not os.path.exists(folder_path):
                os.makedirs(folder_path)
            for subfolder in SubFolder:
                subfolder_path = os.path.join(folder_path, subfolder)
                if not os.path.exists(subfolder_path):
                    os.makedirs(subfolder_path)

    for folder in Folders:
        day_path = os.path.join(WORKDIR, 'Figures/FusionMBHB', "1Day", folder)
        if not os.path.exists(day_path):
            os.makedirs(day_path)
        for subfolder in SubFolder:
            subfolder_path = os.path.join(day_path, subfolder)
            if not os.path.exists(subfolder_path):
                os.makedirs(subfolder_path)

    Day1_value = np.zeros(len(Folders))
    Day1_value_SNR = np.zeros(len(Folders))

    for l in range(len(Folders)):
        save_string = '_'.join([param[:3] for param in ['Deltat']]) + '_' + Names[l][0] + '_' + Names[l][1]
        srcload = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", Folders[l], "Data", f"{save_string}.csv")
        print("1Day :", Folders[l], ":", "Deltat")

        if not os.path.exists(srcload):
            processor.compare_catalogs_overlap_day(Catalogue[l][0], Names[l][0], MBHB[l][0], Catalogue[l][1], Names[l][1], MBHB[l][1],['Deltat'], Folders[l], os.path.join(WORKDIR, "Figures/FusionMBHB"), snr_thresh=0, thresh=0)
        else:
            #processor.delatedmultiple(srcload, "1_2")
            srcsave = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", Folders[l])
            Cat_1_2 = pd.read_csv(srcload)
            #processor.make_plot_1_2(srcsave, Catalogue[l][0], Names[l][0], Catalogue[l][1], Names[l][1], Cat_1_2, save_string)
            Day1_value[l] = len(Cat_1_2)

    for l in range(len(Folders)):
        save_string = "SNR_" + '_'.join([param[:3] for param in ['Deltat']]) + '_' + Names[l][0] + '_' + Names[l][1]
        srcload = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", Folders[l], "Data", f"{save_string}.csv")
        print("1Day :", Folders[l], ":", "Deltat")

        if not os.path.exists(srcload):
            processor.compare_catalogs_overlap_day(Catalogue[l][0], Names[l][0], MBHB[l][0], Catalogue[l][1], Names[l][1], MBHB[l][1], ['Deltat'], Folders[l], os.path.join(WORKDIR, "Figures/FusionMBHB"), snr_thresh=8, thresh=0)
        else:
            #processor.delatedmultiple(srcload, "1_2")
            srcsave = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", Folders[l])
            #Cat_1_2 = pd.read_csv(srcload)
            Day1_value_SNR[l] = len(Cat_1_2)
            
    Nb_binaries = np.zeros((len(Nb_std), len(Names), len(Params_sets)))
    i = 0

    for nstd in Nb_std:           
        for l in range(len(Names)):
            for m in range(len(Params_sets)):
                print('N_STD =', nstd, Folders[l], '; :', Params_sets[m], '                            ', end="\r")
                
                injection = Names[l][1] == 'Injection'
                save_string = '_'.join([params[:3] for params in Params_sets[m]]) + '_' + Names[l][0] + '_' + Names[l][1]
                srcload = os.path.join(WORKDIR, "Figures/FusionMBHB", f"{nstd}STD", Folders[l], "Data", f"{save_string}.csv")
                srcsave = os.path.join(WORKDIR, "Figures/FusionMBHB", f"{nstd}STD", Folders[l])
                
                if not os.path.exists(srcload):
                    print('N_STD =', nstd, Folders[l], '; :', Params_sets[m], '                            ', end="\r")
                    processor.compare_catalogs_overlap(Catalogue[l][0], Names[l][0], MBHB[l][0], Catalogue[l][1], Names[l][1], MBHB[l][1], Params_sets[m], nstd, Folders[l], os.path.join(WORKDIR, "Figures/FusionMBHB"), thresh=-0.1)
                else:
                    #processor.delatedmultiple(srcload, '1_2')
                    Cat_1_2 = pd.read_csv(srcload)
                    if len(Cat_1_2) == 0:
                        Nb_binaries[i, l, m] = len(Cat_1_2)
                    else:
                        #processor.make_plot_1_2(srcsave, Catalogue[l][0], Names[l][0], Catalogue[l][1], Names[l][1], Cat_1_2, save_string)
                        Nb_binaries[i, l, m] = len(Cat_1_2)
        i += 1
            
    X_tick = [r'$[\Delta_t]$', 
              r'$[\Delta_t, D_L]$',
              r'$[\Delta_t, \beta]$',
              r'$[\Delta_t, \lambda]$',                               
              r'$[\Delta_t, \beta, \lambda]$',
              r'$[\Delta_t, M_1]$',
              r'$[\Delta_t, M_2]$', 
              r'$[\Delta_t, M_1, M_2]$',               
              r'$[\Delta_t, \chi_1]$',
              r'$[\Delta_t, \chi_2]$',      
              r'$[\Delta_t, \chi_1, \chi_2]$',                                          
              r'$[\Delta_t, \beta, \lambda, M_1, M_2]$',
              r'$[\Delta_t, \beta, \lambda, \chi_1, \chi_2]$', 
              r'$[\Delta_t, \beta, \lambda, M_1, M_2, \chi_1, \chi_2]$', 
              r'$[\Delta_t, D_L, \beta, \lambda, M_1, M_2, \chi_1, \chi_2]$',                              
              r'$[\Delta_t, M_1, M_2, \chi_1, \chi_2]$',]

    Color = ['blue', 'red', 'green', 'black']

    Name_subplot = [r'APC $\cap$ USA',
                    r'APC $\cap$ AEI',
                    r'APC $\cap$ INJ',
                    r'AEI $\cap$ INJ',
                    r'USA $\cap$ AEI',
                    r'USA $\cap$ INJ',
                    r'GEE $\cap$ INJ',
                    r'GEE $\cap$ APC',
                    r'GEE $\cap$ USA',
                    r'GEE $\cap$ AEI']

    Max_candidate = [len(mbhb_apc.sub_cat), 
                     len(mbhb_apc.sub_cat), 
                     len(mbhb_apc.sub_cat),
                     len(mbhb_aei.sub_cat), 
                     len(mbhb_usa.sub_cat), 
                     len(mbhb_usa.sub_cat),
                     len(mbhb_apc.sub_cat), 
                     len(mbhb_aei.sub_cat), 
                     len(mbhb_usa.sub_cat),
                     len(mbhb_usa.sub_cat)]

    output_path = os.path.join(WORKDIR, "Figures/FusionMBHB", "Compile_plots")
    if not os.path.exists(output_path): os.makedirs(output_path)
    processor.plot_nb_candidates(Nb_binaries, Nb_std, X_tick, Day1_value, Day1_value_SNR, Name_subplot, Color, output_path)
    processor.plot_relative_recovery(Nb_binaries, Max_candidate, Nb_std, X_tick, Day1_value, Day1_value_SNR, Name_subplot, Color, output_path)

    Folders = ['APC_USA_AEI', 
               'APC_AEI_USA',
               'USA_AEI_APC']
           
    LoadName = ['APC_USA', 
                'APC_AEI',
                'USA_AEI']           

    MBHB = [[mbhb_apc,  mbhb_usa, mbhb_aei],
            [mbhb_apc,  mbhb_aei, mbhb_usa],
            [mbhb_usa,  mbhb_aei, mbhb_apc]] 
         
    Names = [[mbhb_apc.team,  mbhb_usa.team, mbhb_aei.team],
             [mbhb_apc.team,  mbhb_aei.team, mbhb_usa.team],
             [mbhb_usa.team,  mbhb_aei.team, mbhb_apc.team]]



    Catalogue = [[Catalogue_APC,  Catalogue_USA, Catalogue_AEI],
                 [Catalogue_APC,  Catalogue_AEI, Catalogue_USA],
                 [Catalogue_USA,  Catalogue_AEI, Catalogue_APC]]

    for nstd in Nb_std:         
        for folder in Folders:
            folder_path = os.path.join(WORKDIR, "Figures/FusionMBHB", f"{nstd}STD", folder)
            os.makedirs(folder_path, exist_ok=True)            
            for subfolder in SubFolder:
                subfolder_path = os.path.join(folder_path, subfolder)
                os.makedirs(subfolder_path, exist_ok=True)

    for folder in Folders:
        day_path = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", folder)
        os.makedirs(day_path, exist_ok=True)     
        for subfolder in SubFolder:
            subfolder_path = os.path.join(day_path, subfolder)
            os.makedirs(subfolder_path, exist_ok=True)
            
    Day1_value_3SUB = np.zeros(len(Names))
    Day1_value_3SUB_SNR = np.zeros(len(Names))

    for l in range(len(Folders)):
        name_12 = Names[l][0] + '_' + Names[l][1]
        save_string = '_'.join([param[:3] for param in ['Deltat']]) + '_' + name_12 + '_' + Names[l][2]
        
        srcload = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", Folders[l], "Data", f"{save_string}.csv")
        print("1Day :", Folders[l], ":", "Deltat")

        if not os.path.exists(srcload):
            processor.compare_catalogs_overlap_Day_Combine(Names[l][0], MBHB[l][0], Names[l][1], Catalogue[l][2], Names[l][2], MBHB[l][2],['Deltat'], LoadName[l], Folders[l], snrthresh=0, thresh=0)
        else:
            processor.delatedmultiple(srcload, "12_3")
            srcsave = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", Folders[l])
            Cat_12_3 = pd.read_csv(srcload)
            
            src_catalogue_12 = os.path.join(srcsave, "Data", f"{save_string}.csv")
            processor.make_plot_12_3(srcsave, src_catalogue_12, name_12, Catalogue[l][2], Names[l][2], Cat_12_3, save_string)
            
            Day1_value_3SUB[l] = len(Cat_12_3)

    for l in range(len(Folders)):
        print("1Day :", Folders[l], ":", "Deltat")
        
        name_12 = Names[l][0] + '_' + Names[l][1]
        save_string = '_'.join([param[:3] for param in ['Deltat']]) + '_' + name_12 + '_' + Names[l][2]
        
        srcload = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", Folders[l], "Data", f"{save_string}.csv")

        if not os.path.exists(srcload):
            processor.compare_catalogs_overlap_Day_Combine(Names[l][0], MBHB[l][0], Names[l][1], Catalogue[l][2], Names[l][2], MBHB[l][2], ['Deltat'], LoadName[l], Folders[l], snrthresh=8, thresh=0)
        else:
            processor.delatedmultiple(srcload, "12_3")
            srcsave = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", Folders[l])
            Cat_12_3 = pd.read_csv(srcload)
            
            src_catalogue_12 = os.path.join(srcsave, "Data", f"SNR_{save_string}.csv")
            processor.make_plot_12_3(srcsave, src_catalogue_12, name_12, Catalogue[l][2], Names[l][2], Cat_12_3, save_string)
            
            Day1_value_3SUB_SNR[l] = len(Cat_12_3)

    Nb_binaries_3SUB = np.zeros((len(Nb_std), len(Names), len(Params_sets)))

    i = 0
    for nstd in Nb_std:           
        for l in range(len(Names)):
            for m in range(len(Params_sets)):
                print('N_STD =', nstd, Folders[l], '; :', Params_sets[m], '                            ', end="\r")           

                name_12 = Names[l][0] + '_' + Names[l][1]
                injection = Names[l][1] == 'Injection'
                str_param_sets = '_'.join([param[:3] for param in Params_sets[m]])
                save_string = f"{str_param_sets}_{Names[l][0]}_{Names[l][1]}_{Names[l][2]}"

                srcload = os.path.join(WORKDIR, "Figures/FusionMBHB", f"{nstd}STD", Folders[l], "Data", f"{save_string}.csv")
                srcsave = os.path.join(WORKDIR, "Figures/FusionMBHB", f"{nstd}STD", Folders[l])
                if not os.path.exists(srcload):
                    processor.compare_catalogs_overlap_Combine(Names[l][0], MBHB[l][0], Names[l][1], Catalogue[l][2], Names[l][2], MBHB[l][2], Params_sets[m], nstd, LoadName[l], Folders[l], 0)
                else:
                    processor.delatedmultiple(srcload, "12_3")  
                    Cat_12_3 = pd.read_csv(srcload)              

                    src_catalogue_12 = os.path.join(srcsave[:-4], "Data", f"{str_param_sets}_{name_12}.csv")
                    if len(Cat_12_3) == 0:
                        Nb_binaries_3SUB[i, l, m] = 0
                    else:
                        processor.make_plot_12_3(srcsave, src_catalogue_12, name_12, Catalogue[l][2], Names[l][2], Cat_12_3, save_string)
                        Nb_binaries_3SUB[i, l, m] = len(Cat_12_3)
        i += 1

    Name_subplot_3SUB = [r'APC $\cap$ USA $\cap$ ETH',
                         r'APC $\cap$ ETH $\cap$ USA',
                         r'USA $\cap$ ETH $\cap$ APC']

    Max_candidate_3SUB = [len(mbhb_apc.sub_cat),
                          len(mbhb_apc.sub_cat),
                          len(mbhb_apc.sub_cat)]     



    Folders = ['APC_USA_AEI_INJ', 
               'APC_AEI_USA_INJ',
               'USA_AEI_APC_INJ'] 
               
    LoadName = ['APC_USA_AEI', 
                'APC_AEI_USA',
                'USA_AEI_APC']          

    MBHB = [[mbhb_apc,  mbhb_usa, mbhb_aei, mbhb_apc],
            [mbhb_apc,  mbhb_aei, mbhb_usa, mbhb_apc],
            [mbhb_usa,  mbhb_aei, mbhb_apc, mbhb_aei]] 
         
    Names = [[mbhb_apc.team,  mbhb_usa.team, mbhb_aei.team, 'Injection'],
             [mbhb_apc.team,  mbhb_aei.team, mbhb_usa.team, 'Injection'],
             [mbhb_usa.team,  mbhb_aei.team, mbhb_apc.team, 'Injection']]



    Catalogue = [[Catalogue_APC,  Catalogue_USA, Catalogue_AEI, Catalogue_INJ],
                 [Catalogue_APC,  Catalogue_AEI, Catalogue_USA, Catalogue_INJ],
                 [Catalogue_USA,  Catalogue_AEI, Catalogue_APC, Catalogue_INJ]]

    for nstd in Nb_std:         
        for folder in Folders:
            folder_path = os.path.join(WORKDIR, "Figures/FusionMBHB", f"{nstd}STD", folder)
            os.makedirs(folder_path, exist_ok=True)
            
            for subfolder in SubFolder:
                subfolder_path = os.path.join(folder_path, subfolder)
                os.makedirs(subfolder_path, exist_ok=True)

    for folder in Folders:
        day_path = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", folder)
        os.makedirs(day_path, exist_ok=True)
        
        for subfolder in SubFolder:
            subfolder_path = os.path.join(day_path, subfolder)
            os.makedirs(subfolder_path, exist_ok=True)

    Day1_value_3SUB_INJ = np.zeros(len(Names))
    Day1_value_3SUB_INJ_SNR = np.zeros(len(Names))

    for l in range(len(Folders)):
        name_12 = Names[l][0] + '_' + Names[l][1] + '_' + Names[l][2]
        save_string = '_'.join([param[:3] for param in ['Deltat']]) + '_' + name_12 + '_' + Names[l][3]
        save_string12 = '_'.join([param[:3] for param in ['Deltat']]) + '_' + name_12
        srcload = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", Folders[l], "Data", f"{save_string}.csv")
        print("1Day :", Folders[l], ":", "Deltat")

        if not os.path.exists(srcload):
            processor.compare_catalogs_overlap_Day_Combine(Names[l][0], MBHB[l][0], Names[l][1] + '_' + Names[l][2], Catalogue[l][3], Names[l][3], MBHB[l][3], ['Deltat'], LoadName[l], Folders[l], snrthresh=0, thresh=0)
        else:
            processor.delatedmultiple(srcload, "12_3")
            srcsave = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", Folders[l])
            Cat_12_3 = pd.read_csv(srcload)

            src_catalogue_12 = os.path.join(srcsave[:-4], "Data", f"{save_string12}.csv")
            processor.make_plot_12_3(srcsave, src_catalogue_12, name_12, Catalogue[l][3], Names[l][3], Cat_12_3, save_string)

            Day1_value_3SUB_INJ[l] = len(Cat_12_3)

    for l in range(len(Folders)):
        print("1Day :", Folders[l], ":", "Deltat")

        name_12 = Names[l][0] + '_' + Names[l][1] + '_' + Names[l][2]
        save_string = '_'.join([param[:3] for param in ['Deltat']]) + '_' + name_12 + '_' + Names[l][3]
        save_string12 = '_'.join([param[:3] for param in ['Deltat']]) + '_' + name_12
        srcload = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", Folders[l], "Data", f"{save_string}.csv")

        if not os.path.exists(srcload):
            processor.compare_catalogs_overlap_Day_Combine(Names[l][0], MBHB[l][0], Names[l][1] + '_' + Names[l][2], Catalogue[l][3], Names[l][3], MBHB[l][3], ['Deltat'], LoadName[l], Folders[l], snrthresh=8, thresh=0)
        else:
            processor.delatedmultiple(srcload, "12_3")
            srcsave = os.path.join(WORKDIR, "Figures/FusionMBHB", "1Day", Folders[l])
            Cat_12_3 = pd.read_csv(srcload)

            src_catalogue_12 = os.path.join(srcsave[:-4], "Data", f"SNR_{save_string12}.csv")
            print('src_12:', src_catalogue_12)
            processor.make_plot_12_3(srcsave, src_catalogue_12, name_12, Catalogue[l][3], Names[l][3], Cat_12_3, save_string)

            Day1_value_3SUB_INJ_SNR[l] = len(Cat_12_3)    
            
    Nb_binaries_3SUB_INJ = np.zeros((len(Nb_std), len(Names), len(Params_sets)))

    i = 0
    for nstd in Nb_std:           
        for l in range(len(Names)):
            for m in range(len(Params_sets)):
                print('N_STD =', nstd, Folders[l], '; :', Params_sets[m], '                            ', end="\r")           

                name_12 = Names[l][0] + '_' + Names[l][1] + '_' + Names[l][2]
                injection = Names[l][1] == 'Injection'
                str_param_sets = '_'.join([param[:3] for param in Params_sets[m]])
                save_string = f"{str_param_sets}_{Names[l][0]}_{Names[l][1]}_{Names[l][2]}_{Names[l][3]}"

                srcload = os.path.join(WORKDIR, "Figures/FusionMBHB", f"{nstd}STD", Folders[l], "Data", f"{save_string}.csv")
                srcsave = os.path.join(WORKDIR, "Figures/FusionMBHB", f"{nstd}STD", Folders[l])

                if not os.path.exists(srcload):
                    processor.compare_catalogs_overlap_Combine(Names[l][0], MBHB[l][0], Names[l][1] + '_' + Names[l][2], Catalogue[l][3], Names[l][3], MBHB[l][3], Params_sets[m], nstd, LoadName[l], Folders[l], 0)
                else:
                    processor.delatedmultiple(srcload, "12_3")  
                    Cat_12_3 = pd.read_csv(srcload)              

                    src_catalogue_12 = os.path.join(srcsave[:-4], "Data", f"{str_param_sets}_{name_12}.csv")
                    
                    if len(Cat_12_3) == 0:
                        Nb_binaries_3SUB_INJ[i, l, m] = 0
                    else:
                        processor.make_plot_12_3(srcsave, src_catalogue_12, name_12, Catalogue[l][3], Names[l][3], Cat_12_3, save_string)
                        Nb_binaries_3SUB_INJ[i, l, m] = len(Cat_12_3)
        i += 1            


    Name_subplot_3SUB_INJ = [r'APC $\cap$ USA $\cap$ ETH $\cap$ INJ',
                             r'APC $\cap$ ETH $\cap$ USA $\cap$ INJ',
                             r'USA $\cap$ ETH $\cap$ APC $\cap$ INJ']

    Max_candidate_3SUB_INJ = [len(mbhb_apc.sub_cat),
                              len(mbhb_apc.sub_cat),
                              len(mbhb_apc.sub_cat)]     

    processor.plot_3sub_inj_nb_candidates(Nb_binaries_3SUB_INJ, Nb_std, X_tick, Day1_value_3SUB_INJ, Day1_value_3SUB_INJ_SNR, Name_subplot_3SUB_INJ, Color, output_path)

    processor.plot_3sub_inj_relative_recovery(Nb_binaries_3SUB_INJ, Max_candidate_3SUB_INJ, Nb_std, X_tick, Day1_value_3SUB_INJ, Day1_value_3SUB_INJ_SNR, Name_subplot_3SUB_INJ, Color, output_path)                    
