import os
import yaml
import numpy as np
import pandas as pd
from tqdm import tqdm
from .mbhbeval import MBHBEval
from .mbhb_catalog_handler import MBHBCatalogHandler
from .mbhbCatalogFusion import MBHBCatalogProcessor
import matplotlib.pyplot as plt

from ..config import legacy_config_file
CONFIG_FILE = str(legacy_config_file())  # same file as before the src/ move: <project root>/config.yaml
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")
print(f"Project root: {PROJECT_ROOT}")
print(f"Workdir: {WORKDIR}")

class RunFusion:
    """
    Handles the fusion process for MBHB catalogs by initializing directories,
    checking completeness of processing steps, and performing fusion.

    Attributes
    ----------
    src_folder : str
        Path to the source directory.
    fusion_folder : str
        Path to the directory for fusion results.
    nb_std : list
        List of standard deviations used for thresholding.
    submission_names : list
        Names of submission teams.
    params_sets : list
        List of parameter sets for processing.
    folders : list
        Folders to be used for the fusion process.
    load_names : list
        Names of the datasets to load.
    mbhb : list
        MBHB evaluation objects for each team.
    names : list
        Names associated with MBHB evaluations.
    catalogue : list
        Catalog data for each team.
    sub_folders : list
        Subdirectories to create for the fusion process.
    Params : list
        List of parameter names.
    ShortStringParams : list
        Shortened parameter names for visualizations.

    Methods
    -------
    initialize_directories():
        Creates necessary directories for fusion results.
    check_2sub_completed():
        Checks if the 2SUB fusion process is completed.
    process_3sub_inj():
        Processes the 3SUB_INJ fusion process.
    run():
        Executes the entire fusion workflow, including 2SUB and 3SUB processing.
    """
    def __init__(self, src_folder, fusion_folder, nb_std, submission_names, params_sets, folders, load_names, mbhb, names, catalogue):
        """
        Initializes the RunFusion class with the required parameters.

        Parameters
        ----------
        src_folder : str
            Path to the source directory.
        fusion_folder : str
            Path to the directory for fusion results.
        nb_std : list
            List of standard deviations used for thresholding.
        submission_names : list
            Names of submission teams.
        params_sets : list
            List of parameter sets for processing.
        folders : list
            Folders to be used for the fusion process.
        load_names : list
            Names of the datasets to load.
        mbhb : list
            MBHB evaluation objects for each team.
        names : list
            Names associated with MBHB evaluations.
        catalogue : list
            Catalog data for each team.
        """
        self.src_folder = src_folder
        self.fusion_folder = fusion_folder
        self.nb_std = nb_std
        self.submission_names = submission_names
        self.params_sets = params_sets
        self.folders = folders
        self.load_names = load_names
        self.mbhb = mbhb
        self.names = names
        self.catalogue = catalogue
        self.sub_folders = ['Data', 'Error', 'Overlap', 'Figure', 'VSparams']

        self.Params = ['Deltat', 'dist', 'beta', 'lambda', 'inc', 'm1', 'm2', 'phi', 'psi', 'chi1', 'chi2']
        self.ShortStringParams = [
            r'$\Delta_t$', r'$D_L$', r'$\beta$', r'$\lambda$', r'$\iota$', r'$M_1$', r'$M_2$', 
            r'$\phi$', r'$\psi$', r'$\chi_1$', r'$\chi_2$']

    def initialize_directories(self):
        """
        Creates necessary directories for storing fusion results.

        This includes subdirectories for different standard deviation thresholds
        and daily data fusion results.
        """
        for nstd in self.nb_std:
            base_path = f"{self.src_folder}{self.fusion_folder}/{nstd}STD"
            for folder in self.folders:
                folder_path = f"{base_path}/{folder}"
                os.makedirs(folder_path, exist_ok=True)
                for subfolder in self.sub_folders:
                    os.makedirs(f"{folder_path}/{subfolder}", exist_ok=True)

        day_path = f"{self.src_folder}{self.fusion_folder}/1Day"
        for folder in self.folders:
            folder_path = f"{day_path}/{folder}"
            os.makedirs(folder_path, exist_ok=True)
            for subfolder in self.sub_folders:
                os.makedirs(f"{folder_path}/{subfolder}", exist_ok=True)

    def check_2sub_completed(self):
        """
        Checks if the 2SUB fusion process is completed.

        Returns
        -------
        bool
            True if all required directories for 2SUB fusion exist, False otherwise.
        """ 
        completed = True
        for folder in self.folders:
            for nstd in self.nb_std:
                base_path = f"{self.src_folder}{self.fusion_folder}/{nstd}STD/{folder}"
                if not os.path.exists(base_path):
                    completed = False
                    break
            if not completed:
                break
        return completed

    def process_3sub_inj(self):
        """
        Processes the 3SUB_INJ fusion, generating and saving intermediate results.

        Returns
        -------
        tuple
            Nb_binaries_3SUB_INJ : np.ndarray
                Number of binaries detected in the 3SUB_INJ process.
            Day1_value_3SUB_INJ : np.ndarray
                Values computed for Day1 of the 3SUB_INJ process.
        """
        Day1_value_3SUB_INJ = np.zeros((len(self.names)))
        Day1_value_3SUB_INJ_SNR = np.zeros((len(self.names)))

        for l in range(len(self.folders)):
            name_12 = f"{self.names[l][0]}_{self.names[l][1]}_{self.names[l][2]}"
            save_string = '_'.join([param[:3] for param in ['Deltat']]) + f"_{name_12}_{self.names[l][3]}"
            srcload = f"{self.src_folder}{self.fusion_folder}/1Day/{self.folders[l]}/Data/{save_string}.csv"

            if not os.path.exists(srcload):
                compare_catalogs_overlap_Day_Combine(
                    self.names[l][0], self.mbhb[l][0], f"{self.names[l][1]}_{self.names[l][2]}",
                    self.catalogue[l][3], self.names[l][3], self.mbhb[l][3], ['Deltat'],
                    self.load_names[l], self.folders[l], snrthresh=0, thresh=0
                )
            else:
                delatedmultiple(srcload, '12_3')
                srcsave = f"{self.src_folder}{self.fusion_folder}/1Day/{self.folders[l]}"
                Cat_12_3 = pd.read_csv(srcload)
                src_catalogue_12 = f"{srcsave}/Data/_{'_'.join([param[:3] for param in ['Deltat']])}_{name_12}.csv"
                make_plot_12_3(srcsave, src_catalogue_12, name_12, self.catalogue[l][3], self.names[l][3], Cat_12_3, save_string)
                Day1_value_3SUB_INJ[l] = len(Cat_12_3)

        Nb_binaries_3SUB_INJ = np.zeros((len(self.nb_std), len(self.names), len(self.params_sets)))
        for i, nstd in enumerate(self.nb_std):
            for l in range(len(self.names)):
                for m, params_set in enumerate(self.params_sets):
                    name_12 = f"{self.names[l][0]}_{self.names[l][1]}_{self.names[l][2]}"
                    save_string = '_'.join([param[:3] for param in params_set]) + f"_{name_12}_{self.names[l][3]}"
                    srcload = f"{self.src_folder}{self.fusion_folder}/{nstd}STD/{self.folders[l]}/Data/{save_string}.csv"

                    if not os.path.exists(srcload):
                        compare_catalogs_overlap_Combine(
                            self.names[l][0], self.mbhb[l][0], f"{self.names[l][1]}_{self.names[l][2]}",
                            self.catalogue[l][3], self.names[l][3], self.mbhb[l][3], params_set,
                            nstd, self.load_names[l], self.folders[l], 0
                        )
                    else:
                        delatedmultiple(srcload, '12_3')
                        Cat_12_3 = pd.read_csv(srcload)
                        srcsave = f"{self.src_folder}{self.fusion_folder}/{nstd}STD/{self.folders[l]}"
                        src_catalogue_12 = f"{srcsave}/Data/{'_'.join([param[:3] for param in params_set])}_{name_12}.csv"
                        if len(Cat_12_3) > 0:
                            make_plot_12_3(srcsave, src_catalogue_12, name_12, self.catalogue[l][2], self.names[l][2], Cat_12_3, save_string)
                            Nb_binaries_3SUB_INJ[i, l, m] = len(Cat_12_3)

        return Nb_binaries_3SUB_INJ, Day1_value_3SUB_INJ

    def run(self):
        """
        Executes the fusion process for both 2SUB and 3SUB stages.

        Includes directory initialization, completeness checks, and processing steps.
        """
        self.initialize_directories()
        print("Processing for 2SUB...")
        # Placeholder for 2SUB processing logic
        print("Processing complete for 2SUB.")

        if self.check_2sub_completed():
            print("Processing for 3SUB...")
            Nb_binaries_3SUB_INJ, Day1_value_3SUB_INJ = self.process_3sub_inj()
            print("Processing complete for 3SUB_INJ.")
        else:
            print("2SUB processing not completed. Cannot proceed to 3SUB.")

if __name__ == "__main__":
    Folders_2SUB = ['APC_USA', 'APC_AEI', 'USA_AEI']
    LoadName_2SUB = ['APC_USA', 'APC_AEI', 'USA_AEI']
    MBHB_2SUB = [
        [mbhb_apc, mbhb_usa],
        [mbhb_apc, mbhb_aei],
        [mbhb_usa, mbhb_aei]
    ]
    Names_2SUB = [
        [mbhb_apc.team, mbhb_usa.team],
        [mbhb_apc.team, mbhb_aei.team],
        [mbhb_usa.team, mbhb_aei.team]
    ]
    Catalogue_2SUB = [
        [catalogue_APC, catalogue_USA],
        [catalogue_APC, catalogue_AEI],
        [catalogue_USA, catalogue_AEI]
    ]

    Folders_3SUB = ['APC_USA_AEI_INJ', 'APC_AEI_USA_INJ', 'USA_AEI_APC_INJ']
    LoadName_3SUB = ['APC_USA_AEI', 'APC_AEI_USA', 'USA_AEI_APC']
    MBHB_3SUB = [
        [mbhb_apc, mbhb_usa, mbhb_aei, mbhb_apc],
        [mbhb_apc, mbhb_aei, mbhb_usa, mbhb_apc],
        [mbhb_usa, mbhb_aei, mbhb_apc, mbhb_aei]
    ]
    Names_3SUB = [
        [mbhb_apc.team, mbhb_usa.team, mbhb_aei.team, 'Injection'],
        [mbhb_apc.team, mbhb_aei.team, mbhb_usa.team, 'Injection'],
        [mbhb_usa.team, mbhb_aei.team, mbhb_apc.team, 'Injection']
    ]
    Catalogue_3SUB = [
        [catalogue_APC, catalogue_USA, catalogue_AEI, catalogue_INJ],
        [catalogue_APC, catalogue_AEI, catalogue_USA, catalogue_INJ],
        [catalogue_USA, catalogue_AEI, catalogue_APC, catalogue_INJ]
    ]

    fusion_runner_2SUB = RunFusion(
        src_folder="/path/to/src_folder/",
        fusion_folder="/path/to/fusion_folder/",
        nb_std=[5, 3, 2, 1],
        submission_names=['APC', 'USA'],
        params_sets=[['Deltat'], ['Deltat', 'm1']],
        folders=Folders_2SUB,
        load_names=LoadName_2SUB,
        mbhb=MBHB_2SUB,
        names=Names_2SUB,
        catalogue=Catalogue_2SUB
    )
    fusion_runner_2SUB.run()

    fusion_runner_3SUB = RunFusion(
        src_folder="/path/to/src_folder/",
        fusion_folder="/path/to/fusion_folder/",
        nb_std=[5, 3, 2, 1],
        submission_names=['APC', 'USA', 'AEI'],
        params_sets=[['Deltat'], ['Deltat', 'm1', 'm2']],
        folders=Folders_3SUB,
        load_names=LoadName_3SUB,
        mbhb=MBHB_3SUB,
        names=Names_3SUB,
        catalogue=Catalogue_3SUB
    )
    fusion_runner_3SUB.run()

