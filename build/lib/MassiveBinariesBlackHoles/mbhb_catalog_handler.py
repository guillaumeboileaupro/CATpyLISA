"""
Module: mbhb_catalog_handler
=============================
This module provides functionality for managing MBHB (Massive Black Hole Binary) catalogs. 
It allows for loading, processing, injecting parameters, and saving catalogs, as well as handling injection catalogs.

Classes
-------
MBHBCatalogHandler
    A class to manage MBHB catalogs and provide utilities for data processing and analysis.

Example Usage
-------------
.. code-block:: python

    workdir = "/path/to/working/directory"
    savedata_path = "/path/to/savedata"

    handler = MBHBCatalogHandler(workdir, savedata_path)

    # Load APC catalog
    handler.load_catalog("APC", ['apc-l2it'])
    apc_catalog = handler.get_catalog("APC")

    # Inject parameters
    handler.inject_parameters("APC", {'param_name': param_values})

    # Save the catalog
    handler.save_catalog("APC")
"""

import os
import pandas as pd
import numpy as np
from mbhbeval import MBHBEval

class MBHBCatalogHandler:
    """
    Handles the loading, processing, and management of MBHB (Massive Black Hole Binary) catalogs.

    Attributes
    ----------
    workdir : str
        Working directory for catalog-related files.
    savedata_path : str
        Path to the directory where catalogs are saved.
    catalog_data : dict
        Dictionary storing loaded catalogs.
    injection_catalog : pd.DataFrame or None
        Injection catalog, if loaded or initialized.

    Methods
    -------
    load_catalog(catalog_name, mbhb_eval_args)
        Loads and processes a catalog, saving it for future use.
    get_catalog(catalog_name)
        Retrieves a specific catalog.
    inject_parameters(catalog_name, injection_params)
        Injects parameters into a catalog.
    save_catalog(catalog_name)
        Saves a catalog to the specified path.
    load_injection_catalog()
        Loads the injection catalog from a file or initializes it.
    save_injection_catalog()
        Saves the injection catalog to a file.
    add_to_injection_catalog(new_binaries)
        Adds new binaries to the injection catalog.
    S2forINJ(index)
        Retrieves specific parameters from the injection catalog for a given index.
    S2forCat(Cat, index)
        Retrieves specific parameters from a catalog for a given index.
    Latexfromparmetersnames(Params_string)
        Converts parameter names into LaTeX-friendly representations.
    Nametodf(Name)
        Maps catalog names to their corresponding DataFrame.
    TeamtoName(Team)
        Maps team names to catalog names.
    """

    def __init__(self, workdir, savedata_path):
        """
        Initializes the MBHBCatalogHandler with a working directory and a path for saving data.

        Parameters
        ----------
        workdir : str
            Path to the working directory.
        savedata_path : str
            Path to the directory where catalog data is saved.
        """    
        self.workdir = workdir
        self.savedata_path = savedata_path
        self.catalog_data = {}
        self.injection_catalog = None

    def load_catalog(self, catalog_name, mbhb_eval_args):
        """
        Loads a catalog, processes it if necessary, and stores it for future access.

        Parameters
        ----------
        catalog_name : str
            Identifier for the catalog.
        mbhb_eval_args : list
            Arguments required for initializing MBHBEval.

        Behavior
        --------
        - Loads a pre-saved CSV if it exists.
        - Otherwise, processes the raw data using MBHBEval and saves it as a CSV.
        """
        mbhb_eval = MBHBEval(*mbhb_eval_args, self.workdir, submitted_noise=True)
        mbhb_eval.load_from_workspace()

        cat = mbhb_eval.sub_cat
        df_cat = mbhb_eval.sub_cat_df

        csv_path = os.path.join(self.savedata_path, f"Data/{catalog_name}_MBHB.csv")
        if os.path.exists(csv_path):
            data = pd.read_csv(csv_path)
        else:
            data = self._process_catalog(cat, df_cat)
            data.to_csv(csv_path, index=False)

        self.catalog_data[catalog_name] = data

    def _process_catalog(self, cat, df_cat):
        """
        Processes the catalog into a DataFrame, including error columns.

        Parameters
        ----------
        cat : dict
            Raw catalog data.
        df_cat : pd.DataFrame
            Catalog errors and associated information.

        Returns
        -------
        pd.DataFrame
            A processed catalog with errors and additional metadata.
        """
        params = ['Deltat', 'dist', 'beta', 'lambda', 'inc', 'm1', 'm2', 'phi', 'psi', 'chi1', 'chi2']
        std_params = {
            'Deltat': 'Std_CoalescenceTime',
            'dist': 'Std_Distance',
            'beta': 'Std_EclipticLatitude',
            'lambda': 'Std_EclipticLongitude',
            'inc': 'Std_Inclination',
            'm1': 'Std_Mass1',
            'm2': 'Std_Mass2',
            'phi': 'Std_PhaseAtCoalescence',
            'psi': 'Std_Polarization',
            'chi1': 'Std_ProjectedSpin1',
            'chi2': 'Std_ProjectedSpin2',
        }

        catalogue = [
            {
                param: cat[param][i],
                f"Error_{param}": df_cat[std_params[param]][i] if param in std_params else np.nan,
                "SNR": cat["snr"][i],
                "index": cat["index"][i],
            }
            for i in range(len(cat["index"]))
            for param in params
        ]

        return pd.DataFrame(catalogue)

    def get_catalog(self, catalog_name):
        """
        Retrieves a specific catalog.

        Parameters
        ----------
        catalog_name : str
            Name of the catalog.

        Returns
        -------
        pd.DataFrame or None
            The catalog if it exists, otherwise None.
        """
        return self.catalog_data.get(catalog_name)

    def inject_parameters(self, catalog_name, injection_params):
        """
        Injects additional parameters into the catalog.

        Parameters
        ----------
        catalog_name : str
            Name of the catalog to inject parameters into.
        injection_params : dict
            Dictionary of parameter values to inject.

        Raises
        ------
        ValueError
            If the catalog does not exist or if parameter lengths do not match the catalog.
        """
        if catalog_name not in self.catalog_data:
            raise ValueError(f"Catalog '{catalog_name}' does not exist.")

        catalog = self.catalog_data[catalog_name]
        for param, values in injection_params.items():
            if len(values) != len(catalog):
                raise ValueError(f"Length of values for parameter '{param}' does not match the catalog.")

            catalog[param] = values

        self.catalog_data[catalog_name] = catalog

    def save_catalog(self, catalog_name):
        """
        Saves the catalog to a CSV file.

        Parameters
        ----------
        catalog_name : str
            Name of the catalog to save.
        """
        if catalog_name not in self.catalog_data:
            raise ValueError(f"Catalog '{catalog_name}' does not exist.")

        csv_path = os.path.join(self.savedata_path, f"Data/{catalog_name}_MBHB.csv")
        self.catalog_data[catalog_name].to_csv(csv_path, index=False)

    def load_injection_catalog(self):
    """
    Loads the injection catalog from a file, or initializes an empty catalog if the file does not exist.

    Behavior:
    ---------
    - If the file exists, it reads the injection catalog from a CSV file into a pandas DataFrame.
    - If the file does not exist, it initializes an empty DataFrame with predefined columns.

    Parameters:
    ----------
    None

    Returns:
    -------
    None
        The method updates `self.injection_catalog` with the loaded or initialized catalog.

    Notes:
    ------
    The predefined columns include parameters, their errors, and the SNR (Signal-to-Noise Ratio).
    """
        csv_path = os.path.join(self.savedata_path, 'Data/INJ_MBHB.csv')
        if os.path.exists(csv_path):
            self.injection_catalog = pd.read_csv(csv_path)
        else:
            self.injection_catalog = pd.DataFrame(columns=[
                'Deltat', 'dist', 'beta', 'lambda', 'inc', 'm1', 'm2', 'phi', 'psi', 'chi1', 'chi2',
                'Error_Deltat', 'Error_dist', 'Error_beta', 'Error_lambda', 'Error_inc',
                'Error_m1', 'Error_m2', 'Error_phi', 'Error_psi', 'Error_chi1', 'Error_chi2', 'SNR'
            ])

    def save_injection_catalog(self):
        """
        Saves the current injection catalog to a file.

        Behavior:
        ---------
        - Writes the DataFrame stored in `self.injection_catalog` to a CSV file.

        Parameters:
        ----------
        None

        Returns:
        -------
        None
            Saves the catalog to a CSV file named `INJ_MBHB.csv`.

        Notes:
        ------
        The CSV file is saved in the `Data` subdirectory under the `savedata_path`.
        """
        csv_path = os.path.join(self.savedata_path, 'Data/INJ_MBHB.csv')
        self.injection_catalog.to_csv(csv_path, index=False)

    def add_to_injection_catalog(self, new_binaries):
        """
        Adds new binaries to the injection catalog.

        Parameters
        ----------
        new_binaries : list of dict
            Each dictionary represents a binary with its associated parameters.
        """
        new_entries = pd.DataFrame(new_binaries)
        self.injection_catalog = pd.concat([self.injection_catalog, new_entries], ignore_index=True)
        self.save_injection_catalog()

    # New Methods
    def S2forINJ(self, index):
        """
        Retrieves parameters for a specific binary in the injection catalog.

        Parameters
        ----------
        index : int
            Index of the binary.

        Returns
        -------
        dict
            Parameters of the binary.
        """    
        return {
            'Deltat': self.injection_catalog['Deltat'][index],
            'dist': self.injection_catalog['dist'][index],
            'beta': self.injection_catalog['beta'][index],
            'lambda': self.injection_catalog['lambda'][index],
            'm1': self.injection_catalog['m1'][index],
            'm2': self.injection_catalog['m2'][index],
            'chi1': self.injection_catalog['chi1'][index],
            'chi2': self.injection_catalog['chi2'][index],
            'psi': self.injection_catalog['psi'][index],
            'inc': self.injection_catalog['inc'][index],
            'phi': self.injection_catalog['phi'][index]
        }

    def S2forCat(self, Cat, index):
        """
        Retrieves parameters for a specific binary in a given catalog.

        Parameters
        ----------
        Cat : pd.DataFrame
            The catalog to extract data from.
        index : int
            Index of the binary.

        Returns
        -------
        dict
            Parameters of the binary.
        """    
        return {
            'Deltat': Cat['Deltat'][index],
            'dist': Cat['dist'][index],
            'beta': Cat['beta'][index],
            'lambda': Cat['lambda'][index],
            'm1': Cat['m1'][index],
            'm2': Cat['m2'][index],
            'chi1': Cat['chi1'][index],
            'chi2': Cat['chi2'][index],
            'psi': Cat['psi'][index],
            'inc': Cat['inc'][index],
            'phi': Cat['phi'][index]
        }

    def Latexfromparmetersnames(self, Params_string):
        """
        Converts parameter names into LaTeX-friendly strings.

        Parameters
        ----------
        Params_string : str
            Parameter name.

        Returns
        -------
        str
            LaTeX-friendly representation of the parameter name.
        """    
        Ip = self.Params.index(Params_string)
        return self.ShortStringParams[Ip]

    def Nametodf(self, Name):
        """
        Maps a catalog name to its corresponding DataFrame.

        Parameters
        ----------
        Name : str
            Name of the catalog.

        Returns
        -------
        pd.DataFrame
            The corresponding catalog DataFrame.
        """    
        if Name == 'AEI':
            return self.catalog_data.get('AEI')
        elif Name == 'APC':
            return self.catalog_data.get('APC')
        elif Name == 'USA':
            return self.catalog_data.get('USA')
        elif Name == 'GEE':
            return self.catalog_data.get('GEE')
        else:
            print('Undefined')

    def TeamtoName(self, Team):
        """
        Maps a team name to its associated catalog name.

        Parameters
        ----------
        Team : str
            Name of the team.

        Returns
        -------
        str
            The corresponding catalog name.
        """    
        if Team == 'AEI':
            return 'AEI'
        elif Team == 'APC':
            return 'APC'
        elif Team == 'USA':
            return 'USA'
        elif Team == 'GEE':
            return 'GEE'
        else:
            print('Undefined')

# Example usage
if __name__ == "__main__":
    workdir = "/home/gboileau/Documents/Postdoc/Data"
    savedata_path = "/home/gboileau/Documents/Postdoc/MBHB_sangria/"

    handler = MBHBCatalogHandler(workdir, savedata_path)

    # Load APC catalog
    handler.load_catalog("APC", ['apc-l2it'])
    apc_catalog = handler.get_catalog("APC")

    # Inject parameters into the APC catalog
    injection_params = {
        "injected_param1": np.random.rand(len(apc_catalog)),
        "injected_param2": np.random.rand(len(apc_catalog)) * 10
    }
    handler.inject_parameters("APC", injection_params)

    # Save the modified catalog
    handler.save_catalog("APC")

    # Load USA catalog
    handler.load_catalog("USA", ['msfc-montana'])
    usa_catalog = handler.get_catalog("USA")

    # Load AEI catalog
    handler.load_catalog("AEI", ['erebor'])
    aei_catalog = handler.get_catalog("AEI")

    # Load or initialize the injection catalog
    handler.load_injection_catalog()

    # Add new binaries to the injection catalog
    new_binaries = [
        {
            'Deltat': 0.5, 'dist': 1000, 'beta': 45, 'lambda': 180, 'inc': 90, 'm1': 20, 'm2': 15,
            'phi': 1.57, 'psi': 0.78, 'chi1': 0.9, 'chi2': 0.8,
            'Error_Deltat': 0, 'Error_dist': 0, 'Error_beta': 0, 'Error_lambda': 0,
            'Error_inc': 0, 'Error_m1': 0, 'Error_m2': 0, 'Error_phi': 0, 'Error_psi': 0,
            'Error_chi1': 0, 'Error_chi2': 0, 'SNR': 10000
        }
    ]
    handler.add_to_injection_catalog(new_binaries)
