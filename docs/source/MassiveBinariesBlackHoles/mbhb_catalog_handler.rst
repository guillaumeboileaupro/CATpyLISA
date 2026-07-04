MBHBCatalogHandler
===================

The `MBHBCatalogHandler` class provides tools for handling Massive Black Hole Binary (MBHB) catalogs. This includes loading, saving, and injecting data for evaluation purposes.

.. module:: mbhb_catalog_handler
   :synopsis: Tools for handling MBHB catalogs

Class Overview
--------------

**MBHBCatalogHandler**

.. code-block:: python

    class MBHBCatalogHandler:
        """
        Handles the loading, processing, and management of MBHB (Massive Black Hole Binary) catalogs.

        Responsibilities:
        - Load catalogs from specified paths or process them if not pre-saved.
        - Store catalog data for later retrieval.
        - Provide methods to access specific catalogs and their parameters.
        - Manage parameter injections for testing and evaluation purposes.
        """

        def __init__(self, workdir, savedata_path):
            """
            Initializes the MBHBCatalogHandler.

            Parameters
            ----------
            workdir : str
                Path to the working directory.
            savedata_path : str
                Path to the directory where catalog data will be saved.

            Attributes
            ----------
            catalog_data : dict
                Stores loaded catalogs.
            injection_catalog : pandas.DataFrame
                DataFrame for injection catalog data.
            """
            pass

Class Methods
-------------

load_injection_catalog
~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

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
            Updates `self.injection_catalog` with the loaded or initialized catalog.

        Notes:
        ------
        The predefined columns include parameters, their errors, and the SNR (Signal-to-Noise Ratio).
        """
        pass

save_injection_catalog
~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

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
        pass

add_to_injection_catalog
~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

    def add_to_injection_catalog(self, new_binaries):
        """
        Adds new binaries to the injection catalog.

        Parameters
        ----------
        new_binaries : list of dict
            List of dictionaries where each dictionary represents a new binary.
        """
        pass

S2forINJ
~~~~~~~~

.. code-block:: python

    def S2forINJ(self, index):
        """
        Retrieves injection parameters for a specific binary by index.

        Parameters
        ----------
        index : int
            Index of the binary in the injection catalog.

        Returns
        -------
        dict
            Dictionary of injection parameters for the specified binary.
        """
        pass

S2forCat
~~~~~~~~

.. code-block:: python

    def S2forCat(self, Cat, index):
        """
        Retrieves parameters for a specific binary in a catalog by index.

        Parameters
        ----------
        Cat : pandas.DataFrame
            The catalog containing the binary data.
        index : int
            Index of the binary in the catalog.

        Returns
        -------
        dict
            Dictionary of parameters for the specified binary.
        """
        pass

Latexfromparmetersnames
~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

    def Latexfromparmetersnames(self, Params_string):
        """
        Converts parameter names into LaTeX-formatted strings.

        Parameters
        ----------
        Params_string : str
            Parameter name.

        Returns
        -------
        str
            LaTeX-formatted string for the parameter name.
        """
        pass

Nametodf
~~~~~~~~

.. code-block:: python

    def Nametodf(self, Name):
        """
        Retrieves the catalog associated with a team name.

        Parameters
        ----------
        Name : str
            Name of the team (e.g., 'APC', 'USA').

        Returns
        -------
        pandas.DataFrame
            The catalog associated with the team.
        """
        pass

TeamtoName
~~~~~~~~~~

.. code-block:: python

    def TeamtoName(self, Team):
        """
        Maps a team code to its full name.

        Parameters
        ----------
        Team : str
            Team code.

        Returns
        -------
        str
            Full name of the team.
        """
        pass
        
Main Block
----------

The `__main__` block demonstrates how to use the `MBHBCatalogHandler` class to manage and manipulate MBHB catalogs.

.. code-block:: python

    if __name__ == "__main__":
        """
        Main block for executing example use cases of the MBHBCatalogHandler.

        This block demonstrates how to:
        - Initialize an MBHBCatalogHandler object.
        - Load catalogs for specific teams (e.g., APC, USA, AEI).
        - Inject parameters into a catalog.
        - Save the modified catalog.
        - Add new binaries to the injection catalog.

        Variables
        ---------
        workdir : str
            Path to the working directory where raw data is stored.
        savedata_path : str
            Path to the directory where processed catalogs are stored.
        injection_params : dict
            Example parameters to inject into a catalog.
        new_binaries : list of dict
            Example new binaries to add to the injection catalog.
        """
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
