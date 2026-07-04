RunFusion Module
================

This module handles the fusion process for MBHB catalogs by managing
directories, checking process completion, and running fusion algorithms.

Classes
-------

RunFusion
~~~~~~~~~

.. code-block:: python

    class RunFusion:
        """
        Handles the fusion process for MBHB catalogs by initializing directories,
        checking completeness of processing steps, and performing fusion.
        """

Methods
-------

**__init__**

.. code-block:: python

    def __init__(src_folder, fusion_folder, nb_std, submission_names, params_sets, folders, load_names, mbhb, names, catalogue):
        """
        Initializes the RunFusion class with the required parameters.
        """

**initialize_directories**

.. code-block:: python

    def initialize_directories(self):
        """
        Creates necessary directories for storing fusion results.
        """

**check_2sub_completed**

.. code-block:: python

    def check_2sub_completed(self):
        """
        Checks if the 2SUB fusion process is completed.
        """

**process_3sub_inj**

.. code-block:: python

    def process_3sub_inj(self):
        """
        Processes the 3SUB_INJ fusion, generating and saving intermediate results.
        """

**run**

.. code-block:: python

    def run(self):
        """
        Executes the fusion process for both 2SUB and 3SUB stages.
        """

Main Script
-----------

The following script demonstrates how to use the `RunFusion` class for processing 
and fusion of MBHB catalogs. It initializes necessary parameters, directories, 
and executes the fusion pipeline.

.. code-block:: python

    if __name__ == "__main__":
        # Define parameters for 2SUB and 3SUB processing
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

        # Initialize and run the 2SUB fusion process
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

        # Initialize and run the 3SUB fusion process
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

