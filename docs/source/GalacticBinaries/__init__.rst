GalacticBinaries Module
=======================

Overview
--------

The GalacticBinaries module initializes key functionalities for evaluating galactic binaries in the context of the LISA mission. It provides access to the `GBEval` class and implements a `main` function to showcase example usage.

.. module:: GalacticBinaries
   :synopsis: Initialization and Example Usage for Galactic Binary Evaluations

Content
~~~~~~~

Functions
~~~~~~~~~

.. autofunction:: GalacticBinaries.main

Classes
~~~~~~~

.. autoclass:: catpylisa.gb.gbeval.GBEval
    :members:
    :undoc-members:
    :inherited-members:

Module Details
~~~~~~~~~~~~~~

Initialization
~~~~~~~~~~~~~~

**Import Statements**
The module imports key libraries and tools for galactic binary evaluations:

- **`gbeval.GBEval`**: Provides evaluation methods for galactic binary datasets.
- **`numpy`, `sys`, `pandas`, `matplotlib.pyplot`**: Standard libraries for numerical operations, system utilities, data manipulation, and visualization.
- **`lisacattools.HPhist`**: Creates HEALPix histograms for sky visualizations.

__all__
~~~~~~~

The module explicitly exports the following:

.. code-block:: python

    __all__ = ['GBEval']
