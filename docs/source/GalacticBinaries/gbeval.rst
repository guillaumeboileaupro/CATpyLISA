gbeval Module
=============

This module provides tools for evaluating and processing galactic binaries for the LISA mission. It includes functionalities for data loading, noise modeling, overlap computation, and catalog evaluation.

.. module:: gbeval
   :synopsis: Galactic Binary Evaluations for LISA


Overview
--------

The `gbeval` module provides tools for evaluating Galactic Binary (GB) data in the context of LISA data challenges. It includes utilities for downloading files, processing injection catalogs, computing overlaps, and analyzing signal-to-noise ratios.

Dependencies
------------

This module depends on the following libraries:

- **Standard Library**: `copy`, `glob`, `os`, `sys`, `pickle`
- **Third-party**: `numpy`, `pandas`, `matplotlib`, `scipy`, `tqdm`, `yaml`, `h5py`
- **LISA-specific tools**: `ldc`, `lisacattools`


Content
--------

Functions
---------

.. rubric:: Available Functions

**download**

.. code-block:: python

    def download(fn):
        """
        Downloads a file from a predefined list of URLs based on the filename.

        Parameters
        ----------
        fn : str
            The full path (directory + filename) to save the downloaded file.

        Returns
        -------
        None
        """

**get_light_gb_injection**

.. code-block:: python

    def get_light_gb_injection(sangria_fn, snr_thresh=2):
        """
        Returns a lightweight version of the GB injection catalog, consolidating all source types.

        Parameters
        ----------
        sangria_fn : str
            Path to the sangria dataset file (HDF5 format).
        snr_thresh : float, optional
            Signal-to-noise ratio threshold (default is 2).

        Returns
        -------
        np.recarray
            Lightweight catalog containing filtered Galactic Binary injections.
        """

**get_dgb_samples**

.. code-block:: python

    def get_dgb_samples(s, inds=None, column=None):
        """
        Retrieves samples from the DGB dataset stored in an HDF5 file.

        Parameters
        ----------
        s : str
            Path to the HDF5 file containing DGB samples.
        inds : list, optional
            Indices to retrieve (default is None).
        column : int, optional
            Column to retrieve (default is None).

        Returns
        -------
        np.ndarray
            The requested samples.
        """

Classes
-------

GBEval
~~~~~~

.. code-block:: python

    class GBEval:
        """
        Class for Galactic Binary evaluation in LISA data challenges.

        Attributes
        ----------
        workdir : str
            Working directory path.
        team : str
            Name of the team being evaluated.
        inj_cat : np.recarray
            Injection catalog.
        sub_cat : np.recarray
            Submission catalog.

        Methods
        -------
        get_pdf(i_inj=None, i_sub=None, full_chain=False):
            Retrieves PDF data for a specific injection or submission index.
        load_submission(what):
            Converts a YAML submission file into a recarray.
        compute_overlap(s1, s2, oversample=2, A1=None, E1=None, returnAE=False):
            Computes the overlap between two signals.
        ...
        """

**load_submission**

.. code-block:: python

    def load_submission(what):
        """
        Converts a YAML submission file into a recarray.

        Parameters
        ----------
        what : str
            The type of submission to load ('catalog').

        Returns
        -------
        np.recarray
            Submission data.
        """

**compute_overlap**

.. code-block:: python

    def compute_overlap(s1, s2, oversample=2, A1=None, E1=None, returnAE=False):
        """
        Computes the overlap between two signals.

        Parameters
        ----------
        s1 : dict
            First signal parameters.
        s2 : dict
            Second signal parameters.
        oversample : int, optional
            Oversampling factor (default is 2).
        A1, E1 : FrequencySeries, optional
            Precomputed frequency series for the first signal.
        returnAE : bool, optional
            Whether to return A and E series (default is False).

        Returns
        -------
        float
            Computed overlap.
        """

**compute_overlap_stefan**

.. code-block:: python

    def compute_overlap_stefan(s1, s2, oversample=2, A1=None, E1=None, returnAE=False):
        """
        Computes the overlap using Stefan's method, which includes a penalty for differences.

        Parameters
        ----------
        s1 : dict
            First signal parameters.
        s2 : dict
            Second signal parameters.
        oversample : int, optional
            Oversampling factor (default is 2).
        A1, E1 : FrequencySeries, optional
            Precomputed frequency series for the first signal.
        returnAE : bool, optional
            Whether to return A and E series (default is False).

        Returns
        -------
        float
            Computed overlap using Stefan's method.
        """

**GBEval.make_match**

.. code-block:: python

    def make_match(thresh=0.1, oversample=2):
        """
        Matches injections to submissions based on overlap thresholds.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for matching (default is 0.1).
        oversample : int, optional
            Oversampling factor (default is 2).

        Returns
        -------
        dict
            Mapping of injection indices to matched submission indices and overlaps.
        """

**GBEval.make_match_stefan**

.. code-block:: python

    def make_match_stefan(thresh=0.1, oversample=2):
        """
        Matches injections to submissions using Stefan's overlap method.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for matching (default is 0.1).
        oversample : int, optional
            Oversampling factor (default is 2).

        Returns
        -------
        dict
            Mapping of injection indices to matched submission indices and overlaps.
        """

**GBEval.get_lowmatch**

.. code-block:: python

    def get_lowmatch(thresh=0.9):
        """
        Identifies low matches between submissions and injections.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining low matches (default is 0.9).

        Returns
        -------
        dict
            Mapping of submission indices to low-matched injections.
        """

**GBEval.get_spurious_detection**

.. code-block:: python

    def get_spurious_detection():
        """
        Identifies spurious detections in the submission catalog.

        Returns
        -------
        np.recarray
            Subset of the submission catalog corresponding to spurious detections.
        """

**GBEval.get_partial_detection**

.. code-block:: python

    def get_partial_detection(thresh=0.9, injection=True):
        """
        Identifies partial detections based on overlap thresholds.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining partial matches (default is 0.9).
        injection : bool, optional
            Whether to identify partial matches for injections (default is True).

        Returns
        -------
        np.recarray
            Subset of the catalog corresponding to partial detections.
        """

**GBEval.get_lowmatch**

.. code-block:: python

    def get_lowmatch(thresh=0.9):
        """
        Identifies low matches between submissions and injections.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining low matches (default is 0.9).

        Returns
        -------
        dict
            Mapping of submission indices to low-matched injections.
        """

**GBEval.get_spurious_detection**

.. code-block:: python

    def get_spurious_detection():
        """
        Identifies spurious detections in the submission catalog.

        Returns
        -------
        np.recarray
            Subset of the submission catalog corresponding to spurious detections.
        """

**GBEval.get_partial_detection**

.. code-block:: python

    def get_partial_detection(thresh=0.9, injection=True):
        """
        Identifies partial detections based on overlap thresholds.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining partial matches (default is 0.9).
        injection : bool, optional
            Whether to identify partial matches for injections (default is True).

        Returns
        -------
        np.recarray
            Subset of the catalog corresponding to partial detections.
        """

**GBEval._get_best_match**

.. code-block:: python

    def _get_best_match(thresh=0.9, return_index=False):
        """
        Retrieves the best match for each injection based on overlap.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining the best match (default is 0.9).
        return_index : bool, optional
            If True, returns the indices of matched injections (default is False).

        Returns
        -------
        tuple
            Subset of submissions and injections corresponding to the best matches.
            If `return_index` is True, also returns the indices of matched injections.
        """

**GBEval.get_single_detection**

.. code-block:: python

    def get_single_detection(thresh=0.9):
        """
        Identifies single detections for injections.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining single detections (default is 0.9).

        Returns
        -------
        tuple
            Subset of injections and submissions corresponding to single detections.
        """

**GBEval.get_missing**

.. code-block:: python

    def get_missing(thresh=0.1):
        """
        Identifies missing detections based on overlap thresholds.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining missing detections (default is 0.1).

        Returns
        -------
        np.recarray
            Subset of the injection catalog corresponding to missing detections.
        """

**GBEval.save_workspace**

.. code-block:: python

    def save_workspace():
        """
        Saves the current workspace (noise model, catalogs, and matches).

        Returns
        -------
        None
        """

**GBEval.load_from_workspace**

.. code-block:: python

    def load_from_workspace():
        """
        Loads a saved workspace if available.

        Returns
        -------
        None
        """

