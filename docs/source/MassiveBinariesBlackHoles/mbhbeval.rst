MBHB Evaluation
===============

Overview
--------
The `mbhbeval` module provides tools for evaluating Massive Black Hole Binary (MBHB) catalogs. 
It is designed to:

- Compute overlaps between sources from injection and submission catalogs.
- Analyze detection quality (e.g., spurious detections, true detections).
- Manage and process catalogs with a standardized format.
- Downloading and processing data from specific datasets.
- Managing submission and injection catalogs with consistent formats.
- Computing signal-to-noise ratios (SNR), and other metrics to assess detection quality.


Functions
---------

download
~~~~~~~~
**Description**:  
Downloads a file from a predefined URL and extracts it if necessary.  
The function uses a mapping of filenames to URLs and handles compressed files (`.gz`, `.tar.gz`).

**Parameters**:

- **`fn`** *(str)*:  
  The filename or directory where the file will be downloaded.

**Returns**:

- None

**Details**:  

- Supports downloading predefined datasets like Sangria training files and noise models.
- Automatically determines if the file needs to be extracted based on its extension.

**Example**

.. code-block:: python

    download("output/file/path")
    print("File downloaded and extracted successfully!")



mbhb_data
~~~~~~~~~
**Description**:  
Loads TDI (Time Delay Interferometry) data and computes MBHB (Massive Black Hole Binary) signals for a specific team.

**Parameters**:

- **`sangria_fn`** *(str)*:  
  Path to the Sangria dataset file.
- **`team`** *(str)*:  
  Name of the team (e.g., "apc-l2it").
- **`workdir`** *(str)*:  
  Working directory for storing results.

**Returns**:

- **`tuple`**:  
  Arrays containing TDI observables \( A \), \( E \), and \( T \) as frequency-domain data.

**Details**:  

- Processes the team's specific dataset and applies the IMRPhenomD waveform model.
- Handles noise subtraction and resampling of TDI observables.
- Computes signals using FastBHB for frequency-domain representation.

**Example**

.. code-block:: python

    A_data, E_data, T_data = mbhb_data("path/to/sangria.h5", "apc-l2it", "workdir")
    print("TDI data loaded for team APC-L2IT.")



mbhb_free_data
~~~~~~~~~~~~~~
**Description**:  
Removes MBHB signals from TDI data, leaving only the instrumental noise for analysis.

**Parameters**:

- **`sangria_fn`** *(str)*:  
  Path to the Sangria dataset file.

**Returns**:

- **`TDI`**:  
  A modified TDI object with MBHB signals subtracted.

**Details**:  

- Subtracts MBHB signals from TDI observables by processing source parameters from the Sangria catalog.
- Applies windowing to suppress edge effects and optimizes for low-frequency analysis.

**Example**

.. code-block:: python

    tdi_data = mbhb_free_data("path/to/sangria.h5")
    print("Noise-only TDI data prepared.")



Classes and Methods
-------------------

MBHBEval
~~~~~~~~

.. autoclass:: catpylisa.mbhb.mbhbeval.MBHBEval
   :members:
   :special-members: __init__

Methods
-------
This section lists the key methods of the `MBHBEval` class, categorized into functional groups.

Class : MBHBEval
----------------

The main class of the module, `MBHBEval`, handles the evaluation of MBHB submissions and injections.

Initialization
~~~~~~~~~~~~~~
**Description**:  
Initializes the evaluator for a specific team and dataset. Loads the injection catalog, sets up the working directory, and prepares the noise model for analysis.

.. code-block:: python

    from mbhbeval import MBHBEval

    eval = MBHBEval(
        team="team_name",
        workdir="/path/to/workdir",
        sangria_fn="LDC2_sangria_training_v2.h5",
        submitted_noise=False
    )

**Parameters**:

- **`team`** *(str)*:  
  Team name (e.g., "apc-l2it", "Gee-moo", "erebor").
- **`workdir`** *(str)*:  
  Directory where results and temporary files are stored.
- **`sangria_fn`** *(str)*:  
  Path to the Sangria dataset.
- **`submitted_noise`** *(bool)*:  
  Whether to use the noise model provided by the team (default: `False`).

**Attributes**:

- **`inj_cat`** *(DataFrame)*:  
  Injection catalog with true source parameters from the Sangria dataset.
- **`sub_cat`** *(DataFrame)*:  
  Submission catalog provided by the team.
- **`noise`** *(callable)*:  
  Noise model loaded or computed for the evaluation.
- **`match`** *(dict)*:  
  Matches between injection and submission catalogs after processing.

**Example**

.. code-block:: python

    eval = MBHBEval(
        team="Gee-moo",
        workdir="/home/user/workdir",
        sangria_fn="LDC2_sangria_training_v2.h5",
        submitted_noise=True
    )
    print("Initialized MBHBEval for team:", eval.team)



Dname
~~~~~
**Description**:  
Returns the column mappings (dname) for the team-specific data format. This mapping standardizes column names for consistent processing.

**Returns**:

- **`dict`**:  
  A dictionary mapping original column names to standardized names.

**Details**:  

- Each team uses a slightly different naming convention for source parameters.  
  For example:
  - Team "Gee-moo" uses `mass_1`, `mass_2`.
  - Team "apc-l2it" uses `Mass 1`, `Mass 2`.

**Example**

.. code-block:: python

    column_mapping = eval.Dname()
    print("Column mappings for team data:", column_mapping)



get_pdf
~~~~~~~
**Description**:  
Returns the probability density function (PDF) for a source.

**Parameters**:

- **`i_sub`** *(int)*:  
  Index of the source in the submission catalog.
- **`full_chain`** *(bool)*:  
  Whether to return the full PDF chain (default: `False`).

**Returns**:

- **`DataFrame`**:  
  PDF of the selected source.

**Details**:  

- Retrieves either a subset or the entire chain of parameter samples based on the `full_chain` flag.
- Requires submission catalogs to be loaded.

**Example**

.. code-block:: python

    pdf = eval.get_pdf(i_sub=0, full_chain=True)
    print("PDF for source 0 retrieved.")



load_submission
~~~~~~~~~~~~~~~
**Description**:  
Loads a submission catalog or other associated data, such as noise models or metadata.

**Parameters**:

- **`what`** *(str)*:  
  Type of data to load (e.g., "catalog").

**Returns**:

- **`DataFrame`**:  
  Submission catalog or associated data.

**Details**:  

- If `what="catalog"`, the function reads and processes the team's submission catalog.
- Supports additional data types, such as noise or metadata, if available.

**Example**

.. code-block:: python

    submission_catalog = eval.load_submission("catalog")
    print("Submission catalog loaded:", submission_catalog)



load_noise
~~~~~~~~~~
**Description**:  
Loads the noise model from the submitted data or default settings.

**Parameters**:

- **`submitted_noise`** *(bool)*:  
  Whether to use the submitted noise data (default: `False`).

**Returns**:

- **`callable`**:  
  Noise model function.
- **`str`**:  
  Noise model name.

**Details**:  

- When `submitted_noise=True`, the function reads noise parameters provided by the team.
- Otherwise, a default noise model is computed.

**Example**

.. code-block:: python

    noise_model, noise_name = eval.load_noise(submitted_noise=True)
    print(f"Loaded noise model: {noise_name}")



Main Script
~~~~~~~~~~~
**Description**:
An example script for initializing `MBHBEval` and running basic operations.

**Example**

.. code-block:: python

    if __name__ == "__main__":
        eval = MBHBEval(
            team="Gee-moo",
            workdir="/home/user/workdir",
            sangria_fn="LDC2_sangria_training_v2.h5"
        )
        eval.load_from_workspace()
        eval.add_submission_snr()
        print("Max overlaps:", eval.get_max_overlap())

Workspace and Injection Management
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

load_injection
~~~~~~~~~~~~~~
**Description**:  
Loads the injection catalog from the Sangria dataset. The injection catalog contains the "true" source parameters used to generate the dataset.

**Parameters**:

- **`sangria_fn`** *(str)*:  
  Path to the Sangria dataset file.

**Returns**:

- **`DataFrame`**:  
  The injection catalog, where each row corresponds to a true source in the dataset.

**Details**:  

- Reads the MBHB catalog from the dataset using the `h5py` library or equivalent.
- Handles large datasets efficiently, ensuring all required attributes (e.g., time of merger, masses, spins) are included.

**Example**

.. code-block:: python

    injection_catalog = eval.load_injection("path/to/sangria.h5")
    print("Injection catalog loaded successfully:")
    print(injection_catalog)



save_workspace
~~~~~~~~~~~~~~
**Description**:  
Saves all relevant data and matched quantities into a pickle file for future use. This includes the noise model, injection catalog, submission catalog, and any computed matches.

**Details**:  

- The workspace is saved as a dictionary with the following keys:

  - **`noise`**: The noise model function.
  - **`inj_cat`**: Injection catalog in structured array format.
  - **`sub_cat`**: Submission catalog in structured array format.
  - **`match`**: Matches between injection and submission catalogs (if available).

**Saves**:

- A pickle file containing the workspace, saved to the working directory.

**Example**

.. code-block:: python

    eval.save_workspace()
    print("Workspace saved for future use.")



load_from_workspace
~~~~~~~~~~~~~~~~~~~
**Description**:  
Loads previously saved workspace data, including matches, catalogs, and noise models. If no saved workspace is found, it computes matches and saves the workspace.

**Modifies**:

- **`self.match`** *(dict)*: Matches between injection and submission catalogs.
- **`self.sub_cat_df`, `self.inj_cat_df`** *(DataFrame)*: Submission and injection catalogs.

**Details**:  

- The workspace is loaded from a pickle file.
- If no file exists, `make_match` is called to compute matches, and the workspace is saved.

**Example**

.. code-block:: python

    eval.load_from_workspace()
    print("Workspace loaded successfully.")



Matching and Analysis
~~~~~~~~~~~~~~~~~~~~~

make_match
~~~~~~~~~~
**Description**:  
Matches the submission catalog with the injection catalog based on overlap thresholds. For each source in the injection catalog, it identifies one or more matches in the submission catalog above a specified overlap threshold.

**Parameters**:

- **`thresh`** *(float)*:  
  Minimum overlap value to consider a match (default: 0.1).
- **`oversample`** *(int)*:  
  Oversampling factor for frequency-domain calculations (default: 2).

**Returns**:

- **`dict`**:  
  A dictionary where each key corresponds to an injection source index, and the values are lists of tuples `(submission index, overlap value)`.

**Details**:  

- Supports multiple matches for a single injection source.
- Matches are stored in the `self.match` attribute for future analysis.

**Example**

.. code-block:: python

    matches = eval.make_match(thresh=0.2)
    print("Matches between injection and submission catalogs:")
    print(matches)



compute_overlap
~~~~~~~~~~~~~~~
**Description**:  
Computes the overlap between two sources, weighted by the noise model. The overlap measures the similarity of two signals based on their frequency-domain representation.

**Parameters**:

- **`s1`, `s2`** *(dict)*:  
  Source parameters for the two sources to compare.
- **`oversample`** *(int)*:  
  Oversampling factor for frequency-domain calculations (default: 2).
- **`A1`, `E1`** *(optional)*:  
  Precomputed TDI A and E data for the first source.
- **`returnAE`** *(bool)*:  
  Whether to return TDI A and E data (default: False).

**Returns**:

- **`float`**:  
  Overlap value between the two sources.

**Optional**:

- If `returnAE=True`, also returns the TDI A and E data for both sources.

**Details**:  

- The overlap is computed as:  

  .. math::  
      \mathcal{O} = \frac{|(s_1 | s_2)|}{\sqrt{(s_1 | s_1)(s_2 | s_2)}}

  where \( (s_1 | s_2) \) is the noise-weighted inner product.

**Example**

.. code-block:: python

    overlap = eval.compute_overlap(source1_params, source2_params, oversample=2)
    print("Overlap between the two sources:", overlap)



Detection Analysis
~~~~~~~~~~~~~~~~~~

get_spurious_detection
~~~~~~~~~~~~~~~~~~~~~~
**Description**:  
Identifies spurious detections in the submission catalog. Spurious detections are sources in the submission catalog that do not match any source in the injection catalog.

**Returns**:

- **`DataFrame`**:  
  Subset of the submission catalog containing spurious detections.

**Details**:  

- A source is classified as spurious if it has no valid matches in the injection catalog above a specified overlap threshold.

**Example**

.. code-block:: python

    spurious_detections = eval.get_spurious_detection()
    print("Spurious detections identified:")
    print(spurious_detections)



get_true_detection
~~~~~~~~~~~~~~~~~~
**Description**:  
Identifies true detections based on overlap thresholds. A true detection is a source in the submission catalog that matches an injection source above a specified overlap threshold.

**Parameters**:

- **`thresh`** *(float)*:  
  Overlap threshold to classify true detections (default: 0.9).
- **`injection`** *(bool)*:  
  If `True`, identifies true detections from the injection catalog; otherwise, from the submission catalog.

**Returns**:

- **`DataFrame`**:  
  Subset of the catalog containing true detections.

**Details**:  

- True detections must satisfy the overlap threshold.
- Supports analysis from either the injection or submission perspective.

**Example**

.. code-block:: python

    true_detections = eval.get_true_detection(thresh=0.95, injection=True)
    print("True detections identified:")
    print(true_detections)
    

   
get_partial_detection
~~~~~~~~~~~~~~~~~~~~~

**Description**:  
Identifies partially detected sources with overlaps below a specified threshold. A partial detection is a source that has matches but does not meet the overlap threshold for a true detection.

**Parameters**:

- **`thresh`** *(float)*:  
  Overlap threshold to classify partial detections (default: 0.9).
- **`injection`** *(bool)*:  
  If `True`, identifies partial detections from the injection catalog; otherwise, from the submission catalog.

**Returns**:

- **`DataFrame`**:  
  Subset of the catalog containing partial detections.

**Details**:  

- Partial detections have matches with overlaps below the threshold but are not spurious.
- Useful for evaluating marginally detected sources or catalog inconsistencies.

**Example**

.. code-block:: python

    partial_detections = eval.get_partial_detection(thresh=0.8, injection=True)
    print("Partial detections identified:")
    print(partial_detections)



get_max_overlap
~~~~~~~~~~~~~~~~~~~
**Description**:  
Retrieves the maximum overlap value for each source in the injection catalog.

**Returns**:

- **`list`**:  
  A list of maximum overlap values for all sources in the injection catalog.

**Details**:  

- Uses the matches stored in `self.match` to determine the maximum overlap for each source.
- If a source has no matches, its overlap is recorded as 0.

**Example**

.. code-block:: python

    max_overlaps = eval.get_max_overlap()
    print("Maximum overlap values for each injection source:")
    print(max_overlaps)



get_lowmatch
~~~~~~~~~~~~~~~~~~~
**Description**:  
Identifies sources in the submission catalog with multiple matches below a specified overlap threshold. Low matches indicate ambiguity or insufficient detection quality.

**Parameters**:

- **`thresh`** *(float)*:  
  Overlap threshold to identify low matches (default: 0.9).

**Returns**:

- **`dict`**:  
  A dictionary where each key is a submission source index, and the value is a list of corresponding injection matches.

**Details**:  

- Low matches occur when multiple matches exist for a source, but none exceed the overlap threshold.
- Helps diagnose ambiguous matches and evaluate catalog quality.

**Example**

.. code-block:: python

    low_matches = eval.get_lowmatch(thresh=0.85)
    print("Low matches identified:")
    print(low_matches)



get_spurious_detection
~~~~~~~~~~~~~~~~~~~~~~
**Description**:  
Identifies spurious detections in the submission catalog. Spurious detections are sources that do not match any injection source.

**Returns**:

- **`DataFrame`**:  
  Subset of the submission catalog containing spurious detections.

**Details**:  

- A spurious detection is defined as a source with no valid matches in the injection catalog.
- Useful for identifying false positives or artifacts in the submission catalog.

**Example**

.. code-block:: python

    spurious_detections = eval.get_spurious_detection()
    print("Spurious detections identified:")
    print(spurious_detections)



get_single_detection
~~~~~~~~~~~~~~~~~~~~
**Description**:  
Identifies unique matches for each source in the injection catalog. Ensures that only one submission source is matched to each injection source.

**Parameters**:

- **`thresh`** *(float)*:  
  Overlap threshold to classify a match (default: 0.9).

**Returns**:

- **`tuple`**:  
  Two `DataFrames`:  
  - The first contains the injection sources with unique matches.  
  - The second contains the corresponding submission sources.

**Details**:  

- Filters out multiple matches to enforce a one-to-one correspondence.
- Helps in scenarios requiring strict mapping between injection and submission catalogs.

**Example**

.. code-block:: python

    single_injections, single_submissions = eval.get_single_detection(thresh=0.9)
    print("Single detections identified:")
    print(single_injections, single_submissions)



_get_best_match
~~~~~~~~~~~~~~~~~~~
**Description**:  
Retrieves the best match for each source in the injection catalog. The best match is the one with the highest overlap value above the specified threshold.

**Parameters**:

- **`thresh`** *(float)*:  
  Overlap threshold to consider a match valid (default: 0.9).
- **`return_index`** *(bool)*:  
  If `True`, also returns the indices of the matched injection sources (default: `False`).

**Returns**:

- **`tuple`**:  
  Two `DataFrames`:  
  - The first contains the matched submission sources.  
  - The second contains the matched injection sources.  
  - Optionally, a list of indices if `return_index=True`.

**Details**:  

- Uses `self.match` to identify the best match for each injection source.
- Filters out matches with overlap values below the threshold.

**Example**

.. code-block:: python

    sub_matches, inj_matches, indices = eval._get_best_match(thresh=0.9, return_index=True)
    print("Best matches identified:")
    print(sub_matches, inj_matches, indices)



add_submission_snr
~~~~~~~~~~~~~~~~~~~
**Description**:  
Calculates and adds the signal-to-noise ratio (SNR) for each source in the submission catalog.

**Modifies**:

- Adds an `snr` column to `self.sub_cat`, containing the computed SNR values.

**Details**:  

- Computes the SNR using the `compute_snr` method for each source.
- Requires a noise model to be loaded for accurate calculations.

**Example**

.. code-block:: python

    eval.add_submission_snr()
    print("SNR column added to submission catalog:")
    print(eval.sub_cat[["snr"]])



compute_scaled_error
~~~~~~~~~~~~~~~~~~~~
**Description**:  
Calculates the scaled error between two sources, weighted by the noise model. This metric assesses the dissimilarity between two signals.

**Parameters**:

- **`s1`, `s2`** *(dict)*:  
  Source parameters for the two sources to compare.
- **`oversample`** *(int)*:  
  Oversampling factor for frequency-domain calculations (default: 2).
- **`A1`, `E1`** *(optional)*:  
  Precomputed TDI A and E data for the first source.
- **`returnAE`** *(bool)*:  
  Whether to return TDI A and E data (default: `False`).

**Returns**:

- **`float`**:  
  Scaled error value between the two sources.

**Details**:  

- The scaled error is calculated using:  

  .. math::  
      \text{Error} = (s_1 | s_1) + (s_2 | s_2) - 2 \cdot (s_1 | s_2)

  where \( (s_1 | s_2) \) is the noise-weighted inner product.

**Example**

.. code-block:: python

    scaled_error = eval.compute_scaled_error(source1_params, source2_params, oversample=2)
    print("Scaled error between the two sources:", scaled_error)


compute_scaled_error
~~~~~~~~~~~~~~~~~~~~
**Description**:  
Calculates the scaled error between two sources, weighted by the noise model. This metric assesses the dissimilarity between two signals.

**Parameters**:

- **`s1`, `s2`** *(dict)*:  
  Source parameters for the two sources to compare.
- **`oversample`** *(int)*:  
  Oversampling factor for frequency-domain calculations (default: `2`).
- **`A1`, `E1`** *(optional)*:  
  Precomputed TDI A and E data for the first source.
- **`returnAE`** *(bool)*:  
  Whether to return TDI A and E data (default: `False`).

**Returns**:

- **`float`**:  
  Scaled error value between the two sources.

**Details**:  

- The scaled error is calculated as:  

  .. math::  
      \text{Error} = (s_1 | s_1) + (s_2 | s_2) - 2 \cdot (s_1 | s_2)

  where \( (s_1 | s_2) \) is the noise-weighted inner product.

**Example**

.. code-block:: python

    scaled_error = eval.compute_scaled_error(source1_params, source2_params, oversample=2)
    print("Scaled error between the two sources:", scaled_error)
    
    
make_match
~~~~~~~~~~
**Description**:  
Matches the submission catalog with the injection catalog based on overlap thresholds.

**Parameters**:

- **`thresh`** *(float)*:  
  Minimum overlap value to consider a match (default: `0.1`).
- **`oversample`** *(int)*:  
  Oversampling factor for frequency-domain calculations (default: `2`).

**Returns**:

- **`dict`**:  
  A dictionary where each key corresponds to an injection source index, and the values are lists of tuples `(submission index, overlap value)`.

**Details**:  

- Matches are stored in `self.match`.
- Handles multiple matches for a single injection source if they exceed the threshold.

**Example**

.. code-block:: python

    matches = eval.make_match(thresh=0.2)
    print("Matches identified:", matches)
    
ake_match
~~~~~~~~~~
**Description**:  
Matches the submission catalog with the injection catalog based on overlap thresholds.

**Parameters**:

- **`thresh`** *(float)*:  
  Minimum overlap value to consider a match (default: `0.1`).
- **`oversample`** *(int)*:  
  Oversampling factor for frequency-domain calculations (default: `2`).

**Returns**:

- **`dict`**:  
  A dictionary where each key corresponds to an injection source index, and the values are lists of tuples `(submission index, overlap value)`.

**Details**:  

- Matches are stored in `self.match`.
- Handles multiple matches for a single injection source if they exceed the threshold.

**Example**

.. code-block:: python

    matches = eval.make_match(thresh=0.2)
    print("Matches identified:", matches)


ake_match
~~~~~~~~~~
**Description**:  
Matches the submission catalog with the injection catalog based on overlap thresholds.

**Parameters**:

- **`thresh`** *(float)*:  
  Minimum overlap value to consider a match (default: `0.1`).
- **`oversample`** *(int)*:  
  Oversampling factor for frequency-domain calculations (default: `2`).

**Returns**:

- **`dict`**:  
  A dictionary where each key corresponds to an injection source index, and the values are lists of tuples `(submission index, overlap value)`.

**Details**:  

- Matches are stored in `self.match`.
- Handles multiple matches for a single injection source if they exceed the threshold.

**Example**

.. code-block:: python

    matches = eval.make_match(thresh=0.2)
    print("Matches identified:", matches)


get_AE
~~~~~~
**Description**:  
Retrieves the TDI A and E data for a given source. These observables are used in overlap and error calculations.

**Parameters**:

- **`i_s`** *(int)*:  
  Index of the source in the catalog.
- **`oversample`** *(int)*:  
  Oversampling factor for frequency-domain calculations (default: `2`).

**Returns**:

- **`tuple`**:  
  Two arrays representing the TDI A and E data for the source.

**Details**:  

- Computes TDI A and E data from source parameters using frequency-domain transformations.
- Utilizes the FastBHB library for waveform generation.

**Example**

.. code-block:: python

    A, E = eval.get_AE(0, oversample=2)
    print("TDI A and E data retrieved for source 0.")


add_submission_snr
~~~~~~~~~~~~~~~~~~~
**Description**:  
Calculates and adds the signal-to-noise ratio (SNR) for each source in the submission catalog.

**Modifies**:

- Adds an `snr` column to `self.sub_cat`, containing the computed SNR values.

**Details**:  

- Computes the SNR for each source using the `compute_snr` method.
- Requires a noise model to be loaded for accurate calculations.

**Example**

.. code-block:: python

    eval.add_submission_snr()
    print("SNR column added to submission catalog:")
    print(eval.sub_cat[["snr"]])


get_lowmatch
~~~~~~~~~~~~
**Description**:  
Identifies sources in the submission catalog with multiple matches below a specified overlap threshold.

**Parameters**:

- **`thresh`** *(float)*:  
  Overlap threshold to identify low matches (default: `0.9`).

**Returns**:

- **`dict`**:  
  A dictionary where each key is a submission source index, and the value is a list of corresponding injection matches.

**Details**:  

- Low matches occur when multiple matches exist for a source, but none exceed the overlap threshold.
- Useful for identifying ambiguous detections.

**Example**

.. code-block:: python

    low_matches = eval.get_lowmatch(thresh=0.85)
    print("Low matches identified:")
    print(low_matches)



get_spurious_detection
~~~~~~~~~~~~~~~~~~~~~~
**Description**:  
Identifies spurious detections in the submission catalog. Spurious detections are sources that do not match any injection source.

**Returns**:

- **`DataFrame`**:  
  Subset of the submission catalog containing spurious detections.

**Details**:  

- A spurious detection is defined as a source with no valid matches in the injection catalog.
- Useful for identifying false positives or artifacts in the submission catalog.

**Example**

.. code-block:: python

    spurious_detections = eval.get_spurious_detection()
    print("Spurious detections identified:")
    print(spurious_detections)


get_partial_detection
~~~~~~~~~~~~~~~~~~~~~
**Description**:  
Identifies partially detected sources with overlaps below a specified threshold.

**Parameters**:

- **`thresh`** *(float)*:  
  Overlap threshold to classify partial detections (default: `0.9`).
- **`injection`** *(bool)*:  
  If `True`, identifies partial detections from the injection catalog; otherwise, from the submission catalog.

**Returns**:

- **`DataFrame`**:  
  Subset of the catalog containing partial detections.

**Details**:  

- Partial detections are defined as sources with valid matches below the threshold.
- Useful for evaluating borderline cases and catalog inconsistencies.

**Example**

.. code-block:: python

    partial_detections = eval.get_partial_detection(thresh=0.8, injection=True)
    print("Partial detections identified:")
    print(partial_detections)

get_max_overlap
~~~~~~~~~~~~~~~
**Description**:  
Retrieves the maximum overlap value for each source in the injection catalog.

**Returns**:

- **`list`**:  
  A list of maximum overlap values for all sources in the injection catalog.

**Details**:  

- Uses the matches stored in `self.match` to determine the maximum overlap for each source.
- If a source has no matches, its overlap is recorded as `0`.

**Example**

.. code-block:: python

    max_overlaps = eval.get_max_overlap()
    print("Maximum overlap values for each injection source:")
    print(max_overlaps)

get_true_detection
~~~~~~~~~~~~~~~~~~
**Description**:  
Identifies true detections based on overlap thresholds. A true detection is a source in the submission catalog that matches an injection source above a specified overlap threshold.

**Parameters**:

- **`thresh`** *(float)*:  
  Overlap threshold to classify true detections (default: 0.9).
- **`injection`** *(bool)*:  
  If `True`, identifies true detections from the injection catalog; otherwise, from the submission catalog.

**Returns**:

- **`DataFrame`**:  
  Subset of the catalog containing true detections.

**Details**:  

- True detections must satisfy the overlap threshold.
- Supports analysis from either the injection or submission perspective.

**Example**

.. code-block:: python

    # Identify true detections with a threshold of 0.95
    true_detections = eval.get_true_detection(thresh=0.95, injection=True)
    print(f"Number of true detections: {len(true_detections)}")


_get_best_match
~~~~~~~~~~~~~~~~~~~
**Description**:  
Retrieves the best match for each source in the injection catalog. The best match is the one with the highest overlap value above the specified threshold.

**Parameters**:

- **`thresh`** *(float)*:  
  Overlap threshold to consider a match valid (default: 0.9).
- **`return_index`** *(bool)*:  
  If `True`, also returns the indices of the matched injection sources (default: `False`).

**Returns**:

- **`tuple`**:  
  Two `DataFrames`:  
  - The first contains the matched submission sources.  
  - The second contains the matched injection sources.  
  - Optionally, a list of indices if `return_index=True`.

**Details**:  

- Uses `self.match` to identify the best match for each injection source.
- Filters out matches with overlap values below the threshold.

**Example**

.. code-block:: python

    # Retrieve best matches with overlap threshold of 0.9
    sub_matches, inj_matches, indices = eval._get_best_match(thresh=0.9, return_index=True)
    print(f"Number of best matches: {len(sub_matches)}")


Main Script
~~~~~~~~~~~
**Description**:  
Demonstrates the usage of `MBHBEval` to evaluate submission catalogs, compute matches, and analyze detection quality.

**Example**

.. code-block:: python

    from mbhbeval import MBHBEval

    if __name__ == "__main__":
        # Initialize the evaluator
        eval = MBHBEval(
            team="Gee-moo",
            workdir="/path/to/workdir",
            sangria_fn="LDC2_sangria_training_v2.h5"
        )

        # Load workspace or compute matches
        eval.load_from_workspace()

        # Compute and analyze true detections
        true_detections = eval.get_true_detection(thresh=0.9)
        print(f"Number of true detections: {len(true_detections)}")

        # Analyze spurious detections
        spurious_detections = eval.get_spurious_detection()
        print(f"Number of spurious detections: {len(spurious_detections)}")

































    
