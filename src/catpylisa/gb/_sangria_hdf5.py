"""Read source vectors from the Sangria HDF5 layout."""

import h5py
import numpy as np


def read_source_vector(dataset: h5py.Dataset) -> np.ndarray:
    """Read a vector or the first column of a source-by-column dataset."""
    if dataset.ndim == 1:
        return dataset[:]
    if dataset.ndim == 2 and dataset.shape[1] > 0:
        return dataset[:, 0]
    raise ValueError(f"{dataset.name}: expected a source vector or a column, got {dataset.shape}")
