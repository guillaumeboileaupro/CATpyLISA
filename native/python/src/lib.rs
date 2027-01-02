// SPDX-License-Identifier: GPL-3.0-only
//! Python adapter of `catpylisa-kernels`. Input arrays are copied, then the
//! interpreter lock is released.

use catpylisa_kernels::{overlaps as native_overlaps, Signals};
use pyo3::buffer::{Element, PyBuffer};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

type Arrays = (PyBuffer<f64>, PyBuffer<f64>, PyBuffer<i64>, PyBuffer<i64>);

fn error(err: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(err.to_string())
}

fn copy<T: Element>(py: Python<'_>, buffer: &PyBuffer<T>) -> PyResult<Vec<T>> {
    if buffer.dimensions() != 1 {
        return Err(error("arrays must have one dimension"));
    }
    buffer.to_vec(py)
}

fn indices(py: Python<'_>, buffer: &PyBuffer<i64>) -> PyResult<Vec<usize>> {
    copy(py, buffer)?
        .into_iter()
        .map(|v| usize::try_from(v).map_err(|_| error("offsets and pairs must not be negative")))
        .collect()
}

/// Overlap of each pair of signals.
///
/// A catalogue is `(a, e, offsets, first_bin)`: complex values as float64
/// (real, imaginary) of all signals one after the other, int64 offsets in
/// bins, int64 index of the first bin. `first` and `second` name the pairs.
#[pyfunction]
fn overlaps<'py>(
    py: Python<'py>,
    catalogue_1: Arrays,
    catalogue_2: Arrays,
    first: PyBuffer<i64>,
    second: PyBuffer<i64>,
    threads: usize,
) -> PyResult<Vec<f64>> {
    let read = |c: &Arrays| -> PyResult<_> {
        Ok((
            copy(py, &c.0)?,
            copy(py, &c.1)?,
            indices(py, &c.2)?,
            copy(py, &c.3)?,
        ))
    };
    let (one, two) = (read(&catalogue_1)?, read(&catalogue_2)?);
    let (first, second) = (indices(py, &first)?, indices(py, &second)?);
    if first.len() != second.len() {
        return Err(error("both arrays of pairs need the same length"));
    }
    py.detach(move || {
        let one = Signals::new(one.0, one.1, one.2, one.3)?;
        let two = Signals::new(two.0, two.1, two.2, two.3)?;
        let pairs: Vec<_> = first.into_iter().zip(second).collect();
        native_overlaps(&one, &two, &pairs, threads)
    })
    .map_err(error)
}

#[pymodule]
fn catpylisa_native(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add("__version__", env!("CARGO_PKG_VERSION"))?;
    module.add_function(wrap_pyfunction!(overlaps, module)?)
}
