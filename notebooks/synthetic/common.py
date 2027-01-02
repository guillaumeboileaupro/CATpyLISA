"""Shared setup of the synthetic notebooks.

Import this module before any ``catpylisa`` analysis module: those modules read
a configuration file when they are imported, and this one gives them an empty
temporary work directory. No LDC file or team submission is read.
"""

from __future__ import annotations

import atexit
import contextlib
import io
import os
import tempfile
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

FASTGB_DT = 15.0  # s
FASTGB_T = 365.25 * 86400.0  # s
BLUE, ORANGE, GREEN, PINK, BLACK = "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#222222"
LDC_NAMES = {
    "Frequency": "Frequency", "Amplitude": "Amplitude", "FrequencyDerivative": "fdot",
    "EclipticLatitude": "lat", "EclipticLongitude": "lon", "Inclination": "iota",
    "InitialPhase": "phi", "Polarization": "Pol",
}

_directory = tempfile.TemporaryDirectory(prefix="catpylisa-notebook-")
atexit.register(_directory.cleanup)
WORKDIR = Path(_directory.name)
(WORKDIR / "config.yaml").write_text(f"project_root: {WORKDIR}\nworkdir: {WORKDIR}\n", encoding="utf-8")
os.environ["CATPYLISA_CONFIG"] = str(WORKDIR / "config.yaml")
warnings.filterwarnings("ignore", message="IProgress not found")  # progress bars are hidden anyway


def style():
    """Plot style. Call it after the imports: several modules change matplotlib's settings."""
    plt.rcdefaults()
    plt.rcParams.update({
        "figure.dpi": 110, "figure.constrained_layout.use": True, "font.size": 10,
        "axes.grid": True, "grid.alpha": 0.25, "axes.axisbelow": True, "legend.fontsize": 8.5,
        "axes.prop_cycle": plt.cycler(color=[BLUE, ORANGE, GREEN, PINK, BLACK]),
    })


@contextlib.contextmanager
def quiet():
    """Hide progress bars and messages of the analysis code."""
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        yield


def bare(cls):
    """Instance without running ``__init__``, which needs LDC or submission files."""
    return object.__new__(cls)


def evaluator():
    """``GBEval`` with FastGB waveforms and the analytic "sangria" noise."""
    from catpylisa.gb.gbeval import GBEval
    from ldc.waveform.fastGB import FastGB

    gb = bare(GBEval)
    gb.team = "synthetic"
    with quiet():
        gb.noise, gb.noise_name = gb.load_noise(submitted_noise=False)
        gb.GB = FastGB(delta_t=FASTGB_DT, T=FASTGB_T)
    return gb


def waveform_sources(catalogue):
    """Rows of a catalogue as dictionaries with the LDC waveform names."""
    return [{name: float(row[column]) for name, column in LDC_NAMES.items()}
            for row in catalogue.to_dict("records")]


def records(rows):
    """Structured array, the form in which ``GBEval`` keeps its catalogues."""
    names = list(rows[0])
    return np.rec.fromrecords([tuple(r[n] for n in names) for r in rows], names=names)


def check(name, value, limit):
    """Print an acceptance check; stop the notebook if value > limit."""
    value = float(value)
    passed = np.isfinite(value) and value <= limit
    print(f"{'passed' if passed else 'FAILED'}  {name}: {value:.3g} (limit {limit:g})")
    if not passed:
        raise AssertionError(name)
