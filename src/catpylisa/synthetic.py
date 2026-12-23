"""Seeded synthetic catalogues for tests, examples and a local workflow (CAT-12).

Nothing here is derived from LDC or team data. Every value is drawn from a
``numpy.random.Generator``, so the same seed gives the same catalogue on every
platform supported by numpy's PCG64.

Units (also exported as :data:`GB_UNITS` and :data:`MBHB_UNITS`):

Galactic binaries, column names of the LDC injection table
``Full_SNR_reduce.csv``:

=================  ==========================  ==================================
Column             Unit                        Synthetic distribution
=================  ==========================  ==================================
``Frequency``      Hz                          uniform [1e-3, 1e-2]
``Amplitude``      dimensionless strain        log-uniform [1e-23, 1e-21]
``fdot``           Hz/s                        log-uniform [1e-18, 1e-15]
``lat``            rad, ecliptic latitude      isotropic, [-pi/2, pi/2]
``lon``            rad, ecliptic longitude     uniform [0, 2 pi]
``iota``           rad, inclination            isotropic, [0, pi]
``phi``            rad, initial phase          uniform [0, 2 pi]
``Pol``            rad, polarisation           uniform [0, pi]
``Error_<param>``  unit of ``<param>``         1-sigma; see :func:`gb_catalogue`
``SNR``            dimensionless               uniform [7, 100]
=================  ==========================  ==================================

The GB waveform is invariant under ``Pol -> Pol + pi``; the LDC table uses
[0, 2 pi], the generator uses [0, pi].

Massive black hole binaries, column names of ``INJ_MBHB.csv`` as defined in
``catpylisa.mbhb.mbhb_catalog_handler``:

===========  ===================================  ===============================
Column       Unit                                 Synthetic distribution
===========  ===================================  ===============================
``Deltat``   s, coalescence time offset           uniform [0, 1 yr]
``dist``     Mpc, luminosity distance             log-uniform [1e3, 2e5]
``beta``     rad, ecliptic latitude               isotropic, [-pi/2, pi/2]
``lambda``   rad, ecliptic longitude              uniform [0, 2 pi]
``inc``      rad, inclination                     isotropic, [0, pi]
``m1``       solar masses (detector frame)        log-uniform [1e5, 1e7]
``m2``       solar masses (detector frame)        ``m1 * q``, q uniform [0.1, 1]
``phi``      rad, phase                           uniform [0, 2 pi]
``psi``      rad, polarisation                    uniform [0, pi]
``chi1``     dimensionless aligned spin           uniform [-1, 1]
``chi2``     dimensionless aligned spin           uniform [-1, 1]
``SNR``      dimensionless                        uniform [10, 1000]
===========  ===================================  ===============================

The plot labels in ``mbhbCatalogFusion`` call the spins "in rad"; they are
dimensionless spin projections.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # pandas is part of the "science" extra
    import pandas as pd

GENERATOR_VERSION = 1
YEAR_S = 365.25 * 86400.0

GB_PARAMS = ["Frequency", "Amplitude", "fdot", "lat", "lon", "iota", "phi", "Pol"]
#: Column order of the LDC injection table ``Full_SNR_reduce.csv``.
GB_INJECTION_COLUMNS = GB_PARAMS + [f"Error_{p}" for p in GB_PARAMS] + ["SNR"]
GB_UNITS = {
    "Frequency": "Hz",
    "Amplitude": "1",
    "fdot": "Hz/s",
    "lat": "rad",
    "lon": "rad",
    "iota": "rad",
    "phi": "rad",
    "Pol": "rad",
    "SNR": "1",
}

MBHB_PARAMS = ["Deltat", "dist", "beta", "lambda", "inc", "m1", "m2", "phi", "psi", "chi1", "chi2"]
#: Column order of ``INJ_MBHB.csv`` (``mbhb_catalog_handler``).
MBHB_COLUMNS = MBHB_PARAMS + [f"Error_{p}" for p in MBHB_PARAMS] + ["SNR"]
MBHB_UNITS = {
    "Deltat": "s",
    "dist": "Mpc",
    "beta": "rad",
    "lambda": "rad",
    "inc": "rad",
    "m1": "Msun",
    "m2": "Msun",
    "phi": "rad",
    "psi": "rad",
    "chi1": "1",
    "chi2": "1",
    "SNR": "1",
}


def gb_catalogue(rng: np.random.Generator, n: int) -> "pd.DataFrame":
    """``n`` galactic binaries with 1-sigma errors of the order of LDC Sangria posteriors.

    Errors: ``Error_Frequency`` uniform [0.5, 2] nHz, ``Error_Amplitude`` 5-20 %
    of the amplitude, ``Error_fdot`` 20-80 % of fdot, angles uniform [0.02, 0.2] rad.

    The draw order is fixed: changing it changes every CAT-06 baseline.
    """
    import pandas as pd

    data = {
        "Frequency": rng.uniform(1e-3, 1e-2, n),
        "Amplitude": 10 ** rng.uniform(-23.0, -21.0, n),
        "fdot": 10 ** rng.uniform(-18.0, -15.0, n),
        "lon": rng.uniform(0.0, 2 * np.pi, n),
        "lat": np.arcsin(rng.uniform(-1.0, 1.0, n)),
        "iota": np.arccos(rng.uniform(-1.0, 1.0, n)),
        "phi": rng.uniform(0.0, 2 * np.pi, n),
        "Pol": rng.uniform(0.0, np.pi, n),
    }
    data["Error_Frequency"] = rng.uniform(0.5e-9, 2e-9, n)
    data["Error_Amplitude"] = data["Amplitude"] * rng.uniform(0.05, 0.2, n)
    data["Error_fdot"] = data["fdot"] * rng.uniform(0.2, 0.8, n)
    for p in ("lon", "lat", "iota", "phi", "Pol"):
        data[f"Error_{p}"] = rng.uniform(0.02, 0.2, n)
    data["SNR"] = rng.uniform(7.0, 100.0, n)
    return pd.DataFrame(data)


def perturbed_gb_catalogue(
    rng: np.random.Generator, cat: "pd.DataFrame", n_keep: int, scale: float
) -> "pd.DataFrame":
    """Another pipeline's view of the first ``n_keep`` sources of ``cat``.

    Each parameter moves by ``scale`` times its error times a standard normal
    draw; errors are rescaled by uniform [0.8, 1.2] and SNR by [0.9, 1.1].
    """
    out = cat.iloc[:n_keep].copy().reset_index(drop=True)
    for p in ("Frequency", "Amplitude", "fdot", "lon", "lat", "iota", "phi", "Pol"):
        out[p] = out[p] + scale * out[f"Error_{p}"] * rng.standard_normal(n_keep)
        out[f"Error_{p}"] = out[f"Error_{p}"] * rng.uniform(0.8, 1.2, n_keep)
    out["SNR"] = out["SNR"] * rng.uniform(0.9, 1.1, n_keep)
    return out


def gb_injection_table(cat: "pd.DataFrame") -> "pd.DataFrame":
    """``cat`` in the layout of ``Full_SNR_reduce.csv``: injected values, zero errors."""
    out = cat[GB_PARAMS + ["SNR"]].copy()
    for p in GB_PARAMS:
        out[f"Error_{p}"] = 0.0
    return out[GB_INJECTION_COLUMNS]


def gb_sources(rng: np.random.Generator, n: int) -> list[dict[str, float]]:
    """``n`` sources with LDC/FastGB parameter names (Hz, Hz/s, strain, rad)."""
    return [
        {
            "Frequency": float(rng.uniform(1e-3, 8e-3)),
            "FrequencyDerivative": float(10 ** rng.uniform(-18.0, -16.0)),
            "Amplitude": float(10 ** rng.uniform(-23.0, -21.5)),
            "EclipticLatitude": float(np.arcsin(rng.uniform(-1.0, 1.0))),
            "EclipticLongitude": float(rng.uniform(0.0, 2 * np.pi)),
            "Polarization": float(rng.uniform(0.0, np.pi)),
            "Inclination": float(np.arccos(rng.uniform(-1.0, 1.0))),
            "InitialPhase": float(rng.uniform(0.0, 2 * np.pi)),
        }
        for _ in range(n)
    ]


def mbhb_catalogue(rng: np.random.Generator, n: int) -> "pd.DataFrame":
    """``n`` massive black hole binaries in the ``INJ_MBHB.csv`` layout.

    Errors: ``Error_Deltat`` uniform [1, 100] s, ``Error_dist`` 5-50 % of the
    distance, mass errors 0.1-10 % of the mass, angle errors uniform
    [0.01, 0.5] rad, spin errors uniform [0.01, 0.3].
    """
    import pandas as pd

    m1 = 10 ** rng.uniform(5.0, 7.0, n)
    data = {
        "Deltat": rng.uniform(0.0, YEAR_S, n),
        "dist": 10 ** rng.uniform(3.0, np.log10(2e5), n),
        "beta": np.arcsin(rng.uniform(-1.0, 1.0, n)),
        "lambda": rng.uniform(0.0, 2 * np.pi, n),
        "inc": np.arccos(rng.uniform(-1.0, 1.0, n)),
        "m1": m1,
        "m2": m1 * rng.uniform(0.1, 1.0, n),
        "phi": rng.uniform(0.0, 2 * np.pi, n),
        "psi": rng.uniform(0.0, np.pi, n),
        "chi1": rng.uniform(-1.0, 1.0, n),
        "chi2": rng.uniform(-1.0, 1.0, n),
    }
    data["Error_Deltat"] = rng.uniform(1.0, 100.0, n)
    data["Error_dist"] = data["dist"] * rng.uniform(0.05, 0.5, n)
    for p in ("beta", "lambda", "inc", "phi", "psi"):
        data[f"Error_{p}"] = rng.uniform(0.01, 0.5, n)
    for p in ("m1", "m2"):
        data[f"Error_{p}"] = data[p] * rng.uniform(0.001, 0.1, n)
    for p in ("chi1", "chi2"):
        data[f"Error_{p}"] = rng.uniform(0.01, 0.3, n)
    data["SNR"] = rng.uniform(10.0, 1000.0, n)
    return pd.DataFrame(data)[MBHB_COLUMNS]


def write_synthetic_workdir(
    root: str | Path,
    seed: int = 20261229,
    n_gb: int = 200,
    n_mbhb: int = 15,
    teams: tuple[str, ...] = ("team_A", "team_B"),
) -> dict:
    """Write a synthetic workdir and return its manifest.

    Layout (under ``root``)::

        DATA_error_from_posterior/Full_SNR_reduce.csv   GB injections (LDC layout)
        DATA_error_from_posterior/INJ_MBHB.csv          MBHB injections
        synthetic/gb_<team>.csv                         recovered GB catalogues
        synthetic/MANIFEST.json                         seed, sizes, units, files

    Team catalogues are *not* written under the names of real submissions
    (``APC_full.csv``...): those files hold posterior test statistics that a
    synthetic generator cannot honestly reproduce.
    """
    root = Path(root)
    data_dir = root / "DATA_error_from_posterior"
    synth_dir = root / "synthetic"
    data_dir.mkdir(parents=True, exist_ok=True)
    synth_dir.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(seed)
    gb = gb_catalogue(rng, n_gb)
    files = {"DATA_error_from_posterior/Full_SNR_reduce.csv": gb_injection_table(gb)}
    for i, team in enumerate(teams):
        n_keep = int(n_gb * (0.8 - 0.1 * i)) if len(teams) > 1 else n_gb
        files[f"synthetic/gb_{team}.csv"] = perturbed_gb_catalogue(rng, gb, max(n_keep, 1), scale=1.0)
    files["DATA_error_from_posterior/INJ_MBHB.csv"] = mbhb_catalogue(rng, n_mbhb)

    for rel, frame in files.items():
        frame.to_csv(root / rel, index=False)

    manifest = {
        "generator": "catpylisa.synthetic",
        "generator_version": GENERATOR_VERSION,
        "seed": seed,
        "numpy_bit_generator": "PCG64",
        "n_gb": n_gb,
        "n_mbhb": n_mbhb,
        "teams": list(teams),
        "files": {rel: len(frame) for rel, frame in files.items()},
        "units": {"gb": GB_UNITS, "mbhb": MBHB_UNITS},
        "note": "Synthetic data, not derived from LDC or team submissions.",
    }
    (synth_dir / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest
