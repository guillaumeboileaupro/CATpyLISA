"""Deterministic scientific regression cases for CATpyLISA (CAT-06).

Each case builds seeded synthetic inputs, calls the existing analysis code
unchanged and returns a flat mapping of numpy arrays. ``generate_baselines.py``
stores these arrays as reference fixtures; ``test_scientific_baselines.py``
recomputes them and compares against the stored references.

No real LDC data is used. Units follow the conventions of the code under test:

* Galactic binaries (GB): ``Frequency`` in Hz, ``fdot``/``FrequencyDerivative``
  in Hz/s, ``Amplitude`` dimensionless strain, ecliptic ``lon``/``lat``,
  ``iota``, ``phi``, ``Pol`` in radians, ``SNR`` dimensionless.
* Massive black hole binaries (MBHB): ``m1``/``m2`` in solar masses; the other
  parameters are only averaged or combined, so their units do not affect the
  result.
* Waveforms: FastGB with ``delta_t`` = 15 s and ``T`` = 365.25 days (synthetic
  choice, not the Sangria values) and the analytic "sangria" noise PSD used by
  ``GBEval.load_noise(submitted_noise=False)``.
"""

from __future__ import annotations

import contextlib
import os
import sys
import tempfile
from pathlib import Path
from typing import TYPE_CHECKING, Callable, Dict, Iterator

import numpy as np

if TYPE_CHECKING:  # annotations only; pandas is imported lazily by the cases
    import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
SRC_DIR = REPO_ROOT / "src"
BASELINE_DIR = Path(__file__).resolve().parent / "baselines"

Arrays = Dict[str, np.ndarray]

# Waveform configuration shared by the GB overlap cases.
FASTGB_DT = 15.0  # s
FASTGB_T = 365.25 * 86400.0  # s

GB_PARAMS = ["Frequency", "Amplitude", "fdot", "lon", "lat", "iota", "phi", "Pol"]


@contextlib.contextmanager
def analysis_environment() -> Iterator[None]:
    """Make ``catpylisa`` importable and give the legacy modules a configuration.

    The source tree (``src/``) is put on ``sys.path`` unless
    ``CATPYLISA_TEST_INSTALLED=1``, in which case the installed distribution is
    tested (CAT-18). The legacy modules read their configuration at import time;
    when ``CATPYLISA_CONFIG`` is not set, it points for the duration of the run
    to a temporary ``config.yaml`` whose ``workdir`` is an empty temporary
    folder. Nothing is written in the repository.
    """
    os.environ.setdefault("MPLBACKEND", "Agg")
    if not installed_mode() and str(SRC_DIR) not in sys.path:
        sys.path.insert(0, str(SRC_DIR))
    previous = os.environ.get("CATPYLISA_CONFIG")
    with tempfile.TemporaryDirectory(prefix="catpylisa-baseline-") as workdir:
        if previous is None:
            config = Path(workdir) / "config.yaml"
            config.write_text(f"project_root: {workdir}\nworkdir: {workdir}\n", encoding="utf-8")
            os.environ["CATPYLISA_CONFIG"] = str(config)
        try:
            yield
        finally:
            if previous is None:
                os.environ.pop("CATPYLISA_CONFIG", None)


def installed_mode() -> bool:
    """True when the tests must exercise the installed package, not ``src/``."""
    return os.environ.get("CATPYLISA_TEST_INSTALLED") == "1"


# --------------------------------------------------------------------------
# Synthetic inputs
# --------------------------------------------------------------------------

# The generators live in ``catpylisa.synthetic`` (CAT-12); these names are
# kept so that the cases and the stored baselines stay unchanged.

def synthetic_gb_catalog(rng: np.random.Generator, n: int) -> "pd.DataFrame":
    from catpylisa.synthetic import gb_catalogue

    return gb_catalogue(rng, n)


def perturbed_catalog(rng: np.random.Generator, cat, n_keep: int, scale: float):
    """Copy of the first ``n_keep`` rows, shifted by ``scale`` times the errors."""
    from catpylisa.synthetic import perturbed_gb_catalogue

    return perturbed_gb_catalogue(rng, cat, n_keep, scale)


def synthetic_gb_sources(rng: np.random.Generator, n: int) -> list:
    from catpylisa.synthetic import gb_sources

    return gb_sources(rng, n)


def _bare(cls):
    """Instance without running ``__init__`` (which needs real LDC files)."""
    return object.__new__(cls)


def _fastgb_evaluator():
    from catpylisa.gb.gbeval import GBEval
    from ldc.waveform.fastGB import FastGB

    gb = _bare(GBEval)
    gb.team = "synthetic"
    gb.noise, gb.noise_name = gb.load_noise(submitted_noise=False)
    gb.GB = FastGB(delta_t=FASTGB_DT, T=FASTGB_T)
    return gb


# --------------------------------------------------------------------------
# Cases
# --------------------------------------------------------------------------

def case_gb_fusion() -> Arrays:
    """GB catalogue fusion: interval matching, overlap selection and de-duplication.

    Calls ``FusionProcessor.compare_catalogs_overlap`` (the path used by
    ``main_fusion.py``) for 1 and 3 standard deviations, then
    ``delatedmultiple`` on the written CSV, plus the interval helpers.
    """
    import pandas as pd
    from catpylisa.gb.Fusion import FusionProcessor

    rng = np.random.default_rng(20261223)
    cat1 = synthetic_gb_catalog(rng, 10)
    cat2 = perturbed_catalog(rng, cat1, 7, scale=0.5)
    # Two entries of catalogue 1 close to the same source of catalogue 2,
    # so that de-duplication has something to resolve.
    twin = perturbed_catalog(rng, cat1.iloc[[0]], 1, scale=0.2)
    cat1 = pd.concat([cat1, twin], ignore_index=True)
    gb = _fastgb_evaluator()
    out: Arrays = {}
    with tempfile.TemporaryDirectory(prefix="catpylisa-fusion-") as tmp:
        fp = _bare(FusionProcessor)
        fp.fusion_folder = tmp
        for nb_std in (1, 3):
            os.makedirs(os.path.join(tmp, f"{nb_std}STD", "case", "Data"))
            fp.compare_catalogs_overlap(cat1.to_dict("records"), "C1", gb, cat2.to_dict("records"), "C2", gb,
                                        GB_PARAMS, nb_std, "case")
            csv = os.path.join(tmp, f"{nb_std}STD", "case", "Data", "Fre_Amp_fdo_lon_lat_iot_phi_Pol_C1_C2.csv")
            fused = pd.read_csv(csv)
            cols = sorted(fused.columns)
            out[f"fusion_nb{nb_std}_columns"] = np.array(cols)
            out[f"fusion_nb{nb_std}_values"] = fused[cols].to_numpy(dtype=float)
            fp.delatedmultiple(csv, "1_2")
            dedup = pd.read_csv(csv)
            out[f"dedup_nb{nb_std}_values"] = dedup[cols].to_numpy(dtype=float)
    centers = rng.normal(0.0, 1.0, (50, 2))
    errors = rng.uniform(0.05, 0.6, (50, 2))
    out["interval_overlap"] = np.array(
        [fp.check_overlap((c[0], e[0]), (c[1], e[1])) for c, e in zip(centers, errors)]
    )
    out["std12"] = fp.STD12(errors[:, 0], errors[:, 1])
    dup = fp.find_duplicates([3, 1, 3, 2, 1, 3, 5])
    out["duplicates_keys"] = np.array(sorted(dup))
    out["duplicates_idx"] = np.array([dup[k] + [-1] * (3 - len(dup[k])) for k in sorted(dup)])
    return out


def gb_compare_catalogs_unused() -> None:
    """``FusionProcessor.compare_catalogs`` (no caller in the code base) on a matching pair."""
    from catpylisa.gb.Fusion import FusionProcessor

    rng = np.random.default_rng(3)
    cat = synthetic_gb_catalog(rng, 2)
    _bare(FusionProcessor).compare_catalogs(cat, cat, GB_PARAMS, 1)


def gb_dedup_large_index(path) -> "pd.DataFrame":
    """``FusionProcessor.delatedmultiple`` on a table whose duplicated catalogue-2 index
    (7) is larger than the number of rows (4); a duplicated small index (1) is
    resolved normally."""
    import pandas as pd
    from catpylisa.gb.Fusion import FusionProcessor

    pd.DataFrame({"Index_cat_2": [1, 1, 7, 7], "Overlap_1_2": [0.5, 0.9, 0.8, 0.6]}).to_csv(path, index=False)
    _bare(FusionProcessor).delatedmultiple(str(path), "1_2")
    return pd.read_csv(path)


def case_gb_overlap() -> Arrays:
    """Normalised overlap and scaled error between GB waveforms (FastGB path)."""
    rng = np.random.default_rng(20261224)
    gb = _fastgb_evaluator()
    sources = synthetic_gb_sources(rng, 6)
    shifts = {"Frequency": 2e-9, "Amplitude": 0.1, "EclipticLongitude": 0.05, "InitialPhase": 0.3}
    olap, scaled = [], []
    for src in sources:
        row_o, row_s = [1.0 * gb.compute_overlap(src, src)], [gb.compute_scaled_error(src, src)]
        for key, delta in shifts.items():
            other = dict(src)
            other[key] = src[key] * (1 + delta) if key == "Amplitude" else src[key] + delta
            row_o.append(gb.compute_overlap(src, other))
            row_s.append(gb.compute_scaled_error(src, other))
        olap.append(row_o)
        scaled.append(row_s)
    return {
        "shift_names": np.array(["self"] + list(shifts)),
        "overlap": np.array(olap),
        "scaled_error": np.array(scaled),
        "noise_psd_at_grid": gb.noise(np.logspace(-4.0, -2.0, 25)),
    }


def case_gb_match() -> Arrays:
    """Injection/submission matching (``GBEval.make_match``), FastGB path."""
    import numpy.lib.recfunctions as rfn

    rng = np.random.default_rng(20261225)
    gb = _fastgb_evaluator()
    inj = synthetic_gb_sources(rng, 4)
    names = list(inj[0])
    sub = []
    for i, s in enumerate(inj):
        near = dict(s)
        near["Frequency"] = s["Frequency"] + 1e-9 * (i + 1)
        far = dict(s)
        far["Frequency"] = s["Frequency"] + 5e-6
        sub += [near, far]
    to_rec = lambda rows: np.rec.fromrecords([tuple(r[n] for n in names) for r in rows], names=names)
    gb.inj_cat = to_rec(inj)
    gb.sub_cat = rfn.append_fields(to_rec(sub), "index", np.arange(len(sub)), usemask=False, asrecarray=True)
    out: Arrays = {}
    for label, fn in (("match", gb.make_match), ("match_stefan", gb.make_match_stefan)):
        m = fn(thresh=0.1)
        pairs = [(i, int(j), float(o)) for i in sorted(m) for j, o in m[i]]
        out[f"{label}_pairs"] = np.array(pairs, dtype=float).reshape(-1, 3)
    return out


def case_mbhb_fusion() -> Arrays:
    """MBHB catalogue fusion arithmetic (``mbhbCatalogFusion.MBHBCatalogProcessor``)."""
    from catpylisa.mbhb.mbhbCatalogFusion import MBHBCatalogProcessor as P

    rng = np.random.default_rng(20261226)
    m1 = 10 ** rng.uniform(5.0, 7.0, 20)
    m2 = m1 * rng.uniform(0.1, 1.0, 20)
    s1, s2 = rng.uniform(0.01, 1.0, 20), rng.uniform(0.01, 1.0, 20)
    mu1, mu2 = rng.normal(0, 1, 20), rng.normal(0, 1, 20)
    params = ["Deltat", "dist", "inc", "beta", "lambda", "phi", "psi", "m1", "m2", "chi1", "chi2"]

    def entry():
        d = {p: float(rng.normal(1.0, 0.3)) for p in params}
        d.update({f"Error_{p}": float(rng.uniform(0.01, 0.2)) for p in params})
        d["SNR"] = float(rng.uniform(10, 1000))
        return d

    proc = _bare(P)
    combined = [proc.process_mean_std_catalog(entry(), entry(), injection=inj) for inj in (False, True, False)]
    keys = sorted(combined[0])
    return {
        "chirp_mass": P.chirp_mass(m1, m2),
        "combine_errors": P.combine_errors(s1, s2),
        "upper_limit": np.array([P.upper_limit(a, x, b, y) for a, x, b, y in zip(mu1, s1, mu2, s2)]),
        "lower_limit": np.array([P.lower_limit(a, x, b, y) for a, x, b, y in zip(mu1, s1, mu2, s2)]),
        "interval_overlap": np.array([P.check_overlap((a, x), (b, y)) for a, x, b, y in zip(mu1, s1, mu2, s2)]),
        "combined_keys": np.array(keys),
        "combined_values": np.array([[c[k] for k in keys] for c in combined]),
    }


def case_gmm() -> Arrays:
    """Gaussian-mixture model selection by BIC (``GMM.GMManalyse.gmm_data``).

    ``GaussianMixture`` is created without ``random_state`` in the code under
    test, so the global numpy seed is fixed before the call.
    """
    from catpylisa.gb.GMM import GMManalyse

    rng = np.random.default_rng(20261227)
    data = np.concatenate([rng.normal(-1.0, 0.3, 400), rng.normal(1.5, 0.5, 600)])
    g = _bare(GMManalyse)
    np.random.seed(12345)
    m_best, indo, pdf, pdf_ind, q1, q2, q3 = g.gmm_data(data, n_gauss=5)
    order = np.argsort(m_best.means_.ravel())
    return {
        "n_components": np.array(m_best.n_components),
        "means": m_best.means_.ravel()[order],
        "weights": m_best.weights_[order],
        "covariances": m_best.covariances_.ravel()[order],
        "pdf": pdf,
        "quartiles": np.array([q1, q2, q3], dtype=float),
        "transform_amplitude": g.transform_data(np.array([1e-22, 3e-21]), "Amplitude"),
        "transform_fdot": g.transform_data(np.array([-1e-17, 2e-16]), "FrequencyDerivative"),
    }


def case_normality() -> Arrays:
    """Shapiro-Wilk, D'Agostino-Pearson and Kolmogorov-Smirnov statistics on posteriors."""
    from catpylisa.gb.Normal_Test import NormalTestProcessor

    rng = np.random.default_rng(20261228)
    params = ["Frequency", "Amplitude", "FrequencyDerivative", "EclipticLatitude",
              "EclipticLongitude", "Inclination", "InitialPhase", "Polarization"]
    post = {p: rng.normal(0.0, 1.0, 500) if i % 2 == 0 else rng.gamma(2.0, 1.0, 500) for i, p in enumerate(params)}
    nt = _bare(NormalTestProcessor)
    nt.params_full = params
    out: Arrays = {}
    for name, fn in (("shapiro", nt.shapiro_wilk_aei), ("agostino", nt.agostino_pearson_aei),
                     ("kolmogorov", nt.kolmogorov_smirnov_aei)):
        stats, pvals = fn(post)
        out[f"{name}_stat"] = np.array(stats, dtype=float)
        out[f"{name}_pvalue"] = np.array(pvals, dtype=float)
    return out


def vfastgb_overlap() -> float:
    """Overlap through the VFastGB branch used for teams eth, Gee-moo and apc-l2it."""
    from catpylisa.gb import gbeval
    from catpylisa.gb.gbeval import GBEval
    from ldc.waveform.fastGB import get_default_orbits
    from ldc.waveform.fastGB.fastgb_wrapper import VFastGB

    gb = _bare(GBEval)
    gb.team = "eth"
    gb.noise, gb.noise_name = gb.load_noise(submitted_noise=False)
    gb.GB = VFastGB(delta_t=FASTGB_DT, T=FASTGB_T, N=int(FASTGB_T / FASTGB_DT), orbits=get_default_orbits())
    gbeval.patch_fd_tdixyz_for_fastgb(gb.GB)
    src = synthetic_gb_sources(np.random.default_rng(1), 1)[0]
    return gb.compute_overlap(src, src)


CASES: Dict[str, Callable[[], Arrays]] = {
    "gb_fusion": case_gb_fusion,
    "gb_overlap": case_gb_overlap,
    "gb_match": case_gb_match,
    "mbhb_fusion": case_mbhb_fusion,
    "gmm": case_gmm,
    "normality": case_normality,
}

# Comparison tolerances (rtol, atol) per case, fixed before any refactoring.
# * Closed-form arithmetic: identical operations must give identical floats up
#   to reordering of sums: rtol 1e-12.
# * FastGB waveforms and overlaps: compiled code and FFT-free sums of ~1e3
#   terms; 1e-9 relative covers compiler and BLAS differences, far below the
#   matching threshold 0.1 and any physically meaningful overlap change.
# * GMM: EM converges to a tolerance (sklearn tol=1e-3 on the lower bound);
#   with a fixed seed the result is reproducible on one platform, 1e-6 allows
#   for library-level floating-point differences.
# * Normality tests: closed-form statistics and p-values: rtol 1e-10.
TOLERANCES = {
    "gb_fusion": (1e-12, 0.0),
    "gb_overlap": (1e-9, 1e-14),
    "gb_match": (1e-9, 1e-14),
    "mbhb_fusion": (1e-12, 0.0),
    "gmm": (1e-6, 1e-10),
    "normality": (1e-10, 1e-14),
}

# Behaviour recorded as-is; to be decided by the owner, not silently changed.
KNOWN_DEFECTS = {
    "gb_make_match_stefan_inverted": (
        "GBEval.make_match_stefan (not called anywhere) keeps pairs whose scaled error is "
        "ABOVE the threshold, i.e. the poor matches, because it reuses make_match's "
        "'olap > thresh' test with a distance-like quantity."
    ),
    "gb_compare_catalogs_keyerror": (
        "FusionProcessor.compare_catalogs (not called anywhere) raises KeyError "
        "'Error_Error_<param>' in _average_rows as soon as two rows match."
    ),
    "vfastgb_overlap_typeerror": (
        "GBEval.compute_overlap with the VFastGB generator (teams eth, Gee-moo, apc-l2it new) "
        "raises TypeError: patch_fd_tdixyz_for_fastgb wraps get_fd_tdixyz with a positional "
        "'_src' argument while compute_overlap passes 'template=' as keyword."
    ),
    "gb_dedup_skips_large_index": (
        "Fusion.delatedmultiple loops over row positions i and looks up i as a catalogue-2 index "
        "value, so a catalogue-2 index that is duplicated but >= the number of fused rows is never "
        "de-duplicated (found in CAT-14; affects compare_catalogs_overlap outputs whenever "
        "catalogue 2 has more entries than the fused table)."
    ),
    "gb_limits_naming": (
        "Fusion.upperlimit returns max(mean-std) (lower edge of the intersection) and "
        "Fusion.lowerlimit returns max(mean+std) (upper edge of the union); MBHB upper_limit/lower_limit return the "
        "union edges max(mean+std)/min(mean-std). Names and semantics differ between GB and MBHB."
    ),
    "gb_visualization_chirp_mass": (
        "gb/Visualization.py writes pi**-8/3 and freq**-11/3, which Python reads as (pi**-8)/3 and "
        "(freq**-11)/3, in MChirp and in two plot sources. The displayed chirp mass is wrong by a "
        "frequency-dependent factor, about 9e8 at 3 mHz (found in CAT-21; matching, fusion and "
        "overlap are not affected)."
    ),
}
