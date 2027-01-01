"""Small synthetic GB and MBHB recovery run with machine-readable evidence.

    python tools/notebook_evidence.py OUTPUT_DIRECTORY [--seed SEED]

Runs the installed CATpyLISA package, unchanged, on generated catalogues with
known pairs. Needs the "science" dependencies and ldc (see README), but
neither lisabeta nor any LDC dataset.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import importlib.metadata
import io
import json
import os
import platform
import tempfile
from pathlib import Path
from typing import Iterator

import numpy as np

SCHEMA = "catpylisa/recovery-evidence/1"
FASTGB_DT = 15.0  # s
FASTGB_T = 365.25 * 86400.0  # s
FOUND, MISSING = 0.9, 0.1  # overlap thresholds of docs/source/methods.rst
N_GB, N_MBHB, N_SIGMA = 10, 12, 5
GB_RECOVERED = 8  # injections 0-7; 8 is phase shifted, 9 is missing
MBHB_RECOVERED = 10  # injections 0-9; 10 and 11 are missing
MBHB_MATCH_PARAMS = ("Deltat", "m1", "m2")
PHASE_SHIFT = 1.2  # rad


@contextlib.contextmanager
def _configuration() -> Iterator[None]:
    """Legacy modules read a configuration at import time; give them an empty one."""
    os.environ.setdefault("MPLBACKEND", "Agg")
    previous = os.environ.get("CATPYLISA_CONFIG")
    with tempfile.TemporaryDirectory(prefix="catpylisa-evidence-") as workdir:
        config = Path(workdir) / "config.yaml"
        config.write_text(f"project_root: {workdir}\nworkdir: {workdir}\n", encoding="utf-8")
        os.environ["CATPYLISA_CONFIG"] = str(config)
        try:
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                yield
        finally:
            if previous is None:
                del os.environ["CATPYLISA_CONFIG"]
            else:
                os.environ["CATPYLISA_CONFIG"] = previous


def _evaluator():
    """``GBEval`` with the analytic "sangria" noise, without reading LDC files."""
    from catpylisa.gb.gbeval import GBEval
    from ldc.waveform.fastGB import FastGB

    gb = object.__new__(GBEval)
    gb.team = "synthetic"
    gb.noise, gb.noise_name = gb.load_noise(submitted_noise=False)
    gb.GB = FastGB(delta_t=FASTGB_DT, T=FASTGB_T)
    return gb


def direct_overlap(generator, s1: dict, s2: dict) -> float:
    """Normalised A, E overlap from the TDI X, Y, Z series on a dense grid."""
    series = []
    for source in (s1, s2):
        x, y, z = generator.get_fd_tdixyz(template=source, oversample=2)
        x, y, z, start = x.values, y.values, z.values, int(x.attrs["kmin"])
        series.append((start, (z - x) / np.sqrt(2), (x - 2 * y + z) / np.sqrt(6)))
    low = min(s[0] for s in series)
    high = max(s[0] + len(s[1]) for s in series)
    dense = np.zeros((2, 2, high - low), dtype=complex)
    for i, (start, a, e) in enumerate(series):
        dense[i, :, start - low : start - low + len(a)] = a, e
    norms = np.sqrt((np.abs(dense) ** 2).sum(axis=(1, 2)))
    return float(abs((dense[0] * dense[1].conj()).sum().real) / norms.prod())


def _records(rows: list[dict[str, float]]) -> np.recarray:
    names = list(rows[0])
    return np.rec.fromrecords([tuple(r[n] for n in names) for r in rows], names=names)


def gb_recovery(rng: np.random.Generator) -> tuple[dict, dict, dict]:
    """Match ten injections to a submission with known pairs (``GBEval.make_match``)."""
    import numpy.lib.recfunctions as rfn
    from catpylisa.synthetic import gb_sources

    gb = _evaluator()
    injected = gb_sources(rng, N_GB)
    submitted, truth = [], []
    for i, source in enumerate(injected[:GB_RECOVERED]):
        recovered = dict(source)
        recovered["Frequency"] += rng.uniform(-1e-9, 1e-9)
        recovered["Amplitude"] *= rng.uniform(0.9, 1.1)
        recovered["InitialPhase"] += rng.uniform(-0.1, 0.1)
        submitted.append(recovered)
        truth.append(i)
    shifted = dict(injected[GB_RECOVERED])
    shifted["InitialPhase"] += PHASE_SHIFT
    spurious = dict(injected[GB_RECOVERED + 1])
    spurious["Frequency"] += 5e-6  # inside the 1e-5 Hz search window, no common signal
    submitted += [shifted, spurious]
    truth += [GB_RECOVERED, -1]
    order = rng.permutation(len(submitted))
    submitted, truth = [submitted[i] for i in order], [truth[i] for i in order]

    gb.inj_cat = _records(injected)
    gb.sub_cat = rfn.append_fields(
        _records(submitted), "index", np.arange(len(submitted)), usemask=False, asrecarray=True
    )
    matches = gb.make_match(thresh=0.0)
    pairs = [(i, int(j), float(o)) for i in sorted(matches) for j, o in matches[i]]
    found = {(i, j) for i, j, o in pairs if o > FOUND}
    expected = {(i, j) for j, i in enumerate(truth) if 0 <= i < GB_RECOVERED}
    partial = {(i, j) for i, j, o in pairs if MISSING < o <= FOUND}
    best = [max((o for i, _, o in pairs if i == k), default=0.0) for k in range(N_GB)]

    reference = [direct_overlap(gb.GB, injected[i], submitted[j]) for i, j, _ in pairs]
    phase_overlap = next(o for i, j, o in pairs if (i, truth[j]) == (GB_RECOVERED, GB_RECOVERED))
    checks = {
        "gb_pair_errors": (len(found ^ expected), 0),
        "gb_overlap_error": (max(abs(o - r) for (_, _, o), r in zip(pairs, reference)), 1e-9),
        # A phase shift d multiplies both channels by exp(i d): overlap |cos d|.
        "gb_phase_shift_error": (abs(phase_overlap - abs(np.cos(PHASE_SHIFT))), 1e-9),
        # Equal norms on the same bins: scaled error 2 (1 - cos d).
        "gb_scaled_error_error": (
            abs(gb.compute_scaled_error(injected[GB_RECOVERED], shifted) - 2 * (1 - np.cos(PHASE_SHIFT))),
            1e-9,
        ),
    }
    metrics = {
        "injected": N_GB,
        "submitted": len(submitted),
        "found": len({i for i, _ in found}),
        "partial": len({i for i, _ in partial}),
        "missing": sum(o <= MISSING for o in best),
        "spurious": len(submitted) - len({j for _, j, o in pairs if o > MISSING}),
        "completeness": len({i for i, _ in found}) / N_GB,
        "purity": len({j for _, j in found}) / len(submitted),
    }
    table = {
        "injected": injected,
        "submitted": submitted,
        "true_injection": truth,
        "pairs": [{"injection": i, "submission": j, "overlap": o} for i, j, o in pairs],
    }
    return checks, metrics, table


def gb_fusion(rng: np.random.Generator) -> tuple[dict, dict]:
    """Fuse two synthetic catalogues (``FusionProcessor.compare_catalogs_overlap``)."""
    import pandas as pd
    from catpylisa.gb.Fusion import FusionProcessor
    from catpylisa.synthetic import GB_PARAMS, gb_catalogue, perturbed_gb_catalogue

    gb = _evaluator()
    first = gb_catalogue(rng, N_GB)
    second = perturbed_gb_catalogue(rng, first, GB_RECOVERED, 0.5)
    fusion = object.__new__(FusionProcessor)
    with tempfile.TemporaryDirectory(prefix="catpylisa-fusion-") as tmp:
        fusion.fusion_folder = tmp
        data = Path(tmp) / f"{N_SIGMA}STD" / "case" / "Data"
        data.mkdir(parents=True)
        fusion.compare_catalogs_overlap(
            first.to_dict("records"), "C1", gb, second.to_dict("records"), "C2", gb,
            ["Frequency"], N_SIGMA, "case",
        )
        (output,) = data.glob("*.csv")
        fused = pd.read_csv(output, float_precision="round_trip")
    pairs = [(int(a), int(b)) for a, b in zip(fused["Index_cat_1"], fused["Index_cat_2"])]
    error = 0.0
    for row, (i, j) in zip(fused.to_dict("records"), pairs):
        for p in GB_PARAMS:
            mean = (first[p][i] + second[p][j]) / 2
            rms = np.hypot(first[f"Error_{p}"][i], second[f"Error_{p}"][j]) / np.sqrt(2)
            error = max(error, abs(row[p] / mean - 1), abs(row[f"Error_{p}"] / rms - 1))
    # Overlap selection may drop a true pair, but must not create a wrong one.
    checks = {
        "gb_fusion_wrong_pairs": (sum(i != j for i, j in pairs), 0),
        "gb_fusion_value_error": (float(error), 1e-12),
    }
    return checks, {"first": N_GB, "second": GB_RECOVERED, "fused": len(pairs)}


def mbhb_recovery(rng: np.random.Generator) -> tuple[dict, dict, dict]:
    """Interval matching and fusion of MBHB parameters, without waveforms."""
    from catpylisa.mbhb.mbhbCatalogFusion import MBHBCatalogProcessor as Processor
    from catpylisa.synthetic import MBHB_PARAMS, mbhb_catalogue

    injected = mbhb_catalogue(rng, N_MBHB).to_dict("records")
    submitted = []
    for source in injected[:MBHB_RECOVERED]:
        recovered = dict(source)
        for p in MBHB_PARAMS:
            recovered[p] += source[f"Error_{p}"] * float(np.clip(rng.normal(), -3, 3))
        submitted.append(recovered)
    # A false candidate: right masses, merger time 30 days away.
    submitted.append(dict(injected[0], Deltat=injected[0]["Deltat"] + 30 * 86400.0))
    truth = [*range(MBHB_RECOVERED), -1]
    order = rng.permutation(len(submitted))
    submitted, truth = [submitted[i] for i in order], [truth[i] for i in order]

    pairs = [
        (i, j)
        for i, a in enumerate(injected)
        for j, b in enumerate(submitted)
        if all(
            Processor.check_overlap(
                (a[p], N_SIGMA * a[f"Error_{p}"]), (b[p], N_SIGMA * b[f"Error_{p}"])
            )
            for p in MBHB_MATCH_PARAMS
        )
    ]
    processor = object.__new__(Processor)
    error = 0.0
    for i, j in pairs:
        a, b = injected[i], submitted[j]
        fused = processor.process_mean_std_catalog(a, b, injection=True)
        for p in MBHB_PARAMS:
            rms = np.hypot(a[f"Error_{p}"], b[f"Error_{p}"]) / np.sqrt(2)
            error = max(error, abs(fused[p] / ((a[p] + b[p]) / 2) - 1), abs(fused[f"Error_{p}"] / rms - 1))
    # Chirp mass from the symmetric mass ratio: M eta^(3/5).
    chirp = 0.0
    for source in injected:
        total = source["m1"] + source["m2"]
        eta = source["m1"] * source["m2"] / total**2
        chirp = max(chirp, abs(Processor.chirp_mass(source["m1"], source["m2"]) / (total * eta**0.6) - 1))
    expected = {(i, j) for j, i in enumerate(truth) if i >= 0}
    checks = {
        "mbhb_pair_errors": (len(set(pairs) ^ expected), 0),
        "mbhb_fusion_value_error": (float(error), 1e-12),
        "mbhb_chirp_mass_error": (float(chirp), 1e-12),
    }
    metrics = {
        "injected": N_MBHB,
        "submitted": len(submitted),
        "found": len({i for i, _ in pairs}),
        "missing": N_MBHB - len({i for i, _ in pairs}),
        "spurious": len(submitted) - len({j for _, j in pairs}),
        "completeness": len({i for i, _ in pairs}) / N_MBHB,
        "purity": len({j for _, j in pairs}) / len(submitted),
    }
    table = {
        "injected": injected,
        "submitted": submitted,
        "true_injection": truth,
        "pairs": [{"injection": i, "submission": j} for i, j in pairs],
    }
    return checks, metrics, table


def write(directory: Path, seed: int = 20270101) -> dict:
    """Write into a new directory; an existing one is never modified."""
    directory = Path(directory)
    if directory.exists():
        raise FileExistsError(str(directory))
    with _configuration():
        from catpylisa.synthetic import GB_UNITS, GENERATOR_VERSION, MBHB_UNITS

        streams = [np.random.default_rng([seed, i]) for i in range(3)]
        gb_checks, gb_metrics, gb_table = gb_recovery(streams[0])
        fusion_checks, fusion_metrics = gb_fusion(streams[1])
        mbhb_checks, mbhb_metrics, mbhb_table = mbhb_recovery(streams[2])
    units = {
        "Frequency": GB_UNITS["Frequency"], "FrequencyDerivative": GB_UNITS["fdot"],
        "Amplitude": GB_UNITS["Amplitude"], "EclipticLatitude": "rad", "EclipticLongitude": "rad",
        "Polarization": "rad", "Inclination": "rad", "InitialPhase": "rad",
    }
    tables = {
        "gb_recovery.json": {"units": units, **gb_table},
        "mbhb_recovery.json": {"units": MBHB_UNITS, **mbhb_table},
    }
    checks = {**gb_checks, **fusion_checks, **mbhb_checks}
    directory.mkdir(parents=True)
    digests = {}
    for name, table in tables.items():
        content = (json.dumps(table, indent=2, allow_nan=False) + "\n").encode("ascii")
        (directory / name).write_bytes(content)
        digests[name] = hashlib.sha256(content).hexdigest()
    configuration = {
        "seed": seed, "generator_version": GENERATOR_VERSION,
        "overlap_thresholds": {"found": FOUND, "missing": MISSING},
        "interval_sigma": N_SIGMA, "mbhb_match_parameters": list(MBHB_MATCH_PARAMS),
        "fastgb": {"delta_t_s": FASTGB_DT, "duration_s": FASTGB_T, "noise_model": "sangria"},
    }
    evidence = {
        "schema": SCHEMA,
        "qualification": "numerical fixture",
        "configuration": configuration,
        "configuration_sha256": hashlib.sha256(json.dumps(configuration, sort_keys=True).encode()).hexdigest(),
        "environment": {
            "python": platform.python_version(),
            "machine": platform.machine(),
            "catpylisa": _version("CATpyLISA"),
            **{name: _version(name) for name in ("numpy", "scipy", "pandas")},
            "ldc": "1.2.5 expected; its metadata reports " + _version("lisa-data-challenge"),
        },
        "checks": {
            name: {"value": value, "limit": limit, "passed": bool(value <= limit)}
            for name, (value, limit) in checks.items()
        },
        "metrics": {"gb_recovery": gb_metrics, "gb_fusion": fusion_metrics, "mbhb_recovery": mbhb_metrics},
        "files_sha256": digests,
    }
    evidence["passed"] = all(c["passed"] for c in evidence["checks"].values())
    (directory / "evidence.json").write_text(
        json.dumps(evidence, indent=2, sort_keys=True, default=float) + "\n", encoding="ascii"
    )
    return json.loads((directory / "evidence.json").read_text(encoding="ascii"))


def _version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "source tree" if name == "CATpyLISA" else "not installed"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("directory", type=Path)
    parser.add_argument("--seed", type=int, default=20270101)
    args = parser.parse_args(argv)
    evidence = write(args.directory, args.seed)
    print(json.dumps(evidence, indent=2, sort_keys=True))
    return 0 if evidence["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
