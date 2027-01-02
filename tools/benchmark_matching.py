"""Time catalogue matching on synthetic catalogues (CAT-23).

    PYTHONPATH=src python tools/benchmark_matching.py [--sparse N] [--crowded N] [--sources-per-hertz D]

Runs the package found on the Python path, so two versions can be compared:
the digests of the written catalogues must then be equal. ``sparse`` uses all
parameters within 3 standard deviations, about one candidate per source.
``crowded`` uses the frequency only, as ``compare_catalogs_overlap_Only`` does.
``--kernel`` times the overlaps alone, without waveforms: the Python kernel,
then the native one with 1, 2, 4... threads if ``catpylisa_native`` is
installed.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import os
import resource
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "scientific"))
import cases  # noqa: E402


def run(mode, n, density):
    from catpylisa.gb.Fusion import FusionProcessor

    rng = np.random.default_rng([23, n])
    first = cases.synthetic_gb_catalog(rng, n)
    if mode == "crowded":
        first["Frequency"] = 4e-3 + rng.uniform(0, n / density, n)
    second = cases.perturbed_catalog(rng, first, n, scale=0.5)
    gb, fusion = cases._fastgb_evaluator(), cases._bare(FusionProcessor)
    one, two = first.to_dict("records"), second.to_dict("records")
    with tempfile.TemporaryDirectory() as folder:
        fusion.fusion_folder = folder
        data = Path(folder) / ("3STD" if mode == "sparse" else "Only") / "run" / "Data"
        data.mkdir(parents=True)
        start = time.perf_counter()
        with contextlib.redirect_stderr(io.StringIO()):
            if mode == "sparse":
                fusion.compare_catalogs_overlap(one, "A", gb, two, "B", gb, cases.GB_PARAMS, 3, "run")
            else:
                fusion.compare_catalogs_overlap_Only(one, "A", gb, two, "B", gb, ["Frequency"], "run")
        seconds = time.perf_counter() - start
        written = next(data.glob("*.csv")).read_bytes()
    f = np.sort(second["Frequency"].to_numpy())
    pairs = int(np.sum(np.searchsorted(f, first["Frequency"] + 2e-5) - np.searchsorted(f, first["Frequency"] - 2e-5)))
    return {"mode": mode, "sources": n, "pairs_within_2e-5_Hz": pairs, "seconds": round(seconds, 3),
            "rows": written.count(b"\n") - 1, "sha256": hashlib.sha256(written).hexdigest()}


def run_kernel(n_pairs):
    from catpylisa.gb import kernels

    try:
        import catpylisa_native
    except ImportError:
        catpylisa_native = None
    rng = np.random.default_rng(23)
    signals = [(*(rng.normal(size=(2, 256, 2)) @ [1, 1j]), int(rng.integers(0, 200))) for _ in range(500)]
    first, second = rng.integers(0, 500, (2, n_pairs))
    few = min(n_pairs, 20000)
    start = time.perf_counter()
    expected = [kernels.overlap(signals[i], signals[j], 1.0) for i, j in zip(first[:few], second[:few])]
    times = [{"kernel": "python", "microseconds_per_pair": round((time.perf_counter() - start) / few * 1e6, 3)}]
    threads = 1
    while catpylisa_native and threads <= len(os.sched_getaffinity(0)):
        packed, seconds = kernels._pack(signals), []
        for _ in range(5):
            start = time.perf_counter()
            found = catpylisa_native.overlaps(packed, packed, first, second, threads)
            seconds.append(time.perf_counter() - start)
        assert np.abs(np.subtract(found[:few], expected)).max() < 1e-14
        times.append({"kernel": "rust", "threads": threads,
                      "microseconds_per_pair": round(min(seconds) / n_pairs * 1e6, 3)})
        threads *= 2
    return {"mode": "kernel", "pairs": n_pairs, "bins": 256, "times": times}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--sparse", type=int, nargs="*", default=[1000])
    parser.add_argument("--crowded", type=int, nargs="*", default=[200])
    parser.add_argument("--kernel", type=int, metavar="PAIRS", help="time the overlaps alone, e.g. 2000000")
    parser.add_argument("--sources-per-hertz", type=float, default=3e6, help="30 000 sources over 10 mHz by default")
    args = parser.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with contextlib.redirect_stdout(sys.stderr), cases.analysis_environment():
        results = [run("sparse", n, args.sources_per_hertz) for n in args.sparse]
        results += [run("crowded", n, args.sources_per_hertz) for n in args.crowded]
        results += [run_kernel(args.kernel)] if args.kernel else []
    memory = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024
    print(json.dumps({"results": results, "peak_memory_MiB": memory}, indent=1))


if __name__ == "__main__":
    main()
