"""Time catalogue matching on synthetic catalogues (CAT-23).

    PYTHONPATH=src python tools/benchmark_matching.py [--sparse N] [--crowded N] [--sources-per-hertz D]

Runs the package found on the Python path, so two versions can be compared:
the digests of the written catalogues must then be equal. ``sparse`` uses all
parameters within 3 standard deviations, about one candidate per source.
``crowded`` uses the frequency only, as ``compare_catalogs_overlap_Only`` does.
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


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--sparse", type=int, nargs="*", default=[1000])
    parser.add_argument("--crowded", type=int, nargs="*", default=[200])
    parser.add_argument("--sources-per-hertz", type=float, default=3e6, help="30 000 sources over 10 mHz by default")
    args = parser.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with contextlib.redirect_stdout(sys.stderr), cases.analysis_environment():
        results = [run("sparse", n, args.sources_per_hertz) for n in args.sparse]
        results += [run("crowded", n, args.sources_per_hertz) for n in args.crowded]
    memory = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024
    print(json.dumps({"results": results, "peak_memory_MiB": memory}, indent=1))


if __name__ == "__main__":
    main()
