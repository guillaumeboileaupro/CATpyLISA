"""Generate the CAT-06 scientific reference fixtures.

Usage (from the repository root)::

    python tests/scientific/generate_baselines.py            # refuse to overwrite
    python tests/scientific/generate_baselines.py --force    # regenerate on purpose

References are written to ``tests/scientific/baselines/<case>.npz`` together
with ``manifest.json`` (code commit, environment, seeds, tolerances, units).
Regenerating a reference changes the definition of "correct": do it only
with a documented scientific reason, never to make a failing test pass.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import importlib.metadata as md
import json
import platform
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cases  # noqa: E402

PACKAGES = ["numpy", "scipy", "pandas", "scikit-learn", "matplotlib", "astropy", "h5py",
            "lisa-data-challenge", "fastgb", "lisacattools", "lisaconstants", "lisaorbits"]


def _git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=cases.REPO_ROOT, capture_output=True, text=True).stdout.strip()


def _versions() -> dict:
    out = {}
    for name in PACKAGES:
        try:
            out[name] = md.version(name)
        except md.PackageNotFoundError:
            out[name] = None
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--force", action="store_true", help="overwrite existing references")
    args = parser.parse_args()

    cases.BASELINE_DIR.mkdir(parents=True, exist_ok=True)
    manifest_path = cases.BASELINE_DIR / "manifest.json"
    if manifest_path.exists() and not args.force:
        print("References already exist; pass --force to regenerate them deliberately.", file=sys.stderr)
        return 1

    code_paths = ["src/catpylisa/gb", "src/catpylisa/mbhb", "GalacticBinaries", "MassiveBinariesBlackHoles"]
    manifest = {
        "task": "CAT-06 scientific regression baselines",
        "generated_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "code_commit": _git("rev-parse", "HEAD"),
        "code_dirty": bool(_git("status", "--porcelain", "--", *code_paths)),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": _versions(),
        "fastgb_config": {"delta_t_s": cases.FASTGB_DT, "T_s": cases.FASTGB_T, "noise": "ldc AnalyticNoise sangria, wd=1"},
        "units": cases.__doc__,
        "known_defects": cases.KNOWN_DEFECTS,
        "cases": {},
    }
    with cases.analysis_environment():
        for name, fn in cases.CASES.items():
            arrays = fn()
            path = cases.BASELINE_DIR / f"{name}.npz"
            np.savez(path, **arrays)
            rtol, atol = cases.TOLERANCES[name]
            manifest["cases"][name] = {
                "description": (fn.__doc__ or "").strip().splitlines()[0],
                "file": path.name,
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                "arrays": {k: list(np.shape(v)) for k, v in arrays.items()},
                "rtol": rtol,
                "atol": atol,
            }
            print(f"{name}: {len(arrays)} arrays")
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"manifest: {manifest_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
