#!/usr/bin/env python3
"""Strip outputs and run metadata from Jupyter notebooks (CAT-13).

Usage::

    python tools/clean_notebooks.py [--check] [NOTEBOOK ...]

Without paths, every ``*.ipynb`` tracked by git is processed, except those of
``notebooks/synthetic``, which keep their outputs (see
``tools/synthetic_notebooks.py``). ``--check``
modifies nothing and exits 1 if a notebook is not clean (for CI).

A clean notebook has, for every code cell, no outputs and no execution count;
cell metadata keeps only ``tags``; notebook metadata keeps only a generic
``python3`` kernelspec and the language name. Sources are never changed.
Only the standard library is used, so the tool runs without Jupyter.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

KERNELSPEC = {"display_name": "Python 3", "language": "python", "name": "python3"}
KEPT_CELL_METADATA = ("tags",)
WITH_OUTPUTS = "notebooks/synthetic/"


def clean(nb: dict) -> dict:
    for cell in nb.get("cells", []):
        meta = cell.get("metadata", {})
        cell["metadata"] = {k: meta[k] for k in KEPT_CELL_METADATA if k in meta}
        if cell.get("cell_type") == "code":
            cell["outputs"] = []
            cell["execution_count"] = None
    nb["metadata"] = {"kernelspec": dict(KERNELSPEC), "language_info": {"name": "python"}}
    return nb


def dumps(nb: dict) -> str:
    # Same layout as nbformat: one-space indent, UTF-8, trailing newline.
    return json.dumps(nb, indent=1, ensure_ascii=False) + "\n"


def tracked_notebooks(root: Path) -> list[Path]:
    out = subprocess.run(
        ["git", "ls-files", "*.ipynb"], cwd=root, capture_output=True, text=True, check=True
    ).stdout
    return [root / name for name in out.splitlines() if not name.startswith(WITH_OUTPUTS)]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="report unclean notebooks, change nothing")
    parser.add_argument("paths", nargs="*", type=Path)
    args = parser.parse_args(argv)

    root = Path(__file__).resolve().parents[1]
    paths = args.paths or tracked_notebooks(root)
    unclean = []
    for path in paths:
        text = path.read_text(encoding="utf-8")
        cleaned = dumps(clean(json.loads(text)))
        if cleaned != text:
            unclean.append(path)
            if not args.check:
                path.write_text(cleaned, encoding="utf-8")

    verb = "not clean" if args.check else "cleaned"
    for path in unclean:
        print(f"{verb}: {path}")
    print(f"{len(paths)} notebook(s) checked, {len(unclean)} {verb}.")
    return 1 if (args.check and unclean) else 0


if __name__ == "__main__":
    sys.exit(main())
