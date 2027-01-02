#!/usr/bin/env python3
"""Execute the synthetic notebooks, or check the outputs stored in them.

    python tools/synthetic_notebooks.py run [--output DIRECTORY] [NOTEBOOK ...]
    python tools/synthetic_notebooks.py check [NOTEBOOK ...]

``run`` executes each notebook of ``notebooks/synthetic`` in a new kernel and
stores its outputs in place, or writes the executed copies to DIRECTORY and
leaves the notebooks unchanged. It needs requirements/notebooks.txt. A cell
that fails stops the command, and that notebook is not written.

``check`` needs only the standard library. It refuses a notebook without a
figure, with a failed cell or a personal path, not executed once and in order,
or changed after its execution.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DIRECTORY = ROOT / "notebooks" / "synthetic"
TIMEOUT = 300  # s, for each cell
PRIVATE = re.compile(r"/(?:home|Users|tmp)/[\w.-]+|[\w.+-]+@[\w-]+\.[\w.-]+")


def digest(nb: dict, directory: Path) -> str:
    """SHA-256 of the text and code, with the shared module."""
    cells = [[c["cell_type"], "".join(c["source"])] for c in nb["cells"]]
    shared = (directory / "common.py").read_text(encoding="utf-8")
    return hashlib.sha256(json.dumps([cells, shared]).encode("ascii")).hexdigest()


def problems(path: Path) -> list[str]:
    nb = json.loads(path.read_text(encoding="utf-8"))
    code = [c for c in nb["cells"] if c["cell_type"] == "code"]
    outputs = [o for c in code for o in c["outputs"]]
    found = []
    if nb["metadata"].get("catpylisa", {}).get("source_sha256") != digest(nb, path.parent):
        found.append("not executed since its last change")
    if [c["execution_count"] for c in code] != list(range(1, len(code) + 1)):
        found.append("cells not executed once and in order")
    if not any("image/png" in o.get("data", {}) for o in outputs):
        found.append("no figure")
    if any(o["output_type"] == "error" for o in outputs):
        found.append("a cell failed")
    text = [json.dumps({k: v for k, v in o.get("data", o).items() if k != "image/png"}) for o in outputs]
    if any(PRIVATE.search(t) for t in text):
        found.append("personal path or address in an output")
    if "**Synthetic data.**" not in "".join(nb["cells"][0]["source"]):
        found.append("the first cell does not say that the data are synthetic")
    return found


def execute(path: Path) -> dict:
    """The notebook with the outputs of a new execution."""
    import nbformat
    from nbclient import NotebookClient

    nb = json.loads(path.read_text(encoding="utf-8"))
    document = nbformat.read(path, as_version=4)
    for cell in document.cells:
        if cell.cell_type == "code":
            cell.outputs, cell.execution_count = [], None
    NotebookClient(document, timeout=TIMEOUT, kernel_name="python3",
                   resources={"metadata": {"path": str(path.parent)}}).execute()
    for cell, done in zip(nb["cells"], document.cells):
        if cell["cell_type"] == "code":
            cell["execution_count"] = done.execution_count
            cell["outputs"] = json.loads(json.dumps(done.outputs))
    nb["metadata"]["catpylisa"] = {"source_sha256": digest(nb, path.parent)}
    return nb


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("action", choices=("run", "check"))
    parser.add_argument("--output", type=Path, help="write the executed copies here")
    parser.add_argument("paths", nargs="*", type=Path)
    args = parser.parse_args(argv)
    paths = args.paths or sorted(DIRECTORY.glob("*.ipynb"))
    if not paths:
        parser.error("no notebook found")

    if args.action == "run":
        # Run against src/ unless the package is installed; one thread for stable times.
        os.environ["PYTHONPATH"] = os.pathsep.join(filter(None, [str(ROOT / "src"), os.environ.get("PYTHONPATH")]))
        os.environ.pop("MPLBACKEND", None)  # the kernel needs its inline backend
        os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
        os.environ.setdefault("OMP_NUM_THREADS", "1")
        if args.output:
            args.output.mkdir(parents=True)
        for path in paths:
            nb = execute(path.resolve())
            target = args.output / path.name if args.output else path
            target.write_text(json.dumps(nb, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
            print(f"executed: {path.name}", flush=True)
        return 0

    found = [f"{path.name}: {item}" for path in paths for item in problems(path)]
    print("\n".join(found) if found else f"{len(paths)} synthetic notebook(s) checked, outputs are current.")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
