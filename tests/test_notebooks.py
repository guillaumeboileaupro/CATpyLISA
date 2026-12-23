"""CAT-13: notebooks are published without outputs and stay runnable."""

from __future__ import annotations

import ast
import importlib.util
import json
import re
import subprocess
import textwrap
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("clean_notebooks", REPO_ROOT / "tools" / "clean_notebooks.py")
clean_notebooks = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(clean_notebooks)

LEGACY_CONFIG = 'os.path.join(os.path.dirname("__file__"), "..", "config.yaml")'


def _notebooks() -> list[Path]:
    try:
        return clean_notebooks.tracked_notebooks(REPO_ROOT)
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("not a git checkout")


def _code_cells(path: Path):
    for index, cell in enumerate(json.loads(path.read_text(encoding="utf-8"))["cells"]):
        if cell["cell_type"] == "code":
            yield index, "".join(cell["source"])


def test_notebooks_have_no_outputs_or_run_metadata():
    unclean = []
    for path in _notebooks():
        text = path.read_text(encoding="utf-8")
        if clean_notebooks.dumps(clean_notebooks.clean(json.loads(text))) != text:
            unclean.append(str(path.relative_to(REPO_ROOT)))
    assert not unclean, "run `python tools/clean_notebooks.py`:\n" + "\n".join(unclean)


def test_cleaner_strips_outputs_and_keeps_sources():
    nb = {
        "nbformat": 4,
        "nbformat_minor": 5,
        "metadata": {"kernelspec": {"name": "catpylisa"}, "widgets": {"state": {}}},
        "cells": [
            {"cell_type": "code", "id": "a", "source": ["x = 1\n"], "execution_count": 3,
             "metadata": {"scrolled": True, "tags": ["t"]},
             "outputs": [{"output_type": "stream", "name": "stdout", "text": ["/home/someone\n"]}]},
            {"cell_type": "markdown", "id": "b", "source": ["# Title"], "metadata": {}},
        ],
    }
    out = clean_notebooks.clean(json.loads(json.dumps(nb)))
    code, md = out["cells"]
    assert code["outputs"] == [] and code["execution_count"] is None
    assert code["metadata"] == {"tags": ["t"]} and code["source"] == ["x = 1\n"] and code["id"] == "a"
    assert md["source"] == ["# Title"]
    assert out["metadata"] == {"kernelspec": clean_notebooks.KERNELSPEC, "language_info": {"name": "python"}}


def test_every_code_cell_parses():
    """IPython strips a common leading indent and handles %magics / !shell lines."""
    errors = []
    for path in _notebooks():
        for index, source in _code_cells(path):
            lines = ["pass" if re.match(r"\s*[%!]", line) else line for line in source.splitlines()]
            try:
                ast.parse(textwrap.dedent("\n".join(lines)))
            except SyntaxError as exc:
                errors.append(f"{path.relative_to(REPO_ROOT)} cell {index}: {exc.msg}")
    assert not errors, "\n".join(errors)


def test_notebook_configuration_honours_environment():
    offenders = [
        f"{path.relative_to(REPO_ROOT)} cell {index}"
        for path in _notebooks()
        for index, source in _code_cells(path)
        for line in source.splitlines()
        if LEGACY_CONFIG in line and "CATPYLISA_CONFIG" not in line
    ]
    assert not offenders, "\n".join(offenders)
