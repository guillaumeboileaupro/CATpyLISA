"""Synthetic notebooks are stored with current outputs; the check refuses others."""

from __future__ import annotations

import importlib.util
import json
import shutil
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("synthetic_notebooks", REPO_ROOT / "tools" / "synthetic_notebooks.py")
tool = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(tool)
EXAMPLE = tool.DIRECTORY / "mbhb_fusion.ipynb"
pytestmark = pytest.mark.skipif(not EXAMPLE.exists(), reason="the notebooks are not in the source distribution")


def _code(nb):
    return [c for c in nb["cells"] if c["cell_type"] == "code"]


def _stream(text):
    return lambda nb: _code(nb)[0]["outputs"].append({"output_type": "stream", "name": "stdout", "text": [text]})


def test_stored_outputs_are_current():
    assert tool.main(["check"]) == 0


@pytest.mark.parametrize("change, message", [
    (lambda nb: _code(nb)[0]["source"].append("\n1"), "not executed since its last change"),
    (lambda nb: _code(nb)[1].update(execution_count=9), "not executed once and in order"),
    (lambda nb: [c.update(outputs=[]) for c in _code(nb)], "no figure"),
    (lambda nb: _code(nb)[0]["outputs"].append({"output_type": "error", "ename": "E"}), "a cell failed"),
    (_stream("/home/" + "someone/data"), "personal path"),
    (lambda nb: nb["cells"][0].update(source=["# Title"]), "data are synthetic"),
])
def test_check_refuses(change, message, tmp_path):
    shutil.copy(tool.DIRECTORY / "common.py", tmp_path)
    nb = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    change(nb)
    path = tmp_path / "example.ipynb"
    path.write_text(json.dumps(nb), encoding="utf-8")
    assert any(message in item for item in tool.problems(path))


def test_changed_shared_module_makes_outputs_old(tmp_path):
    shutil.copy(EXAMPLE, tmp_path)
    (tmp_path / "common.py").write_text("# other\n", encoding="utf-8")
    assert tool.problems(tmp_path / EXAMPLE.name) == ["not executed since its last change"]
