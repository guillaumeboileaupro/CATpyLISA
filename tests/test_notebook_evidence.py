"""Synthetic recovery evidence for notebooks (tools/notebook_evidence.py)."""

from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import pytest

pytest.importorskip("ldc", reason="the GB waveforms need lisa-data-challenge (ldc)")

REPO_ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("notebook_evidence", REPO_ROOT / "tools" / "notebook_evidence.py")
notebook_evidence = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(notebook_evidence)


def test_command_files_and_determinism(tmp_path, capsys):
    out = tmp_path / "a"
    assert notebook_evidence.main([str(out)]) == 0
    evidence = json.loads((out / "evidence.json").read_text())
    assert json.loads(capsys.readouterr().out) == evidence
    for name, digest in evidence["files_sha256"].items():
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    assert evidence["metrics"]["gb_recovery"] == {
        "injected": 10, "submitted": 10, "found": 8, "partial": 1, "missing": 1,
        "spurious": 1, "completeness": 0.8, "purity": 0.8,
    }
    assert evidence["metrics"]["mbhb_recovery"]["found"] == 10
    assert notebook_evidence.write(tmp_path / "b") == evidence
    assert notebook_evidence.write(tmp_path / "c", seed=7)["passed"]
    with pytest.raises(FileExistsError):
        notebook_evidence.write(out)


def test_wrong_overlap_and_wrong_matching_are_reported(tmp_path, monkeypatch):
    with notebook_evidence._configuration():
        from catpylisa.gb.gbeval import GBEval
        from catpylisa.mbhb.mbhbCatalogFusion import MBHBCatalogProcessor
    monkeypatch.setenv("CATPYLISA_KERNELS", "python")  # the fault below is in the Python kernel
    real = GBEval.overlap_signals
    monkeypatch.setattr(GBEval, "overlap_signals", lambda *a, **k: real(*a, **k) ** 2)
    monkeypatch.setattr(MBHBCatalogProcessor, "check_overlap", staticmethod(lambda a, b: a[0] == b[0]))
    evidence = notebook_evidence.write(tmp_path / "wrong")
    assert not evidence["passed"]
    failed = {name for name, check in evidence["checks"].items() if not check["passed"]}
    assert {"gb_overlap_error", "gb_phase_shift_error", "mbhb_pair_errors"} <= failed
