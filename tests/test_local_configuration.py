"""CAT-11: the workflow runs from a local configuration, without institutional access."""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

from catpylisa.cli import _config_for_workflows
from catpylisa.config import ENV_BASEDIR, ENV_CONFIG_PATH, legacy_config_file

REPO_ROOT = Path(__file__).resolve().parents[1]


def _write_config(path: Path, workdir: Path) -> Path:
    path.write_text(f"project_root: {path.parent}\nworkdir: {workdir}\n", encoding="utf-8")
    return path


def test_legacy_config_file_defaults_to_project_root(monkeypatch):
    monkeypatch.delenv(ENV_CONFIG_PATH, raising=False)
    monkeypatch.delenv(ENV_BASEDIR, raising=False)
    assert legacy_config_file() == REPO_ROOT / "config.yaml"


def test_legacy_config_file_honours_environment(monkeypatch, tmp_path):
    config = _write_config(tmp_path / "local.yaml", tmp_path)
    monkeypatch.setenv(ENV_CONFIG_PATH, str(config))
    assert legacy_config_file() == config.resolve()


def test_run_config_option_is_exported_then_restored(monkeypatch, tmp_path):
    monkeypatch.delenv(ENV_CONFIG_PATH, raising=False)
    config = _write_config(tmp_path / "local.yaml", tmp_path)
    with _config_for_workflows(str(config)):
        assert os.environ[ENV_CONFIG_PATH] == str(config.resolve())
    assert ENV_CONFIG_PATH not in os.environ

    monkeypatch.setenv(ENV_CONFIG_PATH, "previous.yaml")
    with _config_for_workflows(str(config)):
        assert os.environ[ENV_CONFIG_PATH] == str(config.resolve())
    assert os.environ[ENV_CONFIG_PATH] == "previous.yaml"

    with _config_for_workflows(None):
        assert os.environ[ENV_CONFIG_PATH] == "previous.yaml"


def test_scientific_module_reads_local_config(tmp_path):
    """A scientific module picks its workdir from CATPYLISA_CONFIG at import time."""
    workdir = tmp_path / "work"
    config = _write_config(tmp_path / "local.yaml", workdir)
    env = {**os.environ, ENV_CONFIG_PATH: str(config), "MPLBACKEND": "Agg"}
    if os.environ.get("CATPYLISA_TEST_INSTALLED") != "1":  # CAT-18: else use the installed package
        env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(REPO_ROOT / "src"), env.get("PYTHONPATH")]))
    code = "import catpylisa.gb.Prior as m; print(m.WORKDIR)"
    result = subprocess.run(
        [sys.executable, "-c", code], cwd=tmp_path, env=env, capture_output=True, text=True, timeout=300
    )
    missing = re.search(r"ModuleNotFoundError: No module named '([^']+)'", result.stderr)
    if result.returncode != 0 and missing and not missing.group(1).startswith("catpylisa"):
        pytest.skip(f"scientific dependency missing: {missing.group(1)}")
    assert result.returncode == 0, result.stderr[-2000:]
    assert result.stdout.strip().splitlines()[-1] == str(workdir)


# Personal paths, institutional storage and credentials embedded in URLs.
FORBIDDEN = {
    "personal home path": re.compile(r"/home/(?!user\b)[a-z][\w.-]+/"),
    "institutional storage": re.compile(r"/work/LISA"),
    "credential in URL": re.compile(r"https?://[^\s/:@\"'<>]+(:[^\s/@\"'<>]+)?@[\w.-]+"),
}
# Release reports quote the findings (notebooks are covered since CAT-13).
EXEMPT_PREFIXES = ("docs/release/",)
EXEMPT_SUFFIXES = (".npz", ".png", ".svg", ".pdf", ".h5", ".npy")


def _tracked_text_files() -> list[Path]:
    try:
        out = subprocess.run(
            ["git", "ls-files"], cwd=REPO_ROOT, capture_output=True, text=True, check=True
        ).stdout
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("not a git checkout")
    files = []
    for name in out.splitlines():
        if name.startswith(EXEMPT_PREFIXES) or name.endswith(EXEMPT_SUFFIXES):
            continue
        if name == "tests/test_local_configuration.py":
            continue
        files.append(REPO_ROOT / name)
    return files


def test_no_personal_paths_or_credentials_in_tracked_files():
    findings = []
    for path in _tracked_text_files():
        try:
            text = path.read_text(encoding="utf-8")
        except (UnicodeDecodeError, FileNotFoundError, IsADirectoryError):
            continue
        for label, pattern in FORBIDDEN.items():
            for match in pattern.finditer(text):
                line = text.count("\n", 0, match.start()) + 1
                # Report location and kind only, never the matched value.
                findings.append(f"{path.relative_to(REPO_ROOT)}:{line}: {label}")
    assert not findings, "\n".join(findings)
