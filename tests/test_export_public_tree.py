"""B5: the public tree is exported without history and without excluded files."""

from __future__ import annotations

import importlib.util
import shutil
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("export_public_tree", REPO_ROOT / "tools" / "export_public_tree.py")
export = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(export)

pytestmark = pytest.mark.skipif(shutil.which("git") is None, reason="git not available")


def _git(cwd: Path, *args: str) -> str:
    return subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True, text=True).stdout


@pytest.fixture
def source_repo(tmp_path: Path) -> Path:
    repo = tmp_path / "src_repo"
    (repo / "data" / "results").mkdir(parents=True)
    (repo / "pkg").mkdir()
    (repo / "pkg" / "mod.py").write_text("X = 1\n")
    (repo / "run.sh").write_text("#!/bin/sh\n")
    (repo / "run.sh").chmod(0o755)
    (repo / "data" / "results" / "r.npy").write_bytes(b"\x93NUMPY")
    (repo / "data" / "index_shared.npy").write_bytes(b"\x00")
    (repo / "notes.md").write_text("see data/index_shared.npy\n")
    (repo / "data" / "results" / "mod.py").write_text("")
    (repo / "pkg" / "uses.py").write_text("# mod.py\n")
    _git(repo, "init", "-q", "-b", "main")
    _git(repo, "config", "user.name", "Owner Name")
    _git(repo, "config", "user.email", "owner@example.org")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", "first")
    (repo / "pkg" / "mod.py").write_text("X = 2\n")
    _git(repo, "commit", "-q", "-am", "second")
    return repo


def test_patterns_ignore_comments_and_match_directories_and_globs():
    patterns = export.read_patterns("# c\n\ndata/results/  # dir\n*.pdf\n")
    assert patterns == ["data/results/", "*.pdf"]
    assert export.is_excluded("data/results/a/b.npy", patterns)
    assert export.is_excluded("data/results", patterns)
    assert export.is_excluded("docs/x.pdf", patterns)
    assert not export.is_excluded("data/resultsX/b.npy", patterns)
    assert not export.is_excluded("pkg/mod.py", patterns)


def test_export_has_one_commit_owner_identity_and_no_excluded_files(source_repo, tmp_path, capsys):
    exclude = tmp_path / "exclude.txt"
    exclude.write_text("data/results/\ndata/index_shared.npy\nmissing/\n")
    out = tmp_path / "public"
    code = export.main([str(out), "--repo", str(source_repo), "--exclude-file", str(exclude), "--no-checks"])
    assert code == 0
    files = sorted(_git(out, "ls-files").split())
    assert files == ["notes.md", "pkg/mod.py", "pkg/uses.py", "run.sh"]
    assert (out / "pkg" / "mod.py").read_text() == "X = 2\n"
    assert _git(out, "rev-list", "--count", "HEAD").strip() == "1"
    assert _git(out, "log", "-1", "--format=%an <%ae>|%cn <%ce>").strip() == (
        "Owner Name <owner@example.org>|Owner Name <owner@example.org>"
    )
    assert _git(out, "remote").strip() == ""
    assert _git(out, "ls-files", "-s", "run.sh").startswith("100755")
    printed = capsys.readouterr().out
    assert "excluded 3" in printed
    assert "uses.py" not in printed  # mod.py is also a kept file name
    assert "pattern matches nothing: missing/" in printed
    assert "notes.md: names" in printed


def test_export_refuses_an_existing_directory(source_repo, tmp_path):
    out = tmp_path / "exists"
    out.mkdir()
    with pytest.raises(SystemExit):
        export.main([str(out), "--repo", str(source_repo), "--no-checks"])
