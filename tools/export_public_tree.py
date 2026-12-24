#!/usr/bin/env python3
"""Export the tree of one commit as a fresh, history-free repository (B5).

Usage::

    python tools/export_public_tree.py OUT_DIR [--commit REV]
        [--exclude-file docs/release/public-exclude.txt]
        [--gitleaks PATH] [--message TEXT] [--no-checks]

Steps, all local:

1. ``git archive REV`` is unpacked into ``OUT_DIR``, which must not exist,
   minus the paths matched by the exclude file.
2. ``OUT_DIR`` becomes a new git repository with one commit. Author and
   committer are taken from the caller's git configuration.
3. Unless ``--no-checks`` is given, the checks of the release procedure run on
   the export: the notebook cleaner (``--check``), the CAT-11 guard test and
   the notebook tests, and gitleaks on the tree and the new history when
   ``--gitleaks`` names a binary.

The tool never adds a remote and never pushes: publishing stays a manual,
owner-approved step. It exits 1 if any check fails. Tracked files that still
name an excluded path are reported as warnings.

Exclude file format: one pattern per line; ``#`` starts a comment. A pattern
ending in ``/`` excludes a directory and everything under it; any other
pattern is matched against the whole path with ``fnmatch`` (``*`` also
matches ``/``).
"""

from __future__ import annotations

import argparse
import fnmatch
import io
import os
import subprocess
import sys
import tarfile
from pathlib import Path, PurePosixPath

DEFAULT_EXCLUDE_FILE = "docs/release/public-exclude.txt"
DEFAULT_MESSAGE = "Initial public release of CATpyLISA"


def read_patterns(text: str) -> list[str]:
    patterns = []
    for line in text.splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            patterns.append(line)
    return patterns


def is_excluded(path: str, patterns: list[str]) -> bool:
    for pattern in patterns:
        if pattern.endswith("/"):
            if path == pattern.rstrip("/") or path.startswith(pattern):
                return True
        elif fnmatch.fnmatchcase(path, pattern):
            return True
    return False


def _git(args: list[str], cwd: Path, **kwargs) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *args], cwd=cwd, check=True, **kwargs)


def export_tree(repo: Path, commit: str, out: Path, patterns: list[str]) -> tuple[list[str], list[str]]:
    """Unpack ``commit`` into ``out`` without the excluded paths.

    Returns the kept and the excluded file paths.
    """
    archive = _git(["archive", "--format=tar", commit], repo, capture_output=True).stdout
    kept, excluded = [], []
    out.mkdir(parents=True)
    with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
        for member in tar.getmembers():
            name = member.name.rstrip("/")
            if member.isdir() or member.name == "pax_global_header":
                continue
            pure = PurePosixPath(name)
            if pure.is_absolute() or ".." in pure.parts:
                raise ValueError(f"unsafe path in archive: {name}")
            if is_excluded(name, patterns):
                excluded.append(name)
                continue
            if not (member.isfile() or member.issym()):
                raise ValueError(f"unsupported archive entry: {name}")
            target = out / name
            target.parent.mkdir(parents=True, exist_ok=True)
            if member.issym():
                os.symlink(member.linkname, target)
            else:
                target.write_bytes(tar.extractfile(member).read())
                if member.mode & 0o111:
                    target.chmod(0o755)
            kept.append(name)
    return kept, excluded


def dangling_references(out: Path, kept: list[str], excluded: list[str]) -> list[str]:
    """Kept text files that still name an excluded file (warnings only)."""
    # A base name also carried by a kept file is ambiguous: match full paths only.
    kept_names = {PurePosixPath(p).name for p in kept}
    names = {PurePosixPath(p).name for p in excluded} - kept_names
    names |= set(excluded)
    found = []
    for rel in kept:
        try:
            text = (out / rel).read_text(encoding="utf-8")
        except (UnicodeDecodeError, OSError):
            continue
        for name in sorted(names):
            if len(name) > 8 and name in text:
                found.append(f"{rel}: names {name}")
                break
    return found


def init_repository(out: Path, repo: Path, message: str) -> None:
    def config(key: str) -> str:
        return _git(["config", key], repo, capture_output=True, text=True).stdout.strip()

    name, email = config("user.name"), config("user.email")
    env = {**os.environ, "GIT_AUTHOR_NAME": name, "GIT_AUTHOR_EMAIL": email,
           "GIT_COMMITTER_NAME": name, "GIT_COMMITTER_EMAIL": email}
    _git(["init", "-q", "-b", "main"], out)
    _git(["add", "-A"], out)
    _git(["commit", "-q", "--no-verify", "-m", message], out, env=env)


def run_checks(out: Path, gitleaks: str | None) -> list[str]:
    """Run the release-procedure checks in ``out``; return the failed ones."""
    env = {**os.environ, "PYTHONPATH": os.pathsep.join([str(out / "src"), str(out)])}
    env.pop("CATPYLISA_CONFIG", None)
    checks = {
        "notebook cleaner": [sys.executable, "tools/clean_notebooks.py", "--check"],
        "guard and notebook tests": [
            sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
            "tests/test_local_configuration.py", "tests/test_notebooks.py",
        ],
    }
    if gitleaks:
        common = ["--redact", "--no-banner", "--max-target-megabytes", "5"]
        checks["gitleaks tree"] = [gitleaks, "dir", ".", *common]
        checks["gitleaks history"] = [gitleaks, "git", ".", *common]
    failed = []
    for label, command in checks.items():
        result = subprocess.run(command, cwd=out, env=env, capture_output=True, text=True)
        status = "ok" if result.returncode == 0 else f"FAILED (exit {result.returncode})"
        print(f"check {label}: {status}")
        if result.returncode != 0:
            # gitleaks output is redacted; pytest output reports kinds, not values.
            print((result.stdout + result.stderr)[-4000:])
            failed.append(label)
    return failed


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("out", type=Path, help="new directory to create")
    parser.add_argument("--commit", default="HEAD")
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--exclude-file", type=Path, default=None)
    parser.add_argument("--gitleaks", default=None, help="gitleaks binary to run on the export")
    parser.add_argument("--message", default=DEFAULT_MESSAGE)
    parser.add_argument("--no-checks", action="store_true")
    args = parser.parse_args(argv)

    out = args.out.resolve()
    if out.exists():
        parser.error(f"{out} already exists")
    exclude_file = args.exclude_file or args.repo / DEFAULT_EXCLUDE_FILE
    patterns = read_patterns(exclude_file.read_text(encoding="utf-8")) if exclude_file.exists() else []

    kept, excluded = export_tree(args.repo, args.commit, out, patterns)
    print(f"exported {len(kept)} files, excluded {len(excluded)} ({len(patterns)} patterns)")
    unused = [p for p in patterns if not any(is_excluded(e, [p]) for e in excluded)]
    for pattern in unused:
        print(f"warning: pattern matches nothing: {pattern}")
    for warning in dangling_references(out, kept, excluded):
        print(f"warning: {warning}")
    init_repository(out, args.repo, args.message)
    print(f"created {out} with one commit; no remote was added")

    if args.no_checks:
        return 0
    failed = run_checks(out, args.gitleaks)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
