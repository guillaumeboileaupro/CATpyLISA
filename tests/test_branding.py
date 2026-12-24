"""CAT-16: README branding stays accurate (approved logo, badges match pyproject)."""

from __future__ import annotations

import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]


def _pyproject() -> dict:
    try:
        import tomllib
    except ModuleNotFoundError:  # Python 3.10
        import tomli as tomllib  # type: ignore[no-redef]
    return tomllib.loads((REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8"))


def _readme() -> str:
    return (REPO_ROOT / "README.md").read_text(encoding="utf-8")


def test_readme_uses_the_approved_logo():
    assert re.search(r'<img src="assets/logo\.svg"', _readme())
    assert (REPO_ROOT / "assets" / "logo.svg").is_file()


def test_license_badge_matches_pyproject():
    license_id = _pyproject()["project"]["license"]
    badge = re.search(r"img\.shields\.io/badge/license-([^)\s]+?)-blue", _readme())
    assert badge, "license badge missing"
    assert badge.group(1).replace("--", "-") == license_id


def test_python_badge_matches_classifiers():
    classifiers = _pyproject()["project"]["classifiers"]
    supported = sorted(
        c.rsplit("::", 1)[1].strip()
        for c in classifiers
        if re.fullmatch(r"Programming Language :: Python :: 3\.\d+", c)
    )
    badge = re.search(r"img\.shields\.io/badge/python-([^)\s]+?)-blue", _readme())
    assert badge, "python badge missing"
    assert badge.group(1).split("%20%7C%20") == supported


def test_proposals_are_not_used_in_production():
    """Unapproved branding proposals must not be referenced by the README or the docs."""
    for path in [REPO_ROOT / "README.md", REPO_ROOT / "docs" / "source" / "conf.py"]:
        if path.exists():  # docs/ is not shipped in the sdist
            assert "proposals/" not in path.read_text(encoding="utf-8"), path
