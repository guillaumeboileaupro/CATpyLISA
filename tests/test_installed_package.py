"""CAT-18: when testing a distribution, the tests must really import it.

Run as: CATPYLISA_TEST_INSTALLED=1 pytest -o pythonpath= (see README).
"""

from __future__ import annotations

import os
import re
from importlib import metadata
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]

pytestmark = pytest.mark.skipif(
    os.environ.get("CATPYLISA_TEST_INSTALLED") != "1", reason="source-tree run (CATPYLISA_TEST_INSTALLED unset)"
)


def test_catpylisa_is_imported_from_the_installation_not_src():
    import catpylisa
    import catpylisa.gb.gbeval  # noqa: F401  (scientific subpackage resolves too)

    location = Path(catpylisa.__file__).resolve()
    assert REPO_ROOT / "src" not in location.parents, location
    assert "site-packages" in location.parts or "dist-packages" in location.parts, location


def test_installed_version_matches_pyproject():
    expected = re.search(r'^version = "([^"]+)"', (REPO_ROOT / "pyproject.toml").read_text(), re.M).group(1)
    assert metadata.version("catpylisa") == expected


def test_installed_metadata():
    meta = metadata.metadata("catpylisa")
    assert meta["License-Expression"] == "GPL-3.0-only"
    # setuptools may reorder the clauses: compare them as a set.
    assert set(meta["Requires-Python"].split(",")) == {">=3.10", "<3.12"}
    entry_points = {ep.name for ep in metadata.entry_points(group="console_scripts")}
    assert "catpylisa" in entry_points
