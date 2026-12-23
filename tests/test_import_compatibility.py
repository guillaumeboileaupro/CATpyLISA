"""CAT-08: the former import paths keep working after the move to src/catpylisa."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]

GB_MODULES = [
    "Check_VGB", "compute_overlap_statistics", "Convergence", "Fusion", "Fusion_VGB",
    "gbeval", "Generate_sky_map", "GMM", "Map_Sky", "Normal_Test", "Posterior", "Prior",
    "residual", "Sangria_Analysis", "Sky_map", "submission_merger", "Visualization",
]
MBHB_MODULES = [
    "mbhbCatalogFusion", "mbhb_catalog_handler", "mbhbeval", "mbhb_waveforms",
    "Run_fusion_MBHB", "visualization_mbhb",
]
ALIASES = [("GalacticBinaries", "gb", m) for m in GB_MODULES] + [
    ("MassiveBinariesBlackHoles", "mbhb", m) for m in MBHB_MODULES
]


def test_every_moved_module_has_an_alias_and_a_new_home() -> None:
    for folder, pkg, module in ALIASES:
        assert (REPO_ROOT / folder / f"{module}.py").is_file()
        assert (REPO_ROOT / "src" / "catpylisa" / pkg / f"{module}.py").is_file()


def test_legacy_config_file_is_still_at_project_root() -> None:
    from catpylisa.config import legacy_config_file

    assert legacy_config_file() == REPO_ROOT / "config.yaml"


@pytest.fixture(scope="module")
def environment():
    pytest.importorskip("ldc", reason="the scientific modules need lisa-data-challenge (ldc)")
    sys.path.insert(0, str(REPO_ROOT / "tests" / "scientific"))
    import cases

    with cases.analysis_environment():
        yield


# Modules importable in the baseline environment (the others need extra
# packages or data at import time and are covered by the file check above).
IMPORTABLE = ["gbeval", "Fusion", "GMM", "Normal_Test", "compute_overlap_statistics",
              "mbhbeval", "mbhbCatalogFusion", "mbhb_waveforms"]


@pytest.mark.parametrize("folder,pkg,module", [a for a in ALIASES if a[2] in IMPORTABLE])
def test_package_and_flat_imports_give_the_same_module(environment, folder, pkg, module, monkeypatch) -> None:
    canonical = importlib.import_module(f"catpylisa.{pkg}.{module}")
    assert importlib.import_module(f"{folder}.{module}") is canonical
    monkeypatch.syspath_prepend(str(REPO_ROOT / folder))
    sys.modules.pop(module, None)
    assert importlib.import_module(module) is canonical


def test_galacticbinaries_package_exposes_gbeval(environment) -> None:
    import GalacticBinaries
    from catpylisa.gb.gbeval import GBEval

    assert GalacticBinaries.GBEval is GBEval
