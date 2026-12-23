"""CAT-06 scientific regression tests against the stored reference fixtures."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cases  # noqa: E402

pytest.importorskip("ldc", reason="scientific baselines need lisa-data-challenge (ldc)")

MANIFEST = cases.BASELINE_DIR / "manifest.json"


@pytest.fixture(scope="module", autouse=True)
def _environment():
    with cases.analysis_environment():
        yield


def _load(name: str) -> dict:
    with np.load(cases.BASELINE_DIR / f"{name}.npz", allow_pickle=False) as data:
        return {k: data[k] for k in data.files}


def test_manifest_lists_every_case() -> None:
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    assert set(manifest["cases"]) == set(cases.CASES)
    for name, entry in manifest["cases"].items():
        assert (entry["rtol"], entry["atol"]) == cases.TOLERANCES[name]


@pytest.mark.parametrize("name", sorted(cases.CASES))
def test_case_matches_reference(name: str) -> None:
    reference = _load(name)
    current = cases.CASES[name]()
    rtol, atol = cases.TOLERANCES[name]
    assert set(current) == set(reference), f"{name}: array set changed"
    for key, ref in reference.items():
        cur = np.asarray(current[key])
        assert cur.shape == ref.shape, f"{name}.{key}: shape {cur.shape} != {ref.shape}"
        if ref.dtype.kind in "fc":
            np.testing.assert_allclose(cur, ref, rtol=rtol, atol=atol, err_msg=f"{name}.{key}")
        else:
            np.testing.assert_array_equal(cur, ref, err_msg=f"{name}.{key}")


def test_overlap_physical_sanity() -> None:
    """Independent of the stored values: overlap of a source with itself is 1."""
    ref = _load("gb_overlap")
    np.testing.assert_allclose(ref["overlap"][:, 0], 1.0, rtol=1e-12)
    np.testing.assert_allclose(ref["scaled_error"][:, 0], 0.0, atol=1e-12)
    assert np.all((ref["overlap"] >= 0) & (ref["overlap"] <= 1 + 1e-12))


def test_known_defect_vfastgb_overlap_raises() -> None:
    """Records current behaviour (see KNOWN_DEFECTS); update only with an approved fix."""
    with pytest.raises(TypeError):
        cases.vfastgb_overlap()


def test_known_defect_unused_compare_catalogs_raises() -> None:
    """Records current behaviour (see KNOWN_DEFECTS); update only with an approved fix."""
    with pytest.raises(KeyError):
        cases.gb_compare_catalogs_unused()


def test_known_defect_dedup_skips_large_index(tmp_path) -> None:
    """Records current behaviour (see KNOWN_DEFECTS); update only with an approved fix."""
    out = cases.gb_dedup_large_index(tmp_path / "fused.csv")
    assert list(out["Index_cat_2"]) == [1, 7, 7]  # index 1 resolved, index 7 kept twice
    assert list(out["Overlap_1_2"]) == [0.9, 0.8, 0.6]
