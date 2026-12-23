"""CAT-05: MBHB waveforms are optional; the core works without lisabeta."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("ldc", reason="the MBHB waveform adapter wraps lisa-data-challenge (ldc)")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "MassiveBinariesBlackHoles"))
import mbhb_waveforms as mw  # noqa: E402


@pytest.fixture
def no_lisabeta(monkeypatch):
    monkeypatch.setattr(mw, "lisabeta_available", lambda: False)


def test_make_fast_bhb_without_lisabeta_raises_clear_error(no_lisabeta) -> None:
    with pytest.raises(mw.WaveformBackendUnavailable, match="lisabeta"):
        mw.make_fast_bhb(bbh_type="mbhb")


def test_placeholder_is_created_and_fails_on_use(no_lisabeta) -> None:
    bhb = mw.fast_bhb_or_placeholder(bbh_type="mbhb")
    assert isinstance(bhb, mw.UnavailableWaveform)
    with pytest.raises(mw.WaveformBackendUnavailable, match="get_fd_tdixyz"):
        bhb.get_fd_tdixyz(template={})


def test_unavailable_error_is_an_import_error() -> None:
    assert issubclass(mw.WaveformBackendUnavailable, ImportError)


def test_make_fast_bhb_delegates_to_ldc_when_available(monkeypatch) -> None:
    import ldc.waveform.lisabeta as lb

    calls = []

    class FakeFastBHB:
        def __init__(self, *args, **kwargs):
            calls.append((args, kwargs))

    monkeypatch.setattr(mw, "lisabeta_available", lambda: True)
    monkeypatch.setattr(lb, "FastBHB", FakeFastBHB)
    obj = mw.fast_bhb_or_placeholder("MBHB", T=10.0, delta_t=5.0)
    assert isinstance(obj, FakeFastBHB)
    assert calls == [(("MBHB",), {"T": 10.0, "delta_t": 5.0})]


def test_rename_as_lisabeta_without_lisabeta(no_lisabeta) -> None:
    params = {
        "Mass1": 1e6, "Mass2": 5e5, "Spin1": 0.5, "Spin2": -0.2, "Distance": 1e4,
        "Inclination": 0.3, "EclipticLongitude": 1.0, "EclipticLatitude": -0.4,
        "Polarization": 0.7, "CoalescenceTime": 1e7, "PhaseAtCoalescence": 2.0,
        "Redshift": 1.2,
    }
    renamed = mw.rename_as_lisabeta(params, bbh_type="MBHB")
    assert renamed == {
        "m1": 1e6, "m2": 5e5, "chi1": 0.5, "chi2": -0.2, "dist": 1e4, "inc": 0.3,
        "lambda": 1.0, "beta": -0.4, "psi": 0.7, "Deltat": 1e7, "phi": 2.0,
    }


def test_rename_as_lisabeta_projects_spins() -> None:
    params = {"Spin1": 0.8, "Spin2": 0.4, "PolarAngleOfSpin1": np.pi / 3,
              "PolarAngleOfSpin2": 0.0, "EclipticLatitude": 0.2, "EclipticLongitude": 1.1,
              "InitialPolarAngleL": 0.9, "InitialAzimuthalAngleL": 2.1, "Mass1": 1.0}
    renamed = mw.rename_as_lisabeta(params, bbh_type="MBHB")
    np.testing.assert_allclose(renamed["chi1"], 0.8 * np.cos(np.pi / 3), rtol=1e-15)
    np.testing.assert_allclose(renamed["chi2"], 0.4, rtol=1e-15)
    assert {"psi", "inc", "m1", "beta", "lambda"} <= set(renamed)


def test_mbhbeval_imports_without_lisabeta() -> None:
    """The MBHB evaluator module must import even though lisabeta is absent."""
    import importlib.util

    if importlib.util.find_spec("lisabeta") is not None:
        pytest.skip("lisabeta is installed; this check targets environments without it")
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "scientific"))
    import cases

    with cases.analysis_environment():
        import mbhbeval

        assert mbhbeval.fast_bhb_or_placeholder is mw.fast_bhb_or_placeholder
