"""Average signal-to-noise ratio and analytic noise of ``Prior`` (CAT-27)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent / "scientific"))
import cases  # noqa: E402

YEAR = 365.25 * 86400.0


@pytest.fixture(scope="module", autouse=True)
def environment():
    pytest.importorskip("ldc")
    with cases.analysis_environment():
        yield


@pytest.fixture(scope="module")
def prior(environment):
    from catpylisa.gb.Prior import Prior

    return Prior("unused", "unused")


@pytest.mark.parametrize("frequency", [5e-4, 3e-3, 1e-2, 2.3e-2])
def test_average_matches_waveforms(prior, frequency):
    """Root mean square over random geometry, channels A and E summed by hand."""
    gb = cases._fastgb_evaluator()
    rng = np.random.default_rng(20270102)
    n, amplitude = 600, 1e-21
    cosines = (np.arange(n) + 0.5) / n * 2 - 1  # regular in cos(iota): less scatter than random values
    squares = []
    for cosine in cosines:
        x, y, z = gb.GB.get_fd_tdixyz(template={
            "Frequency": frequency * (1 + 1e-4 * rng.random()), "FrequencyDerivative": 0.0, "Amplitude": amplitude,
            "EclipticLatitude": np.arcsin(rng.uniform(-1, 1)), "EclipticLongitude": rng.uniform(0, 2 * np.pi),
            "Inclination": np.arccos(cosine), "InitialPhase": rng.uniform(0, 2 * np.pi),
            "Polarization": rng.uniform(0, np.pi)}, oversample=2)
        f = x.f.values
        a, e = (z - x).values / np.sqrt(2), (x - 2 * y + z).values / np.sqrt(6)
        squares.append(4 * (f[1] - f[0]) * np.sum((np.abs(a) ** 2 + np.abs(e) ** 2) / gb.noise(f)))
    waveform = np.sqrt(np.mean(squares))
    assert prior.SNR_Amp(amplitude, frequency, gb.noise(frequency)) == pytest.approx(waveform, rel=0.08)


def test_amplitude_and_ratio_are_inverse(prior):
    from catpylisa.gb import Visualization

    f = np.geomspace(2e-4, 3e-2, 50)
    noise = cases._fastgb_evaluator().noise(f)
    limit = prior.Amp_SNR(7, f, noise)
    np.testing.assert_allclose(prior.SNR_Amp(limit, f, noise), 7, rtol=1e-12)
    visualizer = object.__new__(Visualization.Visualizer)
    np.testing.assert_allclose(visualizer.Amp_SNR(7, f, noise), limit, rtol=1e-12)


def test_change_from_the_earlier_formula(prior):
    f = np.array([1e-3, 1e-2])
    earlier = 2 * 7 * np.sqrt(1e-40 / YEAR) / np.sin(f / prior.constants["fstar"])
    change = prior.Amp_SNR(7, f, 1e-40) / earlier
    assert change[0] == pytest.approx(1.99, abs=0.01)
    assert change[1] == pytest.approx(0.215, abs=0.001)


def test_analytic_noise_agrees_with_sangria_analysis(prior):
    """These methods raised ``NameError``; ``SangriaAnalysis`` has the same model."""
    from catpylisa.gb.Sangria_Analysis import SangriaAnalysis

    other = object.__new__(SangriaAnalysis)
    other.fstar = prior.constants["fstar"]
    f = np.geomspace(1e-4, 3e-2, 30)
    for name in ("Sa", "SX", "SXY", "NA", "SA"):
        np.testing.assert_allclose(getattr(prior, name)(f), getattr(other, name)(f), rtol=1e-12, err_msg=name)
