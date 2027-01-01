"""Inventory of physical constants in the package (CAT-21).

The inventory fails when a constant is added, removed or changed, so that
docs/release/cat-21-constants.md stays correct. It does not change any value.
"""

from __future__ import annotations

import ast
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

PACKAGE = Path(__file__).resolve().parents[1] / "src" / "catpylisa"

# Value within 1 % of one of these quantities, in SI units unless stated.
QUANTITIES = {
    "speed of light": 299792458.0,
    "gravitational constant": 6.6743e-11,
    "solar mass": 1.9884e30,
    "parsec": 3.0856775814913674e16,
    "megaparsec": 3.0856775814913674e22,
    "astronomical unit": 1.495978707e11,
    "year": 365.25 * 86400,
    "year in days": 365.25,
    "nominal arm": 2.5e9,
    "solar mass in seconds": 4.925490947e-6,
}

LITERALS = {
    ("gb/Posterior.py", "year in days", 365.25): 2,
    ("gb/Prior.py", "gravitational constant", 6.6743e-11): 1,
    ("gb/Prior.py", "nominal arm", 2.5e9): 1,
    ("gb/Prior.py", "parsec", 3.086e16): 1,
    ("gb/Prior.py", "solar mass", 1.98847e30): 1,
    ("gb/Prior.py", "speed of light", 299792458): 1,
    ("gb/Prior.py", "year in days", 365.25): 1,
    ("gb/Sangria_Analysis.py", "nominal arm", 2.5e9): 1,
    ("gb/Sangria_Analysis.py", "parsec", 3.086e16): 1,
    ("gb/Sangria_Analysis.py", "year in days", 365.25): 1,
    ("gb/Visualization.py", "nominal arm", 2.5e9): 1,
    ("gb/Visualization.py", "parsec", 3.086e16): 1,
    ("gb/Visualization.py", "year in days", 365.25): 2,
    ("gb/gbeval.py", "nominal arm", 2.5e9): 3,
    ("mbhb/mbhbeval.py", "nominal arm", 2.5e9): 1,
    ("mbhb/mbhbeval.py", "parsec", 3.086e16): 1,
    ("mbhb/visualization_mbhb.py", "nominal arm", 2.5e9): 1,
    ("mbhb/visualization_mbhb.py", "parsec", 3.086e16): 5,
    ("mbhb/visualization_mbhb.py", "year in days", 365.25): 1,
    ("synthetic.py", "year in days", 365.25): 1,
}

IMPORTS = {
    ("gb/Check_VGB.py", "astropy.constants", "G, c"),
    ("gb/Sangria_Analysis.py", "astropy.constants", "G, M_sun, c"),
    ("gb/Sky_map.py", "astropy.constants", "G, M_sun, c"),
    ("gb/Visualization.py", "astropy.constants", "G, M_sun, c"),
    ("gb/gbeval.py", "scipy.constants", "c"),
    ("mbhb/mbhbeval.py", "scipy.constants", "c"),
    ("mbhb/visualization_mbhb.py", "astropy.constants", "G, M_sun, c"),
    ("mbhb/visualization_mbhb.py", "lisaconstants", ""),
}


def _trees():
    for path in sorted(PACKAGE.rglob("*.py")):
        yield path.relative_to(PACKAGE).as_posix(), ast.parse(path.read_text(encoding="utf-8"))


def test_literal_inventory():
    found = Counter()
    for name, tree in _trees():
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and type(node.value) in (int, float):
                for quantity, value in QUANTITIES.items():
                    if abs(node.value / value - 1) < 0.01:
                        found[name, quantity, node.value] += 1
    assert dict(found) == LITERALS


def test_import_inventory():
    found = set()
    for name, tree in _trees():
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and (node.module or "").endswith("constants"):
                found.add((name, node.module, ", ".join(sorted(a.name for a in node.names))))
            elif isinstance(node, ast.Import):
                found |= {(name, a.name, "") for a in node.names if a.name.endswith("constants")}
    assert found == IMPORTS


def test_effect_of_the_rounded_values():
    """Relative differences given in the audit, from explicit reference values."""
    parsec = 648000 / np.pi * 149597870700.0  # IAU 2012 and 2015 definitions.
    solar_mass = 1.3271244e20 / 6.6743e-11  # IAU 2015 nominal value, CODATA 2018 G.
    assert 3.086e16 / parsec - 1 == pytest.approx(1.0451e-4, rel=1e-3)
    assert 1.98847e30 / solar_mass - 1 == pytest.approx(3.024e-5, rel=1e-3)


@pytest.fixture
def package_config(tmp_path, monkeypatch):
    """The analysis modules read a configuration file when they are imported."""
    config = tmp_path / "config.yaml"
    config.write_text(f"workdir: {tmp_path.as_posix()}\nproject_root: {tmp_path.as_posix()}\n", encoding="utf-8")
    monkeypatch.setenv("CATPYLISA_CONFIG", str(config))


def _chirp_mass_case():
    """A 0.3 solar-mass chirp at 3 mHz, with G Msun/c^3 = 4.925490947 us."""
    frequency = np.array([3e-3])
    derivative = 96 / 5 * np.pi ** (8 / 3) * frequency ** (11 / 3) * (0.3 * 4.925490947e-6) ** (5 / 3)
    return frequency, derivative


def _visualizer(visualization):
    return next(c for c in vars(visualization).values() if isinstance(c, type) and "MChirp" in vars(c))


def _sweep():
    """Chirp masses from 0.1 to 1 solar mass over the LISA band, rising and falling frequency."""
    frequency = np.array([1e-4, 1e-3, 3e-3, 1e-2, 1e-1])
    mass = np.array([1.0, 0.1, 0.3, 0.5, 0.25])
    sign = np.array([1, -1, 1, -1, 1])
    derivative = sign * 96 / 5 * np.pi ** (8 / 3) * frequency ** (11 / 3) * (mass * 4.925490947e-6) ** (5 / 3)
    return mass, frequency, derivative


def test_visualization_chirp_mass(package_config):
    visualization = pytest.importorskip("catpylisa.gb.Visualization")
    mass, frequency, derivative = _sweep()
    table = {"Frequency": frequency, "FrequencyDerivative": derivative}
    value = _visualizer(visualization).MChirp(None, SimpleNamespace(sub_cat=table))
    np.testing.assert_allclose(value, mass, rtol=1e-4)


def test_plot_sources_show_the_chirp_mass(package_config):
    visualization = pytest.importorskip("catpylisa.gb.Visualization")
    mass, frequency, derivative = _sweep()
    owner = _visualizer(visualization)
    names = [
        "Amplitude", "Frequency", "FrequencyDerivative", "InitialPhase", "EclipticLongitude",
        "EclipticLatitude", "Polarization", "Inclination", "index", "snr",
    ]
    table = np.ones(len(mass), dtype=[(name, float) for name in names])
    table["Frequency"], table["FrequencyDerivative"] = frequency, derivative
    sources = owner.construct_individual_sources(None, [SimpleNamespace(team="test", sub_cat=table)])
    np.testing.assert_allclose(sources["test"].data["M_Chirp"], mass, rtol=1e-4)

    pandas = pytest.importorskip("pandas")
    injected = pandas.DataFrame({name: np.ones(len(mass)) for name in ("Amplitude", "phi", "lon", "lat", "iota", "Pol")})
    injected["Frequency"], injected["fdot"] = frequency, derivative
    analysis = SimpleNamespace(hc_approx=lambda a, b, i, f: a, Sn=lambda f: np.ones(len(f)))
    source = owner.create_injection_source(SimpleNamespace(injected_reduce_data=injected, analysis=analysis))
    np.testing.assert_allclose(source.data["M_Chirp"], mass, rtol=1e-4)


def test_prior_and_sky_map_chirp_mass_are_correct(package_config):
    frequency, derivative = _chirp_mass_case()
    sky_map = pytest.importorskip("catpylisa.gb.Sky_map")
    owner = next(c for c in vars(sky_map).values() if isinstance(c, type) and "Mc" in vars(c))
    assert owner.Mc(None, frequency, derivative)[0] / sky_map.Msun == pytest.approx(0.3, rel=1e-4)
    prior = pytest.importorskip("catpylisa.gb.Prior")
    owner = next(c for c in vars(prior).values() if isinstance(c, type) and "calculate_physical_properties" in vars(c))
    values = SimpleNamespace(constants={"c": 299792458, "G": 6.6743e-11, "Msun": 1.98847e30, "pc": 3.086e16})
    result = owner.calculate_physical_properties(values, frequency, derivative, np.array([1e-22]))
    assert any(np.allclose(v, 0.3, rtol=1e-4) for v in (result.values() if isinstance(result, dict) else result))
