"""Inventory of physical constants in the package (CAT-21, CAT-22).

The inventory fails when a constant is added, removed or changed, so that
docs/release/cat-22-shared-constants.md stays correct. Physical constants come
from GW-Constants through catpylisa.constants; only its HISTORICAL set and the
analysis parameters (arm length, year) are written as numbers.
"""

from __future__ import annotations

import ast
import importlib
import sys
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
    ("constants.py", "gravitational constant", 6.6743e-11): 1,
    ("constants.py", "parsec", 3.086e16): 1,
    ("constants.py", "solar mass", 1.98847e30): 1,
    ("constants.py", "speed of light", 299792458): 1,
    ("gb/Posterior.py", "year in days", 365.25): 2,
    ("gb/Prior.py", "nominal arm", 2.5e9): 1,
    ("gb/Prior.py", "year in days", 365.25): 1,
    ("gb/Sangria_Analysis.py", "nominal arm", 2.5e9): 1,
    ("gb/Sangria_Analysis.py", "year in days", 365.25): 1,
    ("gb/Visualization.py", "nominal arm", 2.5e9): 1,
    ("gb/Visualization.py", "year in days", 365.25): 2,
    ("gb/gbeval.py", "nominal arm", 2.5e9): 3,
    ("mbhb/mbhbeval.py", "nominal arm", 2.5e9): 1,
    ("mbhb/visualization_mbhb.py", "nominal arm", 2.5e9): 1,
    ("mbhb/visualization_mbhb.py", "year in days", 365.25): 1,
    ("synthetic.py", "year in days", 365.25): 1,
}

IMPORTS = {
    ("constants.py", "gw_constants", "C_M_S, G_M3_KG_S2, PC_M, SOLAR_NOMINAL_GM_M3_S2"),
    ("gb/Check_VGB.py", "constants", "C, G"),
    ("gb/Prior.py", "constants", "C, G, MSUN, PC"),
    ("gb/Sangria_Analysis.py", "constants", "C, G, MSUN, PC"),
    ("gb/Sky_map.py", "constants", "C, G, MSUN"),
    ("gb/Visualization.py", "constants", "C, G, MSUN, PC"),
    ("gb/gbeval.py", "constants", "C"),
    ("mbhb/mbhbeval.py", "constants", "C, PC"),
    ("mbhb/visualization_mbhb.py", "constants", "C, G, MSUN, PC"),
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


def test_shared_constants_match_astropy():
    """Astropy is an independent implementation of the same IAU and CODATA values."""
    constants = pytest.importorskip("catpylisa.constants")
    reference = pytest.importorskip("astropy.constants")
    for value, quantity in ((constants.C, reference.c), (constants.G, reference.G), (constants.MSUN, reference.M_sun)):
        assert value == quantity.value
    assert constants.PC == pytest.approx(reference.pc.value, rel=1e-15)


def test_missing_gw_constants_is_an_explicit_error(monkeypatch):
    monkeypatch.setitem(sys.modules, "gw_constants", None)
    monkeypatch.delitem(sys.modules, "catpylisa.constants", raising=False)
    with pytest.raises(ImportError, match="requirements/build-from-source.txt"):
        importlib.import_module("catpylisa.constants")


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
    values = object.__new__(owner)  # The constructor only stores paths and these constants.
    values.constants = values._initialize_constants()
    amplitude = np.array([1e-22])
    result = values.calculate_physical_properties(frequency, derivative, amplitude)
    assert result["chirp_mass"][0] == pytest.approx(0.3, rel=1e-9)
    assert result["chirp_mass"][0] == pytest.approx(owner_mass(sky_map, frequency, derivative), rel=1e-12)

    # The historical set gives the numbers of release 0.2.0.
    from catpylisa.constants import HISTORICAL, MSUN

    values.update_constants(HISTORICAL)
    old = values.calculate_physical_properties(frequency, derivative, amplitude)
    assert old["chirp_mass"][0] / result["chirp_mass"][0] == pytest.approx(MSUN / 1.98847e30, rel=1e-12)
    assert old["luminosity_distance"][0] == result["luminosity_distance"][0]


def owner_mass(sky_map, frequency, derivative):
    owner = next(c for c in vars(sky_map).values() if isinstance(c, type) and "Mc" in vars(c))
    return owner.Mc(None, frequency, derivative)[0] / sky_map.Msun
