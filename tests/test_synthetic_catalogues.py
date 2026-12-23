"""CAT-12: seeded synthetic catalogues with documented units."""

from __future__ import annotations

import json

import numpy as np
import pytest

pd = pytest.importorskip("pandas")

from catpylisa import synthetic as syn  # noqa: E402
from catpylisa.cli import main as cli_main  # noqa: E402

# Header of the LDC Sangria injection table ``Full_SNR_reduce.csv``, copied
# from the real file (only the header, no values).
LDC_FULL_SNR_REDUCE_HEADER = (
    "Frequency,Amplitude,fdot,lat,lon,iota,phi,Pol,Error_Frequency,Error_Amplitude,"
    "Error_fdot,Error_lat,Error_lon,Error_iota,Error_phi,Error_Pol,SNR"
)


def test_same_seed_same_bytes_other_seed_differs(tmp_path):
    a, b, c = tmp_path / "a", tmp_path / "b", tmp_path / "c"
    syn.write_synthetic_workdir(a, seed=7)
    syn.write_synthetic_workdir(b, seed=7)
    syn.write_synthetic_workdir(c, seed=8)
    files = json.loads((a / "synthetic" / "MANIFEST.json").read_text())["files"]
    assert len(files) == 4
    for rel in files:
        assert (a / rel).read_bytes() == (b / rel).read_bytes(), rel
        assert (a / rel).read_bytes() != (c / rel).read_bytes(), rel


def test_gb_injection_table_matches_ldc_layout(tmp_path):
    syn.write_synthetic_workdir(tmp_path, seed=1, n_gb=50)
    path = tmp_path / "DATA_error_from_posterior" / "Full_SNR_reduce.csv"
    assert path.read_text().splitlines()[0] == LDC_FULL_SNR_REDUCE_HEADER
    table = pd.read_csv(path)
    assert len(table) == 50
    # Injections carry no measurement error, as in the LDC table.
    assert (table[[c for c in table if c.startswith("Error_")]] == 0).all().all()


def test_gb_values_respect_documented_units_and_ranges():
    cat = syn.gb_catalogue(np.random.default_rng(3), 2000)
    assert cat["Frequency"].between(1e-3, 1e-2).all()  # Hz
    assert cat["Amplitude"].between(1e-23, 1e-21).all()  # strain
    assert cat["fdot"].between(1e-18, 1e-15).all()  # Hz/s
    assert cat["lat"].between(-np.pi / 2, np.pi / 2).all()  # rad
    assert cat["lon"].between(0, 2 * np.pi).all()
    assert cat["iota"].between(0, np.pi).all()
    assert cat["Pol"].between(0, np.pi).all()
    assert cat["Error_Frequency"].between(0.5e-9, 2e-9).all()
    assert (cat["Error_Amplitude"] / cat["Amplitude"]).between(0.05, 0.2).all()
    assert cat["SNR"].between(7, 100).all()
    # Isotropic sky: sin(lat) uniform, so its mean is ~0 within 4 sigma.
    assert abs(np.sin(cat["lat"]).mean()) < 4 / np.sqrt(3 * len(cat))
    assert set(syn.GB_UNITS) == set(syn.GB_PARAMS) | {"SNR"}


def test_perturbed_catalogue_stays_within_its_errors():
    rng = np.random.default_rng(4)
    cat = syn.gb_catalogue(rng, 500)
    team = syn.perturbed_gb_catalogue(rng, cat, 400, scale=1.0)
    assert len(team) == 400
    pulls = (team["Frequency"] - cat["Frequency"].iloc[:400]) / cat["Error_Frequency"].iloc[:400]
    # Standard normal pulls: mean ~0, standard deviation ~1.
    assert abs(pulls.mean()) < 4 / np.sqrt(400)
    assert 0.85 < pulls.std() < 1.15


def test_mbhb_catalogue_layout_units_and_ranges():
    cat = syn.mbhb_catalogue(np.random.default_rng(5), 1000)
    assert list(cat.columns) == syn.MBHB_COLUMNS
    assert (cat["m2"] <= cat["m1"]).all()
    assert cat["m1"].between(1e5, 1e7).all()  # solar masses
    assert cat["dist"].between(1e3, 2e5).all()  # Mpc
    assert cat["Deltat"].between(0, syn.YEAR_S).all()  # s
    assert cat[["chi1", "chi2"]].abs().le(1).all().all()  # dimensionless
    assert (cat[[c for c in cat if c.startswith("Error_")]] > 0).all().all()
    assert set(syn.MBHB_UNITS) == set(syn.MBHB_PARAMS) | {"SNR"}


def test_mbhb_fusion_code_reads_synthetic_injections(tmp_path, monkeypatch):
    """The unchanged MBHB fusion processor loads the synthetic injection table."""
    pytest.importorskip("scipy")
    syn.write_synthetic_workdir(tmp_path, seed=11, n_mbhb=6)
    # The scientific modules read their configuration at import time (CAT-11).
    config = tmp_path / "config.yaml"
    config.write_text(f"project_root: {tmp_path}\nworkdir: {tmp_path}\n", encoding="utf-8")
    monkeypatch.setenv("CATPYLISA_CONFIG", str(config))
    monkeypatch.setenv("MPLBACKEND", "Agg")
    try:
        from catpylisa.mbhb.mbhbCatalogFusion import MBHBCatalogProcessor
    except ImportError as exc:  # scientific extra not installed
        pytest.skip(f"scientific dependency missing: {exc}")

    proc = MBHBCatalogProcessor(str(tmp_path), close=True, savefig=False)
    written = pd.read_csv(tmp_path / "DATA_error_from_posterior" / "INJ_MBHB.csv")
    assert len(proc.dfINJ) == 6
    row = proc.S2forINJ(2)
    assert row["m1"] == written["m1"][2] and row["dist"] == written["dist"][2]
    mc = MBHBCatalogProcessor.chirp_mass(proc.dfINJ["m1"].to_numpy(), proc.dfINJ["m2"].to_numpy())
    m1, m2 = proc.dfINJ["m1"].to_numpy(), proc.dfINJ["m2"].to_numpy()
    np.testing.assert_allclose(mc, (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2, rtol=1e-12)


def test_cli_writes_workdir_and_manifest(tmp_path, capsys):
    assert cli_main(["synthetic", str(tmp_path), "--seed", "3", "--n-gb", "20", "--n-mbhb", "4"]) == 0
    manifest = json.loads((tmp_path / "synthetic" / "MANIFEST.json").read_text())
    assert manifest["seed"] == 3
    assert manifest["files"]["DATA_error_from_posterior/Full_SNR_reduce.csv"] == 20
    assert manifest["files"]["DATA_error_from_posterior/INJ_MBHB.csv"] == 4
    assert manifest["units"]["gb"]["Frequency"] == "Hz"
    assert manifest["units"]["mbhb"]["dist"] == "Mpc"
    assert "seed 3" in capsys.readouterr().out
