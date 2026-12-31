"""Exercise the Sangria HDF5 readers with a small deterministic catalogue."""

import h5py
import numpy as np
import pandas as pd
import pytest

import cases

pytest.importorskip("ldc", reason="Sangria analysis needs lisa-data-challenge (ldc)")

FREQUENCIES = np.array([0.001, 0.003, 0.008])
DISTANCES_PC = np.array([100., 500., 2000.])
MASSES_SOLAR = np.array([.5, .7, .9])


@pytest.fixture
def sangria(tmp_path, monkeypatch):
    with cases.analysis_environment():
        from catpylisa.gb import Sangria_Analysis

        # Team results are independent of catalogue generation.
        monkeypatch.setattr(Sangria_Analysis, "OverlapEvaluator", lambda **kwargs: None)
        monkeypatch.setattr(Sangria_Analysis.SangriaAnalysis, "load_gb_teams", lambda self: [])
        yield Sangria_Analysis.SangriaAnalysis(str(tmp_path), str(tmp_path), ["apc-l2it"])


def write_catalogues(path, column_layout):
    common = {
        "Name": [b"weak", b"first", b"second"],
        "Frequency": FREQUENCIES,
        "Amplitude": [1e-30, 1e-20, 2e-20],
        "FrequencyDerivative": [1e-17, 1e-16, 1e-15],
        "EclipticLatitude": [.1, .2, .3],
        "EclipticLongitude": [.4, .5, .6],
        "Inclination": [.2, .3, .4],
        "InitialPhase": [.3, .4, .5],
        "Polarization": [.4, .5, .6],
    }
    vgb_fields = {
        "Distance": DISTANCES_PC, "ErrorDistance": [10., 30., 80.],
        "Mass1": MASSES_SOLAR, "Mass2": [.2, .4, .5],
        "ErrorMass1": [.03, .04, .05], "ErrorMass2": [.04, .03, .06],
        "Drift": [.1, .2, .3], "GalacticLatitude": [.1, .2, .3],
        "GalacticLongitude": [.4, .5, .6], "Period": [2000., 667., 250.],
    }
    with h5py.File(path, "w") as handle:
        for population, fields in (
            ("vgb", {**common, **vgb_fields}),
            ("igb", common),
            ("dgb", {**common, "Name": [100, 101, 102]}),
        ):
            group = handle.create_group(f"sky/{population}/cat")
            for name, values in fields.items():
                values = np.asarray(values)
                if column_layout:
                    values = np.column_stack((values, values[::-1]))
                group[name] = values


@pytest.mark.parametrize("column_layout", [True, False], ids=["columns", "vectors"])
def test_sangria_hdf5_to_catalogues(sangria, tmp_path, column_layout):
    source = tmp_path / "synthetic.h5"
    write_catalogues(source, column_layout)
    expected_names = {
        "vgb": ["weak", "first", "second"],
        "igb": ["first", "second"],
        "dgb": ["101", "102"],
    }
    for population, names in expected_names.items():
        csv = tmp_path / f"{population}.csv"
        generate = getattr(sangria, f"generate_{population}_catalog")
        frame = generate(source, csv)
        assert frame["Name"].tolist() == names
        expected = FREQUENCIES if population == "vgb" else FREQUENCIES[1:]
        np.testing.assert_array_equal(frame["Frequency"], expected)
        assert np.isfinite(frame["SNR"]).all()
        if population != "vgb":
            assert (frame["SNR"] > 7).all()
        else:
            assert frame["SNR"].iloc[0] < 7
            np.testing.assert_array_equal(frame["Distance"], DISTANCES_PC * sangria.pc)
            np.testing.assert_array_equal(frame["Mass1"], MASSES_SOLAR * sangria.Msun)
            assert (frame[["MassChirp", "Error_Amplitude"]] > 0).all().all()
        stored = pd.read_csv(csv)
        pd.testing.assert_frame_equal(generate(tmp_path / "missing.h5", csv), stored)


def test_check_vgb_reads_the_same_hdf5_layout(sangria, tmp_path):
    from catpylisa.gb.Check_VGB import CheckVBFusion

    write_catalogues(tmp_path / "LDC2_sangria_training_v2.h5", column_layout=True)
    (tmp_path / "DATA_error_from_posterior").mkdir()
    check = CheckVBFusion.__new__(CheckVBFusion)
    check.workdir = str(tmp_path)
    check.src_folder = str(tmp_path)
    check.teams = sangria.submissions
    frame = check.load_vgb_data()
    assert frame["Name"].tolist() == ["weak", "first", "second"]
    np.testing.assert_array_equal(frame["Frequency"], FREQUENCIES)
    np.testing.assert_array_equal(frame["Distance"], DISTANCES_PC)


def test_skymap_reads_the_dgb_hdf5_layout(sangria, tmp_path):
    from catpylisa.gb.Sky_map import SkyMap

    source = tmp_path / "LDC2_sangria_training_v2.h5"
    write_catalogues(source, column_layout=True)
    inputs = tmp_path / "DATA_error_from_posterior"
    inputs.mkdir()
    sangria.generate_vgb_catalog(source, inputs / "VGB_full.csv")
    sangria.generate_igb_catalog(source, inputs / "IGB_full.csv")
    sky = SkyMap.__new__(SkyMap)
    sky.workdir = str(tmp_path)
    positions = sky.load_injection_data()
    assert set(positions) == {"VGB", "IGB", "DGB"}
    for kind, size in (("VGB", 3), ("IGB", 2), ("DGB", 3)):
        assert np.asarray(positions[kind]).shape == (3, size)
        assert np.isfinite(positions[kind]).all()
