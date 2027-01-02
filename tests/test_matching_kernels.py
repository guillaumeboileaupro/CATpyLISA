"""The matching kernels give the same bits as the loops they replace (CAT-23)."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent / "scientific"))
import cases  # noqa: E402

PARAMS = cases.GB_PARAMS


@pytest.fixture(scope="module", autouse=True)
def environment():
    pytest.importorskip("ldc")
    with cases.analysis_environment():
        yield


class OnlyXarray:
    """FastGB without plain arrays: matching then computes each pair separately, as before."""

    def __init__(self, generator):
        self.generator, self.T = generator, generator.T

    def get_fd_tdixyz(self, template, oversample):
        return self.generator.get_fd_tdixyz(template=template, oversample=oversample)


def crowded(seed, n):
    """Close frequencies, so that each source has several candidates, in random order."""
    rng = np.random.default_rng(seed)
    first = cases.synthetic_gb_catalog(rng, n)
    first["Frequency"] = 3e-3 + rng.uniform(0, 1e-4, n)
    second = cases.perturbed_catalog(rng, first, n, scale=0.5).sample(frac=1, random_state=seed).reset_index(drop=True)
    return first, second


def brute_force(bounds_1, bounds_2):
    (low_1, high_1), (low_2, high_2) = bounds_1, bounds_2
    return [[j for j in range(len(low_2)) if all(
        high_1[i, p] >= low_2[j, p] and high_2[j, p] >= low_1[i, p] for p in range(low_1.shape[1]))]
        for i in range(len(low_1))]


@pytest.mark.parametrize("seed", range(5))
def test_candidates_equal_brute_force(seed):
    from catpylisa.gb.kernels import candidates

    rng = np.random.default_rng(seed)

    def random_bounds(n):
        centre = rng.integers(0, 12, (n, 3)) / 4  # coarse values: many intervals touch exactly
        width = rng.integers(0, 4, (n, 3)) / 4
        width[rng.random(n) < 0.05] *= -1  # the loops accepted negative errors
        centre[rng.random((n, 3)) < 0.03] = np.nan
        width[rng.random((n, 3)) < 0.03] = np.inf
        return centre - width, centre + width

    a, b = random_bounds(60), random_bounds(80)
    expected = brute_force(a, b)
    assert [k.tolist() for k in candidates(a, b)] == expected
    assert sum(map(len, expected)) > 50
    keep_1, keep_2 = rng.random(60) < 0.7, rng.random(80) < 0.7
    kept = [[j for j in row if keep_2[j]] if keep_1[i] else [] for i, row in enumerate(expected)]
    assert [k.tolist() for k in candidates(a, b, keep_1, keep_2)] == kept


def test_empty_catalogues():
    from catpylisa.gb.kernels import candidates

    none, some = (np.empty((0, 2)),) * 2, (np.zeros((3, 2)),) * 2
    assert candidates(none, some) == []
    assert [len(k) for k in candidates(some, none)] == [0, 0, 0]


def test_cache_recomputes_what_it_dropped():
    from catpylisa.gb.kernels import WaveformCache

    cache = WaveformCache(lambda k: (np.full(4, k, complex), np.zeros(4, complex), k), max_bytes=2 * 128)
    assert [cache[k][2] for k in (0, 1, 0, 2, 0, 1)] == [0, 1, 0, 2, 0, 1]
    assert cache.computed == 4  # 1 was dropped when 2 came in


def _fusion_files(generator, folder):
    """The four catalogue comparisons, each written by the package."""
    from catpylisa.gb.Fusion import FusionProcessor

    gb = cases._fastgb_evaluator()
    gb.GB = generator
    first, second = crowded(4, 40)
    third = cases.perturbed_catalog(np.random.default_rng(5), first, 40, scale=0.3)
    one, two, three = (c.to_dict("records") for c in (first, second, third))
    for name in ("3STD/a", "3STD/b", "Only/a", "Only/b"):
        os.makedirs(folder / name / "Data")
    fusion = cases._bare(FusionProcessor)
    fusion.fusion_folder = str(folder)
    wide = ["Frequency", "lat"]
    fusion.compare_catalogs_overlap(one, "A", gb, two, "B", gb, wide, 3, "a")
    fusion.compare_catalogs_overlap_Combine("A", gb, "B", three, "C", gb, wide, 3, "a", "b")
    fusion.compare_catalogs_overlap_Only(one, "A", gb, two, "Injection", gb, ["Frequency"], "a", snrthresh=20)
    fusion.compare_catalogs_overlap_Only(one, "A", gb, two, "B", gb, ["Frequency"], "a")
    fusion.compare_catalogs_overlap_Only_Combine("A", gb, "B", three, "C", gb, ["Frequency"], "a", "b")
    return {str(p.relative_to(folder)): p.read_bytes() for p in sorted(folder.rglob("*.csv"))}


def test_fusion_files_are_byte_identical(tmp_path):
    fast = cases._fastgb_evaluator().GB
    new = _fusion_files(fast, tmp_path / "new")
    assert new == _fusion_files(OnlyXarray(fast), tmp_path / "old")
    assert len(new) == 5 and all(text.count(b"\n") > 10 for text in new.values())


def test_make_match_is_identical():
    first, second = crowded(6, 40)
    names = {"Frequency": "Frequency", "Amplitude": "Amplitude", "fdot": "FrequencyDerivative",
             "lon": "EclipticLongitude", "lat": "EclipticLatitude", "iota": "Inclination",
             "phi": "InitialPhase", "Pol": "Polarization"}
    gb = cases._fastgb_evaluator()
    gb.inj_cat = first[PARAMS].rename(columns=names).to_records(index=False)
    submitted = second[PARAMS].rename(columns=names)
    submitted["index"] = np.arange(len(submitted)) + 100
    gb.sub_cat = submitted.to_records(index=False)
    new = gb.make_match(thresh=0.01)
    gb.GB = OnlyXarray(gb.GB)
    old = gb.make_match(thresh=0.01)
    assert new == old and list(new) == list(old)
    assert sum(map(len, new.values())) > 40
