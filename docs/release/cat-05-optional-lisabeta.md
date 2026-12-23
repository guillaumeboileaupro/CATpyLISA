# CAT-05 Optional MBHB waveform backend (lisabeta)

Date: 2026-12-23. Status: **done for the code**. The installation scripts still mention the private repository; they are replaced under CAT-09 and CAT-11.

## Problem

`MBHBEval.__init__` built `ldc.waveform.lisabeta.FastBHB` eagerly. `FastBHB` imports `lisabeta`, which is distributed privately. Without it, no `MBHBEval` could be created, so catalogue loading, MBHB fusion and plots failed as well, although they compute no waveform.

## Change

New module `MassiveBinariesBlackHoles/mbhb_waveforms.py`, the only place that touches the backend:

- `lisabeta_available()`;
- `make_fast_bhb(...)`: returns `FastBHB(...)` when `lisabeta` is installed, otherwise raises `WaveformBackendUnavailable` (a subclass of `ImportError`) with an explanation;
- `fast_bhb_or_placeholder(...)`: returns `FastBHB` when `lisabeta` is installed, otherwise an `UnavailableWaveform` that raises the same error at first use;
- `rename_as_lisabeta(params, bbh_type)`: calls `FastBHB.rename_as_lisabeta` itself. That method only reads `bbh_type`, so the renaming works without `lisabeta`.

`mbhbeval.py` uses these functions in its four former `FastBHB` call sites. In `get_pMBHB`, the `FastBHB` object was built only to rename parameters (T, dt and the approximant play no role in the renaming); it now calls `rename_as_lisabeta` directly.

## Evidence

- Without `lisabeta` (`.venv-baseline`): `pytest tests` gives 40 passed. That is the 33 previous tests plus 7 new ones in `tests/test_mbhb_waveforms.py`: a clear error, the placeholder, delegation to `FastBHB`, renaming with and without spin projection, and `mbhbeval` importing without `lisabeta`. The CAT-06 baselines, including `mbhb_fusion`, are unchanged.
- With `lisabeta` 1.0.3 (author's environment): `make_fast_bhb` returns a `FastBHB`. `rename_as_lisabeta` equals the former `FastBHB("MBHB", T, dt, "IMRPhenomD").rename_as_lisabeta` on a synthetic MBHB. `get_fd_tdixyz` gives bit-identical X, Y, Z (6,290,827 frequency bins each) through the adapter and through a direct `FastBHB`.

## Licence check (closes the pending point of CAT-04)

| Dependency | Licence (package metadata) | With GPL-3.0-only |
|---|---|---|
| lisa-data-challenge (`ldc`) 1.2.4 | MIT | compatible |
| fastgb 0.0.1 | MIT | compatible |
| lisacattools 1.1.1 | GPLv3 | compatible (requires GPLv3) |
| lisaconstants 1.3.4 | BSD-3-Clause | compatible |
| lisaorbits 2.3 | BSD-3-Clause | compatible |
| acor 1.1.1 | MIT | compatible |
| healpy 1.16.2 | GPLv2 or later | compatible |
| ligo.skymap 1.0.4 | GPLv3 or later | compatible |
| lisabeta 1.0.3 | none declared | optional, never redistributed or bundled; imported only when the user installs it |

## Remaining

- `install_catpylisa.sh` and the README still describe installing `lisabeta_release` from the private GitLab with a personal token, and name a contact person. They are rewritten with the installation (CAT-09) and the documentation (CAT-14).
- MBHB waveform baselines need `lisabeta`. They can be added to CAT-06 as tests that are skipped when `lisabeta` is absent.
