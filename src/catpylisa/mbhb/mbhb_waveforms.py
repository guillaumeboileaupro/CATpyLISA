"""Optional MBHB waveform backend (CAT-05).

MBHB waveforms come from ``ldc.waveform.lisabeta.FastBHB``, which needs the
``lisabeta`` package. ``lisabeta`` is distributed privately, so it must stay
optional: everything that does not compute a waveform (loading catalogues,
fusion arithmetic, parameter plots) has to work without it.

When ``lisabeta`` is installed, :func:`make_fast_bhb` returns the same
``FastBHB`` object as before, so results are unchanged. When it is missing,
:func:`fast_bhb_or_placeholder` returns a placeholder that raises
:class:`WaveformBackendUnavailable` with an explanation at the first use.
"""

from __future__ import annotations

import importlib.util
from types import SimpleNamespace
from typing import Any

MISSING_LISABETA = (
    "MBHB waveforms need the optional 'lisabeta' package, which is not publicly "
    "distributed. Install it to compute MBHB waveforms, SNRs and overlaps. "
    "Catalogue loading, fusion arithmetic and parameter plots work without it."
)


class WaveformBackendUnavailable(ImportError):
    """Raised when an MBHB waveform is requested and ``lisabeta`` is not installed."""


def lisabeta_available() -> bool:
    """Return True when the ``lisabeta`` package can be imported."""
    return importlib.util.find_spec("lisabeta") is not None


def make_fast_bhb(*args: Any, **kwargs: Any):
    """Build ``ldc.waveform.lisabeta.FastBHB`` with the given arguments.

    Raises :class:`WaveformBackendUnavailable` if ``lisabeta`` is missing.
    Any other error from ``FastBHB`` propagates unchanged.
    """
    if not lisabeta_available():
        raise WaveformBackendUnavailable(MISSING_LISABETA)
    from ldc.waveform.lisabeta import FastBHB

    return FastBHB(*args, **kwargs)


class UnavailableWaveform:
    """Stand-in for ``FastBHB`` when ``lisabeta`` is missing.

    Construction succeeds so that objects holding a waveform generator can be
    created; any attribute access raises :class:`WaveformBackendUnavailable`.
    """

    def __init__(self, reason: str = MISSING_LISABETA) -> None:
        self._reason = reason

    def __getattr__(self, name: str) -> Any:
        raise WaveformBackendUnavailable(f"{self._reason} (requested: FastBHB.{name})")

    def __repr__(self) -> str:
        return "UnavailableWaveform(lisabeta not installed)"


def fast_bhb_or_placeholder(*args: Any, **kwargs: Any):
    """``FastBHB`` when ``lisabeta`` is installed, otherwise an :class:`UnavailableWaveform`."""
    try:
        return make_fast_bhb(*args, **kwargs)
    except WaveformBackendUnavailable as exc:
        return UnavailableWaveform(str(exc))


def rename_as_lisabeta(params, bbh_type: str = "MBHB"):
    """Rename LDC source parameters to lisabeta names, without needing lisabeta.

    Calls ``FastBHB.rename_as_lisabeta`` itself, which only reads
    ``self.bbh_type``, so the result is the one the waveform object would give.
    """
    from ldc.waveform.lisabeta import FastBHB

    return FastBHB.rename_as_lisabeta(SimpleNamespace(bbh_type=bbh_type), params)
