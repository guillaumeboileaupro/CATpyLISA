"""Compatibility alias (CAT-08): this module now lives in ``catpylisa.mbhb.mbhb_waveforms``.

``import mbhb_waveforms`` (from this folder) and ``import MassiveBinariesBlackHoles.mbhb_waveforms`` return the very
same module object as ``import catpylisa.mbhb.mbhb_waveforms``.
"""
import importlib as _importlib
import sys as _sys
from pathlib import Path as _Path

try:
    _importlib.import_module("catpylisa")
except ImportError:  # source checkout without installation
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "src"))

_sys.modules[__name__] = _importlib.import_module("catpylisa.mbhb.mbhb_waveforms")
