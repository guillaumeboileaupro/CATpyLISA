"""Compatibility alias (CAT-08): this module now lives in ``catpylisa.mbhb.mbhb_catalog_handler``.

``import mbhb_catalog_handler`` (from this folder) and ``import MassiveBinariesBlackHoles.mbhb_catalog_handler`` return the very
same module object as ``import catpylisa.mbhb.mbhb_catalog_handler``.
"""
import importlib as _importlib
import sys as _sys
from pathlib import Path as _Path

try:
    _importlib.import_module("catpylisa")
except ImportError:  # source checkout without installation
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "src"))

_sys.modules[__name__] = _importlib.import_module("catpylisa.mbhb.mbhb_catalog_handler")
