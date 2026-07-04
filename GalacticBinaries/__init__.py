"""Galactic binaries public interface."""

from __future__ import annotations

from importlib import import_module

__all__ = ["GBEval", "main"]


def __getattr__(name: str):
    if name == "GBEval":
        return import_module(".gbeval", __name__).GBEval
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def main() -> int:
    from .__main__ import main as run_main

    return run_main()
