"""Massive black hole binaries public interface."""

from __future__ import annotations

from importlib import import_module

__all__ = ["MBHBEval", "main"]


def __getattr__(name: str):
    if name == "MBHBEval":
        return import_module(".mbhbeval", __name__).MBHBEval
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def main() -> int:
    from .__main__ import main as run_main

    return run_main()
