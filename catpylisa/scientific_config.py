from __future__ import annotations

from contextlib import contextmanager
import json
import os
from typing import Any, Iterator


ENV_SCIENCE_OVERRIDES = "CATPYLISA_SCIENCE_OVERRIDES"


def _normalize_raw(raw: str | None) -> dict[str, Any]:
    if not raw:
        return {}
    try:
        data = json.loads(raw)
    except json.JSONDecodeError:
        return {}
    return data if isinstance(data, dict) else {}


def current_overrides() -> dict[str, Any]:
    return _normalize_raw(os.getenv(ENV_SCIENCE_OVERRIDES))


def workflow_overrides(target: str) -> dict[str, Any]:
    raw = current_overrides()
    scoped = raw.get(target, {})
    return scoped if isinstance(scoped, dict) else {}


@contextmanager
def temporary_workflow_overrides(target: str, overrides: dict[str, Any] | None) -> Iterator[None]:
    previous = os.getenv(ENV_SCIENCE_OVERRIDES)
    if overrides:
        scoped = current_overrides()
        scoped[target] = overrides
        os.environ[ENV_SCIENCE_OVERRIDES] = json.dumps(scoped)
    try:
        yield
    finally:
        if previous is None:
            os.environ.pop(ENV_SCIENCE_OVERRIDES, None)
        else:
            os.environ[ENV_SCIENCE_OVERRIDES] = previous


def parse_int_list(value: Any, default: list[int]) -> list[int]:
    if value in (None, ""):
        return default
    if isinstance(value, list):
        return [int(item) for item in value]
    return [int(part.strip()) for part in str(value).split(",") if part.strip()]


def parse_float(value: Any, default: float) -> float:
    if value in (None, ""):
        return default
    return float(value)


def parse_int(value: Any, default: int) -> int:
    if value in (None, ""):
        return default
    return int(value)


def parse_bool(value: Any, default: bool) -> bool:
    if value in (None, ""):
        return default
    if isinstance(value, bool):
        return value
    lowered = str(value).strip().lower()
    if lowered in {"1", "true", "yes", "on"}:
        return True
    if lowered in {"0", "false", "no", "off"}:
        return False
    return default


def parse_lines(value: Any) -> list[str]:
    if value in (None, ""):
        return []
    return [line.strip() for line in str(value).splitlines() if line.strip()]


def parse_param_sets(value: Any, default: list[list[str]]) -> list[list[str]]:
    lines = parse_lines(value)
    if not lines:
        return default
    parsed: list[list[str]] = []
    for line in lines:
        parsed.append([part.strip() for part in line.split(",") if part.strip()])
    return parsed
