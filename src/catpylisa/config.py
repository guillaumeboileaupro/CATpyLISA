from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import os
from typing import Any

import yaml

DEFAULT_CONFIG_FILENAME = "config.yaml"
ENV_CONFIG_PATH = "CATPYLISA_CONFIG"
ENV_BASEDIR = "CATpyLISA_BASEDIR"
ENV_WORKDIR = "CATPYLISA_WORKDIR"


@dataclass(frozen=True)
class AppConfig:
    project_root: Path
    workdir: Path
    config_path: Path

    def as_dict(self) -> dict[str, str]:
        return {
            "project_root": str(self.project_root),
            "workdir": str(self.workdir),
            "config_path": str(self.config_path),
        }


def _default_project_root() -> Path:
    """Project root of a source checkout (``<root>/src/catpylisa/config.py``).

    Before the move to ``src/`` this was ``Path(__file__).parent.parent``,
    i.e. the same directory. For an installed package there is no project
    root, so the current working directory is used.
    """
    candidate = Path(__file__).resolve().parents[2]
    if (candidate / "pyproject.toml").is_file():
        return candidate
    return Path.cwd()


def legacy_config_file() -> Path:
    """``config.yaml`` read at import time by the scientific modules.

    Resolved like every other configuration path (``CATPYLISA_CONFIG``, then
    ``CATpyLISA_BASEDIR``, then ``<project root>/config.yaml``), so that
    ``main.py --config FILE run ...`` and the environment variables also reach
    the scientific modules. Without those variables this is the same file as
    before: ``<project root>/config.yaml``.
    """
    return resolve_config_path()


def resolve_config_path(config_path: str | os.PathLike[str] | None = None) -> Path:
    if config_path:
        return Path(config_path).expanduser().resolve()

    env_config = os.getenv(ENV_CONFIG_PATH)
    if env_config:
        return Path(env_config).expanduser().resolve()

    base_dir = os.getenv(ENV_BASEDIR)
    if base_dir:
        return Path(base_dir).expanduser().resolve() / DEFAULT_CONFIG_FILENAME

    return _default_project_root() / DEFAULT_CONFIG_FILENAME


def _normalize_config(raw: dict[str, Any], config_path: Path) -> AppConfig:
    project_root = raw.get("project_root") or str(config_path.parent)
    workdir = raw.get("workdir") or os.getenv(ENV_WORKDIR) or str(Path(project_root) / "data")

    project_root_path = Path(project_root).expanduser().resolve()
    workdir_path = Path(workdir).expanduser().resolve()

    return AppConfig(
        project_root=project_root_path,
        workdir=workdir_path,
        config_path=config_path,
    )


def load_config(
    config_path: str | os.PathLike[str] | None = None,
    *,
    create_default: bool = False,
) -> AppConfig:
    path = resolve_config_path(config_path)

    if not path.exists():
        if not create_default:
            raise FileNotFoundError(
                f"Configuration file not found at {path}. "
                "Create it with `python main.py config init` or set CATPYLISA_CONFIG."
            )
        default = AppConfig(
            project_root=_default_project_root(),
            workdir=_default_project_root() / "data",
            config_path=path,
        )
        save_config(default)
        return default

    with path.open("r", encoding="utf-8") as handle:
        raw = yaml.safe_load(handle) or {}

    if not isinstance(raw, dict):
        raise ValueError(f"Invalid configuration content in {path}: expected a mapping.")

    return _normalize_config(raw, path)


def save_config(config: AppConfig) -> None:
    config.config_path.parent.mkdir(parents=True, exist_ok=True)
    with config.config_path.open("w", encoding="utf-8") as handle:
        yaml.safe_dump(
            {
                "project_root": str(config.project_root),
                "workdir": str(config.workdir),
            },
            handle,
            sort_keys=False,
        )
