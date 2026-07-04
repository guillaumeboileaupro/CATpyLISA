from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .config import AppConfig


@dataclass(frozen=True)
class WorkflowPaths:
    workdir: Path
    figures_dir: Path
    posterior_data_dir: Path
    docs_dir: Path
    docs_build_dir: Path
    gb_figures_dir: Path
    mbhb_figures_dir: Path

    def as_dict(self) -> dict[str, str]:
        return {
            "workdir": str(self.workdir),
            "figures_dir": str(self.figures_dir),
            "posterior_data_dir": str(self.posterior_data_dir),
            "docs_dir": str(self.docs_dir),
            "docs_build_dir": str(self.docs_build_dir),
            "gb_figures_dir": str(self.gb_figures_dir),
            "mbhb_figures_dir": str(self.mbhb_figures_dir),
        }


def build_workflow_paths(config: AppConfig) -> WorkflowPaths:
    project_root = config.project_root
    figures_dir = config.workdir / "Figures"
    return WorkflowPaths(
        workdir=config.workdir,
        figures_dir=figures_dir,
        posterior_data_dir=config.workdir / "DATA_error_from_posterior",
        docs_dir=project_root / "docs",
        docs_build_dir=project_root / "docs" / "build" / "html",
        gb_figures_dir=figures_dir / "Vizualisation",
        mbhb_figures_dir=figures_dir / "MBHB",
    )


def workflow_summary(config: AppConfig) -> str:
    paths = build_workflow_paths(config)
    return "\n".join(
        [
            "CATpyLISA workflow",
            f"- config: {config.config_path}",
            f"- project_root: {config.project_root}",
            f"- workdir: {paths.workdir}",
            f"- posterior data: {paths.posterior_data_dir}",
            f"- figures: {paths.figures_dir}",
            f"- GB figures: {paths.gb_figures_dir}",
            f"- MBHB figures: {paths.mbhb_figures_dir}",
            f"- docs source: {paths.docs_dir}",
            f"- docs html: {paths.docs_build_dir}",
        ]
    )
