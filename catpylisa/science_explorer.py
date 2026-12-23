from __future__ import annotations

import csv
from dataclasses import dataclass
import json
from pathlib import Path
import re

from .workflow_catalog import WORKFLOW_DOCS, WorkflowDoc


TEAM_TAGS = (
    "APC",
    "USA",
    "ETH",
    "AEI",
    "GEE",
    "INJ",
    "VGB",
    "IGB",
    "DGB",
    "MBHB",
)

COMPONENT_TAGS = (
    "Instrumental",
    "Input Noise",
    "Noise Model",
    "Galaxy",
    "Residual",
    "DGB",
    "VGB",
    "IGB",
    "MBHB",
    "X",
    "A",
    "E",
    "T",
)

PARAMETER_TAGS = (
    "Frequency",
    "Amplitude",
    "FrequencyDerivative",
    "EclipticLatitude",
    "EclipticLongitude",
    "Inclination",
    "InitialPhase",
    "Polarization",
    "Deltat",
    "beta",
    "lambda",
    "spin",
    "mass",
    "posterior",
    "sky",
    "overlap",
    "contour",
    "ellipse",
    "SNR",
    "Mchirp",
)

ASSIGNMENT_HINTS = (
    "param",
    "snr",
    "threshold",
    "thresh",
    "std",
    "folder",
    "team",
    "case",
    "window",
    "projection",
    "frequency",
    "amplitude",
    "delta",
    "posterior",
    "sky",
    "mass",
    "spin",
    "ellipse",
    "contour",
)

TEXT_PREVIEW_SUFFIXES = {".txt", ".py", ".md", ".rst", ".yaml", ".yml", ".json"}
TABLE_PREVIEW_SUFFIXES = {".csv", ".tsv"}
IMAGE_PREVIEW_SUFFIXES = {".png", ".jpg", ".jpeg", ".gif", ".svg"}
SUPPORTED_ASSET_SUFFIXES = TEXT_PREVIEW_SUFFIXES | TABLE_PREVIEW_SUFFIXES | IMAGE_PREVIEW_SUFFIXES | {
    ".pdf",
    ".npy",
    ".npz",
    ".h5",
    ".hdf5",
    ".ipynb",
}


@dataclass(frozen=True)
class ScientificAsset:
    path: Path
    root_label: str
    category: str
    domain: str
    workflow_targets: tuple[str, ...]
    teams: tuple[str, ...]
    parameter_tags: tuple[str, ...]
    component_tags: tuple[str, ...]


@dataclass(frozen=True)
class ScientificParameterDoc:
    workflow_target: str
    source_path: Path
    notebook_path: Path | None
    assignments: tuple[tuple[str, str], ...]
    parameter_tags: tuple[str, ...]
    notebook_notes: tuple[str, ...]


@dataclass(frozen=True)
class ScienceExplorer:
    assets: list[ScientificAsset]
    parameter_docs: dict[str, ScientificParameterDoc]


def build_science_explorer(project_root: Path, workdir: Path) -> ScienceExplorer:
    assets = _discover_assets(project_root, workdir)
    parameter_docs = _discover_parameter_docs(project_root)
    return ScienceExplorer(assets=assets, parameter_docs=parameter_docs)


def filter_assets(explorer: ScienceExplorer, filters: dict[str, str]) -> list[ScientificAsset]:
    workflow = filters.get("explore_workflow", "").strip()
    domain = filters.get("explore_domain", "").strip()
    team = filters.get("explore_team", "").strip()
    category = filters.get("explore_category", "").strip()
    parameter = filters.get("explore_parameter", "").strip()
    query = filters.get("explore_query", "").strip().lower()

    results: list[ScientificAsset] = []
    for asset in explorer.assets:
        if workflow and workflow not in asset.workflow_targets:
            continue
        if domain and domain != asset.domain:
            continue
        if team and team not in asset.teams:
            continue
        if category and category != asset.category:
            continue
        if parameter and parameter not in asset.parameter_tags:
            continue
        if query and query not in str(asset.path).lower():
            continue
        results.append(asset)
    return results


def build_filter_options(explorer: ScienceExplorer) -> dict[str, list[str]]:
    domains = sorted({asset.domain for asset in explorer.assets if asset.domain})
    workflows = sorted({target for asset in explorer.assets for target in asset.workflow_targets if target})
    teams = sorted({team for asset in explorer.assets for team in asset.teams if team})
    categories = sorted({asset.category for asset in explorer.assets if asset.category})
    parameters = sorted({tag for asset in explorer.assets for tag in asset.parameter_tags if tag})
    components = sorted({tag for asset in explorer.assets for tag in asset.component_tags if tag})
    return {
        "domains": domains,
        "workflows": workflows,
        "teams": teams,
        "categories": categories,
        "parameters": parameters,
        "components": components,
    }


def build_asset_preview(asset: ScientificAsset | None) -> dict[str, str] | None:
    if asset is None:
        return None
    path = asset.path
    suffix = path.suffix.lower()
    if suffix in IMAGE_PREVIEW_SUFFIXES:
        return {"kind": "image", "title": path.name}
    if suffix in TABLE_PREVIEW_SUFFIXES:
        table = _preview_table(path)
        if table:
            return {
                "kind": "table",
                "title": path.name,
                "headers": json.dumps(table["headers"]),
                "rows": json.dumps(table["rows"]),
            }
    if suffix == ".ipynb":
        return {"kind": "text", "title": path.name, "content": _preview_notebook(path)}
    if suffix in TEXT_PREVIEW_SUFFIXES:
        return {"kind": "text", "title": path.name, "content": _preview_text(path)}
    return {"kind": "meta", "title": path.name, "content": f"Preview unavailable for {suffix or 'this file type'}."}


def _discover_assets(project_root: Path, workdir: Path) -> list[ScientificAsset]:
    roots = [
        ("workdir-data", workdir / "DATA_error_from_posterior"),
        ("workdir-figures", workdir / "Figures"),
        ("workdir-missing-posteriors", workdir / "Missing_Posteriors"),
        ("workdir-injection", workdir / "Injection"),
        ("gb-source", project_root / "GalacticBinaries"),
        ("gb-results", project_root / "GalacticBinaries" / "results"),
        ("mbhb-source", project_root / "MassiveBinariesBlackHoles"),
    ]
    assets: list[ScientificAsset] = []
    seen: set[Path] = set()
    for root_label, root in roots:
        if not root.exists():
            continue
        for path in root.rglob("*"):
            if not path.is_file():
                continue
            if path.suffix.lower() not in SUPPORTED_ASSET_SUFFIXES:
                continue
            resolved = path.resolve()
            if resolved in seen:
                continue
            seen.add(resolved)
            assets.append(
                ScientificAsset(
                    path=resolved,
                    root_label=root_label,
                    category=_infer_category(resolved),
                    domain=_infer_domain(resolved),
                    workflow_targets=_infer_workflows(resolved),
                    teams=_infer_teams(resolved),
                    parameter_tags=_infer_parameters(resolved),
                    component_tags=_infer_components(resolved),
                )
            )
    assets.sort(key=lambda item: str(item.path).lower())
    return assets


def _infer_category(path: Path) -> str:
    lowered = str(path).lower()
    if "sky" in lowered or "aitoff" in lowered:
        return "sky-map"
    if "posterior" in lowered or "corner" in lowered or "chain" in lowered:
        return "posterior"
    if "contour" in lowered or "ellipse" in lowered:
        return "contour"
    if "overlap" in lowered or "fusion" in lowered:
        return "overlap-fusion"
    if path.suffix.lower() == ".py":
        return "source"
    if "catalog" in lowered or "data_error_from_posterior" in lowered:
        return "catalog"
    if path.suffix.lower() in IMAGE_PREVIEW_SUFFIXES:
        return "figure"
    if path.suffix.lower() == ".ipynb":
        return "notebook"
    return "scientific-data"


def _infer_domain(path: Path) -> str:
    lowered = str(path).lower()
    if "mbhb" in lowered or "massivebinariesblackholes" in lowered:
        return "Massive Black Hole Binaries"
    return "Galactic Binaries"


def _infer_workflows(path: Path) -> tuple[str, ...]:
    lowered = str(path).lower()
    matches = []
    for target, workflow in WORKFLOW_DOCS.items():
        if workflow.output_root.lower() in lowered:
            matches.append(target)
            continue
        source_stem = Path(workflow.source_file).stem.replace("main_", "")
        if source_stem and source_stem.lower() in lowered:
            matches.append(target)
            continue
        if workflow.domain == "Galactic Binaries" and "galacticbinaries/results" in lowered:
            if any(tag.lower() in lowered for tag in ("overlap", "sky", "posterior", "fusion", "convergence")):
                matches.append(target)
    return tuple(sorted(set(matches)))


def _infer_teams(path: Path) -> tuple[str, ...]:
    name = str(path).upper()
    return tuple(team for team in TEAM_TAGS if team in name)


def _infer_parameters(path: Path) -> tuple[str, ...]:
    name = str(path)
    return tuple(tag for tag in PARAMETER_TAGS if tag.lower() in name.lower())


def _infer_components(path: Path) -> tuple[str, ...]:
    name = str(path)
    tags: list[str] = []
    for tag in COMPONENT_TAGS:
        if tag.lower() in name.lower():
            tags.append(tag)
    return tuple(tags)


def _discover_parameter_docs(project_root: Path) -> dict[str, ScientificParameterDoc]:
    docs: dict[str, ScientificParameterDoc] = {}
    roots = {
        "Galactic Binaries": project_root / "GalacticBinaries",
        "Massive Black Hole Binaries": project_root / "MassiveBinariesBlackHoles",
    }
    for workflow_target, workflow in WORKFLOW_DOCS.items():
        domain_root = roots.get(workflow.domain)
        if domain_root is None:
            continue
        source_path = (project_root / workflow.source_file).resolve()
        notebook_path = _find_related_notebook(domain_root, workflow)
        assignments = tuple(_extract_assignments(source_path))
        parameter_tags = tuple(_extract_parameter_tags(source_path))
        notebook_notes = tuple(_extract_notebook_notes(notebook_path))
        docs[workflow_target] = ScientificParameterDoc(
            workflow_target=workflow_target,
            source_path=source_path,
            notebook_path=notebook_path,
            assignments=assignments,
            parameter_tags=parameter_tags,
            notebook_notes=notebook_notes,
        )
    return docs


def _find_related_notebook(domain_root: Path, workflow: WorkflowDoc) -> Path | None:
    normalized = workflow.target.replace("gb-", "").replace("mbhb-", "").replace("-", "").lower()
    candidates = sorted(domain_root.glob("*.ipynb"))
    for notebook in candidates:
        stem = notebook.stem.replace("_analysis_notebook", "").replace("_", "").lower()
        if normalized and normalized in stem:
            return notebook.resolve()
    return candidates[0].resolve() if candidates else None


def _extract_assignments(source_path: Path, limit: int = 16) -> list[tuple[str, str]]:
    if not source_path.exists():
        return []
    pattern = re.compile(r"^\s*([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)$")
    assignments: list[tuple[str, str]] = []
    for line in source_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        match = pattern.match(line)
        if not match:
            continue
        name, raw_value = match.groups()
        lowered = name.lower()
        if not any(hint in lowered for hint in ASSIGNMENT_HINTS):
            continue
        value = raw_value.split("#", 1)[0].strip()
        value = re.sub(r"\s+", " ", value)
        if len(value) > 100:
            value = value[:97] + "..."
        assignments.append((name, value))
        if len(assignments) >= limit:
            break
    return assignments


def _extract_parameter_tags(source_path: Path) -> list[str]:
    if not source_path.exists():
        return []
    text = source_path.read_text(encoding="utf-8", errors="ignore")
    return sorted({tag for tag in PARAMETER_TAGS if tag.lower() in text.lower()})


def _extract_notebook_notes(notebook_path: Path | None, limit: int = 6) -> list[str]:
    if notebook_path is None or not notebook_path.exists():
        return []
    try:
        data = json.loads(notebook_path.read_text(encoding="utf-8"))
    except Exception:
        return []
    notes: list[str] = []
    for cell in data.get("cells", []):
        if cell.get("cell_type") != "markdown":
            continue
        text = "".join(cell.get("source", [])).strip()
        if not text:
            continue
        line = text.splitlines()[0].strip().lstrip("#").strip()
        if not line:
            continue
        notes.append(line)
        if len(notes) >= limit:
            break
    return notes


def _preview_text(path: Path, max_lines: int = 24) -> str:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    snippet = lines[:max_lines]
    if len(lines) > max_lines:
        snippet.append("...")
    return "\n".join(snippet)


def _preview_notebook(path: Path, max_lines: int = 24) -> str:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return "Notebook preview unavailable."
    lines: list[str] = []
    for cell in data.get("cells", []):
        prefix = "[markdown]" if cell.get("cell_type") == "markdown" else "[code]"
        text = "".join(cell.get("source", [])).strip()
        if not text:
            continue
        lines.append(prefix)
        lines.extend(text.splitlines()[:4])
        if len(lines) >= max_lines:
            break
    if len(lines) > max_lines:
        lines = lines[:max_lines]
        lines.append("...")
    return "\n".join(lines) if lines else "Notebook is empty."


def _preview_table(path: Path, max_rows: int = 8, max_cols: int = 8) -> dict[str, list[list[str]]] | None:
    delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
    try:
        with path.open("r", encoding="utf-8", errors="ignore", newline="") as handle:
            reader = csv.reader(handle, delimiter=delimiter)
            rows = list(reader)
    except Exception:
        return None
    if not rows:
        return None
    headers = rows[0][:max_cols]
    body = [row[:max_cols] for row in rows[1 : 1 + max_rows]]
    return {"headers": headers, "rows": body}
