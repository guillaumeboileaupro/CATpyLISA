from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
import re


@dataclass(frozen=True)
class NotebookInfo:
    path: Path
    title: str


@dataclass(frozen=True)
class MainInfo:
    path: Path
    summary: str


@dataclass(frozen=True)
class ClassInfo:
    path: Path
    name: str


@dataclass(frozen=True)
class ScienceInventory:
    notebooks: list[NotebookInfo]
    mains: list[MainInfo]
    classes: list[ClassInfo]


def build_science_inventory(project_root: Path) -> ScienceInventory:
    roots = [project_root / "GalacticBinaries", project_root / "MassiveBinariesBlackHoles"]
    notebooks: list[NotebookInfo] = []
    mains: list[MainInfo] = []
    classes: list[ClassInfo] = []
    for root in roots:
        if not root.exists():
            continue
        notebooks.extend(_scan_notebooks(root))
        mains.extend(_scan_mains(root))
        classes.extend(_scan_classes(root))
    notebooks.sort(key=lambda item: str(item.path))
    mains.sort(key=lambda item: str(item.path))
    classes.sort(key=lambda item: (item.name.lower(), str(item.path)))
    return ScienceInventory(notebooks=notebooks, mains=mains, classes=classes)


def _scan_notebooks(root: Path) -> list[NotebookInfo]:
    found: list[NotebookInfo] = []
    for path in sorted(root.glob("*.ipynb")):
        title = path.stem
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            for cell in data.get("cells", []):
                if cell.get("cell_type") != "markdown":
                    continue
                text = "".join(cell.get("source", [])).strip()
                if text:
                    first_line = text.splitlines()[0].strip().lstrip("#").strip()
                    if first_line:
                        title = first_line
                    break
        except Exception:
            pass
        found.append(NotebookInfo(path=path, title=title))
    return found


def _scan_mains(root: Path) -> list[MainInfo]:
    found: list[MainInfo] = []
    for path in sorted(root.glob("main_*.py")):
        summary = ""
        lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
        in_docstring = False
        buffer: list[str] = []
        for line in lines[:140]:
            stripped = line.strip()
            if stripped.startswith('"""') or stripped.startswith("'''"):
                quote = stripped[:3]
                content = stripped[3:]
                if stripped.endswith(quote) and len(stripped) > 6:
                    summary = stripped[3:-3].strip()
                    break
                in_docstring = not in_docstring
                if content:
                    buffer.append(content)
                continue
            if in_docstring and stripped:
                buffer.append(stripped)
            if buffer and len(buffer) >= 3:
                break
        if not summary and buffer:
            summary = " ".join(buffer).strip()
        if not summary:
            summary = "Script scientifique principal."
        found.append(MainInfo(path=path, summary=summary[:220]))
    return found


def _scan_classes(root: Path) -> list[ClassInfo]:
    pattern = re.compile(r"^class\s+([A-Za-z_][A-Za-z0-9_]*)")
    found: list[ClassInfo] = []
    for path in sorted(root.glob("*.py")):
        if path.name.startswith("main_") or path.name.startswith("__"):
            continue
        lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
        for line in lines:
            match = pattern.match(line.strip())
            if match:
                found.append(ClassInfo(path=path, name=match.group(1)))
    return found
