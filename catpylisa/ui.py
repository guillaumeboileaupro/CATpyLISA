from __future__ import annotations

import argparse
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import dataclass
from html import escape
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from io import StringIO
import json
from mimetypes import guess_type
from pathlib import Path
import shutil
from typing import Any
from urllib.parse import parse_qs, quote, unquote, urlparse

from .config import AppConfig, load_config, resolve_config_path, save_config
from .science_explorer import build_asset_preview, build_filter_options, build_science_explorer, filter_assets
from .science_inventory import build_science_inventory
from .workflow import workflow_summary
from .workflow_catalog import WORKFLOW_DOCS, WorkflowDoc

_SCIENCE_INVENTORY_CACHE: dict[Path, Any] = {}
_SCIENCE_EXPLORER_CACHE: dict[tuple[Path, Path], Any] = {}


@dataclass(frozen=True)
class UiExecutionResult:
    title: str
    output: str
    success: bool


@dataclass(frozen=True)
class SubmissionTemplate:
    key: str
    label: str
    domain: str
    description: str
    required_entries: list[tuple[str, str]]
    noise_entries: list[tuple[str, str]] | None = None


SUBMISSION_TEMPLATES: dict[str, SubmissionTemplate] = {
    "gb-eth-yaml-chain": SubmissionTemplate(
        key="gb-eth-yaml-chain",
        label="GB ETH YAML + Chain",
        domain="Galactic Binaries",
        description="ETH galactic-binary submission with one YAML catalog and one Chain directory of posterior CSV files.",
        required_entries=[
            ("catalog_yaml", "Catalog YAML file"),
            ("chain_dir", "Chain directory"),
        ],
        noise_entries=[
            ("noise_csv", "ETH_sangria_noise.csv file"),
        ],
    ),
    "gb-apc-new-h5": SubmissionTemplate(
        key="gb-apc-new-h5",
        label="GB APC new HDF5",
        domain="Galactic Binaries",
        description="APC-L2IT galactic-binary submission stored as catalog_gb.h5.",
        required_entries=[
            ("catalog_h5", "catalog_gb.h5 file"),
        ],
        noise_entries=[
            ("noise_pars", "noise_pars.npy file"),
        ],
    ),
    "gb-gee-h5-gbdir": SubmissionTemplate(
        key="gb-gee-h5-gbdir",
        label="GB Gee-moo HDF5 + GB directory",
        domain="Galactic Binaries",
        description="Gee-moo galactic-binary submission with catalog.h5 and a GB directory containing per-source HDF5 files.",
        required_entries=[
            ("catalog_h5", "catalog.h5 file"),
            ("posterior_dir", "GB directory"),
        ],
        noise_entries=[
            ("noise_csv", "APC_L2IT_sangria-noise.csv file"),
        ],
    ),
    "gb-usa-ucb-vgb": SubmissionTemplate(
        key="gb-usa-ucb-vgb",
        label="GB USA UCB/VGB HDF5",
        domain="Galactic Binaries",
        description="MSFC-Montana galactic-binary submission with UCB.h5 and VGB.h5.",
        required_entries=[
            ("ucb_h5", "UCB.h5 file"),
            ("vgb_h5", "VGB.h5 file"),
        ],
        noise_entries=[
            ("noise_psd", "psd.dat file"),
        ],
    ),
    "gb-erebor-h5": SubmissionTemplate(
        key="gb-erebor-h5",
        label="GB Erebor HDF5 submission",
        domain="Galactic Binaries",
        description="Erebor galactic-binary submission HDF5 package used by GBEval.",
        required_entries=[
            ("submission_h5", "Submission HDF5 file"),
        ],
        noise_entries=[
            ("noise_psd_h5", "Erebor PSD HDF5 file"),
        ],
    ),
    "mbhb-catalog-csv": SubmissionTemplate(
        key="mbhb-catalog-csv",
        label="MBHB catalog CSV",
        domain="Massive Black Hole Binaries",
        description="Processed MBHB catalog saved as TEAM_MBHB.csv.",
        required_entries=[
            ("catalog_csv", "Catalog CSV file"),
        ],
    ),
    "mbhb-injection-csv": SubmissionTemplate(
        key="mbhb-injection-csv",
        label="MBHB injection CSV",
        domain="Massive Black Hole Binaries",
        description="Injection catalog CSV matching MBHBCatalogHandler INJ_MBHB.csv.",
        required_entries=[
            ("catalog_csv", "INJ_MBHB.csv file"),
        ],
    ),
}


def _checked(value: bool) -> str:
    return "checked" if value else ""


def _selected(value: str, expected: str) -> str:
    return "selected" if value == expected else ""


def _namespace(**kwargs: Any) -> argparse.Namespace:
    return argparse.Namespace(**kwargs)


def _get_cached_science_inventory(project_root: Path):
    project_root = project_root.resolve()
    cached = _SCIENCE_INVENTORY_CACHE.get(project_root)
    if cached is None:
        cached = build_science_inventory(project_root)
        _SCIENCE_INVENTORY_CACHE[project_root] = cached
    return cached


def _get_cached_science_explorer(project_root: Path, workdir: Path):
    cache_key = (project_root.resolve(), workdir.resolve())
    cached = _SCIENCE_EXPLORER_CACHE.get(cache_key)
    if cached is None:
        cached = build_science_explorer(*cache_key)
        _SCIENCE_EXPLORER_CACHE[cache_key] = cached
    return cached


def _capture_cli_call(func: Any, args: argparse.Namespace) -> UiExecutionResult:
    stdout = StringIO()
    stderr = StringIO()
    try:
        with redirect_stdout(stdout), redirect_stderr(stderr):
            exit_code = func(args)
        payload = (stdout.getvalue() + stderr.getvalue()).strip() or "Command completed without output."
        return UiExecutionResult(title="Success", output=payload, success=exit_code == 0)
    except SystemExit as exc:
        payload = (stdout.getvalue() + stderr.getvalue()).strip()
        message = str(exc).strip()
        if message:
            payload = f"{payload}\n{message}".strip()
        if not payload:
            payload = "Command failed."
        return UiExecutionResult(title="Error", output=payload, success=False)
    except Exception as exc:  # pragma: no cover - defensive path
        payload = (stdout.getvalue() + stderr.getvalue()).strip()
        if payload:
            payload = f"{payload}\n{exc}"
        else:
            payload = str(exc)
        return UiExecutionResult(title="Error", output=payload, success=False)


def _build_config_from_form(form: dict[str, str], default_config_path: str | None) -> AppConfig:
    config_path = resolve_config_path(form.get("config_path") or default_config_path)
    project_root = Path(form.get("project_root") or Path.cwd()).expanduser().resolve()
    workdir = Path(form.get("workdir") or (project_root / "data")).expanduser().resolve()
    return AppConfig(project_root=project_root, workdir=workdir, config_path=config_path)


def _load_state(config_path: str | None) -> AppConfig:
    try:
        return load_config(config_path)
    except FileNotFoundError:
        resolved = resolve_config_path(config_path)
        project_root = resolved.parent if resolved.name == "config.yaml" else Path.cwd().resolve()
        return AppConfig(project_root=project_root, workdir=project_root / "data", config_path=resolved)


def execute_ui_action(form: dict[str, str], default_config_path: str | None = None) -> tuple[AppConfig, UiExecutionResult | None]:
    from .cli import cmd_doctor, cmd_run, cmd_workflow

    action = form.get("action", "load")

    if action == "load":
        return _load_state(form.get("config_path") or default_config_path), None

    if action == "save-config":
        config = _build_config_from_form(form, default_config_path)
        save_config(config)
        result = UiExecutionResult(
            title="Configuration saved",
            output=f"Configuration written to {config.config_path}\n\n{workflow_summary(config)}",
            success=True,
        )
        return config, result

    config = _build_config_from_form(form, default_config_path)
    save_config(config)

    if action == "show-workflow":
        result = _capture_cli_call(cmd_workflow, _namespace(config=str(config.config_path), ensure_dirs=False))
        return config, result

    if action == "doctor":
        target = form.get("doctor_target") or None
        result = _capture_cli_call(
            cmd_doctor,
            _namespace(
                config=str(config.config_path),
                target=target,
                fix=form.get("fix_missing_dirs") == "on",
                explain=None,
            ),
        )
        return config, result

    if action == "run":
        target = form.get("run_target", "").strip()
        workflow = WORKFLOW_DOCS.get(target)
        overrides = _collect_scientific_overrides(workflow, form)
        result = _capture_cli_call(
            cmd_run,
            _namespace(
                config=str(config.config_path),
                list=False,
                target=target,
                dry_run=form.get("dry_run") == "on",
                preflight_only=form.get("preflight_only") == "on",
                skip_preflight=form.get("skip_preflight") == "on",
                overrides=overrides,
            ),
        )
        return config, result

    if action == "explore":
        config = _build_config_from_form(form, default_config_path)
        return config, None

    if action == "deposit-submission":
        config = _build_config_from_form(form, default_config_path)
        save_config(config)
        return config, _deposit_submission(form, config)

    return config, UiExecutionResult(title="Error", output=f"Unknown action: {action}", success=False)


def _collect_scientific_overrides(workflow: WorkflowDoc | None, form: dict[str, str]) -> dict[str, str] | None:
    if workflow is None:
        return None
    overrides: dict[str, str] = {}
    for key, value in form.items():
        if not key.startswith("science__"):
            continue
        cleaned = value.strip()
        if cleaned:
            overrides[key.replace("science__", "", 1)] = cleaned
    for index in range(1, 5):
        extra_name = form.get(f"science_extra_name_{index}", "").strip()
        extra_value = form.get(f"science_extra_value_{index}", "").strip()
        if extra_name and extra_value:
            overrides[extra_name] = extra_value
    return overrides or None


def _deposit_submission(form: dict[str, str], config: AppConfig) -> UiExecutionResult:
    template_key = form.get("submission_template", "").strip()
    template = SUBMISSION_TEMPLATES.get(template_key)
    if template is None:
        return UiExecutionResult(title="Submission deposit error", output="Choose a valid submission template.", success=False)

    team_code = form.get("submission_team", "").strip()
    submission_name = form.get("submission_name", "").strip()
    noise_mode = form.get("submission_noise_mode", "sangria").strip() or "sangria"
    if not team_code or not submission_name:
        return UiExecutionResult(
            title="Submission deposit error",
            output="Both team code and submission name are required.",
            success=False,
        )

    staged_entries: list[tuple[str, Path]] = []
    missing: list[str] = []
    required_entries = list(template.required_entries)
    if noise_mode == "submitted" and template.noise_entries:
        required_entries.extend(template.noise_entries)
    for entry_key, label in required_entries:
        raw_path = form.get(f"submission__{entry_key}", "").strip()
        if not raw_path:
            missing.append(f"- {label}: missing path")
            continue
        candidate = Path(raw_path).expanduser().resolve()
        if not candidate.exists():
            missing.append(f"- {label}: {candidate} does not exist")
            continue
        staged_entries.append((entry_key, candidate))

    if missing:
        return UiExecutionResult(
            title="Submission deposit error",
            output="Submission deposit aborted.\n" + "\n".join(missing),
            success=False,
        )

    safe_name = "".join(ch if ch.isalnum() or ch in {"-", "_"} else "_" for ch in submission_name).strip("_") or "submission"
    team_safe = "".join(ch if ch.isalnum() or ch in {"-", "_"} else "_" for ch in team_code).strip("_") or "team"
    deposit_root = config.workdir / "submission_deposits" / template.domain.replace(" ", "_").lower() / team_safe / safe_name
    files_root = deposit_root / "files"
    files_root.mkdir(parents=True, exist_ok=True)

    manifest: dict[str, Any] = {
        "template": template.key,
        "template_label": template.label,
        "domain": template.domain,
        "team_code": team_code,
        "submission_name": submission_name,
        "noise_mode": noise_mode,
        "files": [],
        "notes": form.get("submission_notes", "").strip(),
    }

    copied_lines = []
    for entry_key, source in staged_entries:
        destination = files_root / source.name
        if source.is_dir():
            if destination.exists():
                shutil.rmtree(destination)
            shutil.copytree(source, destination)
            kind = "directory"
        else:
            shutil.copy2(source, destination)
            kind = "file"
        manifest["files"].append(
            {
                "entry": entry_key,
                "source": str(source),
                "staged_path": str(destination),
                "kind": kind,
            }
        )
        copied_lines.append(f"- {entry_key}: {destination}")

    manifest_path = deposit_root / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8")

    return UiExecutionResult(
        title="Submission deposited",
        output=(
            f"Submission deposit created at {deposit_root}\n"
            f"Template: {template.label}\n"
            f"Team: {team_code}\n"
            f"Submission: {submission_name}\n"
            f"Manifest: {manifest_path}\n\n"
            "Staged entries:\n"
            + "\n".join(copied_lines)
        ),
        success=True,
    )


def render_ui_page(
    config: AppConfig,
    result: UiExecutionResult | None,
    form: dict[str, str],
    *,
    host: str,
    port: int,
) -> str:
    from .cli import DOCTOR_TARGETS, LEGACY_SCRIPTS, RUN_ALIASES

    current_page = _current_page(form)
    run_target = form.get("run_target", "gb-fusion")
    workflow = WORKFLOW_DOCS.get(run_target)
    doctor_target = form.get("doctor_target", "")
    config_path = form.get("config_path", str(config.config_path))
    project_root = form.get("project_root", str(config.project_root))
    workdir = form.get("workdir", str(config.workdir))
    status_class = "success" if result and result.success else "error"
    result_block = ""
    if result:
        result_block = f"""
        <section class="panel result {status_class}">
          <div class="panel-head">
            <h2>{escape(result.title)}</h2>
            <span class="badge">{'OK' if result.success else 'ERROR'}</span>
          </div>
          <pre>{escape(result.output)}</pre>
        </section>
        """

    run_options = []
    for target in sorted([*LEGACY_SCRIPTS, *RUN_ALIASES]):
        run_options.append(
            f'<option value="{escape(target)}" {_selected(run_target, target)}>{escape(target)}</option>'
        )

    doctor_options = ['<option value="" {}>all workflows</option>'.format(_selected(doctor_target, ""))]
    for target in sorted(DOCTOR_TARGETS):
        doctor_options.append(
            f'<option value="{escape(target)}" {_selected(doctor_target, target)}>{escape(target)}</option>'
        )

    scientific_fields_html = _render_scientific_fields(workflow, form)
    workflow_doc_html = _render_workflow_doc(workflow)
    global_workflow_html = _render_global_workflow_panel(config, run_target)
    nav_html = _render_page_nav(current_page)
    launch_panel_html = _render_launch_panel(
        config=config,
        form=form,
        host=host,
        port=port,
        run_options=run_options,
        doctor_options=doctor_options,
        scientific_fields_html=scientific_fields_html,
        current_page=current_page,
    )
    deposit_panel_html = _render_submission_deposit_panel(config, form)
    run_context_html = f"""
    <section class="triptych">
      {workflow_doc_html}
      <section class="panel">
        <div class="panel-head">
          <h2>Next step</h2>
          <span class="badge">after run</span>
        </div>
        <div class="doc-callout">Open the <strong>Scientific data explorer</strong> to inspect images, tables, and text outputs. Open <strong>Scientific parameter guide</strong> in Workflow docs when you need more context.</div>
        <div class="top-nav">
          <a href="/?page=explore&run_target={escape(run_target)}">Scientific data explorer</a>
          <a href="/?page=docs&run_target={escape(run_target)}">Scientific parameter guide</a>
        </div>
      </section>
    </section>
    """
    coverage_html = ""
    docs_workflow_summary_html = ""
    if current_page == "docs":
        inventory = _get_cached_science_inventory(config.project_root)
        coverage_html = _render_science_inventory_panel(inventory)
        docs_workflow_summary_html = f"""
      <section class="panel">
        <div class="panel-head">
          <h2>What this workflow needs</h2>
          <span class="badge">inputs</span>
        </div>
        <div class="doc-callout">
          Read this panel before running the code. It tells you what the workflow uses and where it writes its outputs.
        </div>
        <pre>{escape(workflow_summary(config))}</pre>
      </section>
        """
    docs_panel_html = f"""
    {global_workflow_html}
    <section class="triptych">
      {workflow_doc_html}
      {docs_workflow_summary_html}
    </section>
    {coverage_html}
    """
    explore_panel_html = ""
    if current_page == "explore":
        explorer = _get_cached_science_explorer(config.project_root, config.workdir)
        products_html = _render_products_panel(config, workflow)
        explorer_html = _render_science_explorer_panel(config, workflow, explorer, form)
        explore_panel_html = f"{products_html}{explorer_html}"
    return f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
          <title>CATpyLISA User Interface</title>
  <style>
    :root {{
      --bg: #f4f7fb;
      --surface: rgba(255,255,255,0.92);
      --surface-strong: #ffffff;
      --text: #0f172a;
      --muted: #475569;
      --border: rgba(15,23,42,0.12);
      --accent: #1d4ed8;
      --accent-2: #7c3aed;
      --danger: #dc2626;
      --success: #15803d;
      --component-instrumental: #111827;
      --component-dgb: #15803d;
      --component-vgb: #2563eb;
      --component-igb: #dc2626;
      --component-mbhb: #7c3aed;
      --component-noise: #b45309;
      --shadow: 0 24px 60px rgba(15,23,42,0.12);
      --radius: 24px;
    }}
    * {{ box-sizing: border-box; }}
    body {{
      margin: 0;
      font-family: "Avenir Next", "Segoe UI", "Helvetica Neue", sans-serif;
      color: var(--text);
      background:
        radial-gradient(circle at top left, rgba(37,99,235,0.12), transparent 22%),
        radial-gradient(circle at right top, rgba(124,58,237,0.10), transparent 20%),
        radial-gradient(circle at 80% 20%, rgba(21,128,61,0.08), transparent 18%),
        linear-gradient(180deg, #f8fbff 0%, var(--bg) 100%);
    }}
    .page {{
      width: min(1280px, calc(100vw - 32px));
      margin: 24px auto 40px;
      display: grid;
      gap: 22px;
    }}
    .hero {{
      padding: 36px;
      border-radius: 32px;
      color: white;
      background:
        radial-gradient(circle at 18% 22%, rgba(255,255,255,0.18), transparent 24%),
        linear-gradient(135deg, var(--component-instrumental) 0%, var(--component-vgb) 42%, var(--component-mbhb) 70%, var(--component-dgb) 100%);
      box-shadow: var(--shadow);
    }}
    .hero h1 {{
      margin: 14px 0 10px;
      font-family: "Georgia", serif;
      font-size: clamp(2.1rem, 5vw, 4rem);
      line-height: 1.02;
    }}
    .hero p {{
      max-width: 820px;
      margin: 0;
      color: rgba(255,255,255,0.90);
      line-height: 1.7;
      font-size: 1.04rem;
    }}
    .kicker {{
      display: inline-block;
      padding: 7px 12px;
      border-radius: 999px;
      background: rgba(255,255,255,0.14);
      font-size: 0.78rem;
      font-weight: 700;
      letter-spacing: 0.08em;
      text-transform: uppercase;
    }}
    .grid {{
      display: grid;
      grid-template-columns: 1.1fr 0.9fr;
      gap: 22px;
    }}
    .triptych {{
      display: grid;
      grid-template-columns: 1.15fr 0.85fr;
      gap: 22px;
    }}
    .panel {{
      padding: 24px;
      border: 1px solid var(--border);
      border-radius: var(--radius);
      background: var(--surface);
      box-shadow: var(--shadow);
      backdrop-filter: blur(10px);
    }}
    .panel-head {{
      display: flex;
      align-items: center;
      justify-content: space-between;
      gap: 12px;
      margin-bottom: 16px;
    }}
    .panel h2 {{
      margin: 0;
      font-size: 1.2rem;
      font-family: "Georgia", serif;
    }}
    .field-grid {{
      display: grid;
      grid-template-columns: repeat(2, minmax(0, 1fr));
      gap: 16px;
    }}
    .field {{
      display: grid;
      gap: 8px;
    }}
    .field.full {{
      grid-column: 1 / -1;
    }}
    label {{
      font-size: 0.9rem;
      font-weight: 700;
      color: var(--muted);
    }}
    input[type="text"], select {{
      width: 100%;
      min-height: 48px;
      padding: 12px 14px;
      border-radius: 14px;
      border: 1px solid rgba(22,32,51,0.14);
      background: rgba(255,255,255,0.95);
      color: var(--text);
      font: inherit;
    }}
    select[multiple] {{
      min-height: 156px;
      padding: 10px;
    }}
    .actions {{
      display: flex;
      flex-wrap: wrap;
      gap: 12px;
      margin-top: 18px;
    }}
    button {{
      min-height: 46px;
      padding: 0 16px;
      border: 0;
      border-radius: 14px;
      background: var(--text);
      color: white;
      cursor: pointer;
      font: inherit;
      font-weight: 700;
    }}
    button.secondary {{ background: var(--accent); }}
    button.ghost {{
      background: rgba(22,32,51,0.08);
      color: var(--text);
    }}
    .checks {{
      display: flex;
      flex-wrap: wrap;
      gap: 18px;
      margin-top: 14px;
    }}
    .checks label {{
      display: inline-flex;
      align-items: center;
      gap: 8px;
      font-weight: 600;
      color: var(--text);
    }}
    .meta {{
      display: grid;
      gap: 12px;
      color: var(--muted);
      line-height: 1.7;
    }}
    .meta code, pre {{
      font-family: "Consolas", "SFMono-Regular", monospace;
    }}
    pre {{
      margin: 0;
      padding: 16px;
      overflow: auto;
      border-radius: 18px;
      background: #111827;
      color: #e5edf8;
      line-height: 1.55;
      white-space: pre-wrap;
    }}
    .result.success {{
      border-color: rgba(15,118,110,0.22);
    }}
    .result.error {{
      border-color: rgba(185,28,28,0.22);
    }}
    .badge {{
      padding: 6px 10px;
      border-radius: 999px;
      background: rgba(22,32,51,0.08);
      font-size: 0.78rem;
      font-weight: 800;
      letter-spacing: 0.06em;
    }}
    .quick-links {{
      display: grid;
      grid-template-columns: repeat(3, minmax(0, 1fr));
      gap: 12px;
    }}
    .quick-links a {{
      display: inline-flex;
      align-items: center;
      justify-content: center;
      min-height: 50px;
      border-radius: 14px;
      background: rgba(22,32,51,0.08);
      color: var(--text);
      text-decoration: none;
      font-weight: 700;
    }}
    .top-nav {{
      display: flex;
      flex-wrap: wrap;
      gap: 12px;
    }}
    .top-nav a {{
      display: inline-flex;
      align-items: center;
      justify-content: center;
      min-height: 46px;
      padding: 0 16px;
      border-radius: 14px;
      background: rgba(22,32,51,0.08);
      color: var(--text);
      text-decoration: none;
      font-weight: 700;
    }}
    .top-nav a.active {{
      background: var(--text);
      color: white;
    }}
    .simple-steps {{
      display: grid;
      grid-template-columns: repeat(3, minmax(0, 1fr));
      gap: 12px;
      margin-top: 16px;
    }}
    .simple-step {{
      padding: 14px 16px;
      border-radius: 18px;
      background: rgba(255,255,255,0.18);
      border: 1px solid rgba(255,255,255,0.16);
    }}
    .simple-step strong {{
      display: block;
      margin-bottom: 6px;
    }}
    .science-fields {{
      display: grid;
      gap: 14px;
      margin-top: 20px;
      padding-top: 20px;
      border-top: 1px solid rgba(22,32,51,0.10);
    }}
    .science-groups {{
      display: grid;
      gap: 16px;
    }}
    .science-group {{
      padding: 16px;
      border-radius: 18px;
      background: rgba(255,255,255,0.72);
      border: 1px solid rgba(74,44,33,0.10);
    }}
    .science-group h3 {{
      margin: 0 0 12px;
      font-size: 0.95rem;
      color: var(--text);
    }}
    textarea {{
      width: 100%;
      min-height: 110px;
      padding: 12px 14px;
      border-radius: 14px;
      border: 1px solid rgba(22,32,51,0.14);
      background: rgba(255,255,255,0.95);
      color: var(--text);
      font: inherit;
      resize: vertical;
    }}
    .field-help {{
      color: var(--muted);
      font-size: 0.88rem;
      line-height: 1.55;
    }}
    ul.doc-list {{
      margin: 0;
      padding-left: 18px;
      color: var(--muted);
      line-height: 1.7;
    }}
    th, td {{
      padding: 10px 12px;
      border-bottom: 1px solid rgba(22,32,51,0.10);
      text-align: left;
      vertical-align: top;
    }}
    th {{
      color: var(--muted);
      font-size: 0.85rem;
      text-transform: uppercase;
      letter-spacing: 0.04em;
    }}
    .doc-callout {{
      margin-top: 14px;
      padding: 14px 16px;
      border-radius: 16px;
      background: rgba(15,118,110,0.08);
      color: var(--text);
    }}
    @media (max-width: 980px) {{
      .grid {{ grid-template-columns: 1fr; }}
      .triptych {{ grid-template-columns: 1fr; }}
      .field-grid {{ grid-template-columns: 1fr; }}
      .quick-links {{ grid-template-columns: 1fr; }}
      .explorer-shell {{ grid-template-columns: 1fr; }}
      .simple-steps {{ grid-template-columns: 1fr; }}
    }}
    .result-grid {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(220px, 1fr));
      gap: 14px;
      margin-top: 18px;
    }}
    .result-card {{
      padding: 16px;
      border-radius: 18px;
      border: 1px solid rgba(74,44,33,0.12);
      background: rgba(255,255,255,0.78);
    }}
    .result-card p {{
      margin: 0 0 10px;
      color: var(--muted);
      line-height: 1.5;
    }}
    .result-card button {{
      width: 100%;
    }}
    .tag-row {{
      display: flex;
      flex-wrap: wrap;
      gap: 8px;
      margin-top: 10px;
    }}
    .tag {{
      padding: 6px 10px;
      border-radius: 999px;
      background: rgba(37,99,235,0.10);
      color: var(--text);
      font-size: 0.78rem;
      font-weight: 700;
    }}
    .explorer-shell {{
      display: grid;
      grid-template-columns: 0.95fr 1.05fr;
      gap: 18px;
      align-items: start;
    }}
    .explorer-list {{
      display: grid;
      gap: 12px;
      max-height: 920px;
      overflow: auto;
      padding-right: 4px;
    }}
    .explorer-card {{
      padding: 14px;
      border-radius: 18px;
      border: 1px solid rgba(74,44,33,0.10);
      background: rgba(255,255,255,0.78);
      cursor: pointer;
    }}
    .explorer-card.active {{
      border-color: rgba(37,99,235,0.42);
      box-shadow: 0 10px 24px rgba(37,99,235,0.14);
    }}
    .explorer-card img {{
      width: 100%;
      max-height: 180px;
      object-fit: cover;
      border-radius: 14px;
      margin-top: 10px;
      border: 1px solid rgba(74,44,33,0.10);
    }}
    .preview-pane {{
      display: grid;
      gap: 14px;
    }}
    .preview-pane img {{
      width: 100%;
      border-radius: 18px;
      border: 1px solid rgba(74,44,33,0.10);
    }}
  </style>
</head>
<body>
  <main class="page">
    <section class="hero">
      <div class="kicker">CATpyLISA User Interface</div>
      <h1>Run the science code without getting lost.</h1>
      <p>
        The interface is split into clear pages: workflows, run, explore, docs, and submission deposit.
      </p>
      <div class="simple-steps">
        <div class="simple-step"><strong>1. Choose</strong>Select a workflow to run, or open the submission deposit page.</div>
        <div class="simple-step"><strong>2. Edit</strong>Change the scientific parameters you want to use for the calculation.</div>
        <div class="simple-step"><strong>3. Run, inspect, or deposit</strong>Launch workflows, inspect outputs, or stage a real local submission deposit.</div>
      </div>
    </section>

    {nav_html}

    {launch_panel_html if current_page == "run" else ""}
    {run_context_html if current_page == "run" else ""}
    {global_workflow_html if current_page == "workflows" else ""}
    {docs_panel_html if current_page == "docs" else ""}
    {explore_panel_html if current_page == "explore" else ""}
    {deposit_panel_html if current_page == "submission" else ""}

    {result_block}
  </main>
  <script>
    (() => {{
      const runTarget = document.getElementById("run_target");
      const executionForm = document.getElementById("execution-form");
      document.querySelectorAll(".focus-workflow-button").forEach((button) => {{
        button.addEventListener("click", () => {{
          if (runTarget) {{
            runTarget.value = button.dataset.workflow || "";
            runTarget.dispatchEvent(new Event("change", {{ bubbles: true }}));
          }}
          if (executionForm) {{
            executionForm.scrollIntoView({{ behavior: "smooth", block: "start" }});
          }}
        }});
      }});
    }})();
  </script>
</body>
</html>
"""


def start_ui_server(host: str, port: int, config_path: str | None = None) -> ThreadingHTTPServer:
    class Handler(BaseHTTPRequestHandler):
        def _send_html(self, html: str, status: int = 200) -> None:
            payload = html.encode("utf-8")
            self.send_response(status)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            try:
                self.wfile.write(payload)
            except (BrokenPipeError, ConnectionResetError):
                return

        def _send_bytes(self, payload: bytes, content_type: str, status: int = 200) -> None:
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(payload)))
            self.end_headers()
            try:
                self.wfile.write(payload)
            except (BrokenPipeError, ConnectionResetError):
                return

        def do_GET(self) -> None:  # noqa: N802
            parsed = urlparse(self.path)
            if parsed.path == "/files":
                params = parse_qs(parsed.query)
                requested = params.get("path", [""])[-1]
                return self._serve_file(unquote(requested))
            query_form = {key: values[-1] for key, values in parse_qs(parsed.query, keep_blank_values=True).items()}
            load_form = {"action": "load", "config_path": config_path or "", **query_form}
            config, result = execute_ui_action(load_form, config_path)
            html = render_ui_page(config, result, query_form, host=host, port=port)
            self._send_html(html)

        def do_POST(self) -> None:  # noqa: N802
            length = int(self.headers.get("Content-Length", "0"))
            raw = self.rfile.read(length).decode("utf-8")
            parsed = {key: values[-1] for key, values in parse_qs(raw, keep_blank_values=True).items()}
            config, result = execute_ui_action(parsed, config_path)
            html = render_ui_page(config, result, parsed, host=host, port=port)
            self._send_html(html)

        def log_message(self, format: str, *args: Any) -> None:  # noqa: A003
            return

        def _serve_file(self, requested_path: str) -> None:
            if not requested_path:
                self._send_html("<h1>Missing path</h1>", status=400)
                return
            target = Path(requested_path).expanduser().resolve()
            config = _load_state(config_path)
            allowed_roots = [config.project_root.resolve(), config.workdir.resolve()]
            if not any(_is_relative_to(target, root) for root in allowed_roots):
                self._send_html("<h1>Access denied</h1>", status=403)
                return
            if not target.exists() or not target.is_file():
                self._send_html("<h1>File not found</h1>", status=404)
                return
            payload = target.read_bytes()
            content_type = guess_type(str(target))[0] or "application/octet-stream"
            self._send_bytes(payload, content_type)

    return ThreadingHTTPServer((host, port), Handler)


def _current_page(form: dict[str, str]) -> str:
    page = form.get("page", "run").strip().lower()
    return page if page in {"workflows", "run", "explore", "docs", "submission"} else "run"


def _render_page_nav(current_page: str) -> str:
    items = [
        ("workflows", "Workflow map"),
        ("run", "Run workflow"),
        ("explore", "Explore data"),
        ("docs", "Workflow docs"),
        ("submission", "Submission deposit"),
    ]
    links = []
    for key, label in items:
        css = "active" if key == current_page else ""
        links.append(f'<a class="{css}" href="/?page={escape(key)}">{escape(label)}</a>')
    return f"""
    <section class="panel">
      <div class="panel-head">
        <h2>Navigation</h2>
        <span class="badge">{escape(current_page)}</span>
      </div>
      <div class="top-nav">
        {''.join(links)}
      </div>
    </section>
    """


def _render_launch_panel(
    *,
    config: AppConfig,
    form: dict[str, str],
    host: str,
    port: int,
    run_options: list[str],
    doctor_options: list[str],
    scientific_fields_html: str,
    current_page: str,
) -> str:
    config_path = form.get("config_path", str(config.config_path))
    project_root = form.get("project_root", str(config.project_root))
    workdir = form.get("workdir", str(config.workdir))
    run_target = form.get("run_target", "gb-fusion")
    title = "Launch scientific workflow"
    helper = "Choose one workflow, edit its scientific parameters, then click Run workflow."
    return f"""
    <section>
      <form method="post" class="panel" id="execution-form">
        <input type="hidden" name="page" value="{escape(current_page)}">
        <div class="panel-head">
          <h2>{escape(title)}</h2>
          <span class="badge">{escape(host)}:{port}</span>
        </div>

        <div class="field-grid">
          <div class="field full">
            <label for="config_path">Configuration file</label>
            <input id="config_path" type="text" name="config_path" value="{escape(config_path)}">
          </div>
          <div class="field full">
            <label for="project_root">Project folder</label>
            <input id="project_root" type="text" name="project_root" value="{escape(project_root)}">
          </div>
          <div class="field full">
            <label for="workdir">Data folder</label>
            <input id="workdir" type="text" name="workdir" value="{escape(workdir)}">
          </div>
          <div class="field">
            <label for="run_target">Workflow</label>
            <select id="run_target" name="run_target">
              {''.join(run_options)}
            </select>
          </div>
          <div class="field">
            <label for="doctor_target">Doctor check</label>
            <select id="doctor_target" name="doctor_target">
              {''.join(doctor_options)}
            </select>
          </div>
        </div>

        <div class="checks">
          <label><input type="checkbox" name="dry_run" {_checked(form.get("dry_run") == "on")}> dry-run</label>
          <label><input type="checkbox" name="preflight_only" {_checked(form.get("preflight_only") == "on")}> preflight only</label>
          <label><input type="checkbox" name="skip_preflight" {_checked(form.get("skip_preflight") == "on")}> skip preflight</label>
          <label><input type="checkbox" name="fix_missing_dirs" {_checked(form.get("fix_missing_dirs") == "on")}> doctor --fix</label>
        </div>
        <div class="doc-callout">{escape(helper)}</div>

        <div class="actions">
          <button type="submit" name="action" value="run">Run workflow</button>
          <button class="ghost" type="submit" name="action" value="doctor">Run doctor</button>
          <button class="ghost" type="submit" name="action" value="show-workflow">Show workflow</button>
          <button class="secondary" type="submit" name="action" value="save-config">Save config</button>
        </div>

        {scientific_fields_html}
      </form>
    </section>
    """


def _render_submission_deposit_panel(config: AppConfig, form: dict[str, str]) -> str:
    template_key = form.get("submission_template", "gb-eth-yaml-chain")
    template = SUBMISSION_TEMPLATES.get(template_key) or next(iter(SUBMISSION_TEMPLATES.values()))
    config_path = form.get("config_path", str(config.config_path))
    project_root = form.get("project_root", str(config.project_root))
    workdir = form.get("workdir", str(config.workdir))
    team_code = form.get("submission_team", "")
    submission_name = form.get("submission_name", "")
    noise_mode = form.get("submission_noise_mode", "sangria")
    submission_notes = form.get("submission_notes", "")

    template_options = []
    for key, item in SUBMISSION_TEMPLATES.items():
        template_options.append(
            f'<option value="{escape(key)}" {_selected(template_key, key)}>{escape(item.domain)} · {escape(item.label)}</option>'
        )

    required_fields = []
    for entry_key, label in template.required_entries:
        value = form.get(f"submission__{entry_key}", "")
        required_fields.append(
            f"""
            <div class="field full">
              <label for="submission__{entry_key}">{escape(label)}</label>
              <input id="submission__{entry_key}" type="text" name="submission__{entry_key}" value="{escape(value)}">
              <div class="field-help">Absolute or project-relative path accepted. Files and directories are copied into the local deposit.</div>
            </div>
            """
        )

    noise_fields = []
    if template.noise_entries:
        for entry_key, label in template.noise_entries:
            value = form.get(f"submission__{entry_key}", "")
            noise_fields.append(
                f"""
                <div class="field full">
                  <label for="submission__{entry_key}">{escape(label)}</label>
                  <input id="submission__{entry_key}" type="text" name="submission__{entry_key}" value="{escape(value)}">
                  <div class="field-help">Used when the deposit should include the team-submitted noise support file instead of relying only on the default Sangria analytic noise.</div>
                </div>
                """
            )

    expected_list = "".join(
        f"<li><code>{escape(label)}</code></li>" for _, label in template.required_entries
    )
    expected_noise_list = ""
    if template.noise_entries:
        expected_noise_list = "".join(f"<li><code>{escape(label)}</code></li>" for _, label in template.noise_entries)
    noise_support_html = ""
    if expected_noise_list:
        noise_support_html = f"<h3>Noise support</h3><ul class=\"doc-list\">{expected_noise_list}</ul>"

    return f"""
    <section class="triptych">
      <form method="post" class="panel">
        <input type="hidden" name="page" value="submission">
        <div class="panel-head">
          <h2>Submission deposit form</h2>
          <span class="badge">local staging</span>
        </div>
        <div class="doc-callout">
          This page does not run a scientific workflow. It creates a local deposit package in <code>{escape(str(config.workdir / "submission_deposits"))}</code> with copied files and a manifest.
        </div>
        <div class="field-grid">
          <div class="field full">
            <label for="config_path">Configuration file</label>
            <input id="config_path" type="text" name="config_path" value="{escape(config_path)}">
          </div>
          <div class="field full">
            <label for="project_root">Project folder</label>
            <input id="project_root" type="text" name="project_root" value="{escape(project_root)}">
          </div>
          <div class="field full">
            <label for="workdir">Data folder</label>
            <input id="workdir" type="text" name="workdir" value="{escape(workdir)}">
          </div>
          <div class="field full">
            <label for="submission_template">Submission template</label>
            <select id="submission_template" name="submission_template">
              {''.join(template_options)}
            </select>
          </div>
          <div class="field">
            <label for="submission_team">Team code</label>
            <input id="submission_team" type="text" name="submission_team" value="{escape(team_code)}">
          </div>
          <div class="field">
            <label for="submission_name">Submission name</label>
            <input id="submission_name" type="text" name="submission_name" value="{escape(submission_name)}">
          </div>
          <div class="field full">
            <label for="submission_noise_mode">Noise model</label>
            <select id="submission_noise_mode" name="submission_noise_mode">
              <option value="submitted" {_selected(noise_mode, "submitted")}>Use submitted noise support files</option>
              <option value="sangria" {_selected(noise_mode, "sangria")}>Use default Sangria analytic noise</option>
            </select>
            <div class="field-help">This matches the GB code path where many workflows instantiate <code>GBEval(..., submitted_noise=True)</code>. If you choose submitted noise, the form expects the template-specific PSD or noise-parameter file when the team format provides one.</div>
          </div>
          {''.join(required_fields)}
          {''.join(noise_fields)}
          <div class="field full">
            <label for="submission_notes">Notes</label>
            <textarea id="submission_notes" name="submission_notes">{escape(submission_notes)}</textarea>
          </div>
        </div>
        <div class="actions">
          <button type="submit" name="action" value="deposit-submission">Create deposit</button>
          <button class="secondary" type="submit" name="action" value="save-config">Save config</button>
        </div>
      </form>
      <section class="panel">
        <div class="panel-head">
          <h2>Expected format</h2>
          <span class="badge">{escape(template.domain)}</span>
        </div>
        <div class="meta">
          <div><strong>Template</strong><br>{escape(template.label)}</div>
          <div><strong>Description</strong><br>{escape(template.description)}</div>
        </div>
        <h3>Required entries</h3>
        <ul class="doc-list">{expected_list}</ul>
        {noise_support_html}
        <div class="doc-callout">
          The deposit is staged locally only. The UI validates the required paths, copies them into the deposit folder, and writes a <code>manifest.json</code> file. For Galactic Binary team formats, the noise model choice is recorded too.
        </div>
      </section>
    </section>
    """


def _render_workflow_doc(workflow: WorkflowDoc | None) -> str:
    if workflow is None:
        return """
        <section class="panel">
          <div class="panel-head"><h2>Workflow documentation</h2><span class="badge">none</span></div>
          <p>No workflow selected.</p>
        </section>
        """
    required = "".join(f"<li><code>{escape(item)}</code></li>" for item in workflow.required_inputs)
    notes = "".join(f"<li>{escape(item)}</li>" for item in workflow.scientific_notes)
    override_state = "configurable" if workflow.supported_overrides else "legacy-fixed"
    return f"""
    <section class="panel">
      <div class="panel-head">
        <h2>{escape(workflow.title)}</h2>
        <span class="badge">{override_state}</span>
      </div>
      <div class="meta">
        <div><strong>Domain</strong><br>{escape(workflow.domain)}</div>
        <div><strong>Source</strong><br><code>{escape(workflow.source_file)}</code></div>
        <div><strong>Primary class</strong><br><code>{escape(workflow.primary_class)}</code></div>
        <div><strong>Output root</strong><br><code>{escape(workflow.output_root)}</code></div>
        <div><strong>Summary</strong><br>{escape(workflow.summary)}</div>
      </div>
      <h3>Required inputs</h3>
      <ul class="doc-list">{required}</ul>
      <h3>Scientific notes</h3>
      <ul class="doc-list">{notes}</ul>
      <div class="doc-callout">
        Related documentation page: <code>{escape(workflow.doc_page)}</code>
      </div>
    </section>
    """


def _render_global_workflow_panel(config: AppConfig, run_target: str) -> str:
    cards: list[str] = []
    for target, workflow in sorted(WORKFLOW_DOCS.items(), key=lambda item: (item[1].domain, item[1].title)):
        cards.append(
            f"""
            <div class="result-card">
              <div class="panel-head">
                <h2 style="font-size:1rem;">{escape(workflow.title)}</h2>
                <span class="badge">{'selected' if target == run_target else ('configurable' if workflow.supported_overrides else 'doc-only')}</span>
              </div>
              <p>{escape(workflow.summary)}</p>
              <div class="tag-row">
                <span class="tag">{escape(workflow.domain)}</span>
                <span class="tag">{len(workflow.scientific_fields)} parameters</span>
                <span class="tag">{escape(target)}</span>
              </div>
              <div class="actions">
                <a class="quick-links" style="display:block;" href="/?page=run&run_target={escape(target)}"><span style="display:inline-flex;align-items:center;justify-content:center;min-height:46px;width:100%;border-radius:14px;background:rgba(22,32,51,0.08);color:var(--text);font-weight:700;">Open workflow</span></a>
              </div>
            </div>
            """
        )
    return f"""
    <section class="panel">
      <div class="panel-head">
        <h2>Global scientific workflow map</h2>
        <span class="badge">{len(WORKFLOW_DOCS)} workflows</span>
      </div>
      <div class="doc-callout">
        This is the global entrypoint across the scientific codebase. Use it to switch between all registered workflows, then tune launch parameters and filtered results below.
      </div>
      <div class="result-grid">
        {''.join(cards)}
      </div>
    </section>
    """


def _build_explorer_payload(explorer) -> list[dict[str, Any]]:
    payload: list[dict[str, Any]] = []
    for asset in explorer.assets[:320]:
        preview = build_asset_preview(asset)
        item: dict[str, Any] = {
            "path": str(asset.path),
            "name": asset.path.name,
            "category": asset.category,
            "domain": asset.domain,
            "workflows": list(asset.workflow_targets),
            "teams": list(asset.teams),
            "parameters": list(asset.parameter_tags),
            "components": list(asset.component_tags),
            "search": f"{asset.path} {asset.category} {asset.domain} {' '.join(asset.workflow_targets)} {' '.join(asset.teams)} {' '.join(asset.parameter_tags)} {' '.join(asset.component_tags)}".lower(),
            "url": f"/files?path={quote(str(asset.path))}",
            "preview_kind": preview["kind"] if preview else "meta",
            "preview_content": preview.get("content", "") if preview else "",
            "preview_headers": json.loads(preview["headers"]) if preview and preview["kind"] == "table" else [],
            "preview_rows": json.loads(preview["rows"]) if preview and preview["kind"] == "table" else [],
        }
        payload.append(item)
    return payload


def _render_science_explorer_panel(
    config: AppConfig,
    workflow: WorkflowDoc | None,
    explorer,
    form: dict[str, str],
) -> str:
    options = build_filter_options(explorer)
    default_workflow = form.get("explore_workflow") or (workflow.target if workflow else "")
    workflow_options = _render_filter_options(options["workflows"], default_workflow, "all workflows")
    domain_options = _render_filter_options(options["domains"], workflow.domain if workflow else "", "all domains")
    team_options = _render_filter_options(options["teams"], "", "all teams")
    category_options = _render_filter_options(options["categories"], "", "all categories")
    parameter_options = _render_filter_options(options["parameters"], "", "all parameters")
    component_options = "".join(
        f'<option value="{escape(value)}">{escape(value)}</option>'
        for value in options["components"]
    )
    explorer_payload = _build_explorer_payload(explorer)
    payload_json = json.dumps(explorer_payload).replace("</", "<\\/")
    filter_state_json = json.dumps(
        {
            "workflow": default_workflow,
            "domain": workflow.domain if workflow else "",
            "team": "",
            "category": "",
            "parameter": "",
            "components": [],
            "query": "",
        }
    )
    parameter_doc = explorer.parameter_docs.get(default_workflow)
    parameter_doc_html = _render_parameter_doc(parameter_doc)

    return f"""
    <section class="triptych">
        <section class="panel">
          <div class="panel-head">
            <h2>Scientific data explorer</h2>
            <span class="badge">{len(explorer_payload)} indexed assets</span>
          </div>
        <div class="field-grid">
          <div class="field">
            <label for="explore_workflow">Workflow filter</label>
            <select id="explore_workflow">{workflow_options}</select>
          </div>
          <div class="field">
            <label for="explore_domain">Domain</label>
            <select id="explore_domain">{domain_options}</select>
          </div>
          <div class="field">
            <label for="explore_team">Team</label>
            <select id="explore_team">{team_options}</select>
          </div>
          <div class="field">
            <label for="explore_category">Data type</label>
            <select id="explore_category">{category_options}</select>
          </div>
          <div class="field">
            <label for="explore_parameter">Scientific parameter</label>
            <select id="explore_parameter">{parameter_options}</select>
          </div>
          <div class="field">
            <label for="explore_components">Plot components</label>
            <select id="explore_components" multiple size="6">{component_options}</select>
            <div class="field-help">Select one or several components. The explorer keeps results that match at least one selected component.</div>
          </div>
          <div class="field">
            <label for="explore_query">Path contains</label>
            <input id="explore_query" type="text" value="">
          </div>
        </div>
        <div class="doc-callout">
          Click a card to preview the corresponding dataset, image, or text output instantly. Preview result interactions happen without reloading the whole page.
        </div>
      </section>
      <section class="panel explorer-shell">
        <div>
          <div class="panel-head">
            <h2>Filtered results</h2>
            <span class="badge" id="explorer-count">0 matches</span>
          </div>
          <div id="explorer-results" class="explorer-list"></div>
        </div>
        <div class="preview-pane">
          <div class="panel-head">
            <h2>Selected result</h2>
            <span class="badge" id="preview-badge">none</span>
          </div>
          <div id="explorer-preview" class="meta">
            <div class="doc-callout">Choose a filtered result to preview its scientific content.</div>
          </div>
        </div>
      </section>
    </section>
    <section class="panel">
      <div class="panel-head">
        <h2>Scientific parameter guide</h2>
        <span class="badge">{escape(default_workflow or 'reference')}</span>
      </div>
      {parameter_doc_html}
    </section>
    <script id="science-explorer-data" type="application/json">{payload_json}</script>
    <script>
      (() => {{
        const data = JSON.parse(document.getElementById("science-explorer-data").textContent);
        const defaults = {filter_state_json};
        const controls = {{
          workflow: document.getElementById("explore_workflow"),
          domain: document.getElementById("explore_domain"),
          team: document.getElementById("explore_team"),
          category: document.getElementById("explore_category"),
          parameter: document.getElementById("explore_parameter"),
          components: document.getElementById("explore_components"),
          query: document.getElementById("explore_query"),
        }};
        Object.entries(defaults).forEach(([key, value]) => {{
          if (!controls[key]) return;
          if (key === "components" && Array.isArray(value)) {{
            Array.from(controls.components.options).forEach((option) => {{
              option.selected = value.includes(option.value);
            }});
            return;
          }}
          if (value) controls[key].value = value;
        }});
        const resultsNode = document.getElementById("explorer-results");
        const countNode = document.getElementById("explorer-count");
        const previewNode = document.getElementById("explorer-preview");
        const badgeNode = document.getElementById("preview-badge");
        let selectedPaths = [];

        function selectedComponents() {{
          return Array.from(controls.components.selectedOptions).map((option) => option.value);
        }}

        function matches(item) {{
          const query = controls.query.value.trim().toLowerCase();
          const components = selectedComponents();
          if (controls.workflow.value && !item.workflows.includes(controls.workflow.value)) return false;
          if (controls.domain.value && item.domain !== controls.domain.value) return false;
          if (controls.team.value && !item.teams.includes(controls.team.value)) return false;
          if (controls.category.value && item.category !== controls.category.value) return false;
          if (controls.parameter.value && !item.parameters.includes(controls.parameter.value)) return false;
          if (components.length && !components.some((component) => item.components.includes(component))) return false;
          if (query && !item.search.includes(query)) return false;
          return true;
        }}

        function buildPreviewBody(item) {{
          const tags = [item.domain, ...item.teams, ...item.parameters, ...item.components]
            .filter(Boolean)
            .slice(0, 8)
            .map((tag) => `<span class="tag">${{tag}}</span>`)
            .join("");
          const meta = `
            <div><strong>Path</strong><br><code>${{item.path}}</code></div>
            <div><strong>Workflow tags</strong><br>${{item.workflows.join(", ") || "unmapped"}}</div>
            <div><strong>Teams</strong><br>${{item.teams.join(", ") || "none"}}</div>
            <div><strong>Parameters</strong><br>${{item.parameters.join(", ") || "none"}}</div>
            <div><strong>Components</strong><br>${{item.components.join(", ") || "none"}}</div>
            <div><strong>Open file</strong><br><a href="${{item.url}}" target="_blank">Open source file</a></div>
            <div class="tag-row">${{tags}}</div>
          `;
          let body = "";
          if (item.preview_kind === "image") {{
            body = `<img src="${{item.url}}" alt="${{item.name}}">`;
          }} else if (item.preview_kind === "table") {{
            const headerHtml = item.preview_headers.map((cell) => `<th>${{cell}}</th>`).join("");
            const rowHtml = item.preview_rows.map((row) => `<tr>${{row.map((cell) => `<td>${{cell}}</td>`).join("")}}</tr>`).join("");
            body = `<div style="overflow:auto;"><table style="width:100%; border-collapse:collapse;"><thead><tr>${{headerHtml}}</tr></thead><tbody>${{rowHtml || '<tr><td colspan="8">No data row.</td></tr>'}}</tbody></table></div>`;
          }} else {{
            body = `<pre>${{item.preview_content || "Preview unavailable."}}</pre>`;
          }}
          return `<section class="result-card"><div class="panel-head"><h2 style="font-size:1rem;">${{item.name}}</h2><span class="badge">${{item.category}}</span></div><div class="meta">${{meta}}</div>${{body}}</section>`;
        }}

        function renderPreview(items) {{
          if (!items.length) {{
            badgeNode.textContent = "none";
            previewNode.innerHTML = '<div class="doc-callout">Choose a filtered result to preview its scientific content.</div>';
            return;
          }}
          badgeNode.textContent = items.length === 1 ? items[0].category : `${{items.length}} selected`;
          previewNode.innerHTML = items.map(buildPreviewBody).join("");
        }}

        function renderCards() {{
          const filtered = data.filter(matches);
          countNode.textContent = `${{filtered.length}} match${{filtered.length === 1 ? "" : "es"}}`;
          if (!filtered.length) {{
            selectedPaths = [];
            resultsNode.innerHTML = '<div class="doc-callout">No result for the current filters.</div>';
            renderPreview([]);
            return;
          }}
          selectedPaths = selectedPaths.filter((path) => filtered.some((item) => item.path === path));
          if (!selectedPaths.length) {{
            selectedPaths = [filtered[0].path];
          }}
          resultsNode.innerHTML = filtered.slice(0, 18).map((item) => {{
            const active = selectedPaths.includes(item.path) ? " active" : "";
            const tags = [item.domain, ...item.teams.slice(0, 2), ...item.parameters.slice(0, 2), ...item.components.slice(0, 2)].filter(Boolean)
              .slice(0, 5)
              .map((tag) => `<span class="tag">${{tag}}</span>`).join("");
            const thumb = item.preview_kind === "image" ? `<img src="${{item.url}}" alt="${{item.name}}">` : "";
            return `<div class="explorer-card${{active}}" data-path="${{item.path}}">
              <div class="panel-head"><h2 style="font-size:1rem;">${{item.category}}</h2><span class="badge">${{item.workflows[0] || "data"}}</span></div>
              <p>${{item.name}}</p>
              <div class="tag-row">${{tags}}</div>
              ${{thumb}}
            </div>`;
          }}).join("");
          resultsNode.querySelectorAll(".explorer-card").forEach((node) => {{
            node.addEventListener("click", () => {{
              const path = node.dataset.path;
              if (selectedPaths.includes(path)) {{
                selectedPaths = selectedPaths.filter((value) => value !== path);
              }} else {{
                selectedPaths = [...selectedPaths, path];
              }}
              if (!selectedPaths.length && filtered.length) {{
                selectedPaths = [filtered[0].path];
              }}
              renderCards();
            }});
          }});
          renderPreview(filtered.filter((item) => selectedPaths.includes(item.path)));
        }}

        Object.values(controls).forEach((node) => node.addEventListener("input", renderCards));
        Object.values(controls).forEach((node) => node.addEventListener("change", renderCards));
        renderCards();
      }})();
    </script>
    """


def _render_scientific_fields(workflow: WorkflowDoc | None, form: dict[str, str]) -> str:
    if workflow is None:
        return ""
    if not workflow.scientific_fields:
        return f"""
        <section class="science-fields">
          <div class="panel-head"><h2>Launch parameters</h2><span class="badge">doc-only</span></div>
          <div class="field-help">
            This workflow has documented scientific parameters, but the legacy script still keeps them hard-coded internally.
          </div>
        </section>
        """
    grouped: dict[str, list[str]] = {}
    for field in workflow.scientific_fields:
        key = f"science__{field.key}"
        value = form.get(key, field.default)
        if field.field_type == "textarea":
            control = f'<textarea id="{key}" name="{key}">{escape(value)}</textarea>'
        elif field.field_type == "boolean":
            lowered = value.lower()
            control = (
                f'<select id="{key}" name="{key}">'
                f'<option value="true" {_selected(lowered, "true")}>Yes</option>'
                f'<option value="false" {_selected(lowered, "false")}>No</option>'
                f"</select>"
            )
        else:
            control = f'<input id="{key}" type="text" name="{key}" value="{escape(value)}">'
        group_name = _scientific_group_label(field.group or _infer_scientific_group(field.key))
        grouped.setdefault(group_name, []).append(
            f"""
            <div class="field full">
              <label for="{key}">{escape(field.label)}</label>
              {control}
              <div class="field-help">{escape(field.help_text)}</div>
            </div>
            """
        )
    groups_html = []
    for group_name, items in grouped.items():
        groups_html.append(
            f"""
            <section class="science-group">
              <h3>{escape(group_name)}</h3>
              <div class="field-grid">
                {''.join(items)}
              </div>
            </section>
            """
        )
    blocks: list[str] = [
        f'<section class="science-fields"><div class="panel-head"><h2>Launch parameters</h2><span class="badge">{"applied" if workflow.supported_overrides else "doc-only"}</span></div><div class="field-help">Change the scientific values here before running the workflow.</div><div class="science-groups">{"".join(groups_html)}{_render_advanced_override_fields(form)}</div>'
    ]
    blocks.append("</section>")
    return "".join(blocks)


def _infer_scientific_group(key: str) -> str:
    lowered = key.lower()
    if any(token in lowered for token in ("threshold", "snr", "std", "window")):
        return "thresholds"
    if any(token in lowered for token in ("team", "case", "exclusion", "scope")):
        return "scope"
    if any(token in lowered for token in ("folder", "pair")):
        return "pairing"
    if any(token in lowered for token in ("run_", "submitted_noise", "close")):
        return "switches"
    if any(token in lowered for token in ("initial_", "analysis_")):
        return "analysis"
    return "parameters"


def _scientific_group_label(group: str) -> str:
    labels = {
        "thresholds": "Thresholds And Resolution",
        "scope": "Scientific Scope",
        "pairing": "Catalog Pairing",
        "switches": "Plot And Run Switches",
        "analysis": "Analysis Setup",
        "initialization": "Initialization",
        "parameters": "Scientific Parameters",
    }
    return labels.get(group, group.replace("_", " ").title())


def _render_advanced_override_fields(form: dict[str, str]) -> str:
    rows = []
    for index in range(1, 5):
        extra_name = form.get(f"science_extra_name_{index}", "")
        extra_value = form.get(f"science_extra_value_{index}", "")
        rows.append(
            f"""
            <div class="field">
              <label for="science_extra_name_{index}">Override key {index}</label>
              <input id="science_extra_name_{index}" type="text" name="science_extra_name_{index}" value="{escape(extra_name)}">
            </div>
            <div class="field">
              <label for="science_extra_value_{index}">Override value {index}</label>
              <input id="science_extra_value_{index}" type="text" name="science_extra_value_{index}" value="{escape(extra_value)}">
            </div>
            """
        )
    return f"""
    <section class="science-group">
      <h3>Advanced Scientific Overrides</h3>
      <div class="field-help" style="margin-bottom:12px;">
        Use these extra key/value overrides for scientific knobs that are still missing from the curated form.
      </div>
      <div class="field-grid">
        {''.join(rows)}
      </div>
    </section>
    """


def _render_filter_options(values: list[str], selected: str, blank_label: str) -> str:
    options = [f'<option value="" {_selected(selected, "")}>{escape(blank_label)}</option>']
    for value in values:
        options.append(f'<option value="{escape(value)}" {_selected(value, selected)}>{escape(value)}</option>')
    return "".join(options)


def _render_result_cards(matches, selected_asset, config: AppConfig, filters: dict[str, str]) -> str:
    if not matches:
        return """
        <div class="doc-callout">
          No filtered scientific result found. Broaden the filters or change the workflow.
        </div>
        """
    cards: list[str] = []
    selected_path = str(selected_asset.path) if selected_asset else ""
    for asset in matches:
        selected_badge = "selected" if str(asset.path) == selected_path else asset.category
        summary = []
        if asset.teams:
            summary.append("teams: " + ", ".join(asset.teams))
        if asset.parameter_tags:
            summary.append("parameters: " + ", ".join(asset.parameter_tags[:4]))
        if asset.workflow_targets:
            summary.append("workflow: " + ", ".join(asset.workflow_targets[:2]))
        hidden = _render_hidden_inputs(
            {
                "config_path": str(config.config_path),
                "project_root": str(config.project_root),
                "workdir": str(config.workdir),
                "run_target": filters.get("explore_workflow") or filters.get("run_target") or "",
                "explore_workflow": filters.get("explore_workflow", ""),
                "explore_domain": filters.get("explore_domain", ""),
                "explore_team": filters.get("explore_team", ""),
                "explore_category": filters.get("explore_category", ""),
                "explore_parameter": filters.get("explore_parameter", ""),
                "explore_query": filters.get("explore_query", ""),
                "explore_asset": str(asset.path),
            }
        )
        cards.append(
            f"""
            <form method="post" class="result-card">
              {hidden}
              <div class="panel-head">
                <h2 style="font-size:1rem;">{escape(asset.category)}</h2>
                <span class="badge">{escape(selected_badge)}</span>
              </div>
              <p>{escape(asset.path.stem[:110])}</p>
              <div class="tag-row">
                {''.join(f'<span class="tag">{escape(item)}</span>' for item in summary[:3])}
              </div>
              <div class="actions">
                <button class="ghost" type="submit" name="action" value="explore">Preview result</button>
              </div>
            </form>
            """
        )
    return f'<div class="result-grid">{"".join(cards)}</div>'


def _render_hidden_inputs(values: dict[str, str]) -> str:
    return "".join(
        f'<input type="hidden" name="{escape(key)}" value="{escape(value)}">'
        for key, value in values.items()
    )


def _render_asset_preview(selected_asset, preview: dict[str, str] | None) -> str:
    if selected_asset is None or preview is None:
        return """
        <div class="doc-callout">
          No scientific result selected yet. Apply the filters and choose a matching file.
        </div>
        """
    href = f"/files?path={quote(str(selected_asset.path))}"
    meta = [
        f"<div><strong>Path</strong><br><code>{escape(str(selected_asset.path))}</code></div>",
        f"<div><strong>Domain</strong><br>{escape(selected_asset.domain)}</div>",
        f"<div><strong>Workflow tags</strong><br>{escape(', '.join(selected_asset.workflow_targets) or 'unmapped')}</div>",
        f"<div><strong>Teams</strong><br>{escape(', '.join(selected_asset.teams) or 'none')}</div>",
        f"<div><strong>Parameter tags</strong><br>{escape(', '.join(selected_asset.parameter_tags) or 'none')}</div>",
        f'<div><strong>Open file</strong><br><a href="{href}" target="_blank">{escape(selected_asset.path.name)}</a></div>',
    ]
    body = ""
    if preview["kind"] == "image":
        body = f'<a href="{href}" target="_blank"><img src="{href}" alt="{escape(preview["title"])}" style="width:100%; border-radius:18px; border:1px solid rgba(22,32,51,0.12);"></a>'
    elif preview["kind"] == "table":
        headers = json.loads(preview["headers"])
        rows = json.loads(preview["rows"])
        thead = "".join(f"<th>{escape(str(item))}</th>" for item in headers)
        tbody = "".join(
            "<tr>{}</tr>".format("".join(f"<td>{escape(str(cell))}</td>" for cell in row))
            for row in rows
        )
        empty_row = '<tr><td colspan="8">No data row.</td></tr>'
        body = f"""
        <div style="overflow:auto;">
          <table style="width:100%; border-collapse:collapse; margin-top:16px;">
            <thead><tr>{thead}</tr></thead>
            <tbody>{tbody or empty_row}</tbody>
          </table>
        </div>
        """
    else:
        body = f"<pre>{escape(preview['content'])}</pre>"
    return f"""
    <div class="meta">{''.join(meta)}</div>
    {body}
    """


def _render_parameter_doc(parameter_doc) -> str:
    if parameter_doc is None:
        return """
        <div class="doc-callout">
          No parameter documentation found for this workflow yet.
        </div>
        """
    assignment_items = "".join(
        f"<li><strong>{escape(name)}</strong> <code>{escape(value)}</code></li>"
        for name, value in parameter_doc.assignments
    )
    tag_items = "".join(f"<li>{escape(tag)}</li>" for tag in parameter_doc.parameter_tags)
    note_items = "".join(f"<li>{escape(note)}</li>" for note in parameter_doc.notebook_notes)
    notebook_block = (
        f'<div><strong>Notebook</strong><br><code>{escape(str(parameter_doc.notebook_path))}</code></div>'
        if parameter_doc.notebook_path
        else '<div><strong>Notebook</strong><br>none detected</div>'
    )
    return f"""
    <div class="meta">
      <div><strong>Source file</strong><br><code>{escape(str(parameter_doc.source_path))}</code></div>
      {notebook_block}
    </div>
    <div class="field-grid" style="margin-top:18px;">
      <div class="field full">
        <label>Assignments detected in the workflow source</label>
        <ul class="doc-list">{assignment_items or '<li>No explicit assignment detected.</li>'}</ul>
      </div>
      <div class="field">
        <label>Scientific parameter tags from code</label>
        <ul class="doc-list">{tag_items or '<li>No parameter tag detected.</li>'}</ul>
      </div>
      <div class="field">
        <label>Notebook guide lines</label>
        <ul class="doc-list">{note_items or '<li>No notebook note detected.</li>'}</ul>
      </div>
    </div>
    """


def _render_products_panel(config: AppConfig, workflow: WorkflowDoc | None) -> str:
    if workflow is None:
        return ""
    output_root = _resolve_output_root(config, workflow)
    files = _list_scientific_products(output_root)
    if not files:
        body = f"""
        <div class="doc-callout">
          No product detected yet in <code>{escape(str(output_root))}</code>.
          Run the selected workflow first, then refresh the interface.
        </div>
        """
    else:
        categories = {}
        teams = set()
        parameters = set()
        for path in files:
            suffix = path.suffix.lower() or "no-extension"
            categories[suffix] = categories.get(suffix, 0) + 1
            upper_name = path.name.upper()
            for team in ("APC", "USA", "ETH", "AEI", "GEE", "INJ", "VGB", "IGB", "DGB", "MBHB"):
                if team in upper_name:
                    teams.add(team)
            for parameter in ("Frequency", "Amplitude", "Deltat", "SNR", "sky", "posterior", "overlap", "contour", "ellipse"):
                if parameter.lower() in path.name.lower():
                    parameters.add(parameter)
        body = f"""
        <div class="meta">
          <div><strong>Scan root</strong><br><code>{escape(str(output_root))}</code></div>
          <div><strong>Detected results</strong><br>{len(files)}</div>
          <div><strong>File families</strong><br>{escape(', '.join(f"{key}:{value}" for key, value in sorted(categories.items())) or 'none')}</div>
          <div><strong>Detected teams</strong><br>{escape(', '.join(sorted(teams)) or 'none')}</div>
          <div><strong>Detected parameters</strong><br>{escape(', '.join(sorted(parameters)) or 'none')}</div>
        </div>
        <div class="doc-callout">
          Use the explorer filters below to narrow the outputs by team, parameter, workflow, and data type before previewing one result.
        </div>
        """
    return f"""
    <section class="panel">
      <div class="panel-head">
        <h2>Scientific products</h2>
        <span class="badge">outputs</span>
      </div>
      {body}
    </section>
    """


def _render_science_inventory_panel(inventory) -> str:
    notebook_items = []
    for item in inventory.notebooks[:24]:
        href = f"/files?path={quote(str(item.path))}"
        notebook_items.append(f'<li><a href="{href}" target="_blank">{escape(item.title)}</a> <code>{escape(item.path.name)}</code></li>')
    main_items = []
    for item in inventory.mains[:24]:
        href = f"/files?path={quote(str(item.path))}"
        main_items.append(f'<li><a href="{href}" target="_blank">{escape(item.path.name)}</a><br>{escape(item.summary)}</li>')
    class_items = []
    for item in inventory.classes[:36]:
        href = f"/files?path={quote(str(item.path))}"
        class_items.append(f'<li><strong>{escape(item.name)}</strong> <a href="{href}" target="_blank"><code>{escape(item.path.name)}</code></a></li>')
    return f"""
    <section class="triptych">
      <section class="panel">
        <div class="panel-head">
          <h2>Scientific notebooks</h2>
          <span class="badge">{len(inventory.notebooks)}</span>
        </div>
        <ul class="doc-list">{''.join(notebook_items) or '<li>No notebook detected.</li>'}</ul>
      </section>
      <section class="panel">
        <div class="panel-head">
          <h2>Main scripts and classes</h2>
          <span class="badge">{len(inventory.mains)} / {len(inventory.classes)}</span>
        </div>
        <h3>`main_*.py` entrypoints</h3>
        <ul class="doc-list">{''.join(main_items) or '<li>No main script detected.</li>'}</ul>
        <h3>Detected classes</h3>
        <ul class="doc-list">{''.join(class_items) or '<li>No class detected.</li>'}</ul>
      </section>
    </section>
    """


def _resolve_output_root(config: AppConfig, workflow: WorkflowDoc) -> Path:
    return (config.workdir / workflow.output_root).resolve()


def _list_scientific_products(output_root: Path, limit: int = 60) -> list[Path]:
    if not output_root.exists() or not output_root.is_dir():
        return []
    allowed_suffixes = {
        ".png", ".jpg", ".jpeg", ".svg", ".pdf", ".csv", ".txt", ".html",
        ".npy", ".npz", ".h5", ".hdf5",
    }
    files = [
        path for path in output_root.rglob("*")
        if path.is_file() and path.suffix.lower() in allowed_suffixes
    ]
    files.sort(key=lambda item: item.stat().st_mtime, reverse=True)
    return files[:limit]


def _human_size(size: int) -> str:
    units = ["B", "KB", "MB", "GB"]
    value = float(size)
    for unit in units:
        if value < 1024 or unit == units[-1]:
            return f"{value:.1f} {unit}" if unit != "B" else f"{int(value)} {unit}"
        value /= 1024
    return f"{size} B"




def _is_relative_to(path: Path, root: Path) -> bool:
    try:
        path.relative_to(root)
        return True
    except ValueError:
        return False
