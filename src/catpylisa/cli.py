from __future__ import annotations

import argparse
from dataclasses import dataclass
from contextlib import contextmanager
from importlib import import_module
import os
from pathlib import Path
import runpy
import sys
from typing import Iterator

from .config import ENV_CONFIG_PATH, AppConfig, load_config, resolve_config_path, save_config
from .scientific_config import temporary_workflow_overrides
from .workflow import workflow_summary
from .workflow_catalog import WORKFLOW_DOCS


LEGACY_RUNNERS = {
    "gb": "GalacticBinaries",
    "mbhb": "MassiveBinariesBlackHoles",
}

LEGACY_SCRIPTS = {
    "gb-check-vgb": Path("GalacticBinaries/main_Check_VGB.py"),
    "gb-convergence": Path("GalacticBinaries/main_convergence.py"),
    "gb-fusion": Path("GalacticBinaries/main_fusion.py"),
    "gb-fusion-vgb": Path("GalacticBinaries/main_fusion_vgb.py"),
    "gb-gmm": Path("GalacticBinaries/main_gmm.py"),
    "gb-map-sky": Path("GalacticBinaries/main_map_sky.py"),
    "gb-normal-test": Path("GalacticBinaries/main_normal_test.py"),
    "gb-overlap-distrib": Path("GalacticBinaries/main_overlap_distrib.py"),
    "gb-posterior": Path("GalacticBinaries/main_posterior.py"),
    "gb-prior": Path("GalacticBinaries/main_prior.py"),
    "gb-residual": Path("GalacticBinaries/main_residual.py"),
    "gb-sangria-analysis": Path("GalacticBinaries/main_Sangria_Analysis.py"),
    "gb-submission": Path("GalacticBinaries/main_submission.py"),
    "gb-visualization": Path("GalacticBinaries/main_visualization.py"),
    "mbhb-catalog": Path("MassiveBinariesBlackHoles/main_mbhb_catalog.py"),
    "mbhb-fusion": Path("MassiveBinariesBlackHoles/main_mbhb_fusion.py"),
    "mbhb-visualization": Path("MassiveBinariesBlackHoles/main_visualization_mbhb.py"),
}

RUN_ALIASES = {
    "production-gb-fusion": "gb-fusion",
    "production-gb-visualization": "gb-visualization",
    "production-gb-check-vgb": "gb-check-vgb",
    "production-mbhb-catalog": "mbhb-catalog",
    "production-mbhb-fusion": "mbhb-fusion",
    "production-mbhb-visualization": "mbhb-visualization",
    "galactic-fusion": "gb-fusion",
    "galactic-visualization": "gb-visualization",
    "mbhb-fusion-production": "mbhb-fusion",
}

REQUIRED_POSTERIOR_CSVS = [
    "APC_full.csv",
    "USA_full.csv",
    "ETH_full.csv",
    "AEI_full.csv",
    "GEE_full.csv",
]

GB_STANDARD_DIRS = ["DATA_error_from_posterior", "Figures"]
GB_STANDARD_POSTERIOR_FILES = [f"DATA_error_from_posterior/{name}" for name in REQUIRED_POSTERIOR_CSVS]

@dataclass(frozen=True)
class CheckSpec:
    kind: str
    relpath: str
    required: bool = True
    creatable: bool = False


def _dir(relpath: str, *, required: bool = True, creatable: bool = True) -> CheckSpec:
    return CheckSpec(kind="dir", relpath=relpath, required=required, creatable=creatable)


def _file(relpath: str, *, required: bool = True) -> CheckSpec:
    return CheckSpec(kind="file", relpath=relpath, required=required, creatable=False)


GB_REQUIRED_POSTERIOR_FILES = [_file(path) for path in GB_STANDARD_POSTERIOR_FILES]


TARGET_PREFLIGHTS = {
    "gb-fusion": [
        _dir("DATA_error_from_posterior"),
        _dir("Figures"),
        *GB_REQUIRED_POSTERIOR_FILES,
        _file("DATA_error_from_posterior/Full_SNR_reduce.csv"),
    ],
    "gb-visualization": [
        _dir("DATA_error_from_posterior"),
        _dir("Figures"),
        *GB_REQUIRED_POSTERIOR_FILES,
        _file("DATA_error_from_posterior/VGB_full.csv", required=False),
    ],
    "gb-check-vgb": [
        _dir("DATA_error_from_posterior"),
        _dir("Figures"),
        _dir("Figures/FusionVGB", required=False),
        *GB_REQUIRED_POSTERIOR_FILES,
        _file("LDC2_sangria_training_v2.h5"),
    ],
    "gb-convergence": [
        _dir("DATA_error_from_posterior"),
        _dir("Figures"),
        *GB_REQUIRED_POSTERIOR_FILES,
    ],
    "gb-fusion-vgb": [
        _dir("DATA_error_from_posterior"),
        _dir("Figures"),
        _dir("Figures/FusionVGB", required=False),
        *GB_REQUIRED_POSTERIOR_FILES,
        _file("DATA_error_from_posterior/VGB_full.csv"),
    ],
    "gb-gmm": [
        _dir("DATA_error_from_posterior"),
        _dir("Figures"),
        _file("DATA_error_from_posterior/APC_full.csv"),
    ],
    "gb-map-sky": [
        _dir("DATA_error_from_posterior"),
        _dir("Figures"),
        *GB_REQUIRED_POSTERIOR_FILES,
    ],
    "gb-normal-test": [
        _dir("DATA_error_from_posterior"),
        _dir("Figures"),
        _file("DATA_error_from_posterior/APC_full.csv"),
        _file("DATA_error_from_posterior/USA_full.csv"),
        _file("DATA_error_from_posterior/ETH_full.csv"),
        _file("DATA_error_from_posterior/AEI_full.csv"),
        _file("DATA_error_from_posterior/GEE_full.csv", required=False),
        _file("DATA_error_from_posterior/INJ_full.csv"),
    ],
    "gb-overlap-distrib": [
        _dir("Figures"),
    ],
    "gb-posterior": [
        _dir("DATA_error_from_posterior"),
        _dir("Figures"),
        *GB_REQUIRED_POSTERIOR_FILES,
        _file("DATA_error_from_posterior/IGB_SNR_7.csv"),
        _file("DATA_error_from_posterior/DGB_SNR_7.csv"),
        _file("Injection/snrmin.npz"),
    ],
    "gb-prior": [
        _dir("Figures"),
    ],
    "gb-residual": [
        _file("LDC2_sangria_training_v2.h5"),
    ],
    "gb-sangria-analysis": [
        _dir("DATA_error_from_posterior"),
        _dir("Figures"),
        _file("LDC2_sangria_training_v2.h5"),
        _file("DATA_error_from_posterior/VGB_full.csv"),
        _file("DATA_error_from_posterior/IGB_SNR_reduce.csv"),
        _file("DATA_error_from_posterior/DGB_SNR_reduce.csv"),
    ],
    "gb-submission": [
        _dir("DATA_error_from_posterior"),
    ],
    "mbhb-catalog": [
        _dir("DATA_error_from_posterior"),
    ],
    "mbhb-fusion": [
        _dir("Figures"),
    ],
    "mbhb-visualization": [
        _dir("Figures"),
        _file("LDC2_sangria_training_v2.h5"),
    ],
}

DOCTOR_TARGETS = [
    "gb-fusion",
    "gb-fusion-vgb",
    "gb-visualization",
    "gb-check-vgb",
    "gb-convergence",
    "gb-gmm",
    "gb-map-sky",
    "gb-normal-test",
    "gb-posterior",
    "gb-residual",
    "gb-sangria-analysis",
    "mbhb-catalog",
    "mbhb-fusion",
    "mbhb-visualization",
]

WORKFLOW_EXPLANATIONS = {
    "gb-fusion": "Loads all five team posterior CSV files and the reduced injection catalog from main_fusion.py.",
    "gb-fusion-vgb": "Loads all five team posterior CSV files plus VGB_full.csv from main_fusion_vgb.py; FusionVGB output folders are created on demand.",
    "gb-visualization": "Instantiates all team evaluators and consumes the five posterior CSV files directly in main_visualization.py; VGB_full.csv is only used in an optional commented analysis branch.",
    "gb-check-vgb": "Reads all five team posterior CSV files and the Sangria HDF5 file in main_Check_VGB.py; FusionVGB outputs are reused when present but are not mandatory inputs.",
    "gb-convergence": "Loads each team dataset explicitly in main_convergence.py.",
    "gb-gmm": "Only the APC branch is active in main_gmm.py; the other teams are commented out.",
    "gb-map-sky": "Builds a csv_data mapping from all five team files in main_map_sky.py.",
    "gb-normal-test": "Uses APC/USA/ETH/AEI tables plus INJ_full.csv in main_normal_test.py; GEE_full.csv is initialized but not consumed in the dataframe loop.",
    "gb-overlap-distrib": "Writes overlap figures under Figures/Overlap_distrib and does not declare extra explicit file inputs in the entrypoint.",
    "gb-posterior": "Reads all submission CSV files, IGB/DGB reduced catalogs, and Injection/snrmin.npz in main_posterior.py.",
    "gb-prior": "Only requires the standard figures area in the entrypoint; the script constructs priors from evaluator objects.",
    "gb-residual": "Reads the Sangria HDF5 file directly in main_residual.py.",
    "gb-sangria-analysis": "Uses the Sangria HDF5 file and the VGB/IGB/DGB reduced catalogs directly in main_Sangria_Analysis.py.",
    "gb-submission": "Only requires the posterior data area in the entrypoint; merge outputs are created under Figures/Merge.",
    "mbhb-catalog": "Writes generated catalog products into DATA_error_from_posterior/ in main_mbhb_catalog.py.",
    "mbhb-fusion": "Creates its own Figures/FusionMBHB tree in main_mbhb_fusion.py and does not read LDC2_sangria_training_v2.h5 directly.",
    "mbhb-visualization": "Instantiates VisualizationMBHB with the Sangria HDF5 file and a figures directory in main_visualization_mbhb.py.",
}

WORKFLOW_SOURCE_FILES = {
    "gb-fusion": Path("GalacticBinaries/main_fusion.py"),
    "gb-fusion-vgb": Path("GalacticBinaries/main_fusion_vgb.py"),
    "gb-visualization": Path("GalacticBinaries/main_visualization.py"),
    "gb-check-vgb": Path("GalacticBinaries/main_Check_VGB.py"),
    "gb-convergence": Path("GalacticBinaries/main_convergence.py"),
    "gb-gmm": Path("GalacticBinaries/main_gmm.py"),
    "gb-map-sky": Path("GalacticBinaries/main_map_sky.py"),
    "gb-normal-test": Path("GalacticBinaries/main_normal_test.py"),
    "gb-overlap-distrib": Path("GalacticBinaries/main_overlap_distrib.py"),
    "gb-posterior": Path("GalacticBinaries/main_posterior.py"),
    "gb-prior": Path("GalacticBinaries/main_prior.py"),
    "gb-residual": Path("GalacticBinaries/main_residual.py"),
    "gb-sangria-analysis": Path("GalacticBinaries/main_Sangria_Analysis.py"),
    "gb-submission": Path("GalacticBinaries/main_submission.py"),
    "mbhb-catalog": Path("MassiveBinariesBlackHoles/main_mbhb_catalog.py"),
    "mbhb-fusion": Path("MassiveBinariesBlackHoles/main_mbhb_fusion.py"),
    "mbhb-visualization": Path("MassiveBinariesBlackHoles/main_visualization_mbhb.py"),
}


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="catpylisa", description="CATpyLISA entrypoint")
    parser.add_argument("--config", help="Path to config.yaml")

    subparsers = parser.add_subparsers(dest="command")

    config_parser = subparsers.add_parser("config", help="Manage configuration")
    config_subparsers = config_parser.add_subparsers(dest="config_command")

    config_subparsers.add_parser("show", help="Display the active configuration")

    init_parser = config_subparsers.add_parser("init", help="Create or overwrite a config file")
    init_parser.add_argument("--project-root", help="Project root to store in the config")
    init_parser.add_argument("--workdir", help="Work directory for data and generated files")
    init_parser.add_argument("--force", action="store_true", help="Overwrite an existing config file")

    workflow_parser = subparsers.add_parser("workflow", help="Display the documented workflow")
    workflow_parser.add_argument("--ensure-dirs", action="store_true", help="Create standard workflow directories")

    run_parser = subparsers.add_parser("run", help="Run a legacy scientific entrypoint")
    run_parser.add_argument(
        "target",
        nargs="?",
        choices=sorted([*LEGACY_RUNNERS, *LEGACY_SCRIPTS, *RUN_ALIASES]),
        help="Workflow target",
    )
    run_parser.add_argument(
        "--list",
        action="store_true",
        help="List the available legacy workflow targets and exit.",
    )
    run_parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print the resolved script path without executing it.",
    )
    run_parser.add_argument(
        "--preflight-only",
        action="store_true",
        help="Run prerequisite checks and exit without executing the workflow.",
    )
    run_parser.add_argument(
        "--skip-preflight",
        action="store_true",
        help="Execute the workflow without prerequisite checks.",
    )

    docs_parser = subparsers.add_parser("docs", help="Show local documentation UI entrypoint")
    docs_parser.add_argument("--build-dir", action="store_true", help="Print the generated HTML directory")
    docs_parser.add_argument("--source-dir", action="store_true", help="Print the documentation source directory")

    ui_parser = subparsers.add_parser("ui", help="Launch a local workflow control panel")
    ui_parser.add_argument("--host", default="127.0.0.1", help="Host interface to bind")
    ui_parser.add_argument("--port", type=int, default=8765, help="Port to bind")

    synthetic_parser = subparsers.add_parser(
        "synthetic", help="Write seeded synthetic GB/MBHB catalogues (no LDC or team data)"
    )
    synthetic_parser.add_argument("output", help="Directory to write (used as a workdir)")
    synthetic_parser.add_argument("--seed", type=int, default=20261229, help="Random seed (default: 20261229)")
    synthetic_parser.add_argument("--n-gb", type=int, default=200, help="Number of galactic binaries")
    synthetic_parser.add_argument("--n-mbhb", type=int, default=15, help="Number of MBHBs")

    doctor_parser = subparsers.add_parser("doctor", help="Audit the active workdir against workflow prerequisites")
    doctor_parser.add_argument(
        "--target",
        choices=sorted(DOCTOR_TARGETS),
        help="Restrict the audit to a single workflow target.",
    )
    doctor_parser.add_argument(
        "--fix",
        action="store_true",
        help="Create missing non-destructive directories declared as creatable by the workflow rules.",
    )
    doctor_parser.add_argument(
        "--explain",
        choices=sorted([*DOCTOR_TARGETS, *RUN_ALIASES]),
        help="Explain the prerequisite classification for a single workflow target and exit.",
    )

    return parser


def _load_or_exit(config_path: str | None) -> AppConfig:
    try:
        return load_config(config_path)
    except Exception as exc:
        raise SystemExit(str(exc)) from exc


def cmd_config_show(config_path: str | None) -> int:
    config = _load_or_exit(config_path)
    for key, value in config.as_dict().items():
        print(f"{key}: {value}")
    return 0


def cmd_config_init(args: argparse.Namespace) -> int:
    target_path = resolve_config_path(args.config)
    if target_path.exists() and not args.force:
        raise SystemExit(f"Config already exists at {target_path}. Use --force to overwrite it.")

    project_root = Path(args.project_root).expanduser().resolve() if args.project_root else Path.cwd().resolve()
    workdir = Path(args.workdir).expanduser().resolve() if args.workdir else project_root / "data"
    config = AppConfig(project_root=project_root, workdir=workdir, config_path=target_path)
    save_config(config)
    print(f"Wrote config to {target_path}")
    return 0


def cmd_workflow(args: argparse.Namespace) -> int:
    config = _load_or_exit(args.config)
    print(workflow_summary(config))
    if args.ensure_dirs:
        paths = [
            config.workdir,
            config.workdir / "Figures",
            config.workdir / "DATA_error_from_posterior",
            config.project_root / "docs" / "build" / "html",
        ]
        for path in paths:
            path.mkdir(parents=True, exist_ok=True)
            print(f"ensured: {path}")
    return 0


def cmd_docs(args: argparse.Namespace) -> int:
    config = _load_or_exit(args.config)
    docs_root = config.project_root / "docs"
    if args.source_dir:
        target = docs_root / "source"
    elif args.build_dir:
        target = docs_root / "build" / "html"
    else:
        target = docs_root / "build" / "html" / "index.html"
    print(target)
    return 0


def cmd_ui(args: argparse.Namespace) -> int:
    from .ui import start_ui_server

    config = load_config(args.config, create_default=True)
    server = start_ui_server(args.host, args.port, str(config.config_path))
    print(f"CATpyLISA UI available at http://{args.host}:{args.port}")
    print(f"Config: {config.config_path}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopping UI server.")
    finally:
        server.server_close()
    return 0


def _resolve_target_name(target: str) -> str:
    return RUN_ALIASES.get(target, target)


def _preflight_specs(target: str) -> list[CheckSpec]:
    return [CheckSpec(kind="dir", relpath=".", required=True, creatable=False), *TARGET_PREFLIGHTS.get(target, [])]


@dataclass(frozen=True)
class CheckResult:
    spec: CheckSpec
    path: Path
    exists: bool


def _evaluate_checks(config: AppConfig, target: str) -> list[CheckResult]:
    results: list[CheckResult] = []
    for spec in _preflight_specs(target):
        path = config.workdir if spec.relpath == "." else config.workdir / spec.relpath
        exists = path.is_dir() if spec.kind == "dir" else path.is_file()
        results.append(CheckResult(spec=spec, path=path, exists=exists))
    return results


def _format_status(result: CheckResult) -> str:
    if result.exists:
        return "OK"
    return "MISSING-REQUIRED" if result.spec.required else "MISSING-OPTIONAL"


def _describe_target(target: str) -> int:
    resolved_target = _resolve_target_name(target)
    print(f"Workflow: {resolved_target}")
    if target != resolved_target:
        print(f"Alias: {target}")
    source = WORKFLOW_SOURCE_FILES.get(resolved_target)
    if source:
        print(f"Source: {source}")
    print("Required:")
    for spec in _preflight_specs(resolved_target):
        if spec.relpath == "." or not spec.required:
            continue
        print(f"- {spec.kind}: {spec.relpath}")
    print("Optional:")
    optional_specs = [spec for spec in _preflight_specs(resolved_target) if spec.relpath != "." and not spec.required]
    if optional_specs:
        for spec in optional_specs:
            print(f"- {spec.kind}: {spec.relpath}")
    else:
        print("- none")
    explanation = WORKFLOW_EXPLANATIONS.get(resolved_target)
    if explanation:
        print(f"Why: {explanation}")
    return 0


def _apply_fixes(results: list[CheckResult]) -> list[Path]:
    created: list[Path] = []
    for result in results:
        if result.exists:
            continue
        if result.spec.kind == "dir" and result.spec.creatable:
            result.path.mkdir(parents=True, exist_ok=True)
            created.append(result.path)
    return created


def _run_preflight(config: AppConfig, target: str) -> int:
    results = _evaluate_checks(config, target)
    if not results:
        print(f"No preflight rules defined for {target}.")
        return 0

    missing: list[str] = []
    print(f"Preflight for {target}")
    for result in results:
        status = _format_status(result)
        qualifier = "required" if result.spec.required else "optional"
        print(f"- {result.spec.kind}: {result.path} [{status}] ({qualifier})")
        if not result.exists and result.spec.required:
            missing.append(f"{result.spec.kind}:{result.path}")

    if missing:
        raise SystemExit(
            f"Preflight failed for {target}. Missing prerequisites: {', '.join(missing)}"
        )
    return 0


def cmd_synthetic(args: argparse.Namespace) -> int:
    from .synthetic import write_synthetic_workdir

    manifest = write_synthetic_workdir(args.output, seed=args.seed, n_gb=args.n_gb, n_mbhb=args.n_mbhb)
    print(f"Synthetic catalogues written to {Path(args.output).resolve()} (seed {manifest['seed']}):")
    for rel, rows in manifest["files"].items():
        print(f"- {rel}: {rows} rows")
    print("- synthetic/MANIFEST.json: seed, sizes and units")
    return 0


def cmd_doctor(args: argparse.Namespace) -> int:
    if args.explain:
        return _describe_target(args.explain)

    config = _load_or_exit(args.config)
    targets = [args.target] if args.target else DOCTOR_TARGETS

    failures = 0
    created_dirs: list[Path] = []
    total_missing_required = 0
    total_missing_optional = 0
    print("CATpyLISA doctor")
    print(f"- config: {config.config_path}")
    print(f"- workdir: {config.workdir}")
    for target in targets:
        results = _evaluate_checks(config, target)
        if not results:
            print(f"\n[{target}] no rules")
            continue

        if args.fix:
            created_dirs.extend(_apply_fixes(results))
            results = _evaluate_checks(config, target)

        target_missing_required = 0
        target_missing_optional = 0
        print(f"\n[{target}]")
        for result in results:
            status = _format_status(result)
            qualifier = "required" if result.spec.required else "optional"
            creatable = "creatable" if result.spec.creatable and result.spec.kind == "dir" else "static"
            print(f"- {result.spec.kind}: {result.path} [{status}] ({qualifier}, {creatable})")
            if not result.exists:
                if result.spec.required:
                    target_missing_required += 1
                else:
                    target_missing_optional += 1

        if target_missing_required:
            failures += 1
        total_missing_required += target_missing_required
        total_missing_optional += target_missing_optional

    if created_dirs:
        print("\nFixed directories:")
        for path in created_dirs:
            print(f"- {path}")

    print("\nSummary:")
    print(f"- targets audited: {len(targets)}")
    print(f"- missing required: {total_missing_required}")
    print(f"- missing optional: {total_missing_optional}")
    print(f"- directories fixed: {len(created_dirs)}")

    if failures:
        raise SystemExit(f"Doctor found missing required prerequisites in {failures} workflow target(s).")
    return 0


@contextmanager
def _config_for_workflows(config_path: str | None) -> Iterator[None]:
    """Expose ``--config`` to the scientific modules through ``CATPYLISA_CONFIG``.

    The workflow scripts and the modules they import resolve their
    configuration themselves; without this, ``--config`` only reached the
    preflight checks.
    """
    if not config_path:
        yield
        return
    previous = os.environ.get(ENV_CONFIG_PATH)
    os.environ[ENV_CONFIG_PATH] = str(resolve_config_path(config_path))
    try:
        yield
    finally:
        if previous is None:
            os.environ.pop(ENV_CONFIG_PATH, None)
        else:
            os.environ[ENV_CONFIG_PATH] = previous


def cmd_run(args: argparse.Namespace) -> int:
    with _config_for_workflows(getattr(args, "config", None)):
        return _cmd_run(args)


def _cmd_run(args: argparse.Namespace) -> int:
    if args.list:
        for name in sorted([*LEGACY_RUNNERS, *LEGACY_SCRIPTS, *RUN_ALIASES]):
            print(name)
        return 0

    if not args.target:
        raise SystemExit("Missing run target. Use `python main.py run --list` to see available workflows.")

    resolved_target = _resolve_target_name(args.target)

    should_preflight = resolved_target in LEGACY_SCRIPTS and not args.skip_preflight and not args.dry_run
    if should_preflight:
        config = _load_or_exit(args.config)
        _run_preflight(config, resolved_target)
        if args.preflight_only:
            return 0
    elif args.preflight_only:
        config = _load_or_exit(args.config)
        _run_preflight(config, resolved_target)
        return 0

    if resolved_target in LEGACY_RUNNERS:
        module = import_module(LEGACY_RUNNERS[resolved_target])
        if not hasattr(module, "main"):
            raise SystemExit(f"Module {module.__name__} does not expose a main() function.")
        with temporary_workflow_overrides(resolved_target, getattr(args, "overrides", None)):
            result = module.main()
        return 0 if result is None else int(result)

    script_path = Path.cwd() / LEGACY_SCRIPTS[resolved_target]
    if args.dry_run:
        print(script_path)
        return 0

    script_dir = str(script_path.parent.resolve())
    old_argv = sys.argv[:]
    old_path = sys.path[:]
    try:
        sys.argv = [str(script_path)]
        if script_dir not in sys.path:
            sys.path.insert(0, script_dir)
        with temporary_workflow_overrides(resolved_target, getattr(args, "overrides", None)):
            runpy.run_path(str(script_path), run_name="__main__")
    finally:
        sys.argv = old_argv
        sys.path = old_path
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.command is None:
        parser.print_help()
        return 0

    if args.command == "config":
        if args.config_command == "show":
            return cmd_config_show(args.config)
        if args.config_command == "init":
            return cmd_config_init(args)
        raise SystemExit("Missing config subcommand. Use `config show` or `config init`.")

    if args.command == "workflow":
        return cmd_workflow(args)
    if args.command == "docs":
        return cmd_docs(args)
    if args.command == "ui":
        return cmd_ui(args)
    if args.command == "doctor":
        return cmd_doctor(args)
    if args.command == "synthetic":
        return cmd_synthetic(args)
    if args.command == "run":
        return cmd_run(args)

    raise SystemExit(f"Unknown command: {args.command}")


if __name__ == "__main__":
    sys.exit(main())
