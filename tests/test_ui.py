from pathlib import Path
import json

from catpylisa.ui import execute_ui_action, render_ui_page


def test_ui_save_config_and_render(tmp_path: Path) -> None:
    config_path = tmp_path / "config.yaml"
    project_root = tmp_path / "project"
    workdir = tmp_path / "workdir"

    config, result = execute_ui_action(
        {
            "action": "save-config",
            "config_path": str(config_path),
            "project_root": str(project_root),
            "workdir": str(workdir),
        }
    )

    assert result is not None
    assert result.success is True
    assert config.config_path == config_path.resolve()

    html = render_ui_page(config, result, {}, host="127.0.0.1", port=8765)
    assert "CATpyLISA User Interface" in html
    assert "Run workflow" in html


def test_ui_run_dry_run(tmp_path: Path) -> None:
    config_path = tmp_path / "config.yaml"
    project_root = tmp_path
    workdir = tmp_path / "workdir"

    config, result = execute_ui_action(
        {
            "action": "run",
            "config_path": str(config_path),
            "project_root": str(project_root),
            "workdir": str(workdir),
            "run_target": "gb-fusion",
            "dry_run": "on",
        }
    )

    assert config.project_root == project_root.resolve()
    assert result is not None
    assert result.success is True
    assert "GalacticBinaries/main_fusion.py" in result.output


def test_ui_collects_scientific_fields_in_render(tmp_path: Path) -> None:
    config_path = tmp_path / "config.yaml"
    config, result = execute_ui_action(
        {
            "action": "save-config",
            "config_path": str(config_path),
            "project_root": str(tmp_path),
            "workdir": str(tmp_path / "workdir"),
            "run_target": "gb-fusion",
            "science__nstd_values": "5,2",
        }
    )

    html = render_ui_page(
        config,
        result,
        {"run_target": "gb-fusion", "science__nstd_values": "5,2"},
        host="127.0.0.1",
        port=8765,
    )
    assert "Launch parameters" in html
    assert "STD levels" in html
    assert "Galactic Binary Fusion" in html
    assert "Scientific data explorer" in html
    assert "Scientific parameter guide" in html


def test_ui_renders_scientific_products(tmp_path: Path) -> None:
    config_path = tmp_path / "config.yaml"
    output_dir = tmp_path / "workdir" / "Figures" / "Fusion"
    output_dir.mkdir(parents=True)
    product = output_dir / "resume.csv"
    product.write_text("x\n", encoding="utf-8")

    config, result = execute_ui_action(
        {
            "action": "save-config",
            "config_path": str(config_path),
            "project_root": str(tmp_path),
            "workdir": str(tmp_path / "workdir"),
        }
    )

    html = render_ui_page(
        config,
        result,
        {"page": "explore", "run_target": "gb-fusion"},
        host="127.0.0.1",
        port=8765,
    )
    assert "Scientific products" in html
    assert "resume.csv" in html


def test_ui_renders_science_inventory(tmp_path: Path) -> None:
    config_path = tmp_path / "config.yaml"
    project_root = tmp_path / "project"
    (project_root / "GalacticBinaries").mkdir(parents=True)
    (project_root / "MassiveBinariesBlackHoles").mkdir(parents=True)
    (project_root / "GalacticBinaries" / "Demo_analysis_notebook.ipynb").write_text(
        '{"cells":[{"cell_type":"markdown","source":["# Demo Notebook"]}],"metadata":{},"nbformat":4,"nbformat_minor":5}',
        encoding="utf-8",
    )
    (project_root / "GalacticBinaries" / "main_demo.py").write_text(
        'def main():\n    """Demo scientific main."""\n    return 0\n',
        encoding="utf-8",
    )
    (project_root / "GalacticBinaries" / "Demo.py").write_text(
        'class DemoProcessor:\n    pass\n',
        encoding="utf-8",
    )

    config, result = execute_ui_action(
        {
            "action": "save-config",
            "config_path": str(config_path),
            "project_root": str(project_root),
            "workdir": str(tmp_path / "workdir"),
        }
    )

    html = render_ui_page(config, result, {"page": "docs"}, host="127.0.0.1", port=8765)
    assert "Scientific notebooks" in html
    assert "Demo Notebook" in html
    assert "main_demo.py" in html
    assert "DemoProcessor" in html


def test_ui_explorer_filters_and_previews_csv(tmp_path: Path) -> None:
    config_path = tmp_path / "config.yaml"
    project_root = tmp_path / "project"
    workdir = tmp_path / "workdir"
    (project_root / "GalacticBinaries").mkdir(parents=True)
    (project_root / "MassiveBinariesBlackHoles").mkdir(parents=True)
    (project_root / "GalacticBinaries" / "main_fusion.py").write_text(
        "Nb_std = [5, 3]\nParams_sets = [['Frequency'], ['Frequency', 'Amplitude']]\n",
        encoding="utf-8",
    )
    (project_root / "GalacticBinaries" / "Fusion_analysis_notebook.ipynb").write_text(
        '{"cells":[{"cell_type":"markdown","source":["# Fusion Notes\\n","Overlap and Frequency review."]}],"metadata":{},"nbformat":4,"nbformat_minor":5}',
        encoding="utf-8",
    )
    data_dir = workdir / "Figures" / "Fusion"
    data_dir.mkdir(parents=True)
    csv_path = data_dir / "AEI_USA_Frequency.csv"
    csv_path.write_text("Frequency,Amplitude\n1.0,2.0\n", encoding="utf-8")

    config, result = execute_ui_action(
        {
            "action": "save-config",
            "config_path": str(config_path),
            "project_root": str(project_root),
            "workdir": str(workdir),
        }
    )

    html = render_ui_page(
        config,
        result,
        {
            "page": "explore",
            "run_target": "gb-fusion",
            "explore_workflow": "gb-fusion",
            "explore_category": "overlap-fusion",
            "explore_team": "AEI",
            "explore_parameter": "Frequency",
            "explore_asset": str(csv_path.resolve()),
        },
        host="127.0.0.1",
        port=8765,
    )
    assert "Preview result" in html
    assert "AEI_USA_Frequency.csv" in html
    assert "Frequency" in html
    assert "Assignments detected in the workflow source" in html
    assert "Fusion_analysis_notebook.ipynb" in html
    assert "Plot components" in html


def test_ui_explorer_renders_component_multiselect(tmp_path: Path) -> None:
    config_path = tmp_path / "config.yaml"
    project_root = tmp_path / "project"
    workdir = tmp_path / "workdir"
    (project_root / "GalacticBinaries").mkdir(parents=True)
    component_plot = workdir / "Figures" / "Residual" / "DGB_VGB_MBHb_plot.png"
    component_plot.parent.mkdir(parents=True)
    component_plot.write_bytes(b"png")

    config, result = execute_ui_action(
        {
            "action": "save-config",
            "config_path": str(config_path),
            "project_root": str(project_root),
            "workdir": str(workdir),
        }
    )

    html = render_ui_page(
        config,
        result,
        {"page": "explore", "run_target": "gb-fusion"},
        host="127.0.0.1",
        port=8765,
    )
    assert 'id="explore_components"' in html
    assert 'multiple size="6"' in html
    assert ">DGB<" in html
    assert ">VGB<" in html
    assert ">MBHB<" in html


def test_ui_submission_deposit_creates_manifest_and_copies_files(tmp_path: Path) -> None:
    config_path = tmp_path / "config.yaml"
    project_root = tmp_path / "project"
    workdir = tmp_path / "workdir"
    project_root.mkdir()
    workdir.mkdir()
    catalog = tmp_path / "catalog_gb.h5"
    catalog.write_text("demo", encoding="utf-8")

    config, result = execute_ui_action(
        {
            "action": "deposit-submission",
            "config_path": str(config_path),
            "project_root": str(project_root),
            "workdir": str(workdir),
            "submission_template": "gb-apc-new-h5",
            "submission_team": "APC",
            "submission_name": "run_01",
            "submission__catalog_h5": str(catalog),
            "submission_notes": "test deposit",
        }
    )

    assert result is not None
    assert result.success is True
    deposit_root = workdir / "submission_deposits" / "galactic_binaries" / "APC" / "run_01"
    manifest_path = deposit_root / "manifest.json"
    copied_catalog = deposit_root / "files" / "catalog_gb.h5"
    assert manifest_path.exists()
    assert copied_catalog.exists()
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["template"] == "gb-apc-new-h5"
    assert manifest["team_code"] == "APC"
    assert manifest["submission_name"] == "run_01"

    html = render_ui_page(config, result, {"page": "submission"}, host="127.0.0.1", port=8765)
    assert "Submission deposit form" in html
    assert "Expected format" in html


def test_ui_submission_deposit_requires_noise_file_when_submitted_noise_is_selected(tmp_path: Path) -> None:
    config_path = tmp_path / "config.yaml"
    project_root = tmp_path / "project"
    workdir = tmp_path / "workdir"
    project_root.mkdir()
    workdir.mkdir()
    catalog = tmp_path / "catalog_gb.h5"
    catalog.write_text("demo", encoding="utf-8")

    _, result = execute_ui_action(
        {
            "action": "deposit-submission",
            "config_path": str(config_path),
            "project_root": str(project_root),
            "workdir": str(workdir),
            "submission_template": "gb-apc-new-h5",
            "submission_team": "APC",
            "submission_name": "run_02",
            "submission_noise_mode": "submitted",
            "submission__catalog_h5": str(catalog),
        }
    )

    assert result is not None
    assert result.success is False
    assert "noise_pars.npy file" in result.output
