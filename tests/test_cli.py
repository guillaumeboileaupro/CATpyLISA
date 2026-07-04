from pathlib import Path

from catpylisa.cli import main
from catpylisa.config import AppConfig, load_config, save_config


def test_cli_config_init_creates_config(tmp_path: Path) -> None:
    config_path = tmp_path / "config.yaml"

    exit_code = main([
        "--config",
        str(config_path),
        "config",
        "init",
        "--project-root",
        str(tmp_path / "project"),
        "--workdir",
        str(tmp_path / "workdir"),
    ])

    assert exit_code == 0
    config = load_config(config_path)
    assert config.project_root == (tmp_path / "project").resolve()
    assert config.workdir == (tmp_path / "workdir").resolve()


def test_cli_run_gb_fusion_dry_run(capsys) -> None:
    exit_code = main(["run", "gb-fusion", "--dry-run"])

    assert exit_code == 0
    output = capsys.readouterr().out.strip()
    assert output.endswith("GalacticBinaries/main_fusion.py")


def test_cli_run_mbhb_fusion_dry_run(capsys) -> None:
    exit_code = main(["run", "mbhb-fusion", "--dry-run"])

    assert exit_code == 0
    output = capsys.readouterr().out.strip()
    assert output.endswith("MassiveBinariesBlackHoles/main_mbhb_fusion.py")


def test_cli_run_list(capsys) -> None:
    exit_code = main(["run", "--list"])

    assert exit_code == 0
    output = capsys.readouterr().out
    assert "gb-fusion" in output
    assert "mbhb-fusion" in output


def test_cli_run_alias_dry_run(capsys) -> None:
    exit_code = main(["run", "production-gb-fusion", "--dry-run", "--skip-preflight"])

    assert exit_code == 0
    output = capsys.readouterr().out.strip()
    assert output.endswith("GalacticBinaries/main_fusion.py")


def test_cli_preflight_only_for_gb_fusion(tmp_path: Path, capsys) -> None:
    workdir = tmp_path / "workdir"
    posterior = workdir / "DATA_error_from_posterior"
    posterior.mkdir(parents=True)
    (workdir / "Figures").mkdir(parents=True)
    for name in ["APC_full.csv", "USA_full.csv", "ETH_full.csv", "AEI_full.csv", "GEE_full.csv", "Full_SNR_reduce.csv"]:
        (posterior / name).write_text("x\n", encoding="utf-8")

    config_path = tmp_path / "config.yaml"
    save_config(AppConfig(project_root=tmp_path, workdir=workdir, config_path=config_path))

    exit_code = main(["--config", str(config_path), "run", "gb-fusion", "--preflight-only"])

    assert exit_code == 0
    output = capsys.readouterr().out
    assert "Preflight for gb-fusion" in output
    assert "MISSING-REQUIRED" not in output


def test_cli_preflight_optional_missing_does_not_fail(tmp_path: Path, capsys) -> None:
    workdir = tmp_path / "workdir"
    posterior = workdir / "DATA_error_from_posterior"
    posterior.mkdir(parents=True)
    (workdir / "Figures").mkdir(parents=True)
    for name in ["APC_full.csv", "USA_full.csv", "ETH_full.csv", "AEI_full.csv", "GEE_full.csv"]:
        (posterior / name).write_text("x\n", encoding="utf-8")

    config_path = tmp_path / "config.yaml"
    save_config(AppConfig(project_root=tmp_path, workdir=workdir, config_path=config_path))

    exit_code = main(["--config", str(config_path), "run", "gb-visualization", "--preflight-only"])

    assert exit_code == 0
    output = capsys.readouterr().out
    assert "MISSING-OPTIONAL" in output


def test_cli_doctor_target_ok(tmp_path: Path, capsys) -> None:
    workdir = tmp_path / "workdir"
    figures = workdir / "Figures"
    figures.mkdir(parents=True)
    (workdir / "LDC2_sangria_training_v2.h5").write_text("stub", encoding="utf-8")

    config_path = tmp_path / "config.yaml"
    save_config(AppConfig(project_root=tmp_path, workdir=workdir, config_path=config_path))

    exit_code = main(["--config", str(config_path), "doctor", "--target", "mbhb-fusion"])

    assert exit_code == 0
    output = capsys.readouterr().out
    assert "CATpyLISA doctor" in output
    assert "[mbhb-fusion]" in output
    assert "[OK]" in output
    assert "Summary:" in output
    assert "- missing required: 0" in output


def test_cli_doctor_explain(capsys) -> None:
    exit_code = main(["doctor", "--explain", "gb-fusion"])

    assert exit_code == 0
    output = capsys.readouterr().out
    assert "Workflow: gb-fusion" in output
    assert "Required:" in output
    assert "Why:" in output


def test_cli_doctor_explain_alias(capsys) -> None:
    exit_code = main(["doctor", "--explain", "production-gb-fusion"])

    assert exit_code == 0
    output = capsys.readouterr().out
    assert "Workflow: gb-fusion" in output
    assert "Alias: production-gb-fusion" in output


def test_cli_doctor_target_fails_when_missing(tmp_path: Path) -> None:
    workdir = tmp_path / "workdir"
    workdir.mkdir(parents=True)
    config_path = tmp_path / "config.yaml"
    save_config(AppConfig(project_root=tmp_path, workdir=workdir, config_path=config_path))

    try:
        main(["--config", str(config_path), "doctor", "--target", "mbhb-fusion"])
    except SystemExit as exc:
        assert "Doctor found missing required prerequisites" in str(exc)
    else:
        raise AssertionError("doctor should fail when required inputs are missing")


def test_cli_doctor_fix_creates_directories_only(tmp_path: Path, capsys) -> None:
    workdir = tmp_path / "workdir"
    workdir.mkdir(parents=True)
    config_path = tmp_path / "config.yaml"
    save_config(AppConfig(project_root=tmp_path, workdir=workdir, config_path=config_path))

    try:
        main(["--config", str(config_path), "doctor", "--target", "mbhb-visualization", "--fix"])
    except SystemExit as exc:
        assert "Doctor found missing required prerequisites" in str(exc)
    else:
        raise AssertionError("doctor should still fail when required files are missing")

    output = capsys.readouterr().out
    assert "Fixed directories:" in output
    assert "Summary:" in output
    assert (workdir / "Figures").is_dir()
    assert not (workdir / "LDC2_sangria_training_v2.h5").exists()


def test_cli_ui_help(capsys) -> None:
    try:
        main(["ui", "--help"])
    except SystemExit as exc:
        assert exc.code == 0
    else:
        raise AssertionError("ui --help should exit through argparse")

    output = capsys.readouterr().out
    assert "catpylisa ui" in output
    assert "--host HOST" in output
