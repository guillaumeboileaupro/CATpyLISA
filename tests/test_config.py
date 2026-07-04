from pathlib import Path

from catpylisa.config import AppConfig, load_config, save_config


def test_save_and_load_config(tmp_path: Path) -> None:
    config_path = tmp_path / "config.yaml"
    config = AppConfig(project_root=tmp_path / "project", workdir=tmp_path / "work", config_path=config_path)

    save_config(config)
    loaded = load_config(config_path)

    assert loaded.project_root == (tmp_path / "project").resolve()
    assert loaded.workdir == (tmp_path / "work").resolve()
    assert loaded.config_path == config_path.resolve()
