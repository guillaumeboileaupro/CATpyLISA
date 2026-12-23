from pathlib import Path

from catpylisa.config import AppConfig, resolve_config_path, save_config


CONFIG_FILE = resolve_config_path()


def setup_project() -> None:
    project_path = Path(__file__).resolve().parent

    print("Please enter the path where your data (WORKDIR) is stored.")
    workdir_path = input("WORKDIR path (default is inside the project): ").strip()

    if not workdir_path:
        workdir = project_path / "data"
    else:
        workdir = Path(workdir_path).expanduser().resolve()

    config = AppConfig(
        project_root=project_path,
        workdir=workdir,
        config_path=CONFIG_FILE,
    )
    save_config(config)

    print(f"Configuration updated:\n - Config file: {CONFIG_FILE}\n - Project root: {project_path}\n - Workdir: {workdir}")


if __name__ == "__main__":
    setup_project()
