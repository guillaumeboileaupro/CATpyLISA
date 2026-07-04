import yaml
import os

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "config.yaml")

def setup_project():
    """
    Detects the current project directory and asks the user for the workdir path.
    Updates the configuration file accordingly.
    """
    project_path = os.path.dirname(os.path.abspath(__file__))
    
    print("Please enter the path where your data (WORKDIR) is stored.")
    workdir_path = input("WORKDIR path (default is inside the project): ").strip()

    if not workdir_path:
        workdir_path = os.path.join(project_path, "data")

    config = {
        "project_root": project_path,
        "workdir": workdir_path    }

    with open(CONFIG_FILE, "w", encoding="utf-8") as file:
        yaml.dump(config, file)

    print(f"Configuration updated: \n - Project root: {project_path} \n - Workdir: {workdir_path}")

setup_project()
