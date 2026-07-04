import yaml
import os

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "config.yaml")

with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)

PROJECT_ROOT = config.get("project_root") or os.path.dirname(os.path.abspath(__file__))

print(f"Project root directory: {PROJECT_ROOT}")
