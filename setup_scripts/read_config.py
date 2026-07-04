import os
import yaml

def load_config():
    """
    Load the configuration from the YAML file.
    """
    base_dir = os.getenv("CATpyLISA_BASEDIR", os.getcwd())
    config_file = os.path.join(base_dir, "config.yaml")

    if not os.path.exists(config_file):
        raise FileNotFoundError(f"Configuration file not found at {config_file}. Please run the initialization script.")
    
    with open(config_file, "r") as f:
        config = yaml.safe_load(f)
    
    return config

def print_config():
    """
    Print the loaded configuration for verification.
    """
    config = load_config()
    print(f"Base Directory: {config['base_dir']}")
    print(f"Data Directory: {config['data_dir']}")
    print(f"Default File: {config['default_file']}")

if __name__ == "__main__":
    print_config()

