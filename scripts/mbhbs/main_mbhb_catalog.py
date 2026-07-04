import os
import yaml
import numpy as np
import pandas as pd
from catpylisa.mbhbs.mbhb_catalog_handler import MBHBCatalogHandler

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

def main():

    savedata_path = os.path.join(WORKDIR, f"DATA_error_from_posterior/")
    handler = MBHBCatalogHandler(WORKDIR, savedata_path)

    handler.load_catalog("APC", ['apc-l2it'])
    handler.load_catalog("USA", ['msfc-montana'])
    handler.load_catalog("AEI", ['erebor'])
    handler.load_catalog("GEE", ['Gee-moo'])

    handler.save_catalog("APC")
    handler.save_catalog("USA")
    handler.save_catalog("AEI")
    handler.save_catalog("GEE")

    fake_catalog_name = "FAKE"
    fake_data = pd.DataFrame({
        "Deltat": np.random.rand(10),
        "dist": np.random.rand(10) * 1000,
        "beta": np.random.rand(10) * 90,
        "lambda": np.random.rand(10) * 360,
        "inc": np.random.rand(10) * 180,
        "m1": np.random.rand(10) * 50,
        "m2": np.random.rand(10) * 50,
        "phi": np.random.rand(10) * np.pi,
        "psi": np.random.rand(10) * np.pi,
        "chi1": np.random.rand(10),
        "chi2": np.random.rand(10),
        "SNR": np.random.rand(10) * 100
    })
    handler.catalog_data[fake_catalog_name] = fake_data

    injection_params = {
        "injected_param1": np.random.rand(len(fake_data)),
        "injected_param2": np.random.rand(len(fake_data)) * 10
    }
    handler.inject_parameters(fake_catalog_name, injection_params)

    handler.save_catalog(fake_catalog_name)

    handler.load_injection_catalog()

    new_binaries = [
        {
            'Deltat': 0.5, 'dist': 1000, 'beta': 45, 'lambda': 180, 'inc': 90, 'm1': 20, 'm2': 15,
            'phi': 1.57, 'psi': 0.78, 'chi1': 0.9, 'chi2': 0.8,
            'Error_Deltat': 0, 'Error_dist': 0, 'Error_beta': 0, 'Error_lambda': 0,
            'Error_inc': 0, 'Error_m1': 0, 'Error_m2': 0, 'Error_phi': 0, 'Error_psi': 0,
            'Error_chi1': 0, 'Error_chi2': 0, 'SNR': 10000
        }
    ]
    handler.add_to_injection_catalog(new_binaries)

    handler.save_injection_catalog()

    print("Tests completed, catalogs have been loaded, modified, and saved successfully.")

if __name__ == "__main__":
    main()

