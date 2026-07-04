from  catpylisa.gbs.gbeval import GBEval
import pandas as pd
from  catpylisa.gbs.Map_Sky import MapSky
import os
import yaml 

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")
print(f"Project root: {PROJECT_ROOT}")
print(f"Workdir: {WORKDIR}")

if __name__ == "__main__":
    """
    Main script for processing sky map data.

    This script performs the following:
    - Defines the working and output directories.
    - Sets the colormap to be used for visualizations.
    - Loads data from GBEval instances and external files.
    - Processes the data using methods from the MapSky class.
    """
    
    workdir = WORKDIR
    src_folder = workdir + "/Figures/Map_err/"
    if not os.path.exists(src_folder):
        os.makedirs(src_folder)
    cmap = "viridis"
    cmap_list = ["viridis", "plasma", "spring", "summer", "autumn", "winter", "cool"]

    submissions = ["apc-l2it", "Gee-moo", "eth", "msfc-montana", "erebor"]
    files = ["APC_full.csv", "GEE_full.csv", "ETH_full.csv", "USA_full.csv", "AEI_full.csv"]
    
    map_sky = MapSky(workdir, src_folder, cmap)
 
    #gb_data = {name: GBEval(name, workdir, submitted_noise=True) for name in submissions}
    csv_data = {name: pd.read_csv(f"{workdir}/DATA_error_from_posterior/{file}") for name, file in zip(submissions, files)}

    map_sky = MapSky(workdir, src_folder, cmap)
    """
    for name, gb_eval in gb_data.items():
        gb_eval.load_from_workspace()
        data = {
            "amp": gb_eval.sub_cat["Amplitude"],
            "ecl_lat": gb_eval.sub_cat["EclipticLatitude"],
            "ecl_lon": gb_eval.sub_cat["EclipticLongitude"],
            "ecl_lat_err": gb_eval.sub_cat["EclipticLatitude_error"],
            "ecl_lon_err": gb_eval.sub_cat["EclipticLongitude_error"]
        }
        map_sky.generate_amplitude_map(
            amp=data["amp"],
            ecl_lat=data["ecl_lat"],
            ecl_lon=data["ecl_lon"],
            ecl_lat_err=data["ecl_lat_err"],
            ecl_lon_err=data["ecl_lon_err"],
            file_suffix=name
        )
    """
    """
    for name, csv_data in csv_data.items():
        data = {
            "amp": csv_data["Amplitude"].to_numpy(),
            "ecl_lat": csv_data["lat"].to_numpy(),
            "ecl_lon": csv_data["lon"].to_numpy(),
            "ecl_lat_err": csv_data["Error_lat"].to_numpy(),
            "ecl_lon_err": csv_data["Error_lon"].to_numpy()
        }
        for cmapi in cmap_list:
            map_sky.set_cmap(cmapi)
            map_sky.generate_amplitude_map(
                amp=data["amp"],
                ecl_lat=data["ecl_lat"],
                ecl_lon=data["ecl_lon"],
                ecl_lat_err=data["ecl_lat_err"],
                ecl_lon_err=data["ecl_lon_err"],
                file_suffix=name
            )
    """    
    for name, data in csv_data.items():
        
        data_dict = {
            "amp": data["Amplitude"].to_numpy(),
            "ecl_lat": data["lat"].to_numpy(),
            "ecl_lon": data["lon"].to_numpy(),
            "ecl_lat_err": data["Error_lat"].to_numpy(),
            "ecl_lon_err": data["Error_lon"].to_numpy()
        }
        
        #for cmapi in cmap_list:
        #map_sky.set_cmap(cmap)
        map_sky.generate_healpy_map_with_zones(
            amp=data_dict["amp"],
            ecl_lat=data_dict["ecl_lat"],
            ecl_lon=data_dict["ecl_lon"],
            ecl_lat_err=data_dict["ecl_lat_err"],
            ecl_lon_err=data_dict["ecl_lon_err"],
            file_suffix=name)
       
