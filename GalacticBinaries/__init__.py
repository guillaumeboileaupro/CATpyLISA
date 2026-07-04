from .gbeval import GBEval

__all__ = ['GBEval']
import os 
import yaml
import numpy as np
import sys
import pandas as pd
import matplotlib.pyplot as plt
from lisacattools import HPhist

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")
print(f"Project root: {PROJECT_ROOT}")
print(f"Workdir: {WORKDIR}")


def main():
    print("Galactic Binaries Evaluation is running.")
    workdir = WORKDIR
    gb_gee = GBEval('Gee-moo', workdir, submitted_noise=True)
    
    gb_gee.load_from_workspace()
    pdf = gb_gee.get_pdf(i_inj=None, i_sub=1, full_chain=True)
    print(pdf)
    sys.exit()

    if 0:
        samples_list = list()
        for i_sub in range(len(gb_apc.sub_cat)):
            pdf = gb_apc.get_pdf(i_sub=i_sub)
            if pdf is not None:
                names = list(pdf.dtype.names).copy()
                names[names.index("EclipticLatitude")] = "Ecliptic Latitude"
                names[names.index("EclipticLongitude")] = "Ecliptic Longitude"
                pdf.dtype.names = names
                pdf = pd.DataFrame(pdf)
                samples_list.append(pdf[["Ecliptic Latitude", "Ecliptic Longitude"]])
            else:
                print('missing', i_sub)

        all_sources = pd.concat(samples_list)
        nside = 64
        hpmap = HPhist(all_sources, nside)
        fig = plt.figure(figsize=(8, 6), dpi=100)
        ax = plt.axes([0.05, 0.05, 0.9, 0.9], projection="geo degrees mollweide")
        ax.grid()
        ax.imshow_hpx(np.log10(hpmap + 1), cmap="plasma")

    max_olap = np.array(gb_usa.get_max_overlap())
    issue = (max_olap == 0) & (gb_usa.inj_cat["snr"] > 100)
    idx = np.where(issue)
    print(gb_usa.inj_cat[issue])

if __name__ == '__main__':
    main()
