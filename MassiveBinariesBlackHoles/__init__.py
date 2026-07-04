# __init__.py for mbhbeval module

from .mbhbeval import MBHBEval

#from .mbhbeval import waveform_params_smbh

#from .mbhbeval import load_submission, get_pdf, get_snr

__all__ = ['MBHBEval']#, 'waveform_params_smbh', 'load_submission', 'get_pdf', 'get_snr']

import sys
import pandas as pd
import matplotlib.pyplot as plt
from lisacattools import HPhist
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

# Encapsuler la logique dans une fonction main
def main():



    workdir = WORKDIR
    #"/home/maude/data/LDC/sangria/evaluation"
    #mbhb_gee = MBHBEval('Gee-moo', workdir, submitted_noise=True)
    #mbhb_gee.load_from_workspace()

    #sys.exit()
    #mbhb_aei = MBHBEval('erebor', workdir, submitted_noise=True)
    #mbhb_aei.load_from_workspace()

    #mbhb_usa = MBHBEval('msfc-montana', workdir, submitted_noise=True)
    #mbhb_usa.load_from_workspace()
    
    src_apc_data = "/apc-l2it/APC_L2IT_noise_MBHBs/Noise_MBHBs/"
    mbhb_apc = MBHBEval('apc-l2it', workdir+src_apc_data, submitted_noise=True)
    mbhb_apc.load_from_workspace()
    
    #mbhb_aei = MBHBEval('erebor', workdir, submitted_noise=True)
    #mbhb_aei.load_from_workspace()
    #sub = mbhb_aei.df_to_catsub()
    #inj = mbhb_aei.df_to_catinj()
    #noi = mbhb_aei.noise
    #
    #match = mbhb_apc.make_match()
    
    print(mbhb_apc.get_pdf(i_sub=0))
    mbhb_apc.load_from_workspace()
    #mbhb_usa = MBHBEval('msfc-montana', workdir, submitted_noise=True)
   
    #print(mbhb_usa.get_pdf(i_sub=0))
    #mbhb_erebor = MBHBEval('erebor', workdir, submitted_noise=True)
    #print(mbhb_erebor.get_pdf(i_sub=0))
    sys.exit()
    #gb_eth = MBHBEval('eth', workdir, submitted_noise=True)
    #print(mbhb_apc.sub_cat)
    #print(mbhb_apc.get_pdf(i_sub=0))
    #print(mbhb_apc)
    #print(mbhb_usa.get_pdf(i_sub=0))
    plt.ion()
    Mass = np.linspace(0.5e6,6.5e6, 1000)
    fig = plt.figure(figsize=(15, 10))
    plt.plot(Mass, Mass, c='k', label = r'$M_1=M_2$')
    plt.scatter(mbhb_apc.inj_cat['mass_1'], mbhb_apc.inj_cat['mass_2'], marker='x', color='k', label='Injection' + " Nb: " + str(len(mbhb_apc.inj_cat['mass_1'])))
    plt.scatter(mbhb_apc.sub_cat['mass_1'], mbhb_apc.sub_cat['mass_2'], marker='x', color='b', label=mbhb_apc.team + " Nb: " + str(len(mbhb_apc.sub_cat['mass_1'])))
    plt.scatter(mbhb_usa.sub_cat['Mass 1'], mbhb_usa.sub_cat['Mass 2'], marker='x', color='r', label=mbhb_usa.team + " Nb: " + str(len(mbhb_usa.sub_cat['Mass 1'])))
    plt.scatter(mbhb_erebor.sub_cat['m1'], mbhb_erebor.sub_cat['m2'], marker='x', color='g', label=mbhb_erebor.team + " Nb: " + str(len(mbhb_erebor.sub_cat['m1'])))
    plt.grid(True, which="both", ls="-")
    #plt.xscale('log')
    #plt.yscale('log')
    plt.xlabel(r'$M_1[M_{\odot}]$')
    plt.ylabel(r'$M_2[M_{\odot}]$')
    plt.legend()
    #plt.savefig(srcsave + '/Figure/' + save_string + '.png')
    plt.show()
    
    fig = plt.figure(figsize=(15, 10))
    plt.scatter(mbhb_apc.inj_cat['EclipticLatitude'], mbhb_apc.inj_cat['EclipticLongitude'], marker='x', color='k', label='Injection' + " Nb: " + str(len(mbhb_apc.inj_cat['mass_1'])))
    plt.scatter(mbhb_apc.sub_cat['EclipticLatitude'], mbhb_apc.sub_cat['EclipticLongitude'], marker='x', color='b', label=mbhb_apc.team + " Nb: " + str(len(mbhb_apc.sub_cat['mass_1'])))
    plt.scatter(mbhb_usa.sub_cat['Ecliptic Latitude'], mbhb_usa.sub_cat['Ecliptic Longitude'], marker='x', color='r', label=mbhb_usa.team + " Nb: " + str(len(mbhb_usa.sub_cat['Mass 1'])))
    plt.scatter(mbhb_erebor.sub_cat['beta'], mbhb_erebor.sub_cat['lambda'], marker='x', color='g', label=mbhb_erebor.team + " Nb: " + str(len(mbhb_erebor.sub_cat['m1'])))
    plt.grid(True, which="both", ls="-")
    #plt.xscale('log')
    #plt.yscale('log')
    plt.xlabel(r'Ecliptic Latitude')
    plt.ylabel(r'Ecliptic Longitude')
    plt.legend()
    #plt.savefig(srcsave + '/Figure/' + save_string + '.png')
    plt.show()
    
    fig = plt.figure(figsize=(15, 10))
    plt.scatter(mbhb_apc.inj_cat['Spin1'], mbhb_apc.inj_cat['Spin2'], marker='x', color='k', label='Injection' + " Nb: " + str(len(mbhb_apc.inj_cat['mass_1'])))
    plt.scatter(mbhb_apc.sub_cat['ProjectedSpin1'], mbhb_apc.sub_cat['ProjectedSpin2'], marker='x', color='b', label=mbhb_apc.team + " Nb: " + str(len(mbhb_apc.sub_cat['mass_1'])))
    plt.scatter(mbhb_usa.sub_cat['Spin 1'], mbhb_usa.sub_cat['Spin 2'], marker='x', color='r', label=mbhb_usa.team + " Nb: " + str(len(mbhb_usa.sub_cat['Mass 1'])))
    plt.scatter(mbhb_erebor.sub_cat['a1'], mbhb_erebor.sub_cat['a2'], marker='x', color='g', label=mbhb_erebor.team + " Nb: " + str(len(mbhb_erebor.sub_cat['m1'])))
    plt.grid(True, which="both", ls="-")
    #plt.xscale('log')
    #plt.yscale('log')
    plt.xlabel(r'$M_1[M_{\odot}]$')
    plt.ylabel(r'$M_2[M_{\odot}]$')
    plt.legend()
    #plt.savefig(srcsave + '/Figure/' + save_string + '.png')
    plt.show()
    
    
if __name__ == '__main__':
    main()           
