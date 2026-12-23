import copy
import glob
import numpy as np
import numpy.lib.recfunctions as recf
import matplotlib.pyplot as plt
import os, re
import h5py
import sys
import pandas as pd
import pickle
import yaml
import ldc.io.hdf5 as hdfio

from scipy.interpolate import interp1d
from ldc.waveform.imrphenomD import pyIMRPhenomD
from ldc.lisa.noise import AnalyticNoise
from ldc.common.series import XYZ2AET, TDI, FrequencySeries
from ldc.common.tools import compute_tdi_snr
from ldc.common.tools import window
from ldc.waveform.fastGB import FastGB
from .mbhb_waveforms import fast_bhb_or_placeholder, make_fast_bhb, rename_as_lisabeta
from lisacattools.catalog import GWCatalogs, GWCatalogType
from scipy.interpolate import InterpolatedUnivariateSpline as spline
from tqdm import tqdm
import logging
import warnings
logging.getLogger("lisacattools").setLevel(logging.ERROR)
warnings.filterwarnings("ignore", category=RuntimeWarning)
logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")

from ..config import legacy_config_file
CONFIG_FILE = str(legacy_config_file())  # same file as before the src/ move: <project root>/config.yaml
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

pc = 3.086e16

waveform_params_smbh = {
    "minf": 1e-5,
    "maxf": 0.1,
    "t0": 0.0,
    "timetomerger_max": 1.0,
    "fend": None,
    "tmin": None,
    "tmax": 1.0,
    "phiref": 0.0,
    "fref_for_phiref": 0.0,
    "tref": 0.0,
    "fref_for_tref": 0.0,
    "force_phiref_fref": True,
    "toffset": 0.0,
    "modes": None,
    "TDI": "TDIAET",
    "acc": 1e-4,
    "order_fresnel_stencil": 0,
    "approximant": "IMRPhenomD",
    "LISAconst": "Proposal",
    "responseapprox": "full",
    "frozenLISA": False,
    "TDIrescaled": False,
    "LISAnoise": {
        "InstrumentalNoise": "SciRDv1",
        "WDbackground": True,
        "WDduration" : 1.0,
        "lowf_add_pm_noise_f0": 0.0,
        "lowf_add_pm_noise_alpha": 2.0
    }
}


def download(fn):
    """
    Downloads a file from a predefined URL and extracts it if necessary.

    Parameters:
    ----------
    fn : str
        The filename or directory where the file will be downloaded.
    """
    dirname = os.path.dirname(fn)
    basename = os.path.basename(fn)

    url = dict({'LDC2_sangria_training_v2.h5':'https://lisa-ldc.lal.in2p3.fr/media/uploads/LDC2_sangria_training_v2.h5',
                'lejeune-ldc2a-training-gb-new.yaml':'https://lisa-ldc.lal.in2p3.fr/media/uploads/submission/lejeune-ldc2a-training-gb-new.yaml',
                'pdf-new':'https://lisa-ldc.lal.in2p3.fr/media/uploads/submission/pdf-new.tar.gz',
                'UCB.h5':'https://lisa-ldc.lal.in2p3.fr/media/uploads/submission/MSFC-Montana_12mo_catalog.tgz',
                'APC_L2IT_sangria-noise.csv':'https://lisa-ldc.lal.in2p3.fr/media/uploads/submission/APC_L2IT_noise_MBHBs.tar.gz',
                'APC_L2IT-ldc2a-mbhb.yaml':'https://lisa-ldc.lal.in2p3.fr/media/uploads/submission/APC_L2IT_noise_MBHBs.tar.gz',
                'Chain':'https://lisa-ldc.lal.in2p3.fr/media/uploads/submission/Chain.tar.xz',
                'ETH-LDC2-sangria-training-v2-training-gb-cut.yaml':'https://lisa-ldc.lal.in2p3.fr/media/uploads/submission/ETH-LDC2-sangria-training-v2-training-gb-cut.yaml',
                })
    o = os.path.join(dirname, url[basename].split('/')[-1])
    os.system(f'wget {url[basename]} -O {o}')
    if o[-2:]=='gz':
        os.system(f"tar -xzf {o} -C {fn}")


def mbhb_data(sangria_fn, team, workdir):
    """
    Loads TDI data and computes MBHB signals for a specific team.

    Parameters:
    ----------
    sangria_fn : str
        Path to the sangria dataset.
    team : str
        Name of the team to process data for.
    workdir : str
        Working directory for saving results.

    Returns:
    -------
    tuple
        A_data, E_data, and T_data arrays containing TDI data.
    """
    tdidata = TDI.load(sangria_fn, "obs/tdi")
    dt = tdidata.X.attrs["dt"]
    T = len(tdidata.t)
    teamdir = os.path.join(workdir, team)
    if team=="apc-l2it":
        mbhb_param = os.path.join(teamdir, team, 'APC_L2IT-ldc2a-mbhb.yaml')
        L = yaml.load(open(mbhb_param, "r"), yaml.Loader)
        phenomD = make_fast_bhb(approx="IMRPhenomD", T=T, delta_t=dt, bbh_type='mbhb')
        for k in L.keys():
            if k[0:3]=='src':
                param = L[k][0]
                param["Spin1"] = param["ProjectedSpin1"]
                param["Spin2"] = param["ProjectedSpin2"]
                A, E, T = phenomD.get_fd_tdiaet(template=param)
                kmin = A.attrs["kmin"]
                A_data[kmin:kmin+len(A.values)]+= A.values
                E_data[kmin:kmin+len(A.values)]+= E.values
                T_data[kmin:kmin+len(A.values)]+= T.values
    return A_data, E_data, T_data

def mbhb_free_data(sangria_fn):
    """
    Removes MBHB signals from TDI data for noise-only analysis.

    Parameters:
    ----------
    sangria_fn : str
        Path to the sangria dataset.

    Returns:
    -------
    TDI
        Modified TDI object with MBHB signals removed.
    """
    tdidata = TDI.load(sangria_fn, "obs/tdi")
    attrs = tdidata.X.attrs
    mbhb = TDI.load(sangria_fn, "sky/mbhb/tdi")
    tdidata -= mbhb
    tdidata.X.attrs = attrs; tdidata.Y.attrs = attrs; tdidata.Z.attrs = attrs; 
    tdidata.XYZ2AET()
    tdidata = TDI(dict(zip(tdidata.keys(), 
                           [tdidata[k].ts.fft(win=window, margin=1e6, kap=4.e-6)
                            for k in tdidata.keys()])))
    return tdidata

class MBHBEval:
    """
    Class to evaluate MBHB signals from submitted and reference catalogs.

    Attributes:
    ----------
    team : str
        Team name.
    workdir : str
        Working directory.
    sangria_fn : str
        Path to the sangria dataset.
    inj_cat : DataFrame
        Injection catalog.
    sub_cat : DataFrame
        Submission catalog.
    noise : callable
        Noise model function.
    """
    def __init__(self, team, workdir, sangria_fn='LDC2_sangria_training_v2.h5',
                 submitted_noise=False, version=None):        
        """
        Initializes the evaluation object for a specific team and dataset.

        Parameters:
        ----------
        team : str
            Team name.
        workdir : str
            Working directory.
        sangria_fn : str, optional
            Filename of the sangria dataset (default is 'LDC2_sangria_training_v2.h5').
        submitted_noise : bool, optional
            Whether to use submitted noise data (default is False).
        """
        self.workdir = workdir
        print("workdir:",workdir)
        self.team = team
        print("team:", team)
        self.version = version
        if version == "old":
            self.teamdir = os.path.join(workdir, f"{team}_old")
        else:
            self.teamdir = os.path.join(workdir, team)
        
        self.data_loaded = False 
        #print('dname: ',dname)
        print("teamdir:", os.path.join(workdir, team))
        self.sub_cat, self.tech_cat = self.load_submission('catalog')
        #print(self.sub_cat)
        
        print(sangria_fn)
        if self.team == 'apc-l2it':
            if self.version == "old":
                self.sangria_fn = os.path.join(os.path.abspath(os.path.join(workdir, '../../../', sangria_fn)))
            #self.inj_cat = self.load_injection(sangria_fn=)
            elif self.version in [None, "new"]:
                self.sangria_fn = os.path.join(os.path.abspath(os.path.join(workdir, sangria_fn)))
        if self.team=='msfc-montana':
            self.sangria_fn = os.path.join(os.path.abspath(os.path.join(workdir, sangria_fn)))
            #self.inj_cat = self.load_injection(sangria_fn=)
        if self.team=='erebor':
            if self.version == "old":
                self.sangria_fn = os.path.join(os.path.abspath(os.path.join(workdir, sangria_fn)))
            #self.inj_cat = self.load_injection(sangria_fn=)
            elif self.version in [None, "new"]:
                self.sangria_fn = os.path.join(workdir, sangria_fn)
        if self.team == 'Gee-moo':
            self.sangria_fn = os.path.join(os.path.abspath(os.path.join(workdir, sangria_fn)))
            #self.inj_cat = self.load_injection(sangria_fn=)    
        self.inj_cat = self.load_injection(sangria_fn=self.sangria_fn)
        print("Load catalogs and noise model")
        
        self.noise, self.noise_name = self.load_noise(submitted_noise)
        tdi_ts = TDI.load(os.path.join(workdir, sangria_fn), "obs/tdi")
        self.dt = tdi_ts["X"].attrs["dt"]
        self.tmax = tdi_ts["X"].t[-1].values+self.dt
        #df = 1/len(tdidata.t)/dt
        self.tdi_fs = TDI(dict([(k,tdi_ts[k].ts.fft(win=window)) for k in ["X", "Y", "Z"]]))
        self.BHB = fast_bhb_or_placeholder(bbh_type="mbhb")#, delta_t=dt, T=1/df)
        #self.pyIMRPhenomD = pyIMRPhenomD(htilde =0)        
    def Dname(self):
        """
        Returns the column mappings (dname) for the team's data format.

        Returns:
        -------
        dict
            Mapping of column names to standardized names.
        """    
        if self.team =='Gee-moo':
            self.dname = {
                            'CoalescenceTime': 'coalescence_tim', 
                            'Distance':'distance',
                            'EclipticLatitude':'ecliptic_latitude',
                            'EclipticLongitude':'ecliptic_longitude',
                            'Inclination':'inclination',
                            'mass_1':'mass_1',
                            'mass_2':'mass_2',
                            'PhaseAtCoalescence':'phase_at_coalescence',
                            'Polarization':'polarization',
                            'ProjectedSpin1':'projected_spin_1',
                            'ProjectedSpin2':'projected_spin_2'
                         }
            return self.dname    
        if self.team =='apc-l2it':
            self.dname = {
                            'CoalescenceTime': 'Coalescence Time', 
                            'Distance':'Distance',
                            'EclipticLatitude':'Ecliptic Latitude',
                            'EclipticLongitude':'Ecliptic Longitude',
                            'Inclination':'Inclination',
                            'mass_1':'mass_1',
                            'mass_2':'mass_2',
                            'PhaseAtCoalescence':'Phase At Coalescence',
                            'Polarization':'Polarization',
                            'ProjectedSpin1':'Projected Spin1',
                            'ProjectedSpin2':'Projected Spin2'
                         }
            return self.dname
        if self.team =='msfc-montana':
            self.dname = {      'Log Likelihood':'Log Likelihood', 
                                'Mass 1':'Mass 1', 
                                'Mass 2':'Mass 2', 
                                'Spin 1':'Spin 1', 
                                'Spin 2':'Spin 2',
                                'Merger Phase':'Merger Phase', 
                                'Barycenter Merge Time':'Barycenter Merge Time', 
                                'Luminosity Distance':'Luminosity Distance',
                                'cos ecliptic colatitude':'cos ecliptic colatitude', 
                                'Ecliptic Longitude':'Ecliptic Longitude', 
                                'Polarization':'Polarization',
                                'cos inclination':'cos inclination', 
                                'Index 2':'Index 2', 
                                'Theta L':'Theta L', 
                                'phi_L':'phi_L', 
                                'A noise':'A noise', 
                                'E noise':'E noise',
                                'Ecliptic Latitude':'Ecliptic Latitude', 
                                'chain file':'chain file', 
                                'source number':'source number', 
                                'Observation Time':'Observation Time'}
            return self.dname
            """
                          {     'loglik':'Log Likelihood', 
                                'mass_1':'Mass 1', 
                                'mass_2':'Mass 2', 
                                'ProjectedSpin1':'Spin 1', 
                                'ProjectedSpin2':'Spin 2',
                                'PhaseAtCoalescence':'Merger Phase', 
                                'CoalescenceTime':'Barycenter Merge Time', 
                                'Distance':'Luminosity Distance',
                                'cosEclipticCoLatitude':'cos ecliptic colatitude', 
                                'EclipticLongitude':'Ecliptic Longitude', 
                                'Polarization':'Polarization',
                                'cosinclination':'cos inclination', 
                                'Index2':'Index 2', 
                                'Theta_L':'Theta L', 
                                'phi_L':'phi_L', 
                                'Anoise':'A noise', 
                                'Enoise':'E noise',
                                'EclipticLatitude':'Ecliptic Latitude', 
                                'chainfile':'chain file', 
                                'Index':'source number', 
                                'Tobs':'Observation Time'}
            """

        if self.team =='erebor':
            self.dname = {
                            'm1':'Mass 1',
                            'm2':'Mass 2',
                            'a1':'Spin 1',
                            'a2':'Spin 2',
                            'dL':'Distance',
                            'phi_ref':'Phase At Coalescence',
                            'inclination':'Inclination',
                            'lambda':'Ecliptic Longitude',
                            'beta':'Ecliptic Latitude',
                            'psi':'Polarization',
                            't_ref':'Coalescence Time',
                            'Med_m1':'Error Mass 1',
                            'Med_m2':'Error Mass 2',
                            'Med_a1':'Error Spin 1',
                            'Med_a2':'Error Spin 2',
                            'Med_dL':'Error Distance',
                            'Med_phi_ref':'Error Phase At Coalescence',
                            'Med_inclination':'Error Inclination',
                            'Med_lambda':'Error Ecliptic Longitude',
                            'Med_beta':'Error Ecliptic Latitude',
                            'Med_psi':'Error Polarization',
                            'Med_t_ref':'Error Coalescence Time',
                            'err_m1':'Error Mass 1',
                            'err_m2':'Error Mass 2',
                            'err_a1':'Error Spin 1',
                            'err_a2':'Error Spin 2',
                            'err_dL':'Error Distance',
                            'err_phi_ref':'Error Phase At Coalescence',
                            'err_inclination':'Error Inclination',
                            'err_lambda':'Error Ecliptic Longitude',
                            'err_beta':'Error Ecliptic Latitude',
                            'err_psi':'Error Polarization',
                            'err_t_ref':'Error Coalescence Time'}        
            return self.dname
        if self.team =='Gee-moo':
            self.dname = {
                            'CoalescenceTime': 'Coalescence Time', 
                            'Distance':'Distance',
                            'EclipticLatitude':'Ecliptic Latitude',
                            'EclipticLongitude':'Ecliptic Longitude',
                            'Inclination':'Inclination',
                            'mass_1':'mass_1',
                            'mass_2':'mass_2',
                            'PhaseAtCoalescence':'Phase At Coalescence',
                            'Polarization':'Polarization',
                            'ProjectedSpin1':'Projected Spin1',
                            'ProjectedSpin2':'Projected Spin1'
                         }
            return self.dname            
    def get_snr(self, i_s, oversample=2):
        """
        Computes the signal-to-noise ratio (SNR) for a given source.
    
        Parameters
        ----------
        i_s : int
            Index of the source in the submission catalog.
        oversample : int, optional
            Oversampling factor for frequency-domain calculations (default is 2).
    
        Returns
        -------
        float
            The computed SNR value for the given source.
        """
        pMBHB = self.get_pMBHB(i_sub=i_s)
        X, Y, Z = self.BHB.get_fd_tdixyz(template=pMBHB)
        A, E, T = XYZ2AET(X, Y, Z)
        A.attrs = X.attrs
    
        noise = {"A": FrequencySeries(self.noise(X.f), fs=X.f)}
        snr = compute_tdi_snr(dict({"A": A, "E": E, "T": T}), noise, AET=True, ignore_T=True)
        snr = np.sqrt(snr['A2'] + snr['E2'])
        return snr  
    
    def convert_injcat_to_old_columns(self):
        """
        Converts inj_cat to old format by renaming or creating columns to match 'old' version conventions.
    
        Ensures compatibility for plotting functions by guaranteeing all expected columns exist.
        """
        if isinstance(self.inj_cat, np.recarray):
            df = pd.DataFrame(self.inj_cat)
        else:
            df = self.inj_cat
    
        rename_map = {
            'mass_1': 'Mass1',
            'mass_2': 'Mass2',
            'distance': 'Distance',
            'coalescence_time': 'CoalescenceTime',
            'ecliptic_latitude': 'EclipticLatitude',
            'ecliptic_longitude': 'EclipticLongitude',
            'inclination': 'Inclination',
            'phase_at_coalescence': 'PhaseAtCoalescence',
            'polarization': 'Polarization',
            'projected_spin_1': 'Spin1',
            'projected_spin_2': 'Spin2',
            'dist': 'Distance',
            'a1': 'Spin1',
            'a2': 'Spin2'
        }
    
        for old, new in rename_map.items():
            if old in df.columns and new not in df.columns:
                df.rename(columns={old: new}, inplace=True)
       
        for col in rename_map.values():
            if col not in df.columns:
                df[col] = np.nan
    
        for col in ['PolarAngleOfSpin1', 'PolarAngleOfSpin2']:
            if col not in df.columns:
                df[col] = 0.0
    
        self.inj_cat = df
            
    def standardize_units_and_columns(self):
        """
        Standardizes the columns and units of inj_cat and sub_cat to ensure consistency.
    
        For inj_cat:
            - Ensures old column names are present.
    
        For sub_cat (APC team, version 'new' or None):
            - Converts 'dist' from Gpc to Mpc by multiplying by 1000.
            - Creates Mass1/Mass2 from mass_1/mass_2 if missing.
    
        This ensures that plots align correctly without further manual patching.
        """
        # Convert inj_cat to DataFrame if needed
        if isinstance(self.inj_cat, np.recarray):
            self.inj_cat = pd.DataFrame(self.inj_cat)
    
        # Convert sub_cat to DataFrame if needed
        if isinstance(self.sub_cat, np.recarray):
            self.sub_cat = pd.DataFrame(self.sub_cat)
    
        # Only for APC team version new/None
        if self.team == 'apc-l2it' and self.version in ['new', None]:
            if 'dist' in self.sub_cat.columns:
                self.sub_cat['dist'] = self.sub_cat['dist'] * 1000
    
            # Patch Mass1 and Mass2 if missing
            if 'Mass1' not in self.sub_cat.columns and 'mass_1' in self.sub_cat.columns:
                self.sub_cat['Mass1'] = self.sub_cat['mass_1']
            if 'Mass2' not in self.sub_cat.columns and 'mass_2' in self.sub_cat.columns:
                self.sub_cat['Mass2'] = self.sub_cat['mass_2']

            
    def get_pdf(self, i_sub=None, full_chain=False):
        """
        Returns the probability density function (PDF) for a source.

        Parameters:
        ----------
        i_sub : int, optional
            Submission index.
        full_chain : bool, optional
            Whether to return the full PDF chain (default is False).

        Returns:
        -------
        DataFrame
            PDF of the selected source.
        """     
        if self.team =='apc-l2it':
            if self.version == "old":
                idx = list(self.sub_cat["index"]).index(i_sub)
                csv_file = self.pdf_file[idx]
                df = pd.read_csv(csv_file)
                df.rename(columns={'# mass_1': 'mass_1',
                                    'Spin1': 'ProjectedSpin1',
                                    'Spin2': 'ProjectedSpin2',
                                    'Tc': 'CoalescenceTime',
                                    'DL': 'Distance',
                                    'Incl': 'Inclination',
                                    'EclLat': 'EclipticLatitude',  
                                    'EclLong': 'EclipticLongitude',
                                    'PhC': 'PhaseAtCoalescence',  
                                    'Pol': 'Polarization',}, inplace=True)
                return df
            if self.version in [None, "new"]:
                h5_file_path = os.path.join(self.teamdir, 'MBHB', f"{i_sub}.h5")
                if not os.path.exists(h5_file_path):
                    return None
                with h5py.File(h5_file_path, 'r') as f:
                    data = f['posterior'][:]
                df = pd.DataFrame(data)
                df.rename(columns={'projected_spin_1': 'ProjectedSpin1',
                                   'projected_spin_2': 'ProjectedSpin2',
                                   'coalescence_time': 'CoalescenceTime',
                                   'distance': 'Distance',
                                   'inclination': 'Inclination',
                                   'ecliptic_latitude': 'EclipticLatitude',  
                                   'ecliptic_longitude': 'EclipticLongitude',
                                   'phase_at_coalescence': 'PhaseAtCoalescence',  
                                   'polarization': 'Polarization'}, inplace=True)
                if 'mass_1' in df.columns:
                    df.rename(columns={'mass_1': 'Mass1'}, inplace=True)
                if 'mass_2' in df.columns:
                    df.rename(columns={'mass_2': 'Mass2'}, inplace=True)
            
                columns = ['EclipticLongitude', 'EclipticLatitude', 'Inclination',
                           'CoalescenceTime', 'Distance', 'PhaseAtCoalescence', 'Polarization',
                           'ProjectedSpin1', 'ProjectedSpin2', 'Mass1', 'Mass2', 'loglik', 'logprio']
            
                ldc_chain = np.rec.fromarrays([df[c].to_numpy() for c in columns], names=columns)
                return ldc_chain
                 

        if self.team=='msfc-montana':
            if 'index' in self.sub_cat.dtype.names:
                idx = list(self.sub_cat['index']).index(i_sub)
            else:
                print(f"[INFO] 'index' not found in sub_cat dtype.names. Using i_sub as order index.")
                idx = i_sub

            record = self.sub_cat["record"][i_sub]
            mbh_samples_attr = self.mbh_catalog.get_attr_source_samples(record)
            mbh_samples = self.mbh_catalog.get_source_samples(record, mbh_samples_attr)
            pdf = mbh_samples.to_records(index=False)
            new_names = list(pdf.dtype.names).copy()
            dname = self.Dname()
            for n in dname.keys():
                if n in new_names:
                    i = new_names.index(n)
                    new_names[i] = dname[n]
            pdf.dtype.names = new_names
            pdf = pd.DataFrame(pdf)
            pdf['Inclination'] = np.arccos(pdf['cos inclination'])
            pdf['Luminosity Distance'] *= 1#000
            return pdf
            
        if self.team == 'erebor':
            if self.version == "old":
                idx = list(self.sub_cat['index']).index(i_sub+1)+1
                erebor_folder = 'team_erebor_LDC_submission_Sangria/team_erebor_submission_folder'
                mbh_fn = os.path.join(self.teamdir, erebor_folder, 'team_erebor_LDC_submission_Sangria.h5')
                dname = self.Dname()
                Name = list(dname.keys())[:11]
                df = pd.DataFrame(columns=list(dname.keys())[0:11])
                with h5py.File(mbh_fn, "r") as f:
                    data = f["mbhb"][f"mbhb_{idx}"][:].T
                    for i, name in enumerate(Name):
                        df[name] = data[i]
                df['dL'] *= 1/pc/1e6                    
                return df      
            elif self.version in [None, "new"]:
                filename = os.path.join(self.teamdir, "erebor_training_catalogs_v1.0.4_mbh_main_chain_file.h5")
                if not os.path.exists(filename):
                    raise FileNotFoundError(f"Chain file not found: {filename}")
                groupname = f"/EREBOR_MBH_2024_4_20_{i_sub + 1:04d}_chain"
                df = pd.read_hdf(filename, key=groupname)
                renames = {'Spin 1': 'a1',
                           'Spin 2': 'a2',
                           'Mass 1': 'm1',
                           'Mass 2': 'm2',
                           'Luminosity Distance': 'dL',
                           'Detector Merger Time': 't_ref',
                           'Ecliptic Latitude': 'beta',
                           'Ecliptic Longitude': 'lambda',
                           'Polarization': 'psi',
                           'Merger Phase': 'phi'}
                df = df.rename(columns=renames)
                df['phi_ref'] = ((-df['phi']) % (2 * np.pi)) / 2

                if full_chain:
                    return df
                columns_data = ['a1', 'a2', 'm1', 'm2', 'dL', 't_ref', 'beta', 'lambda', 'psi', 'phi_ref']
                return df[columns_data].copy()
        if self.team == 'Gee-moo':
            h5_file_path = os.path.join(self.teamdir, 'MBHB', f"{i_sub}.h5")
            if not os.path.exists(h5_file_path):
                return None
            with h5py.File(h5_file_path, 'r') as f:
                data = f['posterior'][:]
            df = pd.DataFrame(data)
            return df 

	
    def load_submission(self, what):
        """
        Loads a submission catalog or other associated data.

        Parameters:
        ----------
        what : str
            Type of data to load (e.g., 'catalog').

        Returns:
        -------
        DataFrame or recarray
            Loaded submission data.
        """
        if self.team == "Gee-moo":# and what == 'catalog':
            MBHB_fn = os.path.join(self.teamdir, 'catalog.h5')
            self.pdf_file = sorted(glob.glob(os.path.join(self.teamdir,'MBHB', "*.h5")))
            if not os.path.exists(MBHB_fn):
                download(MBHB_fn)
            with h5py.File(MBHB_fn, 'r') as f:
                samples_group = f['MBHB']['detection']
                df = pd.DataFrame(samples_group[:])
            df_filtered = df[['source_id', 'ecliptic_longitude', 'ecliptic_latitude', 'inclination',
                              'coalescence_time', 'distance', 'phase_at_coalescence',
                              'polarization', 'projected_spin_1', 'projected_spin_2', 'mass_1', 
                              'mass_2', 'ecliptic_longitude_error', 'ecliptic_latitude_error',
                              'inclination_error', 'coalescence_time_error', 'distance_error',
                              'phase_at_coalescence_error', 'polarization_error',
                              'projected_spin_1_error', 'projected_spin_2_error', 'mass_1_error',
                              'mass_2_error']]#'snr',

            Mean = []
            Mediane = []
            Std = []
            Colomns_stats_to_add = ['ecliptic_longitude', 'ecliptic_latitude', 'inclination', 
                                    'coalescence_time', 'distance', 'phase_at_coalescence',
                                    'polarization', 'projected_spin_1', 'projected_spin_2', 
                                    'mass_1', 'mass_2']
            for i in df_filtered.index:
                h5_file_path = os.path.join(self.teamdir, 'MBHB', f"{i}.h5")
                with h5py.File(h5_file_path, 'r') as f:
                    data = f['posterior'][:]
                df_extend = pd.DataFrame(data)
                mean_values = df_extend[Colomns_stats_to_add].mean().tolist()
                median_values = df_extend[Colomns_stats_to_add].median().tolist()
                std_values = df_extend[Colomns_stats_to_add].std().tolist()
                Mean.append(mean_values)
                Mediane.append(median_values)
                Std.append(std_values)
            Mean = np.array(Mean)
            Mediane = np.array(Mediane)
            Std = np.array(Std)
            df_filtered = df_filtered.copy()
            for i, col in enumerate(Colomns_stats_to_add):
                df_filtered[f'Mean_{col}'] = Mean[:, i]
                df_filtered[f'Median_{col}'] = Mediane[:, i]
                df_filtered[f'Std_{col}'] = Std[:, i]
            dnames = {}
            idx1 = df_filtered.index
            idx2 = np.arange(len(df_filtered))
            df_filtered = df_filtered.rename(columns=dnames)
            df_filtered['record'] = idx1
            df_filtered['index'] = idx2
            names = list(df_filtered.columns)
            cat = np.rec.fromarrays([np.nan * np.zeros(len(df_filtered))] * len(names), names=names)
            for v in df_filtered.columns:
                cat[v] = df_filtered[v]
            return df_filtered, df[['solution_id', 'source_id', 'quality_flags', 'pt_temperature',  
                                   'snr', 'mass_2_error', 'ecliptic_longitude_lower_conf',
                                   'ecliptic_latitude_lower_conf', 'inclination_lower_conf',
                                   'coalescence_time_lower_conf', 'distance_lower_conf',
                                   'phase_at_coalescence_lower_conf', 'polarization_lower_conf',
                                   'projected_spin_1_lower_conf', 'projected_spin_2_lower_conf',
                                   'mass_1_lower_conf', 'mass_2_lower_conf',
                                   'ecliptic_longitude_upper_conf', 'ecliptic_latitude_upper_conf',
                                   'inclination_upper_conf', 'coalescence_time_upper_conf',
                                   'distance_upper_conf', 'phase_at_coalescence_upper_conf',
                                   'polarization_upper_conf', 'projected_spin_1_upper_conf',
                                   'projected_spin_2_upper_conf', 'mass_1_upper_conf',
                                   'mass_2_upper_conf']]#cat          

        if self.team=="apc-l2it":
            if self.version == "old":
                yml_solution = os.path.join(self.workdir,  "APC_L2IT-ldc2a-mbhb.yaml")
                #if not os.path.exists(yml_solution):
                #    download(yml_solution)
                
                csv_dir = os.path.join(self.workdir,  "pdf-new")
                #if not os.path.exists(csv_dir):
                #    download(csv_dir)
                self.pdf_file = sorted(glob.glob(os.path.join(csv_dir, "*.csv")))
                if what=='catalog':
                    L = yaml.load(open(yml_solution, "r"), yaml.Loader)
                    srcMBHB_columns = [column for column in pd.DataFrame(L).columns if 'srcMBHB' in column]
                    idx2 = [int(srcMBHB_columns[i][7:]) for i in range(len(srcMBHB_columns))]
                    List_df = [pd.DataFrame(L[nameMBHB]) for nameMBHB in srcMBHB_columns]
                    cat = pd.concat(List_df, ignore_index=True)                                      
                    cat['index'] = idx2
                    Mean = []
                    Median = []
                    Std = []
                    for i in np.sort(idx2):
                        csv_file = self.pdf_file[i]
                        df = pd.read_csv(csv_file)
                        df.rename(columns={ 
                                        '# mass_1': 'mass_1',
                                        'Spin1': 'ProjectedSpin1',
                                        'Spin2': 'ProjectedSpin2',
                                        'Tc': 'CoalescenceTime',
                                        'DL': 'Distance',
                                        'Incl': 'Inclination',
                                        'EclLat': 'EclipticLatitude',  
                                        'EclLong': 'EclipticLongitude',
                                        'PhC': 'PhaseAtCoalescence',  
                                        'Pol': 'Polarization',                                
                                       }, inplace=True)
                        mean, median, std = np.mean(df, axis = 0), np.median(df, axis = 0), np.std(df, axis = 0)
                        Mean.append(list(mean))
                        Median.append(list(median))
                        Std.append(list(std))
                    Namemean = list(mean.keys())
                    for i in range(np.asarray(Mean).shape[1]):
                        cat['Mean_'+Namemean[i]] = np.asarray(Mean).T[i]
                        cat['Median_'+Namemean[i]] = np.asarray(Median).T[i]
                        cat['Std_'+Namemean[i]] = np.asarray(Std).T[i]
                    NameCat = list(cat.keys())
                    return cat, cat[['Approximant']]
            elif self.version in [None, "new"]:
                h5_file = os.path.join(self.teamdir, "catalog_mbhb.h5")
                if not os.path.exists(h5_file):
                    raise FileNotFoundError(f"Submission catalog file not found: {h5_file}")
                with h5py.File(h5_file, "r") as f:
                    df = pd.DataFrame(f["MBHB"]["detection"][:])
                df["record"] = df.index
                df["index"] = np.arange(len(df))
                
                columns_tech = ['solution_id', 'source_id', 'quality_flags', 
                                'pt_temperature', 'posterior', 'loglik', 'logprio', 
                                'loglik_error', 'logprio_error', 'loglik_lower_conf', 
                                'logprio_lower_conf', 'loglik_upper_conf', 'logprio_upper_conf']
                columns_data = ['source_id', 'snr', 'ecliptic_longitude', 'ecliptic_latitude',
                                'inclination', 'coalescence_time', 'distance', 'phase_at_coalescence',
                                'polarization', 'projected_spin_1', 'projected_spin_2', 'mass_1',
                                'mass_2', 'ecliptic_longitude_error', 'ecliptic_latitude_error',
                                'inclination_error', 'coalescence_time_error', 'distance_error',
                                'phase_at_coalescence_error', 'polarization_error',
                                'projected_spin_1_error', 'projected_spin_2_error', 'mass_1_error',
                                'mass_2_error', 'ecliptic_longitude_lower_conf', 'ecliptic_latitude_lower_conf',
                                'inclination_lower_conf', 'coalescence_time_lower_conf', 'distance_lower_conf',
                                'phase_at_coalescence_lower_conf', 'polarization_lower_conf',
                                'projected_spin_1_lower_conf', 'projected_spin_2_lower_conf',
                                'mass_1_lower_conf', 'mass_2_lower_conf', 'ecliptic_longitude_upper_conf',
                                'ecliptic_latitude_upper_conf', 'inclination_upper_conf', 'coalescence_time_upper_conf',
                                'distance_upper_conf', 'phase_at_coalescence_upper_conf', 'polarization_upper_conf',
                                'projected_spin_1_upper_conf', 'projected_spin_2_upper_conf', 'mass_1_upper_conf',
                                'mass_2_upper_conf', 'index']
                cat = np.rec.fromarrays([df[c].to_numpy() for c in df.columns], names=df.columns.to_list())
                return cat[columns_data], cat[columns_tech]
                        
        if self.team=="msfc-montana" and what=='catalog':
            mbh_fn = os.path.join(self.teamdir, 'MBH.h5') 
            catalogs = GWCatalogs.create(GWCatalogType.MBH, self.teamdir, "MBH.h5")
            self.mbh_catalog = catalogs.get_last_catalog()
            T = self.mbh_catalog.get_dataset("detections")
            dname = self.Dname()
            dname["evidence"] = 'evidence' 
            if 'index' not in T.columns:
                T['index'] = np.arange(len(T))
            T['Inclination'] = np.array([np.arccos(T['cos inclination'][i]) for i in range(len(T))])
            T['record'] = T.index
            T['Luminosity Distance']*=1000
            Mean = []
            Median = []
            Std = []
            NameT = ['Mass 1', 'Mass 2', 'Spin 1', 'Spin 2', 'Merger Phase', 'Barycenter Merge Time', 'Luminosity Distance', 'cos ecliptic colatitude', 'Ecliptic Longitude', 'Polarization', 'cos inclination', 'Theta L', 'phi_L', 'Ecliptic Latitude', 'Inclination']
            for i in np.sort(T['source number']):
                record = T["record"][i]
                mbh_samples_attr = self.mbh_catalog.get_attr_source_samples(record)
                mbh_samples = self.mbh_catalog.get_source_samples(record, mbh_samples_attr)
                mbh_samples['Inclination'] = np.arccos(mbh_samples['cos inclination'])
                mbh_samples['Luminosity Distance'] *= 1000
                Data = mbh_samples[NameT]
                mean, median, std = np.mean(Data, axis = 0), np.median(Data, axis = 0), np.std(Data, axis = 0)
                Mean.append(list(mean))
                Median.append(list(median))
                Std.append(list(std))
            for i in range(np.asarray(Mean).shape[1]):
                T['Mean_'+NameT[i]] = np.asarray(Mean).T[i]
                T['Median_'+NameT[i]] = np.asarray(Median).T[i]
                T['Std_'+NameT[i]] = np.asarray(Std).T[i]
            return T, T[['Log Likelihood', 'Index 2', 'A noise', 'E noise', 'chain file', 'source number', 'Observation Time']]
        
        if self.team == 'erebor':
            if self.version == "old":        
                erebor_folder = 'team_erebor_LDC_submission_Sangria/team_erebor_submission_folder'
                mbh_fn = os.path.join(self.teamdir, erebor_folder, 'team_erebor_LDC_submission_Sangria.h5')
                binary_inds = np.arange(15) + 1
                dname = self.Dname()
                df = pd.DataFrame(columns=dname.keys())
                
                with h5py.File(mbh_fn, "r") as f:
                    for i in binary_inds:
                        data = f["mbhb"][f"mbhb_{i}"][:].T
                        mean, median, std = np.mean(data, axis = 1), np.median(data, axis = 1), np.std(data, axis = 1) 
                        df.loc[i] = list(mean)+list(median)+list(std)
                df['index'] = binary_inds
                df['dL'] *= 1/pc/1e6
                df['err_dL'] *= 1/pc/1e6
                return df , df['index']
             
            if self.version in [None, "new"]:
                h5_file = os.path.join(self.teamdir, "erebor_training_catalogs_v1.0.4_mbh_main_chain_file.h5")
                if not os.path.exists(h5_file):
                    raise FileNotFoundError(f"Submission catalog file not found: {h5_file}")
                df = pd.read_hdf(h5_file, key="detections")
                param_map = {'t_ref': 'Std_CoalescenceTime',
                             'dL': 'Std_Distance',
                             'beta': 'Std_EclipticLatitude',
                             'lambda': 'Std_EclipticLongitude',
                             'inclination': 'Std_Inclination',
                             'phi_ref': 'Std_PhaseAtCoalescence',
                             'psi': 'Std_Polarization',
                             'a1': 'Std_ProjectedSpin1',
                             'a2': 'Std_ProjectedSpin2',
                             'm1': 'Std_Mass1',
                             'm2': 'Std_Mass2'}
                
                for param_std in param_map.values():
                    df[param_std] = 0.0
                
                with pd.HDFStore(h5_file, mode='r') as store:
                    for param_chain, param_std in param_map.items():
                        for i in range(len(df)):
                            key = f"/EREBOR_MBH_2024_4_20_{i:04d}_chain"
                            if key in store:
                                chain_df = store[key]
                                if param_chain in chain_df.columns:
                                    df.at[i, param_std] = chain_df[param_chain].std()

                df.rename(columns={'Mass 1': 'm1',
                                   'Mass 2': 'm2',
                                   'Spin 1': 'a1',
                                   'Spin 2': 'a2',
                                   'Detector Merger Time': 't_ref',
                                   'Polarization': 'psi',
                                   'Ecliptic Longitude': 'lambda',
                                   'Ecliptic Latitude': 'beta',
                                   'Luminosity Distance': 'dL',
                                   'Merger Phase': 'phi_ref'}, inplace=True)
                
                df["inclination"] = np.arccos(df["cos inclination"])
                df["index"] = np.arange(len(df))
                df['phi'] = ((-df['phi_ref']) % (2 * np.pi)) / 2
                df['chi1'] = df['a1']
                df['chi2'] = df['a2']
                df['dist'] = df['dL']
                df['Deltat'] = df['t_ref']
                df['inc'] = df['inclination']
                df['phi'] = ((-df['phi_ref']) % (2 * np.pi)) / 2
                columns_data = ['m1', 'Std_Mass1',
                                'm2', 'Std_Mass2',
                                'a1', 'Std_ProjectedSpin1',
                                'a2', 'Std_ProjectedSpin2',
                                'dL', 'Std_Distance',
                                't_ref', 'Std_CoalescenceTime',
                                'beta', 'Std_EclipticLatitude',
                                'lambda', 'Std_EclipticLongitude',
                                'inclination', 'Std_Inclination',
                                'phi_ref', 'Std_PhaseAtCoalescence',
                                'psi', 'Std_Polarization',
                                'index']
                columns_data += ['chi1', 'chi2', 'dist', 'Deltat', 'inc', 'phi']
                columns_tech = ['ln total mass', 'Mass Ratio', 'cos inclination',
                                'Ecliptic Longitude (L-frame)', 'sin ecliptic latitude (L-Frame)',
                                'Polarization (L-frame)', 'Total Mass', 'Ecliptic Latitude (L-Frame)',
                                'Barycenter Merge Time', 'cos ecliptic colatitude',
                                'chain file', 'Parent', 'Log Likelihood']
                
                cat = np.rec.fromarrays([df[c].to_numpy() for c in df.columns],
                                        names=df.columns.to_list())

                return cat[columns_data], cat[columns_tech]
                   
    def df_to_catinj(self):
        """
        Converts the injection catalog to a structured array format for further analysis.

        Converts key parameters from the injection catalog into a standardized format 
        including renaming columns and adjusting units where necessary.

        Returns:
        -------
        np.recarray
            A structured array containing injection data with standardized column names.
        """
        df = self.inj_cat
        df['chi1'] = df['Spin1']*np.cos(df['PolarAngleOfSpin1'])
        df['chi2'] = df['Spin2']*np.cos(df['PolarAngleOfSpin2'])
        Name = ['EclipticLatitude', 'EclipticLongitude', 'chi1', 'chi2', 'Mass1', 'Mass2', 'CoalescenceTime', 'PhaseAtCoalescence', 'Distance']
        
        df = df[Name]
        df.rename(columns={'CoalescenceTime':'Deltat',
                           'Distance':'dist',
                           'EclipticLatitude': 'beta',  
                           'EclipticLongitude': 'lambda',
                           'Inclination':'inc',
                           'mass_1': 'm1',
                           'mass_2': 'm2',
                           'PhaseAtCoalescence': 'phi',
                           'Polarization': 'psi'}, inplace=True)
        
        names = list(df.columns)
        cat = np.rec.fromarrays([df[name].values for name in names], names=names)
        return cat

    def df_to_catinj(self):
        """
        Converts the injection catalog to a structured array format for further analysis.
    
        Converts key parameters from the injection catalog into a standardized format 
        including renaming columns and adjusting units where necessary. Posterior chains 
        are used to compute Std_XXX columns if available.
    
        Returns:
        -------
        np.recarray
            A structured array containing injection data with standardized column names.
        """
        df = self.inj_cat
        df['chi1'] = df['Spin1']*np.cos(df['PolarAngleOfSpin1'])
        df['chi2'] = df['Spin2']*np.cos(df['PolarAngleOfSpin2'])
        Name = ['EclipticLatitude', 'EclipticLongitude', 'chi1', 'chi2', 'Mass1', 'Mass2', 'CoalescenceTime', 'PhaseAtCoalescence', 'Distance']
        df = df[Name]
        df.rename(columns={'CoalescenceTime':'Deltat',
                           'Distance':'dist',
                           'EclipticLatitude': 'beta',  
                           'EclipticLongitude': 'lambda',
                           'Mass1': 'm1',
                           'Mass2': 'm2',
                           'PhaseAtCoalescence': 'phi'}, inplace=True)
    
        param_list = ['m1', 'm2', 'dist', 'Deltat', 'phi', 'beta', 'lambda', 'chi1', 'chi2']
        try:
            for p in param_list:
                std = []
                for i in range(len(df)):
                    chain = self.get_pdf(i, loadinj=True)
                    if p in chain.columns:
                        std.append(chain[p].std())
                    else:
                        std.append(0.0)
                df[f'Std_{p}'] = std
        except Exception:
            pass
    
        names = list(df.columns)
        cat = np.rec.fromarrays([df[name].values for name in names], names=names)
        return cat


    def df_to_catsub(self):
        """
        Converts the submission catalog to a structured array format for analysis.

        Standardizes the column names and units for the submission catalog 
        based on the team conventions.

        Returns:
        -------
        np.recarray
            A structured array containing submission data with standardized column names.
        """
        print("Available sub_cat fields:", self.sub_cat.dtype.names)
        if self.team=='apc-l2it':
            if self.version == "old":
                df = self.sub_cat
                Name = ['CoalescenceTime', 'Distance', 'EclipticLatitude', 'EclipticLongitude', 'Inclination', 'Mass1', 'Mass2', 'PhaseAtCoalescence', 'Polarization', 'ProjectedSpin1', 'ProjectedSpin2', 'snr', 'index']
                df = df[Name]
                df.rename(columns={'CoalescenceTime':'Deltat',
                                   'Distance':'dist',
                                   'EclipticLatitude': 'beta',  
                                   'EclipticLongitude': 'lambda',
                                   'Inclination':'inc',
                                   'Mass1': 'm1',
                                   'Mass2': 'm2',
                                   'PhaseAtCoalescence': 'phi',
                                   'Polarization': 'psi',
                                   'ProjectedSpin1': 'chi1',
                                   'ProjectedSpin2': 'chi2'}, inplace=True)
                
                names = list(df.columns)
                cat = np.rec.fromarrays([df[name].values for name in names], names=names)
                return cat
        
            if self.version in [None, "new"]:
                Name = ['coalescence_time', 'distance', 'ecliptic_latitude', 'ecliptic_longitude', 'inclination',
                        'mass_1', 'mass_2', 'phase_at_coalescence', 'polarization', 'projected_spin_1', 'projected_spin_2', 'snr', 'index']
                df = pd.DataFrame({k: self.sub_cat[k] for k in Name})
                df.rename(columns={'coalescence_time': 'Deltat',
                                   'distance': 'dist',
                                   'ecliptic_latitude': 'beta',
                                   'ecliptic_longitude': 'lambda',
                                   'inclination': 'inc',
                                   'mass_1': 'm1',
                                   'mass_2': 'm2',
                                   'phase_at_coalescence': 'phi',
                                   'polarization': 'psi',
                                   'projected_spin_1': 'chi1',
                                   'projected_spin_2': 'chi2'}, inplace=True)
                names = list(df.columns)
                cat = np.rec.fromarrays([df[name].values for name in names], names=names)
                return cat
        if self.team=='msfc-montana':
            df = self.sub_cat
            #Str_mbhb = df[]
            Name = ['Barycenter Merge Time', 'Luminosity Distance', 'Ecliptic Latitude', 'Ecliptic Longitude', 'Inclination', 'Mass 1', 'Mass 2', 'Merger Phase', 'Polarization', 'Spin 1', 'Spin 2', 'source number', 'snr', 'record']
            df['Luminosity Distance'] *=1000
            df = df[Name]
            df.rename(columns={'Barycenter Merge Time':'Deltat',
                               'Luminosity Distance':'dist',
                               'Ecliptic Latitude': 'beta',  
                               'Ecliptic Longitude': 'lambda',
                               'Inclination':'inc',
                               'Mass 1': 'm1',
                               'Mass 2': 'm2',
                               'Merger Phase': 'phi',
                               'Polarization': 'psi',
                               'Spin 1': 'chi1',
                               'Spin 2': 'chi2',
                               'source number': 'index'}, inplace=True)        
            names = list(df.columns)
            cat = np.rec.fromarrays([df[name].values for name in names], names=names)
            #cat = rfn.append_fields(cat, ['record'], [Str_mbhb.values], usemask=False)
            return cat            
        if self.team=='erebor':
            if self.version == 'old':
                df = self.sub_cat
                Name = ['m1', 'm2', 'a1', 'a2', 'dL', 'phi_ref', 'inclination', 'lambda', 'beta', 'psi', 't_ref', 'index', 'snr']
                df = df[Name]
                df.rename(columns={'t_ref':'Deltat',
                                   'dL':'dist',
                                   'inclination':'inc',
                                   'phi_ref': 'phi',
                                   'a1': 'chi1',
                                   'a2': 'chi2'}, inplace=True)           
                names = list(df.columns)
                cat = np.rec.fromarrays([df[name].values for name in names], names=names)
                return cat 
            if self.version in [None, "new"]:
                df = pd.DataFrame(self.sub_cat)
                renaming = {'a1': 'chi1',
                            'a2': 'chi2',
                            'dL': 'dist',
                            'phi_ref': 'phi',
                            'inclination': 'inc',
                            't_ref': 'Deltat' }
                for old, new in renaming.items():
                    if old in df.columns:
                        df.rename(columns={old: new}, inplace=True)
        
                final_names = ['m1', 'm2', 'chi1', 'chi2', 'dist', 'phi', 'inc',
                               'lambda', 'beta', 'psi', 'Deltat', 'index', 'snr']
                present = [k for k in final_names if k in df.columns]
                df = df[present]
                cat = np.rec.fromarrays([df[k].values for k in present], names=present)
                return cat

        if self.team == "Gee-moo":
            df = self.sub_cat
            Name = ['ecliptic_longitude', 'ecliptic_latitude', 'inclination',
       'coalescence_time', 'distance', 'phase_at_coalescence', 'polarization',
       'projected_spin_1', 'projected_spin_2', 'mass_1', 'mass_2', 'index', 'snr']
            df = df[Name]
            df.rename(columns={'coalescence_time':'Deltat',
                               'distance':'dist',
                               'ecliptic_latitude': 'beta',  
                               'ecliptic_longitude': 'lambda',
                               'inclination':'inc',
                               'mass_1': 'm1',
                               'mass_2': 'm2',
                               'phase_at_coalescence': 'phi',
                               'polarization': 'psi',
                               'projected_spin_1': 'chi1',
                               'projected_spin_2': 'chi2'}, inplace=True)
            
            names = list(df.columns)
            cat = np.rec.fromarrays([df[name].values for name in names], names=names)
            return cat  

    
    def apc_l2it_noise_model(self, pars, frqs, option="A", arm_len=2.5e9, fband=None, log_amp=False):
        """
        Compute the PSD model for the APC-L2IT noise configuration using 7 parameters.

        Parameters
        ----------
        pars : list or array
            List of 7 model parameters.
        frqs : array
            Frequency array in Hz.
        option : str
            Channel type ('A', 'E', 'T', 'X'). Default is 'A'.
        arm_len : float
            Arm length of the detector in meters. Default is 2.5e9.
        fband : ignored
            Compatibility argument, not used.
        log_amp : bool
            If True, apply 10^ to amp parameters.

        Returns
        -------
        array
            Noise PSD evaluated at input frequencies.
        """
        from scipy.constants import c as CONST_C
        if log_amp:
            pars = np.copy(pars)
            pars[0:2] = 10**pars[0:2]
            pars[2] = 10**pars[2]
        
        psd_acc, psd_oms, amp, freq1, freq2, alpha, fknee = pars

        omega = 2.0 * np.pi * frqs
        psd_pm = psd_acc * (1.0 + (0.4e-3 / frqs) ** 2) * (1.0 + (frqs / 8.0e-3) ** 4) / (CONST_C * omega) ** 2
        psd_op = psd_oms * (1.0 + (2.0e-3 / frqs) ** 4) * (omega / CONST_C) ** 2
        x = omega * (arm_len / CONST_C)
        if option in ["A", "E"]:
            psd_instr = 8.0 * np.sin(x) ** 2 * (2.0 * psd_pm * (3.0 + 2.0 * np.cos(x) + np.cos(2 * x)) + psd_op * (2.0 + np.cos(x)))
        elif option == "X":
            psd_instr = 16.0 * np.sin(x) ** 2 * (2.0 * (1.0 + np.cos(x) ** 2) * psd_pm + psd_op)
        elif option == "T":
            psd_instr = (16.0 * psd_op * (1.0 - np.cos(x)) * np.sin(x) ** 2 +
                         128.0 * psd_pm * np.sin(x) ** 2 * np.sin(0.5 * x) ** 4)
        else:
            raise NotImplementedError("Only channels A, E, T, X are available.")
        psd_gal = (amp * frqs ** (-7.0 / 3.0) * np.exp(-((frqs / freq1) ** alpha)) *
                   0.5 * (1.0 + np.tanh(-(frqs - fknee) / freq2)))
        psd_gal = 4.0 * (x * np.sin(x)) ** 2 * psd_gal
        if option in ["A", "E"]:
            psd_gal = 1.5 * psd_gal
        return psd_instr + psd_gal

                  
    def load_noise(self, submitted_noise=False):
        """
        Loads the noise model from the submitted data or default settings.

        Parameters:
        ----------
        submitted_noise : bool, optional
            Whether to use the submitted noise data (default is False).

        Returns:
        -------
        callable
            Noise model function.
        str
            Noise model name.
        """
        if submitted_noise:
            if self.team=='eth_radler_noise':
                noise_model = "SciRDv1"
                frequencies = np.logspace(-4., -1.9, 1000)
                ldc_noise = AnalyticNoise(frequencies, model=noise_model, wd=1)
                f = spline(frequencies, ldc_noise.psd(option='A'))
                return f, noise_model
            if self.team=='eth':
                noise_fn = os.path.join(self.teamdir, 'ETH_sangria_noise.csv')
                if not os.path.exists(noise_fn):
                    download(noise_fn)
                psd = pd.read_csv(noise_fn, delimiter=",")  
                f = spline(psd['f'], psd['A'])
                return f, self.team
            if self.team == 'apc-l2it':
                if self.version == "old":
                    noise_fn = os.path.join(self.teamdir, 'APC_L2IT_sangria-noise.csv')
                    if not os.path.exists(noise_fn):
                        download(noise_fn)
                    psd = np.genfromtxt(noise_fn, names=True, delimiter=",")['meanPSD']
                    frqs = np.logspace(-4., -1.9, 100)
                    f = spline(frqs, psd)
                    return f, self.team
                elif self.version in [None, "new"]:
                    noise_file = os.path.join(self.teamdir, "noise_pars.npy")
                    if not os.path.exists(noise_file):
                        raise FileNotFoundError(f"Noise file not found: {noise_file}")
                    pars = np.load(noise_file, allow_pickle=True)
                    frqs = np.logspace(-4., -1.9, 1000)
                    psd = self.apc_l2it_noise_model(pars, frqs, log_amp=True)
                    f = spline(frqs, psd)
                    return f, self.team

            if self.team=='Gee-moo':
                noise_fn = os.path.join(self.teamdir, 'APC_L2IT_sangria-noise.csv')
                if not os.path.exists(noise_fn):
                    download(noise_fn)
                psd = np.genfromtxt(noise_fn, names=True, delimiter=",")['meanPSD']
                frqs = np.logspace(-4., -1.9, 100)
                f = spline(frqs, psd)
                return f, self.team    
            if self.team=='msfc-montana':
                noise_fn = os.path.join(self.teamdir, 'psd.dat')
                psd = np.genfromtxt(noise_fn, names=True)
                f = spline(psd['f'][0:-1:4], 2*psd["SnA2"][0:-1:4])
                return f, self.team
            if self.team=="erebor":
                if self.version == "old":
                    submission = os.path.join(self.teamdir, "team_erebor_LDC_submission_Sangria.h5")
                    with h5py.File(submission, "r") as f:
                        best_fit_psd = f["psd"]["best_fit_psd"][:]
                    f = spline(best_fit_psd[0,1:], best_fit_psd[1,1:])
                    return f, self.team
                if self.version in [None, "new"]:
                    submission = os.path.join(self.teamdir+'_old', "team_erebor_LDC_submission_Sangria.h5")
                    with h5py.File(submission, "r") as f:
                        best_fit_psd = f["psd"]["best_fit_psd"][:]
                    f = spline(best_fit_psd[0,1:], best_fit_psd[1,1:])
                    return f, self.team    
                
        frequencies = np.logspace(-4., -1.9, 1000)
        ldc_noise = AnalyticNoise(frequencies, model="sangria", wd=1)
        f = spline(frequencies, ldc_noise.psd(option='A'))
        return f, 'sangria'

    def load_injection(self, sangria_fn):
        """
        Loads the injection catalog from the sangria dataset.

        Parameters:
        ----------
        sangria_fn : str
            Path to the sangria dataset.

        Returns:
        -------
        DataFrame
            Injection catalog.
        """
        if not os.path.exists(sangria_fn):
            download(sangria_fn)
        #Inj_mbhb = h5py.File(sangria_fn, 'r')['sky/mbhb/cat/'][:].reshape(-1)
        Inj_mbhb, units = hdfio.load_array(sangria_fn, name="sky/mbhb/cat")
        self.inj_units = units
        return pd.DataFrame(Inj_mbhb)
        
    
    def compute_snr(self, s, oversample=2):
        """
        Computes the signal-to-noise ratio (SNR) for a source.

        Parameters:
        ----------
        s : dict
            Source parameters.
        oversample : int, optional
            Oversampling factor (default is 2).

        Returns:
        -------
        float
            Computed SNR.
        """
        pGB = dict(zip(s.dtype.names, s))
        X,Y,Z = self.GB.get_fd_tdixyz(template=pGB, oversample=oversample)
        A,E,T = XYZ2AET(X, Y, Z)
        A.attrs = X.attrs
        noise = {"A":FrequencySeries(self.noise(X.f), fs=X.f)}
        snr = compute_tdi_snr(dict({"A":A,"E":E,"T":T}), noise, AET=True,
                              ignore_T=True)
        snr = np.sqrt(snr['A2']+snr['E2'])
        return snr

    
   
    def save_workspace(self):
        """
        Saves all relevant data and matched quantities into a pickle file.

        Saves the noise model, injection catalog, submission catalog, and 
        any matches between the catalogs. This allows the workspace to be 
        restored or shared later.

        Parameters:
        ----------
        None

        Saves:
        -------
        A pickle file containing:
        - noise : callable
            Noise model function.
        - inj_cat : np.recarray
            Injection catalog in structured format.
        - sub_cat : np.recarray
            Submission catalog in structured format.
        - match : dict (optional)
            Matches between injection and submission catalogs, if available.
        """
        
        #d = dict({"noise":self.noise,"inj_cat":self.inj_cat, "sub_cat":self.sub_cat})
        d = dict({"noise":self.noise,"inj_cat":self.df_to_catinj(), "sub_cat":self.df_to_catsub()})
        if hasattr(self, 'match'):
                 d["match"] = self.match
        fn = os.path.join(self.teamdir, f"mbhb_match_noise-{self.noise_name}.pkl")
        pickle.dump(d, open(fn, "wb"))

    def get_pMBHB(self, i_sub, loadinj=False):
        """
        Retrieves the MBHB parameters for a given submission or injection source.

        Parameters:
        ----------
        i_sub : int
            Index of the source in the catalog.
        loadinj : bool, optional
            If True, retrieves parameters from the injection catalog; 
            otherwise, from the submission catalog (default is False).

        Returns:
        -------
        dict
            A dictionary containing the source parameters (e.g., mass, spins, distance).
        """
        if not loadinj:
            if self.team == 'apc-l2it':
                if self.version == "old":
                    Sub_cat_index = self.sub_cat.iloc[i_sub]
                    pMBHB = dict({'beta': Sub_cat_index.EclipticLatitude,
                                  'lambda': Sub_cat_index.EclipticLongitude,
                                  'chi1': Sub_cat_index.ProjectedSpin1,
                                  'chi2': Sub_cat_index.ProjectedSpin2,
                                  'm1': Sub_cat_index.Mass1,
                                  'm2': Sub_cat_index.Mass2,
                                  'Deltat': Sub_cat_index.CoalescenceTime,
                                  'phi': Sub_cat_index.PhaseAtCoalescence,
                                  'dist': Sub_cat_index.Distance,
                                  'psi': Sub_cat_index.Polarization,
                                  'inc': Sub_cat_index.Inclination})
                    return pMBHB
                elif self.version in [None, "new"]:
                    Sub_cat_index = self.sub_cat[i_sub]
                    pMBHB = dict({'beta': Sub_cat_index['beta'],
                                  'lambda': Sub_cat_index['lambda'],
                                  'chi1': Sub_cat_index['chi1'],
                                  'chi2': Sub_cat_index['chi2'],
                                  'm1': Sub_cat_index['m1'],
                                  'm2': Sub_cat_index['m2'],
                                  'Deltat': Sub_cat_index['Deltat'],
                                  'phi': Sub_cat_index['phi'],
                                  'dist': Sub_cat_index['dist'],
                                  'psi': Sub_cat_index['psi'],
                                  'inc': Sub_cat_index['inc']})
                    return pMBHB

                return pMBHB
            if self.team=='Gee-moo':
                s_index = i_sub
                Sub_cat_index = self.sub_cat.iloc[s_index]
                pMBHB = dict({'beta': Sub_cat_index.ecliptic_latitude,
                              'lambda': Sub_cat_index.ecliptic_longitude,
                              'chi1': Sub_cat_index.projected_spin_1,
                              'chi2': Sub_cat_index.projected_spin_2,
                              'm1': Sub_cat_index.mass_1,
                              'm2': Sub_cat_index.mass_2,
                              'Deltat': Sub_cat_index.coalescence_time,
                              'phi': Sub_cat_index.phase_at_coalescence,
                              'dist': Sub_cat_index.distance,
                              'psi': Sub_cat_index.polarization,
                              'inc': Sub_cat_index.inclination})
                return pMBHB                
            if self.team=='msfc-montana':
                s_index = i_sub
                Sub_cat_index = self.sub_cat.iloc[s_index]
                pMBHB = dict({'beta': Sub_cat_index['Ecliptic Latitude'],
                              'lambda': Sub_cat_index['Ecliptic Longitude'],
                              'chi1': Sub_cat_index['Spin 1'],
                              'chi2': Sub_cat_index['Spin 2'],
                              'm1': Sub_cat_index['Mass 1'],
                              'm2': Sub_cat_index['Mass 1'],
                              'Deltat': Sub_cat_index['Barycenter Merge Time'],
                              'phi': Sub_cat_index['Merger Phase'],
                              'dist': Sub_cat_index['Luminosity Distance'],
                              'psi': Sub_cat_index['Polarization'],
                              'inc': Sub_cat_index['Inclination']})
                return pMBHB
            if self.team == 'erebor':
                if self.version == "old":
                    Sub_cat_index = self.sub_cat.iloc[i_sub]
                    pMBHB = dict({'beta': Sub_cat_index['EclipticLatitude'],
                                  'lambda': Sub_cat_index['EclipticLongitude'],
                                  'chi1': Sub_cat_index['Spin1'],
                                  'chi2': Sub_cat_index['Spin2'],
                                  'm1': Sub_cat_index['Mass1'],
                                  'm2': Sub_cat_index['Mass2'],
                                  'Deltat': Sub_cat_index['CoalescenceTime'],
                                  'phi': Sub_cat_index['PhaseAtCoalescence'],
                                  'dist': Sub_cat_index['Distance'],
                                  'psi': Sub_cat_index['Polarization'],
                                  'inc': Sub_cat_index['Inclination']})
                    return pMBHB
                if self.version in [None, "new"]:
                    Sub_cat_index = self.sub_cat[i_sub]
                    pMBHB = dict({'beta': Sub_cat_index['beta'],
                                  'lambda': Sub_cat_index['lambda'],
                                  'chi1': Sub_cat_index['chi1'],
                                  'chi2': Sub_cat_index['chi2'],
                                  'm1': Sub_cat_index['m1'],
                                  'm2': Sub_cat_index['m2'],
                                  'Deltat': Sub_cat_index['Deltat'],
                                  'phi': Sub_cat_index['phi'],
                                  'dist': Sub_cat_index['dist'],
                                  'psi': Sub_cat_index['psi'],
                                  'inc': Sub_cat_index['inc']})
                    return pMBHB
        else:
            s_index = i_sub
            mbhb, units= hdfio.load_array(self.sangria_fn, name="sky/mbhb/cat")
            pMBHB = dict(zip(mbhb.dtype.names, mbhb[s_index]))
            pMBHB = rename_as_lisabeta(pMBHB, bbh_type="MBHB")
            return pMBHB 
    def pMBHB_to_src(self, i_sub):
        """
        Converts MBHB parameters to a source dictionary with derived properties.

        Computes additional parameters such as the chirp mass (`Mchirp`) and mass ratio (`q`) 
        for a source in the submission catalog.

        Parameters:
        ----------
        i_sub : int
            Index of the source in the submission catalog.

        Returns:
        -------
        dict
            A dictionary containing the original and derived parameters of the source.
            Includes:
            - `Mchirp` (float): Chirp mass of the binary.
            - `q` (float): Mass ratio.
            - Other source parameters (e.g., `m1`, `m2`, `phi`, `psi`, etc.).
        """
        pMBHB = self.get_pMBHB(i_sub)
        m1 = pMBHB['m1']
        m2 = pMBHB['m2']
        q = m1/m2
        Mc = (m1+m2)*(q/(1+q)**2)**0.6
        src = pMBHB.copy()
        src.pop("m1"); src.pop("m2")
        src["Mchirp"] = Mc
        src["q"] = q
        src['psi'] += np.pi
        src['phi'] -= np.pi 
        return src
                                
    def compute_overlap(self, s1, s2, oversample=2, A1=None, E1=None, returnAE=False):
        """
        Computes the overlap between two sources weighted by the noise model.

        Parameters:
        ----------
        s1, s2 : dict
            Source parameters for the two sources to compare.
        oversample : int, optional
            Oversampling factor for frequency-domain calculations (default is 2).
        A1, E1 : optional
            Precomputed TDI A and E data for the first source.
        returnAE : bool, optional
            If True, returns the TDI A and E data for both sources (default is False).

        Returns:
        -------
        float
            Overlap value between the two sources.

        Optional:
        --------
        tuple
            If `returnAE` is True, also returns the TDI A and E data for both sources.
        """
        if A1 is None:
            A1,E1,T1 = XYZ2AET(*self.BHB.get_fd_tdixyz(template=s1))    
        A2,E2,T2 = XYZ2AET(*self.BHB.get_fd_tdixyz(template=s2))
        SA = np.mean(self.noise(A1.f))

        size1, size2 = len(A1), len(A2)
        kmin1, kmin2 = A1.attrs["kmin"], A2.attrs['kmin']

        bd, bm = (0, kmin1-kmin2) if kmin2<kmin1 else (kmin2-kmin1, 0)
        ed = size1 if size1-bd<size2-bm else size2-bm+bd
        em = bm+(ed-bd)

        olap = 0
        if ed>bd and em>bm:
            n1 = np.sum((np.abs(A1.values)**2 + np.abs(E1.values)**2) /SA)
            n2 = np.sum((np.abs(A2.values)**2 + np.abs(E2.values)**2) /SA)
            AAi = A1.values[bd:ed]*np.conj(A2.values[bm:em]) # reduced to common freq
            EEi = E1.values[bd:ed]*np.conj(E2.values[bm:em])
            olap = np.sum(np.real(AAi) + np.real(EEi))/SA
            olap = np.abs(olap)/np.sqrt(n1*n2)
        if returnAE:
            return olap, A1, E1, A2, E2
        return olap

    def compute_overlap_fixed(self, s1, s2, A1=None, E1=None,):
        """
        Compute the overlap between a reference waveform (A1, E1) generated from source s1
        and a second source s2. If the frequency grids differ, A2 and E2 are interpolated
        onto the grid of A1 to ensure consistency.
    
        Parameters
        ----------
        s1 : dict
            Source parameters used to generate A1 and E1 (reference).
        s2 : dict
            Target source to compare against.
        A1 : FrequencySeries
            Reference A channel (already computed for s1).
        E1 : FrequencySeries
            Reference E channel (already computed for s1).
    
        Returns
        -------
        float
            The normalized overlap between the two waveforms.
        """   
        if A1 is None:
            A1,E1,T1 = XYZ2AET(*self.BHB.get_fd_tdixyz(template=s1))
        A2, E2, _ = XYZ2AET(*self.BHB.get_fd_tdixyz(template=s2))
    
        def interpolate_to(fs_source, fs_target):
            interpolator = interp1d(fs_source.f, fs_source.values, bounds_error=False, fill_value=0)
            return FrequencySeries(interpolator(fs_target.f), fs=fs_target.f)
    
        if len(A1.f) != len(A2.f) or not np.allclose(A1.f, A2.f, rtol=1e-12, atol=1e-20):
            A2 = interpolate_to(A2, A1)
            E2 = interpolate_to(E2, E1)
    
        SA = np.mean(self.noise(A1.f))
        n1 = np.sum((np.abs(A1.values) ** 2 + np.abs(E1.values) ** 2) / SA)
        n2 = np.sum((np.abs(A2.values) ** 2 + np.abs(E2.values) ** 2) / SA)
        inner = np.sum(np.real(A1.values * np.conj(A2.values)) + np.real(E1.values * np.conj(E2.values))) / SA
        return np.abs(inner) / np.sqrt(n1 * n2)
        
        

    def compute_scaled_error(self, s1, s2, oversample=2, A1=None, E1=None, returnAE=False):
        """
        Computes the scaled error between two sources, weighted by the noise.

        Parameters:
        ----------
        s1, s2 : dict
            Source parameters for the two sources to compare.
        oversample : int, optional
            Oversampling factor for frequency-domain calculations (default is 2).
        A1, E1 : optional
            Precomputed TDI A and E data for the first source.
        returnAE : bool, optional
            If True, returns the TDI A and E data for both sources (default is False).

        Returns:
        -------
        float
            Scaled error value between the two sources.

        Optional:
        --------
        tuple
            If `returnAE` is True, also returns the TDI A and E data for both sources.
        """
        if A1 is None:
            A1,E1,T1 = XYZ2AET(*self.BHB.get_fd_tdixyz(template=s1))
        A2,E2,T2 = XYZ2AET(*self.BHB.get_fd_tdixyz(template=s2))
        SA = np.mean(self.noise(A1.f))

        size1, size2 = len(A1), len(A2)
        kmin1, kmin2 = A1.attrs["kmin"], A2.attrs['kmin']

        bd, bm = (0, kmin1-kmin2) if kmin2<kmin1 else (kmin2-kmin1, 0)
        ed = size1 if size1-bd<size2-bm else size2-bm+bd
        em = bm+(ed-bd)

        scalar_error = 0
        if ed>bd and em>bm:
            n1 = np.sum((np.abs(A1.values)**2 + np.abs(E1.values)**2) /SA)
            n2 = np.sum((np.abs(A2.values)**2 + np.abs(E2.values)**2) /SA)
            AAi = A1.values[bd:ed]*np.conj(A2.values[bm:em]) 
            EEi = E1.values[bd:ed]*np.conj(E2.values[bm:em])
            scalar_error = n1 + n2 - 2*np.sum(np.real(AAi) + np.real(EEi))/SA
            scalar_error = np.abs(scalar_error)/np.sqrt(n1*n2)
        if returnAE:
            return scalar_error, A1, E1, A2, E2
        return scalar_error

    def make_match(self, thresh=0.1, oversample=2):
        """
        Matches the submission catalog with the injection catalog based on overlap thresholds.

        Parameters:
        ----------
        thresh : float, optional
            Minimum overlap value to consider a match (default is 0.1).
        oversample : int, optional
            Oversampling factor for frequency-domain calculations (default is 2).

        Returns:
        -------
        dict
            A dictionary where each key corresponds to an injection source index,
            and the values are lists of tuples (submission index, overlap value).
        """
        add_field = ["snr"]
        match = {}
        for i_s in tqdm(range(len(self.inj_cat))):
            #s = self.inj_cat.iloc[i_s]
            pMBHB1 = self.get_pMBHB(i_sub=i_s, loadinj=True)#dict(zip(s.dtype.names, s))
            match[i_s] = []
            A1,E1,T1 = XYZ2AET(*self.BHB.get_fd_tdixyz(template=pMBHB1))
            for isubcat in range(len(self.sub_cat)):
                pMBHB2 = self.get_pMBHB(i_sub=isubcat)
                olap = self.compute_overlap(pMBHB1, pMBHB2, A1=A1, E1=E1,
                                            oversample=oversample)
                if olap>thresh:
                    match[i_s].append((isubcat, olap))
            print(match[i_s])
        
        return match
    def get_AE(self, i_s, oversample=2):
        """
        Retrieves the TDI A and E data for a given source.

        Parameters:
        ----------
        i_s : int
            Index of the source in the catalog.
        oversample : int, optional
            Oversampling factor for frequency-domain calculations (default is 2).

        Returns:
        -------
        tuple
            TDI A and E data for the given source.
        """
        pMBHB = self.get_pMBHB(i_sub=i_s)
        X,Y,Z = self.BHB.get_fd_tdixyz(template=pMBHB)
        A,E,T = XYZ2AET(X, Y, Z)
        A.attrs = X.attrs
        return A, E
    
    def compute_snr(self, i_s, oversample=2):
        """
        Computes the signal-to-noise ratio (SNR) for a given source.

        Parameters:
        ----------
        s : dict
            Source parameters for SNR computation.
        oversample : int, optional
            Oversampling factor for frequency-domain calculations (default is 2).

        Returns:
        -------
        float
            The computed SNR value for the given source.
        """
        pMBHB = self.get_pMBHB(i_sub=i_s)
        X,Y,Z = self.BHB.get_fd_tdixyz(template=pMBHB)
        A,E,T = XYZ2AET(X, Y, Z)
        A.attrs = X.attrs
        noise = {"A":FrequencySeries(self.noise(X.f), fs=X.f)}
        snr = compute_tdi_snr(dict({"A":A,"E":E,"T":T}), noise, AET=True,
                              ignore_T=True)
        snr = np.sqrt(snr['A2']+snr['E2'])
        return snr
    def add_submission_snr(self):
        """
        Adds the computed signal-to-noise ratio (SNR) for each source in the submission catalog.

        Computes the SNR for all sources in the submission catalog and appends it as a new column.

        Parameters:
        ----------
        None

        Modifies:
        --------
        self.sub_cat : DataFrame
            Adds a column `snr` containing the SNR values for each source.
        """
        snrl = np.zeros((len(self.sub_cat)))
        for  i in tqdm(range(len(self.sub_cat))):
            snrl[i] = self.compute_snr(i)
        df = self.sub_cat
        df['snr'] = snrl
        #self.sub_cat = recf.append_fields(self.sub_cat, ["snr"], [snrl], usemask=False)

    def add_submission_snr(self):
        """
        Adds the computed signal-to-noise ratio (SNR) for each source in the submission catalog.
    
        Computes the SNR for all sources in the submission catalog and appends it as a new column.
        Only if the 'snr' column is not already present.


    
        Parameters:
        ----------
        None
    
        Modifies:
        --------
        self.sub_cat : recarray
            Adds a field 'snr' containing the SNR values for each source.
        """
        if "snr" in self.sub_cat.dtype.names:
            print("→ 'snr' already present in sub_cat — skipping recomputation.")
            return
    
        print("→ Computing SNR for all sources in submission catalog.")
        snrl = np.zeros(len(self.sub_cat))
        for i in tqdm(range(len(self.sub_cat))):
            snrl[i] = self.compute_snr(i)
    
        self.sub_cat = recf.append_fields(self.sub_cat, 'snr', snrl, usemask=False)    
        
    def get_lowmatch(self, thresh=0.9):
        """
        Identifies sources in the submission catalog with multiple matches 
        below a specified overlap threshold.

        Parameters:
        ----------
        thresh : float, optional
            Overlap threshold to identify low matches (default is 0.9).

        Returns:
        -------
        dict
            A dictionary where each key is a submission index with low matches, 
            and the value is the corresponding injection matches.
        """
        sub, inj = self._get_best_match(thresh=thresh)
        low_match = {}
        for s in sub:
            wh = np.where(sub["index"]==s["index"])[0]
            if len(wh)>1:
                low_match[int(s["index"])] = inj[wh]
        return low_match

    def get_spurious_detection(self):
        """
        Identifies spurious detections in the submission catalog.

        Compares the submission catalog with the matches and identifies sources 
        in the submission catalog that do not match any injection source.

        Returns:
        -------
        DataFrame
            Subset of the submission catalog containing spurious detections.
        """
        all_match = list(set([m[0] for k,v in self.match.items()
                              for m in v]))
        false = [i for i in self.sub_cat["index"] if i not in all_match]
        false = np.array(false).astype(int)
        return self.sub_cat[false]

    def get_partial_detection(self, thresh=0.9, injection=True):
        """
        Identifies partially detected sources in the injection or submission catalog.

        Partially detected sources are those with an overlap below the threshold.

        Parameters:
        ----------
        thresh : float, optional
            Overlap threshold to classify partial detections (default is 0.9).
        injection : bool, optional
            If True, returns partial detections from the injection catalog; 
            otherwise, from the submission catalog (default is True).

        Returns:
        -------
        DataFrame
            Partial detections from the selected catalog.
        """
        if injection:
            partial = [k for k,v in self.match.items()
                       if len(v)>0 and np.array(v)[:,1].max()<thresh]
            return self.inj_cat[partial]
        all_match = list(set([m[0] for k,v in self.match.items()
                              for m in v if m[1]>thresh]))
        no_no_match = list(set([m[0] for k,v in self.match.items()
                                for m in v]))
        false = [i for i in self.sub_cat["index"]
                 if i not in all_match and i in no_no_match]
        false = np.array(false).astype(int)
        return self.sub_cat[false]

    def get_max_overlap(self):
        """
        Retrieves the maximum overlap for each source in the injection catalog.

        Returns:
        -------
        list
            A list where each element corresponds to the maximum overlap value for a source.
        """
        max_olap = [np.array(v)[:,1].max() if len(v)>0 else 0 for k,v in self.match.items()]
        return max_olap
        
    def get_true_detection(self, thresh=0.9, injection=True):
        """
        Identifies true detections in the injection or submission catalog.

        True detections are sources with an overlap above the specified threshold.

        Parameters:
        ----------
        thresh : float, optional
            Overlap threshold to classify true detections (default is 0.9).
        injection : bool, optional
            If True, returns true detections from the injection catalog; 
            otherwise, from the submission catalog (default is True).

        Returns:
        -------
        DataFrame
            True detections from the selected catalog.
        """
        if injection:
            all_match = [k for k,v in self.match.items()
                         if len(v)>0 and np.array(v)[:,1].max()>thresh]
            return self.inj_cat[all_match]
        all_match_ = list(set([m[0] for k,v in self.match.items()
                               for m in v if m[1]>thresh]))
        return self.sub_cat[np.array(all_match_).astype(int)]

    def _get_best_match(self, thresh=0.9, return_index=False):
        """
        Retrieves the best match for each source in the injection catalog.

        The best match is the source with the highest overlap above the specified threshold.

        Parameters:
        ----------
        thresh : float, optional
            Overlap threshold to consider a match (default is 0.9).
        return_index : bool, optional
            If True, also returns the indices of the matched sources (default is False).

        Returns:
        -------
        tuple
            Two DataFrames containing the matched submission and injection sources.
            If `return_index` is True, also returns the indices of the matched injection sources.
        """
        all_match = [np.array(v)[np.argmax(np.array(v)[:,1]),0]
                     for k,v in self.match.items()
                     if len(v)>0 and np.array(v)[:,1].max()>thresh]
        all_match = np.array(all_match).astype(int)
        all_ref = [k for k,v in self.match.items()
                   if len(v)>0 and np.array(v)[:,1].max()>thresh] 
        #sub, inj = self.sub_cat[all_match], self.inj_cat[all_ref]
        inj, sub = self.inj_cat.iloc[all_ref], self.sub_cat.iloc[all_match]
        if return_index:
            return sub, inj, all_ref
        return sub, inj
    
    def get_single_detection(self, thresh=0.9):
        """
        Identifies unique matches for each source in the injection catalog.

        Removes duplicate matches to ensure that each source is only matched once.

        Parameters:
        ----------
        thresh : float, optional
            Overlap threshold to consider a match (default is 0.9).

        Returns:
        -------
        tuple
            Two DataFrames containing the matched injection and submission sources.
        """
        sub, inj = self._get_best_match(thresh=thresh)
        inj, idx = np.unique(inj, return_index=True)
        print(idx)
        sub = sub[idx]
        sub, idx = np.unique(sub, return_index=True)
        inj = inj[idx]
        return inj, sub
        
    def load_from_workspace(self):
        """
        Loads previously saved workspace data, including matches, catalogs, and noise models.

        Checks for a saved workspace file and loads its contents into the object's attributes. 
        If no saved workspace is found, it computes matches and saves the workspace.

        Parameters:
        ----------
        None

        Modifies:
        --------
        self.match : dict
            Matches between injection and submission catalogs.
        self.sub_cat_df : DataFrame
            Submission catalog.
        self.inj_cat_df : DataFrame
            Injection catalog.
        """
        fn = os.path.join(self.teamdir, f"mbhb_match_noise-{self.noise_name}.pkl")
        if os.path.exists(fn):
            d = pickle.load(open(fn, "rb"))
            self.match = d["match"]
            self.sub_cat_df = self.sub_cat
            self.inj_cat_df = self.inj_cat           
            self.sub_cat = d["sub_cat"]
            self.inj_cat = d["inj_cat"]
            if "snr" not in self.sub_cat.dtype.names:
                print("→ 'snr' missing in workspace — computing and appending.")
                self.add_submission_snr()
                self.save_workspace()

        else:
            match = self.make_match()
            self.match = match
            self.add_submission_snr()   
            self.save_workspace() 
        self.data_loaded = True
     
    def is_loaded(self):
        """
        Check if the workspace data has been successfully loaded.

        Returns:
        - bool: True if data is loaded, False otherwise.
        """
        return self.data_loaded  
        
if __name__ == "__main__":
    #src_apc_data = "/apc-l2it_old/APC_L2IT_noise_MBHBs/Noise_MBHBs/"
    mbhb = MBHBEval('erebor', WORKDIR, version = 'new', submitted_noise=True)#+src_apc_data
    print(mbhb.sub_cat, mbhb.tech_cat)
    pdf = mbhb.get_pdf(i_sub=1, full_chain=False)
    print(pdf)
              
