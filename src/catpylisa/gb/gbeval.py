import copy
import glob
import h5py
import numpy as np
import numpy.lib.recfunctions as recf
import matplotlib.pyplot as plt
import os
import pandas as pd
import pickle
from scipy.interpolate import InterpolatedUnivariateSpline as spline
from tqdm import tqdm
import yaml
import sys
import numpy.lib.recfunctions as rfn
from ldc.lisa.noise import AnalyticNoise
from ldc.common.series import XYZ2AET, TDI, FrequencySeries
from ldc.waveform.fastGB import FastGB
from ldc.waveform.fastGB.fastgb_wrapper import VFastGB
from ldc.lisa.noise import simple_snr
from ldc.common.tools import compute_tdi_snr
from ldc.common.tools import window
from ldc.waveform.fastGB import get_default_orbits
from lisacattools.catalog import GWCatalogs, GWCatalogType
from ..constants import C as CONST_C
import logging
import warnings
logging.getLogger("lisacattools").setLevel(logging.ERROR)
logging.getLogger("matplotlib.mathtext").setLevel(logging.ERROR)
warnings.filterwarnings("ignore", category=RuntimeWarning)
logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")

from .kernels import WaveformCache, has_raw_waveforms, overlap, raw_waveform
from ..config import legacy_config_file
CONFIG_FILE = str(legacy_config_file())  # same file as before the src/ move: <project root>/config.yaml
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")


    
def download(fn):
    """
    Downloads a file from a predefined list of URLs based on the filename.

    Parameters
    ----------
    fn : str
        The full path (directory + filename) to save the downloaded file.

    Returns
    -------
    None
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

def get_light_gb_injection(sangria_fn, snr_thresh=2):
    """
    Returns a lightweight version of the GB injection catalog, consolidating all source types.

    Parameters
    ----------
    sangria_fn : str
        Path to the sangria dataset file (HDF5 format).
    snr_thresh : float, optional
        Signal-to-noise ratio threshold (default is 2).

    Returns
    -------
    np.recarray
        Lightweight catalog containing filtered Galactic Binary injections.
    """
    pop = ['dgb', 'igb', 'vgb']
    p = ['Amplitude', 'EclipticLatitude', 'EclipticLongitude', 'Frequency', 
         'FrequencyDerivative',  'Inclination',  'InitialPhase', 'Polarization']
    cat = []
    stype = []
    for i,k in enumerate(pop):
        with h5py.File(sangria_fn, 'r') as f:
            scat = f[f"sky/{k}/cat"][:]
            #units = f[f"sky/{k}/units"][:] 
        snr = simple_snr(scat['Frequency'], scat["Amplitude"], incl=scat["Inclination"])
        selec = snr>snr_thresh
        scat = scat[selec]
        
        filtered = [x for x in scat.dtype.names if x in p]
        scat = scat[filtered]
        if i>0:
            scat = scat.astype(cat[0].dtype)
        stype += [k]*len(scat)
        cat.append(scat)

    cat = np.hstack(cat)
    cat = recf.append_fields(cat, ["type"], [np.array(stype)], usemask=False)

    tdidata = TDI.load(sangria_fn, "obs/tdi")
    dt = tdidata.X.attrs["dt"]
    df = 1/len(tdidata.t)/dt
    frequencies = np.fft.rfftfreq( int(len(tdidata.t) / dt), d=dt)
    noise = AnalyticNoise(frequencies, model="sangria", wd=1)
    GB = FastGB(delta_t=dt, T=1/df)
    """
    if self.team in ["eth", "Gee-moo"] or (self.team == "apc-l2it" and self.version in [None, "new"]):
        T = 1 / df
        N = int(T / dt)
        orbits = get_default_orbits()
        GB = VFastGB(delta_t=dt, T=T, N=N, orbits=orbits)
        GB = VFastGB(delta_t=dt, T=1/df, orbits=orbits) 
    else:
        GB = FastGB(delta_t=dt, T=1/df) 
    """    

    def compute_snr(s):
        """
        Computes the signal-to-noise ratio (SNR) for a given galactic binary signal.

        Parameters
        ----------
        s : dict
            Parameters of the galactic binary signal.
        oversample : int, optional
            Oversampling factor for the frequency-domain signal (default is 2).

        Returns
        -------
        float
            Signal-to-noise ratio (SNR) of the input signal.
        """    
        pGB = dict(zip(s.dtype.names, s))
        
        X,Y,Z = GB.get_fd_tdixyz(template=pGB, oversample=2)
        A,E,T = XYZ2AET(X, Y, Z)
        A.attrs = X.attrs
        snr = compute_tdi_snr(dict({"A":A,"E":E,"T":T}), noise, AET=True, ignore_T=True)
        snr = np.sqrt(snr['A2']+snr['E2'])
        return snr
        
    snrl = [compute_snr(s) for s in cat]
    cat = recf.append_fields(cat, ["snr"], [snrl], usemask=False)
    return cat
    
def dict2arr_fastgb(_src):
    """
    Convert a source dictionary or record into the expected waveform parameter array.

    Parameters
    ----------
    _src : dict or record
        Source to convert.

    Returns
    -------
    np.ndarray
        One-row array of shape (1, 8) ordered for FastGB.
    """
    if hasattr(_src, "dtype") and not hasattr(_src, "keys"):
        _src = dict(zip(_src.dtype.names, _src))
    arr = np.zeros((1, 8))
    arr[0, 0] = _src["Frequency"]
    arr[0, 1] = _src.get("FrequencyDerivative", 0.0)
    arr[0, 2] = _src["Amplitude"]
    arr[0, 3] = _src["EclipticLatitude"]
    arr[0, 4] = _src["EclipticLongitude"]
    arr[0, 5] = _src["Polarization"]
    arr[0, 6] = _src["Inclination"]
    arr[0, 7] = _src["InitialPhase"]
    return arr

def get_tdi_repr_from_fastgb(fgb, _src, **kwargs):
    """
    Return FrequencySeries X, Y, Z for a source using FastGB.

    Parameters
    ----------
    fgb : FastGB or VFastGB
        Waveform generator.
    _src : dict or record
        Source parameters.

    Returns
    -------
    list of FrequencySeries
        Frequency domain X, Y, Z components.
    """
    arr = dict2arr_fastgb(_src)
    X, Y, Z, kmin = fgb.get_fd_tdixyz(template=arr, **kwargs)
    grid = (1.0 / fgb.T) * np.arange(kmin, kmin + X.shape[1])
    return [
        representations.FrequencySeries(grid=grid, entries=X.squeeze()),
        representations.FrequencySeries(grid=grid, entries=Y.squeeze()),
        representations.FrequencySeries(grid=grid, entries=Z.squeeze())
    ]

def get_tdi_repr_from_fastgb(fgb, _src, **kwargs):
    if hasattr(_src, "dtype") and not hasattr(_src, "keys"):
        _src = dict(zip(_src.dtype.names, _src))
    template = {
        "Frequency": _src["Frequency"],
        "FrequencyDerivative": _src.get("FrequencyDerivative", 0.0),
        "Amplitude": _src["Amplitude"],
        "EclipticLatitude": _src["EclipticLatitude"],
        "EclipticLongitude": _src["EclipticLongitude"],
        "Polarization": _src["Polarization"],        "Inclination": _src["Inclination"],
        "InitialPhase": _src["InitialPhase"]
    }
    X, Y, Z, kmin = fgb.get_fd_tdixyz(template=template, **kwargs)
    grid = (1.0 / fgb.T) * np.arange(kmin, kmin + X.shape[1])
    return [
        representations.FrequencySeries(grid=grid, entries=X.squeeze()),
        representations.FrequencySeries(grid=grid, entries=Y.squeeze()),
        representations.FrequencySeries(grid=grid, entries=Z.squeeze())
    ]
def patch_fd_tdixyz_for_fastgb(fgb):
    fgb._get_fd_tdixyz = fgb.get_fd_tdixyz
    def _wrapped_fd_tdixyz(_src, **kwargs):
        if hasattr(_src, "dtype") and not hasattr(_src, "keys"):
            _src = dict(zip(_src.dtype.names, _src))
        arr = np.zeros((1, 8))
        arr[0, 0] = _src.get("Frequency", 0.0)
        arr[0, 1] = _src.get("FrequencyDerivative", 0.0)
        arr[0, 2] = _src.get("Amplitude", 0.0)
        arr[0, 3] = _src.get("EclipticLatitude", 0.0)
        arr[0, 4] = _src.get("EclipticLongitude", 0.0)
        arr[0, 5] = _src.get("Polarization", 0.0)
        arr[0, 6] = _src.get("Inclination", 0.0)
        arr[0, 7] = _src.get("InitialPhase", 0.0)
        return fgb._get_fd_tdixyz(template=arr, **kwargs)
    fgb.get_fd_tdixyz = _wrapped_fd_tdixyz

dname = {'Frequency':'Frequency', 
     'Frequency Derivative':'FrequencyDerivative',
     'Amplitude':'Amplitude', 'Ecliptic Longitude':'EclipticLongitude',
     'Initial Phase':'InitialPhase', 'Polarization':'Polarization', 
     'Ecliptic Latitude':'EclipticLatitude',
     'Inclination':'Inclination'}

class GBEval:
    """
    Class for Galactic Binary evaluation in LISA data challenges.

    Attributes
    ----------
    workdir : str
        Working directory path.
    team : str
        Name of the team being evaluated.
    inj_cat : np.recarray
        Injection catalog.
    sub_cat : np.recarray
        Submission catalog.

    Methods
    -------
    get_pdf(i_inj=None, i_sub=None, full_chain=False):
        Retrieves PDF data for a specific injection or submission index.
    load_submission(what):
        Converts a YAML submission file into a recarray.
    compute_overlap(s1, s2, oversample=2, A1=None, E1=None, returnAE=False):
        Computes the overlap between two signals.
    ...
    """

    _cache = {}

    def __new__(cls, team, workdir, *args, **kwargs):
        """
        Create a new instance or retrieve it from the cache if it already exists.

        Parameters
        ----------
        team : str
            Name of the team being evaluated.
        workdir : str
            Working directory path.

        Returns
        -------
        GBEval
            A new or cached instance of GBEval for the specified team.
        """
        version = kwargs.get("version", None)  # <-- EXTRACTION
        key = (team, version)
        if key in cls._cache:
            print(f"Using cached GBEval instance for team: {team}, version: {version}")
            return cls._cache[key]
        instance = super(GBEval, cls).__new__(cls)
        cls._cache[key] = instance
        return instance
        
    def __init__(self, team, workdir, sangria_fn='LDC2_sangria_training_v2.h5',
                 submitted_noise=False, version=None):
        """
        Initializes the GBEval class.

        Parameters
        ----------
        team : str
            The name of the team being evaluated.
        workdir : str
            The working directory path.
        sangria_fn : str, optional
            The filename for the sangria dataset (default is 'LDC2_sangria_training_v2.h5').
        submitted_noise : bool, optional
            Indicates whether to use submitted noise (default is False).
        """
        if hasattr(self, '_initialized') and self._initialized:
            return                 
        self.workdir = workdir
        self.data_loaded = False 
        self.version = version
        #print("workdir:",workdir)
        self.team = team
        print("team:", team)
        if version == "old":
            self.teamdir = os.path.join(workdir, f"{team}_old")
        else:
            self.teamdir = os.path.join(workdir, team)
        os.makedirs(os.path.dirname(self.teamdir), exist_ok=True)
        self.color = self.colorsub(self.team)
        print("teamdir:", os.path.join(workdir, team))
        self.inj_cat = self.load_injection(sangria_fn=os.path.join(workdir, sangria_fn))
        self.inj_cat = self.inj_cat[self.inj_cat["snr"]>4]
        self.sub_cat, self.tech_cat = self.load_submission('catalog')
        if self.sub_cat is None:
            raise ValueError(f"Data for team {self.team} could not be loaded. Verify the mapping and submission files.")

        print("Loading candidate catalogs and noise model")
        self.noise, self.noise_name = self.load_noise(submitted_noise)
        tdidata = TDI.load(os.path.join(workdir, sangria_fn), "obs/tdi")
        dt = tdidata.X.attrs["dt"]
        df = 1/len(tdidata.t)/dt
        #self.GB = FastGB(delta_t=dt, T=1/df)
        if self.team in ["eth", "Gee-moo"] or (self.team == "apc-l2it" and self.version in [None, "new"]):
            T = 1 / df
            N = int(T / dt)
            orbits = get_default_orbits()
            self.GB = VFastGB(delta_t=dt, T=T, N=N, orbits=orbits)
            patch_fd_tdixyz_for_fastgb(self.GB)
            self.get_tdi_repr = lambda _src: self.GB.get_fd_tdixyz(_src)
        else:
            self.GB = FastGB(delta_t=dt, T=1/df)
        self.sangria_fn=sangria_fn
        self._initialized = True

    def get_label(self):
        """
        Generate a unique label for this GBEval instance, based on team and version.
    
        - If version is None → team name only.
        - If version is specified → team_version.
    
        Returns
        -------
        str
            A string like 'apc-l2it' (if version is None),
            or 'apc-l2it_new', 'apc-l2it_old', etc.
        """
        return self.team if self.version is None else f"{self.team}_{self.version}"

  
    def colorsub(self, namesub):
        """
        Retrieve the plotting color for a given team name.

        Parameters
        ----------
        namesub : str
            Team name or identifier.

        Returns
        -------
        str
            Corresponding color code.
        """
        colors = {'apc-l2it': 'b',
                  'msfc-montana': 'r',
                  'eth': 'g',
                  'erebor': 'Tab:orange',
                  'Gee-moo': 'Tab:purple',
                  'APC': 'b',
                  'USA': 'r',
                  'ETH': 'g',
                  'AEI': 'Tab:orange',
                  'GEE': 'Tab:purple'}
        if namesub in list(colors.keys()):
            return colors[namesub]
        else: 
            return 'k'         
            
        
    def get_pdf(self, i_inj=None, i_sub=None, full_chain=False):
        """
        Retrieves the posterior distribution for a specific injection or submission index.

        Parameters
        ----------
        i_inj : int, optional
            Index of the injection to retrieve (default is None).
        i_sub : int, optional
            Index of the submission to retrieve (default is None).
        full_chain : bool, optional
            Whether to return the full chain (default is False).

        Returns
        -------
        np.recarray or pd.DataFrame
            The posterior distribution data.
        """


        if i_inj is not None:
            if not self.match[i_inj]:
                print("no match")
                return
            i_c = np.argmax(np.array(self.match[i_inj])[:,1])
            i_sub = int(np.array(self.match[i_inj])[i_c,0])

        if self.team =='eth':
            f0 = self.sub_cat["Frequency"][i_sub]
            idx = np.argmin(np.abs(self.pdf_f0-f0*1000))
            csv_file = self.pdf_file[idx]
            ldc_chain = np.genfromtxt(csv_file, names=True, delimiter=",")
            ldc_chain["Frequency"] *= 1e-3
            negative_longitude_mask = ldc_chain["EclipticLongitude"] < 0
            ldc_chain["EclipticLongitude"][negative_longitude_mask] += 2*np.pi
            return ldc_chain
        
        if self.team =='apc-l2it':
            if self.version == "old":
                f0 = self.sub_cat["Frequency"][i_sub]
                idx = np.argmin(np.abs(self.pdf_f0-f0*1000))
                csv_file = self.pdf_file[idx]
                ldc_chain = np.genfromtxt(csv_file, names=True, delimiter=",")
                if full_chain:
                    return ldc_chain
                if f'Frequency_{i_sub}' not in ldc_chain.dtype.names:
                    return None
                names = [n for n in ldc_chain.dtype.names if n.split('_')[-1]==str(i_sub)]
                ldc_chain = ldc_chain[names]
                names_ = [n.split("_")[0] for n in names]
                ldc_chain.dtype.names = names_
                ldc_chain["Frequency"] *= 1e-3
                return ldc_chain
            elif self.version in [None, "new"]:
                h5_file_path = os.path.join(self.teamdir, 'GB', f"{i_sub}.h5")
                if not os.path.exists(h5_file_path):
                    return None
                with h5py.File(h5_file_path, 'r') as f:
                    data = f['posterior'][:]
                df = pd.DataFrame(data)
                df_filtered = df[['ecliptic_longitude', 'ecliptic_latitude', 'inclination',
                                  'amplitude', 'frequency', 'frequency_dot', 'loglik', 'logprio']].copy()
                df_filtered['InitialPhase'] = 0.5 * (df['phi_L'] - df['phi_R'])
                df_filtered["InitialPhase"] = np.mod(df_filtered["InitialPhase"], 2 * np.pi)
                df_filtered['Polarization'] = df['phi_L'] + df['phi_R']
                df_filtered["Polarization"] = np.mod(df_filtered["Polarization"], 2 * np.pi)
                df_filtered['Frequency'] = df_filtered['frequency']
                df_filtered['Amplitude'] = df_filtered['amplitude']
                df_filtered['FrequencyDerivative'] = df_filtered['frequency_dot']
                df_filtered['EclipticLongitude'] = df_filtered['ecliptic_longitude']
                df_filtered['EclipticLatitude'] = df_filtered['ecliptic_latitude']
                df_filtered['Inclination'] = df_filtered['inclination']
                columns = ['Frequency', 'Amplitude', 'FrequencyDerivative', 'EclipticLongitude',
                           'InitialPhase', 'Polarization', 'EclipticLatitude', 'Inclination', 'loglik', 'logprio']
                ldc_chain = np.rec.fromarrays([df_filtered[c].to_numpy() for c in columns], names=columns)
                return ldc_chain
        if self.team == 'Gee-moo':
            h5_file_path = os.path.join(self.teamdir, 'GB', f"{i_sub}.h5")
            if not os.path.exists(h5_file_path):
                return None
            with h5py.File(h5_file_path, 'r') as f:
                data = f['posterior'][:]
            df = pd.DataFrame(data)
            df_filtered = df[['ecliptic_longitude', 'ecliptic_latitude', 'inclination', 'amplitude', 'frequency', 'frequency_dot']].copy()
            df_filtered.loc[:, 'InitialPhase'] = 0.5 * (df['phi_L'] - df['phi_R'])
            df_filtered.loc[:, 'Polarization'] = df['phi_L'] + df['phi_R']
            df_filtered["InitialPhase"] = np.mod(df_filtered["InitialPhase"], 2 * np.pi)
            df_filtered["Polarization"] = np.mod(df_filtered["Polarization"], 2 * np.pi)
            df_filtered.rename(columns={'frequency': 'Frequency', 'amplitude': 'Amplitude',
                                        'frequency_dot': 'FrequencyDerivative', 
                                        'ecliptic_longitude': 'EclipticLongitude',
                                        'ecliptic_latitude': 'EclipticLatitude', 
                                        'inclination': 'Inclination'}, inplace=True)
            return df_filtered
        """
        if self.team=='msfc-montana':
            record = self.sub_cat["record"][i_sub]
            if i_sub < self.ucb_catalog.get_dataset("detections").shape[0]:
                ucb_samples_attr = self.ucb_catalog.get_attr_source_samples(record)
                ucb_samples = self.ucb_catalog.get_source_samples(record, ucb_samples_attr)
            else:
                ucb_samples_attr = self.vgb_catalog.get_attr_source_samples(record)
                ucb_samples = self.vgb_catalog.get_source_samples(record, ucb_samples_attr)
            
            pdf = ucb_samples.to_records(index=False)
            new_names = list(pdf.dtype.names).copy()
            print(dname)
            for n in dname.keys():
                if n in new_names:
                    i = new_names.index(n)
                    new_names[i] = dname[n]
            pdf.dtype.names = new_names
            return pdf
        """
        if self.team == 'msfc-montana':
            record = self.sub_cat["record"][i_sub]
            if i_sub < self.ucb_catalog.get_dataset("detections").shape[0]:
                ucb_samples_attr = self.ucb_catalog.get_attr_source_samples(record)
                ucb_samples = self.ucb_catalog.get_source_samples(record, ucb_samples_attr)
            else:
                ucb_samples_attr = self.vgb_catalog.get_attr_source_samples(record)
                ucb_samples = self.vgb_catalog.get_source_samples(record, ucb_samples_attr)

            pdf = ucb_samples.to_records(index=False)
            new_names = list(pdf.dtype.names)
            for n in dname.keys():
                if n in new_names:
                    i = new_names.index(n)
                    new_names[i] = dname[n]
            pdf.dtype.names = new_names

            required = ['Frequency','Amplitude','FrequencyDerivative','EclipticLongitude','InitialPhase','Polarization','EclipticLatitude','Inclination']
            for r in required:
                if r not in pdf.dtype.names:
                    raise ValueError("Missing parameter " + r + " in msfc-montana chain after mapping")

            return pdf

        if self.team =='erebor':
            if self.version == "old":
                submission = os.path.join(self.teamdir, "team_erebor_LDC_submission_Sangria.h5")

                with h5py.File(submission, 'r') as f:
                    samples_group = f['dgb']['samples']
                    df = pd.DataFrame(samples_group[:])
                df_filtered = df[df[0] == i_sub]
                dnames = {3: 'Frequency',
                          2: 'Amplitude',
                          4: 'FrequencyDerivative',
                          9: 'EclipticLongitude',
                          6: 'InitialPhase',
                          8: 'Polarization',
                          10: 'EclipticLatitude',
                          7: 'Inclination'}

                columns_to_keep = list(dnames.keys())

                cat = df_filtered.iloc[:, columns_to_keep]

                cat = cat.rename(columns=dnames)
                cat["InitialPhase"] *= -1.

                cat.index = [i for i in range(len(cat))]
                
                    
                numpy_cat = cat.to_numpy()
                dtype = np.dtype([('Frequency', '<f8'), 
                                  ('Amplitude', '<f8'), 
                                  ('FrequencyDerivative', '<f8'), 
                                  ('EclipticLongitude', '<f8'), 
                                  ('InitialPhase', '<f8'), 
                                  ('Polarization', '<f8'), 
                                  ('EclipticLatitude', '<f8'), 
                                  ('Inclination', '<f8')])                
                ldc_chain = np.empty(numpy_cat.shape[0], dtype=dtype)
                for i, col_name in enumerate(cat.columns):
                    ldc_chain[col_name] = numpy_cat[:, i]
                ldc_chain = np.array(ldc_chain, dtype=dtype)         
                return ldc_chain
            elif self.version in [None, "new"]:
                i_file = i_sub // 500
                filename = os.path.join(self.teamdir, f"erebor_training_catalogs_v1.0.4_gb_all_chain_file_{i_file:04d}.h5")
                if not os.path.exists(filename):
                    raise FileNotFoundError(f"Chain file not found: {filename}")
                groupname = f"/TRAINING_EREBOR_GB_2024_4_20_{i_sub:08d}_chain"
                df = pd.read_hdf(filename, key=groupname)
                
                if full_chain:
                    return df

                df_filtered = df[['Ecliptic Longitude', 'Ecliptic Latitude', 'Inclination', 'Amplitude', 'Frequency', 'Frequency Derivative']].copy()
                df_filtered['InitialPhase'] = df['Initial Phase']
                df_filtered['Polarization'] = df['Polarization']
                df_filtered['Frequency'] = df_filtered['Frequency']
                df_filtered['Amplitude'] = df_filtered['Amplitude']
                df_filtered['FrequencyDerivative'] = df_filtered['Frequency Derivative']
                df_filtered['EclipticLongitude'] = df_filtered['Ecliptic Longitude']
                df_filtered['EclipticLatitude'] = df_filtered['Ecliptic Latitude']
                df_filtered['Inclination'] = df_filtered['Inclination']
                df_filtered["InitialPhase"] = np.mod(df_filtered["InitialPhase"], 2 * np.pi)
                df_filtered["Polarization"] = np.mod(df_filtered["Polarization"], 2 * np.pi)
                columns = ['Frequency', 'Amplitude', 'FrequencyDerivative', 'EclipticLongitude', 'InitialPhase', 'Polarization', 'EclipticLatitude', 'Inclination']
                ldc_chain = np.rec.fromarrays([df_filtered[c].to_numpy() for c in columns], names=columns)
                return ldc_chain

                
    def load_submission(self, what):
        """
        Converts a YAML submission file into a recarray.

        Parameters
        ----------
        what : str
            The type of submission to load ('catalog').

        Returns
        -------
        np.recarray
            Submission data.
        """
        global dname
        if self.team=="eth":
            yml_solution = os.path.join(self.teamdir, "ETH-LDC2-sangria-training-v2-training-gb-only.yaml")
            yml_solution = os.path.join(self.teamdir, "ETH-LDC2-sangria-training-v2-training-gb-cut.yaml")
            if not os.path.exists(yml_solution):
                download(yml_solution)
            csv_dir = os.path.join(self.teamdir, "Chain")
            if not os.path.exists(csv_dir):
                download(csv_dir)
            self.pdf_file = sorted(glob.glob(os.path.join(csv_dir, "*.csv")))
            self.pdf_f0 = [float(fn.split('frequency')[-1].split('nHz')[0])/10**6 for fn in self.pdf_file]
            if what=='catalog':
                L = yaml.load(open(yml_solution, "r"), yaml.Loader)
                df = pd.DataFrame(L["estimates"])
                names = list(df.columns)
                cat = np.rec.fromarrays([np.nan*np.zeros((len(df)))]*len(names),
                                        names=names)
                for i_n, n in enumerate(df.columns):
                    v = [df[n][i] for i in range(len(df))]
                    v = np.array([float(e) for e in v])
                    cat[n] = v[:]
                units = L["units"]
                if units["Frequency"]=='mHz':
                    cat["Frequency"] *= 1e-3
                negative_longitude_mask = cat["EclipticLongitude"] < 0
                cat["EclipticLongitude"][negative_longitude_mask] += 2*np.pi
                idx2 = np.arange(len(df))
                cat = recf.append_fields(cat, ['index'], [idx2], usemask=False)
                core = ['Frequency', 'FrequencyDerivative', 'Amplitude', 'EclipticLongitude', 'InitialPhase', 'Polarization', 'EclipticLatitude', 'Inclination']
                ordered_core = [c for c in core if c in cat.dtype.names]
                remaining = [c for c in cat.dtype.names if c not in ordered_core]
                cat = cat[ordered_core + remaining]
                return cat, cat[['index', 'IntrinsicSNR']]

        if self.team=="apc-l2it":
            if self.version == "old":
                yml_solution = os.path.join(self.teamdir, "lejeune-ldc2a-training-gb-new.yaml")
                if not os.path.exists(yml_solution):
                    download(yml_solution)
                csv_dir = os.path.join(self.teamdir, "pdf-new")
                if not os.path.exists(csv_dir):
                    download(csv_dir)
                self.pdf_file = sorted(glob.glob(os.path.join(csv_dir, "*.csv")))
                pdf_fmin = [float(fn.split('-')[-2]) for fn in self.pdf_file]
                pdf_fmax = [float(fn.split('-')[-1].split(".pdf")[0]) for fn in self.pdf_file]
                self.pdf_f0 = (np.array(pdf_fmin)+np.array(pdf_fmax))/2.
                if what=='catalog':
                    L = yaml.load(open(yml_solution, "r"), yaml.Loader)
                    df = pd.DataFrame(L["estimates"])
                    names_err = [n+'_error' for n in df.columns]
                    names = list(df.columns)+names_err
                    cat = np.rec.fromarrays([np.nan*np.zeros((len(df)))]*len(names),
                                            names=names)
                    for i_n, n in enumerate(df.columns):
                        v = [df[n][i].split(" +/- ") for i in range(len(df))]
                        v = np.array([[float(e[0]), float(e[1])] for e in v])
                        cat[n] = v[:,0]
                        cat[names_err[i_n]] = v[:,1]
                    units = L["units"]
                    if units["Frequency"]=='mHz':
                        cat["Frequency"] *= 1e-3
                        cat["Frequency_error"] *= 1e-3
                    idx2 = np.arange(len(df))
                    cat = recf.append_fields(cat, ['index'], [idx2], usemask=False)
                return cat, cat[['index']]
                
            elif self.version in [None, "new"]:
                h5_file = os.path.join(self.teamdir, "catalog_gb.h5")
                if not os.path.exists(h5_file):
                    raise FileNotFoundError(f"Submission catalog file not found: {h5_file}")
                with h5py.File(h5_file, "r") as f:
                    df = pd.DataFrame(f["GB"]["detection"][:])
                
                df["InitialPhase"] = 0.5 * (df["phi_L"] - df["phi_R"])
                df["InitialPhase"] = np.mod(df["InitialPhase"], 2 * np.pi)
                df["Polarization"] = df["phi_L"] + df["phi_R"]
                df["Polarization"] = np.mod(df["Polarization"], 2 * np.pi)
                df["InitialPhase_error"] = 0.5 * np.sqrt(df["phi_L_error"] ** 2 + df["phi_R_error"] ** 2)
                df["Polarization_error"] = np.sqrt(df["phi_L_error"] ** 2 + df["phi_R_error"] ** 2)
                df["InitialPhase_error"] = 0.5 * np.sqrt(df["phi_L_error"] ** 2 + df["phi_R_error"] ** 2)
                df["Polarization_error"] = np.sqrt(df["phi_L_error"] ** 2 + df["phi_R_error"] ** 2)
                
                df["InitialPhase_lower_conf"] = 0.5 * (df["phi_L_lower_conf"] - df["phi_R_lower_conf"])
                df["InitialPhase_upper_conf"] = 0.5 * (df["phi_L_upper_conf"] - df["phi_R_upper_conf"])
                df["Polarization_lower_conf"] = df["phi_L_lower_conf"] + df["phi_R_lower_conf"]
                df["Polarization_upper_conf"] = df["phi_L_upper_conf"] + df["phi_R_upper_conf"]
                
                df["record"] = df.index
                df["index"] = np.arange(len(df))

                Swap_name = {"Frequency": "frequency",
                             "FrequencyDerivative": "frequency_dot",
                             "Amplitude": "amplitude",
                             "EclipticLongitude": "ecliptic_longitude",
                             "InitialPhase": "InitialPhase",
                             "Polarization": "Polarization",
                             "EclipticLatitude": "ecliptic_latitude",
                             "Inclination": "inclination"}


                suffixes = ["", "_error", "_lower_conf", "_upper_conf"]
                
                for new, old in Swap_name.items():
                    for suffix in suffixes:
                        src = old + suffix
                        dst = new + suffix
                        if src in df.columns:
                            df[dst] = df[src]

                columns_tech = ["solution_id", "source_id", "quality_flags",
                                "pt_temperature", "posterior", "loglik", "logprio",
                                "loglik_error", "logprio_error", "loglik_lower_conf",
                                "logprio_lower_conf", "loglik_upper_conf", "logprio_upper_conf", "record", "index"]

                columns_data = ["source_id", "snr",
                                "EclipticLongitude", "EclipticLatitude", "Inclination",
                                "Amplitude", "Frequency", "FrequencyDerivative",
                                "InitialPhase", "Polarization",
                                "phi_L", "phi_R",
                                "EclipticLongitude_error", "EclipticLatitude_error", "Inclination_error",
                                "Amplitude_error", "Frequency_error", "FrequencyDerivative_error",
                                "InitialPhase_error", "Polarization_error",
                                "phi_L_error", "phi_R_error",
                                "EclipticLongitude_lower_conf", "EclipticLatitude_lower_conf", "Inclination_lower_conf",
                                "Amplitude_lower_conf", "Frequency_lower_conf", "FrequencyDerivative_lower_conf",
                                "InitialPhase_lower_conf", "Polarization_lower_conf",
                                "phi_L_lower_conf", "phi_R_lower_conf",
                                "EclipticLongitude_upper_conf", "EclipticLatitude_upper_conf", "Inclination_upper_conf",
                                "Amplitude_upper_conf", "Frequency_upper_conf", "FrequencyDerivative_upper_conf",
                                "InitialPhase_upper_conf", "Polarization_upper_conf",
                                "phi_L_upper_conf", "phi_R_upper_conf", "record", "index"]

                cat = np.rec.fromarrays(
                    [df[c].to_numpy() for c in df.columns],
                    names=df.columns.to_list())
                core = ['Frequency', 'FrequencyDerivative', 'Amplitude', 'EclipticLongitude', 'InitialPhase', 'Polarization', 'EclipticLatitude', 'Inclination']
                columns_data = [c for c in core if c in columns_data] + [c for c in columns_data if c not in core]
                return cat[columns_data], cat[columns_tech]


        if self.team == "Gee-moo" and what == 'catalog':
            GB_fn = os.path.join(self.teamdir, 'catalog.h5')
            self.pdf_file = sorted(glob.glob(os.path.join(self.teamdir, 'GB', "*.h5")))
            
            if not os.path.exists(GB_fn):
                download(GB_fn)
            
            with h5py.File(GB_fn, 'r') as f:
                samples_group = f['GB']['detection']
                df = pd.DataFrame(samples_group[:])
                
            df_filtered = df[['source_id', 'ecliptic_longitude', 'ecliptic_latitude', 'inclination', 'amplitude', 
                              'frequency', 'frequency_dot', 'ecliptic_longitude_error', 'ecliptic_latitude_error', 
                              'inclination_error', 'amplitude_error', 'frequency_error', 'frequency_dot_error']].copy()

            df_filtered.loc[:, 'InitialPhase'] = 0.5 * (df['phi_L'] - df['phi_R'])
            df_filtered.loc[:, 'Polarization'] = df['phi_L'] + df['phi_R']
            df_filtered.loc[:, 'InitialPhase_error'] = 0.5 * np.sqrt(df['phi_L_error']**2 + df['phi_R_error']**2)
            df_filtered.loc[:, 'Polarization_error'] = np.sqrt(df['phi_L_error']**2 + df['phi_R_error']**2)

            dnames = {'frequency': 'Frequency',
                      'amplitude': 'Amplitude',
                      'frequency_dot': 'FrequencyDerivative',
                      'ecliptic_longitude': 'EclipticLongitude',
                      'ecliptic_latitude': 'EclipticLatitude',
                      'inclination': 'Inclination',
                      'frequency_error': 'Frequency_error',
                      'amplitude_error': 'Amplitude_error',
                      'frequency_dot_error': 'FrequencyDerivative_error',
                      'ecliptic_longitude_error': 'EclipticLongitude_error',
                      'ecliptic_latitude_error': 'EclipticLatitude_error',
                      'inclination_error': 'Inclination_error'}
            df_filtered["InitialPhase"] = np.mod(df_filtered["InitialPhase"], 2 * np.pi)
            df_filtered["Polarization"] = np.mod(df_filtered["Polarization"], 2 * np.pi)
            df_filtered = df_filtered.rename(columns=dnames)
            df_filtered['record'] = df_filtered.index
            df_filtered['index'] = np.arange(len(df_filtered))
            names = list(df_filtered.columns)
            cat = np.rec.fromarrays([df_filtered[v].to_numpy() for v in names], names=names)
            columns_tech = ['index', 'record', 'solution_id', 'source_id', 'quality_flags', 'pt_temperature', 'posterior', 'snr']
            available_columns = [col for col in columns_tech if col in cat.dtype.names]
            core = ['Frequency', 'FrequencyDerivative', 'Amplitude', 'EclipticLongitude', 'InitialPhase', 'Polarization', 'EclipticLatitude', 'Inclination']
            ordered_core = [c for c in core if c in cat.dtype.names]
            remaining = [c for c in cat.dtype.names if c not in ordered_core]
            cat = cat[ordered_core + remaining]
            return cat, cat[available_columns]

        if self.team=="msfc-montana" and what=='catalog':
            ucb_fn = os.path.join(self.teamdir, 'UCB.h5')
            vgb_fn = os.path.join(self.teamdir, 'VGB.h5')
            if not os.path.exists(ucb_fn):
                download(ucb_fn)
            if not os.path.exists(vgb_fn):
                download(vgb_fn)
            catalogs = GWCatalogs.create(GWCatalogType.UCB, self.teamdir, "UCB.h5")
            catalogs_vgb = GWCatalogs.create(GWCatalogType.UCB, self.teamdir, "VGB.h5")
            self.ucb_catalog = catalogs.get_last_catalog()
            self.vgb_catalog = catalogs_vgb.get_last_catalog()
            T = self.ucb_catalog.get_dataset("detections")
            T_vgb = self.vgb_catalog.get_dataset("detections")
            T = pd.concat([T, T_vgb])
            #T = T[T["evidence"]>0.9]
            dname["evidence"] = 'evidence'
            N = len(dname.keys())
            cat = np.rec.fromarrays([np.nan*np.zeros((len(T)))]*N,
                                    names=list(dname.values()))
            for k,v in dname.items():
                cat[v] = T[k]
            idx1 = [i for i in T.index]
            idx2 = np.arange(len(T))
            cat = recf.append_fields(cat, ['record', 'index'],
                                     [np.array(idx1), idx2], usemask=False)
            return cat, cat[['record', 'index', 'evidence']]

        if self.team=="erebor":
            if self.version == "old":
                submission = os.path.join(self.teamdir, "team_erebor_LDC_submission_Sangria.h5")
                binary_ids = get_dgb_samples(submission, column=0)
                binary_uid = np.array(list(set(binary_ids))).astype('int')
                dnames = {'Frequency':3, 'Amplitude':2, 'FrequencyDerivative':4,
                          'EclipticLongitude':9, 
                          'InitialPhase':6,
                          'Polarization':8,
                          'EclipticLatitude':10,
                          'Inclination':7}
                names = list(dnames.keys())
                cat = np.rec.fromarrays([np.nan*np.zeros((len(binary_uid)))]*len(names),
                                        names=names)
                #inds = [np.where(binary_ids.astype(int) ==  i)[0][0] for i in binary_uid]
                index_dict = {value: idx for idx, value in enumerate(binary_ids)}
                inds = [index_dict[i] for i in binary_uid]
                for k,v in dnames.items():
                    cat[k] = get_dgb_samples(submission, inds=inds, column=v)
                idx = np.arange(len(cat))
                cat["InitialPhase"] *= -1.
                cat = recf.append_fields(cat, ['index'], [idx], usemask=False)
                return cat, cat[['index']]
            elif self.version in [None, "new"]:            
                h5_file = os.path.join(self.teamdir, "erebor_training_catalogs_v1.0.4_gb_main_chain_file.h5")
                if not os.path.exists(h5_file):
                    raise FileNotFoundError(f"Submission catalog file not found: {h5_file}")
                df = pd.read_hdf(h5_file, key="detections")
                df["record"] = df.index
                df["index"] = np.arange(len(df))
                df["Inclination"] = np.arccos(df["cosinc"].clip(-1, 1))
                dname = {"Frequency": "Frequency",
                         "FrequencyDerivative": "Frequency Derivative",
                         "Amplitude": "Amplitude",
                         "EclipticLongitude": "Ecliptic Longitude",
                         "InitialPhase": "Initial Phase",
                         "Polarization": "Polarization",
                         "EclipticLatitude": "Ecliptic Latitude",
                         "Inclination": "Inclination"}
                for new, old in dname.items():
                    if old in df.columns:
                        df[new] = df[old]
                columns_data = ["Frequency", "FrequencyDerivative", "Amplitude", "EclipticLongitude", "InitialPhase", "Polarization", "EclipticLatitude", "Inclination", "index", "SNR"]
                columns_tech = ["Group ID", "Confidence", "Parent", "chain file", "record", 'cosinc', 'sinlat', 'coslat',]
                cat = np.rec.fromarrays([df[c].to_numpy() for c in df.columns], names=df.columns.to_list())
                return cat[columns_data], cat[columns_tech]
                
    #def apc_l2it_noise_model(self, pars, frqs, option="A", arm_len=2.5e9, fband=None):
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

    def erebor_noise_model(self, pars, frqs, option="A", arm_len=2.5e9, fband=None, log_amp=False):
        """
        Erebor noise model using LISA conventions, based on arXiv:2405.04690v2.
    
        Parameters
        ----------
        pars : ndarray
            Array of 9 parameters:
            [sqrtSoms_A, sqrtSacc_A, sqrtSoms_E, sqrtSacc_E, Afg, alpha, fk, s1, s2]
        frqs : ndarray
            Frequency grid [Hz]
        option : str
            Channel label ("A", "E", or "AE")
        arm_len : float or None
            Arm length of the detector [m]. If None, use self.ldc.data["Larm"]
        fband : unused
            Reserved for compatibility
        log_amp : bool
            If True, return log10 of the PSD
    
        Returns
        -------
        ndarray
            Power spectral density for Erebor model evaluated on frqs
        """
        sqrtSoms_A, sqrtSacc_A, sqrtSoms_E, sqrtSacc_E, Afg, alpha, fk, s1, s2 = pars
    
        Soms_A = sqrtSoms_A**2
        Sacc_A = sqrtSacc_A**2
        Soms_E = sqrtSoms_E**2
        Sacc_E = sqrtSacc_E**2
    
        omega = 2 * np.pi * frqs
        x = omega * arm_len / CONST_C
    
        Spm_A = Sacc_A * (1 / (CONST_C * omega))**2
        Spm_A *= (1 + (0.4e-3 / frqs)**2) * (1 + (frqs / 8e-3)**4)
        Sop_A = Soms_A * (omega / CONST_C)**2 * (1 + (2e-3 / frqs)**4)
        psd_A = 8 * np.sin(x)**2 * (2 * Spm_A * (3 + 2 * np.cos(x) + np.cos(2 * x)) + Sop_A * (2 + np.cos(x)))
    
        Spm_E = Sacc_E * (1 / (CONST_C * omega))**2
        Spm_E *= (1 + (0.4e-3 / frqs)**2) * (1 + (frqs / 8e-3)**4)
        Sop_E = Soms_E * (omega / CONST_C)**2 * (1 + (2e-3 / frqs)**4)
        psd_E = 8 * np.sin(x)**2 * (2 * Spm_E * (3 + 2 * np.cos(x) + np.cos(2 * x)) + Sop_E * (2 + np.cos(x)))
    
        if option == "A":
            psd_instr = psd_A
        elif option == "E":
            psd_instr = psd_E
        else:
            psd_instr = 0.5 * (psd_A + psd_E)
    
        hfg = 0.5 * Afg * frqs**(-7 / 3) * np.exp(-s1 * frqs**alpha) * (1 + np.tanh(-s2 * (frqs - fk)))
        psd_fg = 6 * x**2 * np.sin(x)**2 * hfg
    
        psd = psd_instr + psd_fg
    
        if log_amp:
            return np.log10(psd)
    
        return psd

    def erebor_noise_true_model(self, frqs, option="A", arm_len=2.5e9):
        """
        Compute the Erebor true noise model using fixed parameters.
    
        Parameters
        ----------
        frqs : array_like
            Frequency array in Hz.
        option : str
            Channel: 'A', 'E' or 'AE'.
        arm_len : float
            LISA arm length in meters.
    
        Returns
        -------
        ndarray
            Power Spectral Density (PSD) as array aligned with `frqs`.
        """
        psd_true = [7.9e-12, 2.4e-15, 7.9e-12, 2.4e-15]
        gal_true = [3.3e-44, 1.2, 2.8e-3, 1763.3, 1686.3]
        pars = np.concatenate([psd_true, gal_true])
        sqrtSoms_A, sqrtSacc_A, sqrtSoms_E, sqrtSacc_E, Afg, alpha, fk, s1, s2 = pars
    
        Soms_A = sqrtSoms_A**2
        Sacc_A = sqrtSacc_A**2
        Soms_E = sqrtSoms_E**2
        Sacc_E = sqrtSacc_E**2
        omega = 2 * np.pi * frqs
        x = omega * arm_len / CONST_C
    
        Spm_A = Sacc_A * (1 / (CONST_C * omega))**2
        Spm_A *= (1 + (0.4e-3 / frqs)**2) * (1 + (frqs / 8e-3)**4)
        Sop_A = Soms_A * (omega / CONST_C)**2 * (1 + (2e-3 / frqs)**4)
        psd_A = 8 * np.sin(x)**2 * (2 * Spm_A * (3 + 2 * np.cos(x) + np.cos(2 * x)) + Sop_A * (2 + np.cos(x)))
    
        Spm_E = Sacc_E * (1 / (CONST_C * omega))**2
        Spm_E *= (1 + (0.4e-3 / frqs)**2) * (1 + (frqs / 8e-3)**4)
        Sop_E = Soms_E * (omega / CONST_C)**2 * (1 + (2e-3 / frqs)**4)
        psd_E = 8 * np.sin(x)**2 * (2 * Spm_E * (3 + 2 * np.cos(x) + np.cos(2 * x)) + Sop_E * (2 + np.cos(x)))
    
        if option == "A":
            psd_instr = psd_A
        elif option == "E":
            psd_instr = psd_E
        else:
            psd_instr = 0.5 * (psd_A + psd_E)
    
        hfg = 0.5 * Afg * frqs**(-7 / 3) * np.exp(-s1 * frqs**alpha) * (1 + np.tanh(-s2 * (frqs - fk)))
        psd_fg = 6 * x**2 * np.sin(x)**2 * hfg
    
        return psd_instr + psd_fg

        
    def load_noise(self, submitted_noise=False):
        """
        Loads the noise power spectral density (PSD) for the LISA mission.

        Parameters
        ----------
        submitted_noise : bool, optional
            If True, uses team-submitted noise PSDs; otherwise, uses the default
            "sangria" model (default is False).

        Returns
        -------
        tuple
            - `spline`: Interpolated function for the noise PSD.
            - `str`: Name of the noise model.

        Notes
        -----
        For specific teams, their submitted noise models are fetched if `submitted_noise=True`. 
        Otherwise, the default "sangria" noise model is used.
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
            if self.team=='apc-l2it':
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

            if self.team == "erebor":
                if self.version == "old":
                    frqs = np.logspace(-4., -1.9, 100)
                    ldc_noise = AnalyticNoise(frqs, model="sangria", wd=1)
                    f = spline(frqs, ldc_noise.psd(option='A'))
                    return f, self.team
                elif self.version in [None, "new"]:
                    frqs = np.logspace(-4., -1.9, 1000)
                    psd = self.erebor_noise_true_model(frqs)
                    f = spline(frqs, psd)
                    return f, self.team

                """    
                elif self.version in [None, "new"]:
                    noise_file = os.path.join(self.teamdir, "erebor_training_catalogs_v1.0.4_parameter_estimation_psd.h5")
                    with h5py.File(noise_file, "r") as f:
                        psd = f["mcmc/chain/psd"][:, :, :, 0, :]
                        gal = f["mcmc/chain/galfor"][:, :, :, 0, :]

                    sqrtSoms_A = np.mean(psd[:, :, :, 0])
                    sqrtSacc_A = np.mean(psd[:, :, :, 1])
                    sqrtSoms_E = np.mean(psd[:, :, :, 2])
                    sqrtSacc_E = np.mean(psd[:, :, :, 3])

                    Afg   = np.mean(gal[:, :, :, 0])
                    alpha = np.mean(gal[:, :, :, 1])
                    fk    = np.mean(gal[:, :, :, 2])
                    s1    = np.mean(gal[:, :, :, 3])
                    s2    = np.mean(gal[:, :, :, 4])

                    pars = np.array([sqrtSoms_A, sqrtSacc_A, sqrtSoms_E, sqrtSacc_E, Afg, alpha, fk, s1, s2])
                    frqs = np.logspace(-4., -1.9, 100)
                    psd = self.erebor_noise_model(pars, frqs)
                    f = spline(frqs, psd)
                    return f, self.team
                """        
        frequencies = np.logspace(-4., -1.9, 1000)
        ldc_noise = AnalyticNoise(frequencies, model="sangria", wd=1)
        f = spline(frequencies, ldc_noise.psd(option='A'))
        return f, 'sangria'

    def load_injection(self, sangria_fn, pop=['dgb', 'igb', 'vgb'], snr_thresh=2):
        """Load a light version of the true catalog used to build the dataset,
        based on some SNR threshold. .
        """
        if not os.path.exists(sangria_fn):
            download(sangria_fn)
        pop_str = '-'.join(pop)
        light_injection = os.path.join(self.workdir,f"gb_light_catalog.npy")
        if not os.path.exists(light_injection):
            cat = get_light_gb_injection(sangria_fn)
            np.save(light_injection, cat)
        else:
            cat = np.load(light_injection)
        for p in ["dgb", "igb", "vgb"]:
            if p not in pop:
                cat = cat[~cat["type"]==p]
        filtered_cat = cat[cat["snr"] > snr_thresh]
        indices = np.arange(len(filtered_cat))
        filtered_cat = rfn.append_fields(filtered_cat, 'Index', indices, usemask=False)
        return filtered_cat
        
    def filter_template_keys(self, template):
        """
        Returns a filtered copy of the input template dict, keeping only the
        waveform-relevant parameters.

        Parameters
        ----------
        template : dict
            Input dictionary containing candidate parameters.

        Returns
        -------
        dict
            Filtered dictionary with only waveform keys.
        """
        ordered_keys = ["Frequency", "FrequncyDerivative", "Amplitude",
                        "EclipticLongitude", "InitialPhase", "Polarization",
                        "EclipticLatitude", "Inclination"]
        return {k: template[k] for k in ordered_keys if k in template}

    def filter_template_keys(self, template):
        """
        Ensure that only waveform-relevant parameters are kept,
        and that all expected fields are present.
    
        Parameters
        ----------
        template : dict
            Input source.
    
        Returns
        -------
        dict
            Cleaned and complete dict with all expected keys.
        """
        keys = ["Frequency", "FrequencyDerivative", "Amplitude",
                "EclipticLongitude", "InitialPhase", "Polarization",
                "EclipticLatitude", "Inclination"]
        out = {}
        for k in keys:
            if k in template:
                out[k] = template[k]
            else:
                out[k] = 0.0
        return out
        
    def overlap_signals(self, signal_1, signal_2, noise):
        """Overlap of two ``(A, E, kmin)`` signals. Matching and fusion go through this method."""
        return overlap(signal_1, signal_2, noise)

    def reference_signal(self, source, oversample=2):
        """
        First signal of an overlap, and the noise that normalises it.

        Parameters
        ----------
        source : dict
            Signal parameters.
        oversample : int, optional
            Oversampling factor (default is 2).

        Returns
        -------
        tuple
            ``(A, E, kmin)`` as plain arrays, and the mean noise over its bins.
        """
        A, E, kmin = raw_waveform(self.GB, source, oversample)
        f = FrequencySeries(A, df=1 / self.GB.T, kmin=kmin).f
        return (A, E, kmin), float(np.mean(self.noise(f)))

    def compute_overlap(self, s1, s2, oversample=2, A1=None, E1=None, returnAE=False):
        """
        Computes the overlap between two signals.

        Parameters
        ----------
        s1 : dict
            First signal parameters.
        s2 : dict
            Second signal parameters.
        oversample : int, optional
            Oversampling factor (default is 2).
        A1, E1 : FrequencySeries, optional
            Precomputed frequency series for the first signal.
        returnAE : bool, optional
            Whether to return A and E series (default is False).

        Returns
        -------
        float
            Computed overlap.
        """
        s1 = self.filter_template_keys(s1)
        s2 = self.filter_template_keys(s2)
        if not returnAE and has_raw_waveforms(self.GB):
            if A1 is None:
                signal1, SA = self.reference_signal(s1, oversample)
            else:
                signal1, SA = (A1.values, E1.values, A1.attrs["kmin"]), np.mean(self.noise(A1.f))
            return self.overlap_signals(signal1, raw_waveform(self.GB, s2, oversample), float(SA))
        if A1 is None:
            A1,E1,T1 = XYZ2AET(*self.GB.get_fd_tdixyz(template=s1, oversample=oversample))
        A2,E2,T2 = XYZ2AET(*self.GB.get_fd_tdixyz(template=s2, oversample=oversample))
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
        
    def compute_scaled_error(self, s1, s2, oversample=2, A1=None, E1=None, returnAE=False):
        """
        Computes the overlap using Stefan's method, which includes a penalty for differences.

        Parameters
        ----------
        s1 : dict
            First signal parameters.
        s2 : dict
            Second signal parameters.
        oversample : int, optional
            Oversampling factor (default is 2).
        A1, E1 : FrequencySeries, optional
            Precomputed frequency series for the first signal.
        returnAE : bool, optional
            Whether to return A and E series (default is False).

        Returns
        -------
        float
            Computed overlap using Stefan's method.
        """    
        if A1 is None:
            A1,E1,T1 = XYZ2AET(*self.GB.get_fd_tdixyz(template=s1, oversample=oversample))
        A2,E2,T2 = XYZ2AET(*self.GB.get_fd_tdixyz(template=s2, oversample=oversample))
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
            AAi = A1.values[bd:ed]*np.conj(A2.values[bm:em]) 
            EEi = E1.values[bd:ed]*np.conj(E2.values[bm:em])
            olap = n1 + n2 - 2*np.sum(np.real(AAi) + np.real(EEi))/SA
            olap = np.abs(olap)/np.sqrt(n1*n2)
        if returnAE:
            return olap, A1, E1, A2, E2
        return olap
                
    def make_match(self, thresh=0.1, oversample=2):
        """
        Matches injections to submissions based on overlap thresholds.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for matching (default is 0.1).
        oversample : int, optional
            Oversampling factor (default is 2).

        Returns
        -------
        dict
            Mapping of injection indices to matched submission indices and overlaps.
        """

        add_field = ["snr"]
        match = {}
        deltaf = 1e-5
        if has_raw_waveforms(self.GB):
            return self._make_match_raw(thresh, oversample, deltaf)
        for i_s in tqdm(range(len(self.inj_cat))):
            s = self.inj_cat[i_s]
            pGB1 = self.filter_template_keys(dict(zip(s.dtype.names, s)))
            match[i_s] = []
            f0 = s["Frequency"]
            selec = (self.sub_cat["Frequency"]>f0-deltaf)
            selec &= (self.sub_cat["Frequency"]<f0+deltaf)
            A1,E1,T1 = XYZ2AET(*self.GB.get_fd_tdixyz(template=pGB1, oversample=oversample))
            for s1 in self.sub_cat[selec]:
                if hasattr(s1, "dtype"):
                    pGB2 = dict(zip(s1.dtype.names, s1))
                else:
                    pGB2 = s1
                pGB2 = self.filter_template_keys(pGB2)
                #pGB2 = dict(zip(s1.dtype.names, s1))
                olap = self.compute_overlap(pGB1, pGB2, A1=A1, E1=E1, oversample=oversample)
                if olap>thresh:
                    match[i_s].append((s1["index"], olap))
        return match

    def _make_match_raw(self, thresh, oversample, deltaf):
        """``make_match`` with plain arrays; each submitted waveform is computed once."""
        names = self.sub_cat.dtype.names
        submitted = WaveformCache(lambda k: raw_waveform(
            self.GB, self.filter_template_keys(dict(zip(names, self.sub_cat[k]))), oversample))
        f_inj, f_sub = np.asarray(self.inj_cat["Frequency"]), np.asarray(self.sub_cat["Frequency"])
        match = {i_s: [] for i_s in range(len(self.inj_cat))}
        # In order of frequency, neighbours share their candidates.
        for i_s in tqdm(np.argsort(f_inj, kind="stable").tolist()):
            selec = np.flatnonzero((f_sub > f_inj[i_s] - deltaf) & (f_sub < f_inj[i_s] + deltaf))
            if not len(selec):
                continue
            s = self.inj_cat[i_s]
            signal, SA = self.reference_signal(self.filter_template_keys(dict(zip(s.dtype.names, s))), oversample)
            for k in selec.tolist():
                olap = self.overlap_signals(signal, submitted[k], SA)
                if olap > thresh:
                    match[i_s].append((self.sub_cat[k]["index"], olap))
        return match

    def make_match_stefan(self, thresh=0.1, oversample=2):
        """
        Matches injections to submissions using Stefan's overlap method.
    
        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for matching (default is 0.1).
        oversample : int, optional
            Oversampling factor (default is 2).
    
        Returns
        -------
        dict
            Mapping of injection indices to matched submission indices and overlaps.
        """
        add_field = ["snr"]
        match = {}
        deltaf = 1e-5
        for i_s in tqdm(range(len(self.inj_cat))):
            s = self.inj_cat[i_s]
            pGB1 = self.filter_template_keys(dict(zip(s.dtype.names, s)))
            match[i_s] = []
            f0 = s["Frequency"]
            selec = (self.sub_cat["Frequency"] > f0 - deltaf)
            selec &= (self.sub_cat["Frequency"] < f0 + deltaf)
            A1, E1, T1 = XYZ2AET(*self.GB.get_fd_tdixyz(template=pGB1, oversample=oversample))
            for s1 in self.sub_cat[selec]:
                if hasattr(s1, "dtype"):
                    
                    pGB2 = dict(zip(s1.dtype.names, s1))
                else:
                    pGB2 = s1
                pGB2 = self.filter_template_keys(pGB2)
                olap = self.compute_scaled_error(pGB1, pGB2, A1=A1, E1=E1, oversample=oversample)
                if olap > thresh:
                    match[i_s].append((s1["index"], olap))
        return match

    def get_AE(self, s, oversample=2):
        """
        Retrieves A and E series for a given signal.

        Parameters
        ----------
        s : dict
            Signal parameters.
        oversample : int, optional
            Oversampling factor (default is 2).

        Returns
        -------
        tuple
            A and E frequency series.
        """

        if hasattr(s, "dtype"):
            pGB = self.filter_template_keys(dict(zip(s.dtype.names, s)))
        else:
            pGB = self.filter_template_keys(s)
        if hasattr(self, "get_tdi_repr"):
            X, Y, Z = self.get_tdi_repr(pGB)
        else:
            X, Y, Z = self.GB.get_fd_tdixyz(template=pGB, oversample=oversample)
        A,E,T = XYZ2AET(X, Y, Z)
        A.attrs = X.attrs
        return A, E

    
    def compute_snr(self, s, oversample=2):
        """
        Computes the signal-to-noise ratio (SNR) for a given signal.

        Parameters
        ----------
        s : dict
            Signal parameters.
        oversample : int, optional
            Oversampling factor (default is 2).

        Returns
        -------
        float
            Computed SNR value.
        """    
        pGB = self.filter_template_keys(dict(zip(s.dtype.names, s)))
        #dict(zip(s.dtype.names, s))
        
        X,Y,Z = self.GB.get_fd_tdixyz(template=pGB, oversample=oversample)
        A,E,T = XYZ2AET(X, Y, Z)
        A.attrs = X.attrs
        noise = {"A":FrequencySeries(self.noise(X.f), fs=X.f)}
        snr = compute_tdi_snr(dict({"A":A,"E":E,"T":T}), noise, AET=True, ignore_T=True)
        snr = np.sqrt(snr['A2']+snr['E2'])
        return snr

    def compute_snr(self, s, oversample=2):
        """
        Computes the signal-to-noise ratio (SNR) for a given submission source.
        If the source already contains a 'snr' or 'SNR' field, it is returned directly
        with a message.
    
        Parameters
        ----------
        s : np.record
            Submission entry.
        oversample : int, optional
            Oversampling factor.
    
        Returns
        -------
        float
            SNR value, either stored or computed.
        """
        if hasattr(s, "dtype"):
            if "snr" in s.dtype.names:
                return s["snr"]
            if "SNR" in s.dtype.names:
                return s["SNR"]
    
        pGB = self.filter_template_keys(dict(zip(s.dtype.names, s)))
        X, Y, Z = self.GB.get_fd_tdixyz(template=pGB, oversample=oversample)
        A, E, T = XYZ2AET(X, Y, Z)
        A.attrs = X.attrs
        noise = {"A": FrequencySeries(self.noise(X.f), fs=X.f)}
        snr = compute_tdi_snr({"A": A, "E": E, "T": T}, noise, AET=True, ignore_T=True)
        return np.sqrt(snr["A2"] + snr["E2"])
    
    def add_submission_snr(self):
        """
        Computes and adds SNR values to the submission catalog.

        Returns
        -------
        None
        """    
        snrl = np.zeros((len(self.sub_cat)))
        for  i in tqdm(range(len(self.sub_cat))):
            snrl[i] = self.compute_snr(self.sub_cat[i])
        if "snr" in self.sub_cat.dtype.names:
            self.sub_cat = recf.drop_fields(self.sub_cat, "snr")
        self.sub_cat = recf.append_fields(self.sub_cat, ["snr"], [snrl], usemask=False)

    def get_multimatch(self, thresh=0.9):
        """
        Identifies injections matched to multiple submissions.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining matches (default is 0.9).

        Returns
        -------
        np.ndarray
            Indices of injections matched to multiple submissions.
        """    
        multim_inj = [k for k,v in self.match.items() if len(v)>1]
        multim_inj = [k for k in multim_inj
                      if (np.array(self.match[k])[:,1]>thresh).sum()>1]

        discard = np.zeros((len(multim_inj))).astype(bool)
        for k, inj in enumerate(multim_inj):
            f0 = self.inj_cat["Frequency"][inj]
            neighbours = np.where((self.inj_cat["Frequency"]>f0-1e-5) & (self.inj_cat["Frequency"]<f0+1e-5))[0]
            neighbours = list(neighbours)
            neighbours.remove(inj)
            neighbours_match = [j[0] for i in neighbours
                                for j in self.match[i] if j[1]>thresh]

            detections = np.array(self.match[inj])[:,1]>thresh
            detections = np.array(self.match[inj])[detections, 0]
            for n in detections:
                if n in neighbours_match:
                    discard[k] = True
        multim_inj = np.array(multim_inj)[~discard]
        return multim_inj

    
    def get_lowmatch(self, thresh=0.9):
        """
        Identifies low matches between submissions and injections.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining low matches (default is 0.9).

        Returns
        -------
        dict
            Mapping of submission indices to low-matched injections.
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

        Returns
        -------
        np.recarray
            Subset of the submission catalog corresponding to spurious detections.
        """    
        all_match = list(set([m[0] for k,v in self.match.items()
                              for m in v]))
        false = [i for i in self.sub_cat["index"] if i not in all_match]
        false = np.array(false).astype(int)
        return self.sub_cat[false]

    def get_partial_detection(self, thresh=0.9, injection=True):
        """
        Identifies partial detections based on overlap thresholds.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining partial matches (default is 0.9).
        injection : bool, optional
            Whether to identify partial matches for injections (default is True).

        Returns
        -------
        np.recarray
            Subset of the catalog corresponding to partial detections.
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
        Computes the maximum overlap for each injection.

        Returns
        -------
        list
            List of maximum overlaps for each injection.
        """    
        max_olap = [np.array(v)[:,1].max() if len(v)>0 else 0 for k,v in self.match.items()]
        return max_olap
        
    def get_max_overlap_stefan(self):
        """
        Computes the maximum overlap using Stefan's method for each injection.

        Returns
        -------
        list
            List of maximum overlaps for each injection using Stefan's method.
        """    
        max_olap = [np.array(v)[:,1].max() if len(v)>0 else 0 for k,v in self.match.items()]
        return max_olap 
               
    def get_true_detection(self, thresh=0.9, injection=True):
        """
        Identifies true detections based on overlap thresholds.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining true matches (default is 0.9).
        injection : bool, optional
            Whether to identify true matches for injections (default is True).

        Returns
        -------
        np.recarray
            Subset of the catalog corresponding to true detections.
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
        Retrieves the best match for each injection based on overlap.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining the best match (default is 0.9).
        return_index : bool, optional
            If True, returns the indices of matched injections (default is False).

        Returns
        -------
        tuple
            Subset of submissions and injections corresponding to the best matches.
            If `return_index` is True, also returns the indices of matched injections.
        """
        all_match = [np.array(v)[np.argmax(np.array(v)[:,1]),0]
                     for k,v in self.match.items()
                     if len(v)>0 and np.array(v)[:,1].max()>thresh]
        all_match = np.array(all_match).astype(int)
        all_ref = [k for k,v in self.match.items()
                   if len(v)>0 and np.array(v)[:,1].max()>thresh]
        sub, inj = self.sub_cat[all_match], self.inj_cat[all_ref]
        if return_index:
            return sub, inj, all_ref
        return sub, inj
    
    def get_single_detection(self, thresh=0.9):
        """
        Identifies single detections for injections.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining single detections (default is 0.9).

        Returns
        -------
        tuple
            Subset of injections and submissions corresponding to single detections.
        """    
        sub, inj = self._get_best_match(thresh=thresh)
        inj, idx = np.unique(inj, return_index=True)
        sub = sub[idx]
        sub, idx = np.unique(sub, return_index=True)
        inj = inj[idx]
        return inj, sub
    
    def get_missing(self, thresh=0.1, Index=False):
        """
        Identifies missing detections based on overlap thresholds.

        Parameters
        ----------
        thresh : float, optional
            Overlap threshold for determining missing detections (default is 0.1).

        Returns
        -------
        np.recarray
            Subset of the injection catalog corresponding to missing detections.
        """
        missing = [k for k,v in self.match.items()
                   if len(v)==0 or np.array(v)[:,1].max()<thresh]
        valid_missing = [k for k in missing if k < len(self.inj_cat)]     
        if Index:
            return self.inj_cat[missing], valid_missing 
        else:
            return self.inj_cat[missing]                    
                       
    def save_workspace(self):
        """
        Saves the current workspace (noise model, catalogs, and matches).

        Returns
        -------
        None
        """    
        d = dict({"noise":self.noise, "inj_cat":self.inj_cat, "sub_cat":self.sub_cat})
        if hasattr(self, 'match'):
                 d["match"] = self.match
        fn = os.path.join(self.teamdir, f"match_noise-{self.noise_name}.pkl")
        pickle.dump(d, open(fn, "wb"))

    def load_from_workspace(self):
        """
        Loads a saved workspace if available.

        Returns
        -------
        None
        """
        fn = os.path.join(self.teamdir, f"match_noise-{self.noise_name}.pkl")
        if os.path.exists(fn):
            d = pickle.load(open(fn, "rb"))
            self.match = d["match"]
            self.sub_cat = d["sub_cat"]
            self.inj_cat = d["inj_cat"]
        else:
            match = self.make_match()
            self.match = match
            if "snr" not in self.sub_cat.dtype.names:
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

    gb = GBEval('erebor', WORKDIR, version = 'new', submitted_noise=True)
    #print('sub_cat:', gb.sub_cat)
    #print('tech_cat:', gb.tech_cat)
    
    f, P = gb.load_noise(submitted_noise=True)
    print(f,P)
    #gb.load_from_workspace()
    #pdf = gb.get_pdf(i_inj=None, i_sub=1, full_chain=True)
    #print(pdf['Frequency'])    
      
           
