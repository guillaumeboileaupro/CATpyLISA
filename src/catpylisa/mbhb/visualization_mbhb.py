import os
import yaml
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Ellipse
import pandas as pd
import h5py
import warnings
from astropy.constants import G, c, M_sun
from numpy import pi
import lisaconstants as constants
import ldc.io.hdf5 as hdfio
from scipy.signal import get_window
from .mbhbeval import MBHBEval
from ldc.common.series import TimeSeries, FrequencySeries, TDI
from ldc.common.tools import compute_tdi_snr, window
from astropy.constants import G, c, M_sun
from tqdm import tqdm
from scipy.stats import gaussian_kde
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import seaborn as sns
from matplotlib.collections import PolyCollection

warnings.filterwarnings("ignore", category=UserWarning, module="matplotlib.mathtext")
mpl.rcParams.update({'font.size': 16})
mpl.rcParams["axes.grid"] = True
mpl.rcParams["figure.figsize"] = (12, 7)


from ..config import legacy_config_file
CONFIG_FILE = str(legacy_config_file())  # same file as before the src/ move: <project root>/config.yaml
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

ColorSub = {"APC": "b",
            "USA": "r",
            "ETH": "g",
            "AEI": "Tab:orange",
            "GEE": "purple",
            "apc-l2it":"b",
            "msfc-montana":"r",
            "eth":"g",
            "erebor":"Tab:orange",
            "Gee-moo": "purple"}


class VisualizationMBHB:
    """
    A class to handle visualization and data manipulation for MBHB datasets.

    Attributes:
        workdir (str): Working directory for data files.
        src_apc_data (str): Path to APC data source.
        sangria_file (str): Path to the Sangria data file.
    Initializes the VisualizationMBHB class.

    Parameters
    ----------
    workdir : str
        Working directory path.
    src_apc_data : str
        Path to the APC data sources.
    sangria_file : str
        Path to the Sangria data file.
    """
    def __init__(self, workdir, src_apc_data, sangria_file, figures_src, close, version = None):
        """
        Initializes the VisualizationMBHB class.

        Parameters
        ----------
        workdir : str
            Path to the working directory where data is stored.
        src_apc_data : str
            Path to the directory containing APC data.
        sangria_file : str
            Path to the Sangria dataset file.
        figures_src : str, optional
            Custom path to store generated figures (default: `Figures/` inside `workdir`).

        Attributes
        ----------
        workdir : str
            Working directory for data files.
        src_apc_data : str
            Path to APC data sources.
        sangria_file : str
            Path to the Sangria data file.
        figures_dir : str
            Directory where figures will be saved.
        Tobs : float
            Observation time in seconds, equivalent to one year.
        Gpc : float
            Conversion factor for meters to Gigaparsecs.
        c : float
            Speed of light in meters per second.
        G : float
            Gravitational constant in m³/kg/s².
        Msun : float
            Solar mass in kilograms.
        pc : float
            Parsec in meters.
        L : float
            Arm length of LISA in meters.
        """
        self.version = version
        self.close = close
        self.c = c.value
        self.G = G.value
        self.Msun = M_sun.value
        self.pc = 3.086e16
        self.Gpc = 1e9 * self.pc
        self.figures_dir = figures_src
        os.makedirs(self.figures_dir, exist_ok=True)
        self.pc = 3.086e16
        self.L = 2.5e9
        self.Tobs = 365.25 * 24 * 3600
        self.workdir = workdir
        self.src_apc_data = src_apc_data
        self.sangria_file = sangria_file
        self.keys = {"APC": ['Mass1', 'Mass2', 'ProjectedSpin1', 'ProjectedSpin2', 'CoalescenceTime', 'Distance', 'Inclination', 'EclipticLatitude', 'EclipticLongitude', 'Polarization', 'PhaseAtCoalescence'],
                     "USA": ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'Barycenter Merge Time', 'Luminosity Distance', 'cos inclination', 'Ecliptic Latitude', 'Ecliptic Longitude', 'Polarization', 'Merger Phase'],
                     "AEI": ['m1', 'm2', 'a1', 'a2', 't_ref', 'dL', 'inclination', 'beta', 'lambda', 'psi', 'phi_ref'],
                     "GEE": ['mass_1', 'mass_2', 'spin_1', 'spin_2', 'coalescence_time', 'luminosity_distance', 'cos_inclination', 'ecliptic_latitude', 'ecliptic_longitude', 'polarization', 'merger_phase']}
        self._load_datasets()
        self._load_sangria_data()

    def _load_datasets(self):
        """
        Loads datasets for different teams.

        Initializes MBHB evaluation objects and assigns their submission catalogs
        to respective attributes for further processing.
        """
        if self.version in ['old']:
            self.mbhb_apc = MBHBEval('apc-l2it', self.workdir + self.src_apc_data, submitted_noise=True, version='old')
            self.mbhb_apc.load_from_workspace()
            self.Data_APC = pd.read_csv(os.path.join(self.workdir, 'DATA_error_from_posterior', 'APC_MBHB_old.csv'))
        elif self.version in ['new', None]:
            self.mbhb_apc = MBHBEval('apc-l2it', self.workdir, submitted_noise=True, version=self.version)
            self.mbhb_apc.load_from_workspace()
            self.Data_APC = pd.read_csv(os.path.join(self.workdir, 'DATA_error_from_posterior', 'APC_MBHB.csv'))
            self.mbhb_apc.convert_injcat_to_old_columns()
            self.mbhb_apc.standardize_units_and_columns()

    
        self.mbhb_usa = MBHBEval('msfc-montana', self.workdir, submitted_noise=True)
        self.mbhb_usa.load_from_workspace()
        self.Data_USA = pd.read_csv(os.path.join(self.workdir, 'DATA_error_from_posterior', 'USA_MBHB.csv'))
        
        self.mbhb_aei = MBHBEval('erebor', self.workdir, submitted_noise=True)
        self.mbhb_aei.load_from_workspace()
        self.Data_AEI = pd.read_csv(os.path.join(self.workdir, 'DATA_error_from_posterior', 'AEI_MBHB.csv'))

        self.mbhb_gee = MBHBEval('Gee-moo', self.workdir, submitted_noise=True)
        self.mbhb_gee.load_from_workspace()
        self.Data_GEE = pd.read_csv(os.path.join(self.workdir, 'DATA_error_from_posterior', 'GEE_MBHB.csv'))
        
        
        
    def get_mbhb_sub(self, team):
        """
        Returns the sub_cat DataFrame for a given team.

        Parameters
        ----------
        team : str
            The team identifier (e.g., "APC", "USA", "AEI", "GEE", "apc-l2it", "msfc-montana", "erebor", "Gee-moo").

        Returns
        -------
        DataFrame
            The sub_cat DataFrame corresponding to the team.
        """
        Mbhb = {"APC": self.mbhb_apc,
                "USA": self.mbhb_usa,
                "AEI": self.mbhb_aei,
                "GEE": self.mbhb_gee,
                "apc-l2it": self.mbhb_apc,
                "msfc-montana": self.mbhb_usa,
                "erebor": self.mbhb_aei,
                "Gee-moo": self.mbhb_gee}

        if team in Mbhb:
            return Mbhb[team]
        else:
            raise ValueError(f"Team '{team}' is not recognized.")

    def get_Keys(self, team):
        """
        Returns the sub_cat DataFrame for a given team.

        Parameters
        ----------
        team : str
            The team identifier (e.g., "APC", "USA", "AEI", "GEE", "apc-l2it", "msfc-montana", "erebor", "Gee-moo").

        Returns
        -------
        DataFrame
            The sub_cat DataFrame corresponding to the team.
        """
        Keys = {"APC": {"Sub" : ['Mass1', 'Mass2', 'ProjectedSpin1', 'ProjectedSpin2', 'CoalescenceTime', 'Distance', 'Inclination', 'EclipticLatitude', 'EclipticLongitude', 'Polarization', 'PhaseAtCoalescence'],
                        "Post": ['# Mass1', 'Mass2', 'ProjectedSpin1', 'ProjectedSpin2', 'CoalescenceTime', 'Distance', 'Inclination', 'EclipticLatitude', 'EclipticLongitude', 'Polarization', 'PhaseAtCoalescence'],
                        "Inj" : ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime', 'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude', 'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence']},
                "USA": {"Sub" : ['Mass 1', 'Mass 2', 'Spin 1', 'Spin 2', 'Barycenter Merge Time', 'Luminosity Distance', 'cos inclination','Ecliptic Latitude', 'Ecliptic Longitude', 'Polarization', 'Merger Phase'],
                        "Post": ['Mass 1', 'Mass 2', 'Spin 1', 'Spin 2', 'Barycenter Merge Time', 'Luminosity Distance', 'cos inclination','Ecliptic Latitude', 'Ecliptic Longitude', 'Polarization', 'Merger Phase'], 
                        "Inj" : ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime', 'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude', 'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence']},
                "AEI": {"Sub" : ['m1', 'm2', 'a1', 'a2', 't_ref', 'dL', 'inclination','beta', 'lambda', 'psi', 'phi_ref'],
                        "Post": ['m1', 'm2', 'a1', 'a2', 't_ref', 'dL', 'inclination','beta', 'lambda', 'psi', 'phi_ref'],
                        "Inj" : ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime', 'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude', 'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence']},       
                "GEE": {"Sub" : ['mass_1', 'mass_2', 'projected_spin_1', 'projected_spin_2', 'coalescence_time', 'distance', 'inclination', 'ecliptic_latitude', 'ecliptic_longitude', 'polarization', 'phase_at_coalescence'],
                        "Post": ['mass_1', 'mass_2', 'projected_spin_1', 'projected_spin_2','coalescence_time', 'distance', 'inclination', 'ecliptic_latitude', 'ecliptic_longitude', 'polarization','phase_at_coalescence'],
                        "Inj" : ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime', 'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude', 'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence']}} 
        if team in Keys:
            return Keys[team]
        else:
            raise ValueError(f"Team '{team}' is not recognized.")

    def get_conversion(self, team):
        """
        Returns the sub_cat DataFrame for a given team.

        Parameters
        ----------
        team : str
            The team identifier (e.g., "APC", "USA", "AEI", "GEE", "apc-l2it", "msfc-montana", "erebor", "Gee-moo").

        Returns
        -------
        DataFrame
            The sub_cat DataFrame corresponding to the team.
        """
        Mbhb = {"APC": [1, 1, 1, 1, 1, 1e-3, 1, 1, 1, 1, 1, 1],
                "USA": [1, 1, 1, 1, 1/self.Tobs, 1e-3, 1, 1, 1, 1, 1, 1],
                "AEI": [1, 1, 1, 1, 1/self.Tobs, 1 / (3.086e16 * 1e9), 1, 1, 1, 1, 1, 1],
                "GEE": [1, 1, 1, 1, 1/self.Tobs, 1, 1, 1, 1, 1, 1, 1,],
                "INJ": [1, 1, 1, 1, 1/self.Tobs, 1e-3, 1, 1, 1, 1, 1]}

        if team in Mbhb:
            return Mbhb[team]
        else:
            raise ValueError(f"Team '{team}' is not recognized.")        



    def get_conversion_post(self, team):
        """
        Returns the sub_cat DataFrame for a given team.

        Parameters
        ----------
        team : str
            The team identifier (e.g., "APC", "USA", "AEI", "GEE", "apc-l2it", "msfc-montana", "erebor", "Gee-moo").

        Returns
        -------
        DataFrame
            The sub_cat DataFrame corresponding to the team.
        """
        Mbhb = {"APC": [1, 1, 1, 1, 1/self.Tobs, 1e-3, 1, 1, 1, 1, 1, 1],
                "USA": [1, 1, 1, 1, 1/self.Tobs, 1, 1, 1, 1, 1, 1, 1],
                "AEI": [1, 1, 1, 1, 1/self.Tobs, 1 / (3.086e16 * 1e9), 1, 1, 1, 1, 1, 1],
                "GEE": [1, 1, 1, 1, 1/self.Tobs, 1, 1, 1, 1, 1, 1, 1,]}

        if team in Mbhb:
            return Mbhb[team]
        else:
            raise ValueError(f"Team '{team}' is not recognized.")        

    def _load_sangria_data(self):
        """
        Loads Sangria data and prepares related datasets.

        Reads TDI (Time-Delay Interferometry) data and MBHB injection catalogs.
        """
        self.sangria_fn = self.sangria_file
        self.tdi_ts = TDI.load(self.sangria_fn, name="obs/tdi")
        self.dt = self.tdi_ts["X"].attrs["dt"]
        self.tdi_fs = TDI(dict([(k, self.tdi_ts[k].ts.fft(win=window)) for k in ["X", "Y", "Z"]]))
        self.mbhb, self.units = hdfio.load_array(self.sangria_fn, name="sky/mbhb/cat")
       
    def apply_conversions(self, data_cat, keys, conversions):
        """
        Applique les conversions aux colonnes spécifiques de data_cat.

        Paramètres
        ----------
        data_cat : DataFrame
            Le DataFrame contenant les données à convertir.
        keys : dict
            Dictionnaire contenant les noms des colonnes de data_cat.
        conversions : list
            Liste des facteurs de conversion correspondant aux colonnes.

        Retour
        ------
        DataFrame
            Les données avec les conversions appliquées.
        """
        for i, column in enumerate(keys['data_cat']):
            if column in data_cat.columns:
                data_cat[column] *= conversions[i]
        return data_cat

    def get_data(self, team):
        """
        Retrieves and processes data for a specific team.

        Parameters
        ----------
        team : str
            The team identifier ("APC", "USA", "AEI", or "GEE").

        Returns
        -------
        tuple
            Processed data including sorted catalogs, indices, and derived values.
        """
        if team == "APC":
            
            inj_cat = self.mbhb_apc.inj_cat
            sub_cat = self.mbhb_apc.sub_cat
            data_cat = self.Data_APC
            if self.version == 'old':
                keys = {"inj": ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime', 'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude', 'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence'],
                        "post": ['# Mass1', 'Mass2', 'ProjectedSpin1', 'ProjectedSpin2', 'CoalescenceTime', 'Distance', 'Inclination', 'EclipticLatitude', 'EclipticLongitude', 'Polarization', 'PhaseAtCoalescence'],
                        "data_cat": ['Deltat', 'dist', 'beta', 'lambda', 'inc', 'm1', 'm2', 'phi', 'psi', 'chi1', 'chi2', 'SNR']}
            elif self.version in ['new', None]:
                keys = {"inj": ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime', 'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude', 'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence'],
                        "post": ['Mass1', 'Mass2', 'ProjectedSpin1', 'ProjectedSpin2', 'CoalescenceTime', 'Distance', 'Inclination', 'EclipticLatitude', 'EclipticLongitude', 'Polarization', 'PhaseAtCoalescence'],
                        "data_cat": ['Deltat', 'dist', 'beta', 'lambda', 'inc', 'm1', 'm2', 'phi', 'psi', 'chi1', 'chi2', 'SNR']}
                if 'CoalescenceTime' not in sub_cat.columns and 'Deltat' in sub_cat.columns:
                    if 'CoalescenceTime' in keys['inj']:
                        index_inj = keys['inj'].index('CoalescenceTime')
                        keys['inj'][index_inj] = 'Deltat'
                    if 'CoalescenceTime' in keys['post']:
                        index_post = keys['post'].index('CoalescenceTime')
                        keys['post'][index_post] = 'Deltat'
                                

            
            #keys = {"inj": ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime', 'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude', 'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence'],
                    #"post": ['# Mass1', 'Mass2', 'ProjectedSpin1', 'ProjectedSpin2', 'CoalescenceTime', 'Distance', 'Inclination', 'EclipticLatitude', 'EclipticLongitude', 'Polarization', 'PhaseAtCoalescence'],
                    
                    #"data_cat": ['Deltat', 'dist', 'beta', 'lambda', 'inc', 'm1', 'm2', 'phi', 'psi', 'chi1', 'chi2', 'SNR']}
            conversions = [1, 1, 1, 1, 1, 1e-3, 1, 1, 1, 1, 1, 1]
            if self.version == 'old': 
                conversions_data_cat = {'Deltat': 1/self.Tobs,
                                        'dist': 1e-3, 
                                        'beta': 1, 
                                        'lambda': 1, 
                                        'inc': 1, 
                                        'm1': 1, 
                                        'm2': 1, 
                                        'phi': 1, 
                                        'psi': 1, 
                                        'chi1': 1, 
                                        'chi2': 1, 
                                        'SNR': 1}
            elif self.version in ['new', None]: 
                conversions_data_cat = {'Deltat': 1/self.Tobs,
                                        'dist': 1, 
                                        'beta': 1, 
                                        'lambda': 1, 
                                        'inc': 1, 
                                        'm1': 1, 
                                        'm2': 1, 
                                        'phi': 1, 
                                        'psi': 1, 
                                        'chi1': 1, 
                                        'chi2': 1, 
                                        'SNR': 1}                
            sort_key = 'Deltat'
            #sort_key = 'CoalescenceTime'

        elif team == "USA":
            inj_cat = self.mbhb_usa.inj_cat
            sub_cat = self.mbhb_usa.sub_cat
            data_cat = self.Data_USA
            keys = {"inj": ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime', 'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude', 'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence'],
                    "post": ['Mass 1', 'Mass 2', 'Spin 1', 'Spin 2', 'Barycenter Merge Time', 'Luminosity Distance', 'cos inclination', 'Ecliptic Latitude', 'Ecliptic Longitude', 'Polarization', 'Merger Phase'],
                    "data_cat": ['Deltat', 'dist', 'beta', 'lambda', 'inc', 'm1', 'm2', 'phi', 'psi', 'chi1', 'chi2', 'SNR']}
            conversions = [1, 1, 1, 1, 1, 1e-3, 1, 1, 1, 1, 1, 1]
            conversions_data_cat = {'Deltat': 1/self.Tobs,
                        'dist': 1e-6, 
                        'beta': 1, 
                        'lambda': 1, 
                        'inc': 1, 
                        'm1': 1, 
                        'm2': 1, 
                        'phi': 1, 
                        'psi': 1, 
                        'chi1': 1, 
                        'chi2': 1, 
                        'SNR': 1}
            sort_key = 'Deltat'#sort_key = 'Barycenter Merge Time'

        elif team == "AEI":
            inj_cat = self.mbhb_aei.inj_cat
            sub_cat = self.mbhb_aei.sub_cat
            data_cat = self.Data_AEI
            keys = {"inj": ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime', 'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude', 'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence'],
                    "post": ['m1', 'm2', 'a1', 'a2', 't_ref', 'dL', 'inclination', 'beta', 'lambda', 'psi', 'phi_ref'],
                    "data_cat": ['Deltat', 'dist', 'beta', 'lambda', 'inc', 'm1', 'm2', 'phi', 'psi', 'chi1', 'chi2', 'SNR']}
            conversions = [1, 1, 1, 1, 1, 1 / (3.086e16 * 1e9), 1, 1, 1, 1, 1, 1]
            conversions_data_cat = {'Deltat': 1/self.Tobs,
                        'dist': 1,#e-3, 
                        'beta': 1, 
                        'lambda': 1, 
                        'inc': 1, 
                        'm1': 1, 
                        'm2': 1, 
                        'phi': 1, 
                        'psi': 1, 
                        'chi1': 1, 
                        'chi2': 1, 
                        'SNR': 1}
            sort_key = 'Deltat'#sort_key = 't_ref'

        elif team == "GEE":
            inj_cat = self.mbhb_gee.inj_cat
            sub_cat = self.mbhb_gee.sub_cat
            data_cat = self.Data_GEE
            keys = {"inj": ['Mass1', 'Mass2', 'Spin1', 'Spin2', 'CoalescenceTime', 'Distance', 'InitialAzimuthalAngleL', 'EclipticLatitude', 'EclipticLongitude', 'InitialPolarAngleL', 'PhaseAtCoalescence'],
                    "post": ['mass_1', 'mass_2', 'spin_1', 'spin_2', 'coalescence_time', 'luminosity_distance', 'cos_inclination', 'ecliptic_latitude', 'ecliptic_longitude', 'polarization', 'merger_phase'],
                    "data_cat": ['Deltat', 'dist', 'beta', 'lambda', 'inc', 'm1', 'm2', 'phi', 'psi', 'chi1', 'chi2', 'SNR']}
            conversions = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
            conversions_data_cat = {'Deltat': 1/self.Tobs,
                        'dist': 1, 
                        'beta': 1, 
                        'lambda': 1, 
                        'inc': 1, 
                        'm1': 1, 
                        'm2': 1, 
                        'phi': 1, 
                        'psi': 1, 
                        'chi1': 1, 
                        'chi2': 1, 
                        'SNR': 1}
            sort_key = 'Deltat'#sort_key = 'coalescence_time'

        else:
            raise ValueError(f"Team {team} is not recognized.")

            
        for key, factor in conversions_data_cat.items():
            if key in data_cat.columns:
                data_cat[key] *= factor
            if f"Error_{key}" in data_cat.columns:
                data_cat[f"Error_{key}"] *= factor
        if isinstance(sub_cat, np.recarray):
            sub_cat = pd.DataFrame(sub_cat) 
        if isinstance(inj_cat, np.recarray):
            inj_cat = pd.DataFrame(inj_cat)            
        if sort_key in sub_cat.columns:
            sorted_inj = inj_cat.sort_values(by=sort_key).reset_index(drop=True) if sort_key in inj_cat.columns else inj_cat
            sorted_cat = sub_cat.sort_values(by=sort_key).reset_index(drop=True)
            sorted_data = data_cat.sort_values(by=sort_key).reset_index(drop=True)
            sorted_indices = sub_cat.sort_values(by=sort_key).index.tolist()
        else:
            sorted_inj, sorted_cat, sorted_data, sorted_indices = inj_cat, sub_cat, data_cat, list(range(len(sub_cat)))

        sorted_inj = sorted_inj.reindex(sorted_indices).reset_index(drop=True)
        sorted_cat = sorted_cat.reindex(sorted_indices).reset_index(drop=True)
        sorted_data = sorted_data.reindex(sorted_indices).reset_index(drop=True)

        new_indices = [sorted_indices.index(i) for i in range(min(15, len(sorted_indices))) if i in sorted_indices]
        new_index = list(range(len(sorted_indices)))

        Mc = ((sorted_data['m1'] * sorted_data['m2'])**(3/5)) / ((sorted_data['m1'] + sorted_data['m2'])**(1/5))

        dMcdm1 = Mc / sorted_data['m1'] * (2 * sorted_data['m1'] + 3 * sorted_data['m2']) / (5 * (sorted_data['m1'] + sorted_data['m2']))
        dMcdm2 = Mc / sorted_data['m2'] * (3 * sorted_data['m1'] + 2 * sorted_data['m2']) / (5 * (sorted_data['m1'] + sorted_data['m2']))

        Std_Mc = ((dMcdm1 * sorted_data['Error_m1'])**2 + (dMcdm2 * sorted_data['Error_m2'])**2)**0.5

        derived_values = {"Xi1": sorted_data['chi1'],
                          "Std_Xi1": sorted_data['Error_chi1'],
                          "Xi2": sorted_data['chi2'],
                          "Std_Xi2": sorted_data['Error_chi2'],
                          "Mc": Mc,
                          "Std_Mc": Std_Mc,
                          "Mass1": sorted_data['m1'],
                          "Std_Mass1": sorted_data['Error_m1'],
                          "Mass2": sorted_data['m2'],
                          "Std_Mass2": sorted_data['Error_m2'],
                          "CoalescenceTime": sorted_data['Deltat'],
                          "Std_CoalescenceTime": sorted_data['Error_Deltat'],
                          "Distance": sorted_data['dist'],
                          "Std_Distance": sorted_data['Error_dist'],
                          "Inclination": sorted_data['inc'],
                          "Std_Inclination": sorted_data['Error_inc'],
                          "EclipticLatitude": sorted_data['beta'],
                          "Std_EclipticLatitude": sorted_data['Error_beta'],
                          "EclipticLongitude": sorted_data['lambda'],
                          "Std_EclipticLongitude": sorted_data['Error_lambda'],
                          "Polarization": sorted_data['psi'],
                          "Std_Polarization": sorted_data['Error_psi'],
                          "PhaseAtCoalescence": sorted_data['phi'],
                          "Std_PhaseAtCoalescence": sorted_data['Error_phi']}
        return sorted_inj, sorted_cat, sorted_data, conversions, new_indices, new_index, keys, derived_values
    
    
    def plot_chirp_mass_team(self, derived_values, team):
        """
        Generates Chirp Mass plots for a specific team.

        Parameters
        ----------
        derived_values : dict
            Dictionary containing derived values including chirp mass, distance, and coalescence time.
        team : str
            Team identifier.

        Saves
        -----
        - Distance_vs_ChirpMass_<team>.png in figures_dir
        - Time_Merge_vs_ChirpMass_<team>.png in figures_dir
        """
        color = ColorSub[team]
        Mc = derived_values["Mc"]
        Distance = derived_values["Distance"]
        CoalescenceTime = derived_values["CoalescenceTime"]
        dMc = derived_values["Std_Mc"]
        dDistance = derived_values["Std_Distance"]
        dCoalescenceTime = derived_values["Std_CoalescenceTime"]
        inj_Mc = ((self.mbhb_apc.inj_cat["Mass1"] * self.mbhb_apc.inj_cat["Mass2"]) ** (3/5)) / (self.mbhb_apc.inj_cat["Mass1"] + self.mbhb_apc.inj_cat["Mass2"]) ** (1/5)
        inj_Distance = self.mbhb_apc.inj_cat['Distance']
        inj_CoalescenceTime = self.mbhb_apc.inj_cat["CoalescenceTime"]
        
        fig = plt.figure(figsize=(15, 10))
        plt.scatter(inj_Distance/1e3, inj_Mc / 1e6, marker='x', color='k', label=f'Injection Nb: {len(inj_Mc)}')

        plt.scatter(Distance, Mc / 1e6, marker='x', color=color, label=f"{team} Nb: {len(Mc)}")
        plt.errorbar(Distance, Mc / 1e6, xerr=dDistance, yerr=dMc / 1e6, color=color, fmt='.')
        plt.grid(True, which="both", ls="-")
        plt.xlabel("Distance [Gpc]")
        plt.ylabel(r"Chirp Mass ${\cal M}_c$ [$1\times 10^6 M_{\odot}$]")
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir, team, f"Distance_vs_ChirpMass_{team}.png"))
        plt.savefig(os.path.join(self.figures_dir, team, f"Distance_vs_ChirpMass_{team}.pdf"))
        if self.close: plt.close()

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(inj_CoalescenceTime / self.Tobs, inj_Mc / 1e6, marker='x', color='k', label=f'Injection Nb: {len(inj_Mc)}')
        plt.scatter(CoalescenceTime, Mc / 1e6, marker='x', color=color, label=f"{team} Nb: {len(Mc)}")
        plt.errorbar(CoalescenceTime, Mc / 1e6, xerr=dCoalescenceTime, yerr=dMc / 1e6, color=color, fmt='.')       
        plt.grid(True, which="both", ls="-")
        plt.xlabel("Coalescence Time [Year]")
        plt.ylabel(r"Chirp Mass ${\cal M}_c$ [$1\times 10^6 M_{\odot}$]")
        plt.legend()
        
        plt.savefig(os.path.join(self.figures_dir, team, f"Time_Merge_vs_ChirpMass_{team}.png"))
        plt.savefig(os.path.join(self.figures_dir, team, f"Time_Merge_vs_ChirpMass_{team}.pdf"))
        if self.close: plt.close()

    def plot_chirp_mass_global(self, data_dict, teams):
        """
        Generates comparative Chirp Mass plots across multiple teams.

        Parameters
        ----------
        data_dict : dict
            Dictionary containing derived values for each team.
        teams : list
            List of team identifiers.

        Saves
        -----
        - Distance_vs_ChirpMass_Global.png in figures_dir
        - Time_Merge_vs_ChirpMass_Global.png in figures_dir
        """
        fig=plt.figure(figsize=(15,10))
        for team in teams:
            color=ColorSub[team]
            Mc=data_dict[team]["derived"]["Mc"]
            Distance=data_dict[team]["derived"]["Distance"]
            dMc=data_dict[team]["derived"]["Std_Mc"]
            dDistance=data_dict[team]["derived"]["Std_Distance"]
            plt.scatter(Distance,Mc/1e6,marker='x',color=color,label=f"{team} Nb: {len(Mc)}")
            plt.errorbar(Distance,Mc/1e6,xerr=dDistance,yerr=dMc/1e6,color=color,fmt='.')
        inj_Mc=((self.mbhb_apc.inj_cat["Mass1"]*self.mbhb_apc.inj_cat["Mass2"])**(3/5))/((self.mbhb_apc.inj_cat["Mass1"]+self.mbhb_apc.inj_cat["Mass2"])**(1/5))
        inj_Distance=self.mbhb_apc.inj_cat['Distance']/1e3
        plt.scatter(inj_Distance,inj_Mc/1e6,marker='x',color='k',label=f'Injection Nb: {len(inj_Mc)}')
        plt.grid(True,which="both",ls="-")
        plt.xlabel("Distance [Gpc]")
        plt.ylabel(r"Chirp Mass ${\cal M}_c$ [$1\times 10^6 M_{\odot}$]")
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir,"Distance_vs_ChirpMass_Global.png"))
        plt.savefig(os.path.join(self.figures_dir,"Distance_vs_ChirpMass_Global.pdf"))
        if self.close: plt.close()

        fig=plt.figure(figsize=(15,10))
        for team in teams:
            color=ColorSub[team]
            Mc=data_dict[team]["derived"]["Mc"]
            CoalescenceTime=data_dict[team]["derived"]["CoalescenceTime"]
            dMc=data_dict[team]["derived"]["Std_Mc"]
            dCoalescenceTime=data_dict[team]["derived"]["Std_CoalescenceTime"]
            plt.scatter(CoalescenceTime,Mc/1e6,marker='x',color=color,label=f"{team} Nb: {len(Mc)}")
            plt.errorbar(CoalescenceTime,Mc/1e6,xerr=dCoalescenceTime,yerr=dMc/1e6,color=color,fmt='.')
        inj_CoalescenceTime=self.mbhb_apc.inj_cat["CoalescenceTime"]/self.Tobs
        plt.scatter(inj_CoalescenceTime,inj_Mc/1e6,marker='x',color='k',label=f'Injection Nb: {len(inj_Mc)}')
        plt.grid(True,which="both",ls="-")
        plt.xlabel("Coalescence Time [Year]")
        plt.ylabel(r"Chirp Mass ${\cal M}_c$ [$1\times 10^6 M_{\odot}$]")
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir,"Time_Merge_vs_ChirpMass_Global.png"))
        plt.savefig(os.path.join(self.figures_dir,"Time_Merge_vs_ChirpMass_Global.pdf"))
        if self.close: plt.close()


    def plot_mass_correlation_team(self, derived_values, team):
        """
        Generates a scatter plot of Mass1 vs Mass2 for a specific team.

        Parameters
        ----------
        derived_values : dict
            Dictionary containing derived values including Mass1, Mass2, and their standard deviations.
        team : str
            Team identifier.

        Saves
        -----
        - M1_M2_<team>.png in figures_dir
        """
        color = ColorSub[team]
        Mass = np.linspace(0.5e6, 6.5e6, 1000)
        fig = plt.figure(figsize=(15, 10))
        plt.plot(Mass, Mass, c='k', label=r'$M_1=M_2$')
        plt.scatter(derived_values["Mass1"], derived_values["Mass2"], marker='x', color=color, label=f"{team} Nb: {len(derived_values['Mass1'])}")
        plt.errorbar(derived_values["Mass1"], derived_values["Mass2"], xerr=derived_values["Std_Mass1"], yerr=derived_values["Std_Mass2"], fmt='.', color=color)
        inj_Mass1 = self.mbhb_apc.inj_cat['Mass1']
        inj_Mass2 = self.mbhb_apc.inj_cat['Mass2']
        plt.scatter(inj_Mass1, inj_Mass2, marker='x', color='k', label=f'Injection Nb: {len(inj_Mass1)}')
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$M_1[M_{\odot}]$')
        plt.ylabel(r'$M_2[M_{\odot}]$')
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir, team, f"M1_M2_{team}.png"))
        plt.savefig(os.path.join(self.figures_dir, team, f"M1_M2_{team}.pdf"))
        if self.close: plt.close()


    def plot_mass_correlation_global(self, data_dict, teams):
        """
        Generates a comparative scatter plot of Mass1 vs Mass2 for all teams.

        Parameters
        ----------
        data_dict : dict
            Dictionary containing derived values for each team.
        teams : list
            List of team identifiers.

        Saves
        -----
        - M1_M2_Global.png in figures_dir
        """
        Mass = np.linspace(0.5e6, 6.5e6, 1000)
        fig = plt.figure(figsize=(15, 10))

        plt.plot(Mass, Mass, c='k', label=r'$M_1=M_2$')

        for i, team in enumerate(teams):
            color = ColorSub[team]
            derived_values = data_dict[team]["derived"]
            plt.scatter(derived_values["Mass1"], derived_values["Mass2"], marker='x', color=color, label=f"{team} Nb: {len(derived_values['Mass1'])}")
            plt.errorbar(derived_values["Mass1"], derived_values["Mass2"], xerr=derived_values["Std_Mass1"], yerr=derived_values["Std_Mass2"], fmt='.', color=color)
        inj_Mass1 = self.mbhb_apc.inj_cat['Mass1']
        inj_Mass2 = self.mbhb_apc.inj_cat['Mass2']
        plt.scatter(inj_Mass1, inj_Mass2, marker='x', color='k', label=f'Injection Nb: {len(inj_Mass1)}')
        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel(r'$M_1[M_{\odot}]$')
        plt.ylabel(r'$M_2[M_{\odot}]$')
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir, "M1_M2_Global.png"))
        plt.savefig(os.path.join(self.figures_dir, "M1_M2_Global.pdf"))
        if self.close: plt.close()
        
    def plot_sky_position_team(self, derived_values, team):
        """
        Generates a sky position scatter plot for a specific team, including injected data.

        Parameters
        ----------
        derived_values : dict
            Derived values computed from the dataset.
        team : str
            Team identifier.

        Saves
        -----
        - sky_position_<team>.png in figures_dir
        """
        color=ColorSub[team]
        ecliptic_lat=derived_values['EclipticLatitude']*180/pi
        ecliptic_lon=(derived_values['EclipticLongitude']*180/pi+180)%360-180
        decliptic_lat=derived_values['Std_EclipticLatitude']*180/pi
        decliptic_lon=(derived_values['Std_EclipticLongitude']*180/pi+180)%360-180
        inj_ecliptic_lat=self.mbhb_apc.inj_cat['EclipticLatitude']*180/pi
        inj_ecliptic_lon=(self.mbhb_apc.inj_cat['EclipticLongitude']*180/pi+180)%360-180
        fig=plt.figure(figsize=(15,8))
        plt.scatter(ecliptic_lon,ecliptic_lat,marker='x',color=color,label=f"{team} Nb: {len(ecliptic_lat)}")
        plt.errorbar(ecliptic_lon,ecliptic_lat,xerr=decliptic_lon,yerr=decliptic_lat,fmt='.',color=color)
        plt.scatter(inj_ecliptic_lon,inj_ecliptic_lat,marker='x',color='k',label=f'Injection Nb: {len(inj_ecliptic_lat)}')
        plt.grid(True,which="both",ls="-")
        plt.xlabel(r'Ecliptic Longitude $\lambda$ in $\degree$')
        plt.ylabel(r'Ecliptic Latitude $\beta$ in $\degree$')
        plt.xlim((180,-180))
        plt.ylim((-90,90))
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir,team,f"sky_position_{team}.png"))
        plt.savefig(os.path.join(self.figures_dir,team,f"sky_position_{team}.pdf"))
        if self.close: plt.close()        

    def plot_sky_position_global(self, data_dict, teams):
        """
        Generates a comparative sky position scatter plot for all teams, including injected data.

        Parameters
        ----------
        data_dict : dict
            Dictionary containing derived values for each team.
        teams : list
            List of team identifiers.

        Saves
        -----
        - sky_position_global.png in figures_dir
        """
        fig=plt.figure(figsize=(15,8))
        for team in teams:
            color=ColorSub[team]
            ecliptic_lat=data_dict[team]["derived"]['EclipticLatitude']*180/pi
            ecliptic_lon=(data_dict[team]["derived"]['EclipticLongitude']*180/pi+180)%360-180
            decliptic_lat=data_dict[team]["derived"]['Std_EclipticLatitude']*180/pi
            decliptic_lon=(data_dict[team]["derived"]['Std_EclipticLongitude']*180/pi+180)%360-180
            plt.scatter(ecliptic_lon,ecliptic_lat,marker='x',color=color,label=f"{team} Nb: {len(ecliptic_lat)}")
            plt.errorbar(ecliptic_lon,ecliptic_lat,xerr=decliptic_lon,yerr=decliptic_lat,fmt='.',color=color)

        inj_ecliptic_lat=self.mbhb_apc.inj_cat['EclipticLatitude']*180/pi
        inj_ecliptic_lon=(self.mbhb_apc.inj_cat['EclipticLongitude']*180/pi+180)%360-180
        plt.scatter(inj_ecliptic_lon,inj_ecliptic_lat,marker='x',color='k',label=f'Injection Nb: {len(inj_ecliptic_lat)}')
        plt.grid(True,which="both",ls="-")
        plt.xlabel(r'Ecliptic Longitude $\lambda$ in $\degree$')
        plt.ylabel(r'Ecliptic Latitude $\beta$ in $\degree$')
        plt.xlim((180,-180))
        plt.ylim((-90,90))
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir,"sky_position_global.png"))
        plt.savefig(os.path.join(self.figures_dir,"sky_position_global.pdf"))
        if self.close: plt.close()

    def plot_sky_position_ellipse_team(self, derived_values, team):
        """
        Generates a sky position scatter plot for a specific team, including uncertainty ellipses.

        Parameters
        ----------
        derived_values : dict
            Derived values computed from the dataset.
        team : str
            Team identifier.

        Saves
        -----
        - sky_position_ellipse_<team>.png in figures_dir
        """
        color=ColorSub[team]
        ecliptic_lat=derived_values['EclipticLatitude']
        ecliptic_lon=derived_values['EclipticLongitude']
        std_ecliptic_lat=derived_values['Std_EclipticLatitude']
        std_ecliptic_lon=derived_values['Std_EclipticLongitude']
        inj_ecliptic_lat=self.mbhb_apc.inj_cat['EclipticLatitude']
        inj_ecliptic_lon=self.mbhb_apc.inj_cat['EclipticLongitude']
        fig,ax=plt.subplots(figsize=(15,8))
        plt.scatter(inj_ecliptic_lon,inj_ecliptic_lat,marker='x',color='k',label=f'Injection Nb: {len(inj_ecliptic_lat)}')
        for i in range(len(ecliptic_lon)):
            ellipse=Ellipse((ecliptic_lon[i],ecliptic_lat[i]),width=2*std_ecliptic_lon[i],height=2*std_ecliptic_lat[i],edgecolor=color,facecolor=color,alpha=0.1)
            ax.add_patch(ellipse)
        ellipse.set_label(f"{team} Nb: {len(ecliptic_lon)}")
        plt.grid(True,which="both",ls="-")
        plt.xlabel(r'Ecliptic Longitude $\lambda$ in rad')
        plt.ylabel(r'Ecliptic Latitude $\beta$ in rad')
        plt.xlim((0,2*pi))
        plt.ylim((-pi/2,pi/2))
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir,team,f"sky_position_ellipse_{team}.png"))
        plt.savefig(os.path.join(self.figures_dir,team,f"sky_position_ellipse_{team}.pdf"))
        if self.close: plt.close()

    def plot_sky_position_ellipse_global(self, data_dict, teams):
        """
        Generates a comparative sky position scatter plot for all teams, including uncertainty ellipses.

        Parameters
        ----------
        data_dict : dict
            Dictionary containing derived values for each team.
        teams : list
            List of team identifiers.

        Saves
        -----
        - sky_position_ellipse_global.png in figures_dir
        """
        fig,ax=plt.subplots(figsize=(15,8))
        for team in teams:
            color=ColorSub[team]
            ecliptic_lat=data_dict[team]["derived"]['EclipticLatitude']
            ecliptic_lon=data_dict[team]["derived"]['EclipticLongitude']
            std_ecliptic_lat=data_dict[team]["derived"]['Std_EclipticLatitude']
            std_ecliptic_lon=data_dict[team]["derived"]['Std_EclipticLongitude']
            for i in range(len(ecliptic_lon)):
                ellipse=Ellipse((ecliptic_lon[i],ecliptic_lat[i]),width=2*std_ecliptic_lon[i],height=2*std_ecliptic_lat[i],edgecolor=color,facecolor=color,alpha=0.1)
                ax.add_patch(ellipse)
            ellipse.set_label(f"{team} Nb: {len(ecliptic_lon)}")
        inj_ecliptic_lat=self.mbhb_apc.inj_cat['EclipticLatitude']
        inj_ecliptic_lon=self.mbhb_apc.inj_cat['EclipticLongitude']
        plt.scatter(inj_ecliptic_lon,inj_ecliptic_lat,marker='x',color='k',label=f'Injection Nb: {len(inj_ecliptic_lat)}')
        plt.grid(True,which="both",ls="-")
        plt.xlabel(r'Ecliptic Longitude $\lambda$ in rad')
        plt.ylabel(r'Ecliptic Latitude $\beta$ in rad')
        plt.xlim((0,2*pi))
        plt.ylim((-pi/2,pi/2))
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir,"sky_position_ellipse_global.png"))
        plt.savefig(os.path.join(self.figures_dir,"sky_position_ellipse_global.pdf"))
        if self.close: plt.close()

    def plot_spin_projection_team(self, derived_values, team):
        """
        Generates a scatter plot of projected spins (Xi1 vs Xi2) for a specific team, including injected data.

        Parameters
        ----------
        derived_values : dict
            Dictionary containing derived values including projected spin values.
        team : str
            Team identifier.

        Saves
        -----
        - spin_projection_<team>.png in figures_dir
        """
        color = ColorSub[team]

        Xi1 = derived_values["Xi1"]
        Xi2 = derived_values["Xi2"]
        dXi1 = abs(derived_values["Std_Xi1"])
        dXi2 = abs(derived_values["Std_Xi2"])

        inj_Xi1 = self.mbhb_apc.inj_cat['Spin1'] * np.cos(self.mbhb_apc.inj_cat['PolarAngleOfSpin1'])
        inj_Xi2 = self.mbhb_apc.inj_cat['Spin2'] * np.cos(self.mbhb_apc.inj_cat['PolarAngleOfSpin2'])# * np.cos(self.mbhb_apc.inj_cat['InitialPolarAngleL'])

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(Xi1, Xi2, marker='x', color=color, label=f"{team} Nb: {len(Xi1)}")
        plt.errorbar(Xi1, Xi2, xerr=dXi1, yerr=dXi2, fmt='.', color=color)
        plt.scatter(inj_Xi1, inj_Xi2, marker='x', color='k', label=f'Injection Nb: {len(inj_Xi1)}')

        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$\chi_1$')
        plt.ylabel(r'$\chi_2$')
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir, team, f"spin_projection_{team}.png"))
        plt.savefig(os.path.join(self.figures_dir, team, f"spin_projection_{team}.pdf"))
        if self.close: plt.close()


    def plot_spin_projection_global(self, data_dict, teams):
        """
        Generates a comparative scatter plot of projected spins (Xi1 vs Xi2) for all teams, including injected data.

        Parameters
        ----------
        data_dict : dict
            Dictionary containing derived values for each team.
        teams : list
            List of team identifiers.

        Saves
        -----
        - spin_projection_global.png in figures_dir
        """    
        inj_Xi1 = self.mbhb_apc.inj_cat['Spin1']# * np.cos(self.mbhb_apc.inj_cat['InitialPolarAngleL'])
        inj_Xi2 = self.mbhb_apc.inj_cat['Spin2']# * np.cos(self.mbhb_apc.inj_cat['InitialPolarAngleL'])
        fig = plt.figure(figsize=(15, 10))

        for team in teams:
            color = ColorSub[team]
            Xi1 = data_dict[team]["derived"]["Xi1"]
            Xi2 = data_dict[team]["derived"]["Xi2"]
            dXi1 = data_dict[team]["derived"]["Std_Xi1"]
            dXi2 = data_dict[team]["derived"]["Std_Xi2"]
            
            plt.scatter(Xi1, Xi2, marker='x', color=color, label=f"{team} Nb: {len(Xi1)}")
            plt.errorbar(Xi1, Xi2, xerr=dXi1, yerr=dXi2, fmt='.', color=color)
            plt.scatter(inj_Xi1, inj_Xi2, marker='x', color='k', label=f'Injection Nb: {len(inj_Xi1)}')


        plt.scatter(inj_Xi1, inj_Xi2, marker='x', color='k', label=f'Injection Nb: {len(inj_Xi1)}')

        plt.grid(True, which="both", ls="-")
        plt.xlabel(r'$\chi_1$')
        plt.ylabel(r'$\chi_2$')
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir, "spin_projection_global.png"))
        if self.close: plt.close()

    def plot_inclination_vs_coalescence_team(self, derived_values, team):
        """
        Generates a scatter plot of inclination vs coalescence time for a specific team, including injected data.

        Parameters
        ----------
        derived_values : dict
            Dictionary containing derived values including inclination and coalescence time.
        team : str
            Team identifier.

        Saves
        -----
        - inclination_vs_coalescence_<team>.png in figures_dir
        """
        color = ColorSub[team]

        coalescence_time = derived_values["CoalescenceTime"]
        dcoalescence_time = derived_values["Std_CoalescenceTime"]
        inclination = derived_values["Inclination"]
        dinclination = derived_values["Std_Inclination"]

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(coalescence_time, inclination, marker='x', color=color, label=f"{team} Nb: {len(coalescence_time)}")
        plt.errorbar(coalescence_time, inclination, xerr=dcoalescence_time, yerr=dinclination, fmt='.', color=color)
        plt.grid(True, which="both", ls="-")
        plt.xlabel("Coalescence Time [Year]")
        plt.ylabel("Inclination [rad]")
        plt.ylim((0, pi))
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir, team, f"inclination_vs_coalescence_{team}.png"))
        plt.savefig(os.path.join(self.figures_dir, team, f"inclination_vs_coalescence_{team}.pdf"))
        if self.close: plt.close()

    def plot_inclination_vs_coalescence_global(self, data_dict, teams):
        """
        Generates a comparative scatter plot of inclination vs coalescence time for all teams, including injected data.

        Parameters
        ----------
        data_dict : dict
            Dictionary containing derived values for each team.
        teams : list
            List of team identifiers.

        Saves
        -----
        - inclination_vs_coalescence_global.png in figures_dir
        """
        fig = plt.figure(figsize=(15, 10))

        for team in teams:
            color = ColorSub[team]
            coalescence_time = data_dict[team]["derived"]["CoalescenceTime"]
            dcoalescence_time = data_dict[team]["derived"]["Std_CoalescenceTime"]
            inclination = data_dict[team]["derived"]["Inclination"]
            dinclination = data_dict[team]["derived"]["Std_Inclination"]
            
            plt.scatter(coalescence_time, inclination, marker='x', color=color, label=f"{team} Nb: {len(coalescence_time)}")
            plt.errorbar(coalescence_time, inclination, xerr=dcoalescence_time, yerr=dinclination, fmt='.', color=color)

        plt.grid(True, which="both", ls="-")
        plt.xlabel("Coalescence Time [Year]")
        plt.ylabel("Inclination [rad]")
        plt.ylim((0, pi))
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir, "inclination_vs_coalescence_global.png"))
        if self.close: plt.close()

    def plot_polarization_vs_coalescence_team(self, derived_values, team):
        """
        Generates a scatter plot of polarization vs coalescence time for a specific team, including injected data.

        Parameters
        ----------
        derived_values : dict
            Dictionary containing derived values including polarization and coalescence time.
        team : str
            Team identifier.

        Saves
        -----
        - polarization_vs_coalescence_<team>.png in figures_dir
        """
        color = ColorSub[team]

        coalescence_time = derived_values["CoalescenceTime"]
        dcoalescence_time = derived_values["Std_CoalescenceTime"]
        polarization = derived_values["Polarization"]
        dpolarization = derived_values["Std_Polarization"]

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(coalescence_time, polarization, marker='x', color=color, label=f"{team} Nb: {len(coalescence_time)}")
        plt.errorbar(coalescence_time, polarization, xerr=dcoalescence_time, yerr=dpolarization, fmt='.', color=color)


        plt.grid(True, which="both", ls="-")
        plt.xlabel("Coalescence Time [Year]")
        plt.ylabel("Polarization [rad]")
        plt.ylim((0, pi))
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir, team, f"polarization_vs_coalescence_{team}.png"))
        plt.savefig(os.path.join(self.figures_dir, team, f"polarization_vs_coalescence_{team}.pdf"))
        if self.close: plt.close()

    def plot_polarization_vs_coalescence_global(self, data_dict, teams):
        """
        Generates a comparative scatter plot of polarization vs coalescence time for all teams, including injected data.

        Parameters
        ----------
        data_dict : dict
            Dictionary containing derived values for each team.
        teams : list
            List of team identifiers.

        Saves
        -----
        - polarization_vs_coalescence_global.png in figures_dir
        """
        fig = plt.figure(figsize=(15, 10))

        for team in teams:
            color = ColorSub[team]
            coalescence_time = data_dict[team]["derived"]["CoalescenceTime"]
            dcoalescence_time = data_dict[team]["derived"]["Std_CoalescenceTime"]
            polarization = data_dict[team]["derived"]["Polarization"]
            dpolarization = data_dict[team]["derived"]["Std_Polarization"]

            plt.scatter(coalescence_time, polarization, marker='x', color=color, label=f"{team} Nb: {len(coalescence_time)}")
            plt.errorbar(coalescence_time, polarization, xerr=dcoalescence_time, yerr=dpolarization, fmt='.', color=color)

        plt.grid(True, which="both", ls="-")
        plt.xlabel("Coalescence Time [Year]")
        plt.ylabel("Polarization [rad]")
        plt.ylim((0, pi))
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir, "polarization_vs_coalescence_global.png"))
        plt.savefig(os.path.join(self.figures_dir, "polarization_vs_coalescence_global.pdf"))
        if self.close: plt.close()

    def plot_phase_vs_coalescence_team(self, derived_values, team):
        """
        Generates a scatter plot of phase at coalescence vs coalescence time for a specific team, including injected data.

        Parameters
        ----------
        derived_values : dict
            Dictionary containing derived values including phase at coalescence and coalescence time.
        team : str
            Team identifier.

        Saves
        -----
        - phase_vs_coalescence_<team>.png in figures_dir
        """
        color = ColorSub[team]

        coalescence_time = derived_values["CoalescenceTime"] 
        dcoalescence_time = derived_values["Std_CoalescenceTime"]
        phase = derived_values["PhaseAtCoalescence"]
        dphase = derived_values["Std_PhaseAtCoalescence"]

        inj_coalescence_time = self.mbhb_apc.inj_cat['CoalescenceTime'] / self.Tobs
        inj_phase = self.mbhb_apc.inj_cat['PhaseAtCoalescence']

        fig = plt.figure(figsize=(15, 10))
        plt.scatter(coalescence_time, phase, marker='x', color=color, label=f"{team} Nb: {len(coalescence_time)}")
        plt.errorbar(coalescence_time, phase, xerr=dcoalescence_time, yerr=dphase, fmt='.', color=color)
        plt.scatter(inj_coalescence_time, inj_phase, marker='x', color='k', label=f'Injection Nb: {len(inj_coalescence_time)}')

        plt.grid(True, which="both", ls="-")
        plt.xlabel("Coalescence Time [Year]")
        plt.ylabel("Phase at Coalescence [rad]")
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir, team, f"phase_vs_coalescence_{team}.png"))
        plt.savefig(os.path.join(self.figures_dir, team, f"phase_vs_coalescence_{team}.pdf"))
        if self.close: plt.close()

    def plot_phase_vs_coalescence_global(self, data_dict, teams):
        """
        Generates a comparative scatter plot of phase at coalescence vs coalescence time for all teams, including injected data.

        Parameters
        ----------
        data_dict : dict
            Dictionary containing derived values for each team.
        teams : list
            List of team identifiers.

        Saves
        -----
        - phase_vs_coalescence_global.png in figures_dir
        """
        fig = plt.figure(figsize=(15, 10))

        for team in teams:
            color = ColorSub[team]
            coalescence_time = data_dict[team]["derived"]["CoalescenceTime"]
            dcoalescence_time = data_dict[team]["derived"]["Std_CoalescenceTime"]
            phase = data_dict[team]["derived"]["PhaseAtCoalescence"]
            dphase = data_dict[team]["derived"]["Std_PhaseAtCoalescence"]

            plt.scatter(coalescence_time, phase, marker='x', color=color, label=f"{team} Nb: {len(coalescence_time)}")
            plt.errorbar(coalescence_time, phase, xerr=dcoalescence_time, yerr=dphase, fmt='.', color=color)
        inj_coalescence_time = self.mbhb_apc.inj_cat['CoalescenceTime'] / self.Tobs
        inj_phase = self.mbhb_apc.inj_cat['PhaseAtCoalescence']
        plt.scatter(inj_coalescence_time, inj_phase, marker='x', color='k', label=f'Injection Nb: {len(inj_coalescence_time)}')

        plt.grid(True, which="both", ls="-")
        plt.xlabel("Coalescence Time [Year]")
        plt.ylabel("Phase at Coalescence [rad]")
        plt.legend()
        plt.savefig(os.path.join(self.figures_dir, "phase_vs_coalescence_global.png"))
        plt.savefig(os.path.join(self.figures_dir, "phase_vs_coalescence_global.pdf"))
        if self.close: plt.close()

    def get_pdf(self, team, i_sub):
        """
        Retrieves the posterior PDF data for a specific team and MBHB index.

        Parameters
        ----------
        team : str
            Team identifier.
        i_sub : int
            Index of the MBHB.

        Returns
        -------
        dict
            Posterior PDF values for each parameter.
        """
        if team == "APC":
            return self.mbhb_apc.get_pdf(i_sub)
        elif team == "USA":
            return self.mbhb_usa.get_pdf(i_sub)
        elif team == "AEI":
            return self.mbhb_aei.get_pdf(i_sub)
        elif team == "GEE":
            return self.mbhb_gee.get_pdf(i_sub)
        else:
            raise ValueError(f"Team {team} is not recognized.")
            
    def plot_cross_submissions_team(self, teams):
        """
        Generates posterior and trace plots for all parameters across submissions.

        Parameters
        ----------
        teams : list
            List of team identifiers (e.g., ["APC", "USA", "AEI", "GEE"]).

        Saves
        -----
        - Posterior plots in the /Post/ directory for each team.
        - Trace plots in the /Trace/ directory for each team.
        """
        for team in teams:
                
            mbhb = self.get_mbhb_sub(team)
            sub_cat = mbhb.sub_cat
            inj_cat = mbhb.inj_cat
           
            Keys = self.get_Keys(team)
            Keys_Sub, Keys_Post, Keys_Inj = Keys['Sub'], Keys['Post'], Keys['Inj']
            
            indices_sorted_sub = sorted(range(len(sub_cat)), key=lambda x: sub_cat[Keys_Sub[4]].iloc[x])
            indices_sorted_inj = sorted(range(len(inj_cat)), key=lambda x: inj_cat[Keys_Inj[4]].iloc[x])

            
            print('Sub:', [sub_cat[Keys_Sub[4]].iloc[idx] for idx in indices_sorted_sub])
            print('Inj:', [inj_cat[Keys_Inj[4]].iloc[idx] for idx in indices_sorted_inj])
            print('Post:', [np.mean(self.get_pdf(team, i_sub=idx)[Keys_Post[4]]) for idx in indices_sorted_sub])

            conversions = self.get_conversion(team)
            conversions_inj = self.get_conversion('INJ')
            conversions_post = self.get_conversion_post(team)

            color = ColorSub[team]
            post_path = os.path.join(self.figures_dir, team, 'Post')
            trace_path = os.path.join(self.figures_dir, team, 'Trace')
            os.makedirs(post_path, exist_ok=True)
            os.makedirs(trace_path, exist_ok=True)
                
            for i in tqdm(range(len(indices_sorted_sub)), desc=f"Processing {team}", unit="entry"):
                index_sub = indices_sorted_sub[i]
                index_inj = indices_sorted_inj[i]
                
                fig, axs = plt.subplots(4, 3, figsize=(40, 30))
                plt.suptitle(f'MBHB nb : {i} | {team} | Posterior', fontsize=40)
                for j in range(len(Keys_Post)):
                    row, col = j // 3, j % 3
                    ax = axs[row, col]
                    pdf1 = self.get_pdf(team, i_sub=index_sub)[Keys_Post[j]]*conversions_post[j]
                    inj = inj_cat[Keys_Inj[j]].iloc[index_inj]* conversions_inj[j]
                    cat = sub_cat[Keys_Sub[j]].iloc[index_sub]* conversions[j]
                    if team == 'AEI':
                        mean = sub_cat[f'Med_{Keys_Post[j]}'].iloc[index_sub]* conversions[j]
                        std = sub_cat[f'err_{Keys_Post[j]}'].iloc[index_sub]* conversions[j]
                    else:
                        mean = sub_cat[f'Mean_{Keys_Post[j]}'].iloc[index_sub]* conversions[j]
                        std = sub_cat[f'Std_{Keys_Post[j]}'].iloc[index_sub]* conversions[j]                        

                    ax.hist(pdf1, color=color, histtype='stepfilled', alpha=0.3, density=True, bins=50, ec=color, label=f"{team}: Nb {i}")
                    ax.axvline(mean, color=color, linestyle='--', linewidth=4)
                    ax.axvline(inj, color='k', linestyle='--', linewidth=4)
                    ax.axvline(cat, color='brown', linestyle='--', linewidth=4)
                    ax.axvline(mean + std, color=color, linestyle='-', linewidth=4)
                    ax.axvline(mean - std, color=color, linestyle='-', linewidth=4)
                    ax.axvline(mean + 2 * std, color=color, linestyle=':', linewidth=4)
                    ax.axvline(mean - 2 * std, color=color, linestyle=':', linewidth=4)
                    ax.axvline(mean + 3 * std, color=color, linestyle='-.', linewidth=4)
                    ax.axvline(mean - 3 * std, color=color, linestyle='-.', linewidth=4)
                    ax.axvline(mean + 5 * std, color=color, linestyle='-', linewidth=4)
                    ax.axvline(mean - 5 * std, color=color, linestyle='-', linewidth=4)

                    ax.legend()
                    ax.set_title(f'Parameter: {Keys_Sub[j]}')
                    ax.set_xlabel(Keys_Sub[j], fontsize=20)
                    ax.grid(True, which="both", ls="-")

                axs[3, 2].axis('tight')
                axs[3, 2].axis('off')
                plt.tight_layout()
                plt.savefig(os.path.join(post_path, f"mbhb_{i}.png"))
                plt.savefig(os.path.join(post_path, f"mbhb_{i}.pdf"))
                if self.close: plt.close()


                fig, axs = plt.subplots(4, 3, figsize=(40, 30))
                plt.suptitle(f'MBHB nb : {i} | {team} | Trace', fontsize=40)

                for j, column_name in enumerate(Keys_Sub):
                    row, col = j // 3, j % 3
                    ax = axs[row, col]

                    trace_data = self.get_pdf(team, i_sub=index_sub)[Keys_Post[j]]* conversions_post[j]
                    inj = inj_cat[Keys_Inj[j]].iloc[index_inj]* conversions_inj[j]
                    cat = sub_cat[Keys_Sub[j]].iloc[index_sub]* conversions[j]
                    if team == 'AEI':
                        mean = sub_cat[f'Med_{Keys_Post[j]}'].iloc[index_sub]* conversions[j]
                        std = sub_cat[f'err_{Keys_Post[j]}'].iloc[index_sub]* conversions[j]
                    else:
                        mean = sub_cat[f'Mean_{Keys_Post[j]}'].iloc[index_sub]* conversions[j]
                        std = sub_cat[f'Std_{Keys_Post[j]}'].iloc[index_sub]* conversions[j]     


                    ax.plot(trace_data, color=color, alpha=0.3, label=f"{team} Trace Nb: {i}")
                    ax.axhline(mean, color=color, linestyle='--', linewidth=4)
                    ax.axhline(inj, color='k', linestyle='--', linewidth=4)
                    ax.axhline(cat, color='brown', linestyle='--', linewidth=4)
                    ax.axhline(mean + std, color=color, linestyle='-', linewidth=4)
                    ax.axhline(mean - std, color=color, linestyle='-', linewidth=4)
                    ax.axhline(mean + 2 * std, color=color, linestyle=':', linewidth=4)
                    ax.axhline(mean - 2 * std, color=color, linestyle=':', linewidth=4)
                    ax.axhline(mean + 3 * std, color=color, linestyle='-.', linewidth=4)
                    ax.axhline(mean - 3 * std, color=color, linestyle='-.', linewidth=4)
                    ax.axhline(mean + 5 * std, color=color, linestyle='-', linewidth=4)
                    ax.axhline(mean - 5 * std, color=color, linestyle='-', linewidth=4)

                    ax.legend()
                    ax.set_title(f'Parameter: {column_name}')
                    ax.set_xlabel(column_name, fontsize=20)
                    ax.grid(True, which="both", ls="-")

                axs[3, 2].axis('tight')
                axs[3, 2].axis('off')
                plt.tight_layout()
                plt.savefig(os.path.join(trace_path, f"mbhb_{i}.png"))
                plt.savefig(os.path.join(trace_path, f"mbhb_{i}.pdf"))
                if self.close: plt.close()


    def plot_global_cross_submissions(self, teams):
        """
        Generates one plot per MBHB with all submissions superimposed.

        Parameters
        ----------
        teams : list
            List of team identifiers (e.g., ["APC", "USA", "AEI", "GEE"]).

        Saves
        -----
        - One posterior plot per MBHB in the /Global/Post/ directory.
        - One trace plot per MBHB in the /Global/Trace/ directory.
        """
        global_post_path = os.path.join(self.figures_dir, 'Global', 'Post')
        global_trace_path = os.path.join(self.figures_dir, 'Global', 'Trace')
        os.makedirs(global_post_path, exist_ok=True)
        os.makedirs(global_trace_path, exist_ok=True)

        teams_data = {}

        for team in teams:
            mbhb = self.get_mbhb_sub(team)
            sub_cat = mbhb.sub_cat.sort_values(by=self.get_Keys(team)['Sub'][4]).reset_index(drop=True)
            inj_cat = mbhb.inj_cat.sort_values(by=self.get_Keys(team)['Inj'][4]).reset_index(drop=True)

            Keys = self.get_Keys(team)
            Keys_Sub, Keys_Post, Keys_Inj = Keys['Sub'], Keys['Post'], Keys['Inj']

            conversions = self.get_conversion(team)
            conversions_inj = self.get_conversion('INJ')
            conversions_post = self.get_conversion_post(team)

            teams_data[team] = {
                "sub_cat": sub_cat,
                "inj_cat": inj_cat,
                "Keys_Sub": Keys_Sub,
                "Keys_Post": Keys_Post,
                "Keys_Inj": Keys_Inj,
                "conversions": conversions,
                "conversions_inj": conversions_inj,
                "conversions_post": conversions_post,
                "color": ColorSub[team]
            }

        for i in tqdm(range(len(teams_data[teams[0]]["sub_cat"])), desc="Processing MBHBs", unit="entry"):
            fig_post, axs_post = plt.subplots(4, 3, figsize=(40, 30))
            fig_trace, axs_trace = plt.subplots(4, 3, figsize=(40, 30))
            plt.suptitle(f'Global MBHB nb : {i}', fontsize=40)

            for team in teams:
                color = teams_data[team]["color"]
                data = teams_data[team]

                pdf_data = self.get_pdf(team, i_sub=i)
                available_columns = list(pdf_data.keys())

                for j, column_name in enumerate(data["Keys_Post"]):
                    row, col = j // 3, j % 3
                    ax_post = axs_post[row, col]
                    ax_trace = axs_trace[row, col]

                    if column_name not in available_columns:
                        continue  

                    pdf1 = pdf_data[column_name] * data["conversions_post"][j]

                    matched_inj = data["Keys_Inj"][j] if data["Keys_Inj"][j] in data["inj_cat"].columns else None
                    matched_sub = data["Keys_Sub"][j] if data["Keys_Sub"][j] in data["sub_cat"].columns else None

                    if not matched_inj or not matched_sub:
                        continue  

                    inj = data["inj_cat"].iloc[i][matched_inj] * data["conversions_inj"][j]
                    cat = data["sub_cat"].iloc[i][matched_sub] * data["conversions"][j]

                    if team == 'AEI':
                        mean = data["sub_cat"].iloc[i].get(f'Med_{column_name}', None) * data["conversions"][j]
                        std = data["sub_cat"].iloc[i].get(f'err_{column_name}', None) * data["conversions"][j]
                    else:
                        mean = data["sub_cat"].iloc[i].get(f'Mean_{column_name}', None) * data["conversions"][j]
                        std = data["sub_cat"].iloc[i].get(f'Std_{column_name}', None) * data["conversions"][j]

                    if mean is None or std is None:
                        continue  


                    ax_post.hist(pdf1, color=color, alpha=0.3, density=True, bins=50, ec=color, label=f"{team}", histtype='stepfilled')
                    ax_post.axvline(mean, color=color, linestyle='--', linewidth=2)
                    ax_post.axvline(inj, color='k', linestyle='--', linewidth=2)
                    ax_post.axvline(cat, color='brown', linestyle='--', linewidth=2)
                    ax_post.axvline(mean + std, color=color, linestyle='-', linewidth=2)
                    ax_post.axvline(mean - std, color=color, linestyle='-', linewidth=2)
                    ax_post.axvline(mean + 2 * std, color=color, linestyle=':', linewidth=2)
                    ax_post.axvline(mean - 2 * std, color=color, linestyle=':', linewidth=2)
                    ax_post.axvline(mean + 3 * std, color=color, linestyle='-.', linewidth=2)
                    ax_post.axvline(mean - 3 * std, color=color, linestyle='-.', linewidth=2)
                    ax_post.axvline(mean + 5 * std, color=color, linestyle='-', linewidth=2)
                    ax_post.axvline(mean - 5 * std, color=color, linestyle='-', linewidth=2)


                    ax_trace.plot(pdf1, color=color, alpha=0.3, label=f"{team}")
                    ax_trace.axhline(mean, color=color, linestyle='--', linewidth=2)
                    ax_trace.axhline(inj, color='k', linestyle='--', linewidth=2)
                    ax_trace.axhline(cat, color='brown', linestyle='--', linewidth=2)
                    ax_trace.axhline(mean + std, color=color, linestyle='-', linewidth=2)
                    ax_trace.axhline(mean - std, color=color, linestyle='-', linewidth=2)

            ax_post.legend()
            ax_post.set_xlabel("Parameter", fontsize=14)
            ax_post.set_ylabel("Density", fontsize=14)
            ax_post.grid(True, which="both", ls="-")

            plt.tight_layout()
            fig_post.savefig(os.path.join(global_post_path, f"mbhb_{i}.png"))
            fig_post.savefig(os.path.join(global_post_path, f"mbhb_{i}.pdf"))
            plt.close(fig_post)

            ax_trace.legend()
            ax_trace.set_xlabel("Parameter", fontsize=14)
            ax_trace.set_ylabel("Value", fontsize=14)
            ax_trace.grid(True, which="both", ls="-")

            plt.tight_layout()
            fig_trace.savefig(os.path.join(global_trace_path, f"mbhb_{i}.png"))
            fig_trace.savefig(os.path.join(global_trace_path, f"mbhb_{i}.pdf"))
            plt.close(fig_trace)


    def plot_global_cross_submissions(self, teams):
        """
        Generates one plot per MBHB with all submissions superimposed.

        Parameters
        ----------
        teams : list
            List of team identifiers (e.g., ["APC", "USA", "AEI", "GEE"]).

        Saves
        -----
        - One posterior plot per MBHB in the /Global/Post/ directory.
        - One trace plot per MBHB in the /Global/Trace/ directory.
        """
        global_post_path = os.path.join(self.figures_dir, 'Global', 'Post')
        global_trace_path = os.path.join(self.figures_dir, 'Global', 'Trace')
        os.makedirs(global_post_path, exist_ok=True)
        os.makedirs(global_trace_path, exist_ok=True)

        teams_data = {}

        for team in teams:
            mbhb = self.get_mbhb_sub(team)
            sub_cat = mbhb.sub_cat
            inj_cat = mbhb.inj_cat

            Keys = self.get_Keys(team)
            Keys_Sub, Keys_Post, Keys_Inj = Keys['Sub'], Keys['Post'], Keys['Inj']

            indices_sorted_sub = sorted(range(len(sub_cat)), key=lambda x: sub_cat[Keys_Sub[4]].iloc[x])
            indices_sorted_inj = sorted(range(len(inj_cat)), key=lambda x: inj_cat[Keys_Inj[4]].iloc[x])

            conversions = self.get_conversion(team)
            conversions_inj = self.get_conversion('INJ')
            conversions_post = self.get_conversion_post(team)

            teams_data[team] = {
                "sub_cat": sub_cat,
                "inj_cat": inj_cat,
                "Keys_Sub": Keys_Sub,
                "Keys_Post": Keys_Post,
                "Keys_Inj": Keys_Inj,
                "indices_sorted_sub": indices_sorted_sub,
                "indices_sorted_inj": indices_sorted_inj,
                "conversions": conversions,
                "conversions_inj": conversions_inj,
                "conversions_post": conversions_post,
                "color": ColorSub[team]
            }

        for i in tqdm(range(len(teams_data[teams[0]]["indices_sorted_sub"])), desc="Processing MBHBs", unit="entry"):
            fig_post, axs_post = plt.subplots(4, 3, figsize=(40, 30))
            plt.suptitle(f'Global MBHB nb : {i} | Posterior', fontsize=40)

            for team in teams:
                color = teams_data[team]["color"]
                data = teams_data[team]

                index_sub = data["indices_sorted_sub"][i]
                index_inj = data["indices_sorted_inj"][i]

                for j, column_name in enumerate(data["Keys_Post"]):
                    row, col = j // 3, j % 3
                    ax_post = axs_post[row, col]

                    pdf1 = self.get_pdf(team, i_sub=index_sub)[column_name] * data["conversions_post"][j]
                    inj = data["inj_cat"].iloc[index_inj][data["Keys_Inj"][j]] * data["conversions_inj"][j]
                    cat = data["sub_cat"].iloc[index_sub][data["Keys_Sub"][j]] * data["conversions"][j]

                    mean = data["sub_cat"].iloc[index_sub].get(f'Mean_{column_name}', None) * data["conversions"][j]
                    std = data["sub_cat"].iloc[index_sub].get(f'Std_{column_name}', None) * data["conversions"][j]

                    if mean is None or std is None:
                        continue  

                    ax_post.hist(pdf1, color=color, alpha=0.3, density=True, bins=50, ec=color, label=f"{team}", histtype='stepfilled')
                    ax_post.axvline(mean, color=color, linestyle='--', linewidth=2)
                    ax_post.axvline(inj, color='k', linestyle='--', linewidth=2)
                    ax_post.axvline(cat, color='brown', linestyle='--', linewidth=2)

            ax_post.legend()
            plt.tight_layout()
            fig_post.savefig(os.path.join(global_post_path, f"mbhb_{i}.png"))
            fig_post.savefig(os.path.join(global_post_path, f"mbhb_{i}.pdf"))
            plt.close(fig_post)

            fig_trace, axs_trace = plt.subplots(4, 3, figsize=(40, 30))
            plt.suptitle(f'Global MBHB nb : {i} | Trace', fontsize=40)

            for team in teams:
                color = teams_data[team]["color"]
                data = teams_data[team]

                index_sub = data["indices_sorted_sub"][i]

                for j, column_name in enumerate(data["Keys_Post"]):
                    row, col = j // 3, j % 3
                    ax_trace = axs_trace[row, col]

                    trace_data = self.get_pdf(team, i_sub=index_sub)[column_name] * data["conversions_post"][j]
                    inj = data["inj_cat"].iloc[index_inj][data["Keys_Inj"][j]] * data["conversions_inj"][j]
                    cat = data["sub_cat"].iloc[index_sub][data["Keys_Sub"][j]] * data["conversions"][j]

                    mean = data["sub_cat"].iloc[index_sub].get(f'Mean_{column_name}', None) * data["conversions"][j]
                    std = data["sub_cat"].iloc[index_sub].get(f'Std_{column_name}', None) * data["conversions"][j]

                    if mean is None or std is None:
                        continue  

                    ax_trace.plot(trace_data, color=color, alpha=0.3, label=f"{team}")
                    ax_trace.axhline(mean, color=color, linestyle='--', linewidth=2)
                    ax_trace.axhline(inj, color='k', linestyle='--', linewidth=2)
                    ax_trace.axhline(cat, color='brown', linestyle='--', linewidth=2)

            ax_trace.legend()
            plt.tight_layout()
            fig_trace.savefig(os.path.join(global_trace_path, f"mbhb_{i}.png"))
            fig_trace.savefig(os.path.join(global_trace_path, f"mbhb_{i}.pdf"))
            plt.close(fig_trace)

    def plot_confidence_contours(self, team_name, N_sub, derived_values, save_path=None):
        """
        Generate and save confidence contour plots with posterior data for a specific MBHB submission.

        This function creates two subplots:
        - A full-sky view showing the entire posterior distribution.
        - A zoomed-in view focused on the region of interest.

        Parameters:
        - team_name (str): The name of the team (e.g., 'apc-l2it').
        - N_sub (int): Index of the submission to highlight.
        - save_path (str, optional): Path to save the figure. Defaults to `self.figures_dir`.

        Saves:
        - A PNG file containing both the full-sky and zoomed-in confidence contours.
        """
    
        ecliptic_lat=derived_values['EclipticLatitude']*180/pi
        ecliptic_lon=(derived_values['EclipticLongitude']*180/pi+180)%360-180
        decliptic_lat=derived_values['Std_EclipticLatitude']*180/pi
        decliptic_lon=(derived_values['Std_EclipticLongitude']*180/pi+180)%360-180
        load_folder = f"{self.workdir}/DATA_error_from_posterior"        
        catalog_file = os.path.join(load_folder, f"{team_name}_full.csv")
        if os.path.exists(catalog_file):
            df_gb = pd.read_csv(catalog_file)
        else:
            print(f"Calculate {team_name}_full.csv and come back")
            
        INJ_MBHB_file = os.path.join(load_folder, f"INJ_MBHB.csv")
        if os.path.exists(INJ_MBHB_file):
            INJ_MBHB = pd.read_csv(INJ_MBHB_file)
        else:
            print(f"Calculate INJ_MBHB.csv and come back")  

        SUB_MBHB_file = os.path.join(load_folder, f"{team_name}_MBHB.csv")
        if os.path.exists(SUB_MBHB_file):
            SUB_MBHB = pd.read_csv(SUB_MBHB_file)
        else:
            print(f"Calculate {team_name}_MBHB.csv and come back") 
            
        if team_name in ['erebor', 'AEI']:N_post = SUB_MBHB.index[SUB_MBHB['index'] == N_sub+1][0]  
        else : N_post = SUB_MBHB.index[SUB_MBHB['index'] == N_sub][0]   
                  
        mbhb = self.get_mbhb_sub(team_name)    
        sub_cat = mbhb.sub_cat.sort_values(by=self.get_Keys(team_name)['Sub'][4]).reset_index(drop=True)
        inj_cat = mbhb.inj_cat.sort_values(by=self.get_Keys(team_name)['Inj'][4]).reset_index(drop=True)     
        SUB_MBHB = SUB_MBHB.sort_values(by='index').reset_index(drop=True)
        #N_sub = SUB_MBHB.index[N_sub]#sub_cat.index[N_sub]
        
        #print('N_sub, N_post :', N_sub, N_post)
        keys = self.get_Keys(team_name)
        pdf = self.get_pdf(team_name, i_sub=N_post)
        
        if pdf is None:
            return
        
        lon_key = keys["Post"][8]  
        lat_key = keys["Post"][7]  

        Lon = np.mod(pdf[lon_key] * 180 / np.pi + 180, 360) - 180
        Lat = pdf[lat_key] * 180 / np.pi
        
        Lon_table = np.mod(SUB_MBHB['lambda'][N_sub] * 180 / np.pi + 180, 360) - 180 #np.mod(sub_cat[keys["Sub"][8]][N_sub] * 180 / np.pi + 180, 360) - 180
        Lat_table = SUB_MBHB['beta'][N_sub] * 180 / np.pi #sub_cat[keys["Sub"][7]][N_sub] * 180 / np.pi
        Lon_injec = np.mod(INJ_MBHB['lambda'][N_sub] * 180 / np.pi + 180, 360) - 180 #np.mod(inj_cat[keys["Inj"][8]][N_sub] * 180 / np.pi + 180, 360) - 180
        Lat_injec = INJ_MBHB['beta'][N_sub] * 180 / np.pi #inj_cat[keys["Inj"][7]][N_sub] * 180 / np.pi
        SNR_table = np.round(SUB_MBHB['SNR'][SUB_MBHB.index[N_sub]], 2)
        """
        print('Sub : lon, lat : ', Lon_table, Lat_table)
        print('Inj : lon, lat : ', Lon_injec, Lat_injec)
        print('sub_cat : lon, lat : ', np.mod(sub_cat[keys["Sub"][8]][N_sub] * 180 / np.pi + 180, 360) - 180, sub_cat[keys["Sub"][7]][N_sub] * 180 / np.pi)
        print('post : lon, lat : ', np.mean(Lon), np.mean(Lat))
        """
        print('Sub : t : ', SUB_MBHB['Deltat'][N_sub])
        print('Inj : t : ', INJ_MBHB['Deltat'][N_sub])
        print('sub_cat : t : ', sub_cat[keys["Sub"][4]][N_sub])
        print('post : t : ', np.mean(pdf[keys["Post"][4]]))
        
        
        xy = np.vstack([Lon, Lat])
        kde = gaussian_kde(xy)
        
        xmin, xmax = Lon.min(), Lon.max()
        ymin, ymax = Lat.min(), Lat.max()

        X, Y = np.meshgrid(np.linspace(xmin, xmax, 300), np.linspace(ymin, ymax, 150))
        positions = np.vstack([X.ravel(), Y.ravel()])
        Z = np.reshape(kde(positions), X.shape)

        density_sorted = np.sort(Z.ravel())[::-1]
        cumsum_density = np.cumsum(density_sorted) / np.sum(density_sorted)
        levels = [0.5, 0.6, 0.68, 0.8, 0.95]
        level_values = np.array([density_sorted[np.searchsorted(cumsum_density, l)] for l in levels])
        level_values = np.sort(np.unique(level_values))
        
        colors = ["blue", "green", "yellow", "orange", "red"]

        fig, axes = plt.subplots(1, 2, figsize=(22, 10))
        plt.suptitle(f"Confidence Contours with Posterior: Team {mbhb.team}: SNR = {SNR_table}")
        ax1 = axes[0]
        ax1.contour(X, Y, Z, levels=level_values, colors=colors, linewidths=1.5)
        #ax1.scatter(np.mod(mbhb.sub_cat[keys["Sub"][8]] * 180 / np.pi + 180, 360) - 180, mbhb.sub_cat[keys["Sub"][7]] * 180 / np.pi, color=ColorSub[team_name], s=1, alpha=1, label=f"All sources {team_name}")
        
        if os.path.exists(catalog_file):
            ax1.scatter(np.mod(df_gb['lon'] * 180 / np.pi + 180, 360) - 180, df_gb['lat'] * 180 / np.pi, color=ColorSub[team_name], s=1, alpha=0.1, label=f"All source {team_name}")
        ax1.scatter(ecliptic_lon,ecliptic_lat,color=ColorSub[team_name], s=3, alpha=1, label=f"All sources {team_name}")
        ax1.errorbar(ecliptic_lon,ecliptic_lat, xerr=decliptic_lon, yerr=decliptic_lat, fmt='.', color=ColorSub[team_name])
        ax1.scatter(Lon_table, Lat_table, color="red", marker="*", s=100, label=f"Candidate Table Value {N_sub}")
        ax1.scatter(Lon_injec, Lat_injec, color="orange", marker="*", s=100, label=f"Injected Source")        
        ax1.scatter(Lon, Lat, color="black", s=2, alpha=0.6, label="Posterior")
        legend_elements = [Line2D([0], [0], color=color, lw=2, label=f"Confidence {int(l * 100)}%") for l, color in zip(levels[::-1], colors[::-1])]
        legend_elements.append(Line2D([0], [0], color=ColorSub[team_name], marker="x", linestyle="None", markersize=5, label=f"All sources {team_name}"))
        if os.path.exists(catalog_file):
            legend_elements.append(Line2D([0], [0], color=ColorSub[team_name], marker="o", linestyle="None", markersize=5, label=f"Galactic binaries {team_name}"))
        ax1.legend(handles=legend_elements)
        ax1.set_xlim((-180, 180))
        ax1.set_ylim((-90, 90))
        ax1.set_xlabel("Ecliptic Longitude (degrees)")
        ax1.set_ylabel("Ecliptic Latitude (degrees)")
        ax1.grid(True, linestyle="dotted")
        ax1.set_title(f"Confidence Contours with Posterior: Team {team_name}")

        ax2 = axes[1]
        ax2.contour(X, Y, Z, levels=level_values, colors=colors, linewidths=1.5)
        ax2.scatter(Lon, Lat, color="black", s=2, alpha=0.6, label="Posterior")
        ax2.scatter(Lon_table, Lat_table, color="red", marker="*", s=100, label=f"Candidate Table Value {N_sub}")
        ax2.scatter(Lon_injec, Lat_injec, color="orange", marker="*", s=100, label=f"Injected Source")

        legend_elements_no_candidate = [Line2D([0], [0], color="black", marker="o", linestyle="None", markersize=5, label="Posterior"),
                                        Line2D([0], [0], color="red", marker="*", linestyle="None", markersize=10, label=f"Candidate Table Value {N_sub}"),
                                        Line2D([0], [0], color="orange", marker="*", linestyle="None", markersize=10, label=f"Injected Source")]
                                        
        ax2.legend(handles=legend_elements_no_candidate)
        ax2.set_xlabel("Ecliptic Longitude (degrees)")
        ax2.set_ylabel("Ecliptic Latitude (degrees)")
        ax2.grid(True, linestyle="dotted")
        ax2.set_title(f"Confidence Contours with Posterior: Team {team_name}")
        fig.tight_layout()        
        if save_path is None:
            save_path = self.figures_dir          
        team_dir = os.path.join(save_path, "Contours", team_name)
        os.makedirs(team_dir, exist_ok=True)
        figure_filename = os.path.join(team_dir, f"Confidence_Contours_{team_name}_Nsub{N_sub}.png")

        plt.savefig(figure_filename, dpi=300)

        if self.close: plt.close()
        
    def plot_violin_mass_spin_from_posteriors(self, team_name):
        """
        Generate violin plots for mass and spin parameter errors from posterior samples.
        
        Each violin is split (M1/M2 or Chi1/Chi2) and displays the internal distribution 
        including quantiles and central box. Coloring matches the parameter and is semi-transparent,
        with the border using the same color. SNR is shown above each source.

        Legends are placed at the bottom right of each subplot on a single horizontal line,
        framed and without overlap. Ticks and fonts are scaled for readability.

        Parameters
        ----------
        team_name : str
            Submission team name (e.g., "APC", "USA", "AEI", "GEE")
        """
        violin_dir = os.path.join(self.figures_dir, "Violin_plot")
        os.makedirs(violin_dir, exist_ok=True)

        inj, sorted_cat, sorted_data, conv, idx, new_index, keys, _ = self.get_data(team_name)
        keymap = self.get_Keys(team_name)

        fig, (ax_mass, ax_spin) = plt.subplots(2, 1, figsize=(25, 10), sharex=True, gridspec_kw={"hspace": 0.0})

        df_mass, df_spin, labels, snrs = [], [], [], []

        for i in range(len(sorted_data)):
            post = self.get_pdf(team_name, i)
            source_id = f"MBHB{i}"
            snr = sorted_data["SNR"].iloc[i]
            labels.append(source_id)
            snrs.append(snr)

            inj_m1 = sorted_data["m1"].iloc[i]
            inj_m2 = sorted_data["m2"].iloc[i]
            inj_chi1 = sorted_data["chi1"].iloc[i]
            inj_chi2 = sorted_data["chi2"].iloc[i]
            if self.version in ['new', None] and keymap["Post"][0] == '# Mass1':
                keymap["Post"][0] = 'Mass1'

            post_m1 = post[keymap["Post"][0]]
            post_m2 = post[keymap["Post"][1]]
            post_chi1 = post[keymap["Post"][2]]
            post_chi2 = post[keymap["Post"][3]]

            df_mass += [{"Source": source_id, "Parameter": "M1", "Value": (v - inj_m1) / inj_m1, "SNR": snr} for v in post_m1]
            df_mass += [{"Source": source_id, "Parameter": "M2", "Value": (v - inj_m2) / inj_m2, "SNR": snr} for v in post_m2]
            df_spin += [{"Source": source_id, "Parameter": "Chi1", "Value": v - inj_chi1, "SNR": snr} for v in post_chi1]
            df_spin += [{"Source": source_id, "Parameter": "Chi2", "Value": v - inj_chi2, "SNR": snr} for v in post_chi2]

        df_mass = pd.DataFrame(df_mass)
        df_spin = pd.DataFrame(df_spin)

        palette_mass = {"M1": "#1f77b4", "M2": "#ff7f0e"}
        palette_spin = {"Chi1": "#2ca02c", "Chi2": "#d62728"}

        violin_mass = sns.violinplot(data=df_mass, x="Source", y="Value", hue="Parameter", ax=ax_mass,  split=True, inner="box", linewidth=1.8, palette=palette_mass, saturation=1.0)
        violin_spin = sns.violinplot(data=df_spin, x="Source", y="Value", hue="Parameter", ax=ax_spin, split=True, inner="box", linewidth=1.8, palette=palette_spin, saturation=1.0)

        for ax, palette in zip([ax_mass, ax_spin], [palette_mass, palette_spin]):
            for violin in ax.collections:
                if isinstance(violin, PolyCollection):
                    color = violin.get_facecolor()[0]
                    violin.set_edgecolor(color)
                    violin.set_facecolor((*color[:3], 0.4)) 
                    violin.set_linewidth(1.8)
                            
        ax_mass.set_ylabel(r"$\delta M_i / M_i$", fontsize=16)
        ax_spin.set_ylabel(r"$\delta \chi_i$", fontsize=16)
        ax_spin.set_xlabel("MBHB Source", fontsize=16)
        ax_mass.set_xlabel(None)

        ax_mass.tick_params(labelbottom=False, labelsize=14)
        ax_spin.tick_params(labelsize=14)

        ax_spin.set_xticklabels(labels, rotation=45, fontsize=14, ha='right')

        ylim = ax_mass.get_ylim()
        for idx, snr_val in enumerate(snrs):
            ax_mass.text(idx, ylim[1]*1.08, f"{snr_val:.1f}", ha="center", fontsize=14, style='italic')

        for ax in [ax_mass, ax_spin]:
            ax.grid(True, linestyle="--", alpha=0.3)
            for spine in ax.spines.values():
                spine.set_edgecolor("black")
                spine.set_linewidth(1.5)

        quantiles = [0.5, 0.68, 0.95]
        linestyles = [':', ':', ':']  
        linewidth = 1.2

        mass_legend_handles = [
            Line2D([], [], color=palette_mass["M1"], lw=1.5, label=r"$M_1$"),
            Line2D([], [], color=palette_mass["M2"], lw=1.5, label=r"$M_2$")
        ]
        ax_mass.legend(handles=mass_legend_handles, loc="lower right", ncol=2, frameon=True, fontsize=16, handlelength=2.0, handletextpad=0.8, columnspacing=1.0, borderaxespad=0.6)

        spin_legend_handles = [
            Line2D([], [], color=palette_spin["Chi1"], lw=1.5, label=r"$\chi_1$"),
            Line2D([], [], color=palette_spin["Chi2"], lw=1.5, label=r"$\chi_2$")
        ]
        ax_spin.legend(handles=spin_legend_handles, loc="lower right", ncol=2, frameon=True, fontsize=16, handlelength=2.0, handletextpad=0.8, columnspacing=1.0, borderaxespad=0.6)

        fig.text(0.55, 0.99, "SNR", ha="center", va="top", fontsize=16, style="italic")

        plt.subplots_adjust(left=0.04, right=0.985, top=0.93, bottom=0.14, hspace=0.0)

        filename = f"violin_mass_spin_summary_{team_name}"
        plt.savefig(os.path.join(violin_dir, f"{filename}.png"), dpi=300)
        plt.savefig(os.path.join(violin_dir, f"{filename}.pdf"), dpi=300)
        if self.close: plt.close()
            
    def plot_violin_sky_position_from_posteriors(self, team_name):
        """
        Generate violin plots of absolute sky position errors (in degrees) from posterior samples
        for a given team submission, compared to the injected (true) values.

        Each violin shows the error on:
        - Ecliptic Latitude (δβ),
        - Ecliptic Longitude (δλ).

        Posterior samples are converted to degrees before comparison. Violins are:
        - split by parameter (δβ / δλ),
        - semi-transparent with colored edges,
        - plotted in a single panel.

        SNR values are shown above each MBHB source.
        No legend is included. Axis labels and ticks are scaled for readability.

        Parameters
        ----------
        team_name : str
            Name of the submission team (e.g., "APC", "USA", "AEI", "GEE")

        Saves
        -----
        violin_sky_position_summary_{team_name}.png
        violin_sky_position_summary_{team_name}.pdf

        Output location
        ---------------
        <self.figures_dir>/Violin_plot/
        """

        violin_dir = os.path.join(self.figures_dir, "Violin_plot")
        os.makedirs(violin_dir, exist_ok=True)

        inj, sorted_cat, sorted_data, conv, idx, new_index, keys, _ = self.get_data(team_name)
        keymap = self.get_Keys(team_name)

        fig, ax = plt.subplots(figsize=(25, 7))

        df_sky, labels, snrs = [], [], []

        for i in range(len(sorted_data)):
            post = self.get_pdf(team_name, i)
            source_id = f"MBHB{i}"
            snr = sorted_data["SNR"].iloc[i]
            labels.append(source_id)
            snrs.append(snr)

            inj_lon = np.mod(sorted_data["lambda"].iloc[i] * 180 / np.pi + 180, 360) - 180
            inj_lat = sorted_data["beta"].iloc[i] * 180 / np.pi

            post_lon = np.mod(post[keymap["Post"][8]] * 180 / np.pi + 180, 360) - 180
            post_lat = post[keymap["Post"][7]] * 180 / np.pi

            for val in post_lon:
                df_sky.append({"Source": source_id, "Parameter": "Lon", "Value": val - inj_lon, "SNR": snr})
            for val in post_lat:
                df_sky.append({"Source": source_id, "Parameter": "Lat", "Value": val - inj_lat, "SNR": snr})

        df_sky = pd.DataFrame(df_sky)

        palette_sky = {"Lon": "#9467bd", "Lat": "#8c564b"}

        sns.violinplot(
            data=df_sky, x="Source", y="Value", hue="Parameter", ax=ax,
            split=True, inner="box", linewidth=1.8, palette=palette_sky, saturation=1.0
        )

        for pc in ax.collections:
            if isinstance(pc, PolyCollection):
                color = pc.get_facecolor()[0]
                pc.set_edgecolor(color)
                pc.set_facecolor((*color[:3], 0.4))
                pc.set_linewidth(1.8)

        ax.set_ylabel(r"$\delta \beta$, $\delta \lambda$ [deg]", fontsize=16)
        ax.set_xlabel("MBHB Source", fontsize=16)
        ax.tick_params(axis='both', labelsize=14)
        ax.set_xticklabels(labels, rotation=45, ha='right', fontsize=14)

        ylim = ax.get_ylim()
        for idx, snr_val in enumerate(snrs):
            ax.text(idx, ylim[1]*1.05, f"{snr_val:.1f}", ha="center", fontsize=16, style='italic')

        ax.grid(True, linestyle="--")

        for spine in ax.spines.values():
            spine.set_edgecolor("black")
            spine.set_linewidth(1.5)


        sky_legend_handles = [Line2D([], [], color=palette_sky["Lat"], lw=1.5, label=r"$\delta \beta$"),
                              Line2D([], [], color=palette_sky["Lon"], lw=1.5, label=r"$\delta \lambda$")]

        ax.legend(handles=sky_legend_handles, loc="lower right", ncol=2, frameon=True, fontsize=16, handlelength=2.0, handletextpad=0.8, columnspacing=1.0, borderaxespad=0.6)
        fig.text(0.55, 0.99, "SNR", ha="center", va="top", fontsize=16, style="italic")
        ax.set_xlabel("MBHB Source", fontsize=18)
        plt.subplots_adjust(left=0.05, right=0.99, top=0.90, bottom=0.20)
        ax.tick_params(labelsize=15)

        filename = f"violin_sky_position_summary_{team_name}"
        plt.savefig(os.path.join(violin_dir, f"{filename}.png"), dpi=300)
        plt.savefig(os.path.join(violin_dir, f"{filename}.pdf"), dpi=300)
        if self.close: plt.close()

