import abc
import glob
import os
import h5py
import numpy as np
import pandas as pd
import yaml
from ldc.common.series import TDI
from ldc.lisa.noise import simple_snr, AnalyticNoise
from lisacattools import GWCatalogs, GWCatalogType
from scipy.interpolate import InterpolatedUnivariateSpline as spline
import numpy.lib.recfunctions as recf
from l3.io.file_factory import load_hdf5
from tqdm import trange

def swap(data:np.array):
    Swap_name = {"Frequency": "frequency",
                 "FrequencyDerivative": "frequency_dot",
                 "Amplitude": "amplitude",
                 "EclipticLongitude": "ecliptic_longitude",
                 "InitialPhase": "initial_phase",
                 "Polarization": "polarization",
                 "EclipticLatitude": "ecliptic_latitude",
                 "Inclination": "inclination"}

    suffixes = ["", "_error", "_lower_conf", "_upper_conf"]
    df = pd.DataFrame(data)

    for new, old in Swap_name.items():
        for suffix in suffixes:
            src = old + suffix
            dst = new + suffix
            if src in df.columns:
                df.rename(columns={src: dst}, inplace=True)
    v = df.reset_index()
    return np.rec.fromrecords(v, names=v.columns.tolist())


def get_dgb_samples(s, inds=None, column=None):
    """
    Retrieves samples from the DGB dataset stored in an HDF5 file.

    Parameters
    ----------
    s : str
        Path to the HDF5 file containing DGB samples.
    inds : list, optional
        Indices to retrieve (default is None).
    column : int, optional
        Column to retrieve (default is None).

    Returns
    -------
    np.ndarray
        The requested samples.
    """
    with h5py.File(s, "r") as f:
        if inds is None and column is not None:
            samples = f["dgb"]["samples"][:, column]
        elif inds is not None and column is not None:
            samples = f["dgb"]["samples"][inds, column]
        elif inds is not None and column is None:
            samples = f["dgb"]["samples"][inds, :]
        else:
            samples = f["dgb"]["samples"][:]
    return samples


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
         'FrequencyDerivative', 'Inclination', 'InitialPhase', 'Polarization']
    cat = []
    stype = []
    for i, k in enumerate(pop):
        with h5py.File(sangria_fn, 'r') as f:
            scat = f[f"sky/{k}/cat"][:]
            # units = f[f"sky/{k}/units"][:]
        snr = simple_snr(scat['Frequency'], scat["Amplitude"], incl=scat["Inclination"])
        selec = snr > snr_thresh
        scat = scat[selec]

        filtered = [x for x in scat.dtype.names if x in p]
        scat = scat[filtered]
        if i > 0:
            scat = scat.astype(cat[0].dtype)
        stype += [k] * len(scat)
        cat.append(scat)

    cat = np.hstack(cat)
    cat = recf.append_fields(cat, ["type"], [np.array(stype)], usemask=False)

    tdidata = TDI.load(sangria_fn, "obs/tdi")
    dt = tdidata.X.attrs["dt"]
    df = 1 / len(tdidata.t) / dt
    frequencies = np.fft.rfftfreq(int(len(tdidata.t) / dt), d=dt)
    noise = AnalyticNoise(frequencies, model="sangria", wd=1)


class Bridge(metaclass=abc.ABCMeta):

    @abc.abstractmethod
    def load(self):
        pass

    @abc.abstractmethod
    def get_cat(self):
        pass

    @abc.abstractmethod
    def get_tech_cat(self):
        pass

    @abc.abstractmethod
    def get_noise(self):
        pass

    @abc.abstractmethod
    def get_tdi(self):
        pass

    def get_pdf(self, full_chain=False):
        pass


class SangriaBridgeGB(Bridge):

    def __init__(self, team, workdir, teamdir,sangria_fn='LDC2_sangria_training_v2.h5',submitted_noise=False):
        self.workdir = workdir
        self.team = team
        self.sangria_fn = sangria_fn
        self.submitted_noise=submitted_noise
        print("team:", team)
        self.teamdir = teamdir
        os.makedirs(os.path.dirname(self.teamdir), exist_ok=True)
        print("teamdir:", os.path.join(workdir, team))
        self.load()

    def get_noise(self):
        return self.noise,self.noise_name

    def get_cat(self):
        return self.sub_cat

    def get_tdi(self):
        return self.tdidata

    def get_tech_cat(self):
        return self.tech_cat

    def get_pdf(self):
        return self.pdf

    def load(self):

        if self.team=='inj':
            self.sub_cat,self.tech_cat = self._load_injection(sangria_fn=os.path.join(self.workdir, self.sangria_fn))
            self.sub_cat = self.sub_cat[self.sub_cat["snr"] > 4]
            self.tdidata = TDI.load(os.path.join(self.workdir, self.sangria_fn), "obs/tdi")
        else:
            self.sub_cat, self.tech_cat= self._load_submission('catalog')
            self.pdf = self.load_pdf()
            self.tdidata=None

        if self.sub_cat is None:
            raise ValueError(
                f"Data for team {self.team} could not be loaded. Verify the mapping and submission files.")
        print("Loading candidate catalogs and noise model")

        self.noise, self.noise_name = self._load_noise(self.submitted_noise)


    def _load_injection(self, sangria_fn, pop=['dgb', 'igb', 'vgb'], snr_thresh=2):
        """Load a light version of the true catalog used to build the dataset,
        based on some SNR threshold. .
        """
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
        filtered_cat = recf.append_fields(filtered_cat, 'Index', indices, usemask=False)
        return filtered_cat,None

    def _load_eth(self):
        yml_solution = os.path.join(self.teamdir, "ETH-LDC2-sangria-training-v2-training-gb-cut.yaml")
        csv_dir = os.path.join(self.teamdir, "Chain")
        self.pdf_file = sorted(glob.glob(os.path.join(csv_dir, "*.csv")))
        self.pdf_f0 = [float(fn.split('frequency')[-1].split('nHz')[0]) / 10 ** 6 for fn in self.pdf_file]

        L = yaml.load(open(yml_solution, "r"), yaml.Loader)
        df = pd.DataFrame(L["estimates"])
        names = list(df.columns)
        cat = np.rec.fromarrays([np.nan * np.zeros((len(df)))] * len(names),
                                names=names)
        for i_n, n in enumerate(df.columns):
            v = [df[n][i] for i in range(len(df))]
            v = np.array([float(e) for e in v])
            cat[n] = v[:]
        units = L["units"]
        if units["Frequency"] == 'mHz':
            cat["Frequency"] *= 1e-3
        negative_longitude_mask = cat["EclipticLongitude"] < 0
        cat["EclipticLongitude"][negative_longitude_mask] += 2 * np.pi
        idx2 = np.arange(len(df))
        cat = recf.append_fields(cat, ['index'], [idx2], usemask=False)
        core = ['Frequency', 'FrequencyDerivative', 'Amplitude', 'EclipticLongitude', 'InitialPhase',
                'Polarization', 'EclipticLatitude', 'Inclination']
        ordered_core = [c for c in core if c in cat.dtype.names]
        remaining = [c for c in cat.dtype.names if c not in ordered_core]
        cat = cat[ordered_core + remaining]
        return cat, cat[['index', 'IntrinsicSNR']]


    def _load_apc_l2it(self):
        '''
        h5 :
            -attributes
            -dataset:GB/detection :matrix 9542 lines
            -attributes:GB
        '''
        h5_file = os.path.join(self.teamdir, "catalog_gb.h5")
        if not os.path.exists(h5_file):
            raise FileNotFoundError(f"Submission catalog file not found: {h5_file}")
        with h5py.File(h5_file, "r") as f:
            df = pd.DataFrame(f["GB"]["detection"][:])

        columns = {'frequency': 'Frequency',
                   'amplitude': 'Amplitude',
                   '_dot': 'Derivative',
                   'ecliptic_longitude': 'EclipticLongitude',
                   'ecliptic_latitude': 'EclipticLatitude',
                   'inclination': 'Inclination'
                   }

        for u, v in columns.items():
            df.columns = df.columns.str.replace(u, v)
        df["InitialPhase"] = 0.5 * (df["phi_L"] - df["phi_R"])
        df["Polarization"] = df["phi_L"] + df["phi_R"]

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

        columns_tech = ["solution_id", "source_id", "quality_flags",
                        "pt_temperature", "posterior", "loglik", "logprio",
                        "loglik_error", "logprio_error", "loglik_lower_conf",
                        "logprio_lower_conf", "loglik_upper_conf", "logprio_upper_conf", "record", "index"]

        cat = np.rec.fromarrays(
            [df[c].to_numpy() for c in df.columns],
            names=df.columns.to_list())

        return cat, cat[columns_tech]


    def _load_apc_l2it_pdf(self):
        pdf_chain: list = list()

        for i_sub in trange(len(self.sub_cat), desc='loading posteriors for source'):
            h5_file_path = os.path.join(self.teamdir, 'GB', f"{i_sub}.h5")

            if os.path.exists(h5_file_path):

                with h5py.File(h5_file_path, 'r') as f:
                    data = f['posterior'][:]

                df = pd.DataFrame(data)
                df_filtered = df[['ecliptic_longitude', 'ecliptic_latitude', 'inclination',
                                  'amplitude', 'frequency', 'frequency_dot', 'loglik', 'logprio']].copy()
                df_filtered['InitialPhase'] = 0.5 * (df['phi_L'] - df['phi_R'])
                df_filtered['Polarization'] = df['phi_L'] + df['phi_R']
                df_filtered['Frequency'] = df_filtered['frequency']
                df_filtered['Amplitude'] = df_filtered['amplitude']
                df_filtered['FrequencyDerivative'] = df_filtered['frequency_dot']
                df_filtered['EclipticLongitude'] = df_filtered['ecliptic_longitude']
                df_filtered['EclipticLatitude'] = df_filtered['ecliptic_latitude']
                df_filtered['Inclination'] = df_filtered['inclination']
                columns = ['Frequency', 'Amplitude', 'FrequencyDerivative', 'EclipticLongitude',
                           'InitialPhase', 'Polarization', 'EclipticLatitude', 'Inclination', 'loglik', 'logprio']
                ldc_chain = np.rec.fromarrays([df_filtered[c].to_numpy() for c in columns], names=columns)
                pdf_chain.append(ldc_chain)
            else :
                pdf_chain.append(None)
        return pdf_chain


    def _load_msfc_montana(self):
        ucb_fn = os.path.join(self.teamdir, 'UCB.h5')
        vgb_fn = os.path.join(self.teamdir, 'VGB.h5')

        catalogs = GWCatalogs.create(GWCatalogType.UCB, self.teamdir, "UCB.h5")
        catalogs_vgb = GWCatalogs.create(GWCatalogType.UCB, self.teamdir, "VGB.h5")
        self.ucb_catalog = catalogs.get_last_catalog()
        self.vgb_catalog = catalogs_vgb.get_last_catalog()
        T = self.ucb_catalog.get_dataset("detections")
        T_vgb = self.vgb_catalog.get_dataset("detections")
        T = pd.concat([T, T_vgb])
        # T = T[T["evidence"]>0.9]
        dname["evidence"] = 'evidence'
        N = len(dname.keys())
        cat = np.rec.fromarrays([np.nan * np.zeros((len(T)))] * N,
                                names=list(dname.values()))
        for k, v in dname.items():
            cat[v] = T[k]
        idx1 = [i for i in T.index]
        idx2 = np.arange(len(T))
        cat = recf.append_fields(cat, ['record', 'index'],
                                 [np.array(idx1), idx2], usemask=False)
        return cat, cat[['record', 'index', 'evidence']]


    def _load_gee_moo(self):
        GB_fn = os.path.join(self.teamdir, 'catalog.h5')
        self.pdf_file = sorted(glob.glob(os.path.join(self.teamdir, 'GB', "*.h5")))

        with h5py.File(GB_fn, 'r') as f:
            samples_group = f['GB']['detection']
            df = pd.DataFrame(samples_group[:])
        df_filtered = df[['source_id', 'ecliptic_longitude', 'ecliptic_latitude', 'inclination', 'amplitude',
                          'frequency', 'frequency_dot', 'ecliptic_longitude_error', 'ecliptic_latitude_error',
                          'inclination_error', 'amplitude_error', 'frequency_error', 'frequency_dot_error']].copy()

        df_filtered.loc[:, 'InitialPhase'] = 0.5 * (df['phi_L'] - df['phi_R'])
        df_filtered.loc[:, 'Polarization'] = df['phi_L'] + df['phi_R']
        df_filtered.loc[:, 'InitialPhase_error'] = 0.5 * np.sqrt(df['phi_L_error'] ** 2 + df['phi_R_error'] ** 2)
        df_filtered.loc[:, 'Polarization_error'] = np.sqrt(df['phi_L_error'] ** 2 + df['phi_R_error'] ** 2)

        dnames = {
            'frequency': 'Frequency',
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
            'inclination_error': 'Inclination_error'
        }

        df_filtered = df_filtered.rename(columns=dnames)
        df_filtered['record'] = df_filtered.index
        df_filtered['index'] = np.arange(len(df_filtered))
        names = list(df_filtered.columns)
        cat = np.rec.fromarrays([df_filtered[v].to_numpy() for v in names], names=names)
        columns_tech = ['index', 'record', 'solution_id', 'source_id', 'quality_flags', 'pt_temperature', 'posterior',
                        'snr']
        available_columns = [col for col in columns_tech if col in cat.dtype.names]
        return cat, cat[available_columns]


    def _load_eth_pdf(self):
        pdf_chain: list = list()

        for i_sub in trange(len(self.sub_cat), desc='loading posteriors for source'):
            f0 = self.sub_cat["Frequency"][i_sub]
            idx = np.argmin(np.abs(self.pdf_f0 - f0 * 1000))
            csv_file = self.pdf_file[idx]
            ldc_chain = np.genfromtxt(csv_file, names=True, delimiter=",")
            ldc_chain["Frequency"] *= 1e-3
            negative_longitude_mask = ldc_chain["EclipticLongitude"] < 0
            ldc_chain["EclipticLongitude"][negative_longitude_mask] += 2 * np.pi
            pdf_chain.append(ldc_chain)
        return pdf_chain


    def _load_msfc_montana_pdf(self,i_sub):
        pdf_chain: list = list()

        for i_sub in trange(len(self.sub_cat), desc='loading posteriors for source'):
            record = self.sub_cat["record"][i_sub]

            if i_sub < self.ucb_catalog.get_dataset("detections").shape[0]:
                ucb_samples_attr = self.ucb_catalog.get_attr_source_samples(record)
                ucb_samples = self.ucb_catalog.get_source_samples(record, ucb_samples_attr)
            else:
                ucb_samples_attr = self.vgb_catalog.get_attr_source_samples(record)
                ucb_samples = self.vgb_catalog.get_source_samples(record, ucb_samples_attr)

            pdf = ucb_samples.to_records(index=False)
            new_names = list(pdf.dtype.names).copy()
            for n in dname.keys():
                if n in new_names:
                    i = new_names.index(n)
                    new_names[i] = dname[n]
            pdf.dtype.names = new_names
            pdf_chain.append(pdf)
        return pdf_chain


    def _load_geemoo_pdf(self):
        pdf_chain: list = list()

        for i_sub in trange(len(self.sub_cat), desc='loading posteriors for source'):
            h5_file_path = os.path.join(self.teamdir, 'GB', f"{i_sub}.h5")

            if  os.path.exists(h5_file_path):

                with h5py.File(h5_file_path, 'r') as f:
                    data = f['posterior'][:]

                df = pd.DataFrame(data)
                df_filtered = df[['ecliptic_longitude', 'ecliptic_latitude', 'inclination', 'amplitude', 'frequency',
                                  'frequency_dot']].copy()
                df_filtered.loc[:, 'InitialPhase'] = 0.5 * (df['phi_L'] - df['phi_R'])
                df_filtered.loc[:, 'Polarization'] = df['phi_L'] + df['phi_R']
                df_filtered.rename(columns={'frequency': 'Frequency', 'amplitude': 'Amplitude',
                                            'frequency_dot': 'FrequencyDerivative',
                                            'ecliptic_longitude': 'EclipticLongitude',
                                            'ecliptic_latitude': 'EclipticLatitude',
                                            'inclination': 'Inclination'}, inplace=True)
                ldc_chain = np.rec.fromarrays([df_filtered[c].to_numpy() for c in df_filtered.columns], names=df_filtered.columns.tolist())
                pdf_chain.append(ldc_chain)
        return pdf_chain


    def _load_erebor_pdf(self):
        pdf_chain: list = list()

        for i_file in trange(len(self.sub_cat), desc='loading posteriors for source'):
            filename = os.path.join(self.teamdir, f"erebor_training_catalogs_v1.0.4_gb_all_chain_file_{i_file:04d}.h5")

            if os.path.exists(filename):
                groupname = f"/TRAINING_EREBOR_GB_2024_4_20_{i_file:08d}_chain"
                df = pd.read_hdf(filename, key=groupname)

                df_filtered = df[['Ecliptic Longitude', 'Ecliptic Latitude', 'Inclination', 'Amplitude', 'Frequency',
                                  'Frequency Derivative']].copy()
                df_filtered['InitialPhase'] = df['Initial Phase']
                df_filtered['Polarization'] = df['Polarization']
                df_filtered['Frequency'] = df_filtered['Frequency']
                df_filtered['Amplitude'] = df_filtered['Amplitude']
                df_filtered['FrequencyDerivative'] = df_filtered['Frequency Derivative']
                df_filtered['EclipticLongitude'] = df_filtered['Ecliptic Longitude']
                df_filtered['EclipticLatitude'] = df_filtered['Ecliptic Latitude']
                df_filtered['Inclination'] = df_filtered['Inclination']

                columns = ['Frequency', 'Amplitude', 'FrequencyDerivative', 'EclipticLongitude', 'InitialPhase', 'Polarization',
                           'EclipticLatitude', 'Inclination']
                ldc_chain = np.rec.fromarrays([df_filtered[c].to_numpy() for c in columns], names=columns)
                pdf_chain.append(ldc_chain)
        return pdf_chain

    def load_pdf(self):
        if self.team == "eth":
            return self._load_eth_pdf()

        if self.team == "apc-l2it":
            return self._load_apc_l2it_pdf()

        if self.team == "Gee-moo" :
            return self._load_geemoo_pdf()

        if self.team == "msfc-montana" :
            return self._load_msfc_montana_pdf()

        if self.team == "erebor":
            return self._load_erebor_pdf()


    def _load_submission(self, what):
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
        if self.team == "eth":
            return self._load_eth()

        if self.team == "apc-l2it":
            return self._load_apc_l2it()

        if self.team == "Gee-moo" and what == 'catalog':
            return self._load_gee_moo()

        if self.team == "msfc-montana" and what == 'catalog':
            return self._load_msfc_montana()

        if self.team == "erebor":
            return self._load_erebor()

        return None,None


    def _load_noise(self, submitted_noise=False):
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
            if self.team == 'eth_radler_noise':
                noise_model = "SciRDv1"
                frequencies = np.logspace(-4., -1.9, 1000)
                ldc_noise = AnalyticNoise(frequencies, model=noise_model, wd=1)
                f = spline(frequencies, ldc_noise.psd(option='A'))
                return f, noise_model
            if self.team == 'eth':
                noise_fn = os.path.join(self.teamdir, 'ETH_sangria_noise.csv')
                psd = pd.read_csv(noise_fn, delimiter=",")
                f = spline(psd['f'], psd['A'])
                return f, self.team
            if self.team == 'apc-l2it':
                noise_fn = os.path.join(self.teamdir, 'APC_L2IT_sangria-noise.csv')
                psd = np.genfromtxt(noise_fn, names=True, delimiter=",")['meanPSD']
                frqs = np.logspace(-4., -1.9, 100)
                f = spline(frqs, psd)
                return f, self.team

            if self.team == 'Gee-moo':
                noise_fn = os.path.join(self.teamdir, 'APC_L2IT_sangria-noise.csv')
                psd = np.genfromtxt(noise_fn, names=True, delimiter=",")['meanPSD']
                frqs = np.logspace(-4., -1.9, 100)
                f = spline(frqs, psd)
                return f, self.team
            if self.team == 'msfc-montana':
                noise_fn = os.path.join(self.teamdir, 'psd.dat')
                psd = np.genfromtxt(noise_fn, names=True)
                f = spline(psd['f'][0:-1:4], 2 * psd["SnA2"][0:-1:4])
                return f, self.team

        frequencies = np.logspace(-4., -1.9, 1000)
        ldc_noise = AnalyticNoise(frequencies, model="sangria", wd=1)
        f = spline(frequencies, ldc_noise.psd(option='A'))
        return f, 'sangria'

class OldSangriaBridgeGB(SangriaBridgeGB):
    def __init__(self, team, workdir, teamdir, sangria_fn='LDC2_sangria_training_v2.h5', submitted_noise=False):
        super().__init__(team=team,workdir=workdir,teamdir=teamdir, submitted_noise=submitted_noise,sangria_fn=sangria_fn)

    def get_cat(self):
        return super().get_cat()

    def get_tdi(self):
        return super().get_tdi()

    def get_tech_cat(self):
        return super().get_tech_cat()

    def get_pdf(self):
        return super().get_pdf()

    def get_noise(self):
        return super().get_noise()

    def _load_apc_l2it(self):
        yml_solution = os.path.join(self.teamdir, "lejeune-ldc2a-training-gb-new.yaml")
        csv_dir = os.path.join(self.teamdir, "pdf-new")
        self.pdf_file = sorted(glob.glob(os.path.join(csv_dir, "*.csv")))
        pdf_fmin = [float(fn.split('-')[-2]) for fn in self.pdf_file]
        pdf_fmax = [float(fn.split('-')[-1].split(".pdf")[0]) for fn in self.pdf_file]
        self.pdf_f0 = (np.array(pdf_fmin) + np.array(pdf_fmax)) / 2.
        L = yaml.load(open(yml_solution, "r"), yaml.Loader)
        df = pd.DataFrame(L["estimates"])
        names_err = [n + '_error' for n in df.columns]
        names = list(df.columns) + names_err
        cat = np.rec.fromarrays([np.nan * np.zeros((len(df)))] * len(names),
                                names=names)
        for i_n, n in enumerate(df.columns):
            v = [df[n][i].split(" +/- ") for i in range(len(df))]
            v = np.array([[float(e[0]), float(e[1])] for e in v])
            cat[n] = v[:, 0]
            cat[names_err[i_n]] = v[:, 1]
        units = L["units"]
        if units["Frequency"] == 'mHz':
            cat["Frequency"] *= 1e-3
            cat["Frequency_error"] *= 1e-3
        idx2 = np.arange(len(df))
        cat = recf.append_fields(cat, ['index'], [idx2], usemask=False)
        return cat, cat[['index']]


    def _load_apc_l2it_pdf(self,full_chain=False):
        pdf_chain:list = list()

        for i_sub in trange(len(self.sub_cat),desc='loading posteriors for source'):
            f0 = self.sub_cat["Frequency"][i_sub]
            idx = np.argmin(np.abs(self.pdf_f0 - f0 * 1000))
            csv_file = self.pdf_file[idx]
            ldc_chain = np.genfromtxt(csv_file, names=True, delimiter=",")

            if f'Frequency_{i_sub}' in ldc_chain.dtype.names:
                names = [n for n in ldc_chain.dtype.names if n.split('_')[-1] == str(i_sub)]
                ldc_chain = ldc_chain[names]
                names_ = [n.split("_")[0] for n in names]
                ldc_chain.dtype.names = names_
                ldc_chain["Frequency"] *= 1e-3
                pdf_chain.append(ldc_chain)
            else :
                pdf_chain.append(None)

        return pdf_chain

    def _load_erebor_pdf(self,full_chain=False):
        pdf_chain:list = list()

        for i_sub in trange(len(self.sub_cat),desc='loading posteriors for source'):
            i=self._load_erebor_pdf_source(i_sub=i_sub)

            if i is not None:
                pdf_chain.append(i)
        return pdf_chain

    def _load_erebor(self):
        submission = os.path.join(self.teamdir, "team_erebor_LDC_submission_Sangria.h5")
        binary_ids = get_dgb_samples(submission, column=0)
        binary_uid = np.array(list(set(binary_ids))).astype('int')
        dnames = {'Frequency': 3, 'Amplitude': 2, 'FrequencyDerivative': 4,
                  'EclipticLongitude': 9,
                  'InitialPhase': 6,
                  'Polarization': 8,
                  'EclipticLatitude': 10,
                  'Inclination': 7}
        names = list(dnames.keys())
        cat = np.rec.fromarrays([np.nan * np.zeros((len(binary_uid)))] * len(names),
                                names=names)
        # inds = [np.where(binary_ids.astype(int) ==  i)[0][0] for i in binary_uid]
        index_dict = {value: idx for idx, value in enumerate(binary_ids)}
        inds = [index_dict[i] for i in binary_uid]
        for k, v in dnames.items():
            cat[k] = get_dgb_samples(submission, inds=inds, column=v)
        idx = np.arange(len(cat))
        cat["InitialPhase"] *= -1.
        cat = recf.append_fields(cat, ['index'], [idx], usemask=False)
        return cat, cat[['index']]


    def _load_erebor_pdf_source(self,i_inj=None, i_sub=None):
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


class L3SangriaBridge(Bridge):

    def __init__(self, cat_filename):
        self.cat_filename = cat_filename
        self.cat_observation = self.load()

    def load(self):
        return load_hdf5(filename=self.cat_filename)

    def get_cat(self):
        cat:np.array=np.array(self.cat_observation.sources).flatten()
        cat=swap(cat)
        return cat

    def get_tech_cat(self):
        return np.array(self.cat_observation.sources)[['index']]

    def get_tdi(self):
        return np.array(self.inj_observation.tdi).flatten()

    def get_noise(self):
        frequencies = np.logspace(-4., -1.9, 1000)
        ldc_noise = AnalyticNoise(frequencies, model="sangria", wd=1)
        f = spline(frequencies, ldc_noise.psd(option='A'))
        return f, 'sangria'

    def get_pdf(self):
        return np.array([np.array(u) for u in self.cat_observation.posterior]).flatten()












