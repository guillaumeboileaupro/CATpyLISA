import os, yaml, numpy as np, matplotlib.pyplot as plt, scipy.signal
import h5py
from tqdm import tqdm
import corner
from ldc.waveform.fastGB import FastGB
from ldc.waveform.fastGB import get_default_orbits
from ldc.common.series import XYZ2AET, TDI, FrequencySeries
from ldc.lisa import noise
from .gbeval import GBEval
from ldc.common.tools import window
from scipy.interpolate import interp1d
from matplotlib.gridspec import GridSpec

class ResidualAnalyzer:
    """
    Analyze and visualize residual PSDs from GB submissions using sangria data.
    """

    def __init__(self, workdir, sangria_path, figure_folder, close= True):
        """
        Initialize the ResidualAnalyzer with relevant data from the Sangria HDF5 file.
        
        This method sets up internal variables and computes power spectral densities
        for raw TDI channels, injected signals (MBHB and galaxy components), and 
        the residual used for estimating the input noise.

        Parameters
        ----------
        workdir : str
            Path to the working directory.
        sangria_path : str
            Path to the injected Sangria HDF5 file.
        figure_folder : str
            Destination folder where output figures will be saved.
        """
        self.close = close
        self.workdir = workdir
        self.sangria_path = sangria_path
        self.figure_folder = figure_folder
        self.dt = 10
        self.colors = {"apc-l2it": ("b", "c"),
                       "msfc-montana": ("r", "m"),
                       "eth": ("g", "y"),
                       "erebor": ("Tab:orange", "gold"),
                       "Gee-moo": ("purple", "pink")}
        for base_team in list(self.colors):
            self.colors[f"{base_team}_new"] = self.colors[base_team]
            self.colors[f"{base_team}_old"] = self.colors[base_team]
        self.frequencies = np.logspace(-5., -1, 100)
        self.raw_data = self.get_raw_data()        
        
    def compute_sangria_components(self):
        """
        Load TDI data from the sangria file, apply the XYZ to AET transformation,
        and compute power spectral densities (PSDs) of each component.

        This function sets the following attributes for reuse:
        - self.raw_data: Fourier-transformed AET data from observational TDI.
        - self.f_raw: Frequency array from Welch computation.
        - self.raw_psd: PSD of the raw A channel.
        - self.raw_T_psd: PSD of the raw T channel.
        - self.obs_t: Time-domain TDI observation.
        - self.mbhb: TDI data for the MBHB component, in AET.
        - self.mbhb_psd: PSD of the MBHB A channel.
        - self.sangria_dgb_psd: PSD of the dGB A channel.
        - self.sangria_vgb_psd: PSD of the vGB A channel.
        - self.sangria_igb_psd: PSD of the iGB A channel.
        - self.res_psd: PSD of the residual signal after subtracting MBHB and galaxy components.

        All PSDs are computed using scipy.signal.welch in the Fourier domain.
        """
        raw = TDI.load(self.sangria_path, "obs/tdi")
        raw.XYZ2AET()
        raw = TDI(dict(zip(raw.keys(),[raw[k].ts.fft(win=window, margin=1e6, kap=4e-6) for k in raw.keys()])))
        self.raw_data = raw
        raw_td = FrequencySeries(raw.A.values, fs=raw.f.values, name="A").ts.ifft(dt=self.dt)
        raw_td_T = FrequencySeries(raw.T.values, fs=raw.f.values, name="T").ts.ifft(dt=self.dt)
        self.f_raw, self.raw_psd = scipy.signal.welch(raw_td, fs=1.0 / self.dt, window="hann", nperseg=256 * 256)
        _, self.raw_T_psd = scipy.signal.welch(raw_td_T, fs=1.0 / self.dt, window="hann", nperseg=256 * 256)

        obs_t = TDI.load(self.sangria_path, "obs/tdi")
        obs_t.XYZ2AET()
        self.obs = TDI.load(self.sangria_path, "obs/tdi")
        self.obsX = TDI.load(self.sangria_path, "obs/tdi")
        self.obs.XYZ2AET()
        obs_t = self.obs
        mbhb = TDI.load(self.sangria_path, "sky/mbhb/tdi")
        
        self.mbhb = TDI.load(self.sangria_path, "sky/mbhb/tdi")
        self.mbhbX = TDI.load(self.sangria_path, "sky/mbhb/tdi")
        mbhb.XYZ2AET()
        self.mbhb = mbhb

        self.dgb = TDI.load(self.sangria_path, "sky/dgb/tdi")
        self.dgbX = TDI.load(self.sangria_path, "sky/dgb/tdi")
        self.dgb.XYZ2AET()
        self.dgb_psd = scipy.signal.welch(self.dgb.A.values, fs=1.0/self.dt, window="hann", nperseg=256*256)[1]

        self.vgb = TDI.load(self.sangria_path, "sky/vgb/tdi")
        self.vgbX = TDI.load(self.sangria_path, "sky/vgb/tdi")
        self.vgb.XYZ2AET()
        self.vgb_psd = scipy.signal.welch(self.vgb.A.values, fs=1.0/self.dt, window="hann", nperseg=256*256)[1]


        self.igb = TDI.load(self.sangria_path, "sky/igb/tdi")
        self.igbX = TDI.load(self.sangria_path, "sky/igb/tdi")
        self.igb.XYZ2AET()
        self.igb_psd = scipy.signal.welch(self.igb.A.values, fs=1.0/self.dt, window="hann", nperseg=256*256)[1]



        res = obs_t - (mbhb + self.dgb + self.vgb + self.igb)
        _, self.res_psd = scipy.signal.welch(res.A.values, fs=1.0 / self.dt, window="hann", nperseg=256 * 256)
        _, self.mbhb_psd = scipy.signal.welch(mbhb.A.values, fs=1.0 / self.dt, window="hann", nperseg=256 * 256)

       
    def get_raw_data(self):
        """
        Load and preprocess the raw TDI data from the Sangria dataset in Fourier domain.

        Returns
        -------
        TDI
            Dictionary-like TDI object containing A, E, T channels in the frequency domain.
        """
        tdidata = TDI.load(self.sangria_path, "obs/tdi")
        attrs = tdidata.X.attrs
        tdidata.X.attrs = attrs
        tdidata.Y.attrs = attrs
        tdidata.Z.attrs = attrs
        tdidata.XYZ2AET()
        tdidata = TDI(dict(zip(tdidata.keys(),[tdidata[k].ts.fft(win=window, margin=1e6, kap=4.0e-6) for k in tdidata.keys()],)))
        return tdidata
                
    def get_input_noise(self, f):
        """
        Return MRDv1 noise curve for the A channel.

        Parameters:
            f (np.ndarray): Frequency array

        Returns:
            np.ndarray: PSD values
        """
        return noise.get_noise_model("MRDv1", f).psd(option="A")


    def get_gb_data(self, gb):
        """
        Compute the total TDI signal from the galaxy binary model submitted by a given team.

        Parameters
        ----------
        gb : GBEval
            GBEval object containing the team's galactic binary submission.

        Returns
        -------
        TDI
            TDI object containing the A, E, T channels computed from the team's galaxy submission.
        """
        tdidata = TDI.load(self.sangria_path, "obs/tdi")
        T = len(tdidata.t)
        freqs = np.fft.rfftfreq(T, d=self.dt)

        A_data = np.zeros(len(freqs), dtype=np.complex128)
        E_data = np.zeros(len(freqs), dtype=np.complex128)
        T_data = np.zeros(len(freqs), dtype=np.complex128)

        for s in tqdm(gb.sub_cat, desc=f"Building TDI for {gb.get_label()}"):
            A, E = gb.get_AE(s, oversample=2)
            """
            kmin = A.attrs["kmin"]
            A_data[kmin:kmin + len(A.values)] += A.values
            E_data[kmin:kmin + len(E.values)] += E.values
            """
            kmin = A.attrs["kmin"]
            A_data[kmin:kmin + len(A.values)] += A.values
            E_data[kmin:kmin + len(E.values)] += E.values
        return TDI(dict(zip(["A", "E", "T"], [A_data, E_data, T_data])))

    def get_team_residual_psd(self, team_name, gb):
        """
        Compute the residual Power Spectral Density (PSD) for a given team based on its galaxy model
        and the injected MBHB signal, compared to raw observational data in the frequency domain.

        Parameters
        ----------
        team_name : str
            Name of the team whose submission is being evaluated.
        gb : GBEval
            GBEval object corresponding to the team submission.

        Returns
        -------
        dict
            Dictionary with PSDs of the residual, the galaxy, the noise model, and frequency array.
        """

        mbhb_tdi = TDI.load(self.sangria_path, "sky/mbhb/tdi")
        mbhb_tdi.XYZ2AET()
        mbhb_tdi = TDI(dict(zip(mbhb_tdi.keys(),
                                [mbhb_tdi[k].ts.fft(win=window, margin=1e6, kap=4e-6)
                                 for k in mbhb_tdi.keys()])))
        mbhb_td = FrequencySeries(mbhb_tdi.A.values, fs=mbhb_tdi.f.values, name="A").ts.ifft(dt=self.dt)

        galaxy_fd = self.get_gb_data(gb)
        galaxy_td = FrequencySeries(galaxy_fd.A.values, fs=self.raw_data.f.values, name="A").ts.ifft(dt=self.dt)

        model_td = galaxy_td + mbhb_td
        raw_td = FrequencySeries(self.raw_data.A.values, fs=self.raw_data.f.values, name="A").ts.ifft(dt=self.dt)
        residual_td = raw_td - model_td

        _, residual_psd = scipy.signal.welch(residual_td, fs=1.0 / self.dt, window="hann", nperseg=256 * 256)
        _, galaxy_psd = scipy.signal.welch(galaxy_td, fs=1.0 / self.dt, window="hann", nperseg=256 * 256)

        return {"residual": residual_psd,
                "frequencies": self.f_raw,
                "noise": gb.noise(self.frequencies),
                "galaxy": galaxy_psd,
                "raw": self.raw_psd,
                "raw_T": self.raw_T_psd}
        
    def get_injection_residual_psd(self, gb):
        """
        Compute the residual PSD using:
        - The waveform from APC-L2IT old with explicit FastGB call (T computed as in GBEval)
        - The noise model from APC-L2IT new (analytical 7 parameters inline)
    
        Parameters
        ----------
        gb : GBEval
            GBEval object initialized for APC-L2IT old, used for FastGB parameters and noise_pars.npy path.
    
        Returns
        -------
        dict
            Dictionary with PSDs of the residual, the injected galaxy, the noise model, and frequency array.
        """
    
        mbhb_tdi = TDI.load(self.sangria_path, "sky/mbhb/tdi")
        mbhb_tdi.XYZ2AET()
        mbhb_tdi = TDI(dict(zip(mbhb_tdi.keys(),
                                [mbhb_tdi[k].ts.fft(win=window, margin=1e6, kap=4e-6)
                                 for k in mbhb_tdi.keys()])))
        mbhb_td = FrequencySeries(mbhb_tdi.A.values, fs=mbhb_tdi.A.f.values, name="A").ts.ifft(dt=self.dt)
    
        T = len(mbhb_td)
        freqs = np.fft.rfftfreq(T, d=self.dt)
        A_data = np.zeros(len(freqs), dtype=np.complex128)
    
        for s in tqdm(gb.inj_cat, desc="APC-L2IT old waveform + APC-L2IT new noise"):
            A, E = gb.get_AE(s, oversample=2)
            kmin = A.attrs["kmin"]
            A_data[kmin:kmin + len(A.values)] += A.values
    
        galaxy_td = FrequencySeries(A_data, fs=freqs, name="A").ts.ifft(dt=self.dt)
        model_td = galaxy_td + mbhb_td
    
        raw_td = FrequencySeries(self.raw_data.A.values, fs=self.raw_data.f.values, name="A").ts.ifft(dt=self.dt)
        residual_td = raw_td - model_td
    
        _, residual_psd = scipy.signal.welch(residual_td, fs=1.0 / self.dt, window="hann", nperseg=256 * 256)
        _, galaxy_psd = scipy.signal.welch(galaxy_td, fs=1.0 / self.dt, window="hann", nperseg=256 * 256)
    
        noise_psd = gb.apc_l2it_noise_model(self.f_raw, option="A")
    
        return {"residual": residual_psd,
                "frequencies": self.f_raw,
                "noise": noise_psd,
                "galaxy": galaxy_psd,
                "raw": self.raw_psd,
                "raw_T": self.raw_T_psd}

                
    def plot_team_residual_psd(self, team_name, result):
        """
        Generate and save a PSD comparison plot for a given team.

        Parameters
        ----------
        team_name : str
            Name of the team.
        result : dict
            Dictionary returned by get_team_residual_psd.
        """
        residual = result["residual"]
        galaxy = result["galaxy"]
        raw = result["raw"]
        raw_T = result["raw_T"]
        noise_model = result["noise"]  
        color_model, color_residual = self.colors[team_name]
        fig, ax = plt.subplots(1, 1, figsize=(14, 8), dpi=300)
        ax.loglog(self.f_raw, self.raw_psd, color="grey", label="raw data")
        ax.loglog(self.f_raw, self.raw_T_psd, color="tab:blue", label="raw data T")
        ax.loglog(self.f_raw, self.res_psd, color='Tab:orange', label='input noise')
        ax.loglog(self.f_raw, galaxy, color=color_model, label="galaxy " + team_name)
        ax.loglog(self.f_raw, residual, color=color_residual, label="residual " + team_name)
        ax.loglog(self.f_raw, self.mbhb_psd, color="purple", label="MBHB")
        ax.plot(self.frequencies, noise_model, color="k", lw=2, label="noise model")
        ax.set_xlim(1e-5, 1e-1)
        ax.set_ylim(1e-44, 1e-37)
        ax.set_xlabel("Frequency [Hz]", fontsize=14)
        ax.set_ylabel("TDI |A|", fontsize=14)
        ax.legend(loc="upper left", fontsize=12)
        ax.grid(True, which="both", ls="-", alpha=0.5)
        plt.tight_layout()
        save_path = os.path.join(self.figure_folder, f"{team_name}_residualTDI.png")
        plt.savefig(save_path)
        save_path = os.path.join(self.figure_folder, f"{team_name}_residualTDI.pdf")
        plt.savefig(save_path)
        if self.close: plt.close()

    def plot_sangria_psds(self, output_path):
        """
        Plot and save the PSD decomposition of Sangria injected components.

        This function uses attributes initialized by compute_sangria_components().
        It visualizes the raw data, channel T, MBHB, each injected galaxy population (DGB, VGB, IGB),
        the analytical input noise model, and the residual noise defined as
        raw - MBHB - DGB - VGB - IGB.

        Parameters
        ----------
        output_path : str
            Full path (without extension) for saving the PNG and PDF figures.
        """
        fig, ax = plt.subplots(1, 1, figsize=(14, 8), dpi=300)
        ax.loglog(self.f_raw, self.raw_psd, color="grey", label="raw data")
        ax.loglog(self.f_raw, self.raw_T_psd, color="tab:blue", label="raw data T")
        ax.loglog(self.f_raw, self.res_psd, color="tab:orange", label="input noise")
        ax.loglog(self.f_raw, self.dgb_psd, color="green", label="sangria dgb")
        ax.loglog(self.f_raw, self.igb_psd, color="red", label="sangria igb")
        ax.loglog(self.f_raw, self.vgb_psd, color="tab:purple", label="sangria vgb")
        ax.loglog(self.f_raw, self.mbhb_psd, color="blue", label="MBHB")
        ax.loglog(self.frequencies, self.get_input_noise(self.frequencies), ls="--", color="k", label=r"Input Noise $A$")

        ax.set_xlim(1e-5, 1e-1)
        ax.set_ylim(1e-44, 1e-37)
        ax.set_xlabel("Frequency [Hz]")
        ax.set_ylabel("TDI |A|")
        ax.legend(loc="upper left", fontsize=12)
        ax.grid(True, which="both", ls="-", alpha=0.5)
        plt.tight_layout()
        plt.savefig(output_path + ".png")
        plt.savefig(output_path + ".pdf")
        if self.close: plt.close()


    def plot_full_residual_dashboard(self, results_dict, gb_dict, output_path):
        """
        Generate a full figure with N+2 subplots (N submissions), showing:
        - One subplot per team: raw data, T channel, residual, galaxy, noise model.
        - One shared subplot for all noise models and input noise comparison.
        - One shared subplot for Sangria injected components (DGB, VGB, IGB, MBHB).

        Parameters
        ----------
        results_dict : dict
            Dictionary of per-team PSD results.
        gb_dict : dict
            Dictionary of GBEval objects per team.
        output_path : str
            Full path (without extension) to save the figure.
        """
        n = len(results_dict)
        fig, axs = plt.subplots(n + 2, 1, figsize=(10, 3 * (n + 2)), dpi=300, sharex=True)

        for i, (team_name, data) in enumerate(results_dict.items()):
            ax = axs[i]
            res_color, gal_color = self.colors.get(team_name, ("black", "orange"))
            f = data["frequencies"]

            ax.loglog(f, data["raw"], color="grey", label="raw data")
            ax.loglog(f, data["raw_T"], color="tab:blue", label="raw data T")
            ax.loglog(f, data["residual"], color=res_color, label="residual")
            ax.loglog(f, data["galaxy"], color=gal_color, label="galaxy")
            ax.plot(f, gb_dict[team_name].noise(f), color="black", lw=2, label="noise model")
            ax.set_title(team_name)
            ax.set_xlim(1e-5, 1e-1)
            ax.set_ylim(1e-44, 1e-37)
            ax.grid(True, which="both", ls="-", alpha=0.5)
            if i == 0:
                ax.legend(loc="upper right", fontsize=8)

        ax_noise = axs[n]
        ax_noise.loglog(self.f_raw, self.raw_T_psd, color="lightgrey", label="raw data T")
        ax_noise.loglog(self.f_raw, self.get_input_noise(self.f_raw), ls="--", color="brown", label=r"Input Noise $A$")
        for team_name, gb in gb_dict.items():
            ax_noise.plot(self.f_raw, gb.noise(self.f_raw), label=f"noise model {team_name}")
        ax_noise.set_title("Noise models vs Input Noise")
        ax_noise.set_ylim(1e-44, 1e-37)
        ax_noise.grid(True, which="both", ls="-", alpha=0.5)
        ax_noise.legend(loc="upper right", fontsize=8)

        ax_inj = axs[n + 1]
        ax_inj.loglog(self.f_raw, self.dgb_psd, color="green", label="sangria dgb")
        ax_inj.loglog(self.f_raw, self.igb_psd, color="red", label="sangria igb")
        ax_inj.loglog(self.f_raw, self.vgb_psd, color="tab:purple", label="sangria vgb")
        ax_inj.loglog(self.f_raw, self.mbhb_psd, color="blue", label="MBHB")
        ax_inj.loglog(self.f_raw, self.get_input_noise(self.f_raw), ls="--", color="brown", label=r"Input Noise $A$")
        ax_inj.set_title("Sangria Injected Components")
        ax_inj.set_xlabel("Frequency [Hz]")
        ax_inj.set_ylim(1e-44, 1e-37)
        ax_inj.grid(True, which="both", ls="-", alpha=0.5)
        ax_inj.legend(loc="upper right", fontsize=8)

        fig.text(0.04, 0.5, "TDI |A|", va="center", rotation="vertical")
        plt.tight_layout()
        plt.savefig(output_path + ".png")
        plt.savefig(output_path + ".pdf")
        if self.close: plt.close()

    def plot_full_residual_dashboard(self, results_dict, gb_dict, output_path):
        """
        Generate a full summary figure with residual PSDs by team and global comparisons.

        Layout:
        - Residuals: one subplot per team, arranged in a grid (2 per row).
        - Noise models subplot.
        - Injected components subplot (DGB, VGB, IGB, MBHB).

        Parameters
        ----------
        results_dict : dict
            Dictionary of per-team PSD results.
        gb_dict : dict
            Dictionary of GBEval objects per team.
        output_path : str
            Full path (without extension) to save the figure.
        """
        n_teams = len(results_dict)
        cols = 2
        rows = int(np.ceil(n_teams / cols))

        fig = plt.figure(figsize=(12, 4 * (rows + 2)), dpi=300, constrained_layout=True)
        gs = fig.add_gridspec(rows + 2, cols)

        team_names = list(results_dict.keys())
        for idx, team_name in enumerate(team_names):
            row, col = divmod(idx, cols)
            ax = fig.add_subplot(gs[row, col])
            data = results_dict[team_name]
            gal_color, res_color = self.colors[team_name]
            f = data["frequencies"]

            ax.loglog(f, data["raw"], color="grey", label="raw data")
            ax.loglog(f, data["raw_T"], color="tab:blue", label="raw data T")
            ax.loglog(f, data["galaxy"], color=gal_color, label="galaxy")
            ax.loglog(f, data["residual"], color=res_color, label="residual")
            ax.plot(f, gb_dict[team_name].noise(f), color="black", lw=2, label="noise model")
            ax.set_title(f"{team_name}")
            ax.set_xlim(1e-5, 1e-1)
            ax.set_ylim(1e-44, 1e-37)
            ax.set_xlabel("Frequency [Hz]")
            ax.set_ylabel("TDI |A|")
            ax.grid(True, which="both", ls="-", alpha=0.5)
            ax.legend(loc="upper left", fontsize=8)

        if n_teams % cols != 0:
            fig.add_subplot(gs[rows - 1, 1]).axis("off")

        ax_noise = fig.add_subplot(gs[rows, :])
        ax_noise.loglog(self.f_raw, self.raw_T_psd, color="lightgrey", label="raw data T")
        ax_noise.loglog(self.f_raw, self.get_input_noise(self.f_raw), ls="--", color="k", label=r"Input Noise $A$")
        for team_name, gb in gb_dict.items():
            ax_noise.plot(self.f_raw, gb.noise(self.f_raw), label=f"noise model {team_name}")
        ax_noise.set_title("Noise Models vs Input Noise")
        ax_noise.set_ylabel("TDI |A|")
        ax_noise.set_xlabel("Frequency [Hz]")
        ax_noise.set_xlim(1e-5, 1e-1)
        ax_noise.set_ylim(1e-44, 1e-37)
        ax_noise.grid(True, which="both", ls="-", alpha=0.5)
        ax_noise.legend(loc="upper left", fontsize=8)

        ax_inj = fig.add_subplot(gs[rows + 1, :])
        ax_inj.loglog(self.f_raw, self.dgb_psd, color="green", label="sangria dgb")
        ax_inj.loglog(self.f_raw, self.igb_psd, color="red", label="sangria igb")
        ax_inj.loglog(self.f_raw, self.vgb_psd, color="tab:purple", label="sangria vgb")
        ax_inj.loglog(self.f_raw, self.mbhb_psd, color="blue", label="MBHB")
        ax_inj.loglog(self.f_raw, self.get_input_noise(self.f_raw), ls="--", color="k", label=r"Input Noise $A$")
        ax_inj.set_title("Injected Components – Sangria")
        ax_inj.set_xlabel("Frequency [Hz]")
        ax_inj.set_ylabel("TDI |A|")
        ax_inj.set_xlim(1e-5, 1e-1)
        ax_inj.set_ylim(1e-44, 1e-37)
        ax_inj.grid(True, which="both", ls="-", alpha=0.5)
        ax_inj.legend(loc="upper left", fontsize=8)

        plt.savefig(output_path + ".png")
        plt.savefig(output_path + ".pdf")
        if self.close: plt.close()

    def plot_candidate_frequency_match(self, gb, candidate, oversample=4, save_path=None):
        """
        Plot the submitted and observed A, E, and T waveforms in the frequency domain,
        restricted to the frequency band where the candidate signal is non-zero.
    
        Parameters
        ----------
        gb : GBEval
            The GBEval object providing get_AE and team name for the candidate.
        candidate : np.record
            A single source from gb.sub_cat.
        oversample : int, optional
            Oversampling factor for the waveform generation (default is 4).
        save_path : str or None, optional
            If set, saves the figure at the given base path as .png and .pdf.
    
        Returns
        -------
        None
        """

        team_name = gb.team
        A_model, E_model = gb.get_AE(candidate, oversample=oversample)
        A_obs = self.raw_data.A
        E_obs = self.raw_data.E
        T_obs = self.raw_data.T
    
        nonzero = A_model.values != 0
        if not np.any(nonzero):
            raise ValueError("Candidate A-channel is entirely zero.")
    
        fmin = A_model.f[nonzero][0]
        fmax = A_model.f[nonzero][-1]
        mask = (A_obs.f >= fmin) & (A_obs.f <= fmax)
    
        fig, axs = plt.subplots(3, 1, figsize=(18, 10))
    
        axs[0].loglog(A_obs.f[mask], np.abs(A_obs.values[mask]), label="Observed |A|", color="gray")
        axs[0].loglog(A_model.f, np.abs(A_model.values), label="Submitted |A|", color="red")
        axs[0].set_title(f"A-channel: Observed vs Submitted ({team_name})")
        axs[0].set_xlabel("Frequency [Hz]")
        axs[0].set_ylabel("|A(f)|")
        axs[0].legend()
        axs[0].grid(True)
    
        axs[1].loglog(E_obs.f[mask], np.abs(E_obs.values[mask]), label="Observed |E|", color="gray")
        axs[1].loglog(E_model.f, np.abs(E_model.values), label="Submitted |E|", color="blue")
        axs[1].set_title(f"E-channel: Observed vs Submitted ({team_name})")
        axs[1].set_xlabel("Frequency [Hz]")
        axs[1].set_ylabel("|E(f)|")
        axs[1].legend()
        axs[1].grid(True)
    
        axs[2].loglog(T_obs.f[mask], np.abs(T_obs.values[mask]), label="Observed |T|", color="gray")
        axs[2].set_title(f"T-channel: Observed only ({team_name})")
        axs[2].set_xlabel("Frequency [Hz]")
        axs[2].set_ylabel("|T(f)|")
        axs[2].legend()
        axs[2].grid(True)
    
        plt.tight_layout()
        if save_path:
            fig.savefig(f"{save_path}.png")
            fig.savefig(f"{save_path}.pdf")
        plt.show()

    def plot_kmin_buffer_alignment(self, A_model, E_model, save_path=None):
        """
        Plot A and E channel model data and compare with their insertion into
        a global buffer using A.attrs["kmin"] for index alignment.
    
        Parameters
        ----------
        A_model : FrequencySeries
            A-channel model for a single source.
        E_model : FrequencySeries
            E-channel model for a single source.
        save_path : str or None
            If provided, saves the figure as .png and .pdf at the given base path.
        """
        T = len(self.raw_data.A.ts.ifft(dt=self.dt))
        freqs = np.fft.rfftfreq(T, d=self.dt)
        kmin = A_model.attrs["kmin"]
        A_buffer = np.zeros(len(freqs), dtype=np.complex128)
        E_buffer = np.zeros(len(freqs), dtype=np.complex128)
    
        A_buffer[kmin:kmin + len(A_model.values)] += A_model.values
        E_buffer[kmin:kmin + len(E_model.values)] += E_model.values
    
        fig, axs = plt.subplots(2, 1, figsize=(12, 6))
    
        axs[0].plot(freqs[kmin:kmin + len(A_model.values)], np.abs(A_model.values), label="|A_model|", color="red")
        axs[0].plot(freqs[kmin:kmin + len(A_model.values)], np.abs(A_buffer[kmin:kmin + len(A_model.values)]), linestyle="--", label="|A_buffer[kmin]|", color="gray")
        axs[0].set_title("A-channel: Model vs Buffer")
        axs[0].legend()
        axs[0].grid(True)
    
        axs[1].plot(freqs[kmin:kmin + len(E_model.values)], np.abs(E_model.values), label="|E_model|", color="blue")
        axs[1].plot(freqs[kmin:kmin + len(E_model.values)], np.abs(E_buffer[kmin:kmin + len(E_model.values)]), linestyle="--", label="|E_buffer[kmin]|", color="gray")
        axs[1].set_title("E-channel: Model vs Buffer")
        axs[1].legend()
        axs[1].grid(True)
    
        plt.tight_layout()
        if save_path:
            fig.savefig(f"{save_path}.png")
            fig.savefig(f"{save_path}.pdf")
        plt.show()

    def plot_kmin_buffer_alignment(self, A_model, E_model, save_path=None):
        """
        Plot A and E channel model data and compare with their insertion into
        a global buffer using A.attrs["kmin"] for index alignment. Also includes
        raw observational data for visual comparison.
    
        Parameters
        ----------
        A_model : FrequencySeries
            A-channel model for a single source.
        E_model : FrequencySeries
            E-channel model for a single source.
        save_path : str or None
            If provided, saves the figure as .png and .pdf at the given base path.
        """
        T = len(self.raw_data.A.ts.ifft(dt=self.dt))
        freqs = np.fft.rfftfreq(T, d=self.dt)
        kmin = A_model.attrs["kmin"]
        A_buffer = np.zeros(len(freqs), dtype=np.complex128)
        E_buffer = np.zeros(len(freqs), dtype=np.complex128)
    
        A_buffer[kmin:kmin + len(A_model.values)] += A_model.values
        E_buffer[kmin:kmin + len(E_model.values)] += E_model.values
    
        A_obs = self.raw_data.A
        E_obs = self.raw_data.E
    
        fig, axs = plt.subplots(2, 1, figsize=(12, 6))
    
        axs[0].plot(freqs[kmin:kmin + len(A_model.values)], np.abs(A_model.values), label="|A_model|", color="red")
        axs[0].plot(freqs[kmin:kmin + len(A_model.values)], np.abs(A_buffer[kmin:kmin + len(A_model.values)]), linestyle="--", label="|A_buffer[kmin]|", color="gray")
        axs[0].plot(A_obs.f[kmin:kmin + len(A_model.values)], np.abs(A_obs.values[kmin:kmin + len(A_model.values)]), label="|A_obs|", color="black", alpha=0.4)
        axs[0].set_title("A-channel: Model vs Buffer vs Obs")
        axs[0].legend()
        axs[0].grid(True)
    
        axs[1].plot(freqs[kmin:kmin + len(E_model.values)], np.abs(E_model.values), label="|E_model|", color="blue")
        axs[1].plot(freqs[kmin:kmin + len(E_model.values)], np.abs(E_buffer[kmin:kmin + len(E_model.values)]), linestyle="--", label="|E_buffer[kmin]|", color="gray")
        axs[1].plot(E_obs.f[kmin:kmin + len(E_model.values)], np.abs(E_obs.values[kmin:kmin + len(E_model.values)]), label="|E_obs|", color="black", alpha=0.4)
        axs[1].set_title("E-channel: Model vs Buffer vs Obs")
        axs[1].legend()
        axs[1].grid(True)
    
        plt.tight_layout()
        if save_path:
            fig.savefig(f"{save_path}.png")
            fig.savefig(f"{save_path}.pdf")
        plt.show()

    
    def plot_time_series_by_channel(self, output_path_prefix):
        """
        Plot time-domain signals for each TDI channel (X, A, E, T) in separate figures.
        Each figure shows the time-domain signal for the observed data (obs)
        and the injected components (DGB, VGB, IGB, MBHB) for the selected channel.

        Parameters
        ----------
        output_path_prefix : str
            The prefix for output paths where the figures will be saved.
        """
        dt = self.dt
        n = len(self.obs.A.values)
        time = np.arange(n) * dt / (60 * 60 * 24)
        """
        fig_X, ax_X = plt.subplots(figsize=(14, 8), dpi=300)
        ax_X.plot(time, self.obsX.X.values, color="black", alpha=0.4, label="Instrumental")
        ax_X.plot(time, self.dgbX.X.values, color="green", label="DGB")
        ax_X.plot(time, self.vgbX.X.values, color="tab:blue", label="VGB")
        ax_X.plot(time, self.igbX.X.values, color="red", label="IGB")
        ax_X.plot(time, self.mbhbX.X.values, color="purple", label="MBHB")
        ax_X.set_xlabel("Time [days]")
        ax_X.set_ylabel("X - TDI strain")
        ax_X.legend(loc="upper right")
        ax_X.grid(True, ls="--", alpha=0.3)
        plt.tight_layout()
        fig_X.savefig(f"{output_path_prefix}_X.png")
        fig_X.savefig(f"{output_path_prefix}_X.pdf")
        plt.close(fig_X)

        fig_A, ax_A = plt.subplots(figsize=(14, 8), dpi=300)
        ax_A.plot(time, self.obs.A.values, color="black", alpha=0.4, label="Instrumental")
        ax_A.plot(time, self.dgb.A.values, color="green", label="DGB")
        ax_A.plot(time, self.vgb.A.values, color="tab:blue", label="VGB")
        ax_A.plot(time, self.igb.A.values, color="red", label="IGB")
        ax_A.plot(time, self.mbhb.A.values, color="purple", label="MBHB")
        ax_A.set_xlabel("Time [days]")
        ax_A.set_ylabel("A - TDI strain")
        ax_A.legend(loc="upper right")
        ax_A.grid(True, ls="--", alpha=0.3)
        plt.tight_layout()
        fig_A.savefig(f"{output_path_prefix}_A.png")
        fig_A.savefig(f"{output_path_prefix}_A.pdf")
        plt.close(fig_A)

        fig_E, ax_E = plt.subplots(figsize=(14, 8), dpi=300)
        ax_E.plot(time, self.obs.E.values, color="black", alpha=0.4, label="Instrumental")
        ax_E.plot(time, self.dgb.E.values, color="green", label="DGB")
        ax_E.plot(time, self.vgb.E.values, color="tab:blue", label="VGB")
        ax_E.plot(time, self.igb.E.values, color="red", label="IGB")
        ax_E.plot(time, self.mbhb.E.values, color="purple", label="MBHB")
        ax_E.set_xlabel("Time [days]")
        ax_E.set_ylabel("E - TDI strain")
        ax_E.legend(loc="upper right")
        ax_E.grid(True, ls="--", alpha=0.3)
        plt.tight_layout()
        fig_E.savefig(f"{output_path_prefix}_E.png")
        fig_E.savefig(f"{output_path_prefix}_E.pdf")
        plt.close(fig_E)
        """
        fig_T, ax_T = plt.subplots(figsize=(14, 8))
        ax_T.plot(time, self.obs.T.values, color="black", alpha=0.4, label="Instrumental")
        ax_T.plot(time, self.dgb.T.values, color="green", label="DGB")
        ax_T.plot(time, self.vgb.T.values, color="tab:blue", label="VGB")
        ax_T.plot(time, self.igb.T.values, color="red", label="IGB")
        ax_T.plot(time, self.mbhb.T.values, color="purple", label="MBHB")
        ax_T.set_xlabel("Time [days]")
        ax_T.set_ylabel("T - TDI strain")
        ax_T.legend(loc="upper right")
        ax_T.grid(True, ls="--", alpha=0.3)
        plt.tight_layout()
        fig_T.savefig(f"{output_path_prefix}_T.png")
        fig_T.savefig(f"{output_path_prefix}_T.pdf")
        if self.close: plt.close(fig_T)
        
    def plot_time_series_all_channels(self, output_path):
        """
        Plot all TDI channels (X, A, E, T) in a single figure with 4 vertical subplots.
        Each subplot shows the time-domain signal for obs, DGB, VGB, IGB, and MBHB.

        Parameters
        ----------
        output_path : str
            Full path (without extension) where the PNG and PDF will be saved.
        """

        dt = self.dt
        n = len(self.obs.A.values)
        time = np.arange(n) * dt / (60 * 60 * 24)

        fig, axs = plt.subplots(4, 1, figsize=(14, 16), sharex=True)

        axs[0].plot(time, self.obsX.X.values, color="black", alpha=0.4, label="Instrumental")
        axs[0].plot(time, self.dgbX.X.values, color="green", label="DGB")
        axs[0].plot(time, self.vgbX.X.values, color="tab:blue", label="VGB")
        axs[0].plot(time, self.igbX.X.values, color="red", label="IGB")
        axs[0].plot(time, self.mbhbX.X.values, color="purple", label="MBHB")
        axs[0].set_ylabel("X - TDI strain")
        axs[0].legend(loc="upper right")
        axs[0].grid(True, ls="--", alpha=0.3)

        axs[1].plot(time, self.obs.A.values, color="black", alpha=0.4)
        axs[1].plot(time, self.dgb.A.values, color="green")
        axs[1].plot(time, self.vgb.A.values, color="tab:blue")
        axs[1].plot(time, self.igb.A.values, color="red")
        axs[1].plot(time, self.mbhb.A.values, color="purple")
        axs[1].set_ylabel("A - TDI strain")
        axs[1].grid(True, ls="--", alpha=0.3)

        axs[2].plot(time, self.obs.E.values, color="black", alpha=0.4)
        axs[2].plot(time, self.dgb.E.values, color="green")
        axs[2].plot(time, self.vgb.E.values, color="tab:blue")
        axs[2].plot(time, self.igb.E.values, color="red")
        axs[2].plot(time, self.mbhb.E.values, color="purple")
        axs[2].set_ylabel("E - TDI strain")
        axs[2].grid(True, ls="--", alpha=0.3)

        axs[3].plot(time, self.obs.T.values, color="black", alpha=0.4)
        axs[3].plot(time, self.dgb.T.values, color="green")
        axs[3].plot(time, self.vgb.T.values, color="tab:blue")
        axs[3].plot(time, self.igb.T.values, color="red")
        axs[3].plot(time, self.mbhb.T.values, color="purple")
        axs[3].set_ylabel("T - TDI strain")
        axs[3].set_xlabel("Time [days]")
        axs[3].grid(True, ls="--", alpha=0.3)

        plt.tight_layout()
        plt.savefig(output_path + ".png")
        plt.savefig(output_path + ".pdf")
        if self.close: plt.close()        
        
    def plot_erebor_noise_with_uncertainty(self, gb, noise_file, output_path, N=10000):
        """
        Plot the Erebor noise model with median and 90% credible interval,
        using only the N last MCMC samples, and validating all parameters.
        Also plots instrument and galactic components with same percentile logic.
    
        Parameters
        ----------
        gb : GBEval
            GBEval object initialized for Erebor.
        noise_file : str
            Path to the Erebor PSD HDF5 file.
        output_path : str
            Path prefix to save the figure (PNG and PDF).
        N : int, optional
            Number of last samples to use. Default is 10000.
    
        Returns
        -------
        None
        """
    
        frequencies = self.frequencies
    
        with h5py.File(noise_file, "r") as f:
            psd_chain = f["mcmc/chain/psd"][:, :, :, 0, :]
            gal_chain = f["mcmc/chain/galfor"][:, :, :, 0, :]
    
        psd = psd_chain.reshape(-1, psd_chain.shape[-1])
        gal = gal_chain.reshape(-1, gal_chain.shape[-1])
        psd = psd[~np.isnan(psd).any(axis=1)]
        gal = gal[~np.isnan(gal).any(axis=1)]
        psd = psd[N:]
        gal = gal[N:]
    
        def safe_quantile(data, q):
            valid = np.all(data > 0, axis=1)
            data = data[valid]
            if len(data) == 0:
                return np.full(data.shape[1], np.nan)
            return np.percentile(data, q, axis=0)
    
        q_psd_lo = safe_quantile(psd, 5)
        q_psd_med = safe_quantile(psd, 50)
        q_psd_hi = safe_quantile(psd, 95)
        q_gal_lo = safe_quantile(gal, 5)
        q_gal_med = safe_quantile(gal, 50)
        q_gal_hi = safe_quantile(gal, 95)
    
        def eval_model(p):
            return gb.erebor_noise_model(p, frequencies)
    
        p_lo = np.concatenate([q_psd_lo, q_gal_lo])
        p_med = np.concatenate([q_psd_med, q_gal_med])
        p_hi = np.concatenate([q_psd_hi, q_gal_hi])
    
        p_instr_lo = np.concatenate([q_psd_lo, np.zeros(5)])
        p_instr_med = np.concatenate([q_psd_med, np.zeros(5)])
        p_instr_hi = np.concatenate([q_psd_hi, np.zeros(5)])
    
        p_gal_lo = np.concatenate([np.zeros(4), q_gal_lo])
        p_gal_med = np.concatenate([np.zeros(4), q_gal_med])
        p_gal_hi = np.concatenate([np.zeros(4), q_gal_hi])
    
        psd_lo = eval_model(p_lo)
        psd_med = eval_model(p_med)
        psd_hi = eval_model(p_hi)
    
        psd_instr_lo = eval_model(p_instr_lo)
        psd_instr_med = eval_model(p_instr_med)
        psd_instr_hi = eval_model(p_instr_hi)
    
        psd_gal_lo = eval_model(p_gal_lo)
        psd_gal_med = eval_model(p_gal_med)
        psd_gal_hi = eval_model(p_gal_hi)
    
        ymin = np.min([
            psd_lo.min(), psd_med.min(), psd_hi.min(),
            psd_instr_lo.min(), psd_instr_med.min(), psd_instr_hi.min(),
            psd_gal_lo.min(), psd_gal_med.min(), psd_gal_hi.min()
        ])
        ymax = np.max([
            psd_lo.max(), psd_med.max(), psd_hi.max(),
            psd_instr_lo.max(), psd_instr_med.max(), psd_instr_hi.max(),
            psd_gal_lo.max(), psd_gal_med.max(), psd_gal_hi.max()
        ])
        if ymin <= 0:
            ymin = 1e-45
    
        fig, ax = plt.subplots(figsize=(10, 6), dpi=300)
    
        ax.plot(frequencies, psd_lo, color="orange", ls="--", lw=1, label="5% bound")
        ax.plot(frequencies, psd_hi, color="orange", ls="--", lw=1, label="95% bound")
        ax.plot(frequencies, psd_med, color="red", lw=2, label="Erebor PSD (median)")
        ax.fill_between(frequencies, psd_lo, psd_hi, color="orange", alpha=0.3, label="90% interval")
    
        ax.plot(frequencies, psd_instr_lo, color="blue", ls="--", lw=1)
        ax.plot(frequencies, psd_instr_hi, color="blue", ls="--", lw=1)
        ax.plot(frequencies, psd_instr_med, color="blue", lw=1.5, label="Instrument (median)")
        ax.fill_between(frequencies, psd_instr_lo, psd_instr_hi, color="blue", alpha=0.2)
    
        ax.plot(frequencies, psd_gal_lo, color="green", ls="--", lw=1)
        ax.plot(frequencies, psd_gal_hi, color="green", ls="--", lw=1)
        ax.plot(frequencies, psd_gal_med, color="green", lw=1.5, label="Galaxy (median)")
        ax.fill_between(frequencies, psd_gal_lo, psd_gal_hi, color="green", alpha=0.2)
    
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(1e-5, 1e-1)
        ax.set_ylim(ymin / 5, ymax * 5)
        ax.set_xlabel("Frequency [Hz]")
        ax.set_ylabel("PSD")
        ax.set_title("Erebor noise model with 90% credible interval")
        ax.grid(True, which="both", ls="--", alpha=0.4)
        ax.legend()
        plt.tight_layout()
        plt.savefig(output_path + ".png")
        plt.savefig(output_path + ".pdf")
        if self.close:
            plt.close()


    def plot_erebor_corner_chains(self, noise_file, output_path_prefix, N=10000):
        """
        Generate and save corner plots for Erebor noise model parameters,
        using the N first samples directly, log-transforming only relevant parameters,
        and displaying scientific grids.
    
        Parameters
        ----------
        noise_file : str
            Path to the Erebor PSD HDF5 file.
        output_path_prefix : str
            Output path prefix (without extension) for PNG and PDF files.
        N : int, optional
            Number of first samples to use. Default is 10000.
    
        Returns
        -------
        None
        """
    
        with h5py.File(noise_file, "r") as f:
            psd_raw = f["mcmc/chain/psd"]
            gal_raw = f["mcmc/chain/galfor"]
    
            nwalkers, ntemps, nsteps, _, ndim_psd = psd_raw.shape
            _, _, _, _, ndim_gal = gal_raw.shape
    
            total = nwalkers * ntemps * nsteps
            if N > total:
                raise ValueError(f"Requested N={N} exceeds total samples ({total}) in chain")
    
            psd_flat = psd_raw[:, :, :, 0, :].reshape(-1, ndim_psd)[:N]
            gal_flat = gal_raw[:, :, :, 0, :].reshape(-1, ndim_gal)[:N]

        psd_flat = psd_flat[~np.isnan(psd_flat).any(axis=1)]
        gal_flat = gal_flat[~np.isnan(gal_flat).any(axis=1)]
    
        psd_log = np.where(psd_flat > 0, np.log10(psd_flat), np.nan)
    
        gal_log = gal_flat.copy()
        gal_log[:, 0] = np.where(gal_log[:, 0] > 0, np.log10(gal_log[:, 0]), np.nan)
        gal_log[:, 2] = np.where(gal_log[:, 2] > 0, np.log10(gal_log[:, 2]), np.nan)
        gal_log[:, 4] = np.where(gal_log[:, 4] > 0, np.log10(gal_log[:, 4]), np.nan)
    
        psd_log = psd_log[~np.isnan(psd_log).any(axis=1)]
        gal_log = gal_log[~np.isnan(gal_log).any(axis=1)]
    
        labels_psd = [
            r"log$_{10}(\sqrt{S_\mathrm{oms}^A})$",
            r"log$_{10}(\sqrt{S_\mathrm{acc}^A})$",
            r"log$_{10}(\sqrt{S_\mathrm{oms}^E})$",
            r"log$_{10}(\sqrt{S_\mathrm{acc}^E})$"
        ]
        labels_gal = [
            r"log$_{10}(A_\mathrm{fg})$",
            r"$\alpha$",
            r"log$_{10}(f_k)$",
            r"$s_1$",
            r"log$_{10}(s_2)$"
        ]
    
        fig_psd = corner.corner(psd_log, labels=labels_psd, show_titles=True,
                                title_fmt=".2f", color="darkred")
        for ax in fig_psd.get_axes():
            ax.grid(True, ls="--", alpha=0.4)
        fig_psd.suptitle("Posterior: Instrumental PSD Parameters (log scale)", fontsize=14)
        fig_psd.savefig(output_path_prefix + "_psd.png")
        fig_psd.savefig(output_path_prefix + "_psd.pdf")
        if self.close:
            plt.close(fig_psd)
    
        fig_gal = corner.corner(gal_log, labels=labels_gal, show_titles=True,
                                title_fmt=".2f", color="darkblue")
        for ax in fig_gal.get_axes():
            ax.grid(True, ls="--", alpha=0.4)
        fig_gal.suptitle("Posterior: Galactic Foreground Parameters (log scale)", fontsize=14)
        fig_gal.savefig(output_path_prefix + "_galfor.png")
        fig_gal.savefig(output_path_prefix + "_galfor.pdf")
        if self.close:
            plt.close(fig_gal)

    def block_average(self, trace, N):
        """
        Block average an MCMC trace.
    
        Parameters
        ----------
        trace : ndarray
            Chain of shape (n_steps, n_params).
        N : int
            Block size.
    
        Returns
        -------
        ndarray
            Averaged trace of shape (n_blocks, n_params).
        """
        n_steps, n_params = trace.shape
        n_blocks = n_steps // N
        trace = trace[:n_blocks * N]
        return trace.reshape(n_blocks, N, n_params).mean(axis=1)

    def plot_erebor_corner_chains_range(self, noise_file, output_path_prefix, N=100, i_min=0, i_max=None):
        """
        Generate corner plots for Erebor noise parameters using block-averaged MCMC data
        from the specified index range and block size N.
    
        Parameters
        ----------
        noise_file : str
            Path to the Erebor PSD HDF5 file.
        output_path_prefix : str
            Output path prefix (without extension) for PNG and PDF files.
        N : int
            Block size for averaging.
        i_min : int
            Minimum index for slicing.
        i_max : int or None
            Maximum index for slicing (exclusive). If None, use full length.
        """
        with h5py.File(noise_file, "r") as f:
            psd_raw = f["mcmc/chain/psd"]
            gal_raw = f["mcmc/chain/galfor"]
            psd = psd_raw[:, :, :, 0, :].reshape(-1, psd_raw.shape[-1])
            gal = gal_raw[:, :, :, 0, :].reshape(-1, gal_raw.shape[-1])
    
        psd = psd[i_min:i_max]
        gal = gal[i_min:i_max]
        psd = psd[~np.isnan(psd).any(axis=1)]
        gal = gal[~np.isnan(gal).any(axis=1)]
    
        psd_avg = self.block_average(psd, N)
        gal_avg = self.block_average(gal, N)
    
        psd_log = np.where(psd_avg > 0, np.log10(psd_avg), np.nan)
        gal_log = gal_avg.copy()
        gal_log[:, 0] = np.where(gal_log[:, 0] > 0, np.log10(gal_log[:, 0]), np.nan)
        gal_log[:, 2] = np.where(gal_log[:, 2] > 0, np.log10(gal_log[:, 2]), np.nan)
        gal_log[:, 4] = np.where(gal_log[:, 4] > 0, np.log10(gal_log[:, 4]), np.nan)
    
        psd_log = psd_log[~np.isnan(psd_log).any(axis=1)]
        gal_log = gal_log[~np.isnan(gal_log).any(axis=1)]
    
        if psd_log.shape[0] <= psd_log.shape[1]:
            raise ValueError(f"Too few PSD samples for corner plot: shape={psd_log.shape}")
        if gal_log.shape[0] <= gal_log.shape[1]:
            raise ValueError(f"Too few Galactic samples for corner plot: shape={gal_log.shape}")
    
        labels_psd = [
            r"log$_{10}(\sqrt{S_\mathrm{oms}^A})$",
            r"log$_{10}(\sqrt{S_\mathrm{acc}^A})$",
            r"log$_{10}(\sqrt{S_\mathrm{oms}^E})$",
            r"log$_{10}(\sqrt{S_\mathrm{acc}^E})$"
        ]
        labels_gal = [
            r"log$_{10}(A_\mathrm{fg})$",
            r"$\alpha$",
            r"log$_{10}(f_k)$",
            r"$s_1$",
            r"log$_{10}(s_2)$"
        ]
    
        fig_psd = corner.corner(psd_log, labels=labels_psd, show_titles=True, title_fmt=".2f", color="darkred")
        for ax in fig_psd.get_axes():
            ax.grid(True, ls="--", alpha=0.4)
        fig_psd.suptitle("Posterior: Instrumental PSD Parameters (log scale)", fontsize=14)
        fig_psd.savefig(output_path_prefix + "_psd.png")
        fig_psd.savefig(output_path_prefix + "_psd.pdf")
        if self.close:
            plt.close(fig_psd)
    
        fig_gal = corner.corner(gal_log, labels=labels_gal, show_titles=True, title_fmt=".2f", color="darkblue")
        for ax in fig_gal.get_axes():
            ax.grid(True, ls="--", alpha=0.4)
        fig_gal.suptitle("Posterior: Galactic Foreground Parameters (log scale)", fontsize=14)
        fig_gal.savefig(output_path_prefix + "_galfor.png")
        fig_gal.savefig(output_path_prefix + "_galfor.pdf")
        if self.close:
            plt.close(fig_gal)


    def plot_erebor_trace_psd_and_gal(self, psd_trace, gal_trace, psd_names=None, gal_names=None, N=100, i_min=0, i_max=None):
        """
        Plot averaged Erebor MCMC traces for PSD and galactic foreground parameters,
        restricted to a given subrange before averaging. The x-axis reflects original
        MCMC iteration indices.
    
        Parameters
        ----------
        psd_trace : ndarray
            Chain of PSD parameters.
        gal_trace : ndarray
            Chain of galactic parameters.
        psd_names : list of str or None
            PSD parameter names.
        gal_names : list of str or None
            Galactic parameter names.
        N : int
            Averaging block size.
        i_min : int
            Minimum index (inclusive) in the raw trace to include.
        i_max : int or None
            Maximum index (exclusive) in the raw trace to include. If None, use all.
    
        Returns
        -------
        None
        """
        true_psd = [7.9e-12, 2.4e-15, 7.9e-12, 2.4e-15]
        true_gal = [3.3e-44, 1.2, 2.8e-3, 1763.3, 1686.3]
        psd_sub = psd_trace[i_min:i_max]
        gal_sub = gal_trace[i_min:i_max]
    
        psd_avg = self.block_average(psd_sub, N)
        gal_avg = self.block_average(gal_sub, N)
    
        x_psd = np.arange(i_min, i_min + N * psd_avg.shape[0], N)
        x_gal = np.arange(i_min, i_min + N * gal_avg.shape[0], N)
    
        if psd_names is None:
            psd_names = [f"psd {i}" for i in range(psd_avg.shape[1])]
        if gal_names is None:
            gal_names = [f"gal {i}" for i in range(gal_avg.shape[1])]
    
        n_psd = psd_avg.shape[1]
        n_gal = gal_avg.shape[1]
    
        fig, axes = plt.subplots(n_psd + n_gal, 1, figsize=(8, 2 * (n_psd + n_gal)), sharex=True)
        for i in range(n_psd):
            axes[i].plot(x_psd, psd_avg[:, i])
            axes[i].axhline(true_psd[i], color="black", ls="--", lw=1.2)
            axes[i].set_ylabel(psd_names[i])
            axes[i].grid(True, which="both", ls="--", alpha=0.4)
    
        for i in range(n_gal):
            axes[n_psd + i].plot(x_gal, gal_avg[:, i])
            axes[n_psd + i].axhline(true_gal[i], color="black", ls="--", lw=1.2)
            axes[n_psd + i].set_ylabel(gal_names[i])
            axes[n_psd + i].grid(True, which="both", ls="--", alpha=0.4)
    
        axes[-1].set_xlabel("MCMC step")
        fig.suptitle("Erebor MCMC trace (block-averaged)", fontsize=14)
        fig.tight_layout(rect=[0, 0, 1, 0.98])
        plt.show()
        if self.close:
            plt.close()
            
    def plot_erebor_noise_with_uncertainty_range(self, gb, noise_file, output_path, N=1, i_min=0, i_max=None):
        """
        Plot the Erebor noise model with median and 90% credible interval from MCMC samples,
        using a given slice and optional block-averaging. Also returns the raw traces for reuse.
    
        Parameters
        ----------
        gb : GBEval
            GBEval object initialized for Erebor.
        noise_file : str
            Path to the Erebor PSD HDF5 file.
        output_path : str
            Path prefix to save the figure (PNG and PDF).
        N : int
            Block size for averaging.
        i_min : int
            Starting index for slicing the flattened chain.
        i_max : int or None
            Ending index for slicing. If None, use full available range.
    
        Returns
        -------
        tuple
            Tuple of cleaned and optionally averaged arrays (psd_trace, gal_trace).
        """
        frequencies = self.frequencies
        with h5py.File(noise_file, "r") as f:
            psd_chain = f["mcmc/chain/psd"][:, :, :, 0, :]
            gal_chain = f["mcmc/chain/galfor"][:, :, :, 0, :]
    
        psd = psd_chain.reshape(-1, psd_chain.shape[-1])
        gal = gal_chain.reshape(-1, gal_chain.shape[-1])
        psd = psd[i_min:i_max]
        gal = gal[i_min:i_max]
        psd = psd[~np.isnan(psd).any(axis=1)]
        gal = gal[~np.isnan(gal).any(axis=1)]
    
        if N > 1:
            psd = self.block_average(psd, N)
            gal = self.block_average(gal, N)
    
        def safe_quantile(data, q):
            valid = np.all(data > 0, axis=1)
            data = data[valid]
            if len(data) == 0:
                return np.full(data.shape[1], np.nan)
            return np.percentile(data, q, axis=0)
    
        q_psd_lo = safe_quantile(psd, 5)
        q_psd_med = safe_quantile(psd, 50)
        q_psd_hi = safe_quantile(psd, 95)
        q_gal_lo = safe_quantile(gal, 5)
        q_gal_med = safe_quantile(gal, 50)
        q_gal_hi = safe_quantile(gal, 95)
    
        def eval_model(p):
            return gb.erebor_noise_model(p, frequencies)
            
        p_lo = np.concatenate([q_psd_lo, q_gal_lo])
        p_med = np.concatenate([q_psd_med, q_gal_med])
        p_hi = np.concatenate([q_psd_hi, q_gal_hi])
        p_instr_lo = np.concatenate([q_psd_lo, np.zeros(5)])
        p_instr_med = np.concatenate([q_psd_med, np.zeros(5)])
        p_instr_hi = np.concatenate([q_psd_hi, np.zeros(5)])
        p_gal_lo = np.concatenate([np.zeros(4), q_gal_lo])
        p_gal_med = np.concatenate([np.zeros(4), q_gal_med])
        p_gal_hi = np.concatenate([np.zeros(4), q_gal_hi])
        psd_lo = eval_model(p_lo)
        psd_med = eval_model(p_med)
        psd_hi = eval_model(p_hi)
        psd_instr_lo = eval_model(p_instr_lo)
        psd_instr_med = eval_model(p_instr_med)
        psd_instr_hi = eval_model(p_instr_hi)
        psd_gal_lo = eval_model(p_gal_lo)
        psd_gal_med = eval_model(p_gal_med)
        psd_gal_hi = eval_model(p_gal_hi)

        gal_true = [3.3e-44, 1.2, 2.8e-3, 1763.3, 1686.3]
        psd_true = [0.0, 0.0, 0.0, 0.0]
        p_true_total = np.concatenate([psd_true, gal_true])
        p_true_instr = np.concatenate([psd_true, np.zeros(5)])
        ymin = np.min([
            psd_lo.min(), psd_med.min(), psd_hi.min(),
            psd_instr_lo.min(), psd_instr_med.min(), psd_instr_hi.min(),
            psd_gal_lo.min(), psd_gal_med.min(), psd_gal_hi.min()
        ])
        ymax = np.max([
            psd_lo.max(), psd_med.max(), psd_hi.max(),
            psd_instr_lo.max(), psd_instr_med.max(), psd_instr_hi.max(),
            psd_gal_lo.max(), psd_gal_med.max(), psd_gal_hi.max()
        ])
        if ymin <= 0:
            ymin = 1e-45
    
        fig, ax = plt.subplots(figsize=(10, 6), dpi=300)
        ax.plot(frequencies, psd_lo, color="orange", ls="--", lw=1, label="5% bound")
        ax.plot(frequencies, psd_hi, color="orange", ls="--", lw=1, label="95% bound")
        ax.plot(frequencies, psd_med, color="red", lw=2, label="Erebor PSD (median)")
        ax.fill_between(frequencies, psd_lo, psd_hi, color="orange", alpha=0.3, label="90% interval")
        ax.plot(frequencies, psd_instr_lo, color="blue", ls="--", lw=1)
        ax.plot(frequencies, psd_instr_hi, color="blue", ls="--", lw=1)
        ax.plot(frequencies, psd_instr_med, color="blue", lw=1.5, label="Instrument (median)")
        ax.fill_between(frequencies, psd_instr_lo, psd_instr_hi, color="blue", alpha=0.2)
        ax.plot(frequencies, psd_gal_lo, color="green", ls="--", lw=1)
        ax.plot(frequencies, psd_gal_hi, color="green", ls="--", lw=1)
        ax.plot(frequencies, psd_gal_med, color="green", lw=1.5, label="Galaxy (median)")
        ax.fill_between(frequencies, psd_gal_lo, psd_gal_hi, color="green", alpha=0.2)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(1e-5, 1e-1)
        ax.set_ylim(ymin / 5, ymax * 5)
        ax.set_xlabel("Frequency [Hz]")
        ax.set_ylabel("PSD")
        ax.set_title("Erebor noise model with 90% credible interval")
        ax.grid(True, which="both", ls="--", alpha=0.4)
        ax.legend()
        plt.tight_layout()
        plt.savefig(output_path + ".png")
        plt.savefig(output_path + ".pdf")
        if self.close:
            plt.close()
    
        return psd, gal

    def plot_true_psd_components_erebor(self, gb, output_path):
        """
        Plot a single PSD figure showing the true Erebor noise model components
        (instrument-only, galaxy-only, and total) as defined in arXiv:2405.04690, Figure 2.
    
        Parameters
        ----------
        gb : GBEval
            GBEval object initialized for Erebor.
        output_path : str
            Path prefix for saving the figure (PNG and PDF).
        """
        frequencies = self.frequencies
        psd_true = [7.9e-12, 2.4e-15, 7.9e-12, 2.4e-15]
        gal_true = [3.3e-44, 1.2, 2.8e-3, 1763.3, 1686.3]
    
        p_total = np.concatenate([psd_true, gal_true])
        p_instr = np.concatenate([psd_true, np.zeros(5)])
        p_gal = np.concatenate([np.zeros(4), gal_true])
    
        psd_total = gb.erebor_noise_model(p_total, frequencies)
        psd_instr = gb.erebor_noise_model(p_instr, frequencies)
        psd_gal = gb.erebor_noise_model(p_gal, frequencies)
    
        fig, ax = plt.subplots(figsize=(10, 6), dpi=300)
        ax.plot(frequencies, psd_total, color="black", lw=2, label="Total (Instrument + Galaxy)")
        ax.plot(frequencies, psd_instr, color="blue", lw=1.5, ls="--", label="Instrument only")
        ax.plot(frequencies, psd_gal, color="green", lw=1.5, ls=":", label="Galaxy only")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(1e-5, 1e-1)
        ax.set_ylim(1e-44, 1e-38)
        ax.set_xlabel("Frequency [Hz]")
        ax.set_ylabel("PSD")
        ax.set_title("True Erebor Noise Components (arXiv:2405.04690, Fig.2)")
        ax.grid(True, which="both", ls="--", alpha=0.4)
        ax.legend()
        plt.tight_layout()
        plt.savefig(output_path + "_true_components.png")
        plt.savefig(output_path + "_true_components.pdf")
        if self.close:
            plt.close()
