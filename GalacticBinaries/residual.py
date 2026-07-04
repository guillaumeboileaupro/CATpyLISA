import os, yaml, numpy as np, matplotlib.pyplot as plt, scipy.signal
from ldc.common.series import XYZ2AET, TDI, FrequencySeries
from ldc.lisa import noise
from GalacticBinaries.gbeval import GBEval
from ldc.common.tools import window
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
        self.dt = 5
        self.colors = {"apc-l2it": ("b", "c"),
                       "msfc-montana": ("r", "m"),
                       "eth": ("g", "y"),
                       "erebor": ("Tab:orange", "gold"),
                       "Gee-moo": ("purple", "pink")}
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

        for s in gb.sub_cat:
            A, E = gb.get_AE(s, oversample=4)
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
        
