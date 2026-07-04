import numpy as np
import matplotlib.pyplot as plt
from tqdm.auto import tqdm
from GalacticBinaries.gbeval import GBEval
from GalacticBinaries.Normal_Test import NormalTestProcessor
from ldc.common.series import XYZ2AET
import os
import pandas as pd
import corner
import acor._acor as acor
import yaml
import warnings

from iodata.loader import OldSangriaBridgeGB

warnings.filterwarnings("ignore", category=UserWarning)
CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

team_mapping = {'APC': 'apc-l2it',
                'USA': 'msfc-montana', 
                'ETH': 'eth', 
                'AEI': 'erebor', 
                'GEE': 'Gee-moo'}
                
class OverlapEvaluator:
    """
    A class to evaluate overlaps and scalar errors for Galactic Binaries datasets.
    """
    def __init__(self, team_name, workdir, submitted_noise=True, close = True):
        """
        Initializes the OverlapEvaluator for a specific team.

        Parameters:
        ----------
        team_name : str
            Name of the team (e.g., "Gee-moo").
        workdir : str
            Path to the working directory.
        submitted_noise : bool, optional
            Whether to use the team's submitted noise model (default is True).
        """
        self.team_name = team_name
        self.workdir = workdir
        self.close = close
        """
        if hasattr(self, 'gb_eval') and self.gb_eval.team == team_name:
            print(f"Reusing existing GBEval for team: {team_name}")
        else:
            print(f"Initializing new GBEval for team: {team_name}")
            self.gb_eval = GBEval(team_mapping[team_name], workdir, submitted_noise=submitted_noise)
            self.gb_eval.load_from_workspace()
        """
        team = team_mapping[team_name]
        teamdir = os.path.join(workdir,team+'_old')
        self.gb_eval = GBEval(cat_bridge=OldSangriaBridgeGB(team=team, workdir=workdir, teamdir=teamdir),
                              inj_bridge=OldSangriaBridgeGB(team='inj', workdir=workdir, teamdir=teamdir))
        self.gb_eval.match = self.gb_eval.make_match()
        #self.gb_eval = GBEval(team_mapping[team_name], workdir, submitted_noise=submitted_noise)
        #self.gb_eval.load_from_workspace()

        if self.gb_eval.inj_cat is None or len(self.gb_eval.inj_cat) == 0:
            print(f"Error: Failed to load injection catalog for team {team_name}.")
        if self.gb_eval.sub_cat is None or len(self.gb_eval.sub_cat) == 0:
            print(f"Error: Failed to load submission catalog for team {team_name}.")
        self.load_data_folder = f"{self.workdir}/DATA_error_from_posterior/"
    
    def S2forInj(self, Inj):
        """
        Convert injection data to a standardized dictionary format.

        Parameters:
        ----------
        Inj : dict
            Dictionary containing injection parameters.

        Returns:
        -------
        dict
            Standardized dictionary with relevant parameters.
        """
        return {'Amplitude': Inj['Amplitude'],
                'EclipticLatitude': Inj['EclipticLatitude'],
                'EclipticLongitude': Inj['EclipticLongitude'],
                'Frequency': Inj['Frequency'],
                'FrequencyDerivative': Inj['FrequencyDerivative'],
                'Inclination': Inj['Inclination'],
                'InitialPhase': Inj['InitialPhase'],
                'Polarization': Inj['Polarization'],
                'type': Inj['type'],
                'snr': Inj['snr']}

    def S2forSub(self, Sub):
        """
        Convert submission data to a standardized dictionary format.

        Parameters:
        ----------
        Sub : dict
            Dictionary containing submission parameters.

        Returns:
        -------
        dict
            Standardized dictionary with relevant parameters.
        """
        return {'Amplitude': Sub['Amplitude'],
                'EclipticLatitude': Sub['EclipticLatitude'],
                'EclipticLongitude': Sub['EclipticLongitude'],
                'Frequency': Sub['Frequency'],
                'FrequencyDerivative': Sub['FrequencyDerivative'],
                'Inclination': Sub['Inclination'],
                'InitialPhase': Sub['InitialPhase'],
                'Polarization': Sub['Polarization'],
                'snr': Sub['snr']}

    def S2forSubUSA(self, Sub):
        """
        Convert submission data for USA team with computed SNR.

        Parameters:
        ----------
        Sub : dict
            Dictionary containing submission parameters.

        Returns:
        -------
        dict
            Standardized dictionary with computed SNR.
        """
        SNR = self.gb_eval.compute_snr(Sub)
        return {'Amplitude': Sub['Amplitude'],
                'EclipticLatitude': Sub['EclipticLatitude'],
                'EclipticLongitude': Sub['EclipticLongitude'],
                'Frequency': Sub['Frequency'],
                'FrequencyDerivative': Sub['FrequencyDerivative'],
                'Inclination': Sub['Inclination'],
                'InitialPhase': Sub['InitialPhase'],
                'Polarization': Sub['Polarization'],
                'snr': SNR}

    def S2forPost(self, Post, index):
        """
        Convert posterior data to a standardized dictionary format.

        Parameters:
        ----------
        Post : np.ndarray
            Array containing posterior samples.
        index : int
            Index of the sample to extract.

        Returns:
        -------
        dict
            Standardized dictionary with relevant parameters.
        """
        return {'Amplitude': Post['Amplitude'][index],
                'EclipticLatitude': Post['EclipticLatitude'][index],
                'EclipticLongitude': Post['EclipticLongitude'][index],
                'Frequency': Post['Frequency'][index],
                'FrequencyDerivative': Post['FrequencyDerivative'][index],
                'Inclination': Post['Inclination'][index],
                'InitialPhase': Post['InitialPhase'][index],
                'Polarization': Post['Polarization'][index]}


    def get_ess(self, pdf: np.ndarray) -> dict:
        """
        Compute the effective sample size (ESS) for each parameter in the PDF.

        Parameters:
        ----------
        pdf : np.ndarray
            PDF of the posterior samples.

        Returns:
        -------
        dict
            Effective sample size (ESS) for each parameter.
        """
        ess = {}
        for name in pdf.dtype.names:
            ess[name] = acor.acor(pdf[name], 10)[0]
        return ess

    def S2forINJ(self, index):
        """
        Converts data from the injection catalog to a standardized dictionary format.

        Parameters:
        ----------
        index : int
            Index of the source in the injection catalog.

        Returns:
        -------
        dict
            Dictionary containing the source parameters in a standardized format.
        """
        return {'Amplitude': self.dfINJ['Amplitude'][index],
                'EclipticLatitude': self.dfINJ['lat'][index],
                'EclipticLongitude': self.dfINJ['lon'][index],
                'Frequency': self.dfINJ['Frequency'][index],
                'FrequencyDerivative': self.dfINJ['fdot'][index],
                'Inclination': self.dfINJ['iota'][index],
                'InitialPhase': self.dfINJ['phi'][index],
                'Polarization': self.dfINJ['Pol'][index],
                'type': 'inj',
                'snr': self.dfINJ['SNR'][index]}

    def S2forCat(self, Cat, index):
        """
        Converts data from the submission catalog to a standardized dictionary format.

        Parameters:
        ----------
        Cat : pd.DataFrame
            DataFrame containing the catalog of submission sources.
        index : int
            Index of the source in the catalog.

        Returns:
        -------
        dict
            Dictionary containing the source parameters in a standardized format.
        """
        return {
            'Amplitude': Cat['Amplitude'][index],
            'EclipticLatitude': Cat['lat'][index],
            'EclipticLongitude': Cat['lon'][index],
            'Frequency': Cat['Frequency'][index],
            'FrequencyDerivative': Cat['fdot'][index],
            'Inclination': Cat['iota'][index],
            'InitialPhase': Cat['phi'][index],
            'Polarization': Cat['Pol'][index],
            'type': 'Cat',
            'snr': Cat['SNR'][index]
        }
            
    def compute_statistics(self, sub, mode="worst", source_idx=None):
        """
        Compute overlaps, scalar errors, and statistics for a single source.

        Parameters:
        ----------
        sub : np.ndarray
            Submission catalog.
        mode : str, optional
            Either 'worst' or 'best', to select the type of sources to analyze.
            Defaults to 'worst'.
        source_idx : int, optional
            Index of the specific source to analyze.

        Returns:
        -------
        dict
            Dictionary containing computed overlap and scalar error statistics.
        """

        if len(sub) == 0:
            return {}

        if source_idx is None or source_idx >= len(sub):
            raise ValueError("Invalid source index provided.")

        inj, sub = self.gb_eval.get_single_detection(thresh=0.0)

        inj_i = inj[source_idx]
        sub_i = sub[source_idx]

        if "index" not in sub.dtype.names:
            return {}

        if self.team_name in ["AEI", "erebor"]:
            processor = NormalTestProcessor(workdir=self.workdir, src_folder="AEI", load_data_folder=self.load_data_folder)
            pdf_i = processor._load_aei_posterior_by_index(int(sub_i["index"]), self.gb_eval)
            
        else:
            pdf_i = self.gb_eval.get_pdf(i_sub=int(sub_i["index"]), full_chain=False)


        if pdf_i is None or pdf_i.shape[0] == 0:
            return {}

        Overlap, Scalar_error = [], []
        pGB_inj = self.S2forInj(inj_i)
        pGB_sub = self.S2forSub(sub_i)

        A, E, T = self.gb_eval.GB.get_fd_tdixyz(template=pGB_inj, oversample=2)
        olap_i = self.gb_eval.compute_overlap(pGB_inj, pGB_sub, A1=A, E1=E, oversample=2)
        scalar_i = self.gb_eval.compute_scaled_error(pGB_inj, pGB_sub, A1=A, E1=E, oversample=2)

        results = {
            "olap_i": [olap_i],
            "Mean_olap": [],
            "Med_olap": [],
            "Std_olap": [],
            "Tot_olap": [],
            "scalar_i": [scalar_i],
            "Mean_scalar": [],
            "Med_scalar": [],
            "Std_scalar": [],
            "Tot_scalar": []}

        #for j in tqdm(range(pdf_i.shape[0]), desc=f"Processing posteriors for source {source_idx}"):
        for j in range(pdf_i.shape[0]):
            pGB_post = self.S2forPost(pdf_i, j)

            olap = self.gb_eval.compute_overlap(pGB_inj, pGB_post, A1=A, E1=E, oversample=2)
            scalar = self.gb_eval.compute_scaled_error(pGB_inj, pGB_post, A1=A, E1=E, oversample=2)

            Overlap.append(olap)
            Scalar_error.append(scalar)

        if len(Overlap) > 0:
            results["Mean_olap"].append(np.mean(Overlap))
            results["Med_olap"].append(np.median(Overlap))
            results["Std_olap"].append(np.std(Overlap))
            results["Mean_scalar"].append(np.mean(Scalar_error))
            results["Med_scalar"].append(np.median(Scalar_error))
            results["Std_scalar"].append(np.std(Scalar_error))
            results["Tot_olap"].extend(Overlap)  
            results["Tot_scalar"].extend(Scalar_error)  
        return results



    def plot_posteriors(self, inj, sub, i_sub, i_match, output_dir):
        """
        Generate corner plots for posterior distributions of specific parameters.

        Parameters:
        ----------
        inj : np.ndarray
            Injection catalog.
        sub : np.ndarray
            Submission catalog.
        i_sub : int
            Index of the submission being analyzed.
        i_match : int
            Index of the matched injection source.
        output_dir : str
            Directory to save the plots.

        Returns:
        -------
        None
        """
        names = ['Amplitude', 'Inclination', 'EclipticLatitude', 'EclipticLongitude',
                 'Frequency', 'FrequencyDerivative']
                 
        if self.team_name in ["AEI", "erebor"]:
            processor = NormalTestProcessor(workdir=self.workdir, src_folder="AEI", load_data_folder=self.load_data_folder)
            pdf = processor._load_aei_posterior_by_index(i_sub, self.gb_eval)
        else:
            pdf = self.gb_eval.get_pdf(i_sub=i_sub, full_chain=False)


        if pdf is None or pdf.shape[0] == 0:
            print(f"WARNING: Empty PDF for source {i_sub}. Skipping...")
            return                 
                 
        pdf = self.gb_eval.get_pdf(i_sub=i_sub, full_chain=False)[names]
        if pdf is None or pdf.shape[0] == 0:
            print(f"WARNING: Empty PDF for source {i_sub}. Skipping...")
            return

        if isinstance(pdf, np.recarray):
            pdf = pd.DataFrame({name: pdf[name] for name in pdf.dtype.names})
        elif isinstance(pdf, np.ndarray):
            pdf = pd.DataFrame(pdf, columns=names) 
        missing_columns = [name for name in names if name not in pdf.columns]
        if missing_columns:
            print(f"WARNING: Missing columns {missing_columns} in PDF. Skipping plot.")
            return

        pdf = pdf[names]
        truth = np.array([inj[n][i_match] for n in names])

        fig = plt.figure(figsize=(10, 3))
        subfigs = fig.subfigures(1, 3, wspace=0.07)

        for j, (n1, n2) in enumerate([('Amplitude', 'Inclination'), ('EclipticLatitude', 'EclipticLongitude'),
                                      ('Frequency', 'FrequencyDerivative')]):
            i_n1 = names.index(n1)
            i_n2 = names.index(n2)

            corner.corner(pdf[[n1, n2]], bins=50, hist_kwargs={'density': True, 'lw': 3},
                          plot_datapoints=False, fill_contours=False, quantiles=[0.05, 0.5, 0.95],
                          show_titles=True, label_kwargs={"fontsize": 6}, color=self.gb_eval.color,
                          truths=truth[[i_n1, i_n2]], truth_color='k', use_math_text=True,
                          levels=[0.9], title_kwargs={"fontsize": 6}, labels=[n1, n2],
                          fig=subfigs[j])

        plt.tight_layout()
        plt.savefig(f"{output_dir}/posterior_distributions_team_{self.team_name}_source_{i_sub}.png")
        if self.close: plt.close()

    def _convert_to_dict(self, source):
        """
        Converts source parameters into a standardized dictionary format.

        Parameters:
        ----------
        source : dict
            Source parameters.

        Returns:
        -------
        dict
            A dictionary with standardized keys for use with GBEval.
        """
        return {
            "Amplitude": source["Amplitude"],
            "EclipticLatitude": source["EclipticLatitude"],
            "EclipticLongitude": source["EclipticLongitude"],
            "Frequency": source["Frequency"],
            "FrequencyDerivative": source["FrequencyDerivative"],
            "Inclination": source["Inclination"],
            "InitialPhase": source["InitialPhase"],
            "Polarization": source["Polarization"],
        }

    @staticmethod
    def get_team_color(team_name: str) -> str:
        """
        Get the predefined color for a specific team.

        Parameters:
        ----------
        team_name : str
            Name of the team (e.g., "APC", "USA", "ETH", "AEI", "GEE").

        Returns:
        -------
        str
            Hexadecimal color code associated with the team.
        """
        team_colors = {
            "APC": "#1E90FF",  # Blue
            "USA": "#FF4500",  # Red
            "ETH": "#228B22",  # Green
            "AEI": "#FFA500",  # Orange
            "GEE": "#800080",  # Purple
        }
        return team_colors.get(team_name, "#000000")

    @staticmethod
    def get_injection_color(injection_name: str) -> str:
        """
        Get the predefined color for a specific injection type.

        Parameters:
        ----------
        team_name : str
            Name of the injection type (e.g., "VGB", "IGB", "DGB").

        Returns:
        -------
        str
            Hexadecimal color code associated with the injection type.
        """
        injection_colors = {
            "VGB": "#800080", 
            "IGB": "#A52A2A",  
            "DGB": "#808080", 
        }
        return injection_colors.get(injection_name, "#000000")

    def _process_pdf(self, inj, sub, pdf):
        """
        Processes a single PDF and computes overlap and scalar error statistics.

        Parameters:
        ----------
        inj : dict
            Injection source parameters for Galactic Binaries.
        sub : dict
            Submission source parameters for Galactic Binaries.
        pdf : np.ndarray
            PDF samples for the submission source.

        Returns:
        -------
        tuple
            Two dictionaries containing overlap and scalar error statistics:
            - Total, mean, median, and standard deviation for overlaps.
            - Total, mean, median, and standard deviation for scalar errors.
        """
        Overlap, Scalar_error = [], []
        pGB_inj = self._convert_to_dict(inj)
        pGB_sub = self._convert_to_dict(sub)
        A, E, T = XYZ2AET(*self.gb_eval.GB.get_fd_tdixyz(template=pGB_inj, oversample=2))

        olap = self.gb_eval.compute_overlap(pGB_inj, pGB_sub, A1=A, E1=E, oversample=2)
        scalar = self.gb_eval.compute_scaled_error(pGB_inj, pGB_sub, A1=A, E1=E, oversample=2)

        for j in range(pdf.shape[0]):
            pGB_post = self._convert_to_dict(pdf[j])
            olap_post = self.gb_eval.compute_overlap(pGB_inj, pGB_post, A1=A, E1=E, oversample=2)
            scalar_post = self.gb_eval.compute_scaled_error(pGB_inj, pGB_post, A1=A, E1=E, oversample=2)
            Overlap.append(olap_post)
            Scalar_error.append(scalar_post)

        return {
            "Tot_olap": olap,
            "Mean_olap": np.mean(Overlap),
            "Med_olap": np.median(Overlap),
            "Std_olap": np.std(Overlap),
        }, {
            "Tot_scalar": scalar,
            "Mean_scalar": np.mean(Scalar_error),
            "Med_scalar": np.median(Scalar_error),
            "Std_scalar": np.std(Scalar_error),
        }

    @staticmethod
    def _convert_to_dict(source):
        """
        Converts source parameters into a standardized dictionary format for Galactic Binaries.

        Parameters:
        ----------
        source : dict
            Source parameters.

        Returns:
        -------
        dict
            A dictionary with standardized keys for use with GBEval.
        """
        return {
            'Amplitude': source['Amplitude'],
            'EclipticLatitude': source['EclipticLatitude'],
            'EclipticLongitude': source['EclipticLongitude'],
            'Frequency': source['Frequency'],
            'FrequencyDerivative': source['FrequencyDerivative'],
            'Inclination': source['Inclination'],
            'InitialPhase': source['InitialPhase'],
            'Polarization': source['Polarization'],
        }

    def plot_statistics(self, stats, output_dir):
        """
        Generates and saves plots for overlap and scalar error statistics.

        Parameters:
        ----------
        stats : dict
            A dictionary containing overlap and scalar error statistics.
        output_dir : str
            Directory to save the plots.

        Returns:
        -------
        None
        """
        for i, (mean_olap, std_olap) in enumerate(zip(stats["Mean_olap"], stats["Std_olap"])):
            plt.figure(figsize=(10, 6))
            plt.title(f"Overlap Statistics | Index: {i} | Team: {self.team_name}")
            plt.hist(stats["Tot_olap"], bins=50, alpha=0.7, label="Overlap")
            plt.axvline(mean_olap, color="red", linestyle="--", label=f"Mean: {mean_olap:.2f}")
            plt.axvline(mean_olap + std_olap, color="blue", linestyle=":", label=f"Std: {std_olap:.2f}")
            plt.axvline(mean_olap - std_olap, color="blue", linestyle=":")
            plt.legend()
            plt.grid()
            plt.savefig(f"{output_dir}/overlap_stats_{i}.png")
            if self.close: plt.close()


    def plot_detailed_statistics(self, stats, index, output_dir, snr, team1, team2):
        """
        Generate detailed plots for overlaps and scalar errors for a specific source.

        Parameters:
        ----------
        stats : dict
            A dictionary containing overlap and scalar error statistics.
        index : int
            The index of the source being analyzed.
        output_dir : str
            Directory to save the plots.
        snr : float
            Signal-to-noise ratio of the analyzed source.
        team1 : str
            Name of the first team (e.g., "APC").
        team2 : str
            Name of the second team (e.g., "ETH").

        Returns:
        -------
        None
        """
        Overlap = stats["Tot_olap"]
        Scalar_error = stats["Tot_scalar"]
        mean_olap = np.mean(stats["Mean_olap"])
        med_olap = np.median(stats["Med_olap"])
        std_olap = np.std(stats["Mean_olap"])
        scalar_i = stats["Tot_scalar"][index]
        mean_scalar = np.mean(stats["Mean_scalar"])
        med_scalar = np.median(stats["Med_scalar"])
        std_scalar = np.std(stats["Mean_scalar"])
        olap_i = stats["Tot_olap"][index]

        color1 = self.get_team_color(team1)
        color2 = self.get_team_color(team2)

        fig, axs = plt.subplots(2, 2, figsize=(18, 14))
        fig.suptitle(f"Team: {team1} \\& {team2} | Index: {index} | SNR: {snr}", fontsize=20)
        axs[0, 0].hist(Overlap, color=color1, histtype='stepfilled', alpha=0.3, bins=50, ec=color1,
                       label=r'${\cal O}(Inj, Post)$')
        axs[0, 0].axvline(olap_i, color=color2, linestyle='--', linewidth=2, label=r'${\cal O}(Sub)$')
        axs[0, 0].axvline(mean_olap, color=color1, linestyle=':', linewidth=2, label=r'$mean({\cal O})$')
        axs[0, 0].axvline(med_olap, color=color1, linestyle='-.', linewidth=2, label=r'$median({\cal O})$')
        axs[0, 0].set_xlabel('Overlap', fontsize=20)
        axs[0, 0].set_ylabel('Count', fontsize=20)
        axs[0, 0].grid(True, which="both", ls="-")
        axs[0, 0].legend(fontsize=15)

        axs[0, 1].plot(Overlap, color=color1, alpha=0.3, label=r'${\cal O}(Post)$')
        axs[0, 1].axhline(olap_i, color=color2, linestyle='--', linewidth=2)
        axs[0, 1].axhline(mean_olap, color=color1, linestyle=':', linewidth=2)
        axs[0, 1].axhline(med_olap, color=color1, linestyle='-.', linewidth=2)
        axs[0, 1].set_ylabel('Overlap', fontsize=20)
        axs[0, 1].set_xlabel('Iteration', fontsize=20)
        axs[0, 1].grid(True, which="both", ls="-")
        axs[0, 1].legend(fontsize=15)

        axs[1, 0].hist(Scalar_error, color=color1, histtype='stepfilled', alpha=0.3, bins=50, ec=color1,
                       label=r'$\delta(Post)$')
        axs[1, 0].axvline(scalar_i, color=color2, linestyle='--', linewidth=2)
        axs[1, 0].axvline(mean_scalar, color=color1, linestyle=':', linewidth=2)
        axs[1, 0].axvline(med_scalar, color=color1, linestyle='-.', linewidth=2)
        axs[1, 0].set_xlabel('Scalar Error', fontsize=20)
        axs[1, 0].set_ylabel('Count', fontsize=20)
        axs[1, 0].grid(True, which="both", ls="-")
        axs[1, 0].legend(fontsize=15)

        axs[1, 1].plot(Scalar_error, color=color1, alpha=0.3, label=r'$\delta(Post)$')
        axs[1, 1].axhline(scalar_i, color=color2, linestyle='--', linewidth=2)
        axs[1, 1].axhline(mean_scalar, color=color1, linestyle=':', linewidth=2)
        axs[1, 1].axhline(med_scalar, color=color1, linestyle='-.', linewidth=2)
        axs[1, 1].set_ylabel('Scalar Error', fontsize=20)
        axs[1, 1].set_xlabel('Iteration', fontsize=20)
        axs[1, 1].grid(True, which="both", ls="-")
        axs[1, 1].legend(fontsize=15)

        plt.tight_layout()
        os.makedirs(output_dir, exist_ok=True)
        plt.savefig(os.path.join(output_dir, f"global_overlap_statistics_{self.team_name}.png"))
        if self.close: plt.close()
        
    def plot_detailed_statistics_single_team(self, stats, index, sub, inj, snr, output_dir):
        """
        Generate detailed plots for overlaps and scalar errors for a specific source in a single team.

        Parameters:
        ----------
        stats : dict
            Dictionary containing overlap and scalar error statistics.
        index : int
            Index of the source being analyzed.
        sub : np.ndarray
            Submission catalog.
        inj : np.ndarray
            Injection catalog.
        snr : float
            Signal-to-noise ratio of the analyzed source.
        output_dir : str
            Directory to save the plots.

        Returns:
        -------
        None
        """
        Overlap = stats["Tot_olap"]
        Scalar_error = stats["Tot_scalar"]
        mean_olap = stats["Mean_olap"][0]
        med_olap = stats["Med_olap"][0]
        std_olap = stats["Std_olap"][0]
        olap_i = stats["olap_i"][0]

        mean_scalar = stats["Mean_scalar"][0]
        med_scalar = stats["Med_scalar"][0]
        std_scalar = stats["Std_scalar"][0]
        scalar_i = stats["scalar_i"][0]
        print('mean_olap:', mean_olap)
        color = self.gb_eval.colorsub(namesub=self.team_name)
        
        fig, axs = plt.subplots(2, 2, figsize=(30, 20))
        fig.suptitle(f"Team: {self.team_name} | Source Index: {sub[index]['index']} | SNR: {snr}", fontsize=20)

        axs[0, 0].hist(Overlap, color=color, histtype="stepfilled", alpha=0.3, bins=50, ec=color, label=r"${\cal O}(Inj, Post)$")
        axs[0, 0].axvline(olap_i, color=color, linestyle="--", linewidth=2, label=r"${\cal O}(Inj, Sub)$")
        axs[0, 0].axvline(mean_olap, color=color, linestyle=":", linewidth=2, label=r"$mean({\cal O})$")
        axs[0, 0].axvline(med_olap, color=color, linestyle="-.", linewidth=2, label=r"$median({\cal O})$")
        axs[0, 0].axvline(mean_olap + std_olap, color=color, linestyle="-", linewidth=2, label=r"$Std(+)$")
        axs[0, 0].axvline(mean_olap - std_olap, color=color, linestyle="-", linewidth=2, label=r"$Std(-)$")
        axs[0, 0].set_xlabel("Overlap", fontsize=20)
        axs[0, 0].set_ylabel("Count", fontsize=20)
        axs[0, 0].grid(True, which="both", ls="-")
        axs[0, 0].legend(fontsize=30)

        axs[0, 1].plot(Overlap, color=color, alpha=0.3, label=r"${\cal O}(Inj, Post)$")
        axs[0, 1].axhline(olap_i, color=color, linestyle="--", linewidth=2)
        axs[0, 1].axhline(mean_olap, color=color, linestyle=":", linewidth=2)
        axs[0, 1].axhline(med_olap, color=color, linestyle="-.", linewidth=2)
        axs[0, 1].set_ylabel("Overlap", fontsize=20)
        axs[0, 1].set_xlabel("Iteration", fontsize=20)
        axs[0, 1].grid(True, which="both", ls="-")
        axs[0, 1].legend(fontsize=30)

        axs[1, 0].hist(Scalar_error, color=color, histtype="stepfilled", alpha=0.3, bins=50, ec=color,
                       label=r"$\delta(Inj, Post)$")
        axs[1, 0].axvline(scalar_i, color=color, linestyle="--", linewidth=2, label=r"$\delta(Inj, Sub)$")
        axs[1, 0].axvline(mean_scalar, color=color, linestyle=":", linewidth=2, label=r"$mean(\delta)$")
        axs[1, 0].axvline(med_scalar, color=color, linestyle="-.", linewidth=2, label=r"$median(\delta)$")
        axs[1, 0].axvline(mean_scalar + std_scalar, color=color, linestyle="-", linewidth=2, label=r"$Std(+)$")
        axs[1, 0].axvline(mean_scalar - std_scalar, color=color, linestyle="-", linewidth=2, label=r"$Std(-)$")
        axs[1, 0].set_xlabel("Scalar Error", fontsize=20)
        axs[1, 0].set_ylabel("Count", fontsize=20)
        axs[1, 0].grid(True, which="both", ls="-")
        axs[1, 0].legend(fontsize=30)

        axs[1, 1].plot(Scalar_error, color=color, alpha=0.3, label=r"$\delta(Inj, Post)$")
        axs[1, 1].axhline(scalar_i, color=color, linestyle="--", linewidth=2)
        axs[1, 1].axhline(mean_scalar, color=color, linestyle=":", linewidth=2)
        axs[1, 1].axhline(med_scalar, color=color, linestyle="-.", linewidth=2)
        axs[1, 1].set_ylabel("Scalar Error", fontsize=20)
        axs[1, 1].set_xlabel("Iteration", fontsize=20)
        axs[1, 1].grid(True, which="both", ls="-")
        axs[1, 1].legend(fontsize=30)

        plt.tight_layout()
        os.makedirs(output_dir, exist_ok=True)
        plt.savefig(f"{output_dir}/overlap_statistics_team_{self.team_name}_index_{index}.png")
        if self.close: plt.close()

    def plot_detailed_statistics_team_comparison(self, stats, index, output_dir, snr, team1, team2):
        """
        Generate detailed plots for overlaps and scalar errors for a specific source, comparing two teams.

        Parameters:
        ----------
        stats : dict
            Dictionary containing overlap and scalar error statistics.
        index : int
            Index of the source being analyzed.
        output_dir : str
            Directory to save the plots.
        snr : float
            Signal-to-noise ratio of the analyzed source.
        team1 : str
            Name of the first team (e.g., "APC").
        team2 : str
            Name of the second team (e.g., "ETH").

        Returns:
        -------
        None
        """
        Overlap = stats["Tot_olap"]
        Scalar_error = stats["Tot_scalar"]
        mean_olap = np.mean(stats["Mean_olap"])
        med_olap = np.median(stats["Med_olap"])
        std_olap = np.std(stats["Mean_olap"])
        scalar_i = stats["Tot_scalar"][index]
        mean_scalar = np.mean(stats["Mean_scalar"])
        med_scalar = np.median(stats["Med_scalar"])
        std_scalar = np.std(stats["Mean_scalar"])
        olap_i = stats["Tot_olap"][index]

        color1 = self.get_team_color(team1)
        color2 = self.get_team_color(team2)

        fig, axs = plt.subplots(2, 2, figsize=(18, 14))
        fig.suptitle(f"Team: {team1} \\& {team2} | Index: {index} | SNR: {snr}", fontsize=20)

        axs[0, 0].hist(Overlap, color=color1, histtype='stepfilled', alpha=0.3, bins=50, ec=color1,
                       label=r'${\cal O}(Inj, Post)$')
        axs[0, 0].axvline(olap_i, color=color2, linestyle='--', linewidth=2, label=r'${\cal O}(Sub)$')
        axs[0, 0].axvline(mean_olap, color=color1, linestyle=':', linewidth=2, label=r'$mean({\cal O})$')
        axs[0, 0].axvline(med_olap, color=color1, linestyle='-.', linewidth=2, label=r'$median({\cal O})$')
        axs[0, 0].set_xlabel("Overlap", fontsize=20)
        axs[0, 0].set_ylabel("Count", fontsize=20)
        axs[0, 0].grid(True, which="both", ls="-")
        axs[0, 0].legend(fontsize=15)

        axs[0, 1].plot(Overlap, color=color1, alpha=0.3, label=r'${\cal O}(Post)$')
        axs[0, 1].axhline(olap_i, color=color2, linestyle="--", linewidth=2)
        axs[0, 1].axhline(mean_olap, color=color1, linestyle=":", linewidth=2)
        axs[0, 1].axhline(med_olap, color=color1, linestyle="-.", linewidth=2)
        axs[0, 1].set_ylabel("Overlap", fontsize=20)
        axs[0, 1].set_xlabel("Iteration", fontsize=20)
        axs[0, 1].grid(True, which="both", ls="-")
        axs[0, 1].legend(fontsize=15)

        axs[1, 0].hist(Scalar_error, color=color1, histtype="stepfilled", alpha=0.3, bins=50, ec=color1,
                       label=r"$\delta(Inj, Post)$")
        axs[1, 0].axvline(scalar_i, color=color2, linestyle="--", linewidth=2, label=r"$\delta(Inj, Sub)$")
        axs[1, 0].axvline(mean_scalar, color=color1, linestyle=":", linewidth=2, label=r"$mean(\delta)$")
        axs[1, 0].axvline(med_scalar, color=color1, linestyle="-.", linewidth=2, label=r"$median(\delta)$")
        axs[1, 0].set_xlabel("Scalar Error", fontsize=20)
        axs[1, 0].set_ylabel("Count", fontsize=20)
        axs[1, 0].grid(True, which="both", ls="-")
        axs[1, 0].legend(fontsize=15)

        axs[1, 1].plot(Scalar_error, color=color1, alpha=0.3, label=r"$\delta(Post)$")
        axs[1, 1].axhline(scalar_i, color=color2, linestyle="--", linewidth=2)
        axs[1, 1].axhline(mean_scalar, color=color1, linestyle=":", linewidth=2)
        axs[1, 1].axhline(med_scalar, color=color1, linestyle="-.", linewidth=2)
        axs[1, 1].set_ylabel("Scalar Error", fontsize=20)
        axs[1, 1].set_xlabel("Iteration", fontsize=20)
        axs[1, 1].grid(True, which="both", ls="-")
        axs[1, 1].legend(fontsize=15)

        plt.tight_layout()
        os.makedirs(output_dir, exist_ok=True)
        plt.savefig(f"{output_dir}/comparison_stats_{index}.png")
        if self.close: plt.close()
            
