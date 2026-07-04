from gbeval import GBEval
from compute_overlap_statistics import OverlapEvaluator
from Sangria_Analysis import SangriaAnalysis
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import pandas as pd
import os
import numpy as np
import yaml

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")

with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)

PROJECT_ROOT = config.get("project_root") or os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

print(f"Project root directory: {PROJECT_ROOT}")

team_mapping = {
    "APC": "apc-l2it",
    "USA": "msfc-montana",
    "ETH": "eth",
    "AEI": "erebor",
    "GEE": "Gee-moo"
}

def get_full_name(abbreviation):
    """
    Retrieve the full submission name given its 3-letter abbreviation.

    Parameters:
    ----------
    abbreviation : str
        Abbreviation of the team (e.g., "APC", "USA").

    Returns:
    -------
    str
        Full submission name (e.g., "apc-l2it") if the abbreviation exists;
        otherwise, returns "Unknown Team".
    """
    return team_mapping.get(abbreviation, "Unknown Team")

class CheckVBFusion:
    """
    Class to analyze and verify the fusion of Verification Binaries (VB) using GBEval, OverlapEvaluator, and SangriaAnalysis.

    Attributes:
    ----------
    workdir : str
        Path to the working directory.
    src_folder : str
        Path to save plots and results.
    teams : list
        List of team names to evaluate.
    sangria : SangriaAnalysis
        Instance of SangriaAnalysis for advanced GB analysis.
    """

    def __init__(self, workdir, src_folder, teams):
        """
        Initialize the CheckVBFusion class.

        Parameters:
        ----------
        workdir : str
            Path to the working directory containing data files.
        src_folder : str
            Path to the folder for saving output files.
        teams : list
            List of team names to evaluate.
        """
        self.workdir = workdir
        self.src_folder = src_folder
        self.teams = teams
        self.sangria = SangriaAnalysis(workdir, src_folder, teams)
        self.gb_eval = self.sangria.load_gb_teams()
        self.Name_keys = ['Frequency', 'Amplitude', 'FrequencyDerivative', 
                  'EclipticLatitude', 'EclipticLongitude', 
                  'Inclination', 'InitialPhase', 'Polarization']

        self.Params = ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']
        self.StringParams = [r'Frequency in Hz', r'${\cal A}$', r'$\dot{f}$ in Hz.s$^{-1}$', r'Ecliptic Latitude $\lambda$ in rad', r'Ecliptic Longitude $\beta$ in rad', r'$\iota$ in rad', r'Initial Phase $\phi_0$', r'Polarization $\Psi$']
        self.ShortStringParams = [r'f', r'${\cal A}$', r'$\dot{f}$', r'$\lambda$', r'$\beta$', r'$\iota$', r'$\phi_0$', r'$\Psi$']
        
        self.Params_sets = [['Frequency', 'Amplitude'], 
                            ['Frequency', 'Amplitude', 'fdot'],
                            ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon'],
                            ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota'],
                            ['Frequency'], 
                            ['Frequency', 'lat', 'lon'],
                            ['Frequency', 'fdot'],
                            ['Frequency', 'lat'],
                            ['Frequency', 'lon'],
                            ['Frequency', 'iota'],
                            #['Frequency', 'phi'],
                            #['Frequency', 'Pol']
                            #['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi'],
                            #['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']
                            ]

        self.Latex_params_sets = [r'$[f, {\cal A}]$',
                                  r'$[f, {\cal A}, \dot{f}]$',
                                  r'$[f, {\cal A}, \dot{f}, \lambda, \beta]$',
                                  r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota]$',
                                  r'$[f]$',
                                  r'$[f, \lambda, \beta]$',
                                  r'$[f, \dot{f}]$',
                                  r'$[f, \lambda]$',
                                  r'$[f, \beta]$',
                                  r'$[f, \iota]$',
                                  #r'$[f, \phi_0]$',
                                  #r'$[f, \Psi]$',
                                  #r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota, \phi_0]$',
                                  #r'$[f, {\cal A}, \dot{f}, \lambda, \beta, \iota, \phi_0, \Psi]$'
                                 ]        

    def nametogb(self, name):
        """
        Retrieve the GBEval object for a given team name.

        Parameters:
        ----------
        name : str
            Team name or identifier.

        Returns:
        -------
        GBEval or str
            Corresponding GBEval object or 'injection'/'vgb'.
        """
        Name = ['APC', 'USA', 'ETH', 'AEI', 'GEE', 'INJ', 'VGB']
        GB = [self.gb_apc, self.gb_usa, self.gb_eth, self.gb_aei, self.gb_gee, 'injection', 'vgb']
        return GB[Name.index(name)]

    def nametoTeamname(self, name):
        """
        Retrieve the team name for a given identifier.

        Parameters:
        ----------
        name : str
            Team name or identifier.

        Returns:
        -------
        str
            Corresponding team name or 'Injection'/'vgb'.
        """
        Name = ['APC', 'USA', 'ETH', 'AEI', 'GEE', 'INJ', 'VGB']
        GB = [self.gb_apc.team, self.gb_usa.team, self.gb_eth.team, self.gb_aei.team, self.gb_gee.team, 'Injection', 'vgb']
        return GB[Name.index(name)]

    def nametocat(self, name):
        """
        Retrieve the data catalog (DataFrame) for a given team name.

        Parameters:
        ----------
        name : str
            Team name or identifier.

        Returns:
        -------
        pd.DataFrame
            Corresponding data catalog.
        """
        Name = ['APC', 'USA', 'ETH', 'AEI', 'GEE', 'INJ', 'VGB']
        CAT = [self.dfAPC, self.dfUSA, self.dfETH, self.dfAEI, self.dfGEE, self.dfINJ, self.dfVGB]
        return CAT[Name.index(name)]

    def colorsub(self, namesub):
        """
        Retrieve the plotting color for a given team name.

        Parameters:
        ----------
        namesub : str
            Team name or identifier.

        Returns:
        -------
        str
            Corresponding color code.
        """
        colors = {
            'apc-l2it': 'b',
            'msfc-montana': 'r',
            'eth': 'g',
            'aei': 'Tab:orange',
            'Gee-moo': 'Tab:purple'
        }
        return colors.get(namesub, 'k') 
            
    def load_team_data(self):
        """
        Load data for all teams using SangriaAnalysis.

        Returns:
        -------
        None
        """
        if not self.gb_eval:
            print("Loading team data for the first time...")
            self.gb_eval = self.sangria.load_gb_teams()
        else:
            print("Team data already loaded. Skipping redundant loading.")

    def load_or_generate_vgb(self):
        """
        Load or generate the Verification Galactic Binary (VGB) catalog.

        If the file `VGB_full.csv` does not exist in the working directory, it is created
        using `generate_vgb_catalog`. Otherwise, it is loaded as a DataFrame.

        Returns:
        -------
        pd.DataFrame
            The DataFrame containing the VGB catalog.
        """
        vgb_file = os.path.join(self.workdir, "VGB_full.csv")
        hdf5_file = os.path.join(self.workdir, "LDC2_sangria_training_v2.h5") 

        if os.path.exists(vgb_file):
            print(f"Loading VGB catalog from {vgb_file}")
            dfVGB = pd.read_csv(vgb_file)
        else:
            print(f"VGB catalog not found. Generating it at {vgb_file}.")
            self.sangria.generate_vgb_catalog(hdf5_file=hdf5_file, output_csv=vgb_file)
            dfVGB = pd.read_csv(vgb_file)
        return dfVGB
    def compute_statistics(self, team_name, mode="worst", num_sources=20):
        """
        Compute overlap and scalar error statistics for a given team.

        Parameters:
        ----------
        team_name : str
            Name of the team.
        mode : str, optional
            Either 'worst' or 'best' to select sources (default is 'worst').
        num_sources : int, optional
            Number of sources to analyze (default is 20).

        Returns:
        -------
        dict
            A dictionary containing overlap and scalar error statistics.
        """
        print(f"Computing statistics for team: {team_name}")
        team_eval = OverlapEvaluator(team_name, self.workdir)
        stats, indices = team_eval.compute_statistics(
            self.sangria.teams[self._get_team_index(team_name)]['team'].sub_cat,
            mode=mode,
            num_sources=num_sources
        )
        return stats

    def generate_report(self, team_name, output_file):
        """
        Generate a detailed report for a team's VB evaluation.

        Parameters:
        ----------
        team_name : str
            Name of the team.
        output_file : str
            Path to save the report.
        """
        full_team_name = get_full_name(team_name) 
        print(f"Generating report for team: {team_name}")
        stats = self.compute_statistics(team_name)
        with open(output_file, 'w') as report:
            report.write(f"Report for {team_name}\n")
            report.write("=" * 40 + "\n")
            for key, value in stats.items():
                report.write(f"{key}: {value}\n")
        print(f"Report saved to {output_file}.")

    def plot_team_comparison(self, team1, team2, output_file):
        """
        Plot a comparison of overlap metrics between two teams.

        Parameters:
        ----------
        team1 : str
            Name of the first team.
        team2 : str
            Name of the second team.
        output_file : str
            Path to save the plot.
        """
        stats1 = self.compute_statistics(team1)
        stats2 = self.compute_statistics(team2)

        plt.figure(figsize=(12, 8))
        plt.plot(stats1["Mean_olap"], label=f'{team1} Mean Overlap', marker='o')
        plt.plot(stats2["Mean_olap"], label=f'{team2} Mean Overlap', marker='x')
        plt.xlabel('Source Index')
        plt.ylabel('Mean Overlap')
        plt.title('Team Comparison: Overlap Metrics')
        plt.legend()
        plt.grid(True)
        plt.savefig(output_file)
        plt.close()

    def generate_catalog(self, hdf5_file, output_csv):
        """
        Generate a VGB catalog from HDF5 data.

        Parameters:
        ----------
        hdf5_file : str
            Path to the HDF5 file containing VB data.
        output_csv : str
            Path to save the catalog as a CSV file.

        Returns:
        -------
        pd.DataFrame
            The generated VGB catalog.
        """
        return self.sangria.generate_vgb_catalog(hdf5_file, output_csv)

    def _get_team_index(self, team_name):
        """
        Get the index of a team in the SangriaAnalysis teams list.

        Parameters:
        ----------
        team_name : str
            Name of the team.

        Returns:
        -------
        int
            Index of the team in the teams list.
        """
        for idx, team in enumerate(self.sangria.teams):
            if team['name'] == team_name:
                return idx
        raise ValueError(f"Team {team_name} not found.")

    def plot_vgb_for_submission(self, team_name, dfVGB, output_file):
        """
        Generate a plot comparing Verification Galactic Binary (VGB) data for a specific team.

        Parameters:
        ----------
        team_name : str
            The name of the team whose data will be plotted.
        dfVGB : pd.DataFrame
            The DataFrame containing the VGB catalog.
        output_file : str
            The file path to save the generated plot.

        Raises:
        ------
        ValueError
            If the team data is not found in the loaded teams.
        """
        team_data = next((team for team in self.sangria.teams if team["name"] == team_name), None)
        if not team_data:
            raise ValueError(f"Team data not found for {team_name}. Ensure the team is loaded.")

        team_eval = team_data["team"]
        team_color = team_data["color"]

        Fre_vgb = dfVGB["Frequency"]
        Amp_vgb = dfVGB["Amplitude"]
        Fre_err_vgb = dfVGB["Error_Frequency"]
        dAmp_vgb = dfVGB["Error_Amplitude"]
        Name_vgb = dfVGB["Name"]

        Fre_team = team_eval.sub_cat["Frequency"]
        Amp_team = team_eval.sub_cat["Amplitude"]
        Fre_err_team = team_eval.sub_cat["Error_Frequency"]
        dAmp_team = team_eval.sub_cat["Error_Amplitude"]

        fig = plt.figure(figsize=(15, 10))

        plt.errorbar(Fre_vgb, Amp_vgb, xerr=Fre_err_vgb, yerr=dAmp_vgb, fmt='o', color='orange', markersize=4, capsize=3, label=f'VGB Inj: {len(Fre_vgb)}')
        for i, name in enumerate(Name_vgb):
            plt.annotate(name, (Fre_vgb[i], Amp_vgb[i]), color='orange', fontsize=9, xytext=(5, 5), textcoords='offset points')

        plt.errorbar(Fre_team, Amp_team, xerr=Fre_err_team, yerr=dAmp_team, fmt='o', color=team_color, markersize=4, capsize=3, label=f'{team_name}: {len(Fre_team)}')
        for i, freq in enumerate(Fre_team):
            plt.annotate(Name_vgb[i % len(Name_vgb)], (freq, Amp_team[i]), color=team_color, fontsize=9, xytext=(5, 5), textcoords='offset points')

        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel('Frequency (Hz)')
        plt.ylabel('Amplitude')
        plt.title(f'VGB Comparison for Team: {team_name}')
        plt.xlim(2.7e-4, 1e-2)
        plt.ylim(1.5e-24, 1e-20)
        plt.legend()
        plt.grid(True, which="both", linestyle="--")
        plt.savefig(output_file)
        plt.close()

        print(f"Comparison plot saved for {team_name} at {output_file}")


    def plot_sky_position_errors(self, output_file):
        """
        Plot sky position errors for all teams.

        Parameters:
        ----------
        output_file : str
            Path to save the sky position error plot.
        """
        plt.figure(figsize=(15, 10))
        for team in self.sangria.teams:
            sub_cat = team['team'].sub_cat
            inj_cat = team['team'].inj_cat

            ra_error = np.abs(sub_cat['EclipticLongitude'] - inj_cat['EclipticLongitude'])
            dec_error = np.abs(sub_cat['EclipticLatitude'] - inj_cat['EclipticLatitude'])

            plt.scatter(ra_error, dec_error, label=f"{team['name']} Errors", alpha=0.6)

        plt.xlabel("Right Ascension Error (rad)")
        plt.ylabel("Declination Error (rad)")
        plt.title("Sky Position Errors Across Teams")
        plt.legend()
        plt.grid(True)
        plt.savefig(output_file)
        plt.close()
        
    def plot_snr_distribution(self, output_file):
        """
        Plot the SNR distribution for all teams.

        Parameters:
        ----------
        output_file : str
            Path to save the SNR distribution plot.
        """
        plt.figure(figsize=(12, 8))
        for team in self.sangria.teams:
            snr_values = team['team'].sub_cat['SNR']
            plt.hist(snr_values, bins=30, alpha=0.5, label=f"{team['name']} SNR")

        plt.xlabel("SNR")
        plt.ylabel("Frequency")
        plt.title("SNR Distribution Across Teams")
        plt.legend()
        plt.grid(True)
        plt.savefig(output_file)
        plt.close()     
        
            
    def plot_scalar_errors(self, output_file):
        """
        Plot scalar errors for all sources across teams.

        Parameters:
        ----------
        output_file : str
            Path to save the scalar error plot.
        """
        plt.figure(figsize=(12, 8))
        for team in self.sangria.teams:
            sub_cat = team['team'].sub_cat
            inj_cat = team['team'].inj_cat
            scalar_errors = np.abs(sub_cat['Frequency'] - inj_cat['Frequency'])

            plt.plot(scalar_errors, label=f"{team['name']} Scalar Errors", marker='o')

        plt.xlabel("Source Index")
        plt.ylabel("Scalar Error (Hz)")
        plt.title("Scalar Errors Across Teams")
        plt.legend()
        plt.grid(True)
        plt.savefig(output_file)
        plt.close()           
        
    def list_missing_detections(self, team_name):
        """
        Identify missing detections for a given team.

        Parameters:
        ----------
        team_name : str
            Name of the team.

        Returns:
        -------
        list
            List of missing detection indices.
        """
        team = next(t for t in self.sangria.teams if t['name'] == team_name)
        missing = team['team'].get_missing(thresh=0.1)
        missing_indices = [m['index'] for m in missing]
        return missing_indices        

    def Sc(self, f):
        """
        Compute the confusion noise spectral density.

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Confusion noise spectral density.
        """
        return self.sangria.Sc(f)

    def noise(self, f):
        """
        Compute the position and acceleration noise components.

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        tuple
            Position noise and acceleration noise components.
        """
        return self.sangria.noise(f)

    def Sn(self, f):
        """
        Compute the total instrumental noise spectral density.

        Parameters:
        ----------
        f : float or np.ndarray
            Frequency in Hz.

        Returns:
        -------
        float or np.ndarray
            Total noise spectral density.
        """
        return self.sangria.Sn(f)

    def check_overlap(self, team1, team2, threshold=0.9):
        """
        Check the overlap between two teams' submissions.

        Parameters:
        ----------
        team1 : str
            Name of the first team.
        team2 : str
            Name of the second team.
        threshold : float, optional
            Overlap threshold (default is 0.9).

        Returns:
        -------
        list
            List of overlapping sources.
        """
        eval1 = self.gb_eval[team1]
        eval2 = self.gb_eval[team2]
        return eval1.get_true_detection(thresh=threshold, injection=False), eval2.get_true_detection(thresh=threshold, injection=False)

    def nametogb(self, name):
        """
        Convert a source name to a corresponding Galactic Binary (GB).

        Parameters:
        ----------
        name : str
            Name of the source.

        Returns:
        -------
        dict
            Parameters of the corresponding Galactic Binary.
        """
        return self.sangria.get_source_by_name(name)

    def nametoTeamname(self, name):
        """
        Retrieve the team name from a source name.

        Parameters:
        ----------
        name : str
            Name of the source.

        Returns:
        -------
        str
            Team name associated with the source.
        """
        for team in self.teams:
            if name in self.gb_eval[team].sub_cat["Name"]:
                return team
        return None

    def nametocat(self, name):
        """
        Retrieve the catalog entry for a source by its name.

        Parameters:
        ----------
        name : str
            Name of the source.

        Returns:
        -------
        dict
            Catalog entry for the source.
        """
        team_name = self.nametoTeamname(name)
        if team_name:
            return self.gb_eval[team_name].sub_cat[self.gb_eval[team_name].sub_cat["Name"] == name]
        return None

    def data_set_stat(self, team_name, name):
        """
        Extract statistical metrics and p-values for a specified team and dataset.

        Parameters:
        ----------
        team_name : str
            The name of the team whose data will be analyzed.
        name : str
            The name of the dataset or analysis being performed.

        Returns:
        -------
        pd.DataFrame
            A DataFrame containing Shapiro, Kolmogorov, and Agostino statistics
            along with their corresponding p-values for the specified parameters.

        Raises:
        ------
        ValueError
            If the team data is not found or the statistics are missing.
        """
        team_data = next((team for team in self.sangria.teams if team["name"] == team_name), None)
        if not team_data:
            raise ValueError(f"Team data not found for {team_name}. Ensure the team is loaded.")

        team_eval = team_data["team"]
        Cat = team_eval.sub_cat 

        Index_Cat = range(len(Cat["Frequency"]))  
        Shapiro_stats = [Cat[f'Shapiro_stats_{key}'][Index_Cat] for key in self.Name_keys]
        Kolmogorov_stats = [Cat[f'Kolmogorov_stats_{key}'][Index_Cat] for key in self.Name_keys]
        Agostino_stats = [Cat[f'Agostino_stats_{key}'][Index_Cat] for key in self.Name_keys]

        Shapiro_pvalue = [Cat[f'Shapiro_pvalue_{key}'][Index_Cat] for key in self.Name_keys]
        Kolmogorov_pvalue = [Cat[f'Kolmogorov_pvalue_{key}'][Index_Cat] for key in self.Name_keys]
        Agostino_pvalue = [Cat[f'Agostino_pvalue_{key}'][Index_Cat] for key in self.Name_keys]

        data_set = {
            name: self.Name_keys,
            r'$W$': Shapiro_stats,
            r'$D$': Kolmogorov_stats,
            r'$K^2$': Agostino_stats,
            r'$P$-value $W$': Shapiro_pvalue,
            r'$P$-value $D$': Kolmogorov_pvalue,
            r'$P$-value $K^2$': Agostino_pvalue
        }

        return pd.DataFrame(data_set)

    def plot_posteriors_VGB(self, index1, gb1, cat1, Name1, index2, gb2, cat2, Name2, Namevgb, savefolders = None):
        """
        Generate posterior plots for Verification Galactic Binary (VGB) data, comparing two submissions or a submission with injected data.

        Parameters:
        ----------
        index1 : int
            Index of the first dataset (submission or injection).
        gb1 : GBEval
            GBEval object for the first dataset.
        cat1 : dict
            Catalog of data for the first dataset.
        Name1 : str
            Name of the first dataset (e.g., team name).
        index2 : int
            Index of the second dataset (submission or injection).
        gb2 : GBEval
            GBEval object for the second dataset.
        cat2 : dict
            Catalog of data for the second dataset.
        Name2 : str
            Name of the second dataset. Use "vgb" for injected data.
        Namevgb : str
            Name of the specific VGB being analyzed.
        savefolders : str, optional
            Path to save the generated plot. If None, a default path is used.

        Returns:
        -------
        None
            Saves the generated plot to the specified folder.
        """
        if savefolders:
            save_path = savefolders
        else:
            save_path = f"{self.src_folder}/{Name1}_vs_{Name2}_{Namevgb}_posterior.png"

        Latexparams = self.Latex_params_sets[4]
        Idxparams = self.Latex_params_sets.index(Latexparams)
        injection = True if Name2 == 'vgb' else False

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"{Namevgb} | {Name1} Vs {Name2} | Case : {Latexparams}", fontsize=40)      
        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]

            if self.Params[i] in ['Frequency', 'Amplitude']:
                pdf1 = np.log10(gb1.get_pdf(i_sub=index1)[self.Name_keys[i]])
                hist1 = ax.hist(pdf1, color=self.colorsub(Name1), histtype='stepfilled', alpha=0.3, density=True, bins=50,
                                ec=self.colorsub(Name1), label=f"{Name1}: Nb {index1}")

                mean1, std1 = cat1[self.Params[i]][index1], cat1[f'Error_{self.Params[i]}'][index1]
                ax.axvline(np.log10(mean1), color=self.colorsub(Name1), linestyle='--', linewidth=2)
                ax.axvline(np.log10(mean1 + std1), color=self.colorsub(Name1), linestyle='-', linewidth=2)
                ax.axvline(np.log10(mean1 - std1), color=self.colorsub(Name1), linestyle='-', linewidth=2)
             
                ax.axvline(np.log10(mean1 + 2*std1), color = self.colorsub(Name1), linestyle=':', linewidth=2)
                ax.axvline(np.log10(mean1 - 2*std1), color = self.colorsub(Name1), linestyle=':', linewidth=2)
                
                ax.axvline(np.log10(mean1 + 3*std1), color = self.colorsub(Name1), linestyle='-.', linewidth=2)
                ax.axvline(np.log10(mean1 - 3*std1), color = self.colorsub(Name1), linestyle='-.', linewidth=2)
                
                ax.axvline(np.log10(mean1 + 5*std1), color = self.colorsub(Name1), linestyle='-', linewidth=2)
                ax.axvline(np.log10(mean1 - 5*std1), color = self.colorsub(Name1), linestyle='-', linewidth=2)
            else:
                pdf1 = gb1.get_pdf(i_sub=index1)[self.Name_keys[i]]
                hist1 = ax.hist(pdf1, color=self.colorsub(Name1), histtype='stepfilled', alpha=0.3, density=True, bins=50,
                                ec=self.colorsub(Name1), label=f"{Name1}: Nb {index1}")

                mean1, std1 = cat1[self.Params[i]][index1], cat1[f'Error_{self.Params[i]}'][index1]
                ax.axvline(mean1, color=self.colorsub(Name1), linestyle='--', linewidth=2)
                ax.axvline(mean1 + std1, color=self.colorsub(Name1), linestyle='-', linewidth=2)
                ax.axvline(mean1 - std1, color=self.colorsub(Name1), linestyle='-', linewidth=2)
               
                ax.axvline(mean1 + 2*std1, color = self.colorsub(Name1), linestyle=':', linewidth=2)
                ax.axvline(mean1 - 2*std1, color = self.colorsub(Name1), linestyle=':', linewidth=2)
                
                ax.axvline(mean1 + 3*std1, color = self.colorsub(Name1), linestyle='-.', linewidth=2)
                ax.axvline(mean1 - 3*std1, color = self.colorsub(Name1), linestyle='-.', linewidth=2)
                
                ax.axvline(mean1 + 5*std1, color = self.colorsub(Name1), linestyle='-', linewidth=2)
                ax.axvline(mean1 - 5*std1, color = self.colorsub(Name1), linestyle='-', linewidth=2)
            df_set1 = self.data_set_stat(cat1, index1, Name1)
            if not injection:
                pdf2 = gb2.get_pdf(i_sub=index2)[self.Name_keys[i]]
                mean2, std2 = cat2[self.Params[i]][index2], cat2[f'Error_{self.Params[i]}'][index2]
                hist2 = ax.hist(pdf2, color=self.colorsub(Name2), histtype='stepfilled', alpha=0.3, density=True, bins=50,
                                ec=self.colorsub(Name2), label=f"{Name2}: Nb {index2}")

                ax.axvline(mean2, color=self.colorsub(Name2), linestyle='--', linewidth=2)
                ax.axvline(mean2 + std2, color=self.colorsub(Name2), linestyle='-', linewidth=2)
                ax.axvline(mean2 - std2, color=self.colorsub(Name2), linestyle='-', linewidth=2)
               
                ax.axvline(mean2 + 2*std2, color = self.colorsub(Name2), linestyle=':', linewidth=2)
                ax.axvline(mean2 - 2*std2, color = self.colorsub(Name2), linestyle=':', linewidth=2)
                
                ax.axvline(mean2 + 3*std2, color = self.colorsub(Name2), linestyle='-.', linewidth=2)
                ax.axvline(mean2 - 3*std2, color = self.colorsub(Name2), linestyle='-.', linewidth=2)
                
                ax.axvline(mean2 + 5*std2, color = self.colorsub(Name2), linestyle='-', linewidth=2)
                ax.axvline(mean2 - 5*std2, color = self.colorsub(Name2), linestyle='-', linewidth=2)
                df_set2 = self.data_set_stat(cat2, index2, Name2)

            if injection: 
                mean2, std2 = cat2[self.Params[i]][index2], cat2[f'Error_{self.Params[i]}'][index2]
                if self.Params[i] in ['Frequency', 'Amplitude']:
                    ax.axvline(np.log10(mean2), color='black', linestyle='--', linewidth=2, label='Injected')
                    ax.fill_betweenx(np.arange(len(pdf1)), np.log10(mean2 - std2), np.log10(mean2 + std2), color='black', alpha=0.3)
                ax.axvline(np.log10(mean2 + std2), color='black', linestyle='-', linewidth=2)
                ax.axvline(np.log10(mean2 - std2), color='black', linestyle='-', linewidth=2)
                    
                    
            else:
                ax.axvline(mean2, color='black', linestyle='--', linewidth=2, label='Injected')
                ax.fill_betweenx(np.arange(len(pdf1)), mean2 - std2, mean2 + std2, color='black', alpha=0.3)
                ax.axvline(mean2 + std2, color='black', linestyle='-', linewidth=2)
                ax.axvline(mean2 - std2, color='black', linestyle='-', linewidth=2)
        ax.legend()
            
        ax.set_title(f'Parameters : {self.StringParams[i]}')
        ax.set_xlabel(self.StringParams[i], fontsize = 20)
        ax.grid(True, which="both", linestyle="-")
        
        if self.Params[i] in [ 'Frequency', 'Amplitude']:
            ax.set_yscale('log')
        elif self.Params[i] in ['fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']: 
            ax.set_xscale('linear')
        if not injection:
            if (max(hist1[0])/max(hist2[0])>=5) or (max(hist1[0])/max(hist2[0]))<=5:
                ax.set_yscale('log')
        
        
        axs[2, 2].axis('tight')
        axs[2, 2].axis('off')
        
        if injection:
            table_set1 = axs[2, 2].table(cellText=df_set1.values, colLabels=df_set1.columns, loc='center')
            for table in [table_set1]:
                table.auto_set_font_size(False)
                table.set_fontsize(8)
                table.auto_set_column_width(col=list(range(len(df_set1.columns))))

        
        if not injection:
            table_set1 = axs[2, 2].table(cellText=df_set1.values, colLabels=df_set1.columns, loc='upper center')
            table_set2 = axs[2, 2].table(cellText=df_set2.values, colLabels=df_set2.columns, loc='lower center')
            for table in [table_set1, table_set2]:
                table.auto_set_font_size(False)
                table.set_fontsize(8)
                table.auto_set_column_width(col=list(range(len(df_set1.columns))))
            
        
        plt.tight_layout()
        plt.savefig(save_path)
        plt.close()
        print(f"Posterior plot saved at {save_path}")

    def plot_chains_VGB(self, index1, gb1, cat1, Name1, index2, gb2, cat2, Name2, Namevgb, savefolders=None):
        """
        Generate chain plots for Verification Galactic Binary (VGB) data, comparing two submissions or a submission with injected data.

        Parameters:
        ----------
        index1 : int
            Index of the first dataset (submission or injection).
        gb1 : GBEval
            GBEval object for the first dataset.
        cat1 : dict
            Catalog of data for the first dataset.
        Name1 : str
            Name of the first dataset (e.g., team name).
        index2 : int
            Index of the second dataset (submission or injection).
        gb2 : GBEval
            GBEval object for the second dataset.
        cat2 : dict
            Catalog of data for the second dataset.
        Name2 : str
            Name of the second dataset. Use "vgb" for injected data.
        Namevgb : str
            Name of the specific VGB being analyzed.
        savefolders : str, optional
            Path to save the generated plot. If None, a default path is used.

        Returns:
        -------
        None
            Saves the generated plot to the specified folder.
        """
        if savefolders:
            save_path = savefolders
        else:
            save_path = f"{self.src_folder}/{Name1}_vs_{Name2}_{Namevgb}_chain.png"
        
        
        Latexparams = self.Latex_params_sets[4]
        injection = True if Name2 == 'vgb' else False

        fig, axs = plt.subplots(3, 3, figsize=(30, 20))
        plt.suptitle(f"{Namevgb} | {Name1} Vs {Name2} | Case : {Latexparams}", fontsize=40)
        for i in range(8):
            row, col = i // 3, i % 3
            ax = axs[row, col]

            pdf1 = gb1.get_pdf(i_sub=index1)[self.Name_keys[i]]
            ax.plot(pdf1, color=self.colorsub(Name1), alpha=0.3, label=f"{Name1}: Nb {index1}")

            mean1, std1 = cat1[self.Params[i]][index1], cat1[f'Error_{self.Params[i]}'][index1]
            ax.axhline(mean1, color=self.colorsub(Name1), linestyle='--', linewidth=2)
            ax.axhline(mean1 + std1, color=self.colorsub(Name1), linestyle='-', linewidth=2)
            ax.axhline(mean1 - std1, color=self.colorsub(Name1), linestyle='-', linewidth=2)
            ax.axhline(mean1 + 2 * std1, color=self.colorsub(Name1), linestyle=':', linewidth=2)
            ax.axhline(mean1 - 2 * std1, color=self.colorsub(Name1), linestyle=':', linewidth=2)
            ax.axhline(mean1 + 3 * std1, color=self.colorsub(Name1), linestyle='-.', linewidth=2)
            ax.axhline(mean1 - 3 * std1, color=self.colorsub(Name1), linestyle='-.', linewidth=2)
            ax.axhline(mean1 + 5 * std1, color=self.colorsub(Name1), linestyle='-', linewidth=2)
            ax.axhline(mean1 - 5 * std1, color=self.colorsub(Name1), linestyle='-', linewidth=2)

            df_set1 = self.data_set_stat(cat1, index1, Name1)

            if not injection:
                pdf2 = gb2.get_pdf(i_sub=index2)[self.Name_keys[i]]
                ax.plot(pdf2, color=self.colorsub(Name2), label=f"{Name2}: Nb {index2}")

                mean2, std2 = cat2[self.Params[i]][index2], cat2[f'Error_{self.Params[i]}'][index2]
                ax.axhline(mean2, color=self.colorsub(Name2), linestyle='--', linewidth=2)
                ax.axhline(mean2 + std2, color=self.colorsub(Name2), linestyle='-', linewidth=2)
                ax.axhline(mean2 - std2, color=self.colorsub(Name2), linestyle='-', linewidth=2)
                ax.axhline(mean2 + 2 * std2, color=self.colorsub(Name2), linestyle=':', linewidth=2)
                ax.axhline(mean2 - 2 * std2, color=self.colorsub(Name2), linestyle=':', linewidth=2)
                ax.axhline(mean2 + 3 * std2, color=self.colorsub(Name2), linestyle='-.', linewidth=2)
                ax.axhline(mean2 - 3 * std2, color=self.colorsub(Name2), linestyle='-.', linewidth=2)
                ax.axhline(mean2 + 5 * std2, color=self.colorsub(Name2), linestyle='-', linewidth=2)
                ax.axhline(mean2 - 5 * std2, color=self.colorsub(Name2), linestyle='-', linewidth=2)
                df_set2 = self.data_set_stat(cat2, index2, Name2)

           
            if injection:
                mean2 = cat2[self.Params[i]][index2]
                std2 = cat2[f'Error_{self.Params[i]}'][index2]
                ax.axhline(mean2, color='black', linestyle='--', linewidth=2, label='Injected')
                ax.fill_between(np.arange(len(pdf1)), mean2 - std2, mean2 + std2, color='black', alpha=0.3)
                ax.axhline(mean2 + std2, color = 'black', linestyle='-', linewidth=2)
                ax.axhline(mean2 - std2, color = 'black', linestyle='-', linewidth=2)
            ax.legend()
               
            ax.set_title(f'Parameters : {StringParams[i]}')
            ax.set_xlabel(self.StringParams[i], fontsize = 20)
            ax.grid(True, which="both", ls="-")
            
            if self.Params[i] in [ 'Frequency', 'Amplitude']:
                ax.set_yscale('log')
            elif self.Params[i] in ['fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']: 
                ax.set_xscale('linear')
            if not injection:
                if (max(hist1[0])/max(hist2[0])>=5) or (max(hist1[0])/max(hist2[0]))<=5:
                    ax.set_yscale('log')
        
        
        axs[2, 2].axis('tight')
        axs[2, 2].axis('off')
        
        if injection:
            table_set1 = axs[2, 2].table(cellText=df_set1.values, colLabels=df_set1.columns, loc='center')
            for table in [table_set1]:
                table.auto_set_font_size(False)
                table.set_fontsize(8)

            for table in [table_set1]:
                table.auto_set_column_width(col=list(range(len(df_set1.columns))))

        
        if not injection:
            table_set1 = axs[2, 2].table(cellText=df_set1.values, colLabels=df_set1.columns, loc='upper center')
            table_set2 = axs[2, 2].table(cellText=df_set2.values, colLabels=df_set2.columns, loc='lower center')
            for table in [table_set1, table_set2]:
                table.auto_set_font_size(False)
                table.set_fontsize(8)

            for table in [table_set1, table_set2]:
                table.auto_set_column_width(col=list(range(len(df_set1.columns))))
            
            
        save_path = savefolders or f"{self.src_folder}/{Name1}_vs_{Name2}_{Namevgb}_chains.png"
        plt.tight_layout()
        plt.savefig(save_path)
        plt.close()
        print(f"Chain plot saved at {save_path}")
    
    def plot_amplitude_vs_frequency(self, team_data, freqs, amps, errors, labels, colors, save_path):
        """
        Plot amplitude vs frequency with error bars.

        Parameters:
        ----------
        team_data : dict
            Data for the team to analyze.
        freqs : list
            Frequencies to plot.
        amps : list
            Amplitudes to plot.
        errors : dict
            Dictionary containing 'xerr' and 'yerr'.
        labels : list
            Labels for the data points.
        colors : list
            Colors for the plots.
        save_path : str
            Path to save the generated plot.
        """

        fig = plt.figure(figsize=(15, 10))
        for i, freq in enumerate(freqs):
            plt.errorbar(freq, amps[i], xerr=errors['xerr'][i], yerr=errors['yerr'][i], 
                         fmt='.', color=colors[i], markersize=2, capsize=3, 
                         label=f'{labels[i]} (Nb: {len(freqs)})')
            plt.annotate(labels[i], (freq, amps[i]), color=colors[i], xytext=(5, 5), 
                         fontsize=9, textcoords='offset points')

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel('Frequency [Hz]')
        plt.ylabel('Amplitude [${\cal A}$]')
        plt.legend()
        plt.savefig(save_path)
        plt.close()
        

    def get_Name_Cat(self, Cat, Fre_vgb, Name_vgb):
        """
        Match categories from the given dataset with corresponding VB names.

        Parameters:
        ----------
        Cat : pd.DataFrame
            DataFrame containing the category data, including frequencies.
        Fre_vgb : np.ndarray
            Array of VB frequencies to compare with the category frequencies.
        Name_vgb : np.ndarray
            Array of VB names corresponding to Fre_vgb.

        Returns:
        -------
        np.ndarray
            Array of VB names corresponding to each category frequency.
        """
        Freq_Cat = Cat['Frequency']
        N_Cat = len(Freq_Cat)
        Int_near_Cat = np.zeros(N_Cat, dtype=int)

        for i in range(N_Cat):
            freq_value = Freq_Cat[i]
            Diff = abs(Fre_vgb - freq_value)
            min_Diff = min(Diff)
            Int_near_Cat[i] = list(Diff).index(min_Diff)
        
        Name_Cat = Name_vgb[Int_near_Cat]
        return Name_Cat

    def get_Criteria_Cat(self, Cat, Fre_vgb):
        """
        Determine the indices of the nearest VB frequencies for each category.

        Parameters:
        ----------
        Cat : pd.DataFrame
            DataFrame containing the category data, including frequencies.
        Fre_vgb : np.ndarray
            Array of VB frequencies to compare with the category frequencies.

        Returns:
        -------
        np.ndarray
            Array of indices representing the nearest VB frequencies for each category.
        """
        Freq_Cat = Cat['Frequency']
        N_Cat = len(Freq_Cat)
        Int_near_Cat = np.zeros(N_Cat, dtype=int)

        for i in range(N_Cat):
            freq_value = Freq_Cat[i]
            Diff = abs(Fre_vgb - freq_value)
            min_Diff = min(Diff)
            Int_near_Cat[i] = list(Diff).index(min_Diff)
        
        return Int_near_Cat

    def add_error_ellipse(self, ax, x, y, xerr, yerr, color):
        """
        Add error ellipses to a plot for visualizing uncertainties.

        Parameters:
        ----------
        ax : matplotlib.axes.Axes
            The axes object to which the ellipses will be added.
        x : np.ndarray
            Array of x-coordinates for the centers of the ellipses.
        y : np.ndarray
            Array of y-coordinates for the centers of the ellipses.
        xerr : np.ndarray
            Array of errors in the x-direction (width of the ellipses).
        yerr : np.ndarray
            Array of errors in the y-direction (height of the ellipses).
        color : str
            Color of the ellipse edges.

        Returns:
        -------
        None
        """
        for i in range(len(x)):
            ellipse = Ellipse((x[i], y[i]), width=2*xerr[i], height=2*yerr[i], edgecolor=color, facecolor='none')
            ax.add_patch(ellipse)

    def process_submission_data(self, submission, case, file_mapping, custom_error_data=None):
        """
        Process data for a given submission and specific case.

        Parameters:
        ----------
        submission : str
            The name of the submission (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        case : str
            The specific case to process (e.g., 'SNR', 'f_A', 'f').
        file_mapping : dict
            Dictionary mapping cases to file paths for a given submission.
        custom_error_data : list, optional
            Custom error data to add to the 'Error_Amplitude' column if needed.

        Returns:
        -------
        dict
            Dictionary containing processed data for the specified submission and case.
        """
        if case not in file_mapping:
            print(f"Case {case} not defined for submission {submission}.")
            return None

        file_path = file_mapping[case]
        if os.path.exists(file_path):
            cat_data = pd.read_csv(file_path)
            name_data = self.get_Name_Cat(cat_data, self.gb_eval['Fre_vgb'], self.gb_eval['Name_vgb'])

            if custom_error_data:
                cat_data['Error_Amplitude'] = custom_error_data

            return {"cat": cat_data, "name": name_data}
        else:
            print(f"File not found for {submission}, case {case}: {file_path}")
            return None


    def ParamsposteriorVGB(self, team_name, source_index):
        """
        Retrieve posterior parameters for a VGB source.

        Parameters:
        ----------
        team_name : str
            Name of the team.
        source_index : int
            Index of the source.

        Returns:
        -------
        dict
            Posterior parameters for the source.
        """
        return self.gb_eval[team_name].get_pdf(i_sub=source_index, full_chain=True)
        
    def plot_frequency_vs_amplitude(self, team_name, output_file):
        """
        Plot the relationship between frequency and amplitude for a given team.

        Parameters:
        ----------
        team_name : str
            Name of the team to analyze.
        output_file : str
            Path to save the plot.
        """
        sub_cat = self.gb_eval[team_name].sub_cat
        plt.figure(figsize=(12, 8))
        plt.scatter(sub_cat['Frequency'], sub_cat['Amplitude'], alpha=0.7, label=team_name)
        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel('Frequency (Hz)')
        plt.ylabel('Amplitude')
        plt.title(f'Frequency vs Amplitude for {team_name}')
        plt.legend()
        plt.grid(True, which="both", linestyle="--")
        plt.savefig(output_file)
        plt.close()

    def plot_frequency_derivative(self, team_name, output_file):
        """
        Plot the relationship between frequency and frequency derivative for a given team.

        Parameters:
        ----------
        team_name : str
            Name of the team to analyze.
        output_file : str
            Path to save the plot.
        """
        sub_cat = self.gb_eval[team_name].sub_cat
        plt.figure(figsize=(12, 8))
        plt.scatter(sub_cat['Frequency'], sub_cat['FrequencyDerivative'], alpha=0.7, label=team_name)
        plt.xscale('log')
        plt.yscale('symlog', linthresh=1e-22)
        plt.xlabel('Frequency (Hz)')
        plt.ylabel('Frequency Derivative (Hz/s)')
        plt.title(f'Frequency vs Frequency Derivative for {team_name}')
        plt.legend()
        plt.grid(True, which="both", linestyle="--")
        plt.savefig(output_file)
        plt.close()

    def analyze_team_snr(self, team_name):
        """
        Analyze the Signal-to-Noise Ratio (SNR) for a given team.

        Parameters:
        ----------
        team_name : str
            Name of the team to analyze.

        Returns:
        -------
        dict
            Dictionary containing the mean, median, and standard deviation of SNR.
        """
        sub_cat = self.gb_eval[team_name].sub_cat
        snr_values = sub_cat['SNR']
        return {
            'mean_snr': np.mean(snr_values),
            'median_snr': np.median(snr_values),
            'std_snr': np.std(snr_values)
        }

    def compare_snr_distributions(self, team1, team2, output_file):
        """
        Compare the SNR distributions between two teams.

        Parameters:
        ----------
        team1 : str
            Name of the first team.
        team2 : str
            Name of the second team.
        output_file : str
            Path to save the comparison plot.
        """
        snr1 = self.gb_eval[team1].sub_cat['SNR']
        snr2 = self.gb_eval[team2].sub_cat['SNR']
        
        plt.figure(figsize=(12, 8))
        plt.hist(snr1, bins=30, alpha=0.5, label=f'{team1} SNR')
        plt.hist(snr2, bins=30, alpha=0.5, label=f'{team2} SNR')
        plt.xlabel('SNR')
        plt.ylabel('Frequency')
        plt.title(f'SNR Distribution Comparison: {team1} vs {team2}')
        plt.legend()
        plt.grid(True)
        plt.savefig(output_file)
        plt.close()

    def list_outliers(self, team_name, threshold=5.0):
        """
        List outlier sources with high SNR for a given team.

        Parameters:
        ----------
        team_name : str
            Name of the team to analyze.
        threshold : float, optional
            Threshold for identifying outliers (default is 5.0).

        Returns:
        -------
        list
            List of source indices that have SNR greater than the threshold.
        """
        sub_cat = self.gb_eval[team_name].sub_cat
        outliers = sub_cat[sub_cat['SNR'] > threshold]
        return outliers['index'].tolist()

    def visualize_error_ellipses(self, team_name, output_file):
        """
        Visualize the error ellipses for a team's submission data.

        Parameters:
        ----------
        team_name : str
            Name of the team to analyze.
        output_file : str
            Path to save the visualization.
        """
        sub_cat = self.gb_eval[team_name].sub_cat
        plt.figure(figsize=(12, 8))
        ax = plt.gca()

        for i in range(len(sub_cat)):
            freq = sub_cat['Frequency'][i]
            amp = sub_cat['Amplitude'][i]
            cov_matrix = np.array([[sub_cat['Error_Frequency'][i]**2, 0], [0, sub_cat['Error_Amplitude'][i]**2]])
            self.add_error_ellipse(ax, (freq, amp), cov_matrix, edgecolor='blue', alpha=0.5)

        plt.xscale('log')
        plt.yscale('log')
        plt.xlabel('Frequency (Hz)')
        plt.ylabel('Amplitude')
        plt.title(f'Error Ellipses for {team_name}')
        plt.grid(True, which="both", linestyle="--")
        plt.savefig(output_file)
        plt.close()     
        
    def calculate_overlap_statistics(self, team_name, threshold=0.9):
        """
        Calculate statistics for overlaps between injected and submitted sources for a team.

        Parameters:
        ----------
        team_name : str
            Name of the team.
        threshold : float, optional
            Minimum overlap threshold to consider (default is 0.9).

        Returns:
        -------
        dict
            Statistics of overlaps including mean, median, and standard deviation.
        """
        overlaps = self.gb_eval[team_name].get_max_overlap()
        filtered_overlaps = [o for o in overlaps if o >= threshold]
        return {
            'mean_overlap': np.mean(filtered_overlaps),
            'median_overlap': np.median(filtered_overlaps),
            'std_overlap': np.std(filtered_overlaps),
            'num_overlaps': len(filtered_overlaps)
        }

    def plot_overlap_distribution(self, team_name, output_file):
        """
        Plot the distribution of overlaps for a given team.

        Parameters:
        ----------
        team_name : str
            Name of the team.
        output_file : str
            Path to save the plot.
        """
        overlaps = self.gb_eval[team_name].get_max_overlap()
        plt.figure(figsize=(12, 8))
        plt.hist(overlaps, bins=30, alpha=0.7, color='blue', label=f'{team_name} Overlaps')
        plt.xlabel('Overlap')
        plt.ylabel('Frequency')
        plt.title(f'Overlap Distribution for {team_name}')
        plt.grid(True)
        plt.legend()
        plt.savefig(output_file)
        plt.close()

    def list_partial_detections(self, team_name, threshold=0.9):
        """
        List partial detections for a given team.

        Parameters:
        ----------
        team_name : str
            Name of the team.
        threshold : float, optional
            Minimum overlap threshold to consider a detection partial (default is 0.9).

        Returns:
        -------
        list
            Indices of sources considered as partial detections.
        """
        partial = self.gb_eval[team_name].get_partial_detection(thresh=threshold, injection=True)
        return [p['index'] for p in partial]

    def plot_sky_positions(self, team_name, dfVGB, output_file):
        """
        Generate a sky position plot comparing VGB data and a specific team's submission.

        Parameters:
        ----------
        team_name : str
            The name of the team whose sky positions will be compared.
        dfVGB : pd.DataFrame
            The DataFrame containing the VGB catalog.
        output_file : str
            The file path to save the generated plot.

        Raises:
        ------
        ValueError
            If the team data is not found in the loaded teams.
        """
        team_data = next((team for team in self.sangria.teams if team["name"] == team_name), None)
        if not team_data:
            raise ValueError(f"Team data not found for {team_name}. Ensure the team is loaded.")

        team_eval = team_data["team"]

        Lon_EM_vgb = np.mod(dfVGB["lon"].values * 180 / np.pi + 180, 360) - 180
        Lat_EM_vgb = dfVGB["lat"].values * 180 / np.pi
        Lon_err_EM_vgb = np.mod(dfVGB["Error_lon"].values * 180 / np.pi + 180, 360) - 180
        Lat_err_EM_vgb = dfVGB["Error_lat"].values * 180 / np.pi

        Lon_team_vgb = np.mod(team_eval.sub_cat["lon"].values * 180 / np.pi + 180, 360) - 180
        Lat_team_vgb = team_eval.sub_cat["lat"].values * 180 / np.pi
        Lon_err_team_vgb = np.mod(team_eval.sub_cat["Error_lon"].values * 180 / np.pi + 180, 360) - 180
        Lat_err_team_vgb = team_eval.sub_cat["Error_lat"].values * 180 / np.pi

        fig = plt.figure(figsize=(15, 8))

        plt.errorbar(Lon_EM_vgb, Lat_EM_vgb, xerr=Lon_err_EM_vgb, yerr=Lat_err_EM_vgb, fmt='.', color='orange', markersize=2, capsize=3, label=f'VGB EM: {len(Lon_EM_vgb)}')
        for i, txt in enumerate(dfVGB["Name"]):
            plt.annotate(txt, (Lon_EM_vgb[i], Lat_EM_vgb[i]), color='orange', xytext=(5, 5), fontsize=9, textcoords='offset points')

        plt.errorbar(Lon_team_vgb, Lat_team_vgb, xerr=Lon_err_team_vgb, yerr=Lat_err_team_vgb, fmt='.', color='r', markersize=2, capsize=3, label=f'{team_name} Nb: {len(Lon_team_vgb)}')
        for i in range(len(Lon_team_vgb)):
            plt.annotate(dfVGB["Name"].iloc[i % len(dfVGB)], (Lon_team_vgb[i], Lat_team_vgb[i] + 5), color='r', xytext=(5, 5), fontsize=9, textcoords='offset points')

        plt.grid(True, which="both", linestyle="-")
        plt.xlabel(r'Ecliptic Longitude $\beta$ in $^\circ$')
        plt.ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
        plt.xlim(180, -180)
        plt.ylim(-90, 90)
        plt.legend()
        plt.savefig(output_file)
        plt.close()

        print(f"Sky position plot saved for team {team_name} at {output_file}")

    def plot_amplitude_vs_frequency(self, submission, dfVGB, output_file):
        """
        Generate a plot of amplitude vs frequency for a specific submission.

        Parameters:
        ----------
        submission : str
            The name of the submission (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        dfVGB : pd.DataFrame
            The main dataset containing VB frequencies and amplitudes.
        output_file : str
            The path to save the generated plot.

        Returns:
        -------
        None
        """
        Fre_vgb = dfVGB['Frequency']
        Amp_vgb = dfVGB['Amplitude']
        Fre_err_vgb = dfVGB['FrequencyError']
        dAmp = dfVGB['AmplitudeError']
        Name_vgb = dfVGB['Name']

        data = self.team_data[submission]

        plt.figure(f'{submission}vsVGB Amplitude vs f', figsize=(15, 10))
        plt.errorbar(Fre_vgb, Amp_vgb, xerr=Fre_err_vgb, yerr=dAmp, fmt='.', color='orange', markersize=2, capsize=3, label=f'VGB Nb: {len(Fre_vgb)}')
        for i, txt in enumerate(Name_vgb):
            plt.annotate(txt, (Fre_vgb[i], Amp_vgb[i]), color='orange', xytext=(5, 5), fontsize=9, textcoords='offset points')

        for case, color, scale_factor in zip(['f_A', 'SNR'], ['b', 'black'], [0.9, 1.1]):
            if case in data:
                cat_data = data[case]['cat']
                name_data = data[case]['name']
                plt.errorbar(cat_data['Frequency'], cat_data['Amplitude'],
                             xerr=5 * cat_data.get('Error_Frequency', 1e-5),
                             yerr=cat_data['Error_Amplitude'], fmt='.', color=color, markersize=2, capsize=3,
                             label=f'VGB ∩ {submission} Nb: {len(cat_data["Frequency"])}')
                for i in range(len(cat_data['Frequency'])):
                    txt = name_data[i]
                    plt.annotate(txt, (cat_data['Frequency'][i], cat_data['Amplitude'][i] * scale_factor),
                                 color=color, xytext=(5, 5), fontsize=9, textcoords='offset points')

        if "maude" in data:
            maude_data = data["maude"]["cat"]
            maude_name_data = data["maude"]["name"]
            plt.errorbar(maude_data['Frequency'], maude_data['Amplitude'],
                         xerr=5 * maude_data.get('Error_Frequency', 1e-5),
                         yerr=maude_data['Error_Amplitude'], fmt='.', color='gray', markersize=2, capsize=3,
                         label=f'VGB {submission} (maude) Nb: {len(maude_data["Frequency"])}')
            for i in range(len(maude_data['Frequency'])):
                txt = maude_name_data[i]
                plt.annotate(txt, (maude_data['Frequency'][i], maude_data['Amplitude'][i] * 1.1),
                             color='gray', xytext=(5, 5), fontsize=9, textcoords='offset points')

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.xlabel(r'Frequency [Hz]')
        plt.yscale('log')
        plt.ylabel(r'Amplitude ${\cal A}$')
        plt.xlim((2.7e-4, 1e-2))
        plt.legend()
        plt.savefig(output_file)
        plt.close()

    def plot_amplitude_vs_frequency_with_ellipses(self, submission, dfVGB, output_file):
        """
        Generate a plot of amplitude vs frequency with error ellipses for a specific submission.

        Parameters:
        ----------
        submission : str
            The name of the submission (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        dfVGB : pd.DataFrame
            The main dataset containing VB frequencies and amplitudes.
        output_file : str
            The path to save the generated plot.

        Returns:
        -------
        None
        """
        Fre_vgb = dfVGB['Frequency']
        Amp_vgb = dfVGB['Amplitude']
        Fre_err_vgb = dfVGB['FrequencyError']
        dAmp = dfVGB['AmplitudeError']
        Name_vgb = dfVGB['Name']

        data = self.team_data[submission]

        fig = plt.figure(f'{submission}vsVGB Amplitude vs f', figsize=(15, 10))
        ax = fig.gca()

        for i in range(len(Fre_vgb)):
            ellipse = Ellipse((Fre_vgb[i], Amp_vgb[i]), width=2 * Fre_err_vgb[i], height=2 * dAmp[i], edgecolor='orange', facecolor='orange', alpha=0.5)
            ax.add_patch(ellipse)
            plt.annotate(Name_vgb[i], (Fre_vgb[i], Amp_vgb[i]), color='orange', xytext=(5, 5), fontsize=9, textcoords='offset points')
        ellipse.set_label(f'VGB Nb: {len(Fre_vgb)}')

        # Handle cases like f_A and SNR
        for case, color, scale_factor in zip(['f_A', 'SNR'], ['b', 'black'], [0.9, 1.1]):
            if case in data:
                cat_data = data[case]['cat']
                name_data = data[case]['name']
                for i in range(len(cat_data['Frequency'])):
                    ellipse = Ellipse((cat_data['Frequency'][i], cat_data['Amplitude'][i]), 
                                      width=2 * 1e-5, 
                                      height=2 * cat_data['Error_Amplitude'][i], 
                                      edgecolor=color, facecolor=color, alpha=0.5)
                    ax.add_patch(ellipse)
                    plt.annotate(name_data[i], 
                                 (cat_data['Frequency'][i], cat_data['Amplitude'][i] * scale_factor), 
                                 color=color, xytext=(5, 5), fontsize=9, textcoords='offset points')
                ellipse.set_label(f'VGB ∩ {submission} Nb: {len(cat_data["Frequency"])}')

        # Handle specific "maude" case if present
        if "maude" in data:
            maude_data = data["maude"]["cat"]
            maude_name_data = data["maude"]["name"]
            for i in range(len(maude_data['Frequency'])):
                ellipse = Ellipse((maude_data['Frequency'][i], maude_data['Amplitude'][i]), 
                                  width=2 * 5 * maude_data.get('Error_Frequency', 1e-5), 
                                  height=2 * maude_data['Error_Amplitude'][i], 
                                  edgecolor='gray', facecolor='gray', alpha=0.5)
                ax.add_patch(ellipse)
                plt.annotate(maude_name_data[i], 
                             (maude_data['Frequency'][i], maude_data['Amplitude'][i] * 1.1), 
                             color='gray', xytext=(5, 5), fontsize=9, textcoords='offset points')
            ellipse.set_label(f'VGB {submission} (maude) Nb: {len(maude_data["Frequency"])}')

        plt.grid(True, which="both", ls="-")
        plt.xscale('log')
        plt.xlabel(r'Frequency [Hz]')
        plt.yscale('log')
        plt.ylabel(r'Amplitude ${\cal A}$')
        plt.xlim((2.7e-4, 1e-2))
        plt.legend()
        plt.savefig(output_file)
        plt.close()

    def plot_sky_positions(self, submission, dfVGB, output_file):
        """
        Generate a sky position plot for a given submission.

        Parameters:
        ----------
        submission : str
            The name of the submission (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        dfVGB : pd.DataFrame
            The main dataset containing VB sky positions and errors.
        output_file : str
            The path to save the generated plot.

        Returns:
        -------
        None
        """
        Lon_EM_vgb = dfVGB['Longitude']
        Lat_EM_vgb = dfVGB['Latitude']
        Lon_err_EM_vgb = dfVGB['LongitudeError']
        Lat_err_EM_vgb = dfVGB['LatitudeError']
        Name_vgb = dfVGB['Name']

        data = self.team_data[submission]
        if 'f_A' in data:
            cat_data = data['f_A']['cat']
            name_data = data['f_A']['name']

            Lon_submission = np.mod(cat_data['lon'] * 180 / np.pi + 180, 360) - 180
            Lat_submission = cat_data['lat'] * 180 / np.pi
            Lon_err_submission = np.mod(cat_data['Error_lon'] * 180 / np.pi + 180, 360) - 180
            Lat_err_submission = cat_data['Error_lat'] * 180 / np.pi

            fig = plt.figure(figsize=(15, 8))
            plt.errorbar(Lon_EM_vgb, Lat_EM_vgb, xerr=Lon_err_EM_vgb, yerr=Lat_err_EM_vgb, fmt='.', color='orange', markersize=2, capsize=3, label='VGB Nb: ' + str(len(Lon_EM_vgb)))
            for i, txt in enumerate(Name_vgb):
                plt.annotate(txt, (Lon_EM_vgb[i], Lat_EM_vgb[i]), color='orange', xytext=(5, 5), fontsize=9, textcoords='offset points')

            plt.errorbar(Lon_submission, Lat_submission, xerr=5 * Lon_err_submission, yerr=5 * Lat_err_submission, fmt='.', color='b', markersize=2, capsize=3, label=f'VGB ∩ {submission} Nb: {len(Lon_submission)}')
            for i in range(len(Lon_submission)):
                txt = name_data[i]
                plt.annotate(txt, (Lon_submission[i], Lat_submission[i] + 5), color='b', xytext=(5, 5), fontsize=9, textcoords='offset points')

            plt.grid(True, which="both", ls="-")
            plt.xlabel(r'Ecliptic Longitude $\beta$ in $^\circ$')
            plt.ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
            plt.xlim((180, -180))
            plt.ylim((-90, 90))
            plt.legend()
            plt.savefig(output_file)
            plt.close()

    def plot_sky_positions_with_ellipses(self, submission, dfVGB, output_file):
        """
        Generate a sky position plot with error ellipses for a given submission.

        Parameters:
        ----------
        submission : str
            The name of the submission (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        dfVGB : pd.DataFrame
            The main dataset containing VB sky positions and errors.
        output_file : str
            The path to save the generated plot.

        Returns:
        -------
        None
        """
        Lon_EM_vgb = dfVGB['Longitude']
        Lat_EM_vgb = dfVGB['Latitude']
        Lon_err_EM_vgb = dfVGB['LongitudeError']
        Lat_err_EM_vgb = dfVGB['LatitudeError']
        Name_vgb = dfVGB['Name']

        data = self.team_data[submission]
        if 'f_A' in data:
            cat_data = data['f_A']['cat']
            name_data = data['f_A']['name']

            Lon_submission = np.mod(cat_data['lon'] * 180 / np.pi + 180, 360) - 180
            Lat_submission = cat_data['lat'] * 180 / np.pi
            Lon_err_submission = np.mod(cat_data['Error_lon'] * 180 / np.pi + 180, 360) - 180
            Lat_err_submission = cat_data['Error_lat'] * 180 / np.pi

            fig = plt.figure(figsize=(15, 8))
            ax = fig.gca()

            for i in range(len(Lon_EM_vgb)):
                ellipse = Ellipse((Lon_EM_vgb[i], Lat_EM_vgb[i]), width=2 * Lon_err_EM_vgb[i], height=2 * Lat_err_EM_vgb[i], edgecolor='orange', facecolor='orange', alpha=0.5)
                ax.add_patch(ellipse)
                plt.annotate(Name_vgb[i], (Lon_EM_vgb[i], Lat_EM_vgb[i]), color='orange', xytext=(5, 5), fontsize=9, textcoords='offset points')
            ellipse.set_label('VGB Nb: ' + str(len(Lon_EM_vgb)))

            for i in range(len(Lon_submission)):
                ellipse = Ellipse((Lon_submission[i], Lat_submission[i]), width=2 * Lon_err_submission[i], height=2 * Lat_err_submission[i], edgecolor='b', facecolor='b', alpha=0.5)
                ax.add_patch(ellipse)
                plt.annotate(name_data[i], (Lon_submission[i], Lat_submission[i] + 5), color='b', xytext=(5, 5), fontsize=9, textcoords='offset points')
            ellipse.set_label(f'VGB ∩ {submission} Nb: {len(Lon_submission)}')

            plt.grid(True, which="both", ls="-")
            plt.xlabel(r'Ecliptic Longitude $\beta$ in $^\circ$')
            plt.ylabel(r'Ecliptic Latitude $\lambda$ in $^\circ$')
            plt.xlim((180, -180))
            plt.ylim((-90, 90))
            plt.legend()
            plt.savefig(output_file)
            plt.close()


    def analyze_missing_detections(self, team_name):
        """
        Analyze missing detections for a team and return relevant statistics.

        Parameters:
        ----------
        team_name : str
            Name of the team.

        Returns:
        -------
        dict
            Statistics on missing detections including total count and list of missing indices.
        """
        missing = self.gb_eval[team_name].get_missing()
        missing_indices = [m['index'] for m in missing]
        return {
            'total_missing': len(missing_indices),
            'missing_indices': missing_indices
        }

    def generate_detailed_report(self, team_name, output_file):
        """
        Generate a detailed report summarizing the team's performance.

        Parameters:
        ----------
        team_name : str
            Name of the team.
        output_file : str
            Path to save the report.
        """
        overlap_stats = self.calculate_overlap_statistics(team_name)
        snr_stats = self.analyze_team_snr(team_name)
        missing_stats = self.analyze_missing_detections(team_name)

        with open(output_file, 'w') as report:
            report.write(f"Detailed Report for Team: {team_name}\n")
            report.write("=" * 50 + "\n")
            report.write("Overlap Statistics:\n")
            for key, value in overlap_stats.items():
                report.write(f"{key}: {value}\n")
            report.write("\nSNR Statistics:\n")
            for key, value in snr_stats.items():
                report.write(f"{key}: {value}\n")
            report.write("\nMissing Detections:\n")
            report.write(f"Total Missing: {missing_stats['total_missing']}\n")
            report.write(f"Missing Indices: {missing_stats['missing_indices']}\n")
        print(f"Report saved to {output_file}")

    def ParamsposteriorVGB(self, nstd, name1, name2, Params_set_index, index_cat_1_2):
        """
        Generate and save posterior distribution plots for matched verification binaries (VGB).

        This method visualizes posterior distributions by comparing the parameter sets 
        between two teams or between a team and the reference VGB data.

        Parameters:
        ----------
        nstd : int
            Number of standard deviations used for filtering the dataset (e.g., 1, 2, or 3).
        name1 : str
            Name of the first team (e.g., 'APC', 'USA', 'ETH', 'AEI', 'GEE').
        name2 : str
            Name of the second team or 'VGB' for reference data comparison.
        Params_set_index : int
            Index indicating which parameter set from `self.Params_sets` to use.
        index_cat_1_2 : int
            Index of the matched VGB pair in the posterior data.

        Returns:
        -------
        None

        Workflow:
        --------
        1. Retrieve the gravitational wave datasets (`gb1`, `gb2`) for the two teams.
        2. Load the corresponding posterior data file based on the parameter set and teams.
        3. Generate a unique save path for the plot.
        4. Visualize the posterior distributions using `plot_posteriors_VGB`.
        5. Print diagnostic information and open the saved plot directory in Nautilus.

        File Structure:
        ---------------
        Posterior data is loaded from the following path:
        `SrcFolder/FusionL3/{nstd}STD/{name1}_{name2}/Data/{save_string}.csv`

        The resulting plot is saved to:
        `SrcFolder/FusionL3/{nstd}STD/{name1}_{name2}/MatchPosteriors/{save_string}Nb_{index_cat_1_2}.png`

        Example:
        --------
        >>> fusion_checker.ParamsposteriorVGB(2, 'APC', 'VGB', 0, 5)
        This will generate a posterior plot for the first parameter set with APC compared to VGB,
        considering the 2-STD filter and saving the plot for the 6th matched pair.

        """
        gb1 = self.nametogb(name1)
        gb2 = gb1 if name2 == 'VGB' else self.nametogb(name2)
        Name1, Name2 = self.nametoTeamname(name1), self.nametoTeamname(name2)
        cat1, cat2 = self.nametocat(name1), self.nametocat(name2)
        Params_set = self.Params_sets[Params_set_index]
        save_string = '_'.join([params[:3] for params in Params_set]) + '_' + Name1 + '_' + Name2

        srcload = os.path.join(
            self.src_folder, 'FusionL3', f'{nstd}STD', f'{name1}_{name2}', 'Data', f'{save_string}.csv'
        )
        df = pd.read_csv(srcload)
        Latexparams = self.Latex_params_sets[Params_set_index]

        print(f'Params set: {Latexparams}, Nstd = {nstd}, {Name1}_{Name2}, Index: {index_cat_1_2}')
        
        save_dir = os.path.join(self.src_folder, 'FusionL3', f'{nstd}STD', f'{name1}_{name2}', 'MatchPosteriors')
        os.makedirs(save_dir, exist_ok=True)

        savefigpos = os.path.join(save_dir, f'{save_string}Nb_{index_cat_1_2}.png')
        self.plot_posteriors_VGB(
            df['Index_cat_1'][index_cat_1_2], gb1, cat1, Name1,
            df['Index_cat_2'][index_cat_1_2], gb2, cat2, Name2, savefigpos
        )

        print(f'Matched Indices: {df["Index_cat_1"][index_cat_1_2]}, {df["Index_cat_2"][index_cat_1_2]}')
        print(f'nautilus {save_dir}')
               
