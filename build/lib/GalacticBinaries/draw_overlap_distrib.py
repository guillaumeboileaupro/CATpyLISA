import os
import numpy as np
from tqdm import tqdm
from compute_overlap_statistics import OverlapEvaluator
from draw_overlap_distrib import plot_posteriors
import yaml
CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
PROJECT_ROOT = config.get("project_root") or os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
print(f"Project root directory: {PROJECT_ROOT}")


def main():
    """
    Main script to compute overlaps, scalar errors, and generate plots for Galactic Binaries.

    Key Features:
    --------------
    - Processes multiple teams to calculate overlaps and scalar errors.
    - Handles both "best" (highest SNR) and "worst" (lowest SNR) sources.
    - Generates:
        - Detailed overlap and scalar error plots.
        - Corner plots for posterior distributions.
        - Comparison plots for overlaps between all team configurations.
    - Saves results in organized directories under ../Figures.

    Workflow:
    ---------
    1. Load injection and submission catalogs for each team.
    2. Sort sources based on SNR (best/worst).
    3. Compute statistics for overlaps and scalar errors.
    4. Generate plots for individual sources and team comparisons.
    5. Save all figures in ../Figures/{TEAM}/{MODE}.
    """

    workdir = "/home/gboileau/Documents/Postdoc/Data"
    base_output_dir = "../Figures"
    teams = ["Gee-moo", "APC", "ETH", "AEI", "USA"]
    modes = ["best", "worst"]

    for team in teams:
        for mode in modes:
            """
            Create team-specific directories for the selected mode (best or worst).
            """
            team_output_dir = os.path.join(base_output_dir, team, mode.capitalize())
            if not os.path.exists(team_output_dir):
                os.makedirs(team_output_dir)

            """
            Initialize OverlapEvaluator for the team and load data.
            """
            evaluator = OverlapEvaluator(team_name=team, workdir=workdir, submitted_noise=True)
            inj, sub = evaluator.gb_eval.get_single_detection(thresh=0.0)

            """
            Compute statistics and retrieve sorted indices based on SNR.
            """
            stats, indices_original = evaluator.compute_statistics(sub=sub, mode=mode, num_sources=20)

            for i in tqdm(indices_original):
                snr = sub[i]["snr"]

                """
                Generate overlap and scalar error plots for individual sources.
                """
                evaluator.plot_detailed_statistics_single_team(
                    stats=stats,
                    index=i,
                    sub=sub,
                    inj=inj,
                    snr=snr,
                    output_dir=team_output_dir,
                )

                """
                Generate corner plots for posterior distributions.
                """
                evaluator.plot_posteriors(
                    inj=inj,
                    sub=sub,
                    i_sub=sub[i]["index"],
                    i_match=i,
                    output_dir=team_output_dir,
                )

                """
                Generate additional posterior plots using the standalone function.
                """
                plot_posteriors(
                    i_sub=sub[i]["index"],
                    i_match=i,
                )

    """
    Generate comparison plots for all configurations of teams.
    """
    for team1 in teams:
        for team2 in teams:
            if team1 != team2:
                comparison_dir = os.path.join(base_output_dir, f"Comparison_{team1}_vs_{team2}")
                if not os.path.exists(comparison_dir):
                    os.makedirs(comparison_dir)

                evaluator_team1 = OverlapEvaluator(team_name=team1, workdir=workdir, submitted_noise=True)
                evaluator_team2 = OverlapEvaluator(team_name=team2, workdir=workdir, submitted_noise=True)

                evaluator_team1.plot_detailed_statistics_team_comparison(
                    stats=None,
                    index=None,
                    output_dir=comparison_dir,
                    snr=None,
                    team1=team1,
                    team2=team2,
                )

    print("Processing complete. Results saved in ../Figures.")


if __name__ == "__main__":
    main()

