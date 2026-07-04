import os
import numpy as np
from tqdm.auto import tqdm
from GalacticBinaries.compute_overlap_statistics import OverlapEvaluator
import yaml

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

    workdir = WORKDIR
    base_output_dir = os.path.join(workdir, "Figures", "Overlap_distrib")
    teams = ["APC", "USA"]#["USA", "ETH", "APC", "AEI", "GEE"]
    modes = ["best", "worst"]
    num_sources=2
    
    for team in teams:
        for mode in modes:
            """
            Create team-specific directories for the selected mode (best or worst).
            """
            team_output_dir = os.path.join(base_output_dir, team, mode.capitalize())
            os.makedirs(team_output_dir, exist_ok=True)

            """
            Initialize OverlapEvaluator for the team and load data.
            """
            evaluator = OverlapEvaluator(team_name=team, workdir=workdir, submitted_noise=True)
            inj, sub = evaluator.gb_eval.get_single_detection(thresh=0.0)

            """
            Compute statistics and retrieve sorted indices based on SNR.
            """
            if mode == "worst":
                indices_sorted = np.argsort(sub["snr"])[:num_sources]
            elif mode == "best":
                indices_sorted = np.argsort(sub["snr"])[-num_sources:]
            else:
                raise ValueError("Invalid mode. Choose 'worst' or 'best'.")
            indices_original = indices_sorted[np.argsort(indices_sorted)]    
            
            for source_idx in tqdm(indices_original): 
                stats = evaluator.compute_statistics(sub=sub, mode=mode, source_idx=source_idx)

                if "Tot_olap" not in stats or len(stats["Tot_olap"]) == 0:
                    print(f"WARNING: No valid Tot_olap for team {team}, skipping source {source_idx}...")
                    continue
                else:
                    snr = sub[source_idx]["snr"]
                    evaluator.plot_detailed_statistics_single_team(stats=stats, index=source_idx, sub=sub, inj=inj, snr=snr, output_dir=team_output_dir)
                    evaluator.plot_posteriors(inj=inj, sub=sub, i_sub=sub[source_idx]["index"], i_match=source_idx, output_dir=team_output_dir)
            
    
    """
    Generate comparison plots for all configurations of teams.
    """    
    for team1 in teams:
        for team2 in teams:
            if team1 != team2:
                comparison_dir = os.path.join(base_output_dir, f"Comparison_{team1}_vs_{team2}")
                os.makedirs(comparison_dir, exist_ok=True)

                evaluator_team1 = OverlapEvaluator(team_name=team1, workdir=workdir, submitted_noise=True)
                inj, sub = evaluator_team1.gb_eval.get_single_detection(thresh=0.0)

                print(f"Processing comparison {team1} vs {team2}")

                indices_sorted = np.argsort(sub["snr"])[:num_sources]
                indices_original = indices_sorted[np.argsort(indices_sorted)]

                for source_idx in tqdm(indices_original, desc=f"Comparing {team1} vs {team2}"):
                    stats = evaluator_team1.compute_statistics(sub=sub, mode="worst", source_idx=source_idx)

                    if not stats or "Tot_olap" not in stats or len(stats["Tot_olap"]) == 0:
                        print(f"WARNING: No valid stats for team comparison {team1} vs {team2}, source {source_idx}. Skipping.")
                        continue

                    evaluator_team1.plot_detailed_statistics_team_comparison(stats=stats, index=source_idx, output_dir=comparison_dir, snr=sub[source_idx]["snr"], team1=team1, team2=team2)
                    evaluator_team1.plot_detailed_statistics(stats, source_idx, comparison_dir, sub[source_idx]["snr"], team1, team2)
                    evaluator_team1.plot_statistics(stats=stats, output_dir=comparison_dir)
                    
                comparison_dir = os.path.join(base_output_dir, f"Comparison_{team2}_vs_{team1}")
                os.makedirs(comparison_dir, exist_ok=True)

                evaluator_team2 = OverlapEvaluator(team_name=team2, workdir=workdir, submitted_noise=True)
                inj, sub = evaluator_team2.gb_eval.get_single_detection(thresh=0.0)

                print(f"Processing comparison {team2} vs {team1}")

                indices_sorted = np.argsort(sub["snr"])[:num_sources]
                indices_original = indices_sorted[np.argsort(indices_sorted)]

                for source_idx in tqdm(indices_original, desc=f"Comparing {team2} vs {team1}"):
                    stats = evaluator_team2.compute_statistics(sub=sub, mode="worst", source_idx=source_idx)

                    if not stats or "Tot_olap" not in stats or len(stats["Tot_olap"]) == 0:
                        print(f"WARNING: No valid stats for team comparison {team2} vs {team1}, source {source_idx}. Skipping.")
                        continue

                    evaluator_team2.plot_detailed_statistics_team_comparison(stats=stats, index=source_idx, output_dir=comparison_dir, snr=sub[source_idx]["snr"], team1=team2, team2=team1)                    
                    evaluator_team2.plot_detailed_statistics(stats, source_idx, comparison_dir, sub[source_idx]["snr"], team2, team1)
                    evaluator_team2.plot_statistics(stats=stats, output_dir=comparison_dir)
                
    print("Processing complete. Results saved in ../Figures.")    
 
if __name__ == "__main__":
    main()

