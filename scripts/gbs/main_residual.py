from  catpylisa.gbs.gbeval import GBEval
from  catpylisa.gbs.residual import ResidualAnalyzer
import os
import yaml
from ldc.common.series import FrequencySeries

config_file = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(config_file, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)

workdir = config.get("workdir")
sangria = os.path.join(workdir, "LDC2_sangria_training_v2.h5")
residual_figure_folder = os.path.join(workdir, "Figures", "Residual")
os.makedirs(residual_figure_folder, exist_ok=True)


gb_apc = GBEval("apc-l2it", workdir, submitted_noise=True)
gb_usa = GBEval("msfc-montana", workdir, submitted_noise=True)
gb_eth = GBEval("eth", workdir, submitted_noise=True)
gb_aei = GBEval("erebor", workdir, submitted_noise=True)
gb_gee = GBEval("Gee-moo", workdir, submitted_noise=True)

GBs = {gb_apc.team: gb_apc,
       gb_usa.team: gb_usa,
       gb_eth.team: gb_eth,
       gb_aei.team: gb_aei,
       gb_gee.team: gb_gee}

for gb in GBs.values():
    gb.load_from_workspace()

analyzer = ResidualAnalyzer(workdir, sangria, residual_figure_folder)

analyzer.compute_sangria_components()
results = {}

for team_name, gb in GBs.items():
    print(f"Processing team: {team_name}")
    results[team_name] = analyzer.get_team_residual_psd(team_name, gb)
    analyzer.plot_team_residual_psd(team_name, results[team_name])

analyzer.compute_sangria_components()    
analyzer.plot_sangria_psds(output_path=os.path.join(residual_figure_folder, "Sangria"))
 
analyzer.plot_full_residual_dashboard(results_dict=results, gb_dict=GBs, output_path=os.path.join(residual_figure_folder, "Full_Residual_Summary"))

analyzer.compute_sangria_components()
output_path_prefix = os.path.join(residual_figure_folder, "Sangria_time_series")
analyzer.plot_time_series_by_channel(output_path_prefix)

output_path = os.path.join(residual_figure_folder, "Sangria_time_series_all")
analyzer.plot_time_series_all_channels(output_path)
