from  catpylisa.gbs.submission_merger import SubmissionMerger
import numpy as np
from  catpylisa.gbs.gbeval import GBEval
import yaml
import os

config_file = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(config_file, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)

workdir = config.get("workdir")
Merge_folder = os.path.join(workdir, "Figures", "Merge")
os.makedirs(Merge_folder, exist_ok=True)

if not workdir:
    raise ValueError("WORKDIR is not defined in config.yaml")

#gb_eth = GBEval("eth", workdir)
gb_apc = GBEval("apc-l2it", workdir)
gb_usa = GBEval("msfc-montana", workdir)
#gb_aei = GBEval("erebor", workdir)
#gb_gee = GBEval("Gee-moo", workdir)

prior_params = {"prior_Frequency": lambda x: np.ones_like(x),
                "prior_Amplitude": lambda x: np.ones_like(x),
                "prior_FrequencyDerivative": lambda x: np.ones_like(x),
                "prior_EclipticLatitude": lambda x: np.ones_like(x),
                "prior_EclipticLongitude": lambda x: np.ones_like(x),
                "prior_Inclination": lambda x: np.ones_like(x),
                "prior_InitialPhase": lambda x: np.ones_like(x),
                "prior_Polarization": lambda x: np.ones_like(x)}

merger = SubmissionMerger(workdir=workdir, saveFolder = Merge_folder)

folder_name = "APC_USA"
nstd = 1
params_set = ['Frequency', 'Amplitude']
gb1 = gb_apc
gb2 = gb_usa

fusion_result = merger.load_fusion_data(nstd, params_set, gb1, gb2, folder_name, folder_name, "STD")


params_pdf = merger.params_pdf

if fusion_result.empty:
    raise ValueError("Fusion data is empty, cannot proceed.")


if "Index_cat_1" not in fusion_result.columns or "Index_cat_2" not in fusion_result.columns:
    raise ValueError("Required index columns 'Index_cat_1' and 'Index_cat_2' are missing.")

i_sub1 = int(fusion_result.iloc[57]["Index_cat_1"])
i_sub2 = int(fusion_result.iloc[57]["Index_cat_2"])

params_pdf = merger.params_pdf

pdf1 = gb1.get_pdf(i_sub=i_sub1)
pdf2 = gb2.get_pdf(i_sub=i_sub2)

submission_a = {param: pdf1[param] for param in params_pdf if param in pdf1.dtype.names}
submission_b = {param: pdf2[param] for param in params_pdf if param in pdf2.dtype.names}

apply_reweighting = False
prior_label = "flat"
prior_params = merger.get_prior_params(folder_name) if apply_reweighting else None

results = merger.merge_submissions(submission_a, submission_b, apply_reweighting)
merger.save_results(results, folder_name, nstd, params_set, i_sub1, i_sub2)
merger.save_results_to_csv(results["combined"], folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting)

merger.plot_density(results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting, prior_label)
merger.plot_histogram(results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting, prior_label)
merger.save_figures(results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting, prior_label)


df_summary = merger.compile_results(results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting)
print("Results without Reweighting:")

print(df_summary)
apply_reweighting = True
prior_label = "gaussian"

results_rw = merger.merge_submissions(submission_a, submission_b, apply_reweighting, use_dynamic_prior=True)

merger.plot_density(results_rw, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting, prior_label)
merger.plot_histogram(results_rw, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting, prior_label)
merger.save_figures(results_rw, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting, prior_label)

merger.save_results_to_csv(results_rw["combined"], folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting)

df_summary_reweighted = merger.compile_results(results_rw, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting)
print("Summary of results with reweighting:")
print(df_summary_reweighted)



sys.exit()



np.random.seed(42)
submission_a = {
    "post_param1": np.random.normal(1.5, 2, 10000),
    "post_param2": np.random.normal(-20, 0.3, 10000)
}

submission_b = {
    "post_param1": np.random.normal(1.5, 0.9, 20000),
    "post_param2": np.random.normal(-21, 0.35, 20000)
}


prior_params = {
    "prior_param1": lambda x: np.exp(-0.5 * ((x - 1.0) / 0.2) ** 2),
    "prior_param2": lambda x: np.exp(-0.5 * ((x + 20) / 0.3) ** 2)
}

"""
prior_params = {
    "prior_param1": SubmissionMerger.uniform_prior,
    "prior_param2": SubmissionMerger.uniform_prior
}
"""
merger = SubmissionMerger(prior_params)


results_with_reweighting = merger.merge_submissions(submission_a, submission_b, apply_reweighting=True)
results_without_reweighting = merger.merge_submissions(submission_a, submission_b, apply_reweighting=False)

merger.save_results_to_csv(results_with_reweighting["combined"], "merged_posteriors_with_reweighting.csv")
merger.save_results_to_csv(results_without_reweighting["combined"], "merged_posteriors_without_reweighting.csv")

df_results_with_reweighting = merger.compile_results(results_with_reweighting, apply_reweighting=True)
df_results_without_reweighting = merger.compile_results(results_without_reweighting, apply_reweighting=False)

print("Results with Reweighting:")
print(df_results_with_reweighting)

print("Results without Reweighting:")
print(df_results_without_reweighting)

merger.plot_density(results_with_reweighting["original_a"]["param1"], results_with_reweighting["original_b"]["param1"],
                    results_with_reweighting["reweighted_a"]["param1"], results_with_reweighting["reweighted_b"]["param1"],
                    results_with_reweighting["combined"]["param1"], prior_params["prior_param1"],
                    "Density Param1 (With Reweighting)",  
                    "density_param1_with_reweighting.png") 

merger.plot_density(results_with_reweighting["original_a"]["param2"], results_with_reweighting["original_b"]["param2"],
                    results_with_reweighting["reweighted_a"]["param2"], results_with_reweighting["reweighted_b"]["param2"],
                    results_with_reweighting["combined"]["param2"], prior_params["prior_param2"],
                    "Density Param2 (With Reweighting)",  
                    "density_param2_with_reweighting.png") 


merger.plot_density(results_without_reweighting["original_a"]["param1"], results_without_reweighting["original_b"]["param1"],
                    results_without_reweighting["reweighted_a"]["param1"], results_without_reweighting["reweighted_b"]["param1"],
                    results_without_reweighting["combined"]["param1"], prior_params["prior_param1"],
                    "Density Param1 (Without Reweighting)",  
                    "density_param1_without_reweighting.png")  

merger.plot_density(results_without_reweighting["original_a"]["param2"], results_without_reweighting["original_b"]["param2"],
                    results_without_reweighting["reweighted_a"]["param2"], results_without_reweighting["reweighted_b"]["param2"],
                    results_without_reweighting["combined"]["param2"], prior_params["prior_param2"],
                    "Density Param2 (Without Reweighting)",  
                    "density_param2_without_reweighting.png")  


merger.plot_histogram(results_with_reweighting["original_a"]["param1"], results_with_reweighting["original_b"]["param1"],
                      results_with_reweighting["reweighted_a"]["param1"], results_with_reweighting["reweighted_b"]["param1"],
                      results_with_reweighting["combined"]["param1"], prior_params["prior_param1"],
                      "Histogram Param1 (With Reweighting)",  
                      "hist_param1_with_reweighting.png")

merger.plot_histogram(results_with_reweighting["original_a"]["param2"], results_with_reweighting["original_b"]["param2"],
                      results_with_reweighting["reweighted_a"]["param2"], results_with_reweighting["reweighted_b"]["param2"],
                      results_with_reweighting["combined"]["param2"], prior_params["prior_param2"],
                      "Histogram Param2 (With Reweighting)",  
                      "hist_param2_with_reweighting.png")


merger.plot_histogram(results_without_reweighting["original_a"]["param1"], results_without_reweighting["original_b"]["param1"],
                      results_without_reweighting["reweighted_a"]["param1"], results_without_reweighting["reweighted_b"]["param1"],
                      results_without_reweighting["combined"]["param1"], prior_params["prior_param1"],
                      "Histogram Param1 (Without Reweighting)",  
                      "hist_param1_without_reweighting.png")

merger.plot_histogram(results_without_reweighting["original_a"]["param2"], results_without_reweighting["original_b"]["param2"],
                      results_without_reweighting["reweighted_a"]["param2"], results_without_reweighting["reweighted_b"]["param2"],
                      results_without_reweighting["combined"]["param2"], prior_params["prior_param2"],
                      "Histogram Param2 (Without Reweighting)",  
                      "hist_param2_without_reweighting.png")



