from submission_merger import SubmissionMerger
import numpy as np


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



