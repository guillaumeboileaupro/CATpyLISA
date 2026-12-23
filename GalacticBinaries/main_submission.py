import os

from catpylisa.config import load_config
from catpylisa.scientific_config import parse_bool, parse_int, workflow_overrides
from gbeval import GBEval
from submission_merger import SubmissionMerger


APP_CONFIG = load_config()
WORKDIR = str(APP_CONFIG.workdir)
MERGE_FOLDER = os.path.join(WORKDIR, "Figures", "Merge")
os.makedirs(MERGE_FOLDER, exist_ok=True)

if not WORKDIR:
    raise ValueError("WORKDIR is not defined in the active CATpyLISA configuration")


TEAM_ALIASES = {
    "APC": "apc-l2it",
    "USA": "msfc-montana",
    "ETH": "eth",
    "AEI": "erebor",
    "GEE": "Gee-moo",
}


def _parse_params_set(raw_value: str | None) -> list[str]:
    value = raw_value or "Frequency,Amplitude"
    return [part.strip() for part in value.split(",") if part.strip()]


def _load_team(team_name: str) -> GBEval:
    resolved = TEAM_ALIASES.get(team_name.strip().upper(), team_name.strip())
    return GBEval(resolved, WORKDIR)


def _run_merge_branch(
    merger: SubmissionMerger,
    *,
    results,
    folder_name: str,
    nstd: int,
    params_set: list[str],
    i_sub1: int,
    i_sub2: int,
    apply_reweighting: bool,
    prior_label: str,
    save_density_plot: bool,
    save_histogram_plot: bool,
    save_combined_figures: bool,
) -> None:
    merger.save_results_to_csv(results["combined"], folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting)
    if save_density_plot:
        merger.plot_density(results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting, prior_label)
    if save_histogram_plot:
        merger.plot_histogram(results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting, prior_label)
    if save_combined_figures:
        merger.save_figures(results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting, prior_label)
    summary = merger.compile_results(results, folder_name, nstd, params_set, i_sub1, i_sub2, apply_reweighting)
    branch_name = "reweighted" if apply_reweighting else "flat"
    print(f"{branch_name} merge summary:")
    print(summary)


def main() -> int:
    overrides = workflow_overrides("gb-submission")

    team_a = str(overrides.get("team_a", "APC")).strip().upper()
    team_b = str(overrides.get("team_b", "USA")).strip().upper()
    folder_name = str(overrides.get("folder_name", f"{team_a}_{team_b}")).strip() or f"{team_a}_{team_b}"
    nstd = parse_int(overrides.get("nstd"), 1)
    params_set = _parse_params_set(overrides.get("params_set"))
    fusion_row_index = parse_int(overrides.get("fusion_row_index"), 57)
    run_unweighted = parse_bool(overrides.get("run_unweighted"), True)
    run_reweighted = parse_bool(overrides.get("run_reweighted"), True)
    use_dynamic_prior = parse_bool(overrides.get("use_dynamic_prior"), True)
    save_density_plot = parse_bool(overrides.get("save_density_plot"), True)
    save_histogram_plot = parse_bool(overrides.get("save_histogram_plot"), True)
    save_combined_figures = parse_bool(overrides.get("save_combined_figures"), True)

    gb1 = _load_team(team_a)
    gb2 = _load_team(team_b)
    merger = SubmissionMerger(workdir=WORKDIR, saveFolder=MERGE_FOLDER)

    fusion_result = merger.load_fusion_data(nstd, params_set, gb1, gb2, folder_name, folder_name, "STD")
    if fusion_result.empty:
        raise ValueError("Fusion data is empty, cannot proceed.")
    if "Index_cat_1" not in fusion_result.columns or "Index_cat_2" not in fusion_result.columns:
        raise ValueError("Required index columns 'Index_cat_1' and 'Index_cat_2' are missing.")
    if fusion_row_index < 0 or fusion_row_index >= len(fusion_result):
        raise ValueError(f"fusion_row_index={fusion_row_index} is outside the fusion table bounds [0, {len(fusion_result) - 1}]")

    i_sub1 = int(fusion_result.iloc[fusion_row_index]["Index_cat_1"])
    i_sub2 = int(fusion_result.iloc[fusion_row_index]["Index_cat_2"])

    pdf1 = gb1.get_pdf(i_sub=i_sub1)
    pdf2 = gb2.get_pdf(i_sub=i_sub2)
    params_pdf = merger.params_pdf
    submission_a = {param: pdf1[param] for param in params_pdf if param in pdf1.dtype.names}
    submission_b = {param: pdf2[param] for param in params_pdf if param in pdf2.dtype.names}

    print(f"Submission merger: {team_a} vs {team_b}")
    print(f"Fusion label: {folder_name}")
    print(f"Row index: {fusion_row_index}")
    print(f"Source indices: {i_sub1}, {i_sub2}")
    print(f"Parameters: {', '.join(params_set)}")

    if run_unweighted:
        results = merger.merge_submissions(submission_a, submission_b, apply_reweighting=False)
        merger.save_results(results, folder_name, nstd, params_set, i_sub1, i_sub2)
        _run_merge_branch(
            merger,
            results=results,
            folder_name=folder_name,
            nstd=nstd,
            params_set=params_set,
            i_sub1=i_sub1,
            i_sub2=i_sub2,
            apply_reweighting=False,
            prior_label="flat",
            save_density_plot=save_density_plot,
            save_histogram_plot=save_histogram_plot,
            save_combined_figures=save_combined_figures,
        )

    if run_reweighted:
        prior_label = "dynamic-gaussian" if use_dynamic_prior else "gaussian"
        results_rw = merger.merge_submissions(
            submission_a,
            submission_b,
            apply_reweighting=True,
            use_dynamic_prior=use_dynamic_prior,
        )
        _run_merge_branch(
            merger,
            results=results_rw,
            folder_name=folder_name,
            nstd=nstd,
            params_set=params_set,
            i_sub1=i_sub1,
            i_sub2=i_sub2,
            apply_reweighting=True,
            prior_label=prior_label,
            save_density_plot=save_density_plot,
            save_histogram_plot=save_histogram_plot,
            save_combined_figures=save_combined_figures,
        )

    if not run_unweighted and not run_reweighted:
        print("Nothing executed: both run_unweighted and run_reweighted are disabled.")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
