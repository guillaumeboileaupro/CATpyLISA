from Convergence import ConvergenceAnalysis
from compute_overlap_statistics import OverlapEvaluator
from gbeval import GBEval
import numpy as np
import os
from matplotlib import rc, rcParams
import logging
import yaml
from catpylisa.config import load_config
from catpylisa.scientific_config import parse_float, parse_int, workflow_overrides
APP_CONFIG = load_config()
WORKDIR = str(APP_CONFIG.workdir)
PROJECT_ROOT = str(APP_CONFIG.project_root)

rc('text', usetex=True)
rc('font', family='serif', serif=['Computer Modern Roman'])
logging.getLogger('matplotlib.mathtext').setLevel(logging.ERROR)

def generate_data():
    trace = np.random.normal(0, 1, 1000)
    data = [np.random.normal(0, 1, 1000) for _ in range(5)]
    posteriors = [np.random.normal(0, 1, 1000) for _ in range(8)]
    return trace, data, posteriors

if __name__ == "__main__":
    workdir = WORKDIR
    overrides = workflow_overrides("gb-convergence")
    analysis = ConvergenceAnalysis(
        workdir,
        Nb_std=parse_int(overrides.get("initial_nb_std"), 5),
        Npart=parse_int(overrides.get("initial_npart"), 5),
        window_size=parse_int(overrides.get("initial_window_size"), 30),
    )

    save_path = workdir + "/Figures/Issue "

    report_save_path = save_path + "/Reports"
    if not os.path.exists(report_save_path):
        os.makedirs(report_save_path)

    if not os.path.exists(save_path):
        os.makedirs(save_path)
        print(f"Created directory: {save_path}")
    else:
        print(f"Directory already exists: {save_path}")

    analysis.set_window_size(parse_int(overrides.get("analysis_window_size"), 50))
    analysis.set_Nb_std(parse_int(overrides.get("analysis_nb_std"), 3))
    analysis.set_Npart(parse_int(overrides.get("analysis_npart"), 10))
    
    trace, data, posteriors = generate_data()
    
    changepoints, moving_avg = analysis.detect_changepoints_with_threshold(trace)
    #print("Changepoints:", changepoints)

    gb_apc = GBEval('apc-l2it', workdir)
    gb_usa = GBEval('msfc-montana', workdir)
    gb_eth = GBEval('eth', workdir)
    gb_aei = GBEval('erebor', workdir)
    gb_gee = GBEval('Gee-moo', workdir)

    dfAPC = analysis.load_team_data("apc-l2it", "APC_full.csv")
    dfUSA = analysis.load_team_data("msfc-montana", "USA_full.csv")
    dfETH = analysis.load_team_data("eth", "ETH_full.csv")
    dfAEI = analysis.load_team_data("erebor", "AEI_full.csv")
    dfGEE = analysis.load_team_data("Gee-moo", "GEE_full.csv")

    print("APC Data:", dfAPC.head())
    print("USA Data:", dfUSA.head())
    print("ETH Data:", dfETH.head())
    print("AEI Data:", dfAEI.head())
    print("GEE Data:", dfGEE.head())
    
    teams = [ "erebor", "Gee-moo", "apc-l2it", "msfc-montana", "eth"]
    
    save_path = os.path.join(WORKDIR, "Missing_Posteriors")
    os.makedirs(save_path, exist_ok=True)

    missing_data = {}
    for team in teams:
        missing_data[team] = analysis.check_missing_posteriors(team, save_path)

    print("Missing posterior indices per team:", missing_data)
    
   
    evaluators = {team: OverlapEvaluator(team_name=team, workdir=workdir, submitted_noise=True) for team in teams}

    for team, evaluator in evaluators.items():
        color = evaluator.get_team_color(team.split('-')[0].upper())
        print(f"Team {team} has color {color}")

    moving_cov = analysis.moving_covariance(data)
    #print("Moving Covariance:", moving_cov)

    is_converged = analysis.check_convergence(posteriors, threshold=parse_float(overrides.get("convergence_threshold"), 0.1))
    #print("Convergence Status:", is_converged)

    moving_std_dev = analysis.moving_std(trace)
    #print("Moving Standard Deviation:", moving_std_dev)

    moving_var = analysis.moving_variance(trace)
    #print("Moving Variance:", moving_var)
    """
    x = np.linspace(0, 10, 10)
    Y = np.sin(x)
    new_x = np.linspace(0, 10, 50)
    interpolated_Y = analysis.interpol(x, new_x, Y)
    #print("Interpolated values:", interpolated_Y)

    Y_old = np.linspace(0, 10, 50)
    rescaled_X = analysis.rescaleX(Y_old, 100)
    print("Rescaled X:", rescaled_X)
    """
    integer_list = [1, 3, 5, 7, 8, 10, 12, 13]
    consecutive_pairs_check = analysis.check_consecutive_pairs(integer_list)
    print("Consecutive Pairs Check:", consecutive_pairs_check)

    consecutive_group_result = analysis.check_consecutive_group([1, 2, 3, 5, 6, 7, 9])
    print("Consecutive Group Result:", consecutive_group_result)

    team_gb = analysis.nametogb("APC")
    print("Team GBEval instance:", team_gb)

    team_name = analysis.nametoTeamname("APC")
    print("Team name:", team_name)

    catalog = analysis.nametocat("APC")
    print("Catalog head:", catalog.head())

    team_color = analysis.colorsub("apc-l2it")
    print("Team color:", team_color)

    analysis.plot_with_threshold(trace=trace, save_path=save_path, Name='APC', i_sub=0, IndexName=0)
    analysis.plot_chains_GB(index=0, name='APC', residual=False, save_path=save_path)

    Name_keys = ['Frequency', 'Amplitude', 'fdot', 'lat', 'lon', 'iota', 'phi', 'Pol']
    Name_OnOFF = [1, 0, 1, 0, 1, 1, 0, 1]

    filtered_keys = analysis.new_Name_keys(Name_keys, Name_OnOFF)
    print("Filtered Name Keys:", filtered_keys)

    N = np.random.randint(0, 3, (8, 100))  
    stacked_histogram = analysis.stack_hist(N)
    print("Stacked Histogram:", stacked_histogram)

    Tab_APC = analysis.process_team_data("APC", dfAPC, gb_apc, save_path)
    Tab_USA = analysis.process_team_data("USA", dfUSA, gb_usa, save_path)
    Tab_ETH = analysis.process_team_data("ETH", dfETH, gb_eth, save_path)
    Tab_AEI = analysis.process_aei_data(dfAEI, gb_aei, save_path)
    Tab_GEE = analysis.process_team_data("GEE", dfGEE, gb_gee, save_path)
    """
    print("Tab_APC:", Tab_APC)
    print("Tab_USA:", Tab_USA)
    print("Tab_ETH:", Tab_ETH)
    print("Tab_AEI:", Tab_AEI)
    print("Tab_GEE:", Tab_GEE)
    """
    data_dict = {'APC': Tab_APC, 'USA': Tab_USA, 'ETH': Tab_ETH, 'AEI': Tab_AEI, 'GEE': Tab_GEE}
    
    submission_instances = {'apc-l2it': gb_apc, 'msfc-montana': gb_usa, 'eth': gb_eth, 'erebor': gb_aei,'Gee-moo': gb_gee}

    submission_sizes = {'apc-l2it': gb_apc.sub_cat.shape[0], 'msfc-montana': gb_usa.sub_cat.shape[0], 'eth': gb_eth.sub_cat.shape[0], 'erebor': gb_aei.sub_cat.shape[0], 'Gee-moo': gb_gee.sub_cat.shape[0]}
    
    analysis.plot_issues(data_dict, save_path, log_scale=False)
    analysis.plot_issues(data_dict, save_path, log_scale=True)
    analysis.plot_issues_rate(data_dict, submission_instances, save_path, log_scale=False)
    analysis.plot_issues_rate(data_dict, submission_instances, save_path, log_scale=True)

    L_APC = np.loadtxt(f"{save_path}/APC_dismatch_Post_Sub.txt")
    L_USA = np.loadtxt(f"{save_path}/USA_dismatch_Post_Sub.txt")
    L_ETH = np.loadtxt(f"{save_path}/ETH_dismatch_Post_Sub.txt")
    L_AEI = np.loadtxt(f"{save_path}/AEI_dismatch_Post_Sub.txt")
    L_GEE = np.loadtxt(f"{save_path}/GEE_dismatch_Post_Sub.txt")
    
    analysis.plot_distribution_issues('APC', L_APC, gb_apc, save_path, log_scale=False)
    analysis.plot_distribution_issues('USA', L_USA, gb_usa, save_path, log_scale=True)
    analysis.plot_distribution_issues('ETH', L_ETH, gb_eth, save_path, log_scale=True)
    analysis.plot_distribution_issues('AEI', L_AEI, gb_aei, save_path, log_scale=False)
    analysis.plot_distribution_issues('GEE', L_GEE, gb_gee, save_path, log_scale=False)
    N_Good_channel_APC, Pb_Conv_APC, Where_APC = analysis.calculate_team_issues(L_APC)
    analysis.plot_team_distributions("APC", gb_apc, Where_APC, save_path)
    """
    print("N_Good_channel_APC:", N_Good_channel_APC)
    print("Pb_Conv_APC:", Pb_Conv_APC)
    print("Where_APC:", Where_APC)    
    """
    N_Good_channel_USA, Pb_Conv_USA, Where_USA = analysis.calculate_team_issues(L_USA)
    analysis.plot_team_distributions("USA", gb_usa, Where_USA, save_path)
    """
    print("N_Good_channel_USA:", N_Good_channel_USA)
    print("Pb_Conv_USA:", Pb_Conv_USA)
    print("Where_USA:", Where_USA)    
    """
    N_Good_channel_ETH, Pb_Conv_ETH, Where_ETH = analysis.calculate_team_issues(L_ETH)
    analysis.plot_team_distributions("ETH", gb_eth, Where_ETH, save_path)
    """
    print("N_Good_channel_ETH:", N_Good_channel_ETH)
    print("Pb_Conv_ETH:", Pb_Conv_ETH)
    print("Where_ETH:", Where_ETH)    
    """
    
    N_Good_channel_AEI, Pb_Conv_AEI, Where_AEI = analysis.calculate_team_issues(L_AEI)
    analysis.plot_team_distributions("AEI", gb_aei, Where_AEI, save_path)
    """
    print("N_Good_channel_AEI:", N_Good_channel_AEI)
    print("Pb_Conv_AEI:", Pb_Conv_AEI)
    print("Where_AEI:", Where_AEI)    
    """
    N_Good_channel_GEE, Pb_Conv_GEE, Where_GEE = analysis.calculate_team_issues(L_GEE)
    analysis.plot_team_distributions("GEE", gb_gee, Where_GEE, save_path)
    """
    print("N_Good_channel_GEE:", N_Good_channel_GEE)
    print("Pb_Conv_GEE:", Pb_Conv_GEE)
    print("Where_GEE:", Where_GEE)
    """
    
    teams = ["APC", "USA", "ETH", "AEI", "GEE"]
    data_L = [L_APC, L_USA, L_ETH, L_AEI, L_GEE]
    
    for team, L_team in zip(teams, data_L):
        N_Good_channel, Pb_Conv, Where = analysis.calculate_team_issues(L_team)
        """
        print(f"========== Results for Team: {team} ==========")
        print(f"Number of Good Channels: {N_Good_channel}")
        print(f"Problematic convergence Indices (Pb_Conv): {Pb_Conv}")
        print(f"Indices of convergence for Each Parameter (Where):")
        for i, param in enumerate(Name_keys):
            print(f"  {param}: {Where[i]}")
        print("=============================================\n")
        """
        report_file = os.path.join(report_save_path, f"{team}_conv_report.txt")
        with open(report_file, "w") as f:
            f.write(f"========== Results for Team: {team} ==========\n")
            f.write(f"Number of Good Channels: {N_Good_channel}\n")
            f.write(f"Problematic convergence Indices (Pb_Conv): {Pb_Conv}\n")
            f.write(f"Indices of convergence for Each Parameter (Where):\n")
            for i, param in enumerate(Name_keys):
                f.write(f"  {param}: {Where[i]}\n")
            f.write("=============================================\n")
        
    
    L_APC = analysis.process_jumps("APC", gb_apc, save_path)
    L_USA = analysis.process_jumps("USA", gb_usa, save_path)
    L_ETH = analysis.process_jumps("ETH", gb_eth, save_path)
    L_AEI = analysis.process_aei_jumps(gb_aei, save_path)
    L_GEE = analysis.process_jumps("GEE", gb_gee, save_path)

    Tab_APC = analysis.stack_hist(L_APC.T + 1)
    Tab_USA = analysis.stack_hist(L_USA.T + 1)
    Tab_ETH = analysis.stack_hist(L_ETH.T + 1)
    Tab_AEI = analysis.stack_hist(L_AEI.T + 1)
    Tab_GEE = analysis.stack_hist(L_GEE.T + 1)    

    analysis.plot_jumps(data_dict, save_path, log_scale=False)
    analysis.plot_jumps(data_dict, save_path, log_scale=True)    
    analysis.plot_jumps_rate(data_dict, submission_instances, save_path, log_scale=False)
    analysis.plot_jumps_rate(data_dict, submission_instances, save_path, log_scale=True)


    teams = ["APC", "USA", "ETH", "AEI", "GEE"]
    data_L = [L_APC, L_USA, L_ETH, L_AEI, L_GEE]

    for team, L_team in zip(teams, data_L):
        N_Good_channel, Pb_Jumps, Where = analysis.process_team_jumps(L_team, Name_keys)
        """
        print(f"========== Results for Team: {team} ==========")
        print(f"Number of Good Channels: {N_Good_channel}")
        print(f"Problematic Jumps Indices (Pb_Jumps): {Pb_Jumps}")
        print(f"Indices of Jumps for Each Parameter (Where):")
        for i, param in enumerate(Name_keys):
            print(f"  {param}: {Where[i]}")
        print("=============================================\n")
        """
        report_file = os.path.join(report_save_path, f"{team}_jumps_report.txt")
        with open(report_file, "w") as f:
            f.write(f"========== Results for Team: {team} ==========\n")
            f.write(f"Number of Good Channels: {N_Good_channel}\n")
            f.write(f"Problematic Jumps Indices (Pb_Jumps): {Pb_Jumps}\n")
            f.write(f"Indices of Jumps for Each Parameter (Where):\n")
            for i, param in enumerate(Name_keys):
                f.write(f"  {param}: {Where[i]}\n")
            f.write("=============================================\n")
    
    N_Good_channel_APC, Pb_Jumps_APC, Where_APC = analysis.process_team_jumps(L_APC, Name_keys)
    N_Good_channel_USA, Pb_Jumps_USA, Where_USA = analysis.process_team_jumps(L_USA, Name_keys)
    N_Good_channel_ETH, Pb_Jumps_ETH, Where_ETH = analysis.process_team_jumps(L_ETH, Name_keys)
    N_Good_channel_AEI, Pb_Jumps_AEI, Where_AEI = analysis.process_team_jumps(L_AEI, Name_keys)
    N_Good_channel_GEE, Pb_Jumps_GEE, Where_GEE = analysis.process_team_jumps(L_GEE, Name_keys)
    
    analysis.plot_chains_GB(15, 'APC', True, 'S')
 
    data = list(gb_eth.get_pdf(i_sub=Pb_Jumps_ETH[0])['FrequencyDerivative'])
    analysis.plot_with_threshold(trace=data, Name= 'ETH')

    analysis.set_window_size(30)
    analysis.set_Nb_std(5)
    analysis.set_Npart(9)
    analysis.plot_with_threshold(Name='ETH', i_sub=22, IndexName=0)

    analysis.set_window_size(40)
    analysis.plot_with_threshold(Name='ETH', i_sub=22, IndexName=0)

    analysis.set_Nb_std(3)
    analysis.plot_with_threshold(Name='APC', i_sub=188, IndexName=0)
    analysis.plot_with_threshold(Name='USA', i_sub=8567, IndexName=1)

    analysis.set_Nb_std(4)
    analysis.plot_with_threshold(Name='APC', i_sub=Where_APC[1][0], IndexName=1)

    posteriors = [list(np.array(gb_usa.get_pdf(i_sub=8569).tolist()).T[i]) for i in [2, 1, 12, 7, 6]]
    data = posteriors[0]

    if len(analysis.detect_changepoints_with_threshold(data)[0]) != 0:
        print("Jumps have been detected. Distributions unconverged.")
    else:
        print("No jump detected. Distributions converged.")

    analysis.plot_with_threshold(data)

    posteriors = [list(np.array(gb_usa.get_pdf(i_sub=8567).tolist()).T[i]) for i in [2, 1, 12, 7, 6]]
    data = posteriors[0]

    if len(analysis.detect_changepoints_with_threshold(data)[0]) != 0:
        print("Abrupt jumps have been detected. The distributions do not converge.")
    else:
        print("No abrupt jumps detected. The distributions appear to converge.")

    analysis.plot_with_threshold(data)
  
 
