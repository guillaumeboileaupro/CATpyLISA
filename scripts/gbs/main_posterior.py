from  catpylisa.gbs.Posterior import PosteriorAnalyzer
from  catpylisa.gbs.gbeval import GBEval
import numpy as np
import pandas as pd
from numpy import array as ar
from numpy import log10 as l10
import os
import yaml
from matplotlib import rc, rcParams
import logging

rc('text', usetex=True)
rc('font', family='serif', serif=['Computer Modern Roman'])
logging.getLogger('matplotlib.mathtext').setLevel(logging.ERROR)

import warnings
warnings.filterwarnings("ignore", category=UserWarning)
import warnings
warnings.filterwarnings("ignore", message="Too few points to create valid contours", category=UserWarning)
import matplotlib
matplotlib.rcParams['axes.unicode_minus'] = False
import warnings
warnings.filterwarnings("ignore", category=UserWarning, module="matplotlib")
warnings.filterwarnings("ignore", category=UserWarning, module="corner")

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

if __name__ == "__main__":
    workdir = WORKDIR
    src_folder = os.path.join(workdir, "Figures/Compared_plots/Posterior_err/CornerPlot")
    if not os.path.exists(src_folder):
        os.makedirs(src_folder)
    
    analyzer = PosteriorAnalyzer(workdir, src_folder)  
    
    submission_paths = {'ETH': os.path.join(workdir, "DATA_error_from_posterior/ETH_full.csv"),
                        'APC': os.path.join(workdir, "DATA_error_from_posterior/APC_full.csv"),
                        'USA': os.path.join(workdir, "DATA_error_from_posterior/USA_full.csv"),
                        'AEI': os.path.join(workdir, "DATA_error_from_posterior/AEI_full.csv"),
                        'GEE': os.path.join(workdir, "DATA_error_from_posterior/GEE_full.csv")}

    npz_file_eth = pd.read_csv(submission_paths['ETH'])
    npz_file_apc = pd.read_csv(submission_paths['APC'])
    npz_file_usa = pd.read_csv(submission_paths['USA'])
    npz_file_aei = pd.read_csv(submission_paths['AEI'])
    npz_file_gee = pd.read_csv(submission_paths['GEE'])

    color_sub = {'ETH': 'g',
                 'APC': 'b',
                 'USA': 'r',
                 'AEI': 'orange',
                 'GEE': 'purple' }
    
    npz_file = {'ETH': npz_file_eth,
                'APC': npz_file_apc,
                'USA': npz_file_usa,
                'AEI': npz_file_aei,
                'GEE': npz_file_gee}

    data_submissions = {key: pd.read_csv(path) for key, path in submission_paths.items()}

    gb_eth = GBEval('eth', workdir)
    gb_apc = GBEval('apc-l2it', workdir)
    gb_usa = GBEval('msfc-montana', workdir)
    gb_aei = GBEval('erebor', workdir)
    gb_gee = GBEval('Gee-moo', workdir)    
    
    npz_file_inj = np.load(workdir+"/Injection/snrmin.npz", allow_pickle=True)
    Inj_igb = pd.read_csv(workdir+"/DATA_error_from_posterior/IGB_SNR_7.csv")
    Inj_dgb = pd.read_csv(workdir+"/DATA_error_from_posterior/DGB_SNR_7.csv")
    
    SNR_criteria = npz_file_inj['SNR'] >= 7
    Observable_criteria = analyzer.observe_true(npz_file_inj['Frequency'], npz_file_inj['Amplitude'], SNR_criteria, 7)
 
    DATA_criteria = ar([l10(npz_file_inj[param][Observable_criteria]) if param in ['Amplitude', 'Frequency', 'FrequencyDerivative', 'SNR'] else ar(npz_file_inj[param][Observable_criteria]) for param in ['Amplitude', 'Frequency', 'FrequencyDerivative', 'Inclination', 'EclipticLatitude', 'EclipticLongitude', 'InitialPhase', 'Polarization', 'SNR']])

    params_inj = ["Amplitude", "Frequency", "FrequencyDerivative", "Inclination", "EclipticLatitude", "EclipticLongitude", "InitialPhase", "Polarization", "SNR"]
    log_params_inj = ["Amplitude", "Frequency", "FrequencyDerivative", "SNR"]

    datasets_sources = {"DATA_injected": npz_file_inj,
                        "DATA_Inj_igb": Inj_igb,
                        "DATA_Inj_dgb": Inj_dgb,
                        "DATA_criteria": {key: npz_file_inj[key][Observable_criteria] for key in npz_file_inj.keys()},
                        "DATA_injected_reduce": gb_apc.inj_cat,
                        "DATA_injected_SNR": {key: npz_file_inj[key][npz_file_inj['SNR'] > 4] for key in npz_file_inj.keys()}}

    processed_datasets_sources = {key: ar([l10(data[param]) if param in log_params_inj and param in (data.keys() if isinstance(data, (dict, np.lib.npyio.NpzFile)) else data.columns) else ar(data[param]) for param in params_inj if param in (data.keys() if isinstance(data, (dict, np.lib.npyio.NpzFile)) else data.columns)]) for key, data in datasets_sources.items() if key != "DATA_injected_reduce"}

    reduce_data = datasets_sources["DATA_injected_reduce"]
    processed_datasets_sources["DATA_injected_reduce"] = ar([l10(abs(reduce_data[param])) if param in log_params_inj and param in params_inj else ar(reduce_data[param]) for param in params_inj if param in (reduce_data.keys() if isinstance(reduce_data, dict) else reduce_data.dtype.names)])

    DATA_injected = processed_datasets_sources["DATA_injected"]
    DATA_Inj_igb = processed_datasets_sources["DATA_Inj_igb"]
    DATA_Inj_dgb = processed_datasets_sources["DATA_Inj_dgb"]
    DATA_criteria = processed_datasets_sources["DATA_criteria"]
    DATA_injected_reduce = processed_datasets_sources["DATA_injected_reduce"]
    DATA_injected_SNR = processed_datasets_sources["DATA_injected_SNR"]

    Freqdot_data_sources = {key: ar([l10(abs(npz_file_inj['FrequencyDerivative'][cond])), l10(npz_file_inj['SNR'][cond])]).transpose()
        for key, cond in {"Freqdot_injected_pos": npz_file_inj['FrequencyDerivative'] > 0,
                          "Freqdot_criteria_pos": Observable_criteria & (npz_file_inj['FrequencyDerivative'] > 0),
                          "Freqdot_injected_neg": npz_file_inj['FrequencyDerivative'] < 1e-19,
                          "Freqdot_criteria_neg": Observable_criteria & (npz_file_inj['FrequencyDerivative'] < 1e-19)}.items()}


    parameters_data = {
        'Amplitude': {
            'data': {
                'ETH': ar([l10(npz_file_eth['Amplitude']), l10(npz_file_eth['Error_Amplitude'])]).transpose(),
                'USA': ar([l10(npz_file_usa['Amplitude'][npz_file_usa['Error_Amplitude'] < 0.01]),
                           l10(npz_file_usa['Error_Amplitude'][npz_file_usa['Error_Amplitude'] < 0.01])]).transpose(),
                'APC': ar([l10(npz_file_apc['Amplitude']), l10(npz_file_apc['Error_Amplitude'])]).transpose(),
                'AEI': ar([l10(npz_file_aei['Amplitude']), l10(npz_file_aei['Error_Amplitude'])]).transpose(),
                'GEE': ar([l10(npz_file_gee['Amplitude'][npz_file_gee['Error_Amplitude'] > 0]),
                           l10(npz_file_gee['Error_Amplitude'][npz_file_gee['Error_Amplitude'] > 0])]).transpose()
            },
            'labels': [r"$\log_{10} {\cal A}$", r"$\log_{10} \sigma_{\cal A}$"]
        },
        'Frequency': {
            'data': {
                'ETH': ar([l10(npz_file_eth['Frequency']), l10(npz_file_eth['Error_Frequency'])]).transpose(),
                'USA': ar([l10(npz_file_usa['Frequency']), l10(npz_file_usa['Error_Frequency'])]).transpose(),
                'APC': ar([l10(npz_file_apc['Frequency']), l10(npz_file_apc['Error_Frequency'])]).transpose(),
                'AEI': ar([l10(npz_file_aei['Frequency']), l10(npz_file_aei['Error_Frequency'])]).transpose(),
                'GEE': ar([l10(npz_file_gee['Frequency'][npz_file_gee['Error_Frequency'] > 0]),
                           l10(npz_file_gee['Error_Frequency'][npz_file_gee['Error_Frequency'] > 0])]).transpose()
            },
            'labels': [r"$\log_{10} f$", r"$\log_{10} \sigma_f$"]
        },
        'FrequencyDerivative': {
            'data': {
                'ETH': ar([l10(np.abs(npz_file_eth['fdot'])), l10(npz_file_eth['Error_fdot'])]).transpose(),
                'USA': ar([l10(np.abs(npz_file_usa['fdot'])), l10(npz_file_usa['Error_fdot'])]).transpose(),
                'APC': ar([l10(np.abs(npz_file_apc['fdot'])), l10(npz_file_apc['Error_fdot'])]).transpose(),
                'AEI': ar([l10(np.abs(npz_file_aei['fdot'])), l10(npz_file_aei['Error_fdot'])]).transpose(),
                'GEE': ar([l10(np.abs(npz_file_gee['fdot'][npz_file_gee['Error_fdot'] > 0])),
                           l10(npz_file_gee['Error_fdot'][npz_file_gee['Error_fdot'] > 0])]).transpose()
            },
            'labels': [r"$\log_{10} \dot{f}$", r"$\log_{10} \sigma_{\dot{f}}$"]
        },
        'Inclination': {
            'data': {
                'ETH': ar([npz_file_eth['iota'], l10(npz_file_eth['Error_iota'])]).transpose(),
                'USA': ar([npz_file_usa['iota'], l10(npz_file_usa['Error_iota'])]).transpose(),
                'APC': ar([npz_file_apc['iota'], l10(npz_file_apc['Error_iota'])]).transpose(),
                'AEI': ar([npz_file_aei['iota'], l10(npz_file_aei['Error_iota'])]).transpose(),
                'GEE': ar([npz_file_gee['iota'], l10(npz_file_gee['Error_iota'])]).transpose()
            },
            'labels': [r"$\iota$", r"$\log_{10} \sigma_{\iota}$"]
        },
        'EclipticLongitude': {
            'data': {
                'ETH': ar([npz_file_eth['lon'], l10(npz_file_eth['Error_lon'])]).transpose(),
                'USA': ar([npz_file_usa['lon'][npz_file_usa['Error_lon']>1e-5], l10(npz_file_usa['Error_lon'][npz_file_usa['Error_lon']>1e-5])]).transpose(),
                'APC': ar([npz_file_apc['lon'], l10(npz_file_apc['Error_lon'])]).transpose(),
                'AEI': ar([npz_file_aei['lon'], l10(npz_file_aei['Error_lon'])]).transpose(),
                'GEE': ar([npz_file_gee['lon'], l10(npz_file_gee['Error_lon'])]).transpose()
            },
            'labels': [r"$\lambda$", r"$\log_{10} \sigma_{\lambda}$"]
        },
        'EclipticLatitude': {
            'data': {
                'ETH': ar([npz_file_eth['lat'], l10(npz_file_eth['Error_lat'])]).transpose(),
                'USA': ar([npz_file_usa['lat'][npz_file_usa['Error_lat']>1e-5], l10(npz_file_usa['Error_lat'][npz_file_usa['Error_lat']>1e-5])]).transpose(),
                'APC': ar([npz_file_apc['lat'], l10(npz_file_apc['Error_lat'])]).transpose(),
                'AEI': ar([npz_file_aei['lat'], l10(npz_file_aei['Error_lat'])]).transpose(),
                'GEE': ar([npz_file_gee['lat'], l10(npz_file_gee['Error_lat'])]).transpose()
            },
            'labels': [r"$\beta$", r"$\log_{10} \sigma_{\beta}$"]
        },
        'InitialPhase': {
            'data': {
                'ETH': ar([npz_file_eth['phi'], l10(npz_file_eth['Error_phi'])]).transpose(),
                'USA': ar([npz_file_usa['phi'], l10(npz_file_usa['Error_phi'])]).transpose(),
                'APC': ar([npz_file_apc['phi'], l10(npz_file_apc['Error_phi'])]).transpose(),
                'AEI': ar([npz_file_aei['phi'], l10(npz_file_aei['Error_phi'])]).transpose(),
                'GEE': ar([npz_file_gee['phi'], l10(npz_file_gee['Error_phi'])]).transpose()
            },
            'labels': [r"$\iota$", r"$\log_{10} \sigma_{\iota}$"]
        },     
        'Polarization': {
            'data': {
                'ETH': ar([npz_file_eth['Pol'], l10(npz_file_eth['Error_Pol'])]).transpose(),
                'USA': ar([npz_file_usa['Pol'], l10(npz_file_usa['Error_Pol'])]).transpose(),
                'APC': ar([npz_file_apc['Pol'], l10(npz_file_apc['Error_Pol'])]).transpose(),
                'AEI': ar([npz_file_aei['Pol'], l10(npz_file_aei['Error_Pol'])]).transpose(),
                'GEE': ar([npz_file_gee['Pol'], l10(npz_file_gee['Error_Pol'])]).transpose()
            },
            'labels': [r'$\Psi$', r"$\log_{10} \sigma_{\Psi}$"]
        }      
    }

    datasets = []
    for param_name, param_info in parameters_data.items():
        data_dict = param_info['data']
        labels = param_info['labels']
        datasets = []
        names = []
        colors = []
        for key, data in data_dict.items():
            if len(data) < 10:
                print(f"Dataset {key} has too few points ({len(data)}) and will be skipped.")
                continue

            datasets.append(data)
            if key in color_sub:
                colors.append(color_sub[key])
            else:
                raise ValueError(f"No color specified for dataset {key} in color_sub.")
            names.append(key)

        if len(datasets) != len(names) or len(datasets) != len(colors):
            raise ValueError(f"The number of datasets ({len(datasets)}), names ({len(names)}), and colors ({len(colors)}) must match.")

        for i, dataset in enumerate(datasets):
            if not np.isfinite(dataset).all():
                datasets[i] = np.nan_to_num(dataset, nan=1e-10, posinf=1e10, neginf=1e-10)

        analyzer.plot_corner_combine(datasets, names, colors, param_name, labels)

    datasets = {}
    for key, npz_path in submission_paths.items():
        columns = ['Amplitude', 'Frequency', 'fdot', 'iota', 'lat', 'lon', 'phi', 'Pol', 'SNR']
        filtered_data = [l10(npz_file[key][column]) if "Error" in column else ar(npz_file[key][column]) for column in columns]
        datasets[key] = ar(filtered_data).transpose()
        
    datasets = {}
    for key, npz_path in submission_paths.items():
        columns = ['Amplitude', 'Frequency', 'fdot', 'iota', 'lat', 'lon', 'phi', 'Pol', 'SNR']
        filtered_data = [
            l10(abs(npz_file[key][column])) if column in ['Amplitude', 'Frequency', 'fdot', 'SNR'] or 'Error' in column
            else ar(npz_file[key][column])
            for column in columns
        ]
        datasets[key] = ar(filtered_data).transpose()        
        
        
        
    for key, data in datasets.items():
        analyzer.plot_corner_combine([data], [key], [color_sub[key]], key, [r'$\log_{10} {\cal A}$', r'$\log_{10} f$', r'$\log_{10} \left|\dot{f}\right|$', r'$\iota$', r'$\beta$', r'$\lambda$', r'$\Psi$', r'$\phi_0$', r'$\log_{10} {\rm SNR}$'])#[r"$\log_{10} {\cal A}$", r"$\log_{10} f$", r"$\log_{10} |\dot{f}|$"])


    Freqdot_injected_pos = ar([l10(abs(npz_file_inj['FrequencyDerivative'][npz_file_inj['FrequencyDerivative']>0])),l10(npz_file_inj['SNR'][npz_file_inj['FrequencyDerivative']>0])]).transpose()
    Freqdot_criteria_pos = ar([l10(abs(npz_file_inj['FrequencyDerivative'][Observable_criteria][npz_file_inj['FrequencyDerivative'][Observable_criteria]>0])),l10(npz_file_inj['SNR'][Observable_criteria][npz_file_inj['FrequencyDerivative'][Observable_criteria]>0])]).transpose()

    Freqdot_injected_neg = ar([l10(abs(npz_file_inj['FrequencyDerivative'][npz_file_inj['FrequencyDerivative']<1e-19])), l10(npz_file_inj['SNR'][npz_file_inj['FrequencyDerivative']<1e-19])]).transpose()
    Freqdot_criteria_neg = ar([l10(abs(npz_file_inj['FrequencyDerivative'][Observable_criteria][npz_file_inj['FrequencyDerivative'][Observable_criteria]<1e-19])),l10(npz_file_inj['SNR'][Observable_criteria][npz_file_inj['FrequencyDerivative'][Observable_criteria]<1e-19])]).transpose()

    """
    Observable_criteria = npz_file_inj['SNR'] > 7
    Freqdot_data = {}

    if 'fdot' in npz_file_inj.columns:
        Freqdot_data = {
            'Freqdot_injected_pos': ar([l10(abs(npz_file_inj['fdot'][npz_file_inj['fdot'] > 0])),
                                        l10(npz_file_inj['SNR'][npz_file_inj['fdot'] > 0])]).transpose(),
            'Freqdot_criteria_pos': ar([l10(abs(npz_file_inj['fdot'][Observable_criteria][npz_file_inj['fdot'][Observable_criteria] > 0])),
                                        l10(npz_file_inj['SNR'][Observable_criteria][npz_file_inj['fdot'][Observable_criteria] > 0])]).transpose(),
            'Freqdot_injected_neg': ar([l10(abs(npz_file_inj['fdot'][npz_file_inj['fdot'] < 1e-19])),
                                        l10(npz_file_inj['SNR'][npz_file_inj['fdot'] < 1e-19])]).transpose(),
            'Freqdot_criteria_neg': ar([l10(abs(npz_file_inj['fdot'][Observable_criteria][npz_file_inj['fdot'][Observable_criteria] < 1e-19])),
                                        l10(npz_file_inj['SNR'][Observable_criteria][npz_file_inj['fdot'][Observable_criteria] < 1e-19])]).transpose()
        }


       
    for key, data in Freqdot_data.items():
        analyzer.plot_corner_combine([data], [key], ['r'], key, [r"$\log_{10} \left|\dot{f}\right|$", r"$\log_{10} \sigma_{\dot{f}}$"])

    for key, data in data_submissions.items():
        columns = ['Amplitude', 'Frequency', 'fdot', 'iota', 'lat', 'lon', 'phi', 'Pol', 'SNR']
        filtered_data = [
            l10(data[column][Observable_criteria]) if "Error" in column else ar(data[column][Observable_criteria]) 
            for column in columns
        ]
        datasets[key] = ar(filtered_data).transpose()



    DATA_injected_reduce = ar([l10(gb_apc.inj_cat['Amplitude']),
                        l10(gb_apc.inj_cat['Frequency']),
                        l10(abs(gb_apc.inj_cat['FrequencyDerivative'])),
                        ar(gb_apc.inj_cat['Inclination']),
                        ar(gb_apc.inj_cat['EclipticLatitude']),
                        ar(gb_apc.inj_cat['EclipticLongitude']),
                        ar(gb_apc.inj_cat['InitialPhase']),
                        ar(gb_apc.inj_cat['Polarization']),
                        l10(gb_apc.inj_cat['snr'])])

    SNR_inj = npz_file_inj['SNR']
    DATA_injected_SNR = ar([l10(npz_file_inj['Amplitude'][SNR_inj > 4]),
                            l10(npz_file_inj['Frequency'][SNR_inj > 4]),
                            l10(abs(npz_file_inj['fdot'][SNR_inj > 4])),
                            ar(npz_file_inj['iota'][SNR_inj > 4]),
                            ar(npz_file_inj['lat'][SNR_inj > 4]),
                            ar(npz_file_inj['lon'][SNR_inj > 4]),
                            ar(npz_file_inj['phi'][SNR_inj > 4]),
                            ar(npz_file_inj['Pol'][SNR_inj > 4]),
                            l10(npz_file_inj['SNR'][SNR_inj > 4])])
    """

    Labels_Corner_Latex = [r'$\log_{10} {\cal A}$', r'$\log_{10} f$', r'$\log_{10} \left|\dot{f}\right|$', r'$\iota$', r'$\beta$', r'$\lambda$', r'$\Psi$', r'$\phi_0$', r'$\log_{10} {\rm SNR}$']



    analyzer.plot_corner_combine(datasets=[processed_datasets_sources["DATA_criteria"].T, datasets['USA'], datasets['APC'], datasets['ETH']], names = ['Observable criteria', 'msfc-montana', 'apc-l2it', 'eth'], colors = ['black', 'r', 'b', 'g'], param_name = 'Observable_vs_Sources', labels = Labels_Corner_Latex)

    analyzer.plot_corner_combine(datasets=[datasets['USA'], datasets['APC'], datasets['ETH'], datasets['AEI'], datasets['GEE']], names=['msfc-montana', 'apc-l2it', 'eth', 'erebor', 'Gee-moo'], colors=['r', 'b', 'g', 'orange', 'purple'], param_name='Submission_Comparison', labels=Labels_Corner_Latex)

    analyzer.plot_corner_combine(datasets=[datasets['USA'], datasets['APC'], datasets['ETH'], datasets['AEI'], datasets['GEE']], names=['msfc-montana', 'apc-l2it', 'eth', 'erebor', 'Gee-moo'], colors=['r', 'b', 'g', 'Tab:orange', 'purple'], param_name='Expanded_Sources', labels=Labels_Corner_Latex)


    analyzer.plot_corner_combine(datasets=[Freqdot_injected_pos, Freqdot_criteria_pos, Freqdot_injected_neg, Freqdot_criteria_neg], names=['Injected '+r'$\dot{f}>0$', 'Observable criteria '+r'$\dot{f}>0$', 'Injected '+r'$\dot{f}<1\times 10^{-19}$', 'Observable criteria '+r'$\dot{f}<1\times 10^{-19}$'], colors=['black', 'b', 'grey', 'c'], param_name='Freqdot_Comparison', labels=[r"$\log_{10} \left|\dot{f}\right|$", r"$\log_{10} SNR $"], loc_legend=(0, 2))

    analyzer.plot_corner_combine(datasets=[processed_datasets_sources["DATA_injected"].T, processed_datasets_sources["DATA_criteria"].T, datasets['USA'], datasets['APC'], datasets['ETH']], names=['Injected', 'Observable criteria', 'msfc-montana', 'apc-l2it', 'eth'], colors=['grey', 'black', 'r', 'b', 'g'], param_name='All_Sources', labels=Labels_Corner_Latex)

    analyzer.plot_corner_combine(datasets=[processed_datasets_sources["DATA_injected"][:8].T, processed_datasets_sources["DATA_criteria"][:8].T, processed_datasets_sources["DATA_injected_reduce"][:8].T, datasets['USA'].T[:8].T, datasets['APC'].T[:8].T, datasets['ETH'].T[:8].T], names=['Injected', 'Observable criteria', 'Reduced Injected', 'msfc-montana', 'apc-l2it', 'eth'], colors=['grey', 'black', 'purple', 'r', 'b', 'g'], param_name='Total_Comparison', labels=Labels_Corner_Latex[:8])

    analyzer.plot_corner_combine(datasets=[processed_datasets_sources["DATA_injected"][:8].T, processed_datasets_sources["DATA_injected_reduce"].T], names=['Full Injected', 'Reduced Injected'], colors=['grey', 'purple'], param_name='Comparison_injected_vs_injected_reduce', labels=Labels_Corner_Latex[:8])

    analyzer.plot_corner_combine(datasets=[processed_datasets_sources["DATA_injected"][:8].T, processed_datasets_sources["DATA_injected_SNR"][:8].T, processed_datasets_sources["DATA_injected_reduce"].T], names=['Full Injected', 'Full Injected '+r'SNR$>4$', 'Reduced Injected'], colors=['grey', 'black', 'purple'], param_name='SNR_Comparison', labels=Labels_Corner_Latex[:8])
    #analyzer.plot_corner_combine(datasets=[processed_datasets_sources["DATA_Inj_dgb"].T, processed_datasets_sources["DATA_injected"][:8].T, processed_datasets_sources["DATA_injected_SNR"][:8].T, processed_datasets_sources["DATA_injected_reduce"].T, processed_datasets_sources["DATA_Inj_igb"].T], names=[r'DGB SNR$>7$', 'Full Injected', 'Full Injected '+r'SNR$>4$', 'Reduced Injected', r'IGB SNR$>7$'], colors=['grey', 'cyan', 'black', 'purple', 'orange'], param_name='All_Injections', labels=Labels_Corner_Latex[:8])




