import os
from Sky_map import SkyMap
from GalacticBinaries.compute_overlap_statistics import OverlapEvaluator
import yaml

CONFIG_FILE = os.path.join(os.path.dirname(__file__), "..", "config.yaml")
with open(CONFIG_FILE, "r", encoding="utf-8") as file:
    config = yaml.safe_load(file)
WORKDIR = config.get("workdir")
PROJECT_ROOT = config.get("project_root")
if not WORKDIR:
    raise ValueError("WORKDIR is not defined in config.yaml")

def load_and_process_datasets(workdir, teams):
    """
    Loads and processes datasets for all specified teams.

    Parameters:
    ----------
    workdir : str
        Path to the working directory.
    teams : list
        List of team names to process.

    Returns:
    -------
    dict
        Processed datasets grouped by team.
    """
    print('Processing datasets for all teams...')
    datasets = {}
    for team_name in teams:
        print(f'Initializing SkyMap for team: {team_name}')
        sky_map = SkyMap(team_name, workdir)
        print(f'Processing data for team: {team_name}')
        datasets[team_name] = sky_map.process_submission(team_name)
    return datasets
def split_datasets(datasets):
    """
    Splits the datasets into three categories: submissions, injections, and full injections.

    Parameters:
    ----------
    datasets : dict
        Dictionary where keys represent team names, and values contain another dictionary
        with keys 'submissions', 'injections', and 'injections_full'.

    Returns:
    -------
    tuple
        - submissions : dict
            Contains datasets for submissions.
        - injections : dict
            Contains datasets for standard injections.
        - full_injections : dict
            Contains datasets for full injections.
    """
    submissions = {team: data['submissions'] for team, data in datasets.items() if 'submissions' in data}
    injections = {team: data['injections'] for team, data in datasets.items() if 'injections' in data}
    full_injections = {team: data['injections_full'] for team, data in datasets.items() if 'injections_full' in data}
    
    return submissions, injections, full_injections

    
def generate_plots(workdir, datasets_sub, datasets_inj, datasets_injfull, sky_map):
    """
    Generates and saves all required plots for submissions, injections, and full injections.

    Parameters:
    ----------
    workdir : str
        Path to the working directory where the figures will be saved.
    datasets_sub : dict
        Datasets for submissions.
    datasets_inj : dict
        Datasets for standard injections.
    datasets_injfull : dict
        Datasets for full injections.
    sky_map : SkyMap
        Instance of the SkyMap class used for generating the plots.
    """
    output_dir = os.path.join(workdir, 'Figures')
    os.makedirs(output_dir, exist_ok=True)

    print('Generating XY scatter plots...')
    #sky_map.plot_xy_scatter(datasets_sub, os.path.join(output_dir, 'XY_sub.png'), 'Submissions')
    sky_map.plot_submissions_xy(datasets_sub, os.path.join(output_dir, 'XY_sub.png'), 'Submissions')
    #sky_map.plot_xy_scatter(datasets_inj, os.path.join(output_dir, 'XY_inj.png'), 'Injections')
    #sky_map.plot_xy_scatter(datasets_injfull, os.path.join(output_dir, 'XY_injfull.png'), 'Full Injections')
    
    print('Generating XZ scatter plots...')
    #sky_map.plot_xz_scatter(datasets_sub, os.path.join(output_dir, 'XZ_sub.png'), 'Submissions')
    sky_map.plot_submissions_xz(datasets_sub, os.path.join(output_dir, 'XZ_sub.png'), 'Submissions')    
    #sky_map.plot_xz_scatter(datasets_inj, os.path.join(output_dir, 'XZ_inj.png'), 'Injections')
    #sky_map.plot_xz_scatter(datasets_injfull, os.path.join(output_dir, 'XZ_injfull.png'), 'Full Injections')

    print('Generating YZ scatter plots...')
    #sky_map.plot_yz_scatter(datasets_sub, os.path.join(output_dir, 'YZ_sub.png'), 'Submissions')
    sky_map.plot_submissions_yz(datasets_sub, os.path.join(output_dir, 'YZ_sub.png'), 'Submissions') 
    #sky_map.plot_yz_scatter(datasets_inj, os.path.join(output_dir, 'YZ_inj.png'), 'Injections')
    #sky_map.plot_yz_scatter(datasets_injfull, os.path.join(output_dir, 'YZ_injfull.png'), 'Full Injections')
    
    
    print('Generating XY histograms...')
    sky_map.plot_xy_histograms(datasets_sub, os.path.join(output_dir, 'XY_sub'))
    sky_map.plot_xy_histograms(datasets_inj, os.path.join(output_dir, 'XY_inj'))
    #sky_map.plot_xy_histograms(datasets_injfull, os.path.join(output_dir, 'XY_injfull'))
    
    print('Generating XZ histograms...')
    sky_map.plot_xz_histograms(datasets_sub, os.path.join(output_dir, 'XZ_sub'))
    sky_map.plot_xz_histograms(datasets_inj, os.path.join(output_dir, 'XZ_inj'))
    #sky_map.plot_xz_histograms(datasets_injfull, os.path.join(output_dir, 'XZ_injfull'))

    print('Generating YZ histograms...')
    sky_map.plot_yz_histograms(datasets_sub, os.path.join(output_dir, 'YZ_sub'))
    sky_map.plot_yz_histograms(datasets_inj, os.path.join(output_dir, 'YZ_inj'))
    #sky_map.plot_yz_histograms(datasets_injfull, os.path.join(output_dir, 'YZ_injfull'))

    

if __name__ == '__main__':
    """
    Main script to initialize the SkyMap instance, process datasets for each team, and generate all required plots.
    """
    workdir = "/home/gboileau/Documents/Postdoc/Data"
    
    
    teams = ['apc-l2it', 'msfc-montana', 'erebor', 'eth']#, 'Gee-moo'
    print(f'Teams to process: {teams}')
    
    all_datasets = {}
    
    for team_name in teams:
        print(f'Processing team: {team_name}')
        sky_map = SkyMap(team_name, workdir)
        team_data = sky_map.process_submission(team_name)
        all_datasets[team_name] = team_data
        
    datasets_sub, datasets_inj, datasets_injfull = split_datasets(all_datasets)
    print('Generating all figures...')
    generate_plots(workdir, datasets_sub, datasets_inj, datasets_injfull, sky_map)
    print('All figures have been generated and saved.')
    
    sky_map = SkyMap('apc-l2it', workdir)
    datasets_injfull = sky_map.load_injection_data()   
    sky_map.plot_injection_xy(datasets_injfull, os.path.join(os.path.join(workdir, 'Figures'), 'XY_injfull.png'), 'InjectionsFull')
    sky_map.plot_injection_xz(datasets_injfull, os.path.join(os.path.join(workdir, 'Figures'), 'XZ_injfull.png'), 'InjectionsFull')
    sky_map.plot_injection_yz(datasets_injfull, os.path.join(os.path.join(workdir, 'Figures'), 'YZ_injfull.png'), 'InjectionsFull')
    sky_map.plot_injection_xy_histograms(datasets_injfull, os.path.join(os.path.join(workdir, 'Figures'), 'XY_injfull.png'))
    sky_map.plot_injection_xz_histograms(datasets_injfull, os.path.join(os.path.join(workdir, 'Figures'), 'XZ_injfull.png'))
    sky_map.plot_injection_yz_histograms(datasets_injfull, os.path.join(os.path.join(workdir, 'Figures'), 'YZ_injfull.png'))
    


