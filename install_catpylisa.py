import os
import importlib
import subprocess

def display_ascii_art():
    """Reads and displays the ASCII art from the given HTML file."""
    ascii_file = "ascii-art.html"
    if os.path.exists(ascii_file):
        with open(ascii_file, "r", encoding="utf-8") as file:
            content = file.read()
        ascii_art = content.split("<span>")[1].split("</span>")[0].replace("<span>", "").replace("</span>", "")
        print(ascii_art)
    else:
        print("ASCII art file not found.")

def install_dependencies():

    """Creates the Conda environment and installs required dependencies."""
    print("[INFO] Creating Conda environment 'CATpyLISA'...")
    os.system("conda create -n CATpyLISA python=3.10 -y")
    
    print("[INFO] Activating environment...")
    os.system("conda activate CATpyLISA")
    
    print("[INFO] Installing dependencies...")
    os.system("conda install -n CATpyLISA numpy scipy pandas matplotlib astropy healpy tqdm h5py sympy bokeh -y")
    os.system("pip install lisaconstants lisacattools acor corner jinja2 click requests lxml sphinx watchdog")
    
    print("[INFO] Installing LDC dependencies...")
    os.system("conda install -n CATpyLISA -c conda-forge gsl fftw -y")
    os.system("pip install lisa-data-challenge")
    
    print("[INFO] Ensuring numpy and pytz are correctly installed...")
    os.system("conda install -n CATpyLISA numpy pytz -y || pip install numpy pytz")

    print("[INFO] Verifying LDC installation...")
    ldc_check = os.system("python -c 'import ldc; print(ldc.__version__)'")
    if ldc_check != 0:
        print("[ERROR] LDC installation failed. Check dependencies.")
    else:
        print("[INFO] LDC installed successfully.")

    print("[INFO] Installing additional dependencies from requirements.txt...")
    requirements_file = "requirements.txt"
    if os.path.exists(requirements_file):
        os.system(f"pip install -r {requirements_file}")
    else:
        print(f"[WARNING] {requirements_file} not found. Skipping additional dependencies.")

    print("[INFO] Ensuring numpy and pytz are correctly installed...")
    os.system("conda install -n CATpyLISA numpy pytz -y || pip install numpy pytz")

    print("[INFO] Installation completed.")

def install_project():
    """Installs the local project package and runs initialization scripts."""
    print("[INFO] Installing project in editable mode...")
    os.system("pip install -e .")
    print("[INFO] Running initialization scripts...")
    base_dir = os.getenv("CATpyLISA_BASEDIR", os.getcwd())
    script_path = os.path.join(base_dir, "initialize_project.sh")
    setup_env_path = os.path.join(base_dir, "setup_env.py")
    if os.path.isfile(script_path):
        subprocess.run(["bash", script_path], check=True)
    if os.path.isfile(setup_env_path):
        subprocess.run(["python", setup_env_path], check=True)
    print("[INFO] Project installation completed.")

def check_modules():
    """Checks if required Python modules and project-specific classes are installed."""
    required_modules = ["numpy", "scipy", "pandas", "matplotlib", "astropy", "healpy", "tqdm", "h5py", "sympy", "bokeh", "lisaconstants", "lisacattools", "acor", "corner", "jinja2", "click", "requests", "lxml", "sphinx", "watchdog"]
    for module in required_modules:
        try:
            importlib.import_module(module)
            print(f"[CHECK] Module {module} is installed.")
        except ImportError:
            print(f"[ERROR] Module {module} is missing.")
    
    required_classes = ["GBEval", "OverlapEvaluator", "SangriaAnalysis", "Prior", "FusionVGBProcessor", "GMManalyse", "CheckVBFusion", "ConvergenceAnalysis", "FusionProcessor", "MBHBCatalogHandler", "MBHBCatalogProcessor", "MBHBEval", "MapSky", "NormalTestProcessor", "PosteriorAnalyzer", "RunFusion", "SkyMap", "VisualizationMBHB", "Visualizer"]
    
    for cls in required_classes:
        try:
            mod = importlib.import_module("CATpyLISA")
            if hasattr(mod, cls):
                print(f"[CHECK] Class {cls} is available in CATpyLISA.")
            else:
                print(f"[ERROR] Class {cls} is missing in CATpyLISA.")
        except ImportError:
            print(f"[ERROR] Unable to import CATpyLISA to check {cls}.")

def main():
    display_ascii_art()
    install_dependencies()
    install_project()
    check_modules()
    print("[INFO] Setup complete. You can now use the CATpyLISA environment.")

if __name__ == "__main__":
    main()

