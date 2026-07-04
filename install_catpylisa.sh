echo "[INFO] Displaying ASCII Art"
if [ -f "ascii-art.txt" ]; then
    cat ascii-art.txt
else
    echo "[WARNING] ASCII Art file not found."
fi

echo "[INFO] Creating Conda environment 'CATpyLISA'"
conda create -n CATpyLISA python=3.10 -y

source $(conda info --base)/etc/profile.d/conda.sh
conda activate CATpyLISA

echo "[INFO] Installing dependencies"
conda install -n CATpyLISA -c conda-forge numpy scipy pandas matplotlib astropy healpy tqdm h5py sympy bokeh -y
pip install lisaconstants acor corner jinja2 click requests lxml sphinx watchdog
pip install lisa-data-challenge
conda install -n CATpyLISA -c conda-forge healpy
pip install git+https://github.com/tlittenberg/lisacattools.git
conda install -n CATpyLISA -c conda-forge healpy -y || pip install healpy
conda install -n CATpyLISA -c conda-forge scipy
pip install fastgb ligo.skymap

if [ $? -ne 0 ]; then
    echo "[ERROR] Dependency installation failed"
    exit 1
fi

echo "[INFO] Installing project in editable mode"
pip install -e .

echo "[INFO] Running initialization scripts"
BASE_DIR=$(pwd)
SCRIPT_PATH="$BASE_DIR/initialize_project.sh"
SETUP_ENV_PATH="$BASE_DIR/setup_env.py"

if [ -f "$SCRIPT_PATH" ]; then
    echo "[INFO] Executing initialization script"
    bash "$SCRIPT_PATH"
fi

if [ -f "$SETUP_ENV_PATH" ]; then
    echo "[INFO] Executing setup environment script"
    python "$SETUP_ENV_PATH"
fi

echo "[INFO] Verifying installed modules"
REQUIRED_MODULES=("numpy" "scipy" "pandas" "matplotlib" "astropy" "healpy" "tqdm" "h5py" "sympy" "bokeh" "lisaconstants" "lisacattools" "acor" "corner" "jinja2" "click" "requests" "lxml" "sphinx" "watchdog")

for module in "${REQUIRED_MODULES[@]}"; do
    python -c "import $module" 2>/dev/null
    if [ $? -ne 0 ]; then
        echo "[ERROR] Module $module is missing"
    else
        echo "[CHECK] Module $module is installed"
    fi
done
echo "[INFO] Displaying ASCII Art"
if [ -f "ascii-art.txt" ]; then
    cat ascii-art.txt
else
    echo "[WARNING] ASCII Art file not found."
fi
echo "[INFO] Setup complete. The CATpyLISA environment is ready"
echo "[INFO] Script developed by Guillaume Boileau"

