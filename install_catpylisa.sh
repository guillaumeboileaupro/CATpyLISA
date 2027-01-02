#!/bin/bash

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
echo "== Installing system dependencies via conda-forge =="
conda install -y -c conda-forge gsl fftw

echo "== Installing PyYAML from anaconda channel =="
conda install -y anaconda::pyyaml==6.0.1

echo "== Installing system dependencies via conda =="
conda install -y -c conda-forge gsl


echo "[INFO] Installing required Python modules"
pip install -r requirements.txt
if [ $? -ne 0 ]; then
    echo "[ERROR] Dependency installation failed"
    exit 1
fi

echo "[INFO] Optional: lisabeta (needed only for MBHB waveforms)"
# lisabeta is not public. If you have access, set LISABETA_PIP_SPEC to a pip
# requirement you are allowed to use, e.g. a local wheel or checkout path.
# Never write a token in this file.
if [ -n "${LISABETA_PIP_SPEC:-}" ]; then
    pip install --no-cache-dir "$LISABETA_PIP_SPEC" || echo "[WARNING] lisabeta installation failed; MBHB waveforms will be unavailable"
else
    echo "[INFO] LISABETA_PIP_SPEC not set: skipping lisabeta (everything else works without it)"
fi


echo "[INFO] Running initialization scripts"
BASE_DIR=$(pwd)
SETUP_ENV_PATH="$BASE_DIR/setup_env.py"

if [ -f "$SETUP_ENV_PATH" ]; then
    echo "[INFO] Executing setup environment script"
    python "$SETUP_ENV_PATH"
fi

echo "[INFO] Verifying installed modules"
REQUIRED_MODULES=("healpy" "astropy" "scipy" "lisacattools" "lisaconstants" "gw_constants" "sympy" "bokeh" "pandas" "h5py" "seaborn" "matplotlib" "corner" "setuptools" "tqdm" "numpy" "acor" "notebook" "ipykernel" "ipython" "jupyterlab" "scikit-learn")

for module in "${REQUIRED_MODULES[@]}"; do
    python -c "import $module" 2>/dev/null
    if [ $? -ne 0 ]; then
        echo "[ERROR] Module $module is missing"
    else
        echo "[CHECK] Module $module is installed"
    fi
done


export ENV_NAME="CATpyLISA"
echo "[INFO] Installing IPython kernel for environment: '$ENV_NAME'"
python -m ipykernel install --user --name="$ENV_NAME" --display-name "catpylisa"
if [ $? -ne 0 ]; then
    echo "[ERROR] Failed to install IPython kernel for '$ENV_NAME'"
    exit 1
else
    echo "[INFO] IPython kernel successfully registered for '$ENV_NAME'"
fi

read -p "[INFO] Do you want to launch JupyterLab now? [y/N] " LAUNCH_JUPYTER
if [[ "$LAUNCH_JUPYTER" == "y" || "$LAUNCH_JUPYTER" == "Y" ]]; then
    echo "[INFO] Launching JupyterLab with kernel: '$ENV_NAME'"
    jupyter lab &
    if [ $? -ne 0 ]; then
        echo "[ERROR] Failed to launch JupyterLab"
        exit 1
    else
        echo "[INFO] JupyterLab is running in the background"
    fi
else
    echo "[INFO] JupyterLab launch skipped by user"
fi

echo "[INFO] Displaying ASCII Art"
if [ -f "ascii-art.txt" ]; then
    cat ascii-art.txt
else
    echo "[WARNING] ASCII Art file not found."
fi

echo "[INFO] Setup complete. The CATpyLISA environment is ready"
echo "[INFO] Script developed by Guillaume Boileau"

