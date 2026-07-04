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

echo "== Installing acor via conda-forge =="
conda install -y conda-forge::acor==1.1.1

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

echo "[INFO] Installing additional modules from Git repositories"

echo ""
echo "Do you have access to the private repository 'lisabeta_release'? [y/N]"
read -r HAS_LISABETA_ACCESS



#pip install git+https://gitlab.in2p3.fr/marsat/lisabeta_release.git
# ============================================================
# Install lisabeta from GitLab (private repository)
# Requires a GitLab personal access token (PAT) with 'read_repository' scope
# ============================================================

if [[ "$HAS_LISABETA_ACCESS" != "y" && "$HAS_LISABETA_ACCESS" != "Y" ]]; then
    echo ""
    echo "You need access to the private GitLab repository 'lisabeta_release' to continue."
    echo "Please contact Sylvain Marsat to request access: sylvain.marsat@irap.omp.eu"
    echo ""
else
    echo ""
    echo "   lisabeta must be installed from a private GitLab repository."
    echo "   To continue, you need a GitLab personal access token (PAT)."
    echo "   1. Visit: https://gitlab.in2p3.fr/-/profile/personal_access_tokens"
    echo "   2. Create a token with the scope: 'read_repository' "
    echo "   3. Set an expiration date (e.g. 3-6 months)"
    echo "   4. Copy the generated token (starts with 'glpat-...')"
    echo ""

    echo -n "Please paste your GitLab token here: "
    read -s LISABETA_TOKEN
    echo ""

    if [ -z "$LISABETA_TOKEN" ]; then
      echo "No token provided. Aborting lisabeta installation."
      exit 1
    fi

    echo "Installing lisabeta from GitLab..."

    pip install --no-cache-dir git+https://gitlab-ci-token:$LISABETA_TOKEN@gitlab.in2p3.fr/marsat/lisabeta_release.git

    if [ $? -ne 0 ]; then
      echo ""
      echo "lisabeta installation failed."
      echo "Possible causes:"
      echo "   - Invalid or expired token"
      echo "   - Token missing 'read_repository' scope"
      echo "   - Network issues or GitLab access restrictions"
      echo ""
      echo "To fix:"
      echo "   Regenerate your token at: https://gitlab.in2p3.fr/-/profile/personal_access_tokens"
      echo "   Make sure to check 'read_repository'"
      echo ""
      exit 1
    fi

    echo "lisabeta was successfully installed."
fi    
#pip install git+https://qCx98TYxtSBtf_9nYPj3@gitlab.in2p3.fr/marsat/lisabeta_release.git
#pip install git+https://github.com/CedricRoth/LISAcattools.git
#pip install git+https://github.com/CedricRoth/LISAconstants.git
#pip install git+https://github.com/tlittenberg/lisacattools.git
#pip install git+https://gitlab.in2p3.fr/lisa/ldc/-/archive/master/ldc-master.tar.gz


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
REQUIRED_MODULES=("healpy" "astropy" "scipy" "lisacattools" "lisaconstants" "sympy" "bokeh" "pandas" "h5py" "seaborn" "matplotlib" "corner" "setuptools" "tqdm" "numpy" "acor" "notebook" "ipykernel" "ipython" "jupyterlab" "scikit-learn" "lisabeta")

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
