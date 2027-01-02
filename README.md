<p align="center">
  <img src="assets/logo.svg" alt="CATpyLISA logo" width="240">
</p>

# CATpyLISA

[![License: GPL-3.0-only](https://img.shields.io/badge/license-GPL--3.0--only-blue)](LICENSE)
[![Python 3.10 | 3.11](https://img.shields.io/badge/python-3.10%20%7C%203.11-blue)](pyproject.toml)

## Overview

`CATpyLISA` is a Python toolkit designed for analyzing and processing astrophysical catalogs, specifically focusing on gravitational wave sources such as galactic binaries and massive black hole binaries. The project includes tools for catalog fusion, evaluation, and visualization.

## Features

- **Catalog Fusion:** Combine and compare astrophysical catalogs.
- **Visualization Tools:** Generate comprehensive plots for recovery rates and candidate statistics.
- **Galactic Binary Processing:** Tools for evaluating galactic binary datasets.
- **Massive Black Hole Binary Analysis:** Specialized functions for analyzing massive black hole binaries.
- **Extensibility:** Modular design for easy integration of additional functionality.

## Installation

### With pip (Python 3.10 or 3.11; 3.11 recommended)

```bash
git clone https://github.com/guillaumeboileaupro/CATpyLISA.git
cd CATpyLISA
python -m venv .venv && source .venv/bin/activate

# Package, configuration and CLI (only needs PyYAML)
pip install .

# Scientific modules (catpylisa.gb, catpylisa.mbhb)
pip install ".[science]"
# Three dependencies cannot be resolved by pip and are installed explicitly:
# - lisa-data-challenge (ldc): its PyPI source archives declare version 0.0.0;
# - acor: needs numpy at build time;
# - gw-constants: the shared physical constants, not on PyPI.
pip install cython "setuptools<70" wheel
pip install --no-deps --no-build-isolation \
    https://files.pythonhosted.org/packages/source/l/lisa-data-challenge/lisa_data_challenge-1.2.5.tar.gz \
    acor==1.1.1 \
    https://github.com/guillaumeboileaupro/GW-Constants/archive/a06feff4fa89bda5999acaf6c3e7278c2f813098.tar.gz
```

For a reproducible environment, install from the hashed locks instead
(see `docs/release/cat-10-dependencies.md`):

```bash
pip install --require-hashes -r requirements/lock-py311.txt
pip install cython "setuptools<70" wheel
pip install --no-deps --no-build-isolation --require-hashes -r requirements/build-from-source.txt
pip install --no-deps .
```

Only open HDF5 files from trusted sources: the pinned `tables` release can
unpickle objects stored in a malicious `.h5` file.

Installing the package runs no script and writes no file. MBHB waveforms additionally need the optional `lisabeta` package (see below); everything else works without it.

### With the legacy conda script

To install CATpyLISA with the historical script, follow these steps:

1. Clone the repository:

   ```bash
   git clone https://github.com/guillaumeboileaupro/CATpyLISA.git
   cd CATpyLISA
   ```

2. Make the installation script executable:

   ```bash
   chmod +x install_catpylisa.sh
   ```

3. Run the installation script:

   ```bash
   ./install_catpylisa.sh
   ```

4. The installation script will perform the following operations:

   1. Create a new Conda environment named `CATpyLISA` with Python 3.10.
   2. Install the system libraries `gsl` and `fftw` using the `conda-forge` channel.
   3. Install the Python module `PyYAML` version 6.0.1 from the Anaconda channel.
   4. Install all required Python packages listed in the `requirements.txt` file using `pip`. This includes critical libraries such as `numpy`, `healpy`, `astropy`, `scipy`, `pandas`, `matplotlib`, `seaborn`, `h5py`, `bokeh`, `scikit-learn`, `jupyterlab`, and others.
   5. Install the optional, non-public `lisabeta` package only if the environment variable `LISABETA_PIP_SPEC` is set to a pip requirement you are allowed to use (for example a local wheel). The script never asks for, nor stores, a token.
      - `lisabeta` is optional. Without it, CATpyLISA still loads catalogues, runs the fusion arithmetic and plots catalogue parameters; only MBHB waveforms, SNRs and overlaps raise a `WaveformBackendUnavailable` error that explains what is missing (see `src/catpylisa/mbhb/mbhb_waveforms.py`).

   6. Run `setup_env.py`, which asks for the data directory (`workdir`) and writes `config.yaml`.
   7. Verify the installation of all necessary Python modules by importing them one by one.
   8. Register the Conda environment `CATpyLISA` as a new Jupyter kernel named `catpylisa`.
   9. Offer to launch JupyterLab automatically at the end:
      - If accepted, JupyterLab is launched directly.
      - The available Jupyter notebooks (`*.ipynb` files) in the repository can then be opened using the `catpylisa` kernel.

5. After completion, the CATpyLISA environment is fully installed, all dependencies are configured, and the system is ready to use the provided notebooks.  
   If `lisabeta` was not installed, everything except MBHB waveform, SNR and overlap computations remains available.

6. After installation, manually activate the CATpyLISA environment with:

   ```bash
   conda activate CATpyLISA
   ```

   Once the environment is activated, you can start JupyterLab manually at any time with:

   ```bash
   jupyter lab
   ```

   Then open and run the notebooks using the `catpylisa` kernel.

## Main Entrypoint And Workflow

The repository now also exposes a unified project-level entrypoint through `main.py`.
This does not replace the scientific scripts or notebooks; it adds a documented control layer on top of them.

### Main entrypoint

```bash
python main.py config show
python main.py workflow
python main.py run --list
python main.py doctor
```

### Configuration

The active runtime configuration is still based on `config.yaml`.
A minimal example is:

```yaml
project_root: /path/to/lisa_l3_tools
workdir: /path/to/data
```

You can create or overwrite it with:

```bash
python main.py config init --project-root /path/to/lisa_l3_tools --workdir /path/to/data --force
```

Supported environment overrides:

- `CATPYLISA_CONFIG`
- `CATPYLISA_WORKDIR`
- `CATpyLISA_BASEDIR`

### Concrete workflow commands

Examples of concrete workflow targets now wired into the CLI:

```bash
python main.py run gb-fusion
python main.py run gb-fusion-vgb
python main.py run gb-visualization
python main.py run gb-check-vgb
python main.py run mbhb-catalog
python main.py run mbhb-fusion
python main.py run mbhb-visualization
```

Readable aliases are also available:

```bash
python main.py run production-gb-fusion
python main.py run production-mbhb-fusion
python main.py run galactic-fusion
```

### Preflight checks

Heavy workflows can validate their expected inputs before execution:

```bash
python main.py run gb-fusion --preflight-only
python main.py run mbhb-fusion --preflight-only
```

The preflight layer now distinguishes between:

- `required` inputs: missing items block execution
- `optional` inputs: missing items are reported but do not block execution

### Global audit

You can audit the active `workdir` with:

```bash
python main.py doctor
python main.py doctor --target gb-fusion
python main.py doctor --fix
python main.py doctor --explain gb-fusion
```

`doctor --fix` only creates missing non-destructive directories declared by the workflow rules.
It does not create missing scientific data files such as CSV or HDF5 inputs.
`doctor --explain <target>` prints the classified prerequisites and the reason for that classification.
It also accepts workflow aliases such as `production-gb-fusion`.

### Legacy compatibility

Historic commands remain available:

```bash
python -m GalacticBinaries
python -m MassiveBinariesBlackHoles
```

These compatibility entrypoints now expose the active workflow summary without removing the legacy scientific scripts under `GalacticBinaries/main_*.py` and `MassiveBinariesBlackHoles/main_*.py`.

## Input data

CATpyLISA reads its inputs from the `workdir` set in `config.yaml`
(`python main.py config init`, or `setup_env.py`). No institutional server is
required:

- the LDC datasets (e.g. `LDC2_sangria_training_v2.h5`) are distributed by the
  LISA Data Challenge;
- team submissions are not public and must be obtained from their authors.

Without any real data, a seeded synthetic workdir (GB and MBHB injection
tables in the LDC layout, two synthetic recovered GB catalogues, units in
`synthetic/MANIFEST.json`) can be generated with:

```bash
python main.py synthetic /tmp/catpylisa-synthetic --seed 20261229
```

To link an existing local data directory into the project without copying or
committing it:

```bash
./link_data.sh /path/to/Data        # or CATPYLISA_DATA_DIR=/path/to/Data ./link_data.sh
```

Configuration can be selected without editing files, in this order:
`--config FILE` (passed to every workflow), `CATPYLISA_CONFIG`,
`CATpyLISA_BASEDIR/config.yaml`, then `<project root>/config.yaml`.

## Documentation Access

The project documentation is available in HTML format and can be generated locally. Follow the steps below to access it based on your operating system.

## Generating and Viewing Documentation

1. Navigate to the `docs` directory:

   ```bash
   cd docs
   ```

2. Build the documentation:

   ```bash
   make html
   ```

   The documentation HTML files are located in the `build/html/` directory.

### Accessing the Documentation

#### Linux

1. Open the generated documentation using `xdg-open`:

   ```bash
   xdg-open build/html/index.html
   ```

2. Alternatively, you can open the file in your preferred browser by navigating to:

   ```
   file:///path/to/lisa_l3_tools/docs/build/html/index.html
   ```

#### macOS

1. Open the documentation using the `open` command:

   ```bash
   open build/html/index.html
   ```

2. Or, drag and drop the `index.html` file into your browser.

#### Windows

1. Open the `index.html` file directly:
   - Navigate to the `docs/build/html/` directory using File Explorer.
   - Double-click on `index.html` to open it in your default browser.

2. Alternatively, you can open the file in a specific browser:
   - Right-click the file, select "Open with", and choose your preferred browser.

### Additional workflow references

The repository also includes:

- `WORKFLOW.md`
- `WORKFLOW_PREREQUISITES.md`
- `docs/source/workflow.rst`
- `docs/source/prerequisites.rst`
- `wiki.md`
- `docs/wiki.md`

### Notebooks with figures

[notebooks/synthetic](notebooks/synthetic) holds eight notebooks that GitHub shows with their figures. They run the analysis functions on synthetic catalogues and compare the results with known answers. They need no LDC dataset and no team submission.

The notebooks in `GalacticBinaries/` and `MassiveBinariesBlackHoles/` analyse real submissions. They are published without outputs.

### Notebook interface

[docs/NOTEBOOK_INTERFACE.md](docs/NOTEBOOK_INTERFACE.md) describes the supported
interfaces and a small synthetic GB and MBHB recovery run with machine-readable
results:

```bash
python tools/notebook_evidence.py results/catpylisa
```

### Validation commands

The same checks run in GitHub Actions (`.github/workflows/ci.yml`) on every push
and pull request: lint, notebooks without outputs, tests on Python 3.10 and 3.11,
package build and install, documentation build, dependency audit and secret scan.
Locally:

```bash
python -m pytest -q                        # unit, synthetic and scientific baseline tests
pip install --require-hashes -r requirements/ci-tools.txt
ruff check .                               # error-level lint (pyproject.toml)
python tools/clean_notebooks.py --check    # analysis notebooks are committed without outputs
python tools/synthetic_notebooks.py check  # synthetic notebooks are committed with current outputs
pip install pre-commit && pre-commit install   # same checks before each commit (gitleaks on PATH)
```

To test an installed distribution instead of `src/` (as the CI `installed` job
does), unpack the sdist, install the wheel and run, from the unpacked sdist:

```bash
CATPYLISA_TEST_INSTALLED=1 pytest -q -o pythonpath=
```

---

For additional details or troubleshooting, please refer to the `CONTRIBUTING.md` file or contact the repository maintainers.

## License

This project is licensed under the GNU General Public License v3.0 (GPLv3). See [LICENSE](LICENSE).
