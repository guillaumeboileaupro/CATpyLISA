# CATpyLISA Wiki

## Overview

**CATpyLISA** is a Python package designed for analyzing and visualizing data related to LISA (Laser Interferometer Space Antenna) massive binaries and galactic binaries. This package includes tools for evaluating catalogs, generating visualizations, and processing data specific to LISA science.

## Features

- **Catalog Fusion:** Combine and compare astrophysical catalogs.
- **Visualization Tools:** Generate comprehensive plots for recovery rates and candidate statistics.
- **Galactic Binary Processing:** Tools for evaluating galactic binary datasets.
- **Massive Black Hole Binary Analysis:** Specialized functions for analyzing massive black hole binaries.
- **Extensibility:** Modular design for easy integration of additional functionality.

---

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

   The generated HTML files will be located in the `build/html/` directory.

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

### Online Documentation (if hosted)

If the documentation is hosted online (e.g., GitLab Pages or Read the Docs), you can access it at:

```
https://gitlab.oca.eu/gboileau/lisa_l3_tools/-/wikis/Home
```

---

## Installation

To install the package, follow these steps:

### Prerequisites

- Python version 3.8 or higher.
- Required Python packages listed in `setup.py` will be automatically installed.

### Dependencies

The following dependencies are required for this project along with their versions:

```
copy
glob
h5py
numpy
numpy.lib.recfunctions
matplotlib.pyplot
os
pandas
pickle
scipy.interpolate.InterpolatedUnivariateSpline
sys
tqdm
yaml
ldc.lisa.noise.AnalyticNoise
ldc.common.series.XYZ2AET
ldc.common.series.TDI
ldc.common.series.FrequencySeries
ldc.waveform.fastGB.FastGB
ldc.common.tools.compute_tdi_snr
ldc.common.tools.window
ldc.waveform.lisabeta.FastBHB
ldc.waveform.imrphenomD.pyIMRPhenomD
lisacattools.catalog.GWCatalogs
lisacattools.catalog.GWCatalogType
mbhbeval.MBHBEval
mbhb_catalog_handler.MBHBHandler
mbhbCatalogFusion.MBHBProcessor
ldc.io.hdf5
warnings
```

### Installation Steps

1. Clone the repository:

   ```bash
   git clone <repository-url>
   cd lisa_l3_tools
   ```

2. Install the package:

   ```bash
   pip install -e .
   ```

3. Verify the installation:

   ```bash
   python -c "import CATpyLISA; print('CATpyLISA loaded successfully')"
   ```

---

## Package Structure

The package is organized into modules:

```
.
├── config.yaml
├── data
├── GalacticBinaries
├── MassiveBinariesBlackHoles
├── LICENSE
├── README.md
├── setup.py
└── pyproject.toml
```

### Key Components

- **`config.yaml`**: Stores dynamic configurations for directories and data files.
- **`data/`**: Contains default datasets (e.g., `default_datafile.h5`).
- **`GalacticBinaries/`**: Module for evaluating and visualizing galactic binaries.
- **`MassiveBinariesBlackHoles/`**: Tools for massive binary black hole analysis.
- **`setup.py`**: Installation script.
- **`pyproject.toml`**: Metadata and build system configuration.

---

## Features

### 1. Galactic Binaries Analysis

#### `gbeval.py`
Provides functions to evaluate and visualize galactic binary datasets.

#### `__main__.py`
Allows running galactic binaries evaluation as a standalone script.

### 2. Massive Binaries Black Holes Analysis

#### `visualization_mbhb.py`
Includes:
- `plot_mass_distributions`: Visualizes mass distributions.
- `plot_sky_positions`: Maps positions in the sky.
- `plot_chirp_mass`: Shows chirp mass vs. distance.
- `plot_cross_submissions`: Compares parameters across teams.

#### `mbhbCatalogFusion.py`
Combines multiple catalogs and generates a unified dataset.

---

## Usage

### 1. Configuration File

Edit `config.yaml` to define custom paths for data and output directories.

### 2. Running Scripts

#### Galactic Binaries

Run the Galactic Binaries evaluation:

```bash
python -m GalacticBinaries
```

#### Massive Binaries Black Holes

Execute visualizations:

```bash
python -m MassiveBinariesBlackHoles
```

### 3. Unified Main Entrypoint

The repository now also provides a documented top-level entrypoint for config handling, workflow dispatch, preflight checks, and workdir audits.

Basic commands:

```bash
python main.py config show
python main.py workflow
python main.py run --list
python main.py doctor
```

Concrete workflow examples:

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
```

Preflight mode:

```bash
python main.py run gb-fusion --preflight-only
python main.py run mbhb-fusion --preflight-only
```

The preflight layer now distinguishes between `required` and `optional` prerequisites.
Only missing `required` inputs block execution.

Global audit:

```bash
python main.py doctor
python main.py doctor --target gb-fusion
python main.py doctor --fix
```

`doctor --fix` only creates missing non-destructive directories. It does not generate missing CSV or HDF5 data inputs.

The legacy scientific scripts remain in place under `GalacticBinaries/main_*.py` and `MassiveBinariesBlackHoles/main_*.py`.

---

## Development

### Adding New Features

1. Clone the repository:

   ```bash
   git clone <repository-url>
   cd lisa_l3_tools
   ```

2. Create a feature branch:

   ```bash
   git checkout -b <feature-branch>
   ```

3. Add or modify code, ensuring all changes comply with the existing structure.

4. Commit and push your changes:

   ```bash
   git add .
   git commit -m "Add <feature>"
   git push origin <feature-branch>
   ```

### Validation

For the structural layer added around the scientific scripts:

```bash
python -m pytest -q tests
python -m compileall catpylisa GalacticBinaries MassiveBinariesBlackHoles main.py read_config.py setup_env.py
```

---

## Contribution Guidelines

1. Fork the repository and create pull requests for any contributions.
2. Follow PEP 8 coding standards.
3. Add or update documentation for new features.
4. Include tests for your changes.

---

## License

This project is licensed under the **GNU GENERAL PUBLIC LICENSE Version 3, 29 June 2007**.
