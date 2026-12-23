# CATpyLISA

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
# Two dependencies cannot be resolved by pip and are installed explicitly:
# - lisa-data-challenge (ldc): its PyPI source archives declare version 0.0.0;
# - acor: needs numpy at build time.
pip install cython "setuptools<70" wheel
pip install --no-deps --no-build-isolation \
    https://files.pythonhosted.org/packages/source/l/lisa-data-challenge/lisa_data_challenge-1.2.5.tar.gz \
    acor==1.1.1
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
   git clone https://gitlab.oca.eu/gboileau/lisa_l3_tools.git
   cd lisa_l3_tools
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
   5. Install the private module `lisabeta_release` if access is available:
      - If the user has access, the script asks for a GitLab personal access token (PAT) associated with the GitLab server `gitlab.in2p3.fr`.
      - To obtain a token:
         1. Go to [https://gitlab.in2p3.fr/-/profile/personal_access_tokens](https://gitlab.in2p3.fr/-/profile/personal_access_tokens).
         2. Create a token with the permission scope `read_repository`.
         3. Set an expiration date (for example, 3 to 6 months).
         4. Copy the generated token (it starts with `glpat-...`).
      - The script then uses this token to install `lisabeta_release` directly from the private repository.
      - If no access is available, the user must request it by contacting Sylvain Marsat (sylvain.marsat@irap.omp.eu).
      - `lisabeta` is optional. Without it, CATpyLISA still loads catalogues, runs the fusion arithmetic and plots catalogue parameters; only MBHB waveforms, SNRs and overlaps raise a `WaveformBackendUnavailable` error that explains what is missing (see `MassiveBinariesBlackHoles/mbhb_waveforms.py`).

   6. Execute the local initialization script `initialize_project.sh` if it is present, to finalize the environment setup.
   7. Verify the installation of all necessary Python modules by importing them one by one.
   8. Register the Conda environment `CATpyLISA` as a new Jupyter kernel named `catpylisa`.
   9. Offer to launch JupyterLab automatically at the end:
      - If accepted, JupyterLab is launched directly.
      - The available Jupyter notebooks (`*.ipynb` files) in the repository can then be opened using the `catpylisa` kernel.

5. After completion, the CATpyLISA environment is fully installed, all dependencies are configured, and the system is ready to use the provided notebooks.  
   If `lisabeta_release` was not installed, everything except MBHB waveform, SNR and overlap computations remains available.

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

## Access to submission Data

All submission data submitted or generated for the user `boileaug` is stored on the TREX server under the following directory:

```
/work/LISA/boileaug
```

Users with authorized access can retrieve or interact with the data by connecting to the TREX system.

## Access to the CNES HPC Server

Access to the CNES High Performance Computing (HPC) servers requires the configuration of a secure proxy connection and follows the official CNES guidelines.

Please refer to the following official documentation pages:

- Proxy connection setup: [https://hpc.pages.cnes.fr/wiki-hpc-sphinx/connexion-proxy.html](https://hpc.pages.cnes.fr/wiki-hpc-sphinx/connexion-proxy.html)
- HPC server user manual: [https://hpc.pages.cnes.fr/wiki-hpc-sphinx/Manuel-de-demarrage.html](https://hpc.pages.cnes.fr/wiki-hpc-sphinx/Manuel-de-demarrage.html)

Users must ensure that the proxy configuration is correctly established before attempting to access the HPC server resources.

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

### Online Documentation (if hosted)

If the documentation is hosted online (e.g., GitLab Pages or Read the Docs), you can access it at:

```
https://gitlab.oca.eu/gboileau/lisa_l3_tools/-/wikis/Home
```

### Additional workflow references

The repository also includes:

- `WORKFLOW.md`
- `WORKFLOW_PREREQUISITES.md`
- `docs/source/workflow.rst`
- `docs/source/prerequisites.rst`
- `wiki.md`
- `docs/wiki.md`

### Validation commands

For the structural layer introduced around the scientific scripts:

```bash
python -m pytest -q tests
python -m compileall catpylisa GalacticBinaries MassiveBinariesBlackHoles main.py read_config.py setup_env.py
```

---

For additional details or troubleshooting, please refer to the `CONTRIBUTING.md` file or contact the repository maintainers.

## License

This project is licensed under the GNU General Public License v3.0 (GPLv3). See [LICENSE](LICENSE).

## Add your files

- [ ] [Create](https://docs.gitlab.com/ee/user/project/repository/web_editor.html#create-a-file) or [upload](https://docs.gitlab.com/ee/user/project/repository/web_editor.html#upload-a-file) files
- [ ] [Add files using the command line](https://docs.gitlab.com/ee/gitlab-basics/add-file.html#add-a-file-using-the-command-line) or push an existing Git repository with the following command:

```
cd existing_repo
git remote add origin https://gitlab.oca.eu/gboileau/lisa_l3_tools.git
git branch -M main
git push -uf origin main
```

## Integrate with your tools

- [ ] [Set up project integrations](https://gitlab.oca.eu/gboileau/lisa_l3_tools/-/settings/integrations)

## Collaborate with your team

- [ ] [Invite team members and collaborators](https://docs.gitlab.com/ee/user/project/members/)
- [ ] [Create a new merge request](https://docs.gitlab.com/ee/user/project/merge_requests/creating_merge_requests.html)
- [ ] [Automatically close issues from merge requests](https://docs.gitlab.com/ee/user/project/issues/managing_issues.html#closing-issues-automatically)
- [ ] [Enable merge request approvals](https://docs.gitlab.com/ee/user/project/merge_requests/approvals/)
- [ ] [Set auto-merge](https://docs.gitlab.com/ee/user/project/merge_requests/merge_when_pipeline_succeeds.html)

## Test and Deploy

Use the built-in continuous integration in GitLab.

- [ ] [Get started with GitLab CI/CD](https://docs.gitlab.com/ee/ci/quick_start/index.html)
- [ ] [Analyze your code for known vulnerabilities with Static Application Security Testing (SAST)](https://docs.gitlab.com/ee/user/application_security/sast/)
- [ ] [Deploy to Kubernetes, Amazon EC2, or Amazon ECS using Auto Deploy](https://docs.gitlab.com/ee/topics/autodevops/requirements.html)
- [ ] [Use pull-based deployments for improved Kubernetes management](https://docs.gitlab.com/ee/user/clusters/agent/)
- [ ] [Set up protected environments](https://docs.gitlab.com/ee/ci/environments/protected_environments.html)

***

# Editing this README

When you're ready to make this README your own, just edit this file and use the handy template below (or feel free to structure it however you want - this is just a starting point!). Thanks to [makeareadme.com](https://www.makeareadme.com/) for this template.

## Suggestions for a good README

Every project is different, so consider which of these sections apply to yours. The sections used in the template are suggestions for most open source projects. Also keep in mind that while a README can be too long and detailed, too long is better than too short. If you think your README is too long, consider utilizing another form of documentation rather than cutting out information.

## Name
Choose a self-explaining name for your project.

## Description
Let people know what your project can do specifically. Provide context and add a link to any reference visitors might be unfamiliar with. A list of Features or a Background subsection can also be added here. If there are alternatives to your project, this is a good place to list differentiating factors.

## Badges
On some READMEs, you may see small images that convey metadata, such as whether or not all the tests are passing for the project. You can use Shields to add some to your README. Many services also have instructions for adding a badge.

## Visuals
Depending on what you are making, it can be a good idea to include screenshots or even a video (you'll frequently see GIFs rather than actual videos). Tools like ttygif can help, but check out Asciinema for a more sophisticated method.

## Installation
Within a particular ecosystem, there may be a common way of installing things, such as using Yarn, NuGet, or Homebrew. However, consider the possibility that whoever is reading your README is a novice and would like more guidance. Listing specific steps helps remove ambiguity and gets people to using your project as quickly as possible. If it only runs in a specific context like a particular programming language version or operating system or has dependencies that have to be installed manually, also add a Requirements subsection.

## Usage
Use examples liberally, and show the expected output if you can. It's helpful to have inline the smallest example of usage that you can demonstrate, while providing links to more sophisticated examples if they are too long to reasonably include in the README.

## Support
Tell people where they can go to for help. It can be any combination of an issue tracker, a chat room, an email address, etc.

## Roadmap
If you have ideas for releases in the future, it is a good idea to list them in the README.

## Contributing
State if you are open to contributions and what your requirements are for accepting them.

For people who want to make changes to your project, it's helpful to have some documentation on how to get started. Perhaps there is a script that they should run or some environment variables that they need to set. Make these steps explicit. These instructions could also be useful to your future self.

You can also document commands to lint the code or run tests. These steps help to ensure high code quality and reduce the likelihood that the changes inadvertently break something. Having instructions for running tests is especially helpful if it requires external setup, such as starting a Selenium server for testing in a browser.

## Authors and acknowledgment
Show your appreciation to those who have contributed to the project.

## License
For open source projects, say how it is licensed.

## Project status
If you have run out of energy or time for your project, put a note at the top of the README saying that development has slowed down or stopped completely. Someone may choose to fork your project or volunteer to step in as a maintainer or owner, allowing your project to keep going. You can also make an explicit request for maintainers.
