# CAT-11 — Externalize HPC paths and credentials

Date: 2026-12-23. Branch: `refactor/cat-11-externalize-hpc`.

Acceptance: a local synthetic workflow runs without institutional access.

## Configuration now reaches every workflow

Before CAT-11, the 19 scientific modules read `<project root>/config.yaml` at
import time, whatever was passed to `main.py --config` or set in
`CATPYLISA_CONFIG`; only the preflight checks honoured those options.

| Change | Effect |
|--------|--------|
| `config.legacy_config_file()` now calls `resolve_config_path()` | Modules follow `CATPYLISA_CONFIG`, then `CATpyLISA_BASEDIR`, then `<project root>/config.yaml`. With no variable set, the file is the same as before. |
| `cli.cmd_run` exports `--config` as `CATPYLISA_CONFIG` for the duration of the run (restored afterwards) | `main.py --config FILE run <target>` now uses `FILE` in the workflow scripts and the modules they import. |

No scientific code was changed: the modules still read `workdir` and
`project_root` the same way.

## Institutional references removed from the tree

| Item | Before | After |
|------|--------|-------|
| `install_catpylisa.sh` | Interactive prompt for a GitLab token, `pip install` from the private `lisabeta_release` repository, commented URLs including one with a literal token | `lisabeta` installed only if `LISABETA_PIP_SPEC` is set; no token is requested or stored; `lisabeta` no longer reported as missing |
| `setup_links_lfs.sh` | Hard-coded personal data path; ran `git lfs track` and `git commit` | Renamed `link_data.sh`: source from argument or `CATPYLISA_DATA_DIR`, only creates symlinks, never touches git |
| `.gitattributes` | Five LFS patterns for `linked_data/` (never used: no LFS object exists) | Removed; `linked_data/` stays ignored |
| `initialize_project.sh` | Downloaded a placeholder file from `example.com` and wrote config keys (`base_dir`, `data_dir`) the code does not read | Removed; `setup_env.py` / `main.py config init` write the real configuration |
| `README.md` | TREX user name and `/work/...` directory, CNES HPC proxy section, private GitLab clone URL, token instructions, a third party's e-mail, GitLab README template | Replaced by an "Input data" section (LDC public data, `link_data.sh`, configuration order); template removed |
| `wiki.md`, `docs/wiki.md` | Link to the old GitLab wiki | Removed |
| `WORKFLOW_PREREQUISITES.md` | Links with absolute paths to the old clone | Relative links (all resolve) |
| `docs/source/**/*.rst` | Personal data paths in examples | `/path/to/Data` placeholders |
| `GalacticBinaries/main_visualization.py` | Absolute personal path inside a disabled code block | `{workdir}/...` |

Public LDC download URLs (`lisa-ldc.lal.in2p3.fr`) in `gbeval.py` and
`mbhbeval.py` are kept: they are the official public data source.

Out of scope here:
- Notebook outputs still contain personal paths: CAT-13.
- `.gitlab-ci.yml` holds no credential in the current tree. It is replaced in CAT-15.

## Token finding

A commented line of the old `install_catpylisa.sh` held a literal value with the
shape of a GitLab personal access token. It was missed by the CAT-02 audit, which
has been corrected. The line is gone from the tree but remains in the private
history (11 commits). **The owner must revoke the token.**

## Regression guard

`tests/test_local_configuration.py` (5 tests):

- the default configuration path is unchanged;
- `CATPYLISA_CONFIG` is honoured by `legacy_config_file()`;
- `--config` is exported to the workflow and then restored;
- in a subprocess with no repository `config.yaml`, `catpylisa.gb.Prior` imports and takes its `WORKDIR` from a temporary local config;
- tracked files contain no personal home path, `/work/LISA` path, or URL with embedded credentials. This excludes notebooks (CAT-13) and release reports. Failures report the file, line and kind only, never the value.

Checked against the pre-CAT-11 tree: the guard flags both credential URLs of the
old `install_catpylisa.sh` (lines 72 and 91) and the old data path.

## Evidence

- Python 3.11 lock environment: `56 passed` (including the subprocess import test).
- `.venv-baseline`: `55 passed, 1 skipped` (sympy not installed there, so the import test is skipped).
- `bash -n` on `install_catpylisa.sh` and `link_data.sh`. `link_data.sh` without arguments exits 2 with a usage message.
