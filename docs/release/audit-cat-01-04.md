# Pre-exposure audit: CAT-01 to CAT-04

Date: 2026-12-23. Scope: every ref of `origin` (12 remote branches, 36 commits), working tree of `main` at `3a441a3`.
Status: **release blocked**. Nothing in this audit was changed in the code, the history or the remote.

## Method

| Check | Command or tool | Scope |
|---|---|---|
| History and authorship | `git log --all`, `git branch -r` | all refs |
| Tracked and historical files | `git log --all --name-only` | all refs, 823 distinct paths |
| LFS | `.gitattributes`, `git lfs ls-files <ref>` on every branch | all refs |
| Secret patterns | regex scan of `git log --all -p` (AWS, private keys, GitHub/GitLab/Slack tokens, password/secret/token assignments, credentials in URLs, e-mails, home paths, HPC names); values redacted in output | all refs, excluding `docs/build` and `*.ipynb` |
| Notebooks | same patterns on every tracked `.ipynb`, with redacted context | `main` |
| Dedicated scanner | `gitleaks git --log-opts=--all --redact --max-target-megabytes 5` (Docker image `zricethezav/gitleaks:latest`) | all refs; blobs over 5 MB skipped (covered by the notebook scan above) |
| Licence | `LICENSE`, `README.md`, `setup.py` classifiers | `main` |

## CAT-01 Ownership and contributor rights: closed (owner attestation, 2026-12-23)

Findings:

- The GitHub history is a re-import: all 36 commits are authored by a single account, and 12 commits dated 2026-07-04 named `feat: import CATpyLISA branch <name>` each import one branch of an earlier GitLab project (gitlab.in2p3.fr). The original per-author history is not in this repository.
- Branch names (`develop_christophe`, `develop_david`, `play_with_notebooks_david`, `sandbox_script_martin`, `sartirana/refactor`), home directories of four other users found in source history and an e-mail address at another laboratory show that **at least four other people contributed code** to the imported branches.
- The project was developed in an institutional context (LISA, LDC Sangria data, CNES TREX demonstration, institutional HPC paths).

Owner statement, 2026-12-23: the written agreements of the contributors and of the institution have been obtained. They are kept by the owner outside the repository, in a location agents cannot access, and are deliberately not copied into git (personal data). The evidence recorded here is the owner's attestation; the owner can produce the agreements on request.

Originally needed: written agreement from each contributor (or proof their contributions are not in the released files) and the employer's or consortium's authorisation to publish under the chosen licence. Evidence to store: links or references to those agreements in this file.

## CAT-02 Secrets in refs, history, LFS and artifacts: no live secret found, review pending

Findings:

- No private key, cloud key, GitHub/GitLab/Slack token or hard-coded password matched in any ref.
- Credentials in URLs: `pip install git+https://<user>:<secret>@gitlab.in2p3.fr/.../lisabeta_release.git` in `.gitlab-ci.yml` and `install_catpylisa.sh` (several branches). The secret part is a CI variable, not a literal value; the user part is a literal user name. The private repository URL is itself information about a restricted dependency (see CAT-05).
- **Correction (2026-12-23, found during CAT-11):** the classification above missed one line. A *commented* line of `install_catpylisa.sh` (line 91 before CAT-11) holds `pip install git+https://<value>@gitlab.in2p3.fr/.../lisabeta_release.git` where `<value>` is a 20-character literal with the shape of a legacy GitLab personal access token, not a user name. It is present in 11 commits on the GitHub remote (first import 2026-07-04). The value is not reproduced here. gitleaks did not flag it. **Owner action: revoke that token on gitlab.in2p3.fr** (or confirm it is already expired). The line is removed from the tree in CAT-11; the history keeps it, which is acceptable only because the public release is a fresh repository.
- A placeholder `https://<user>:<token>@<gitlab-url>/...wiki.git` in `.gitlab-ci.yml`; placeholder only.
- Token/password matches in notebooks are all inside base64-encoded output images (false positives).
- LFS: `.gitattributes` declares five `linked_data/*.h5|*.npy` patterns, but no branch contains an LFS pointer or object. The LDC data files are not in the repository.
- Personal or institutional data that are not secrets but should not be published: home directory paths of five users (`/home/...`), `/data/...` and `/work/LISA` HPC paths, four e-mail addresses (the author's institutional address, one at another laboratory, two on the GitLab server; in README, setup.py, CI), the TREX server user name and directory in `README.md`.
- gitleaks: 0 findings (details below).

Needed before closing: owner review of this list; if the GitLab CI variable ever held a personal token, revoke it as a precaution. Removing personal paths and e-mails from the *history* would need a history rewrite, which this project forbids without explicit approval; alternative is to publish a fresh, cleaned history (decision for the owner).

### gitleaks

gitleaks v8.30.1, run 2026-12-23: 36 commits scanned on all refs, ~2.43 GB in 11 min 17 s, **0 findings** (`no leaks found`). Blobs over 5 MB (the large notebooks) were skipped by the scanner and are covered by the notebook regex scan above.

## CAT-03 Data and notebook outputs: inventory done, rights unknown

| Item | Where | Size | Nature | Redistribution |
|---|---|---|---|---|
| 18 notebooks with outputs | `main` (`GalacticBinaries/`, `MassiveBinariesBlackHoles/`) | 0.2 to 66 MB each, 15 over 1 MB | rendered plots from LDC Sangria/Spritz analyses, absolute `/home/...` paths | unknown: derived from LDC data |
| `GalacticBinaries/CNES_Trex_Demo.pdf` | `origin/demo` | 2.8 MB | CNES TREX demonstration | unknown, likely institutional |
| `docs/LISAOCAtpy_description.pdf` | `origin/sandbox_script_martin` | 92 kB | project description | unknown |
| `GalacticBinaries/results/**` (`.npy`, `.png`) | `origin/Dev_Boileau` | small | overlap and scaled-error variation results | own results; provenance to document |
| `Toymodel_prior/**` (`.csv`, `.png`) | `origin/Dev_Boileau` | small | toy-model prior reweighting outputs | own results, synthetic |
| `MassiveBinariesBlackHoles/df_sources_index_4_APC_AEI.npy` | `origin/Dev_Boileau` | 392 B | source index shared between two institutes | unknown |
| `auxfiles/default_datafile.h5` | `origin/sartirana/refactor` | 1.3 kB | default data file | unknown |
| `config/path_to_data.yaml`, `configTest.yaml` | other branches | small | data paths | contains institutional paths |
| LDC Sangria / Spritz training files, GB light catalogues | referenced by `.gitattributes`, not committed | n/a | LDC challenge data | not in repository; download instructions only |
| `docs/build/**`, `build/lib/**`, `CATpyLISA.egg-info/**` | `main` and others | | generated copies | to remove under CAT-07 |

Needed before closing: for each "unknown" row, either documented redistribution rights or replacement by synthetic data (CAT-12), and stripping of notebook outputs (CAT-13).

## CAT-04 Licence: decided GPLv3 (owner, 2026-12-23)

Before: `LICENSE` GPLv3; `README.md` said MIT; `setup.py` declared GPLv3 in its active definitions and MIT in a disabled (string-quoted) block.
Change: `README.md` and the disabled `setup.py` block now say GPLv3. `pyproject.toml` has no licence field yet; it is added with the metadata migration (CAT-09).
Still to check: compatibility of GPLv3 with the licences of `ldc` and `lisabeta_release` (CAT-05), and contributor and institutional agreement to GPLv3 (CAT-01).

## Decision: new repository with a clean history (owner, 2026-12-23)

The public release will be a new repository whose history starts from a cleaned tree. Personal paths and e-mails in the history of this repository therefore do not need a history rewrite; they only need to be absent from the tree that seeds the new repository. Only this repository is kept (owner, 2026-12-23): the GitLab remote of `lisa_l3_tools` is no longer accessible, so its local clone is the only copy of what was never imported (listed below).

## Relation to the original repository `lisa_l3_tools`

`lisa_l3_tools` (private GitLab at the author's laboratory, 105 commits by two people under three author names) is the origin of this repository. Comparison of every remote branch by path and blob hash (2026-12-23):

- No file differs in content between the two repositories on any branch. This repository adds only the agent instructions on `main` (`AGENTS.md`, `CLAUDE.md`, `TODO.md`, `dev_plan.md`, `.agents/`, `.claude/`).
- The GitHub import left out, on every branch, `config.yaml`, 12 `linked_data/` symlinks to local data and the `.ipynb_checkpoints/` copies.
- Also left out: `data/` on `develop_christophe` (117 files, 3.3 GB: the LDC Sangria training file, a GB catalogue and other teams' LDC submissions `apc-l2it_old`, `eth_old`), 216 `docs/build/html` files on `sartirana/refactor`, 18 `__pycache__` files on `feature_DocHierarchy`, `config/config.yaml` on two branches, and `Check_VGB_analysis_notebook.ipynb` on `play_with_notebooks_david`.
- `lisa_l3_tools` keeps what was never imported: its per-author history, 4 local-only commits (2 on `merge_backup`, 2 on `feature_DocHierarchy`), local branches `christophe_isole`, `christophe_merge`, `merge_backup`, and uncommitted work in its working tree (`catpylisa/ui.py`, `catpylisa/science_explorer.py`, `tests/test_ui.py`).
- The uncommitted UI work was recovered on 2026-12-23 into the local branch `rescue/ui-wip` (from `origin/Dev_Boileau`; files byte-identical to the source; `pytest tests`: 23 passed). The 4 local-only commits and the per-author history were not recovered; keep the local `lisa_l3_tools` clone until CAT-01 is closed.
- The most advanced code is `Dev_Boileau` (identical in both repositories): it alone has the `catpylisa/` package (workflow CLI, configuration, UI), `tests/`, `WORKFLOW*.md` and the Sphinx workflow pages. `main` does not have them.
- The input data for CAT-06 exist on the author's machine outside both repositories (`linked_data/` symlinks target a local data folder).

## Next step

Per `dev_plan.md`, publication stays blocked until the owner resolves CAT-01 and reviews CAT-02 and CAT-03. CAT-06 (scientific baselines) does not expose anything and can start in parallel from `Dev_Boileau`, with the local LDC data, once the `ldc`/`lisabeta` environment is installed.
