# CAT-13 — Clean notebooks

Date: 2026-12-23. Branch: `chore/cat-13-clean-notebooks`.

Acceptance: no restricted outputs; reproducible execution.

Update 2027-01-02: [eight synthetic notebooks](../../notebooks/synthetic/README.md) were added with their outputs. They use no LDC or team data. The rule below still applies to the 20 analysis notebooks.

## Outputs removed

All 20 tracked notebooks (629 cells) were stripped with the new
`tools/clean_notebooks.py`:

- removed: every code-cell output (1,332 outputs: figures, logs, tracebacks), execution counts, cell metadata other than `tags`, and notebook metadata other than a generic `python3` kernelspec;
- kept: cell sources and cell ids, which were checked identical on all 629 cells before and after cleaning.

Size: 248,264,994 bytes → 447,735 bytes.

The removed outputs held personal home paths, local environment tracebacks,
and figures and tables computed from LDC data and team submissions whose
redistribution rights are open (CAT-03). They remain in the private history
and in the archive bundle. They will not be in the fresh public repository.

Usage:

```bash
python tools/clean_notebooks.py           # clean all tracked notebooks
python tools/clean_notebooks.py --check   # CI: exit 1 if one has outputs
```

The tool uses only the standard library and writes the nbformat layout (one-space
indent, UTF-8, trailing newline), so cleaning a clean notebook is a no-op.

## Source changes (3 kinds, 22 lines)

| Change | Notebooks |
|--------|-----------|
| The config line `os.path.join(os.path.dirname("__file__"), "..", "config.yaml")` is prefixed with `os.environ.get("CATPYLISA_CONFIG") or`, the same variable the scripts honour since CAT-11 | 19 |
| `workdir = "/home/<user>/.../Data"` → `workdir = WORKDIR` (from config, defined in cell 1) | SkyMap |
| Commented personal path → `{workdir}/...` | Visualization |
| **Bug fix**: `np.rec.fromarrays(cat_apc[k] for k in ..., names=...)` raised `SyntaxError` (unparenthesised generator; the stored output was that error). Now `np.rec.fromarrays([cat_apc[k] for k in ...], names=...)` | FusionMBHB, cell 21 |

The fix changes no result: the cell could not run before.

## Execution

What is guaranteed and tested (`tests/test_notebooks.py`, 4 tests):

- every tracked notebook is clean;
- the cleaner removes outputs and run metadata and keeps sources, ids and tags;
- every code cell parses, after the same leading-indent removal and `%`/`!` handling IPython applies. Four cells are indented as a whole and ran correctly in IPython;
- no notebook reads the configuration while ignoring `CATPYLISA_CONFIG`.

The CAT-11 guard (personal paths, `/work/LISA`, credentials in URLs) now covers
notebooks too.

**Not shown: running the notebooks end to end.** Every notebook, including the
smallest (`MBHBCatalog_analysis_notebook`), loads team submissions through
`GBEval`/`MBHBEval` or the Sangria HDF5. These inputs cannot be published until
CAT-03 settles their rights, and the CAT-12 synthetic workdir cannot replace
them. Executing the notebooks needs the real data and a `config.yaml` (or
`CATPYLISA_CONFIG`) pointing at it. Remaining reproducibility gaps, for the owner:

- `MBHBCatalog_analysis_notebook` builds a "FAKE" catalogue with unseeded `np.random`;
- the notebooks import modules by their flat names (`from gbeval import ...`), so they must be started from their own folder (`GalacticBinaries/` or `MassiveBinariesBlackHoles/`), where the compatibility aliases live.

## Evidence

- `python tools/clean_notebooks.py --check`: `20 notebook(s) checked, 0 not clean.`
- Python 3.11 lock environment: `67 passed`.
- `.venv-baseline`: `66 passed, 1 skipped` (the CAT-11 import test needs sympy).
