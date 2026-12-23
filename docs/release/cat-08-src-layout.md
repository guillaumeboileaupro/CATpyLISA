# CAT-08 Refactor into src/catpylisa

Date: 2026-12-23. Status: **done**. The code was moved without changing any scientific computation. Module names, class names and behaviour are unchanged.

## New layout

```mermaid
flowchart LR
    subgraph src/catpylisa
        core[config, cli, workflow, ui]
        gb[gb: gbeval, Fusion, GMM, Normal_Test, ... 17 modules]
        mbhb[mbhb: mbhbeval, mbhbCatalogFusion, mbhb_waveforms, ... 6 modules]
    end
    legacyGB[GalacticBinaries/*.py aliases + main_*.py scripts + notebooks]
    legacyMB[MassiveBinariesBlackHoles/*.py aliases + main_*.py scripts + notebooks]
    legacyGB -->|sys.modules alias| gb
    legacyMB -->|sys.modules alias| mbhb
    gb --> core
    mbhb --> core
    gb -.optional.-> ldc[(ldc / fastgb)]
    mbhb -.optional.-> lisabeta[(lisabeta)]
```

| Before | After |
|---|---|
| `catpylisa/` | `src/catpylisa/` |
| `GalacticBinaries/<module>.py` (17 library modules) | `src/catpylisa/gb/<module>.py` |
| `MassiveBinariesBlackHoles/<module>.py` (6 library modules) | `src/catpylisa/mbhb/<module>.py` |
| `GalacticBinaries/main_*.py`, `MassiveBinariesBlackHoles/main_*.py`, `__init__`, `__main__`, notebooks, results | unchanged |

## What changed in the code

- **Imports between modules.** Flat imports such as `from gbeval import GBEval` became relative imports (`from .gbeval import GBEval`): 33 statements in 20 modules. No other line of the scientific modules changed.
- **Configuration path.** The 19 modules that read `config.yaml` at import time used `os.path.join(os.path.dirname(__file__), "..", "config.yaml")`, which pointed to the project root. After the move, that expression would point inside `src/`. It is replaced by `catpylisa.config.legacy_config_file()`, which returns the same file, `<project root>/config.yaml`. The code that reads and checks the file is untouched. Making this configuration independent of the source tree belongs to CAT-11.
- **`catpylisa.config._default_project_root()`** returns the project root of a source checkout (`src/catpylisa/../..`, identified by `pyproject.toml`), as before the move. For an installed package, which has no project root, it now returns the working directory instead of `site-packages/`.
- **Compatibility aliases.** Each moved module keeps a file at its former location that replaces itself in `sys.modules` with `catpylisa.<pkg>.<module>`. `import gbeval` from the folder (notebooks, `main_*.py`, the CLI runner), `import GalacticBinaries.gbeval` and `import catpylisa.gb.gbeval` therefore return the same module object. Class identity and module state, such as the `GBEval` instance cache, are shared. When `catpylisa` is not installed, the alias adds `<project root>/src` to `sys.path`.
- **Packaging and tooling.**
  - `pyproject.toml` maps `""` to `src/` and lists the packages explicitly, keeping the two legacy folders as packages for the aliases and scripts.
  - pytest uses `pythonpath = ["src"]`.
  - `main.py` and the Sphinx `conf.py` add `src/` when the package is not installed.

## Evidence

- `pytest tests` with the unchanged CAT-06 harness, which still used the old flat imports and so went through the aliases: **40 passed**.
- Harness switched to the canonical `catpylisa.gb` / `catpylisa.mbhb` imports, plus `tests/test_import_compatibility.py`: **51 passed**.
  - The new file checks that each of the 23 modules has an alias and a new home, and that the legacy config file is still `<root>/config.yaml`.
  - For the 8 modules importable in the baseline environment, it checks that the flat, legacy-package and canonical imports give the same object, and that `GalacticBinaries.GBEval is catpylisa.gb.gbeval.GBEval`.
- All CAT-06 scientific references pass unchanged. The scientific code produces the same values.
- `python main.py --help` works, and `python main.py run gb-residual --preflight-only` finds the inputs.
- `pip wheel .` builds `CATpyLISA-0.2.0-py3-none-any.whl`, containing `catpylisa` (9 files), `catpylisa/gb` (18), `catpylisa/mbhb` (7), `GalacticBinaries` (33) and `MassiveBinariesBlackHoles` (11).

## Left for later items

- Import-time side effects (reading `config.yaml`, printing) remain: CAT-11.
- Module names keep their historical capitalisation (`Fusion`, `GMM`, ...). Renaming to PEP 8 names can come later, behind the same aliases.
- The legacy scripts and the notebooks still use flat imports, through the aliases. They are cleaned under CAT-13.
