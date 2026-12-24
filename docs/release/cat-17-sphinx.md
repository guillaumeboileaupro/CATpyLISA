# CAT-17 — Sphinx documentation

Date: 2026-12-24. Branch: `docs/cat-17-sphinx-clean`.

Acceptance: clean build.

**Result: `sphinx-build -W --keep-going` passes with 0 warnings and 0 errors**,
on Sphinx 8.1.3 (the hashed `requirements/docs.txt`, used by CI) and on
Sphinx 9.0.4. CI now builds the docs in strict mode.

Before this item, the same build produced 155 problems: 80 warnings, 72
errors and 3 critical.

## Changes

**Configuration** (`docs/source/conf.py`):

- autodoc references the real module paths (`catpylisa.gb.gbeval.GBEval`, `catpylisa.mbhb.mbhbeval.MBHBEval`, `catpylisa.mbhb.mbhbCatalogFusion.MBHBCatalogProcessor`). The API classes were not rendered at all before, because the imports failed;
- the scientific stack is mocked with `autodoc_mock_imports`, so the docs job stays light. PyYAML is real and was added to the hashed docs lock;
- a temporary `CATPYLISA_CONFIG` is set when none exists, because the modules read their config at import time (CAT-11);
- `release` is read from `pyproject.toml` (0.2.0), replacing a stale 0.1.0.

**Structure:**

- `docs/source/__init__.rst` moved to `GalacticBinaries/__init__.rst`, where `index.rst` expected it;
- the second `autoclass` of `MBHBCatalogProcessor` is marked `:no-index:`;
- `visualization_mbhb.rst` used `.. contents::` as a hand-written list; it is now a plain list.

**Docstrings: 511 section headings in 9 modules.** `Parameters:` + `----------`
became `Parameters` + `----------`, the numpy style napoleon expects. Only those
two-line pairs were edited. For each file, the AST with every bare string
statement blanked (docstrings and disabled code blocks) was compared before and
after and is **identical**, so no executable code changed. Tests are unchanged.

**Hand-written RST pages: Markdown habits converted**, by scripted rules, then
by hand:

- lines starting with one stray space, which created accidental block quotes;
- missing blank lines before and after lists, nested lists and directives;
- list continuations indented past the item text;
- Markdown `---` rules and fences;
- short title underlines;
- two lines glued together (`...values)interpol`);
- an unclosed `**`;
- a misaligned grid-table row in `prerequisites.rst`;
- inconsistent heading levels in `Convergence.rst` and `Posterior.rst`: three top-level sections each used `-` where `+` was meant.

## Content check

The rendered text of every page was compared word by word with the build from
`main`. No word was lost. The only differences are 45 occurrences of
`code`/`block`/`python`/`bash`, which were the text of broken `.. code-block::`
directives printed as prose and now render as code blocks. The API pages for
`GBEval`, `MBHBEval` and `MBHBCatalogProcessor` now show their members.

## Evidence

- `sphinx -W --keep-going`: rc 0 on Sphinx 8.1.3 and on 9.0.4.
- Tests: `.venv-baseline` 71 passed, 1 skipped (that test needs sympy); `.venv-py311` 72 passed.
- `ruff check .`: passed. `actionlint`: passed.
