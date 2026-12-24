# Development plan

## Remaining work estimate - 2026-12-24

Provisional estimate of cumulative active agent work, as of 2026-12-24; not measured, excluding CI wait, hardware access, long computations and external approvals. The breakdown groups existing work; it neither starts new features nor changes task status or evidence.

| Existing work package | Active agent time |
| --- | ---: |
| Finish rights/data review and reference baselines (CAT-01 to CAT-06) | 1-1.5 h |
| Isolate adapter, refactor and package (CAT-05, CAT-07 to CAT-11) | 2-3 h |
| Synthetic catalogues, notebooks, tests, documentation and branding (CAT-12 to CAT-17) | 1-1.5 h |
| Qualification and publication preparation (CAT-18 to CAT-20) | 1-2 h |
| Total | 5-8 h |

Respect the existing execution order in TODO.md. License selection has been recorded there, and synthetic regression baselines exist according to the current checklist. Real-data validation and redistribution rights remain to be confirmed. Publication requires the owner's separate approval; this estimate does not change repository visibility.

## Current evidence
393 tree entries; generated build/lib copies; 15 notebooks above 1 MB; private lisabeta_release dependency; GPLv3 LICENSE conflicts with README MIT claim; setup.py executes initialization scripts; institutional configuration references; GitLab CI. No scientific tests executed in this audit.

## Target
Independent Python package with src/catpylisa, GB and MBHB modules, catalogues, statistics, visualization, waveform adapters, IO and configuration; tests/unit, integration and scientific; synthetic examples; Sphinx docs; GitHub CI.

```mermaid
flowchart TD
 A[Rights and data audit] --> B[Scientific baseline]
 B --> C[Refactor and isolate private adapters]
 C --> D[Packaging and synthetic examples]
 D --> E[CI and scientific regression]
 E --> F[Qualification report]
 F --> G[Owner-approved public release]
```

Preserve catalogue fusion, VGB, MBHB, GMM, priors, posteriors, convergence, overlap, residuals, sky maps and Sangria analysis. Compare generated copies before removal. Keep optional waveform backend isolated. Use TODO.md for detailed acceptance criteria. Stop if rights, data, secrets or scientific regressions remain unresolved.
