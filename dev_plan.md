# Development plan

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
