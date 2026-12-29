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

## Native production phase (post-release development)

Keep the released Python CLI/API, catalogue aliases and scientific reference implementations compatible. New production hot paths for matching, fusion, residuals and overlap use independent Rust libraries with PyO3; use C++20/pybind11 and CUDA/ROCm only where scientifically justified. Keep Python for catalog IO, visualization, notebooks and adapters. Linux, parallel CPU and GW-Compute scheduler contracts are the target. No change of visibility or release without its separate gate.

1. Inventory own constants, physical reference inputs and pinned upstream versions; explicitly preserve historic normalization and numerical reproducibility. Use GW-Constants after a compatible package version is available.
2. Profile the current baseline before moving algorithms; implement separate Rust library and PyO3 binding with the exact existing catalogue contract.
3. Compare fusion/matching/residual/overlap outputs and behavior on deterministic fixtures, then verify wheel and independent install. Do not make private dependencies required or alter the existing release.
4. Measure parallel scaling and test the optional C++/GPU and Slurm/HTCondor adapters only for supported workloads.
