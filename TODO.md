# CATpyLISA - Public release checklist

## Remaining work estimate - 2026-12-24

Estimated remaining active work: **5-8 h** (see [development plan](dev_plan.md#remaining-work-estimate---2026-12-24)). Existing CAT-01 to CAT-20 acceptance criteria remain authoritative; document evidence and resolve the outstanding rights, data and scientific-baseline questions before publication. No task is marked complete by this estimate.

All items remain open until evidence is recorded. Keep repository private until release gate passes.

| ID | Task | Acceptance evidence | Status |
|---|---|---|---|
| CAT-01 | Verify ownership, institutional and contributor rights | Written authorization or documented rights | Agreement obtained per owner (2026-12-23); reference to the written agreements still to be added to docs/release/audit-cat-01-04.md |
| CAT-02 | Scan all refs, history, LFS, artifacts for secrets | Reviewed scan; revoke exposed credentials | Scanned 2026-12-23 (regex + gitleaks, all refs): no live secret; personal paths and e-mails in history. Awaiting owner review |
| CAT-03 | Inventory data and notebook outputs | Redistribution rights or synthetic replacement | Inventory done 2026-12-23; redistribution rights unknown for notebooks, PDFs and data files |
| CAT-04 | Resolve MIT README vs GPLv3 LICENSE | Consistent authorized license | Decided GPLv3 (owner, 2026-12-23); README and pyproject.toml (GPL-3.0-only) aligned. Dependency licence compatibility pending CAT-05 |
| CAT-05 | Isolate lisabeta_release behind optional adapter | Core works without private access | Open |
| CAT-06 | Capture scientific regression baselines | Reference fixtures, tolerances, provenance | Synthetic baselines captured 2026-12-23 (6 cases, seeds, tolerances, manifest; 33 tests pass on main after merges): docs/release/cat-06-baselines.md. Real-data baselines pending LDC data; 5 existing defects recorded, not fixed |
| CAT-07 | Remove tracked generated build copies after comparison | No unique source lost | Open |
| CAT-08 | Refactor into src/catpylisa | Import compatibility and regression tests | Open |
| CAT-09 | Modernize pyproject packaging | Clean wheel and sdist installation, no install side effects | Open |
| CAT-10 | Audit and lock dependencies | Supported Python matrix and vulnerability report | Open |
| CAT-11 | Externalize HPC paths and credentials | Local synthetic workflow without institutional access | Open |
| CAT-12 | Generate synthetic catalogues | Seeded fixtures and documented units | Open |
| CAT-13 | Clean notebooks | No restricted outputs; reproducible execution | Open |
| CAT-14 | Document mathematics and methods | Equations, units, assumptions, citations | Open |
| CAT-15 | Add GitHub CI and security checks | Green tests, lint, dependency and secret scans | Open |
| CAT-16 | Create branding | Approved logo, banner, accurate badges | Open |
| CAT-17 | Build Sphinx documentation | Clean build | Open |
| CAT-18 | Qualify distribution | Install and run outside source tree | Open |
| CAT-19 | Produce release qualification report | All blockers closed with evidence | Open |
| CAT-20 | Change visibility and update portfolio | Owner approval after release gate | Open |

## Execution order
- [ ] CAT-01 through CAT-04: audit before exposure.
- [ ] CAT-06: establish baseline before refactoring.
- [ ] CAT-05, CAT-07 through CAT-13: implement and validate.
- [ ] CAT-14 through CAT-18: documentation and delivery.
- [ ] CAT-19 and CAT-20: final review and publication.

No forced pushes, worktrees, fabricated test results or AI attribution. One agent per PR. Preserve scientific behavior and existing history unless an explicitly approved remediation requires otherwise.
