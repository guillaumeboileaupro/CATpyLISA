# CATpyLISA - Public release checklist

All items remain open until evidence is recorded. Keep repository private until release gate passes.

| ID | Task | Acceptance evidence |
|---|---|---|
| CAT-01 | Verify ownership, institutional and contributor rights | Written authorization or documented rights |
| CAT-02 | Scan all refs, history, LFS, artifacts for secrets | Reviewed scan; revoke exposed credentials |
| CAT-03 | Inventory data and notebook outputs | Redistribution rights or synthetic replacement |
| CAT-04 | Resolve MIT README vs GPLv3 LICENSE | Consistent authorized license |
| CAT-05 | Isolate lisabeta_release behind optional adapter | Core works without private access |
| CAT-06 | Capture scientific regression baselines | Reference fixtures, tolerances, provenance |
| CAT-07 | Remove tracked generated build copies after comparison | No unique source lost |
| CAT-08 | Refactor into src/catpylisa | Import compatibility and regression tests |
| CAT-09 | Modernize pyproject packaging | Clean wheel and sdist installation, no install side effects |
| CAT-10 | Audit and lock dependencies | Supported Python matrix and vulnerability report |
| CAT-11 | Externalize HPC paths and credentials | Local synthetic workflow without institutional access |
| CAT-12 | Generate synthetic catalogues | Seeded fixtures and documented units |
| CAT-13 | Clean notebooks | No restricted outputs; reproducible execution |
| CAT-14 | Document mathematics and methods | Equations, units, assumptions, citations |
| CAT-15 | Add GitHub CI and security checks | Green tests, lint, dependency and secret scans |
| CAT-16 | Create branding | Approved logo, banner, accurate badges |
| CAT-17 | Build Sphinx documentation | Clean build |
| CAT-18 | Qualify distribution | Install and run outside source tree |
| CAT-19 | Produce release qualification report | All blockers closed with evidence |
| CAT-20 | Change visibility and update portfolio | Owner approval after release gate |

## Execution order
- [ ] CAT-01 through CAT-04: audit before exposure.
- [ ] CAT-06: establish baseline before refactoring.
- [ ] CAT-05, CAT-07 through CAT-13: implement and validate.
- [ ] CAT-14 through CAT-18: documentation and delivery.
- [ ] CAT-19 and CAT-20: final review and publication.

No forced pushes, worktrees, fabricated test results or AI attribution. One agent per PR. Preserve scientific behavior and existing history unless an explicitly approved remediation requires otherwise.
