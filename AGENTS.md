# Agent instructions

Read TODO.md, dev_plan.md and skills before changes. Work on a normal branch, one agent per PR; no worktrees or forced pushes. Do not change visibility until the release gate is documented and approved. Do not expose institutional data, credentials, private dependencies or restricted notebook outputs. Preserve authorship and scientific methods. Establish numerical regression baselines before refactoring; document units, seeds, tolerances and provenance. Never claim tests ran without logs. Use the scientific-validation and public-release skills. Keep TODO.md updated with evidence. No AI attribution in commits or PRs.

## Mandatory development skills

Read the applicable skills before implementation; architecture, testing and scientific validation apply to every scientific refactor.

- [python-development](.agents/skills/python-development/SKILL.md)
- [scientific-computing](.agents/skills/scientific-computing/SKILL.md)
- [software-architecture](.agents/skills/software-architecture/SKILL.md)
- [testing](.agents/skills/testing/SKILL.md)
- [python-packaging](.agents/skills/python-packaging/SKILL.md)
- [devsecops](.agents/skills/devsecops/SKILL.md)
- [documentation](.agents/skills/documentation/SKILL.md)
- [scientific-validation](.agents/skills/scientific-validation/SKILL.md)
- [public-release](.agents/skills/public-release/SKILL.md)

## Native and shared-constant migration gate

Keep the released Python CLI/API, catalogue aliases and scientific reference implementations compatible. New production hot paths for matching, fusion, residuals and overlap use independent Rust libraries with PyO3; use C++20/pybind11 and CUDA/ROCm only where scientifically justified. Keep Python for catalog IO, visualization, notebooks and adapters. Linux, parallel CPU and GW-Compute scheduler contracts are the target. No change of visibility or release without its separate gate.

Do not duplicate GW-Constants values in new production code. Audit existing local, Astropy and lisaconstants reference sets separately. Do not silently change legacy solar-mass or rounded parsec values, observation time, noise parameters or nominal arms. Pin the shared catalog, compare baseline numerical outputs, and maintain independent installability before changing production imports.
