# CATpyLISA Workflow

## Main entrypoint

Use the project root `main.py` file as the primary entrypoint:

```bash
python main.py config show
python main.py workflow
python main.py run gb
python main.py run mbhb
python main.py run gb-fusion
python main.py run mbhb-fusion
python main.py run production-gb-fusion
python main.py run production-mbhb-fusion
python main.py doctor
```

## Standard workflow

1. Create or update the local configuration.
2. Verify the active `workdir` and generated directories.
3. Run the Galactic Binaries or MBHB pipeline from the unified CLI.
4. Build the documentation from `docs/` when publishing or reviewing outputs.

Concrete workflow targets already wired into the CLI:

- `gb-fusion`
- `gb-visualization`
- `gb-check-vgb`
- `mbhb-catalog`
- `mbhb-fusion`
- `mbhb-visualization`

Preflight support is built into these workflows:

```bash
python main.py run gb-fusion --preflight-only
python main.py run mbhb-fusion --preflight-only
```

Rules are classified as:

- `required`: execution is blocked when missing
- `optional`: reported only

Global audit:

```bash
python main.py doctor
python main.py doctor --target gb-fusion
python main.py doctor --fix
python main.py doctor --explain gb-fusion
```

`doctor --fix` only creates missing safe directories. It does not synthesize missing CSV or HDF5 inputs.
`doctor --explain <target>` prints the classified prerequisites and the script-level justification.
It also accepts workflow aliases such as `production-gb-fusion`.

Detailed workflow-to-prerequisite mapping is documented in `WORKFLOW_PREREQUISITES.md`.

## Directory contract

The workflow assumes the following directories under `workdir`:

- `DATA_error_from_posterior`
- `Figures`
- `Figures/Vizualisation`
- `Figures/MBHB`

## Legacy compatibility

Legacy module execution is still available:

```bash
python -m GalacticBinaries
python -m MassiveBinariesBlackHoles
```

These routes now delegate to the same documented workflow.
