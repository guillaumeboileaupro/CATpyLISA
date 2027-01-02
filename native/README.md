# Native kernel

An optional Rust version of the overlap calculation in matching and fusion. CATpyLISA works without it, and the Python kernel stays the default and the reference.

- `src/`: the crate `catpylisa-kernels`, without dependencies and without `unsafe` code.
- `python/`: the package `catpylisa_native`, which makes it available to Python with PyO3.

## Build and use

Rust 1.83 or later, Linux, from the root of the repository and in the environment of CATpyLISA:

```bash
pip install --require-hashes -r requirements/native.txt
maturin build --release --locked -m native/python/Cargo.toml -i python --out dist-native
pip install --no-deps dist-native/*.whl
export CATPYLISA_KERNELS=rust
```

| Variable | Values |
| --- | --- |
| `CATPYLISA_KERNELS` | `python` (default) or `rust`. If the package is missing, `rust` raises an error: there is no silent return to Python. |
| `CATPYLISA_THREADS` | Number of threads of the Rust kernel. By default, all processors available to the process. |

## When it helps

It helps when each source has many candidates, as in a matching on frequency alone. With about one candidate per source, the time is in the waveforms and nothing is gained. See the [measurements](../docs/release/cat-23-kernels.md).

Overlaps can differ from the Python kernel in the last digits. They do not depend on the number of threads.

## Test

```bash
cargo test --locked --manifest-path native/Cargo.toml
CATPYLISA_KERNELS=rust python -m pytest tests/test_matching_kernels.py
```
