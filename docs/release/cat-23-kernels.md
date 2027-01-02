# CAT-23: matching kernels

Status: the matching kernels are done in Python, with an optional Rust kernel for the overlaps. See [what remains](#what-remains).

## What took the time

Measured on synthetic catalogues with FastGB waveforms over one year, on one core of a 12-thread laptop processor.

| Work | Before | Cause |
| --- | --- | --- |
| Choice of the candidates | every pair of sources, in a Python loop | cost grows with the product of the catalogue sizes |
| One overlap | about 6 ms, of which 0.05 ms for the sums | `xarray` objects, and a new waveform for each pair |
| Waveform | 1.7 to 2.5 ms, of which about 0.8 ms in FastGB | `xarray` objects |

The worst case is a matching on frequency alone (`compare_catalogs_overlap_Only`, `make_match`): a submitted waveform was computed again for each neighbour.

## What changed

- `gb/kernels.py` sorts the intervals of the first parameter and examines only those that can meet.
- Each waveform of the second catalogue is computed once and kept, within 512 MiB.
- Matching and fusion read plain arrays from FastGB.

This covers the four `compare_catalogs_overlap*` methods of `FusionProcessor`, `GBEval.make_match` and `GBEval.compute_overlap`.

## Results

`sparse` compares all parameters within 3 standard deviations. `crowded` compares the frequency alone, with 3 sources per microhertz (30 000 sources over 10 mHz).

| Catalogues | Before | After | Ratio |
| --- | --- | --- | --- |
| sparse, 2 × 1000 | 11.2 s | 2.7 s | 4 |
| sparse, 2 × 2000 | 23.7 s | 5.2 s | 5 |
| crowded, 2 × 200 | 119 s | 1.1 s | 110 |
| crowded, 2 × 400 | 261 s | 2.0 s | 130 |
| sparse, 2 × 10 000 | not run | 34 s | |
| crowded, 2 × 5000 | not run | 44 s | |

In the four cases that were run with both versions, the files written are byte-identical. To measure again:

```bash
PYTHONPATH=src python tools/benchmark_matching.py --sparse 1000 --crowded 200
```

## Native kernel

[native/](../../native/README.md) contains a Rust version of the overlaps, off by default. `CATPYLISA_KERNELS=rust` selects it. The search of candidates stays in Python: it takes 0.4 s for 2 × 10 000 sources.

Overlaps alone, 3 million pairs of 256 bins, on the same processor (6 cores, 12 threads):

| Kernel | Time per pair |
| --- | --- |
| Python | 37 µs |
| Rust, 1 thread | 0.89 µs |
| Rust, 2 threads | 0.53 µs |
| Rust, 4 threads | 0.29 µs |
| Rust, 8 threads | 0.18 µs |

Complete matching, waveforms included:

| Catalogues | Python | Rust |
| --- | --- | --- |
| crowded, 2 × 5000 (602 000 pairs) | 33 s | 20 s |
| sparse, 2 × 2000 | 7.3 s | 7.5 s |

These times were measured in another session than those above, and vary by about 40 % with the load of the machine. In the complete matching, the Rust time does not change with the number of threads (19 to 21 s from 1 to 12 threads), because FastGB takes almost all of it.

## Checks

`tests/test_matching_kernels.py` compares the candidates with a loop over all pairs, including touching intervals, NaN and infinite errors. It also compares the files of the four fusion methods and the result of `make_match` with the calculation pair by pair: they are identical. The scientific baselines pass without being regenerated.

With the Rust kernel, the same fusion files are equal to a relative 1e-12, and the overlaps do not depend on the number of threads. The scientific baselines pass with it too.

## Differences to know

- A source without any candidate no longer has its waveform computed, so an invalid unmatched source no longer stops the run.
- The progress bar follows the frequency, not the order of the catalogue. The order of the results is unchanged.
- To change the overlap, override `GBEval.overlap_signals`. Matching and fusion no longer call `compute_overlap` for each pair.

## Not covered

- `VFastGB` keeps the earlier path and its recorded defect (`vfastgb_overlap_typeerror`).
- `Fusion_VGB` and the black hole catalogues keep their loops: they compare tens of sources.
- Residuals: almost all the time is in the waveforms, and the sum itself is already done by NumPy.
- No real catalogue was used. The LDC and team files are not available here.

## What remains

- **Waveforms:** they are now the limit. Running FastGB in several processes, or a validated native waveform, would be the next gain. Neither is done.
- **C++ or GPU:** not justified, since the overlaps are no longer the limit.
- **Real-data baselines:** they need the LDC and team files.
- **Distributed jobs with GW-Compute:** not done.
