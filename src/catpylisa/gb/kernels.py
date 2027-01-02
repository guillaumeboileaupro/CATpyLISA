"""Catalogue matching kernels: candidate search, waveform reuse and overlap (CAT-23).

They give the same bits as the loops they replace. See
docs/release/cat-23-kernels.md for the measurements.
"""

from __future__ import annotations

from collections import OrderedDict

import numpy as np

WAVEFORM_CACHE_BYTES = 512 * 1024**2


def bounds(catalogue, params, half_width):
    """Lower and upper bounds of the intervals, one row per source.

    ``half_width(name)`` gives the half width of a parameter: a column or a
    number. Each column keeps its type for the sums, as in a loop over rows.
    """
    lower, upper = [np.empty((len(catalogue), len(params))) for _ in range(2)]
    if len(catalogue):
        for j, name in enumerate(params):
            centre, width = catalogue[name].to_numpy(), half_width(name)
            width = width.to_numpy() if hasattr(width, "to_numpy") else width
            lower[:, j], upper[:, j] = centre - width, centre + width
    return lower, upper


def candidates(bounds_1, bounds_2, keep_1=None, keep_2=None):
    """For each source of catalogue 1, the sources of catalogue 2 whose intervals all meet.

    Intervals are closed and a NaN bound never matches. ``keep_1`` and
    ``keep_2`` are optional masks. Returns a list of increasing index arrays.
    """
    (low_1, high_1), (low_2, high_2) = bounds_1, bounds_2
    n_1, n_params = low_1.shape
    usable = np.ones(len(low_2), dtype=bool) if keep_2 is None else np.asarray(keep_2, dtype=bool).copy()
    if n_params:
        usable &= ~(np.isnan(low_2[:, 0]) | np.isnan(high_2[:, 0]))
    order = np.flatnonzero(usable)
    if n_params == 0:
        return [order if keep_1 is None or keep_1[i] else order[:0] for i in range(n_1)]
    # Sorted by the lower bound of the first parameter. The running maximum of
    # the upper bounds is sorted too, so both ends of the range to examine
    # come from a binary search.
    order = order[np.argsort(low_2[order, 0], kind="stable")]
    low_2, high_2 = low_2[order].T, high_2[order].T
    start = np.searchsorted(np.maximum.accumulate(high_2[0]), low_1[:, 0], side="left")
    stop = np.searchsorted(low_2[0], high_1[:, 0], side="right")
    found = []
    for i in range(n_1):
        if (keep_1 is not None and not keep_1[i]) or np.isnan(low_1[i, 0]) or np.isnan(high_1[i, 0]):
            found.append(order[:0])
            continue
        k = np.arange(start[i], stop[i])
        for p in range(n_params):
            if not len(k):
                break
            k = k[(high_1[i, p] >= low_2[p][k]) & (high_2[p][k] >= low_1[i, p])]
        found.append(np.sort(order[k]))
    return found


def overlap(signal_1, signal_2, noise):
    """Normalised overlap of two signals ``(A, E, kmin)``, with one noise value."""
    (a1, e1, kmin1), (a2, e2, kmin2) = signal_1, signal_2
    size1, size2 = len(a1), len(a2)
    bd, bm = (0, kmin1 - kmin2) if kmin2 < kmin1 else (kmin2 - kmin1, 0)
    ed = size1 if size1 - bd < size2 - bm else size2 - bm + bd
    em = bm + (ed - bd)
    if not (ed > bd and em > bm):
        return 0
    n1 = np.sum((np.abs(a1) ** 2 + np.abs(e1) ** 2) / noise)
    n2 = np.sum((np.abs(a2) ** 2 + np.abs(e2) ** 2) / noise)
    aa = a1[bd:ed] * np.conj(a2[bm:em])  # reduced to common freq
    ee = e1[bd:ed] * np.conj(e2[bm:em])
    return np.abs(np.sum(np.real(aa) + np.real(ee)) / noise) / np.sqrt(n1 * n2)


def has_raw_waveforms(generator):
    """True for the LDC ``FastGB`` class, which can return plain arrays."""
    return hasattr(generator, "_get_fd_tdixyz_p")


def raw_waveform(generator, source, oversample):
    """Channels A and E of a source and their first bin, without ``xarray``."""
    (x, y, z), kmin = generator.get_fd_tdixyz(template=source, oversample=oversample, xarray=False)
    return (z - x) / np.sqrt(2.0), (x - 2.0 * y + z) / np.sqrt(6.0), kmin


class WaveformCache:
    """Waveforms of a catalogue, computed once while they fit in ``max_bytes``."""

    def __init__(self, compute, max_bytes=WAVEFORM_CACHE_BYTES):
        self._compute, self._max_bytes = compute, max_bytes
        self._stored, self._bytes = OrderedDict(), 0
        self.computed = 0

    def __getitem__(self, index):
        if index in self._stored:
            self._stored.move_to_end(index)
            return self._stored[index]
        signal = self._compute(index)
        self.computed += 1
        self._stored[index] = signal
        self._bytes += signal[0].nbytes + signal[1].nbytes
        while self._bytes > self._max_bytes and len(self._stored) > 1:
            _, old = self._stored.popitem(last=False)
            self._bytes -= old[0].nbytes + old[1].nbytes
        return signal
