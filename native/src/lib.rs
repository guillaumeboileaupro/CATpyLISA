// SPDX-License-Identifier: GPL-3.0-only
//! Normalised overlaps of many pairs of galactic binary signals.
//!
//! The Python function `catpylisa.gb.kernels.overlap` is the reference. Each
//! pair is computed by one thread in a fixed order, so the result does not
//! depend on the number of threads.

#![forbid(unsafe_code)]

use std::fmt;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

/// Pairs taken by a thread at a time.
const CHUNK: usize = 512;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum KernelError {
    Layout(&'static str),
    PairOutOfRange,
    NoThread,
}

impl fmt::Display for KernelError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Layout(what) => write!(f, "invalid signals: {what}"),
            Self::PairOutOfRange => write!(f, "a pair names a signal that does not exist"),
            Self::NoThread => write!(f, "the number of threads must be at least 1"),
        }
    }
}

impl std::error::Error for KernelError {}

/// Signals of one catalogue, each with the channels A and E on the same bins.
///
/// `a` and `e` hold the complex values of all signals one after the other, as
/// real and imaginary parts. Signal `i` has the bins `offsets[i]..offsets[i + 1]`
/// and its first bin has the index `first_bin[i]` on the common frequency grid.
pub struct Signals {
    a: Vec<f64>,
    e: Vec<f64>,
    offsets: Vec<usize>,
    first_bin: Vec<i64>,
    power: Vec<f64>,
}

impl Signals {
    pub fn new(
        a: Vec<f64>,
        e: Vec<f64>,
        offsets: Vec<usize>,
        first_bin: Vec<i64>,
    ) -> Result<Self, KernelError> {
        if a.len() != e.len() || a.len() % 2 != 0 {
            return Err(KernelError::Layout(
                "A and E need the same number of complex values",
            ));
        }
        if offsets.len() != first_bin.len() + 1
            || offsets[0] != 0
            || offsets[offsets.len() - 1] != a.len() / 2
            || offsets.windows(2).any(|w| w[0] > w[1])
        {
            return Err(KernelError::Layout("offsets do not describe the values"));
        }
        let power = offsets
            .windows(2)
            .map(|w| {
                let r = 2 * w[0]..2 * w[1];
                dot(&a[r.clone()], &a[r.clone()]) + dot(&e[r.clone()], &e[r])
            })
            .collect();
        Ok(Self {
            a,
            e,
            offsets,
            first_bin,
            power,
        })
    }

    pub fn len(&self) -> usize {
        self.first_bin.len()
    }

    pub fn is_empty(&self) -> bool {
        self.first_bin.is_empty()
    }
}

/// Sum of products in eight lanes, which the compiler can vectorise.
fn dot(x: &[f64], y: &[f64]) -> f64 {
    let mut lanes = [0.0; 8];
    let (x8, y8) = (x.chunks_exact(8), y.chunks_exact(8));
    let tail: f64 = x8
        .remainder()
        .iter()
        .zip(y8.remainder())
        .map(|(a, b)| a * b)
        .sum();
    for (a, b) in x8.zip(y8) {
        for k in 0..8 {
            lanes[k] += a[k] * b[k];
        }
    }
    lanes.iter().sum::<f64>() + tail
}

/// |<1|2>| / sqrt(<1|1> <2|2>), and 0 without a common bin.
///
/// The product runs over the common bins and the norms over each full signal.
/// One noise value for all bins cancels, so it is not needed.
fn overlap(one: &Signals, i: usize, two: &Signals, j: usize) -> f64 {
    let (start_1, start_2) = (one.offsets[i], two.offsets[j]);
    let size_1 = (one.offsets[i + 1] - start_1) as i128;
    let size_2 = (two.offsets[j + 1] - start_2) as i128;
    let shift = i128::from(two.first_bin[j]) - i128::from(one.first_bin[i]);
    let begin = shift.max(0);
    let end = size_1.min(size_2 + shift);
    if end <= begin {
        return 0.0;
    }
    // Both bounds lie inside the signals, so the conversions are exact.
    let bins = (end - begin) as usize;
    let p = 2 * (start_1 + begin as usize);
    let q = 2 * (start_2 + (begin - shift) as usize);
    let (r1, r2) = (p..p + 2 * bins, q..q + 2 * bins);
    let product = dot(&one.a[r1.clone()], &two.a[r2.clone()]) + dot(&one.e[r1], &two.e[r2]);
    product.abs() / (one.power[i] * two.power[j]).sqrt()
}

/// Overlap of each pair `(index in one, index in two)`.
pub fn overlaps(
    one: &Signals,
    two: &Signals,
    pairs: &[(usize, usize)],
    threads: usize,
) -> Result<Vec<f64>, KernelError> {
    if threads == 0 {
        return Err(KernelError::NoThread);
    }
    if pairs.iter().any(|&(i, j)| i >= one.len() || j >= two.len()) {
        return Err(KernelError::PairOutOfRange);
    }
    let chunks: Vec<&[(usize, usize)]> = pairs.chunks(CHUNK).collect();
    let compute = |chunk: &[(usize, usize)]| -> Vec<f64> {
        chunk
            .iter()
            .map(|&(i, j)| overlap(one, i, two, j))
            .collect()
    };
    let workers = threads.min(chunks.len());
    if workers <= 1 {
        return Ok(chunks.into_iter().flat_map(compute).collect());
    }
    let next = AtomicUsize::new(0);
    let mut parts: Vec<(usize, Vec<f64>)> = thread::scope(|scope| {
        let handles: Vec<_> = (0..workers)
            .map(|_| {
                scope.spawn(|| {
                    let mut done = Vec::new();
                    loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        match chunks.get(k) {
                            Some(chunk) => done.push((k, compute(chunk))),
                            None => return done,
                        }
                    }
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().expect("a kernel thread panicked"))
            .collect()
    });
    parts.sort_unstable_by_key(|part| part.0);
    Ok(parts.into_iter().flat_map(|part| part.1).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One signal per entry: first bin and values of A (real, imaginary); E is 2 A.
    fn signals(list: &[(i64, &[f64])]) -> Signals {
        let a: Vec<f64> = list.iter().flat_map(|s| s.1.iter().copied()).collect();
        let e = a.iter().map(|v| 2.0 * v).collect();
        let mut offsets = vec![0];
        for s in list {
            offsets.push(offsets[offsets.len() - 1] + s.1.len() / 2);
        }
        Signals::new(a, e, offsets, list.iter().map(|s| s.0).collect()).unwrap()
    }

    #[test]
    fn known_overlaps() {
        let one = signals(&[(10, &[1.0, 0.0, 0.0, 1.0])]);
        let two = signals(&[
            (10, &[-3.0, 0.0, 0.0, -3.0]),                  // same up to the sign
            (10, &[0.0, 1.0, -1.0, 0.0]),                   // phase shift of 90 degrees
            (11, &[0.0, 1.0, 5.0, 5.0]),                    // one common bin
            (9, &[7.0, 7.0, 1.0, 0.0]),                     // one common bin, on the other side
            (12, &[1.0, 1.0]),                              // just after
            (9, &[1.0, 1.0]),                               // just before
            (i64::MIN, &[1.0, 1.0]),                        // far away, without overflow
            (9, &[0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0]), // contains the first one
        ]);
        let pairs: Vec<_> = (0..two.len()).map(|j| (0, j)).collect();
        let found = overlaps(&one, &two, &pairs, 1).unwrap();
        let expected = [
            1.0,
            0.0,
            1.0 / (2.0 * 51.0_f64).sqrt(),
            1.0 / (2.0 * 99.0_f64).sqrt(),
            0.0,
            0.0,
            0.0,
            1.0,
        ];
        for (f, e) in found.iter().zip(expected) {
            assert!((f - e).abs() < 1e-15, "{f} {e}");
        }
    }

    #[test]
    fn zero_signal_gives_nan() {
        let one = signals(&[(0, &[0.0, 0.0])]);
        assert!(overlaps(&one, &one, &[(0, 0)], 1).unwrap()[0].is_nan());
    }

    #[test]
    fn threads_do_not_change_any_bit() {
        let values: Vec<Vec<f64>> = (0..40)
            .map(|i| {
                (0..2 * (20 + i))
                    .map(|k| ((i * 31 + k * 17) as f64).sin())
                    .collect()
            })
            .collect();
        let list: Vec<(i64, &[f64])> = values
            .iter()
            .enumerate()
            .map(|(i, v)| (i as i64, v.as_slice()))
            .collect();
        let s = signals(&list);
        let pairs: Vec<_> = (0..40 * 40 * 3).map(|k| (k / 40 % 40, k % 40)).collect();
        let bits = |t| -> Vec<u64> {
            overlaps(&s, &s, &pairs, t)
                .unwrap()
                .iter()
                .map(|v| v.to_bits())
                .collect()
        };
        let serial = bits(1);
        assert_eq!(serial.len(), pairs.len());
        for threads in [2, 3, 8, 64] {
            assert_eq!(bits(threads), serial);
        }
    }

    #[test]
    fn invalid_input_is_refused() {
        let bad = |a: usize, e: usize, offsets: &[usize], bins: usize| {
            Signals::new(vec![1.0; a], vec![1.0; e], offsets.to_vec(), vec![0; bins]).is_err()
        };
        assert!(bad(2, 4, &[0, 1], 1));
        assert!(bad(3, 3, &[0, 1], 1));
        assert!(bad(4, 4, &[0, 1], 1));
        assert!(bad(4, 4, &[1, 2], 1));
        assert!(bad(4, 4, &[0, 2], 2));
        assert!(bad(4, 4, &[0, 3, 2], 2));
        assert!(bad(0, 0, &[], 0));
        let s = signals(&[(0, &[1.0, 0.0])]);
        assert_eq!(
            overlaps(&s, &s, &[(0, 1)], 1),
            Err(KernelError::PairOutOfRange)
        );
        assert_eq!(overlaps(&s, &s, &[(0, 0)], 0), Err(KernelError::NoThread));
        assert_eq!(overlaps(&s, &s, &[], 4), Ok(vec![]));
    }
}
