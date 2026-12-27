//! Transfer entropy (Schreiber 2000) for discrete time series, with
//! the two honesty mechanisms the estimator needs and rarely gets:
//! **shuffle-surrogate significance** (is the number distinguishable
//! from a time-shuffled source?) and **sparsity refusal** (when the
//! joint histogram is too thin, the plug-in estimator's bias swamps
//! the signal, so the crate says so instead of printing a number).
//!
//! `TE(X→Y) = I(Y_t ; X_{t-1} | Y_{t-1})` in bits, plug-in with
//! Miller–Madow-style bias note: the raw plug-in value is returned
//! alongside the surrogate distribution; the *claim* is the
//! comparison, never the raw value alone.
//!
//! ```
//! use transfer_entropy_est::{transfer_entropy, Rng};
//! // Y copies X with a lag: TE(X->Y) should be large, TE(Y->X) ~ 0.
//! let mut rng = Rng(7);
//! let x: Vec<u8> = (0..4000).map(|_| (rng.next_u64() & 1) as u8).collect();
//! let y: Vec<u8> = std::iter::once(0).chain(x[..3999].iter().copied()).collect();
//! let fwd = transfer_entropy(&x, &y, 2, 99, 1).unwrap();
//! assert!(fwd.bits > 0.9 && fwd.p_value < 0.05);
//! ```

use std::collections::HashMap;

pub struct Rng(pub u64);
impl Rng {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
}

#[derive(Clone, Debug)]
pub struct TeEstimate {
    /// Plug-in TE in bits (biased upward at small n — see surrogates).
    pub bits: f64,
    /// Mean TE under time-shuffled source (the bias floor).
    pub surrogate_mean: f64,
    /// Fraction of surrogates >= observed (add-one smoothed).
    pub p_value: f64,
    /// Samples used.
    pub n: usize,
}

/// Raw plug-in TE(X→Y), lag 1, alphabet size `k`. No refusal here;
/// [`transfer_entropy`] is the honest front door.
pub fn te_plugin(x: &[u8], y: &[u8], k: usize) -> f64 {
    let n = x.len().min(y.len());
    if n < 2 {
        return 0.0;
    }
    // counts[(y_t, y_{t-1}, x_{t-1})], marginals derived by summing.
    let mut joint: HashMap<(u8, u8, u8), u64> = HashMap::new();
    for t in 1..n {
        *joint.entry((y[t], y[t - 1], x[t - 1])).or_insert(0) += 1;
    }
    let total = (n - 1) as f64;
    let mut c_yy = vec![vec![0u64; k]; k]; // (y_t, y_{t-1})
    let mut c_yx = vec![vec![0u64; k]; k]; // (y_{t-1}, x_{t-1})
    let mut c_y = vec![0u64; k]; // y_{t-1}
    for (&(yt, yp, xp), &c) in &joint {
        c_yy[yt as usize][yp as usize] += c;
        c_yx[yp as usize][xp as usize] += c;
        c_y[yp as usize] += c;
    }
    let mut te = 0.0;
    for (&(yt, yp, xp), &c) in &joint {
        let p = c as f64 / total;
        let ratio = (c as f64 * c_y[yp as usize] as f64)
            / (c_yy[yt as usize][yp as usize] as f64 * c_yx[yp as usize][xp as usize] as f64);
        te += p * ratio.log2();
    }
    te.max(0.0)
}

/// Honest TE: refuses (`None`) when the expected count per joint cell
/// is below 5 — the regime where plug-in bias dominates — or on
/// malformed input. Otherwise returns the estimate with
/// `surrogates` shuffle surrogates of the source series.
pub fn transfer_entropy(
    x: &[u8],
    y: &[u8],
    k: usize,
    surrogates: usize,
    seed: u64,
) -> Option<TeEstimate> {
    let n = x.len().min(y.len());
    if k < 2 || n < 50 || x.iter().chain(y.iter()).any(|&v| (v as usize) >= k) {
        return None;
    }
    let cells = (k * k * k) as f64;
    if ((n - 1) as f64) / cells < 5.0 {
        return None; // sparsity refusal
    }
    let bits = te_plugin(x, y, k);
    let mut rng = Rng(seed);
    let mut shuffled: Vec<u8> = x[..n].to_vec();
    let mut ge = 0usize;
    let mut sum = 0.0;
    for _ in 0..surrogates {
        // Fisher–Yates with the seeded stream
        for i in (1..n).rev() {
            let j = (rng.next_u64() % (i as u64 + 1)) as usize;
            shuffled.swap(i, j);
        }
        let s = te_plugin(&shuffled, y, k);
        sum += s;
        if s >= bits {
            ge += 1;
        }
    }
    Some(TeEstimate {
        bits,
        surrogate_mean: if surrogates > 0 {
            sum / surrogates as f64
        } else {
            0.0
        },
        p_value: (ge + 1) as f64 / (surrogates + 1) as f64,
        n: n - 1,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bits_series(n: usize, seed: u64) -> Vec<u8> {
        let mut rng = Rng(seed);
        (0..n).map(|_| (rng.next_u64() & 1) as u8).collect()
    }

    #[test]
    fn lagged_copy_direction_detected() {
        let x = bits_series(4000, 7);
        let y: Vec<u8> = std::iter::once(0)
            .chain(x[..3999].iter().copied())
            .collect();
        let fwd = transfer_entropy(&x, &y, 2, 99, 1).unwrap();
        let rev = transfer_entropy(&y, &x, 2, 99, 1).unwrap();
        assert!(fwd.bits > 0.9, "fwd {}", fwd.bits);
        assert!(fwd.p_value < 0.05);
        assert!(rev.bits < 0.01, "rev {}", rev.bits);
        assert!(rev.p_value > 0.2, "rev p {}", rev.p_value);
    }

    #[test]
    fn independent_series_not_significant() {
        let x = bits_series(4000, 11);
        let y = bits_series(4000, 12);
        let est = transfer_entropy(&x, &y, 2, 99, 2).unwrap();
        assert!(est.bits < 0.01, "bits {}", est.bits);
        assert!(est.p_value > 0.05, "p {}", est.p_value);
    }

    #[test]
    fn sparsity_refusal() {
        // k=8 -> 512 cells; n=1000 -> <2/cell: refuse.
        let mut rng = Rng(3);
        let x: Vec<u8> = (0..1000).map(|_| (rng.next_u64() % 8) as u8).collect();
        let y = x.clone();
        assert!(transfer_entropy(&x, &y, 8, 9, 1).is_none());
        // Same data, honest k=2 after binarising would pass; raw
        // values >= k refuse too.
        assert!(transfer_entropy(&x, &y, 2, 9, 1).is_none());
    }

    #[test]
    fn self_te_of_markov_chain_is_zero() {
        // Y depends only on its own past: TE(Y->Y) conditions on
        // Y_{t-1}, so it must vanish — a real identity, pinned.
        let mut rng = Rng(5);
        let mut y = vec![0u8; 8000];
        for t in 1..8000 {
            y[t] = if rng.next_u64() % 10 < 9 {
                y[t - 1]
            } else {
                1 - y[t - 1]
            };
        }
        let est = transfer_entropy(&y, &y, 2, 19, 4).unwrap();
        assert!(est.bits < 0.005, "self TE {}", est.bits);
    }
}
