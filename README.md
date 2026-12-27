# transfer-entropy-est

**Transfer entropy with surrogate significance and sparsity refusal.** Zero dependencies, MIT, edition 2021.

Schreiber transfer entropy TE(X→Y) = I(Y_t; X_{t−1} | Y_{t−1}) in bits for discrete series — plus the two honesty mechanisms the estimator needs: shuffle-surrogate significance (the claim is the comparison, not the raw biased plug-in value) and sparsity refusal when expected joint-cell counts < 5, where plug-in bias swamps signal.

## Why this exists (documented absence)

ESTATE-BEGINNINGS runner-up (2026-12-27): the `transfer-entropy` sketch repo exists unpublished; this is the finished estimator under a fresh name (`transfer-entropy-est` 404 crates.io + GitHub 2026-12-27; sketch left untouched). Entropy cluster's negative space was the estimator question — bias at small n.

## Use

```rust
use transfer_entropy_est::transfer_entropy;
let est = transfer_entropy(&x, &y, 2, 199, 1).unwrap(); // None = too sparse
println!("{} bits, surrogate mean {}, p {}", est.bits, est.surrogate_mean, est.p_value);
```

Full API in the crate docs (`cargo doc`); runnable proving ground in
`examples/proving.rs`.

## Near-miss routing — when this is the wrong crate

- Want entropy of a distribution? Sibling `entropy-estimators` (bias-corrected, refusal included).
- Want Granger causality (linear)? Different question; TE is model-free but hungrier for data.
- Want continuous TE (KSG)? Not here: discrete plug-in + surrogates, stated.

## What it goes with

`entropy-estimators`, `sindy-core` (equation discovery dual), `sensitivity-uq`, `anytime-valid` (sequential honesty family).

## Honest limitations

Lag 1 only; alphabet must be small (refusal enforces it); plug-in bias is measured via surrogates, not corrected away. Surrogate p-values assume exchangeability under shuffling — autocorrelated sources need block surrogates, not implemented, stated.

## Proving ground (measured, not claimed)

Y = X lagged through a 10%-flip channel, n=8000: TE X→Y = 0.5232 bits (analytic 0.5310), surrogate mean 0.00019, p=0.005; reverse 0.0004 bits, p=0.085. Self-TE of a Markov chain ≈ 0 pinned. Identical Thor/ProArt.

Reproduce: `cargo run --release --example proving`. Numbers above are
from that command on Thor (aarch64) and ProArt (x86_64), 2026-12-27;
checksums identical across architectures where printed.

## Help improve it

The limitations list is the roadmap, in order. Issues/PRs welcome —
especially a failing case for the contract in `CONTRACT.md`: a
counterexample is worth more than a feature. If you build on this,
the synergy notes in SuperInstance/synergy-brainstorming record how
it composes with the certificates-and-honesty family.

## License

MIT. Not yet on crates.io at first push; the publish sequencer owns
registry publication and the manifest version will match the
registry when it lands.
