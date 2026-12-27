# Proving ground — transfer-entropy-est

Y = X lagged through a 10%-flip channel, n=8000: TE X→Y = 0.5232 bits (analytic 0.5310), surrogate mean 0.00019, p=0.005; reverse 0.0004 bits, p=0.085. Self-TE of a Markov chain ≈ 0 pinned. Identical Thor/ProArt.

Method: `cargo run --release --example proving` on Thor
(aarch64, cargo 1.100) and ProArt (x86_64), 2026-12-27, plus
`cargo test` (unit + doctest), `cargo clippy --all-targets --
-D warnings`, `cargo fmt --check`. Deterministic seeds throughout;
no wall-clock or network input, so numbers reproduce exactly.
