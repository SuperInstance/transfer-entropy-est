use transfer_entropy_est::*;
fn main() {
    let mut rng = Rng(7);
    let x: Vec<u8> = (0..8000).map(|_| (rng.next_u64() & 1) as u8).collect();
    // Y = X lagged, flipped with p=0.1
    let mut rng2 = Rng(8);
    let y: Vec<u8> = std::iter::once(0)
        .chain(
            x[..7999]
                .iter()
                .map(|&b| if rng2.next_u64() % 10 == 0 { 1 - b } else { b }),
        )
        .collect();
    let fwd = transfer_entropy(&x, &y, 2, 199, 1).unwrap();
    let rev = transfer_entropy(&y, &x, 2, 199, 1).unwrap();
    println!(
        "TE X->Y bits={:.4} surrogate_mean={:.5} p={:.3}",
        fwd.bits, fwd.surrogate_mean, fwd.p_value
    );
    println!(
        "TE Y->X bits={:.4} surrogate_mean={:.5} p={:.3}",
        rev.bits, rev.surrogate_mean, rev.p_value
    );
    println!(
        "analytic TE for 10% flip channel = {:.4} bits",
        1.0 - (-0.1f64 * 0.1f64.log2() - 0.9 * 0.9f64.log2())
    );
}
