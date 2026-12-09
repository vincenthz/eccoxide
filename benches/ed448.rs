//! Divan micro-benchmarks for Ed448 signatures (RFC 8032), the plain
//! verification against the precomputed one (`PrecomputedPublicKey`).
//!
//! Run with:
//!
//! ```text
//! cargo bench --bench ed448 --features ed448
//! ```

fn main() {
    divan::main();
}

#[cfg(feature = "ed448")]
const SEED: [u8; 57] = [
    0x6c, 0x82, 0xa5, 0x62, 0xcb, 0x80, 0x8d, 0x10, 0xd6, 0x32, 0xbe, 0x89, 0xc8, 0x51, 0x3e, 0xbf,
    0x6c, 0x92, 0x9f, 0x34, 0xdd, 0xfa, 0x8c, 0x9f, 0x63, 0xc9, 0x96, 0x0e, 0xf6, 0xe3, 0x48, 0xa3,
    0x52, 0x8c, 0x8a, 0x3f, 0xcc, 0x2f, 0x04, 0x4e, 0x39, 0xa3, 0xfc, 0x5b, 0x94, 0x49, 0x2f, 0x8f,
    0x03, 0x2e, 0x75, 0x49, 0xa2, 0x00, 0x98, 0xf9, 0x5b,
];

#[cfg(feature = "ed448")]
const MESSAGE: &[u8] = b"the quick brown fox jumps over the lazy dog";

/// Key generation: SHAKE256 of the seed plus one fixed-base scalar mult.
#[cfg(feature = "ed448")]
#[divan::bench]
fn keygen(bencher: divan::Bencher) {
    use eccoxide::protocol::ed448::Keypair;
    bencher.bench(|| Keypair::from_seed(divan::black_box(SEED)));
}

/// Signing a message from a keypair (cached public key and expanded secret).
#[cfg(feature = "ed448")]
#[divan::bench]
fn sign(bencher: divan::Bencher) {
    use eccoxide::protocol::ed448::Keypair;
    let kp = Keypair::from_seed(SEED);
    bencher.bench(|| divan::black_box(&kp).sign(divan::black_box(MESSAGE)));
}

/// Verifying a signature.
#[cfg(feature = "ed448")]
#[divan::bench]
fn verify(bencher: divan::Bencher) {
    use eccoxide::protocol::ed448::Keypair;
    let kp = Keypair::from_seed(SEED);
    let pk = kp.public().clone();
    let sig = kp.sign(MESSAGE);
    bencher
        .bench(|| divan::black_box(&pk).verify(divan::black_box(MESSAGE), divan::black_box(&sig)));
}

/// Verifying with the per-key precomputation already done, which is what
/// verifying many signatures under one key amortises down to.
#[cfg(feature = "ed448")]
#[divan::bench]
fn verify_precomputed(bencher: divan::Bencher) {
    use eccoxide::protocol::ed448::Keypair;
    let kp = Keypair::from_seed(SEED);
    let pk = kp.public().precompute().expect("a key we just derived");
    let sig = kp.sign(MESSAGE);
    bencher
        .bench(|| divan::black_box(&pk).verify(divan::black_box(MESSAGE), divan::black_box(&sig)));
}

/// Building the precomputation: one point decompression and one table of 32
/// odd multiples normalised with a single field inversion.
#[cfg(feature = "ed448")]
#[divan::bench]
fn precompute(bencher: divan::Bencher) {
    use eccoxide::protocol::ed448::Keypair;
    let pk = Keypair::from_seed(SEED).public().clone();
    bencher.bench(|| divan::black_box(&pk).precompute().unwrap());
}
