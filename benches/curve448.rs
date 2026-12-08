//! Divan micro-benchmarks for curve448 ("Goldilocks").
//!
//! Covers the base field F(p), p = 2^448 - 2^224 - 1, the scalar field F(ℓ),
//! and the x-only Montgomery ladder (X448). There is no Edwards group yet.
//!
//! Run with:
//!
//! ```text
//! cargo bench --bench curve448 --features curve448
//! cargo bench --bench curve448 --features curve448 -- field::mul
//! ```

fn main() {
    divan::main();
}

#[cfg(feature = "curve448")]
mod curve448 {
    use eccoxide::curve::curve448::*;

    // --- sample values ----------------------------------------------------

    /// A non-trivial, full-width field element.
    fn fe_a() -> FieldElement {
        let mut x = FieldElement::from_u64(0x0123_4567_89ab_cdef);
        for _ in 0..6 {
            x = x.square();
        }
        x
    }

    /// A second, distinct full-width field element.
    fn fe_b() -> FieldElement {
        let mut x = FieldElement::from_u64(0xfedc_ba98_7654_3210);
        for _ in 0..6 {
            x = x.square();
        }
        x
    }

    // --- prime field F(p) -------------------------------------------------
    mod field {
        use super::*;
        use divan::{Bencher, black_box};

        #[divan::bench]
        fn add(bencher: Bencher) {
            let (a, b) = (fe_a(), fe_b());
            bencher.bench(|| black_box(&a) + black_box(&b));
        }

        #[divan::bench]
        fn sub(bencher: Bencher) {
            let (a, b) = (fe_a(), fe_b());
            bencher.bench(|| black_box(&a) - black_box(&b));
        }

        #[divan::bench]
        fn mul(bencher: Bencher) {
            let (a, b) = (fe_a(), fe_b());
            bencher.bench(|| black_box(&a) * black_box(&b));
        }

        #[divan::bench]
        fn square(bencher: Bencher) {
            let a = fe_a();
            bencher.bench(|| black_box(&a).square());
        }

        #[divan::bench]
        fn double(bencher: Bencher) {
            let a = fe_a();
            bencher.bench(|| black_box(&a).double());
        }

        #[divan::bench]
        fn neg(bencher: Bencher) {
            let a = fe_a();
            bencher.bench(|| -black_box(&a));
        }

        #[divan::bench]
        fn inverse(bencher: Bencher) {
            let a = fe_a();
            bencher.bench(|| black_box(&a).inverse());
        }

        #[divan::bench]
        fn sqrt(bencher: Bencher) {
            // square first so the input is guaranteed to be a residue
            let a = fe_a().square();
            bencher.bench(|| black_box(&a).sqrt());
        }

        #[divan::bench]
        fn to_bytes(bencher: Bencher) {
            let a = fe_a();
            bencher.bench(|| black_box(&a).to_bytes_le());
        }

        #[divan::bench]
        fn from_bytes(bencher: Bencher) {
            let bytes = fe_a().to_bytes_le();
            bencher.bench(|| FieldElement::from_bytes_le(black_box(&bytes)));
        }
    }

    // --- scalar field F(ℓ) ------------------------------------------------
    mod scalar {
        use super::*;
        use divan::{Bencher, black_box};

        fn sc_a() -> Scalar {
            Scalar::init_from_bytes_mod_order_le(&core::array::from_fn::<u8, 114, _>(|i| {
                (i as u8).wrapping_mul(7).wrapping_add(3)
            }))
        }

        fn sc_b() -> Scalar {
            Scalar::init_from_bytes_mod_order_le(&core::array::from_fn::<u8, 114, _>(|i| {
                (i as u8).wrapping_mul(13).wrapping_add(1)
            }))
        }

        #[divan::bench]
        fn add(bencher: Bencher) {
            let (a, b) = (sc_a(), sc_b());
            bencher.bench(|| black_box(&a) + black_box(&b));
        }

        #[divan::bench]
        fn mul(bencher: Bencher) {
            let (a, b) = (sc_a(), sc_b());
            bencher.bench(|| black_box(&a) * black_box(&b));
        }

        #[divan::bench]
        fn square(bencher: Bencher) {
            let a = sc_a();
            bencher.bench(|| black_box(&a).square());
        }

        #[divan::bench]
        fn inverse(bencher: Bencher) {
            let a = sc_a();
            bencher.bench(|| black_box(&a).inverse());
        }

        #[divan::bench]
        fn inverse_fermat(bencher: Bencher) {
            let a = sc_a();
            bencher.bench(|| black_box(&a).inverse_fermat());
        }

        #[divan::bench]
        fn from_bytes_mod_order_114(bencher: Bencher) {
            // the reduction Ed448 applies to its SHAKE256 digests
            let bytes: [u8; 114] = core::array::from_fn(|i| (i as u8).wrapping_mul(7));
            bencher.bench(|| Scalar::init_from_bytes_mod_order_le(black_box(&bytes)));
        }
    }

    // --- x-only Montgomery ladder -----------------------------------------
    mod montgomery {
        use super::*;
        use divan::{Bencher, black_box};

        // an arbitrary 56-byte (big-endian) scalar for the ladder
        fn scalar() -> [u8; 56] {
            core::array::from_fn(|i| (i as u8).wrapping_mul(7).wrapping_add(3))
        }

        #[divan::bench]
        fn scalar_mul(bencher: Bencher) {
            // the X448 ladder
            let (g, k) = (MontgomeryPoint::GENERATOR, scalar());
            bencher.bench(|| black_box(&g).scale_bytes(black_box(&k)));
        }

        #[divan::bench]
        fn u(bencher: Bencher) {
            let g = MontgomeryPoint::GENERATOR;
            bencher.bench(|| black_box(&g).u());
        }
    }
}
