//! Divan micro-benchmarks for curve448 ("Goldilocks").
//!
//! Covers the base field F(p), p = 2^448 - 2^224 - 1, the scalar field F(q),
//! the edwards448 group and the x-only Montgomery ladder (X448).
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

    // --- scalar field F(q) ------------------------------------------------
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

    // --- edwards448 group ---------------------------------------------------
    mod edwards {
        use super::*;
        use divan::{Bencher, black_box};
        use eccoxide::curve::field::Sign;

        fn sc(seed: u8) -> Scalar {
            Scalar::init_from_bytes_mod_order_le(&core::array::from_fn::<u8, 114, _>(|i| {
                (i as u8).wrapping_mul(seed).wrapping_add(3)
            }))
        }

        fn point() -> Point {
            Point::GENERATOR.scale(&sc(11))
        }

        #[divan::bench]
        fn add(bencher: Bencher) {
            let (p, q) = (point(), Point::GENERATOR);
            bencher.bench(|| black_box(&p) + black_box(&q));
        }

        #[divan::bench]
        fn double(bencher: Bencher) {
            let p = point();
            bencher.bench(|| black_box(&p).double());
        }

        #[divan::bench]
        fn scale(bencher: Bencher) {
            let (p, k) = (point(), sc(7));
            bencher.bench(|| black_box(&p).scale(black_box(&k)));
        }

        #[divan::bench]
        fn scale_vartime(bencher: Bencher) {
            let (p, k) = (point(), sc(7));
            bencher.bench(|| black_box(&p).scale_vartime(black_box(&k)));
        }

        #[divan::bench]
        fn mul_base(bencher: Bencher) {
            let k = sc(7);
            bencher.bench(|| Point::mul_base(black_box(&k)));
        }

        #[divan::bench]
        fn double_scalar_mul_base_vartime(bencher: Bencher) {
            // the Ed448 verification equation
            let (p, s, k) = (point(), sc(7), sc(13));
            bencher.bench(|| {
                Point::double_scalar_mul_base_vartime(black_box(&s), black_box(&k), black_box(&p))
            });
        }

        #[divan::bench]
        fn compress(bencher: Bencher) {
            let p = point();
            bencher.bench(|| black_box(&p).compress());
        }

        #[divan::bench]
        fn decompress(bencher: Bencher) {
            let (y, sign): (FieldElement, Sign) = point().compress();
            bencher.bench(|| Point::decompress(black_box(&y), black_box(sign)));
        }

        #[divan::bench]
        fn is_torsion_free(bencher: Bencher) {
            let p = point();
            bencher.bench(|| black_box(&p).is_torsion_free());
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
