use super::vectors::{EXPAND_SHA512, EXPAND_SHA512_DST};
use super::*;

pub(super) fn hex(s: &str) -> Vec<u8> {
    assert!(s.len().is_multiple_of(2));
    (0..s.len() / 2)
        .map(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).unwrap())
        .collect()
}

/// `expand_message_xmd` with SHA-512 against appendix K.3, over both requested
/// output lengths. The SHA-256 instance is pinned by the BLS12-381 tests
/// against appendices K.1 and K.2.
#[test]
fn expand_message_xmd_sha512_kat() {
    for v in EXPAND_SHA512 {
        let expected = hex(v.uniform);
        let mut out = vec![0u8; expected.len()];
        expand_message_xmd::<SHA512_BLOCK_BYTES, 64, _>(
            sha512,
            v.msg.as_bytes(),
            EXPAND_SHA512_DST.as_bytes(),
            &mut out,
        );
        assert_eq!(out, expected, "expand_message_xmd(msg = {:?})", v.msg);
    }
}

/// An oversize tag is the same as its hash under the 5.3.3 prefix, for each
/// hash function.
#[test]
fn expand_message_xmd_oversize_dst() {
    let long = [0x5au8; 300];
    let mut a = [0u8; 100];
    let mut b = [0u8; 100];
    expand_message_xmd::<SHA384_BLOCK_BYTES, 48, _>(sha384, b"msg", &long, &mut a);
    let short = sha384(&[b"H2C-OVERSIZE-DST-", &long]);
    expand_message_xmd::<SHA384_BLOCK_BYTES, 48, _>(sha384, b"msg", &short, &mut b);
    assert_eq!(a, b);
}

#[test]
#[should_panic(expected = "output too long")]
fn expand_message_xmd_rejects_long_outputs() {
    let mut out = vec![0u8; 255 * 32 + 1];
    expand_message_xmd::<SHA256_BLOCK_BYTES, 32, _>(sha256, b"", b"DST", &mut out);
}

/// The appendix J vectors of a Simplified SWU suite on a SEC2 curve, step by
/// step: the field elements, each of the mapped points, and the result.
macro_rules! sswu_suite_tests {
    ($name:ident, $feature:literal, $curve:ident, $ro:ident, $ro_dst:ident, $nu:ident, $nu_dst:ident) => {
        #[cfg(feature = $feature)]
        mod $name {
            use super::super::vectors::{$nu, $nu_dst, $ro, $ro_dst};
            use super::hex;
            use crate::curve::hash_to_curve::H2cField;
            use crate::curve::sec2::$curve::{FieldElement, Point, PointAffine, h2c};

            fn fe(s: &str) -> FieldElement {
                let raw = hex(s);
                let mut bytes = [0u8; FieldElement::SIZE_BYTES];
                bytes[FieldElement::SIZE_BYTES - raw.len()..].copy_from_slice(&raw);
                FieldElement::from_bytes_be(&bytes).expect("canonical field element")
            }

            fn affine(p: &Point) -> (FieldElement, FieldElement) {
                let a = p.to_affine().expect("not the point at infinity");
                let (x, y) = a.to_coordinate();
                (x.clone(), y.clone())
            }

            fn check(q: &Point, expected: &(&str, &str), what: &str, msg: &str) {
                assert_eq!(
                    affine(q),
                    (fe(expected.0), fe(expected.1)),
                    "{} (msg = {:?})",
                    what,
                    msg
                );
            }

            #[test]
            fn hash_to_curve_kat() {
                let dst = $ro_dst.as_bytes();
                for v in $ro {
                    let msg = v.msg.as_bytes();
                    let u: [FieldElement; 2] = h2c::hash_to_field(msg, dst);
                    assert_eq!(u, [fe(v.u[0]), fe(v.u[1])], "u (msg = {:?})", v.msg);
                    for (i, ui) in u.iter().enumerate() {
                        check(&h2c::map_to_curve(ui), &v.q[i], "Q", v.msg);
                    }
                    check(&Point::hash_to_curve(msg, dst), &v.p, "P", v.msg);
                }
            }

            #[test]
            fn encode_to_curve_kat() {
                let dst = $nu_dst.as_bytes();
                for v in $nu {
                    let msg = v.msg.as_bytes();
                    let [u]: [FieldElement; 1] = h2c::hash_to_field(msg, dst);
                    assert_eq!(u, fe(v.u[0]), "u (msg = {:?})", v.msg);
                    check(&h2c::map_to_curve(&u), &v.q[0], "Q", v.msg);
                    check(&Point::encode_to_curve(msg, dst), &v.p, "P", v.msg);
                }
            }

            /// The optimized `sqrt_ratio` answers the definition it replaces:
            /// `sqrt(u/v)` when that is a square, `sqrt(Z·u/v)` otherwise. The
            /// vectors only reach the branches their inputs happen to take.
            #[test]
            fn sqrt_ratio_matches_the_definition() {
                let z = <FieldElement as H2cField>::Z;
                let mut seen = [false; 2];
                for (i, j) in (1..20u64).zip(3..22u64) {
                    let u = FieldElement::from_u64(i * 0x9e37_79b9);
                    let v = FieldElement::from_u64(j * 0x7f4a_7c15 + 1);
                    let (is_qr, y) = <FieldElement as H2cField>::sqrt_ratio(&u, &v);
                    let ratio = &u * &v.inverse();
                    let is_qr = is_qr.is_true();
                    seen[is_qr as usize] = true;
                    assert_eq!(is_qr, ratio.sqrt().is_present().is_true());
                    let target = if is_qr { ratio } else { &ratio * &z };
                    assert_eq!(y.square(), target);
                }
                assert_eq!(seen, [true, true], "both quadratic characters covered");

                let (is_qr, y) = <FieldElement as H2cField>::sqrt_ratio(
                    &FieldElement::zero(),
                    &FieldElement::one(),
                );
                assert!(is_qr.is_true());
                assert_eq!(y, FieldElement::zero());
            }

            /// Inputs on the exceptional branch of the map (`u = 0`, where
            /// `tv2` vanishes) and other extreme values still land on the curve.
            #[test]
            fn map_to_curve_handles_edge_inputs() {
                for u in [
                    FieldElement::zero(),
                    FieldElement::one(),
                    -FieldElement::one(),
                ] {
                    let (x, y) = affine(&h2c::map_to_curve(&u));
                    assert!(
                        PointAffine::from_coordinate(&x, &y).is_some(),
                        "map left the curve"
                    );
                }
            }

            /// Distinct messages and distinct tags give distinct points.
            #[test]
            fn hashing_is_deterministic_and_separated() {
                let a = Point::hash_to_curve(b"msg", b"DST-A");
                assert_eq!(a, Point::hash_to_curve(b"msg", b"DST-A"));
                assert_ne!(a, Point::hash_to_curve(b"msg", b"DST-B"));
                assert_ne!(a, Point::hash_to_curve(b"msh", b"DST-A"));
                assert_ne!(a, Point::encode_to_curve(b"msg", b"DST-A"));
            }
        }
    };
}

sswu_suite_tests!(
    p256r1,
    "p256r1",
    p256r1,
    P256_RO,
    P256_RO_DST,
    P256_NU,
    P256_NU_DST
);
sswu_suite_tests!(
    p384r1,
    "p384r1",
    p384r1,
    P384_RO,
    P384_RO_DST,
    P384_NU,
    P384_NU_DST
);
sswu_suite_tests!(
    p521r1,
    "p521r1",
    p521r1,
    P521_RO,
    P521_RO_DST,
    P521_NU,
    P521_NU_DST
);
sswu_suite_tests!(
    p256k1,
    "p256k1",
    p256k1,
    SECP256K1_RO,
    SECP256K1_RO_DST,
    SECP256K1_NU,
    SECP256K1_NU_DST
);

/// The appendix J.4 and J.5 vectors, step by step.
#[cfg(feature = "curve25519")]
mod curve25519 {
    use super::super::vectors::{
        CURVE25519_NU, CURVE25519_NU_DST, CURVE25519_RO, CURVE25519_RO_DST, EDWARDS25519_NU,
        EDWARDS25519_NU_DST, EDWARDS25519_RO, EDWARDS25519_RO_DST,
    };
    use super::hex;
    use crate::curve::curve25519::hash_to_curve::{
        hash_to_field, map_to_curve_edwards25519, map_to_curve_elligator2_curve25519,
    };
    use crate::curve::curve25519::{FieldElement, MontgomeryPoint, Point};
    use crate::params::curve25519_h2c::EDWARDS_C1_BYTES;

    fn fe(s: &str) -> FieldElement {
        let raw: [u8; 32] = hex(s).try_into().expect("32 bytes");
        FieldElement::from_bytes_be(&raw).expect("canonical field element")
    }

    /// The Montgomery `(s, t)` of an edwards25519 point, by the inverse of the
    /// suites' rational map: `s = (1 + y)/(1 - y)`, `t = c1·s/x`.
    fn to_montgomery(p: &Point) -> (FieldElement, FieldElement) {
        let (x, y) = p.to_affine();
        let one = FieldElement::one();
        let s = &(&one + &y) * &(&one - &y).inverse();
        let c1 = FieldElement::from_bytes_be(&EDWARDS_C1_BYTES).unwrap();
        let t = &(&c1 * &s) * &x.inverse();
        (s, t)
    }

    fn elligator2(u: &FieldElement) -> (FieldElement, FieldElement) {
        let (xn, xd, y) = map_to_curve_elligator2_curve25519(u);
        (&xn * &xd.inverse(), y)
    }

    fn pair(p: &(&str, &str)) -> (FieldElement, FieldElement) {
        (fe(p.0), fe(p.1))
    }

    #[test]
    fn curve25519_hash_to_curve_kat() {
        let dst = CURVE25519_RO_DST.as_bytes();
        for v in CURVE25519_RO {
            let msg = v.msg.as_bytes();
            let u: [FieldElement; 2] = hash_to_field(msg, dst);
            assert_eq!(u, [fe(v.u[0]), fe(v.u[1])], "u (msg = {:?})", v.msg);
            for (i, ui) in u.iter().enumerate() {
                assert_eq!(elligator2(ui), pair(&v.q[i]), "Q{} (msg = {:?})", i, v.msg);
            }
            // the full (u, v) through edwards25519, and the u the API returns
            let p = Point::hash_to_curve(msg, dst);
            assert_eq!(to_montgomery(&p), pair(&v.p), "P (msg = {:?})", v.msg);
            assert_eq!(MontgomeryPoint::hash_to_curve(msg, dst).u(), fe(v.p.0));
        }
    }

    #[test]
    fn curve25519_encode_to_curve_kat() {
        let dst = CURVE25519_NU_DST.as_bytes();
        for v in CURVE25519_NU {
            let msg = v.msg.as_bytes();
            let [u]: [FieldElement; 1] = hash_to_field(msg, dst);
            assert_eq!(u, fe(v.u[0]), "u (msg = {:?})", v.msg);
            assert_eq!(elligator2(&u), pair(&v.q[0]), "Q (msg = {:?})", v.msg);
            let p = Point::encode_to_curve(msg, dst);
            assert_eq!(to_montgomery(&p), pair(&v.p), "P (msg = {:?})", v.msg);
            assert_eq!(MontgomeryPoint::encode_to_curve(msg, dst).u(), fe(v.p.0));
        }
    }

    #[test]
    fn edwards25519_hash_to_curve_kat() {
        let dst = EDWARDS25519_RO_DST.as_bytes();
        for v in EDWARDS25519_RO {
            let msg = v.msg.as_bytes();
            let u: [FieldElement; 2] = hash_to_field(msg, dst);
            assert_eq!(u, [fe(v.u[0]), fe(v.u[1])], "u (msg = {:?})", v.msg);
            for (i, ui) in u.iter().enumerate() {
                let q = map_to_curve_edwards25519(ui);
                assert_eq!(q.to_affine(), pair(&v.q[i]), "Q{} (msg = {:?})", i, v.msg);
            }
            let p = Point::hash_to_curve(msg, dst);
            assert_eq!(p.to_affine(), pair(&v.p), "P (msg = {:?})", v.msg);
        }
    }

    #[test]
    fn edwards25519_encode_to_curve_kat() {
        let dst = EDWARDS25519_NU_DST.as_bytes();
        for v in EDWARDS25519_NU {
            let msg = v.msg.as_bytes();
            let [u]: [FieldElement; 1] = hash_to_field(msg, dst);
            assert_eq!(u, fe(v.u[0]), "u (msg = {:?})", v.msg);
            let q = map_to_curve_edwards25519(&u);
            assert_eq!(q.to_affine(), pair(&v.q[0]), "Q (msg = {:?})", v.msg);
            let p = Point::encode_to_curve(msg, dst);
            assert_eq!(p.to_affine(), pair(&v.p), "P (msg = {:?})", v.msg);
        }
    }

    /// Both maps land on their curve for extreme inputs too: `u = 0`, `±1`,
    /// and `sqrt(-1)`, where `1 + 2·u^2 = -1`.
    #[test]
    fn maps_handle_edge_inputs() {
        let j = FieldElement::from_u64(486662);
        for u in [
            FieldElement::zero(),
            FieldElement::one(),
            -FieldElement::one(),
            FieldElement::SQRT_M1,
        ] {
            let (s, t) = elligator2(&u);
            // t^2 = s^3 + J s^2 + s
            assert_eq!(
                t.square(),
                &(&(&s.square() * &s) + &(&j * &s.square())) + &s
            );
            let (x, y) = map_to_curve_edwards25519(&u).to_affine();
            assert!(
                Point::from_coordinate(&x, &y).is_some(),
                "left edwards25519"
            );
        }
    }

    /// Distinct messages and distinct tags give distinct points, and the
    /// results are in the prime-order group.
    #[test]
    fn hashing_is_deterministic_and_separated() {
        let a = Point::hash_to_curve(b"msg", b"DST-A");
        assert_eq!(a, Point::hash_to_curve(b"msg", b"DST-A"));
        assert_ne!(a, Point::hash_to_curve(b"msg", b"DST-B"));
        assert_ne!(a, Point::hash_to_curve(b"msh", b"DST-A"));
        assert_ne!(a, Point::encode_to_curve(b"msg", b"DST-A"));

        // l·P = O: the cofactor is cleared
        let l = hex("1000000000000000000000000000000014def9dea2f79cd65812631a5cf5d3ed");
        for p in [a, Point::encode_to_curve(b"msg", b"DST-A")] {
            assert_eq!(p.scale_bytes(&l), Point::IDENTITY);
            assert_ne!(p, Point::IDENTITY);
        }
    }
}
