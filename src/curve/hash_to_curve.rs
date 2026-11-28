//! Hashing to elliptic curves, following [RFC 9380].
//!
//! The suites implemented in the crate, and where to find them:
//!
//! | suite | entry point |
//! |-------|-------------|
//! | `P256_XMD:SHA-256_SSWU_RO_` / `_NU_` | [`sec2::p256r1::Point::hash_to_curve`](crate::curve::sec2::p256r1::Point::hash_to_curve) / [`encode_to_curve`](crate::curve::sec2::p256r1::Point::encode_to_curve) |
//! | `P384_XMD:SHA-384_SSWU_RO_` / `_NU_` | [`sec2::p384r1::Point::hash_to_curve`](crate::curve::sec2::p384r1::Point::hash_to_curve) / [`encode_to_curve`](crate::curve::sec2::p384r1::Point::encode_to_curve) |
//! | `P521_XMD:SHA-512_SSWU_RO_` / `_NU_` | [`sec2::p521r1::Point::hash_to_curve`](crate::curve::sec2::p521r1::Point::hash_to_curve) / [`encode_to_curve`](crate::curve::sec2::p521r1::Point::encode_to_curve) |
//! | `secp256k1_XMD:SHA-256_SSWU_RO_` / `_NU_` | [`sec2::p256k1::Point::hash_to_curve`](crate::curve::sec2::p256k1::Point::hash_to_curve) / [`encode_to_curve`](crate::curve::sec2::p256k1::Point::encode_to_curve) |
//! | `curve25519_XMD:SHA-512_ELL2_RO_` / `_NU_` | [`curve25519::MontgomeryPoint::hash_to_curve`](crate::curve::curve25519::MontgomeryPoint::hash_to_curve) / [`encode_to_curve`](crate::curve::curve25519::MontgomeryPoint::encode_to_curve) |
//! | `edwards25519_XMD:SHA-512_ELL2_RO_` / `_NU_` | [`curve25519::Point::hash_to_curve`](crate::curve::curve25519::Point::hash_to_curve) / [`encode_to_curve`](crate::curve::curve25519::Point::encode_to_curve) |
//! | `BLS12381G1_XMD:SHA-256_SSWU_RO_` / `_NU_` | [`bls12_381::g1::Point::hash_to_curve`](crate::curve::bls12_381::g1::Point::hash_to_curve) / [`encode_to_curve`](crate::curve::bls12_381::g1::Point::encode_to_curve) |
//! | `BLS12381G2_XMD:SHA-256_SSWU_RO_` / `_NU_` | [`bls12_381::g2::Point::hash_to_curve`](crate::curve::bls12_381::g2::Point::hash_to_curve) / [`encode_to_curve`](crate::curve::bls12_381::g2::Point::encode_to_curve) |
//!
//! `hash_to_curve` (the `RO_` suites) is indifferentiable from a random oracle
//! into the group, and is what protocols should use; `encode_to_curve` (`NU_`)
//! is a cheaper non-uniform encoding whose image is only a fraction of the
//! group, suitable when the input is already uniform.
//!
//! # Pipeline
//!
//! Every suite is built from the same four steps:
//!
//! 1. [`expand_message_xmd`] stretches the message and the domain separation
//!    tag into uniform bytes with the suite's hash function (section 5.3.1).
//! 2. `hash_to_field` reads those bytes as one or two field elements
//!    (section 5.2), `L` bytes per prime field component reduced modulo `p` —
//!    wide enough that the bias of the reduction is negligible.
//! 3. `map_to_curve` sends a field element to a point of the curve: the
//!    Simplified SWU map (section 6.6.2), through an isogenous curve when the
//!    curve has `A·B = 0` (section 6.6.3), for the Weierstrass curves, and
//!    Elligator 2 (section 6.7.1) for the Montgomery and twisted Edwards ones.
//! 4. `clear_cofactor` turns a point of the curve into a point of the
//!    prime-order group; it is the identity on the SEC2 curves, whose cofactor
//!    is 1.
//!
//! This module holds the parts shared between curves: [`expand_message_xmd`],
//! generic over the hash function, and crate-internal `hash_to_field`, Simplified SWU
//! and isogeny code that the curve modules instantiate.
//!
//! The domain separation tag is the caller's: RFC 9380 section 3.1 requires it
//! to be unique per application and recommends embedding the suite name. Tags
//! longer than 255 bytes are hashed down as section 5.3.3 prescribes, so any
//! length is accepted.
//!
//! [RFC 9380]: https://www.rfc-editor.org/rfc/rfc9380.html

// The shared pieces below are each used by only some of the suites: a build
// with only some of the curves enabled leaves the others unused. secp256k1,
// through its isogeny, uses all of them.
#![cfg_attr(
    not(feature = "p256k1"),
    allow(dead_code, unused_imports, unused_macros)
)]

use crate::curve::projective;
use crate::mp::ct::{Choice, CtEqual};
use cryptoxide::hashing::sha2::{Sha256, Sha384, Sha512};

/// Input block size of SHA-256, the `s_in_bytes` of [`expand_message_xmd`].
pub const SHA256_BLOCK_BYTES: usize = 64;

/// Input block size of SHA-384, the `s_in_bytes` of [`expand_message_xmd`].
pub const SHA384_BLOCK_BYTES: usize = 128;

/// Input block size of SHA-512, the `s_in_bytes` of [`expand_message_xmd`].
pub const SHA512_BLOCK_BYTES: usize = 128;

/// SHA-256 of the concatenation of all the given slices, in the shape
/// [`expand_message_xmd`] takes its hash function.
pub fn sha256(slices: &[&[u8]]) -> [u8; 32] {
    let mut h = Sha256::new();
    for s in slices {
        h.update_mut(s);
    }
    h.finalize()
}

/// SHA-384 of the concatenation of all the given slices, in the shape
/// [`expand_message_xmd`] takes its hash function.
pub fn sha384(slices: &[&[u8]]) -> [u8; 48] {
    let mut h = Sha384::new();
    for s in slices {
        h.update_mut(s);
    }
    h.finalize()
}

/// SHA-512 of the concatenation of all the given slices, in the shape
/// [`expand_message_xmd`] takes its hash function.
pub fn sha512(slices: &[&[u8]]) -> [u8; 64] {
    let mut h = Sha512::new();
    for s in slices {
        h.update_mut(s);
    }
    h.finalize()
}

/// The 17-byte prefix section 5.3.3 hashes an oversize tag under.
const OVERSIZE_DST_PREFIX: &[u8] = b"H2C-OVERSIZE-DST-";

/// Expand a message and a domain separation tag into uniform bytes, as
/// `expand_message_xmd` of section 5.3.1 of [RFC 9380].
///
/// `hash` is the hash function `H`, digesting the concatenation of the slices
/// it is given, with output size `B_IN_BYTES` (`b / 8` in the specification);
/// `S_IN_BYTES` is its input block size (`s / 8`). The specification requires
/// a Merkle-Damgård hash such as SHA-2, with `b >= 2k` for the suite's security
/// parameter `k`.
///
/// ```
/// use eccoxide::curve::hash_to_curve::{SHA256_BLOCK_BYTES, expand_message_xmd, sha256};
///
/// let mut out = [0u8; 48];
/// expand_message_xmd::<SHA256_BLOCK_BYTES, 32, _>(sha256, b"msg", b"MY-APP-V01", &mut out);
/// ```
///
/// The whole of `out` is filled; its length is the `len_in_bytes` of the
/// specification and must be at most `255 * B_IN_BYTES` bytes, and at most
/// 65535.
///
/// A `dst` longer than the 255 bytes the format allows is replaced by
/// `H("H2C-OVERSIZE-DST-" || dst)`, which is what section 5.3.3 requires of an
/// implementation rather than an error.
///
/// [RFC 9380]: https://www.rfc-editor.org/rfc/rfc9380.html
pub fn expand_message_xmd<const S_IN_BYTES: usize, const B_IN_BYTES: usize, H>(
    hash: H,
    msg: &[u8],
    dst: &[u8],
    out: &mut [u8],
) where
    H: Fn(&[&[u8]]) -> [u8; B_IN_BYTES],
{
    // `ell`, the number of blocks, is what the specification bounds by 255;
    // the loop below counts them, so bound the length directly
    assert!(
        out.len() <= 255 * B_IN_BYTES && out.len() <= u16::MAX as usize,
        "expand_message_xmd: output too long"
    );

    // an oversize tag is hashed down to `B_IN_BYTES` (5.3.3), and the tag is
    // always used with its length appended (`DST_prime`)
    let hashed;
    let dst = if dst.len() > 255 {
        hashed = hash(&[OVERSIZE_DST_PREFIX, dst]);
        &hashed[..]
    } else {
        dst
    };
    let dst_len = [dst.len() as u8];

    // b_0 = H(Z_pad || msg || I2OSP(len_in_bytes, 2) || I2OSP(0, 1) || DST_prime)
    let b_0 = hash(&[
        &[0u8; S_IN_BYTES],
        msg,
        &(out.len() as u16).to_be_bytes(),
        &[0u8],
        dst,
        &dst_len,
    ]);

    // b_1 = H(b_0 || I2OSP(1, 1) || DST_prime), then
    // b_i = H((b_0 xor b_(i-1)) || I2OSP(i, 1) || DST_prime)
    let mut b_i = hash(&[&b_0, &[1u8], dst, &dst_len]);

    for (i, chunk) in out.chunks_mut(B_IN_BYTES).enumerate() {
        if i > 0 {
            let mut xored = [0u8; B_IN_BYTES];
            for (x, (a, b)) in xored.iter_mut().zip(b_0.iter().zip(b_i.iter())) {
                *x = a ^ b;
            }
            b_i = hash(&[&xored, &[(i + 1) as u8], dst, &dst_len]);
        }
        chunk.copy_from_slice(&b_i[..chunk.len()]);
    }
}

/// Largest `count * m * L` of the suites: the `RO_` suite of BLS12-381 G2, two
/// elements of a degree-2 extension at 64 bytes per component.
const MAX_UNIFORM_BYTES: usize = 256;

/// `hash_to_field(msg, count)` of section 5.2.
///
/// `expand` fills its buffer with `count * elem_bytes` uniform bytes (the
/// suite's `expand_message` on the message and the tag), and `build` reads one
/// field element from each consecutive `elem_bytes = m * L` of them.
pub(crate) fn hash_to_field<const COUNT: usize, F>(
    expand: impl FnOnce(&mut [u8]),
    elem_bytes: usize,
    build: impl Fn(&[u8]) -> F,
) -> [F; COUNT] {
    let len = COUNT * elem_bytes;
    assert!(len <= MAX_UNIFORM_BYTES);
    let mut uniform = [0u8; MAX_UNIFORM_BYTES];
    expand(&mut uniform[..len]);

    core::array::from_fn(|i| build(&uniform[i * elem_bytes..(i + 1) * elem_bytes]))
}

/// The field operations the maps below need, as plain methods.
///
/// The prime fields and the BLS12-381 `Fp2` all provide this already; going
/// through a local trait rather than the generic [`Field`](crate::curve::field::Field)
/// bounds keeps the mapping code written once and free of the operator lifetime
/// plumbing.
pub(crate) trait H2cField: Clone {
    const ZERO: Self;
    const ONE: Self;

    /// The Simplified SWU non-square, `Z` of the suite.
    ///
    /// Appendix F.2.1 requires [`Self::sqrt_ratio`] and the map to agree on it,
    /// which holding it here makes automatic.
    const Z: Self;

    fn add(&self, other: &Self) -> Self;
    fn mul(&self, other: &Self) -> Self;
    fn square(&self) -> Self;
    fn neg(&self) -> Self;
    fn inverse(&self) -> Self;
    /// `self^e`, for the big-endian exponent `e`
    fn power(&self, e: &[u8]) -> Self;

    /// `(is_square(u/v), sqrt(u/v))`, or `(false, sqrt(Z·u/v))` when `u/v` is
    /// not a square — the `sqrt_ratio` of appendix F.2.1, `v != 0` assumed.
    ///
    /// The naive reading of that — an inversion, a quadratic character test and
    /// a square root — costs about twice what the shortcut of each field does,
    /// so the implementations follow the specialized appendices instead. They
    /// are free of branches on the field values.
    fn sqrt_ratio(u: &Self, v: &Self) -> (Choice, Self)
    where
        Self: Sized;

    fn ct_eq(&self, other: &Self) -> Choice;
    fn is_zero_ct(&self) -> Choice;
    fn select(cond: Choice, a: &Self, b: &Self) -> Self;

    /// `sgn0` of section 4.1: the parity of the element, with the
    /// component-wise rule for an extension field.
    fn sgn0(&self) -> Choice;
}

/// `sqrt_ratio_3mod4` of appendix F.2.1.2, step for step, for a prime field
/// with `p = 3 mod 4`: one exponentiation instead of the inversion and two
/// square roots of the definition.
///
/// `c1` is `(p - 3) / 4` (big-endian) and `c2` is `sqrt(-Z)`. It works because
/// `(u·v^3)^((p-3)/4)·u·v` squares to `u/v` when `u·v^3` is a square and to
/// `-u/v` when it is not, the two cases being told apart by squaring the
/// candidate back; the second is corrected by `sqrt(-Z)`.
pub(crate) fn sqrt_ratio_3mod4<F: H2cField>(u: &F, v: &F, c1: &[u8], c2: &F) -> (Choice, F) {
    let tv1 = v.square(); // 1
    let tv2 = u.mul(v); // 2
    let tv1 = tv1.mul(&tv2); // 3
    let y1 = tv1.power(c1); // 4
    let y1 = y1.mul(&tv2); // 5
    let y2 = y1.mul(c2); // 6
    let tv3 = y1.square().mul(v); // 7, 8
    let is_qr = tv3.ct_eq(u); // 9
    (is_qr, F::select(is_qr, &y1, &y2)) // 10, 11
}

/// The Simplified SWU map of appendix F.2, onto the curve
/// `y^2 = x^3 + a·x + b`, which needs `a·b != 0`: either the target curve
/// itself or an isogenous `E'`.
///
/// This is the straight-line form of the specification, step for step, so it is
/// free of branches on the field values.
pub(crate) fn map_to_curve_sswu<F: H2cField>(u: &F, a: &F, b: &F) -> (F, F) {
    let z = &F::Z;
    let tv1 = z.mul(&u.square()); // 1, 2
    let tv2 = tv1.square().add(&tv1); // 3, 4
    let tv3 = b.mul(&tv2.add(&F::ONE)); // 5, 6

    // tv4 is a·Z when tv2 vanishes and a·(-tv2) otherwise, so it is never zero
    // and the division of step 25 is always defined
    let tv4 = a.mul(&F::select(tv2.is_zero_ct(), z, &tv2.neg())); // 7, 8
    let tv6 = tv4.square(); // 10
    let tv2 = tv3.square().add(&a.mul(&tv6)).mul(&tv3); // 9, 11, 12, 13
    let tv6 = tv6.mul(&tv4); // 14
    let tv2 = tv2.add(&b.mul(&tv6)); // 15, 16

    let x = tv1.mul(&tv3); // 17
    let (is_gx1_square, y1) = F::sqrt_ratio(&tv2, &tv6); // 18
    let y = tv1.mul(u).mul(&y1); // 19, 20
    let x = F::select(is_gx1_square, &tv3, &x); // 21
    let y = F::select(is_gx1_square, &y1, &y); // 22

    // the sign of y follows the sign of u, which is what makes the map
    // injective on the sign
    let y = F::select(u.sgn0().ct_eq(&y.sgn0()), &y, &y.neg()); // 23, 24

    (x.mul(&tv4.inverse()), y) // 25
}

/// Evaluate `coeffs[0] + coeffs[1]·x + ...` by Horner's rule, with an implicit
/// leading coefficient of 1 when `monic` — the shape the isogeny denominators
/// are given in.
fn poly_eval<F: H2cField>(coeffs: &[F], x: &F, monic: bool) -> F {
    let (mut acc, rest) = if monic {
        (F::ONE, coeffs)
    } else {
        let (last, rest) = coeffs.split_last().expect("non-empty polynomial");
        (last.clone(), rest)
    };
    for c in rest.iter().rev() {
        acc = acc.mul(x).add(c);
    }
    acc
}

/// The rational maps of an isogeny `E' -> E`, as coefficients ascending in `x'`.
///
/// `x = x_num/x_den` and `y = y'·y_num/y_den`, with `x_den` and `y_den` monic
/// (their leading coefficient is not stored). This is the form of appendix E.
pub(crate) struct IsoMap<F: 'static> {
    pub(crate) x_num: &'static [F],
    pub(crate) x_den: &'static [F],
    pub(crate) y_num: &'static [F],
    pub(crate) y_den: &'static [F],
}

/// Push a point of `E'` through the isogeny, in projective coordinates.
///
/// Keeping the result projective avoids an inversion, and takes care of the
/// exceptional case of section 6.6.3 on its own: an input where either
/// denominator vanishes gives `Z = 0`, i.e. exactly the identity the
/// specification asks for.
pub(crate) fn iso_map<F: H2cField>(iso: &IsoMap<F>, x: &F, y: &F) -> projective::Point<F> {
    let x_num = poly_eval(iso.x_num, x, false);
    let x_den = poly_eval(iso.x_den, x, true);
    let y_num = poly_eval(iso.y_num, x, false);
    let y_den = poly_eval(iso.y_den, x, true);

    let z = x_den.mul(&y_den);
    let point = projective::Point {
        x: x_num.mul(&y_den),
        y: y.mul(&y_num).mul(&x_den),
        z: z.clone(),
    };
    // a vanishing denominator would leave (0 : 0 : 0), which is not a valid
    // representation of anything; hand back the canonical identity instead
    let infinity = projective::Point {
        x: F::ZERO,
        y: F::ONE,
        z: F::ZERO,
    };
    projective::Point {
        x: F::select(z.is_zero_ct(), &infinity.x, &point.x),
        y: F::select(z.is_zero_ct(), &infinity.y, &point.y),
        z: F::select(z.is_zero_ct(), &infinity.z, &point.z),
    }
}

/// Build a table of field elements from the byte constants of the parameters,
/// with the given `const` constructor.
macro_rules! fe_table {
    ($ctor:path, $bytes:expr; $($i:literal)+) => {
        [$($ctor(&$bytes[$i])),+]
    };
}
pub(crate) use fe_table;

/// Implement [`H2cField`] for the field element of a fiat-crypto prime field
/// with `p = 3 mod 4`, from the parameter module of its suites (`Z_BYTES`,
/// `SQRT_RATIO_C1_BYTES`, `SQRT_RATIO_C2_BYTES`, all big-endian), named by an
/// alias in scope at the call site.
macro_rules! h2c_field_3mod4 {
    ($FE:ident, $params:ident) => {
        impl $crate::curve::hash_to_curve::H2cField for $FE {
            const ZERO: Self = $FE::zero();
            const ONE: Self = $FE::one();
            const Z: Self = $FE::from_bytes_unchecked_be(&$params::Z_BYTES);

            fn add(&self, other: &Self) -> Self {
                self + other
            }
            fn mul(&self, other: &Self) -> Self {
                self * other
            }
            fn square(&self) -> Self {
                $FE::square(self)
            }
            fn neg(&self) -> Self {
                -self
            }
            fn inverse(&self) -> Self {
                $FE::inverse(self)
            }
            fn power(&self, e: &[u8]) -> Self {
                $FE::power(self, e)
            }

            fn sqrt_ratio(u: &Self, v: &Self) -> ($crate::mp::ct::Choice, Self) {
                const C2: $FE = $FE::from_bytes_unchecked_be(&$params::SQRT_RATIO_C2_BYTES);
                $crate::curve::hash_to_curve::sqrt_ratio_3mod4(
                    u,
                    v,
                    &$params::SQRT_RATIO_C1_BYTES,
                    &C2,
                )
            }

            fn ct_eq(&self, other: &Self) -> $crate::mp::ct::Choice {
                $crate::mp::ct::CtEqual::ct_eq(self, other)
            }
            fn is_zero_ct(&self) -> $crate::mp::ct::Choice {
                $crate::mp::ct::CtZero::ct_zero(self)
            }
            fn select(cond: $crate::mp::ct::Choice, a: &Self, b: &Self) -> Self {
                $crate::mp::ct::CtSelect::ct_select(cond, a, b)
            }
            fn sgn0(&self) -> $crate::mp::ct::Choice {
                // the parity of the canonical representative
                let bytes = self.to_bytes_be();
                $crate::mp::ct::Choice::from(bytes[$FE::SIZE_BYTES - 1] & 1 == 1)
            }
        }
    };
}
pub(crate) use h2c_field_3mod4;

/// Define the `RO_` / `NU_` Simplified SWU suites of a SEC2 curve module:
/// [`H2cField`] for its `FieldElement`, `Point::hash_to_curve` /
/// `Point::encode_to_curve`, and the `h2c` submodule holding the suite's
/// `hash_to_field` and `map_to_curve`.
///
/// `params` is an alias, in scope at the call site, of the suite's parameter
/// module. `map: direct` maps straight onto the curve (`A·B != 0`);
/// `map: isogeny` goes through the isogenous curve and the isogeny of the
/// parameter module (`ISO_A_BYTES`, `ISO_B_BYTES`, `ISO_K1_BYTES` ..
/// `ISO_K4_BYTES`). Every SEC2 curve has cofactor 1, so there is no cofactor
/// clearing.
macro_rules! sswu_suite {
    (
        params: $params:ident,
        hash: $hash:path,
        block: $block:expr,
        l: $l:expr,
        map: $map:ident,
        ro: $ro:literal,
        nu: $nu:literal $(,)?
    ) => {
        $crate::curve::hash_to_curve::h2c_field_3mod4!(FieldElement, $params);

        #[doc = concat!(
            "The `", $ro, "` and `", $nu, "` suites of RFC 9380: `hash_to_field` and `map_to_curve`."
        )]
        pub(crate) mod h2c {
            use super::*;

            /// `L`, bytes of uniform randomness per field element.
            const L: usize = $l;

            /// One field element from `L` bytes of uniform randomness, reduced
            /// modulo `p`.
            fn from_uniform(bytes: &[u8]) -> FieldElement {
                // the reduction takes a double-width buffer, so pad on the left
                let mut wide = [0u8; 2 * FieldElement::SIZE_BYTES];
                wide[2 * FieldElement::SIZE_BYTES - L..].copy_from_slice(bytes);
                FieldElement::init_from_wide_bytes_be(wide)
            }

            /// `hash_to_field(msg, COUNT)` of the suites.
            pub(crate) fn hash_to_field<const COUNT: usize>(
                msg: &[u8],
                dst: &[u8],
            ) -> [FieldElement; COUNT] {
                $crate::curve::hash_to_curve::hash_to_field(
                    |out| $crate::curve::hash_to_curve::expand_message_xmd::<{ $block }, _, _>(
                        $hash, msg, dst, out,
                    ),
                    L,
                    from_uniform,
                )
            }

            $crate::curve::hash_to_curve::sswu_suite!(@map $map, $params);
        }

        impl Point {
            #[doc = concat!("Hash a message to a point of the curve, as the `", $ro, "` suite of")]
            /// RFC 9380: two field elements, each mapped with Simplified SWU, and
            /// their sum.
            ///
            /// This is the random-oracle encoding protocols should use; prefer it
            /// to [`Self::encode_to_curve`] unless the input is already uniform.
            ///
            /// `dst` is the domain separation tag, which must be unique to the
            /// application (RFC 9380 section 3.1); tags longer than 255 bytes are
            /// accepted and hashed down as the specification prescribes. See the
            /// [`hash_to_curve` module](crate::curve::hash_to_curve) for the
            /// pipeline.
            pub fn hash_to_curve(msg: &[u8], dst: &[u8]) -> Self {
                let [u0, u1] = h2c::hash_to_field(msg, dst);
                &h2c::map_to_curve(&u0) + &h2c::map_to_curve(&u1)
            }

            #[doc = concat!("Encode a message to a point of the curve, as the `", $nu, "` suite of")]
            /// RFC 9380.
            ///
            /// Cheaper than [`Self::hash_to_curve`] — one field element and one map
            /// instead of two — but its image is only a fraction of the points,
            /// so it is not a random oracle: use it only where the specification
            /// of a protocol asks for it.
            ///
            /// See [`Self::hash_to_curve`] about the domain separation tag.
            pub fn encode_to_curve(msg: &[u8], dst: &[u8]) -> Self {
                let [u] = h2c::hash_to_field(msg, dst);
                h2c::map_to_curve(&u)
            }
        }
    };

    (@map direct, $params:ident) => {
        /// `map_to_curve`: Simplified SWU straight onto the curve.
        pub(crate) fn map_to_curve(u: &FieldElement) -> Point {
            use $crate::curve::weierstrass::WeierstrassCurve;
            let (x, y) = $crate::curve::hash_to_curve::map_to_curve_sswu(u, &Curve::A, &Curve::B);
            Point(projective::Point {
                x,
                y,
                z: FieldElement::one(),
            })
        }
    };

    (@map isogeny, $params:ident) => {
        const ISO_A: FieldElement = FieldElement::from_bytes_unchecked_be(&$params::ISO_A_BYTES);
        const ISO_B: FieldElement = FieldElement::from_bytes_unchecked_be(&$params::ISO_B_BYTES);

        const X_NUM: [FieldElement; 4] = $crate::curve::hash_to_curve::fe_table!(
            FieldElement::from_bytes_unchecked_be, $params::ISO_K1_BYTES; 0 1 2 3
        );
        const X_DEN: [FieldElement; 2] = $crate::curve::hash_to_curve::fe_table!(
            FieldElement::from_bytes_unchecked_be, $params::ISO_K2_BYTES; 0 1
        );
        const Y_NUM: [FieldElement; 4] = $crate::curve::hash_to_curve::fe_table!(
            FieldElement::from_bytes_unchecked_be, $params::ISO_K3_BYTES; 0 1 2 3
        );
        const Y_DEN: [FieldElement; 3] = $crate::curve::hash_to_curve::fe_table!(
            FieldElement::from_bytes_unchecked_be, $params::ISO_K4_BYTES; 0 1 2
        );

        const ISO: $crate::curve::hash_to_curve::IsoMap<FieldElement> =
            $crate::curve::hash_to_curve::IsoMap {
                x_num: &X_NUM,
                x_den: &X_DEN,
                y_num: &Y_NUM,
                y_den: &Y_DEN,
            };

        /// `map_to_curve`: Simplified SWU onto the isogenous `E'`, then the
        /// 3-isogeny to the curve.
        pub(crate) fn map_to_curve(u: &FieldElement) -> Point {
            let (x, y) = $crate::curve::hash_to_curve::map_to_curve_sswu(u, &ISO_A, &ISO_B);
            Point($crate::curve::hash_to_curve::iso_map(&ISO, &x, &y))
        }
    };
}
pub(crate) use sswu_suite;

#[cfg(test)]
#[path = "hash_to_curve_vectors.rs"]
mod vectors;

#[cfg(test)]
#[path = "hash_to_curve_tests.rs"]
mod tests;
