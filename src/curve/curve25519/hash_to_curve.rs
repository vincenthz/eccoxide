//! Hashing to curve25519 and edwards25519, following [RFC 9380] section 8.5:
//! the `curve25519_XMD:SHA-512_ELL2_{RO,NU}_` and
//! `edwards25519_XMD:SHA-512_ELL2_{RO,NU}_` suites.
//!
//! Both are built on the Elligator 2 map onto curve25519 (appendix G.2.1); the
//! edwards25519 suites push its output through the birational map to the
//! twisted Edwards curve (appendix G.2.2), and add and clear the cofactor there.
//!
//! The curve25519 suites add their two points and clear the cofactor on the
//! Montgomery curve, which [`MontgomeryPoint`] cannot do: it only holds the
//! `u`-coordinate. They are computed on edwards25519 instead, and the result
//! mapped back: the birational map is a group isomorphism, so this is the same
//! point. (On the exceptional inputs the edwards25519 map sends to the
//! identity rather than to the corresponding point of order 2 or 4, which only
//! changes a component that the cofactor clearing removes.)
//!
//! These suites MUST NOT be used to hash to ristretto255 (RFC 9380 section
//! 8.5), which hashes as RFC 9380 appendix B describes instead: 64 bytes of
//! `expand_message_xmd` fed to the one-way map of RFC 9496,
//! [`RistrettoPoint::from_uniform_bytes`](super::ristretto255::RistrettoPoint::from_uniform_bytes).
//!
//! [RFC 9380]: https://www.rfc-editor.org/rfc/rfc9380.html

use super::{FieldElement, MontgomeryPoint, Point};
use crate::curve::hash_to_curve::{self as h2c, SHA512_BLOCK_BYTES, expand_message_xmd, sha512};
use crate::mp::ct::{Choice, CtEqual, CtSelect, CtZero};
use crate::params::curve25519_h2c::{EDWARDS_C1_BYTES, ELL2_C2_BYTES};

/// `L`, bytes of uniform randomness per field element:
/// `ceil((ceil(log2(p)) + k) / 8) = ceil((255 + 128) / 8)`.
const L: usize = 48;

/// `J`, the `A` coefficient of the Montgomery curve `t^2 = s^3 + J·s^2 + s`
const J: FieldElement = FieldElement::from_u64(486662);

/// `c2 = 2^((p + 3) / 8)` of appendix G.2.1
const ELL2_C2: FieldElement = FieldElement::from_bytes_unchecked_be(&ELL2_C2_BYTES);

/// `c1 = sqrt(-486664)` of appendix G.2.2, with `sgn0(c1) = 0`
const EDWARDS_C1: FieldElement = FieldElement::from_bytes_unchecked_be(&EDWARDS_C1_BYTES);

/// `sgn0` of section 4.1: the parity of the canonical representative.
fn sgn0(x: &FieldElement) -> Choice {
    Choice::from(x.to_bytes_le()[0] & 1 == 1)
}

/// One field element from `L` bytes of uniform randomness, reduced modulo `p`.
fn from_uniform(bytes: &[u8]) -> FieldElement {
    // the reduction takes a double-width buffer, so pad on the left
    let mut wide = [0u8; 2 * FieldElement::SIZE_BYTES];
    wide[2 * FieldElement::SIZE_BYTES - L..].copy_from_slice(bytes);
    FieldElement::init_from_wide_bytes_be(wide)
}

/// `hash_to_field(msg, COUNT)` of the four suites, with
/// `expand_message_xmd` over SHA-512.
pub(crate) fn hash_to_field<const COUNT: usize>(msg: &[u8], dst: &[u8]) -> [FieldElement; COUNT] {
    h2c::hash_to_field(
        |out| expand_message_xmd::<SHA512_BLOCK_BYTES, 64, _>(sha512, msg, dst, out),
        L,
        from_uniform,
    )
}

/// `map_to_curve_elligator2_curve25519` of appendix G.2.1, step for step.
///
/// Returns `(xn, xd, y)`: the point `(xn / xd, y)` of curve25519. The
/// denominator is never zero, and the whole computation is free of branches
/// on the field values: both candidate `x` (`x1 = -J / (1 + 2·u^2)` and
/// `x2 = 2·u^2·x1`, exactly one of which has a square `g(x)`) are evaluated
/// with the one exponentiation, and the right one selected.
pub(crate) fn map_to_curve_elligator2_curve25519(
    u: &FieldElement,
) -> (FieldElement, FieldElement, FieldElement) {
    let c3 = &FieldElement::SQRT_M1;

    let tv1 = u.square(); // 1
    let tv1 = &tv1 + &tv1; // 2
    let xd = &tv1 + &FieldElement::one(); // 3, nonzero: -1 is a square, tv1 is not
    let x1n = -&J; // 4, x1 = x1n / xd = -J / (1 + 2 * u^2)
    let tv2 = xd.square(); // 5
    let gxd = &tv2 * &xd; // 6, gxd = xd^3
    let gx1 = &J * &tv1; // 7, x1n + J * xd
    let gx1 = &gx1 * &x1n; // 8, x1n^2 + J * x1n * xd
    let gx1 = &gx1 + &tv2; // 9, x1n^2 + J * x1n * xd + xd^2
    let gx1 = &gx1 * &x1n; // 10, x1n^3 + J * x1n^2 * xd + x1n * xd^2
    let tv3 = gxd.square(); // 11
    let tv2 = tv3.square(); // 12, gxd^4
    let tv3 = &tv3 * &gxd; // 13, gxd^3
    let tv3 = &tv3 * &gx1; // 14, gx1 * gxd^3
    let tv2 = &tv2 * &tv3; // 15, gx1 * gxd^7
    let y11 = tv2.pow_p58(); // 16, (gx1 * gxd^7)^((p - 5) / 8)
    let y11 = &y11 * &tv3; // 17, gx1 * gxd^3 * (gx1 * gxd^7)^((p - 5) / 8)
    let y12 = &y11 * c3; // 18
    let tv2 = y11.square(); // 19
    let tv2 = &tv2 * &gxd; // 20
    let e1 = tv2.ct_eq(&gx1); // 21
    let y1 = FieldElement::ct_select(e1, &y11, &y12); // 22, if g(x1) is square, its sqrt
    let x2n = &x1n * &tv1; // 23, x2 = x2n / xd = 2 * u^2 * x1n / xd
    let y21 = &y11 * u; // 24
    let y21 = &y21 * &ELL2_C2; // 25
    let y22 = &y21 * c3; // 26
    let gx2 = &gx1 * &tv1; // 27, g(x2) = gx2 / gxd = 2 * u^2 * g(x1)
    let tv2 = y21.square(); // 28
    let tv2 = &tv2 * &gxd; // 29
    let e2 = tv2.ct_eq(&gx2); // 30
    let y2 = FieldElement::ct_select(e2, &y21, &y22); // 31, if g(x2) is square, its sqrt
    let tv2 = y1.square(); // 32
    let tv2 = &tv2 * &gxd; // 33
    let e3 = tv2.ct_eq(&gx1); // 34
    let xn = FieldElement::ct_select(e3, &x1n, &x2n); // 35, if e3, x = x1, else x = x2
    let y = FieldElement::ct_select(e3, &y1, &y2); // 36, if e3, y = y1, else y = y2
    let e4 = sgn0(&y); // 37, fix the sign of y
    let flip = e3.ct_eq(&e4).negate(); // e3 XOR e4
    let y = FieldElement::ct_select(flip, &-&y, &y); // 38
    (xn, xd, y) // 39, yd = 1
}

/// `map_to_curve_elligator2_edwards25519` of appendix G.2.2: Elligator 2 onto
/// curve25519, then the rational map `(x, y) = (c1·s/t, (s - 1)/(s + 1))` to
/// edwards25519.
///
/// The map is undefined where `t = 0` or `s = -1`; those inputs give the
/// identity, as the specification requires. The result is a point of the
/// curve, *not* of the prime-order group: the caller still owes it a cofactor
/// clearing.
pub(crate) fn map_to_curve_edwards25519(u: &FieldElement) -> Point {
    let (xmn, xmd, ymn) = map_to_curve_elligator2_curve25519(u); // 1, yMd = 1
    let xn = &xmn * &EDWARDS_C1; // 2, 3
    let xd = &xmd * &ymn; // 4, xn / xd = c1 * xM / yM
    let yn = &xmn - &xmd; // 5
    let yd = &xmn + &xmd; // 6, (n / d - 1) / (n / d + 1) = (n - d) / (n + d)
    let tv1 = &xd * &yd; // 7
    let e = tv1.ct_zero(); // 8
    let zero = FieldElement::zero();
    let one = FieldElement::one();
    let xn = FieldElement::ct_select(e, &zero, &xn); // 9
    let xd = FieldElement::ct_select(e, &one, &xd); // 10
    let yn = FieldElement::ct_select(e, &one, &yn); // 11
    let yd = FieldElement::ct_select(e, &one, &yd); // 12

    // (xn / xd, yn / yd) in extended coordinates, without an inversion
    Point {
        x: &xn * &yd,
        y: &yn * &xd,
        z: &xd * &yd,
        t: &xn * &yn,
    }
}

/// `clear_cofactor` of the suites: multiplication by `h_eff = 8`.
fn clear_cofactor(p: &Point) -> Point {
    p.double().double().double()
}

impl Point {
    /// Hash a message to a point of the prime-order group, as the
    /// `edwards25519_XMD:SHA-512_ELL2_RO_` suite of RFC 9380: two field
    /// elements, each mapped with Elligator 2, their sum, and the cofactor
    /// cleared.
    ///
    /// This is the random-oracle encoding protocols should use; prefer it to
    /// [`Self::encode_to_curve`] unless the input is already uniform. Not for
    /// ristretto255, which has its own (see the
    /// [`ristretto255`](super::ristretto255) module).
    ///
    /// `dst` is the domain separation tag, which must be unique to the
    /// application (RFC 9380 section 3.1); tags longer than 255 bytes are
    /// accepted and hashed down as the specification prescribes. See the
    /// [`hash_to_curve` module](crate::curve::hash_to_curve) for the pipeline.
    pub fn hash_to_curve(msg: &[u8], dst: &[u8]) -> Self {
        let [u0, u1] = hash_to_field(msg, dst);
        let q0 = map_to_curve_edwards25519(&u0);
        let q1 = map_to_curve_edwards25519(&u1);
        clear_cofactor(&(&q0 + &q1))
    }

    /// Encode a message to a point of the prime-order group, as the
    /// `edwards25519_XMD:SHA-512_ELL2_NU_` suite of RFC 9380.
    ///
    /// Cheaper than [`Self::hash_to_curve`] — one field element and one map
    /// instead of two — but its image is only a fraction of the group, so it
    /// is not a random oracle: use it only where the specification of a
    /// protocol asks for it.
    ///
    /// See [`Self::hash_to_curve`] about the domain separation tag.
    pub fn encode_to_curve(msg: &[u8], dst: &[u8]) -> Self {
        let [u] = hash_to_field(msg, dst);
        clear_cofactor(&map_to_curve_edwards25519(&u))
    }
}

impl MontgomeryPoint {
    /// Hash a message to a point of the prime-order subgroup of curve25519, as
    /// the `curve25519_XMD:SHA-512_ELL2_RO_` suite of RFC 9380.
    ///
    /// The suite's point is `(u, v)`; a [`MontgomeryPoint`] only keeps `u`.
    /// Since it cannot add points, it is computed as the image of
    /// [`Point::hash_to_curve`] under the birational map: a group
    /// isomorphism, so the same point. (On the exceptional inputs, the map to
    /// edwards25519 gives the identity instead of a point of order 2 or 4,
    /// which only changes a component the cofactor clearing removes.)
    ///
    /// See [`Point::hash_to_curve`] about the domain separation tag.
    pub fn hash_to_curve(msg: &[u8], dst: &[u8]) -> Self {
        MontgomeryPoint::from_u(&Point::hash_to_curve(msg, dst).to_montgomery_u_ct())
    }

    /// Encode a message to a point of the prime-order subgroup of curve25519,
    /// as the `curve25519_XMD:SHA-512_ELL2_NU_` suite of RFC 9380.
    ///
    /// See [`Self::hash_to_curve`] for the representation, and
    /// [`Point::encode_to_curve`] for when to use the non-uniform encoding.
    pub fn encode_to_curve(msg: &[u8], dst: &[u8]) -> Self {
        MontgomeryPoint::from_u(&Point::encode_to_curve(msg, dst).to_montgomery_u_ct())
    }
}
