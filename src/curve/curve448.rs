//! Curve448 ("Goldilocks") defined over the prime field of order 2^448 - 2^224 - 1
//!
//! This module provides, for the curve commonly known as "curve448":
//!
//! * [`FieldElement`]: an element of the base field Fp, p = 2^448 - 2^224 - 1
//! * [`Scalar`]: an element of the scalar field of prime order
//!   q = 2^446 - 13818066809895115352007386748515426880336692474882178609894547503885,
//!   the order of the edwards448 base point
//! * [`MontgomeryPoint`]: an x-only point on the Montgomery curve
//!   `B·y^2 = x^3 + A·x^2 + x` (with A = 156326, B = 1), with the
//!   constant-time Montgomery ladder used by X448
//!
//! The base field uses the fiat-crypto unsaturated-solinas backend and the
//! scalar field the word-by-word Montgomery one, in the same fashion as the
//! curves in [`crate::curve::sec2`]. Like curve25519, the wire byte order is
//! little-endian.
//!
//! Note: X448 multiplies by the clamped scalar integer directly (not reduced
//! modulo the group order), so it consumes raw scalar bytes rather than a
//! [`Scalar`].

use crate::curve::fiat::p448_scalar_64::*;
use crate::curve::fiat::p448_solinas_64::*;
use crate::curve::field::{Field, FieldSqrt, Sign};
use crate::curve::montgomery::{MontgomeryCurve, MontgomeryCurveB1};
use crate::mp::ct::{Choice, CtEqual, CtOption, CtZero};
use crate::{fiat_field_montgomery_impl, fiat_field_solinas_impl, fiat_field_sqrt_define};

const FE_LIMBS_SIZE: usize = 8;
const GM_LIMBS_SIZE: usize = 7;

/// p = 2^448 - 2^224 - 1 (big-endian)
const P_BYTES: [u8; 56] = [
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xfe, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
];

/// q = 2^446 - 13818066809895115352007386748515426880336692474882178609894547503885
/// (big-endian 64-bit limbs)
const ORDER_LIMBS: [u64; GM_LIMBS_SIZE] = [
    0x3fffffffffffffff,
    0xffffffffffffffff,
    0xffffffffffffffff,
    0xffffffff7cca23e9,
    0xc44edb49aed63690,
    0x216cc2728dc58f55,
    0x2378c292ab5844f3,
];

// ***********************************************************************
// Base field Fp (unsaturated solinas) tight-domain wrappers.
//
// The fiat-crypto unsaturated-solinas routines use "loose" and "tight" field
// element bounds; the generic field macro expects operations that take and
// return tight elements, so we wrap the raw routines (relaxing inputs and
// carrying outputs) the same way `sec2::p521r1` and `curve25519` do.
// ***********************************************************************

fn fiat_p448_nonzero(out: &mut u64, fe: &[u64; FE_LIMBS_SIZE]) {
    let mut bytes = [0u8; 56];
    let fe_tight = fiat_p448_tight_field_element(*fe);
    fiat_p448_to_bytes(&mut bytes, &fe_tight);
    *out = bytes.ct_nonzero().0;
}

const fn fiat_p448_carry_add(
    out: &mut fiat_p448_tight_field_element,
    a: &fiat_p448_tight_field_element,
    b: &fiat_p448_tight_field_element,
) {
    let mut loose = fiat_p448_loose_field_element([0u64; FE_LIMBS_SIZE]);
    fiat_p448_add(&mut loose, a, b);
    fiat_p448_carry(out, &loose);
}

const fn fiat_p448_carry_sub(
    out: &mut fiat_p448_tight_field_element,
    a: &fiat_p448_tight_field_element,
    b: &fiat_p448_tight_field_element,
) {
    let mut loose = fiat_p448_loose_field_element([0u64; FE_LIMBS_SIZE]);
    fiat_p448_sub(&mut loose, a, b);
    fiat_p448_carry(out, &loose);
}

const fn fiat_p448_mul_tight(
    out: &mut fiat_p448_tight_field_element,
    a: &fiat_p448_tight_field_element,
    b: &fiat_p448_tight_field_element,
) {
    let mut a_relaxed = fiat_p448_loose_field_element([0u64; FE_LIMBS_SIZE]);
    let mut b_relaxed = fiat_p448_loose_field_element([0u64; FE_LIMBS_SIZE]);
    fiat_p448_relax(&mut a_relaxed, a);
    fiat_p448_relax(&mut b_relaxed, b);
    fiat_p448_carry_mul(out, &a_relaxed, &b_relaxed);
}

const fn fiat_p448_square_tight(
    out: &mut fiat_p448_tight_field_element,
    a: &fiat_p448_tight_field_element,
) {
    let mut loose = fiat_p448_loose_field_element([0u64; FE_LIMBS_SIZE]);
    fiat_p448_relax(&mut loose, a);
    fiat_p448_carry_square(out, &loose);
}

const fn fiat_p448_carry_opp(
    out: &mut fiat_p448_tight_field_element,
    a: &fiat_p448_tight_field_element,
) {
    let mut loose = fiat_p448_loose_field_element([0u64; FE_LIMBS_SIZE]);
    fiat_p448_opp(&mut loose, a);
    fiat_p448_carry(out, &loose);
}

fiat_field_solinas_impl!(
    #[doc = "Element of the prime field Fp where p = 2^448 - 2^224 - 1"]
    FieldElement,
    448,
    P_BYTES,
    FE_LIMBS_SIZE,
    fiat_p448_tight_field_element,
    fiat_p448_loose_field_element,
    fiat_p448_carry,
    fiat_p448_relax,
    fiat_p448_nonzero,
    fiat_p448_carry_add,
    fiat_p448_carry_sub,
    fiat_p448_mul_tight,
    fiat_p448_square_tight,
    fiat_p448_carry_opp,
    fiat_p448_to_bytes,
    fiat_p448_from_bytes,
    fiat_p448_selectznz,
    le
);

/// p - 2 (big-endian), the exponent for the Fermat inverse a^(p-2)
const PM2_BYTES: [u8; 56] = [
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xfe, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xfd,
];

/// (p + 1) / 4 (big-endian), the exponent for the square root (p ≡ 3 mod 4)
const P14_BYTES: [u8; 56] = [
    0x3f, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xc0, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

impl FieldElement {
    /// Fixed 4-bit windowed exponentiation by the big-endian constant exponent
    /// `exp`. The exponent is public, so the control flow leaks nothing.
    fn pow_const(&self, exp: &[u8]) -> Self {
        // table[i] = self^i for i in 0..16
        let mut table: [FieldElement; 16] = core::array::from_fn(|_| FieldElement::one());
        table[1] = self.clone();
        for i in 2..16 {
            table[i] = &table[i - 1] * self;
        }

        let mut acc = FieldElement::one();
        let mut started = false;
        for &byte in exp.iter() {
            for &nibble in &[byte >> 4, byte & 0x0f] {
                if started {
                    acc = acc.square_rep(4);
                }
                if nibble != 0 {
                    acc = if started {
                        &acc * &table[nibble as usize]
                    } else {
                        table[nibble as usize].clone()
                    };
                    started = true;
                }
            }
        }
        acc
    }

    /// Multiplicative inverse without the non-zero precondition: returns 0 for 0.
    fn invert_or_zero(&self) -> Self {
        self.pow_const(&PM2_BYTES)
    }

    /// Get the multiplicative inverse
    ///
    /// Note that 0 doesn't have a multiplicative inverse and will result in a panic
    pub fn inverse(&self) -> Self {
        self.inverse_safegcd()
    }

    /// Get the multiplicative inverse
    ///
    /// Note that 0 doesn't have a multiplicative inverse and will result in a panic
    pub fn inverse_fermat(&self) -> Self {
        assert!(!self.is_zero());
        self.invert_or_zero()
    }

    /// Compute a square root 'x' of the field element such that x*x = self
    ///
    /// As p ≡ 3 (mod 4), the candidate root is `self^((p+1)/4)`. `None` is
    /// returned when `self` is not a quadratic residue.
    pub fn sqrt(&self) -> CtOption<Self> {
        let r = self.pow_const(&P14_BYTES);
        let r2 = &r * &r;
        CtOption::from((r2.ct_eq(self), r))
    }
}
fiat_field_sqrt_define!(FieldElement);

// ***********************************************************************
// Scalar field (order of the edwards448 base point)
// ***********************************************************************

fiat_field_montgomery_impl!(
    #[doc = "Element of the scalar field of prime order q = 2^446 - 13818066809895115352007386748515426880336692474882178609894547503885"]
    Scalar,
    446,
    ORDER_LIMBS,
    GM_LIMBS_SIZE,
    fiat_p448_scalar_non_montgomery_domain_field_element,
    fiat_p448_scalar_nonzero,
    fiat_p448_scalar_add,
    fiat_p448_scalar_sub,
    fiat_p448_scalar_mul,
    fiat_p448_scalar_square,
    fiat_p448_scalar_opp,
    fiat_p448_scalar_to_bytes,
    fiat_p448_scalar_from_bytes,
    fiat_p448_scalar_montgomery_domain_field_element,
    fiat_p448_scalar_to_montgomery,
    fiat_p448_scalar_from_montgomery,
    fiat_p448_scalar_selectznz,
    fiat_p448_scalar_msat,
    fiat_p448_scalar_divstep,
    fiat_p448_scalar_divstep_precomp,
    le
);

/// q - 2 (big-endian), the exponent for the Fermat scalar inversion
const ORDER_M2_BYTES: [u8; 56] = [
    0x3f, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0x7c, 0xca, 0x23, 0xe9,
    0xc4, 0x4e, 0xdb, 0x49, 0xae, 0xd6, 0x36, 0x90, 0x21, 0x6c, 0xc2, 0x72, 0x8d, 0xc5, 0x8f, 0x55,
    0x23, 0x78, 0xc2, 0x92, 0xab, 0x58, 0x44, 0xf1,
];

impl Scalar {
    /// Get the multiplicative inverse.
    ///
    /// Note that 0 doesn't have a multiplicative inverse and will result in a panic
    pub fn inverse(&self) -> Self {
        self.inverse_safegcd()
    }

    /// Get the multiplicative inverse, computed as `self^(q-2)` (Fermat) using a
    /// fixed 4-bit window over the constant exponent `q-2`.
    ///
    /// Note that 0 doesn't have a multiplicative inverse and will result in a panic.
    pub fn inverse_fermat(&self) -> Self {
        assert!(!self.is_zero());

        // table[i] = self^i for i in 0..16
        let mut table: [Scalar; 16] = core::array::from_fn(|_| Scalar::one());
        table[1] = self.clone();
        for i in 2..16 {
            table[i] = &table[i - 1] * self;
        }

        // MSB-first windowed square-and-multiply over the bytes of q-2; the
        // exponent is a public constant so the control flow leaks nothing.
        let mut acc = Scalar::one();
        let mut started = false;
        for &byte in ORDER_M2_BYTES.iter() {
            for &nibble in &[byte >> 4, byte & 0x0f] {
                if started {
                    acc = acc.square_rep(4);
                }
                if nibble != 0 {
                    acc = if started {
                        &acc * &table[nibble as usize]
                    } else {
                        table[nibble as usize].clone()
                    };
                    started = true;
                }
            }
        }
        acc
    }

    /// Reduce a little-endian integer of any (public) byte length modulo q.
    ///
    /// Unlike [`Self::init_from_wide_bytes_le`], which takes exactly twice
    /// [`Self::SIZE_BYTES`], the length is free: Ed448 (RFC 8032) reduces the
    /// 114-byte SHAKE256 digests modulo q, and its secret scalar is a 57-byte
    /// buffer.
    ///
    /// This runs in constant time with respect to the content of `bytes`.
    pub fn init_from_bytes_mod_order_le<const N: usize>(bytes: &[u8; N]) -> Self {
        if N == 0 {
            return Self::zero();
        }
        let mut be = *bytes;
        be.reverse();
        // Horner's method over digits of half a scalar (see
        // `init_from_wide_bytes_be`), leading with the short digit if any.
        let width = Self::WIDE_DIGIT_BYTES;
        let lead = match N % width {
            0 => width,
            rest => rest,
        };
        let mut acc = Self::from_wide_digit_be(&be[..lead]);
        let mut at = lead;
        while at < N {
            acc =
                &(&acc * &Self::WIDE_DIGIT_RADIX) + &Self::from_wide_digit_be(&be[at..at + width]);
            at += width;
        }
        acc
    }
}

// ***********************************************************************
// Curve448 Montgomery form: B y^2 = x^3 + A x^2 + x , with A = 156326, B = 1
// ***********************************************************************

const MONT_A_BYTES: [u8; 56] = [
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x02, 0x62, 0xa6,
];
const MONT_B_BYTES: [u8; 56] = [
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x01,
];
// (A + 2) / 4 = 39082
const MONT_A24_BYTES: [u8; 56] = [
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x98, 0xaa,
];
// Curve448 base point u-coordinate = 5
const MONT_GU_BYTES: [u8; 56] = [
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x05,
];

/// The Montgomery curve `y^2 = x^3 + 156326·x^2 + x` (curve448)
#[derive(Debug, Clone, Copy)]
pub struct Curve;

impl MontgomeryCurve for Curve {
    type FieldElement = FieldElement;
    const A: FieldElement = FieldElement::from_bytes_unchecked_be(&MONT_A_BYTES);
    const B: FieldElement = FieldElement::from_bytes_unchecked_be(&MONT_B_BYTES);
    const A24: FieldElement = FieldElement::from_bytes_unchecked_be(&MONT_A24_BYTES);
}
impl MontgomeryCurveB1 for Curve {}

// ***********************************************************************
// Montgomery x-only point and ladder (X448)
// ***********************************************************************

/// x-only point on the Montgomery curve, as its affine u-coordinate.
///
/// Only the x-coordinate is tracked; this representation supports the
/// differential (Montgomery) ladder but not general point addition.
///
/// The projective `(X:Z)` form the ladder works in stays internal to
/// [`ladder`]: a point handed back to a caller is always affine, so
/// [`MontgomeryPoint::u`] is free and a scalar multiplication costs exactly one
/// inversion, at the end of the ladder.
#[derive(Clone, Debug)]
pub struct MontgomeryPoint {
    u: FieldElement,
}

// As in `curve25519`, the ladder is written against the fiat-crypto
// loose/tight domains rather than through `FieldElement`'s operators:
// `carry_mul` and `carry_square` take *loose* inputs and every add/sub below
// feeds straight into one of them, so the `carry` the tight-only wrappers
// append to each add/sub is pure overhead here and is skipped.
//
// Unlike curve25519, the multiplication by `(A+2)/4 = 39082` stays a general
// field multiplication: the p448 backend carries no `carry_scmul_39082` yet.

type Tight = fiat_p448_tight_field_element;
type Loose = fiat_p448_loose_field_element;

const TIGHT_ZERO: Tight = fiat_p448_tight_field_element([0u64; FE_LIMBS_SIZE]);
const LOOSE_ZERO: Loose = fiat_p448_loose_field_element([0u64; FE_LIMBS_SIZE]);
const TIGHT_ONE: Tight = {
    let mut limbs = [0u64; FE_LIMBS_SIZE];
    limbs[0] = 1;
    fiat_p448_tight_field_element(limbs)
};

/// `a + b`: tight operands to a loose result.
#[inline(always)]
fn fe_add(a: &Tight, b: &Tight) -> Loose {
    let mut out = LOOSE_ZERO;
    fiat_p448_add(&mut out, a, b);
    out
}

/// `a - b`: tight operands to a loose result.
#[inline(always)]
fn fe_sub(a: &Tight, b: &Tight) -> Loose {
    let mut out = LOOSE_ZERO;
    fiat_p448_sub(&mut out, a, b);
    out
}

/// `a * b`: loose operands to a tight (carried) result.
#[inline(always)]
fn fe_mul(a: &Loose, b: &Loose) -> Tight {
    let mut out = TIGHT_ZERO;
    fiat_p448_carry_mul(&mut out, a, b);
    out
}

/// `a^2`: loose operand to a tight (carried) result.
#[inline(always)]
fn fe_square(a: &Loose) -> Tight {
    let mut out = TIGHT_ZERO;
    fiat_p448_carry_square(&mut out, a);
    out
}

/// Widen a tight element into the loose domain (a relabelling, not arithmetic).
#[inline(always)]
fn fe_relax(a: &Tight) -> Loose {
    let mut out = LOOSE_ZERO;
    fiat_p448_relax(&mut out, a);
    out
}

/// Constant-time conditional swap of two tight field elements.
#[inline(always)]
fn cswap(swap: fiat_p448_u1, a: &mut Tight, b: &mut Tight) {
    let mut na = [0u64; FE_LIMBS_SIZE];
    let mut nb = [0u64; FE_LIMBS_SIZE];
    fiat_p448_selectznz(&mut na, swap, &a.0, &b.0);
    fiat_p448_selectznz(&mut nb, swap, &b.0, &a.0);
    a.0 = na;
    b.0 = nb;
}

/// Constant-time Montgomery ladder: returns the projective `(X:Z)` of `k · P`,
/// where `P` is the affine u-coordinate `base_u` and `k` is the big-endian
/// scalar `k_be`.
///
/// The inversion turning `(X:Z)` into an affine u is left to the caller, so the
/// intermediate results of a chain of ladders never round-trip through it.
fn ladder(base_u: &FieldElement, k_be: &[u8]) -> (FieldElement, FieldElement) {
    let a24_tight = <Curve as MontgomeryCurve>::A24;
    let a24 = fe_relax(&a24_tight.0);
    let x1 = fe_relax(&base_u.0);
    let mut x2 = TIGHT_ONE;
    let mut z2 = TIGHT_ZERO;
    let mut x3 = base_u.0;
    let mut z3 = TIGHT_ONE;
    // the bit consumed by the previous iteration; the two running points are
    // swapped whenever the current bit differs from it
    let mut prev = 0u8;

    for &byte in k_be.iter() {
        for i in (0..8).rev() {
            let bit = (byte >> i) & 1;
            let sw = prev ^ bit;
            cswap(sw, &mut x2, &mut x3);
            cswap(sw, &mut z2, &mut z3);
            prev = bit;

            // differential add-and-double
            let a = fe_add(&x2, &z2);
            let aa = fe_square(&a);
            let b = fe_sub(&x2, &z2);
            let bb = fe_square(&b);
            let e = fe_sub(&aa, &bb);
            let c = fe_add(&x3, &z3);
            let d = fe_sub(&x3, &z3);
            let da = fe_mul(&d, &a);
            let cb = fe_mul(&c, &b);
            x3 = fe_square(&fe_add(&da, &cb));
            z3 = fe_mul(&x1, &fe_relax(&fe_square(&fe_sub(&da, &cb))));
            x2 = fe_mul(&fe_relax(&aa), &fe_relax(&bb));
            z2 = fe_mul(&e, &fe_add(&bb, &fe_mul(&a24, &e)));
        }
    }
    cswap(prev, &mut x2, &mut x3);
    cswap(prev, &mut z2, &mut z3);

    (FieldElement(x2), FieldElement(z2))
}

impl MontgomeryPoint {
    /// Base point with u-coordinate 5
    pub const GENERATOR: Self = MontgomeryPoint {
        u: FieldElement::from_bytes_unchecked_be(&MONT_GU_BYTES),
    };

    /// Build an x-only point from its affine u-coordinate
    pub fn from_u(u: &FieldElement) -> Self {
        MontgomeryPoint { u: u.clone() }
    }

    /// Return the affine u-coordinate (0 if this is the point at infinity)
    pub fn u(&self) -> FieldElement {
        self.u.clone()
    }

    /// Scalar multiplication by a big-endian scalar using the Montgomery ladder.
    pub fn scale_bytes(&self, k_be: &[u8]) -> Self {
        let (x, z) = ladder(&self.u, k_be);
        MontgomeryPoint {
            u: &x * &z.invert_or_zero(),
        }
    }
}

impl PartialEq for MontgomeryPoint {
    fn eq(&self, other: &Self) -> bool {
        self.u.ct_eq(&other.u).is_true()
    }
}
impl Eq for MontgomeryPoint {}

#[cfg(test)]
mod tests {
    mod fe {
        use super::super::FieldElement;
        use crate::{fiat_field_sqrt_unittest, fiat_field_unittest};
        fiat_field_unittest!(FieldElement);
        crate::fiat_field_safegcd_unittest!(FieldElement);
        fiat_field_sqrt_unittest!(FieldElement);
    }

    mod sc {
        use super::super::Scalar;
        use crate::fiat_field_unittest;
        fiat_field_unittest!(Scalar);
        crate::fiat_field_safegcd_unittest!(Scalar);

        // q - 1, little-endian
        fn order_m1_le() -> [u8; 56] {
            let mut le = super::super::ORDER_M2_BYTES;
            le.reverse();
            le[0] += 1;
            le
        }

        #[test]
        fn order_wraps() {
            // -1 encodes as q - 1, and ℓ - 1 + 1 wraps to zero
            assert_eq!((-&Scalar::one()).to_bytes_le(), order_m1_le());
            let m1 = Scalar::from_bytes_le(&order_m1_le()).expect("q - 1 is canonical");
            assert!((&m1 + &Scalar::one()).is_zero());
            // q itself is not a canonical encoding
            let mut l = order_m1_le();
            l[0] += 1;
            assert!(Scalar::from_bytes_le(&l).is_none());
        }

        #[test]
        fn fermat_matches_safegcd() {
            for k in [1u64, 2, 3, 0xdead_beef, u64::MAX] {
                let s = Scalar::from_u64(k);
                assert_eq!(s.inverse_fermat(), s.inverse_safegcd());
                assert_eq!(&s * &s.inverse(), Scalar::one());
            }
            let m1 = -&Scalar::one();
            assert_eq!(m1.inverse_fermat(), m1);
        }

        #[test]
        fn mod_order_matches_wide() {
            let wide: [u8; 112] =
                core::array::from_fn(|i| (i as u8).wrapping_mul(13).wrapping_add(1));
            assert_eq!(
                Scalar::init_from_bytes_mod_order_le(&wide),
                Scalar::init_from_wide_bytes_le(wide)
            );
            let short: [u8; 9] = [5, 0, 0, 0, 0, 0, 0, 0, 1];
            assert_eq!(
                Scalar::init_from_bytes_mod_order_le(&short),
                &Scalar::from_u64(5) + &Scalar::from_u64(1 << 32).square()
            );
            assert!(Scalar::init_from_bytes_mod_order_le(&[0u8; 0]).is_zero());
            assert!(Scalar::init_from_bytes_mod_order_le(&[0u8; 114]).is_zero());
        }

        #[test]
        fn mod_order_114_bytes() {
            // reference values computed with python big integers
            let input: [u8; 114] =
                core::array::from_fn(|i| (i as u8).wrapping_mul(7).wrapping_add(3));
            let expected: [u8; 56] = [
                0xd2, 0x23, 0xe9, 0xb4, 0xe9, 0x31, 0xc9, 0xa7, 0xd0, 0x39, 0x0c, 0x1c, 0x6f, 0x99,
                0xed, 0x67, 0xdd, 0x26, 0x49, 0x81, 0xb2, 0xb3, 0x0c, 0x07, 0x6f, 0x76, 0x31, 0xd0,
                0x04, 0x4c, 0x3b, 0xbe, 0xb2, 0x2b, 0x54, 0x63, 0xc6, 0x88, 0x19, 0x21, 0xa2, 0x16,
                0x2e, 0x9d, 0x33, 0xab, 0xe8, 0x78, 0xfb, 0x4d, 0xc7, 0x8f, 0xe8, 0x8b, 0xb8, 0x33,
            ];
            assert_eq!(
                Scalar::init_from_bytes_mod_order_le(&input).to_bytes_le(),
                expected
            );

            // (2^912 - 1) mod q
            let expected_ff: [u8; 56] = [
                0x81, 0xde, 0xe7, 0x31, 0xa9, 0x3f, 0x88, 0x11, 0x2e, 0x1d, 0xad, 0x87, 0x07, 0x16,
                0x0f, 0x80, 0x29, 0x3e, 0xa6, 0x37, 0xfb, 0x19, 0xe3, 0x20, 0xc5, 0xb6, 0x24, 0xbb,
                0x85, 0xc9, 0x72, 0xcf, 0x17, 0xae, 0x44, 0x7c, 0xc4, 0xa3, 0x4b, 0xc1, 0x9c, 0x1a,
                0xaf, 0x70, 0xd0, 0xe4, 0xb7, 0xbc, 0x52, 0x20, 0x29, 0xb7, 0x23, 0xf8, 0x39, 0x29,
            ];
            assert_eq!(
                Scalar::init_from_bytes_mod_order_le(&[0xffu8; 114]).to_bytes_le(),
                expected_ff
            );
        }
    }

    mod curve {
        use super::super::*;

        fn fe_be(bytes: &[u8; 56]) -> FieldElement {
            FieldElement::from_bytes_be(bytes).expect("valid field element")
        }

        #[test]
        fn base_point_on_curve() {
            // v^2 = u^3 + A·u^2 + u must be a quadratic residue for u = 5
            let u = fe_be(&super::super::MONT_GU_BYTES);
            let a = <Curve as MontgomeryCurve>::A;
            let vv = &(&(&u.square() * &u) + &(&a * &u.square())) + &u;
            assert!(vv.sqrt().into_option().is_some(), "base u=5 not on curve");
        }

        #[test]
        fn ladder_by_one_is_identity_on_u() {
            let g = MontgomeryPoint::GENERATOR;
            assert_eq!(g.scale_bytes(&[1]).u(), fe_be(&super::super::MONT_GU_BYTES));
        }

        #[test]
        fn ladder_diffie_hellman_commutes() {
            // [a]([b]G) == [b]([a]G) — the core DH property of the ladder
            let g = MontgomeryPoint::GENERATOR;
            let a: [u8; 56] = core::array::from_fn(|i| (i as u8).wrapping_mul(7).wrapping_add(3));
            let b: [u8; 56] = core::array::from_fn(|i| (i as u8).wrapping_mul(5).wrapping_add(9));
            let ab = MontgomeryPoint::from_u(&g.scale_bytes(&b).u()).scale_bytes(&a);
            let ba = MontgomeryPoint::from_u(&g.scale_bytes(&a).u()).scale_bytes(&b);
            assert_eq!(ab.u(), ba.u());
        }

        #[test]
        fn field_inverse_and_sqrt() {
            let x = FieldElement::from_u64(123456789);
            assert_eq!(&x * &x.inverse(), FieldElement::one());
            let sq = x.square();
            let r = sq.sqrt().into_option().expect("square is a residue");
            assert_eq!(&r * &r, sq);
        }
    }
}
