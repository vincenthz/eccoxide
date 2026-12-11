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
//! * [`Point`]: a point on the Edwards curve edwards448
//!   `x^2 + y^2 = 1 + d·x^2·y^2` (with d = -39081), the group of Ed448
//!   (RFC 8032), of order `4·q`
//!
//! The two curves are related by the 4-isogeny of RFC 7748 section 4.2 (see
//! [`Point::to_montgomery`]), not by a birational map as curve25519 and
//! edwards25519 are.
//!
//! The base field uses the fiat-crypto unsaturated-solinas backend and the
//! scalar field the word-by-word Montgomery one, in the same fashion as the
//! curves in [`crate::curve::sec2`]. Like curve25519, the wire byte order is
//! little-endian.
//!
//! Note: X448 multiplies by the clamped scalar integer directly (not reduced
//! modulo the group order), so it consumes raw scalar bytes rather than a
//! [`Scalar`].

use crate::curve::edwards::{EdwardsCurve, EdwardsCurveA1};
use crate::curve::fiat::p448_scalar_64::*;
use crate::curve::fiat::p448_solinas_64::*;
use crate::curve::field::{Field, FieldSqrt, Sign};
use crate::curve::montgomery::{MontgomeryCurve, MontgomeryCurveB1};
use crate::curve::wnaf::Wnaf;
use crate::mp::ct::{Choice, CtEqual, CtOption, CtSelect, CtZero};
#[cfg(feature = "table")]
use crate::params::curve448::{
    COMB_DIGITS, COMB_TABLE, COMB_WINDOWS, WNAF_BASE_TABLE, WNAF_BASE_W,
};
use crate::{fiat_field_montgomery_impl, fiat_field_solinas_impl, fiat_field_sqrt_define};
use core::ops::{Add, Mul, Neg, Sub};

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

// The multiplication and squaring of the base field: the fiat-crypto
// routines, or with the `curve448-optimised` feature the hand-written
// Karatsuba ones of the `karatsuba` module, which keep the same contract.
#[cfg(feature = "curve448-optimised")]
mod karatsuba;
#[cfg(not(feature = "curve448-optimised"))]
use crate::curve::fiat::p448_solinas_64::{
    fiat_p448_carry_mul as p448_carry_mul, fiat_p448_carry_square as p448_carry_square,
};
#[cfg(feature = "curve448-optimised")]
use karatsuba::{carry_mul as p448_carry_mul, carry_square as p448_carry_square};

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
    p448_carry_mul(out, &a_relaxed, &b_relaxed);
}

const fn fiat_p448_square_tight(
    out: &mut fiat_p448_tight_field_element,
    a: &fiat_p448_tight_field_element,
) {
    let mut loose = fiat_p448_loose_field_element([0u64; FE_LIMBS_SIZE]);
    fiat_p448_relax(&mut loose, a);
    p448_carry_square(out, &loose);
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

impl FieldElement {
    /// `self^(2^n)`: `n` squarings, kept in registers from one to the next
    /// (see `karatsuba::square_n`).
    #[cfg(feature = "curve448-optimised")]
    fn square_n(&self, n: usize) -> Self {
        FieldElement(karatsuba::square_n(&self.0, n))
    }

    /// `self^(2^n)`: `n` squarings.
    #[cfg(not(feature = "curve448-optimised"))]
    fn square_n(&self, n: usize) -> Self {
        self.square_rep(n)
    }

    /// `self^(2^n) * other`: `n` squarings and one multiplication, the step of
    /// the addition chains below.
    fn square_rep_mul(&self, n: usize, other: &FieldElement) -> Self {
        &self.square_n(n) * other
    }

    /// `self^((p-3)/4)`, the exponentiation behind [`Self::sqrt_div`],
    /// [`Self::sqrt`] and [`Self::inverse_fermat`].
    ///
    /// `(p-3)/4 = 2^446 - 2^222 - 1` is 223 one bits, a zero and 222 one bits,
    /// so writing `t_k = self^(2^k - 1)`, the result is `t_223^(2^223) * t_222`,
    /// with `t_{a+b} = t_a^(2^b) * t_b` building up the `t_k`:
    /// 445 squarings and 12 multiplications.
    fn pow_p34(&self) -> Self {
        let t1 = self;
        let t2 = t1.square_rep_mul(1, t1);
        let t3 = t2.square_rep_mul(1, t1);
        let t6 = t3.square_rep_mul(3, &t3);
        let t12 = t6.square_rep_mul(6, &t6);
        let t24 = t12.square_rep_mul(12, &t12);
        let t27 = t24.square_rep_mul(3, &t3);
        let t54 = t27.square_rep_mul(27, &t27);
        let t108 = t54.square_rep_mul(54, &t54);
        let t111 = t108.square_rep_mul(3, &t3);
        let t222 = t111.square_rep_mul(111, &t111);
        let t223 = t222.square_rep_mul(1, t1);
        t223.square_rep_mul(223, &t222)
    }

    /// Multiplicative inverse without the non-zero precondition: returns 0 for
    /// 0, in constant time (the safegcd inversion, faster than the Fermat
    /// exponentiation).
    fn invert_or_zero(&self) -> Self {
        self.inverse_safegcd_or_zero()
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
    ///
    /// `self^(p-2)`, with `p - 2 = 4 * (p-3)/4 + 1`: the `(p-3)/4` power, two
    /// squarings and a multiplication.
    pub fn inverse_fermat(&self) -> Self {
        assert!(!self.is_zero());
        self.pow_p34().square_rep_mul(2, self)
    }

    /// Compute a square root 'x' of the field element such that x*x = self
    ///
    /// As p ≡ 3 (mod 4), the candidate root is `self^((p+1)/4)`, which is
    /// `self * self^((p-3)/4)`. `None` is returned when `self` is not a
    /// quadratic residue.
    pub fn sqrt(&self) -> CtOption<Self> {
        let r = self * &self.pow_p34();
        let r2 = &r * &r;
        CtOption::from((r2.ct_eq(self), r))
    }

    /// A square root of `u / v`, or `None` when `u / v` is not a square.
    ///
    /// As in RFC 8032 section 5.2.3, the candidate `x = u^3·v·(u^5·v^3)^((p-3)/4)`
    /// costs a single exponentiation and no inversion; it is a root of `u / v`
    /// exactly when `v·x^2 = u`. A zero `u` yields 0, a zero `v` (with a
    /// non-zero `u`) `None`.
    pub(crate) fn sqrt_div(u: &FieldElement, v: &FieldElement) -> CtOption<FieldElement> {
        let uv = u * v;
        let u3v = &u.square() * &uv;
        let u5v3 = &u3v * &uv.square();
        let x = &u3v * &u5v3.pow_p34();
        let check = v * &x.square();
        CtOption::from((check.ct_eq(u), x))
    }

    /// Constant-time parity of the canonical (fully reduced) value: the sign
    /// bit of the x-coordinate in the RFC 8032 point encoding.
    ///
    /// Unlike [`Self::sign`], which reads the low bit of the first unsaturated
    /// limb, this reduces first, so it is also correct when the internal
    /// representation is not the canonical one.
    pub(crate) fn is_odd(&self) -> Choice {
        Choice((self.to_bytes_le()[0] & 1) as u64)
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
// append to each add/sub is pure overhead here and is skipped. The
// multiplication by `(A+2)/4 = 39082` uses the dedicated small-constant
// routine `carry_scmul_39082` instead of a general field multiplication.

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
    p448_carry_mul(&mut out, a, b);
    out
}

/// `a^2`: loose operand to a tight (carried) result.
#[inline(always)]
fn fe_square(a: &Loose) -> Tight {
    let mut out = TIGHT_ZERO;
    p448_carry_square(&mut out, a);
    out
}

/// `39082 * a`, i.e. `A24 * a`: loose operand to a tight (carried) result.
///
/// The backend hardcodes the constant; `ladder_a24_matches_curve_parameter` in
/// the tests below pins it to [`MontgomeryCurve::A24`].
#[inline(always)]
fn fe_mul_a24(a: &Loose) -> Tight {
    let mut out = TIGHT_ZERO;
    fiat_p448_carry_scmul_39082(&mut out, a);
    out
}

/// Widen a tight element into the loose domain (a relabelling, not arithmetic).
#[inline(always)]
fn fe_relax(a: &Tight) -> Loose {
    let mut out = LOOSE_ZERO;
    fiat_p448_relax(&mut out, a);
    out
}

impl FieldElement {
    /// `-d * self`, that is `39081 * self`, with the dedicated small-constant
    /// routine `carry_scmul_39081` rather than a general multiplication by
    /// [`EdCurve::D`] (`d = -39081`); `mul_neg_d_matches_curve_parameter` in
    /// the tests pins the constant.
    #[inline]
    fn mul_neg_d(&self) -> FieldElement {
        let mut out = TIGHT_ZERO;
        fiat_p448_carry_scmul_39081(&mut out, &fe_relax(&self.0));
        FieldElement(out)
    }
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
            z2 = fe_mul(&e, &fe_add(&bb, &fe_mul_a24(&e)));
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

    /// Scalar multiplication by a [`Scalar`] using the Montgomery ladder.
    pub fn scale(&self, k: &Scalar) -> Self {
        self.scale_bytes(&k.to_bytes_be())
    }
}

impl PartialEq for MontgomeryPoint {
    fn eq(&self, other: &Self) -> bool {
        self.u.ct_eq(&other.u).is_true()
    }
}
impl Eq for MontgomeryPoint {}

impl<'a, 'b> Mul<&'b Scalar> for &'a MontgomeryPoint {
    type Output = MontgomeryPoint;
    fn mul(self, k: &'b Scalar) -> MontgomeryPoint {
        self.scale(k)
    }
}

// ***********************************************************************
// edwards448: x^2 + y^2 = 1 + d x^2 y^2 , with d = -39081
// ***********************************************************************

const ED_A_BYTES: [u8; 56] = MONT_B_BYTES; // a = 1
const ED_D_BYTES: [u8; 56] = [
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xfe, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0x67, 0x56,
];
// 2 * d
const ED_D2_BYTES: [u8; 56] = [
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xfe, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xfe, 0xce, 0xad,
];
// Edwards base point coordinates (RFC 8032 section 5.2)
const ED_GX_BYTES: [u8; 56] = [
    0x4f, 0x19, 0x70, 0xc6, 0x6b, 0xed, 0x0d, 0xed, 0x22, 0x1d, 0x15, 0xa6, 0x22, 0xbf, 0x36, 0xda,
    0x9e, 0x14, 0x65, 0x70, 0x47, 0x0f, 0x17, 0x67, 0xea, 0x6d, 0xe3, 0x24, 0xa3, 0xd3, 0xa4, 0x64,
    0x12, 0xae, 0x1a, 0xf7, 0x2a, 0xb6, 0x65, 0x11, 0x43, 0x3b, 0x80, 0xe1, 0x8b, 0x00, 0x93, 0x8e,
    0x26, 0x26, 0xa8, 0x2b, 0xc7, 0x0c, 0xc0, 0x5e,
];
const ED_GY_BYTES: [u8; 56] = [
    0x69, 0x3f, 0x46, 0x71, 0x6e, 0xb6, 0xbc, 0x24, 0x88, 0x76, 0x20, 0x37, 0x56, 0xc9, 0xc7, 0x62,
    0x4b, 0xea, 0x73, 0x73, 0x6c, 0xa3, 0x98, 0x40, 0x87, 0x78, 0x9c, 0x1e, 0x05, 0xa0, 0xc2, 0xd7,
    0x3a, 0xd3, 0xff, 0x1c, 0xe6, 0x7c, 0x39, 0xc4, 0xfd, 0xbd, 0x13, 0x2c, 0x4e, 0xd7, 0xc8, 0xad,
    0x98, 0x08, 0x79, 0x5b, 0xf2, 0x30, 0xfa, 0x14,
];
// Edwards base point extended T = GX * GY
const ED_GT_BYTES: [u8; 56] = [
    0xc7, 0x5e, 0xb5, 0x8a, 0xee, 0x22, 0x1c, 0x6c, 0xce, 0xc3, 0x9d, 0x2d, 0x50, 0x8d, 0x91, 0xc9,
    0xc5, 0x05, 0x6a, 0x18, 0x3f, 0x84, 0x51, 0xd2, 0x60, 0xd7, 0x16, 0x67, 0xe2, 0x35, 0x6d, 0x58,
    0xf1, 0x79, 0xde, 0x90, 0xb5, 0xb2, 0x7d, 0xa1, 0xf7, 0x8f, 0xa0, 0x7d, 0x85, 0x66, 0x2d, 0x1d,
    0xeb, 0x06, 0x62, 0x4e, 0x82, 0xaf, 0x95, 0xf3,
];

/// q, the order of the base point (big-endian), from [`ORDER_LIMBS`]
const ORDER_BYTES: [u8; 56] = {
    let mut out = [0u8; 56];
    let mut i = 0;
    while i < 56 {
        out[i] = (ORDER_LIMBS[i / 8] >> (8 * (7 - i % 8))) as u8;
        i += 1;
    }
    out
};

/// The Edwards curve `x^2 + y^2 = 1 - 39081·x^2·y^2` (edwards448)
#[derive(Debug, Clone, Copy)]
pub struct EdCurve;

impl EdwardsCurve for EdCurve {
    type FieldElement = FieldElement;
    const A: FieldElement = FieldElement::from_bytes_unchecked_be(&ED_A_BYTES);
    const D: FieldElement = FieldElement::from_bytes_unchecked_be(&ED_D_BYTES);
    const D2: FieldElement = FieldElement::from_bytes_unchecked_be(&ED_D2_BYTES);
}
impl EdwardsCurveA1 for EdCurve {}

/// Point on the Edwards curve edwards448, in extended homogeneous coordinates
/// `(X:Y:Z:T)` with `x = X/Z`, `y = Y/Z` and `T = XY/Z`.
///
/// The group law is the unified addition of Hisil, Wong, Carter and Dawson
/// ("Twisted Edwards curves revisited", 2008) for `a = 1`, which is complete
/// since `a = 1` is a square and `d = -39081` is not: there are no exceptional
/// cases, doubling and the 4-torsion included.
///
/// The curve group has order `4·q`, so a point is not necessarily in the
/// prime-order subgroup generated by [`Point::GENERATOR`]; see
/// [`Point::is_torsion_free`], [`Point::is_small_order`] and
/// [`Point::mul_by_cofactor`].
#[derive(Clone, Debug)]
pub struct Point {
    x: FieldElement,
    y: FieldElement,
    z: FieldElement,
    t: FieldElement,
}

/// The four products `(E, F, G, H)` of the `a = 1` doubling formula applied to
/// the projective coordinates `(X, Y, Z)`:
///
/// ```text
/// E = 2*X*Y                F = X^2 + Y^2 - 2*Z^2
/// G = X^2 + Y^2            H = X^2 - Y^2
/// ```
///
/// The doubled point is `(E*F : G*H : F*G)` in projective coordinates, with the
/// extended coordinate `T = E*H`. The doubling formula itself never reads `T`.
fn double_parts(
    x: &FieldElement,
    y: &FieldElement,
    z: &FieldElement,
) -> (FieldElement, FieldElement, FieldElement, FieldElement) {
    let xx = x.square();
    let yy = y.square();
    let zz2 = z.square().double(); // 2*Z^2
    let g = &xx + &yy;
    let h = &xx - &yy;
    let e = &(x + y).square() - &g; // (X+Y)^2 - (X^2 + Y^2) = 2*X*Y
    let f = &g - &zz2;
    (e, f, g, h)
}

/// Width of the wNAF recoding of the variable-time scalar multiplications.
const WNAF_W: u32 = 5;

/// Number of odd multiples `1P, 3P, …, (2^(WNAF_W-1) - 1)P` a width-[`WNAF_W`]
/// recoding reads.
const WNAF_LEN: usize = 1 << (WNAF_W - 2);

/// Odd multiples `P, 3P, 5P, …` of `p`, for the wNAF digits.
fn odd_multiples(p: &Point) -> [Point; WNAF_LEN] {
    let p2 = p.double();
    let mut table = [Point::IDENTITY; WNAF_LEN];
    table[0] = p.clone();
    for i in 1..WNAF_LEN {
        table[i] = &table[i - 1] + &p2;
    }
    table
}

/// Add `digit * P` to `q`, where `table` holds the odd multiples of `P` and
/// `digit` is a non-zero wNAF digit.
#[inline]
fn add_wnaf_multiple(q: &Point, table: &[Point; WNAF_LEN], digit: i8) -> Point {
    let entry = &table[(digit.unsigned_abs() >> 1) as usize];
    if digit > 0 {
        q.add(entry)
    } else {
        q.add(&entry.negate())
    }
}

/// A point with `Z = 1` in the form the complete `a = 1` addition reads from
/// its right-hand operand: the affine `x` and `y`, and `d*x*y` (the curve
/// constant times `T`), which saves [`Point::add_cached_affine`] the
/// multiplications by `Z2` and by `d`.
///
/// Unlike the edwards25519 "niels" form, `y - x` and `y + x` would not do:
/// for `a = 1` the addition needs `X1*x2` and `Y1*y2` apart, as their
/// difference.
///
/// The generator tables (with the `table` feature) and [`PrecomputedPoint`]
/// hold their entries in this form.
#[derive(Clone)]
struct CachedPointAffine {
    x: FieldElement,
    y: FieldElement,
    td: FieldElement,
}

impl CachedPointAffine {
    /// The neutral element `(0, 1)`, with `d*x*y` zero.
    const IDENTITY: Self = CachedPointAffine {
        x: FieldElement::zero(),
        y: FieldElement::one(),
        td: FieldElement::zero(),
    };

    /// The cached form of the affine point `(x, y)`, the shape the table is
    /// generated in, for the tests to reach the formula without it.
    #[cfg(test)]
    fn from_affine(x: &FieldElement, y: &FieldElement) -> Self {
        CachedPointAffine {
            x: x.clone(),
            y: y.clone(),
            td: &EdCurve::D * &(x * y),
        }
    }

    /// Select between this point and its opposite in constant time: negating
    /// a point negates `x` and `d*x*y`.
    #[cfg(feature = "table")]
    fn ct_negate(&self, negate: Choice) -> Self {
        CachedPointAffine {
            x: FieldElement::ct_select(negate, &-&self.x, &self.x),
            y: self.y.clone(),
            td: FieldElement::ct_select(negate, &-&self.td, &self.td),
        }
    }
}

#[cfg(feature = "table")]
impl CtSelect for CachedPointAffine {
    fn ct_select(cond: Choice, a: &Self, b: &Self) -> Self {
        CachedPointAffine {
            x: FieldElement::ct_select(cond, &a.x, &b.x),
            y: FieldElement::ct_select(cond, &a.y, &b.y),
            td: FieldElement::ct_select(cond, &a.td, &b.td),
        }
    }
    fn ct_assign(&mut self, cond: Choice, other: &Self) {
        *self = Self::ct_select(cond, other, self);
    }
}

/// Recode a scalar into the [`COMB_WINDOWS`] signed 4-bit digits the comb
/// reads, so that `sum(digits[i] * 16^i) == k` with every digit in `-8..=7`.
///
/// A negative digit reuses the table entry of its magnitude, negated, which
/// halves the window the lookup has to scan. The carries are propagated
/// without branching on the (secret) scalar. A scalar is below `q < 2^446`,
/// so its top digit is at most 3 and stays in range with the carry.
#[cfg(feature = "table")]
fn signed_comb_digits(k: &Scalar) -> [i8; COMB_WINDOWS] {
    let bytes = k.to_bytes_le();
    let mut digits = [0i8; COMB_WINDOWS];
    for (i, digit) in digits.iter_mut().enumerate() {
        let byte = bytes[i / 2];
        *digit = (if i % 2 == 0 { byte & 0x0f } else { byte >> 4 }) as i8;
    }
    for i in 0..COMB_WINDOWS - 1 {
        // a digit above 7 borrows 16 from the next one
        let carry = (digits[i] + 8) >> 4;
        digits[i] -= carry << 4;
        digits[i + 1] += carry;
    }
    digits
}

/// Signed window width of the wNAF recoding of the generator's scalar: the
/// width of the generated [`WNAF_BASE_TABLE`], which costs nothing to use, so
/// it is wider than [`WNAF_W`], one non-zero digit in 9 instead of one in 6.
#[cfg(feature = "table")]
const WNAF_W_BASE: u32 = WNAF_BASE_W;

/// Signed window width of the wNAF recoding of the generator's scalar. Without
/// the `table` feature there is no generated table to read, so the generator
/// is treated like any other base and its odd multiples are computed per
/// multiplication.
#[cfg(not(feature = "table"))]
const WNAF_W_BASE: u32 = WNAF_W;

/// Number of odd multiples `1B, 3B, …, (2^(WNAF_W_BASE-1) - 1)B` of the
/// generator a width-[`WNAF_W_BASE`] recoding reads.
#[cfg(feature = "table")]
const WNAF_LEN_BASE: usize = 1 << (WNAF_W_BASE - 2);

/// The generated [`WNAF_BASE_TABLE`] decoded at compile time: using it is a
/// plain indexing, with no initialisation on the way.
#[cfg(feature = "table")]
static GENERATOR_WNAF: [CachedPointAffine; WNAF_LEN_BASE] = {
    // `[CONST; N]` initialises an array of a non-`Copy` type from a constant
    let mut table = [CachedPointAffine::IDENTITY; WNAF_LEN_BASE];
    let mut i = 0;
    while i < WNAF_LEN_BASE {
        let (x, y, td) = &WNAF_BASE_TABLE[i];
        table[i] = CachedPointAffine {
            x: FieldElement::from_bytes_unchecked_le(x),
            y: FieldElement::from_bytes_unchecked_le(y),
            td: FieldElement::from_bytes_unchecked_le(td),
        };
        i += 1;
    }
    table
};

/// Add `digit * B` to `q`, where `table` holds the odd multiples of `B` in
/// affine cached form and `digit` is a non-zero wNAF digit.
#[inline]
fn add_wnaf_multiple_affine(q: &Point, table: &[CachedPointAffine], digit: i8) -> Point {
    let entry = &table[(digit.unsigned_abs() >> 1) as usize];
    if digit > 0 {
        q.add_cached_affine(entry)
    } else {
        q.sub_cached_affine(entry)
    }
}

/// Signed window width used with a [`PrecomputedPoint`] table: built once and
/// reused, it can afford a wider window than [`WNAF_W`], one non-zero digit
/// in 8 instead of one in 6, for `2^5 = 32` stored points.
const WNAF_W_PRECOMP: u32 = 7;

/// Number of odd multiples a width-[`WNAF_W_PRECOMP`] recoding reads.
const WNAF_LEN_PRECOMP: usize = 1 << (WNAF_W_PRECOMP - 2);

/// The odd multiples `P, 3P, 5P, …` of `p` in affine cached form.
///
/// The multiples are computed in projective coordinates, then normalised to
/// `Z = 1` together with a single field inversion (Montgomery's trick), which
/// is worth it for a table built once and read many times.
fn odd_multiples_affine<const N: usize>(p: &Point) -> [CachedPointAffine; N] {
    const ONE: FieldElement = FieldElement::one();

    let p2 = p.double();
    let mut points = [Point::IDENTITY; N];
    let mut cur = p.clone();
    for (i, slot) in points.iter_mut().enumerate() {
        if i > 0 {
            cur = &cur + &p2;
        }
        *slot = cur.clone();
    }

    // prefix[i] = Z_0 * … * Z_i (no Z is ever zero: the formulas are complete)
    let mut prefix = [ONE; N];
    let mut acc = ONE;
    for (point, slot) in points.iter().zip(prefix.iter_mut()) {
        acc = &acc * &point.z;
        *slot = acc.clone();
    }

    // walking down from the top, `running` is `1 / (Z_0 * … * Z_i)`: the
    // inverse of `Z_i` alone is it times the prefix below, and multiplying
    // `Z_i` back in leaves the running inverse of the next one down
    let mut running = acc.inverse();
    let mut table = [CachedPointAffine::IDENTITY; N];
    for i in (0..N).rev() {
        let z_inv = if i == 0 {
            running.clone()
        } else {
            &running * &prefix[i - 1]
        };
        running = &running * &points[i].z;
        let x = &points[i].x * &z_inv;
        let y = &points[i].y * &z_inv;
        let td = -&(&x * &y).mul_neg_d();
        table[i] = CachedPointAffine { x, y, td };
    }
    table
}

/// Variable-time `k * P` from the width-`w` recoding of `k`, where `add_digit`
/// adds `digit * P` to a point for a non-zero digit.
fn scale_wnaf_vartime(k: &Scalar, w: u32, add_digit: impl Fn(&Point, i8) -> Point) -> Point {
    let naf = Wnaf::new(&k.to_bytes_be(), w);

    // `pending` counts the doublings a run of zero digits has accumulated,
    // applied in one go so that only the last of them computes `T`
    let mut q = Point::IDENTITY;
    let mut pending = 0;
    for i in (0..naf.len()).rev() {
        pending += 1;
        let digit = naf.digit(i);
        if digit != 0 {
            q = add_digit(&q.double_repeat(pending), digit);
            pending = 0;
        }
    }
    if pending > 0 {
        q = q.double_repeat(pending);
    }
    q
}

/// Variable-time `s * B + k * P`, `B` the generator, from the width-`k_w`
/// recoding of `k`, where `add_k_digit` adds `digit * P` to a point for a
/// non-zero digit.
///
/// With the `table` feature the multiples of `B` come from the generated
/// width-8 table, otherwise they are computed for a width 5.
fn double_scalar_mul_base_wnaf_vartime(
    s: &Scalar,
    k: &Scalar,
    k_w: u32,
    add_k_digit: impl Fn(&Point, i8) -> Point,
) -> Point {
    let s_naf = Wnaf::new(&s.to_bytes_be(), WNAF_W_BASE);
    let k_naf = Wnaf::new(&k.to_bytes_be(), k_w);
    #[cfg(feature = "table")]
    let add_base = |q: &Point, digit| add_wnaf_multiple_affine(q, &GENERATOR_WNAF, digit);
    #[cfg(not(feature = "table"))]
    let base_table = odd_multiples(&Point::GENERATOR);
    #[cfg(not(feature = "table"))]
    let add_base = |q: &Point, digit| add_wnaf_multiple(q, &base_table, digit);

    let mut q = Point::IDENTITY;
    let mut pending = 0;
    for i in (0..core::cmp::max(s_naf.len(), k_naf.len())).rev() {
        pending += 1;
        let (s_digit, k_digit) = (s_naf.digit(i), k_naf.digit(i));
        if s_digit == 0 && k_digit == 0 {
            continue;
        }
        q = q.double_repeat(pending);
        pending = 0;
        if s_digit != 0 {
            q = add_base(&q, s_digit);
        }
        if k_digit != 0 {
            q = add_k_digit(&q, k_digit);
        }
    }
    if pending > 0 {
        q = q.double_repeat(pending);
    }
    q
}

/// The fixed-base comb table for the generator, decoded at compile time from
/// the statically embedded [`COMB_TABLE`] (generated by `sage/comb.sage`).
///
/// `COMB_TABLE[i][d]` holds `(d + 1) · 16^i · B`, so the window of digit
/// position `i` covers the magnitudes `1..=COMB_DIGITS`, and
/// [`Point::select_from_table`] answers a zero digit with the identity.
#[cfg(feature = "table")]
fn generator_comb() -> &'static [[CachedPointAffine; COMB_DIGITS]; COMB_WINDOWS] {
    static V: [[CachedPointAffine; COMB_DIGITS]; COMB_WINDOWS] = {
        const IDENTITY_WINDOW: [CachedPointAffine; COMB_DIGITS] =
            [CachedPointAffine::IDENTITY; COMB_DIGITS];
        let mut windows = [IDENTITY_WINDOW; COMB_WINDOWS];
        let mut w = 0;
        while w < COMB_WINDOWS {
            let mut d = 0;
            while d < COMB_DIGITS {
                let (x, y, td) = &COMB_TABLE[w][d];
                windows[w][d] = CachedPointAffine {
                    x: FieldElement::from_bytes_unchecked_le(x),
                    y: FieldElement::from_bytes_unchecked_le(y),
                    td: FieldElement::from_bytes_unchecked_le(td),
                };
                d += 1;
            }
            w += 1;
        }
        windows
    };
    &V
}

impl Point {
    /// Neutral element of the group (the affine point `(0, 1)`)
    pub const IDENTITY: Self = Point {
        x: FieldElement::zero(),
        y: FieldElement::one(),
        z: FieldElement::one(),
        t: FieldElement::zero(),
    };

    /// Curve generator (base point) of the prime-order subgroup, from RFC 8032
    pub const GENERATOR: Self = Point {
        x: FieldElement::from_bytes_unchecked_be(&ED_GX_BYTES),
        y: FieldElement::from_bytes_unchecked_be(&ED_GY_BYTES),
        z: FieldElement::one(),
        t: FieldElement::from_bytes_unchecked_be(&ED_GT_BYTES),
    };

    fn from_affine(x: &FieldElement, y: &FieldElement) -> Self {
        Point {
            x: x.clone(),
            y: y.clone(),
            z: FieldElement::one(),
            t: x * y,
        }
    }

    /// Try to create a point from its affine coordinates `(x, y)`, returning
    /// `None` if the point is not on the curve.
    pub fn from_coordinate(x: &FieldElement, y: &FieldElement) -> Option<Self> {
        // x^2 + y^2 == 1 + d*x^2*y^2
        let xx = x.square();
        let yy = y.square();
        let lhs = &xx + &yy;
        let rhs = &FieldElement::one() - &(&xx * &yy).mul_neg_d();
        if lhs.ct_eq(&rhs).is_true() {
            Some(Point::from_affine(x, y))
        } else {
            None
        }
    }

    /// Return the affine coordinates `(x, y)` of the point
    pub fn to_affine(&self) -> (FieldElement, FieldElement) {
        let zinv = self.z.inverse();
        (&self.x * &zinv, &self.y * &zinv)
    }

    /// Whether this is the neutral element, in constant time.
    pub fn is_identity(&self) -> bool {
        (self.x.ct_eq(&FieldElement::zero()) & self.y.ct_eq(&self.z)).is_true()
    }

    /// Point doubling (4M + 4S).
    pub fn double(&self) -> Point {
        let (e, f, g, h) = double_parts(&self.x, &self.y, &self.z);
        Point {
            x: &e * &f,
            y: &g * &h,
            z: &f * &g,
            t: &e * &h,
        }
    }

    /// `2^n * self` for `n >= 1`: as doubling never reads `T`, only the last
    /// doubling computes it.
    fn double_repeat(&self, n: u32) -> Point {
        debug_assert!(n >= 1);
        let (mut x, mut y, mut z) = (self.x.clone(), self.y.clone(), self.z.clone());
        for _ in 1..n {
            let (e, f, g, h) = double_parts(&x, &y, &z);
            x = &e * &f;
            y = &g * &h;
            z = &f * &g;
        }
        let (e, f, g, h) = double_parts(&x, &y, &z);
        Point {
            x: &e * &f,
            y: &g * &h,
            z: &f * &g,
            t: &e * &h,
        }
    }

    /// Complete point addition (9M), valid for every pair of points.
    pub fn add(&self, other: &Point) -> Point {
        let a = &self.x * &other.x;
        let b = &self.y * &other.y;
        // the opposite of C = d*T1*T2, as d = -39081 is a small negative
        // constant: F = D - C and G = D + C swap their signs accordingly
        let neg_c = &self.t.mul_neg_d() * &other.t;
        let d = &self.z * &other.z;
        let e = &(&(&self.x + &self.y) * &(&other.x + &other.y)) - &(&a + &b);
        let f = &d + &neg_c;
        let g = &d - &neg_c;
        let h = &b - &a;
        Point {
            x: &e * &f,
            y: &g * &h,
            z: &f * &g,
            t: &e * &h,
        }
    }

    /// Complete mixed addition of a [`CachedPointAffine`] (8M): [`Point::add`]
    /// with `Z2 = 1` and `d*T2` read from the table.
    fn add_cached_affine(&self, other: &CachedPointAffine) -> Point {
        let a = &self.x * &other.x;
        let b = &self.y * &other.y;
        let c = &self.t * &other.td; // d*T1*T2
        let e = &(&(&self.x + &self.y) * &(&other.x + &other.y)) - &(&a + &b);
        let f = &self.z - &c;
        let g = &self.z + &c;
        let h = &b - &a;
        Point {
            x: &e * &f,
            y: &g * &h,
            z: &f * &g,
            t: &e * &h,
        }
    }

    /// Complete mixed *subtraction* of a [`CachedPointAffine`], for the same
    /// price as [`Self::add_cached_affine`]: the addition of `(-x, y, -d*x*y)`,
    /// with the signs folded into the formula.
    fn sub_cached_affine(&self, other: &CachedPointAffine) -> Point {
        let a = &self.x * &other.x; // the opposite of X1*(-x2)
        let b = &self.y * &other.y;
        let c = &self.t * &other.td; // the opposite of d*T1*(-T2)
        let e = &(&(&(&self.x + &self.y) * &(&other.y - &other.x)) + &a) - &b;
        let f = &self.z + &c;
        let g = &self.z - &c;
        let h = &b + &a;
        Point {
            x: &e * &f,
            y: &g * &h,
            z: &f * &g,
            t: &e * &h,
        }
    }

    fn negate(&self) -> Point {
        Point {
            x: -&self.x,
            y: self.y.clone(),
            z: self.z.clone(),
            t: -&self.t,
        }
    }

    /// `table[i] = i * self` for `i` in `0..16`
    fn window_table(&self) -> [Point; 16] {
        let mut table = [Point::IDENTITY; 16];
        table[1] = self.clone();
        for i in 2..16 {
            table[i] = if i % 2 == 0 {
                table[i / 2].double()
            } else {
                &table[i - 1] + self
            };
        }
        table
    }

    /// Constant-time lookup of `table[index]`: the whole table is scanned so
    /// the memory access pattern does not depend on the (secret) `index`.
    fn select_window(table: &[Point; 16], index: u8) -> Point {
        let mut acc = Point::IDENTITY;
        for (j, t) in table.iter().enumerate() {
            let take = (j as u64).ct_eq(&(index as u64));
            acc = Point::ct_select(take, t, &acc);
        }
        acc
    }

    /// Constant-time scalar multiplication by a big-endian scalar.
    ///
    /// A fixed 4-bit window: four doublings and one complete addition of a
    /// multiple of `self` selected in constant time per nibble of the scalar,
    /// so the running time only depends on the scalar length.
    pub fn scale_bytes(&self, k_be: &[u8]) -> Point {
        let table = self.window_table();
        let mut q = Point::IDENTITY;
        for (i, &byte) in k_be.iter().enumerate() {
            if i > 0 {
                q = q.double_repeat(4);
            }
            q = q.add(&Self::select_window(&table, byte >> 4));
            q = q.double_repeat(4);
            q = q.add(&Self::select_window(&table, byte & 0x0f));
        }
        q
    }

    /// Constant-time scalar multiplication by a [`Scalar`].
    pub fn scale(&self, k: &Scalar) -> Point {
        self.scale_bytes(&k.to_bytes_be())
    }

    /// Variable-time scalar multiplication `k * self`, using a width-5 wNAF.
    ///
    /// Only for a public scalar.
    pub fn scale_vartime(&self, k: &Scalar) -> Point {
        let table = odd_multiples(self);
        scale_wnaf_vartime(k, WNAF_W, |q, digit| add_wnaf_multiple(q, &table, digit))
    }

    /// Variable-time double-scalar multiplication `s * B + k * p`, where `B` is
    /// the curve generator: the verification equation of Ed448.
    ///
    /// With the `table` feature the multiples of `B` come from a precomputed
    /// table, wide enough (width 8) to leave one non-zero digit of `s` in 9;
    /// those of `p` are computed for a width 5.
    ///
    /// Only for public scalars.
    pub fn double_scalar_mul_base_vartime(s: &Scalar, k: &Scalar, p: &Point) -> Point {
        let p_table = odd_multiples(p);
        double_scalar_mul_base_wnaf_vartime(s, k, WNAF_W, |q, digit| {
            add_wnaf_multiple(q, &p_table, digit)
        })
    }

    /// Constant-time fixed-base scalar multiplication: `scalar · B`, where `B`
    /// is the curve generator.
    ///
    /// With the `table` feature this uses a precomputed comb table of the
    /// generator, which needs no point doublings: one constant-time table
    /// lookup and one mixed addition per signed 4-bit digit of the scalar.
    /// Without the feature it falls back to [`Point::scale`].
    #[cfg(feature = "table")]
    pub fn mul_base(scalar: &Scalar) -> Point {
        let tables = generator_comb();
        let digits = signed_comb_digits(scalar);
        let mut q = Point::IDENTITY;
        for (window, digit) in tables.iter().zip(digits.iter()) {
            q = q.add_cached_affine(&Self::select_from_table(window, *digit));
        }
        q
    }

    /// Constant-time fixed-base scalar multiplication: `scalar · B`, where `B`
    /// is the curve generator (no precomputation).
    #[cfg(not(feature = "table"))]
    pub fn mul_base(scalar: &Scalar) -> Point {
        Point::GENERATOR.scale(scalar)
    }

    /// Constant-time lookup of the window entry a signed digit calls for: its
    /// magnitude picks the multiple (`1..=8`), its sign negates it.
    ///
    /// The whole window is scanned, so neither the memory access pattern nor
    /// the running time depends on the (secret) digit.
    #[cfg(feature = "table")]
    fn select_from_table(table: &[CachedPointAffine; COMB_DIGITS], digit: i8) -> CachedPointAffine {
        // all ones for a negative digit: it carries both the sign to negate by
        // and, as `(digit ^ mask) - mask`, the magnitude to look up
        let mask = (digit >> 7) as u8;
        let negative = Choice((mask & 1) as u64);
        let magnitude = ((digit as u8) ^ mask).wrapping_sub(mask) as u64;

        let mut acc = CachedPointAffine::IDENTITY;
        for (j, t) in table.iter().enumerate() {
            acc = CachedPointAffine::ct_select((j as u64 + 1).ct_eq(&magnitude), t, &acc);
        }
        acc.ct_negate(negative)
    }

    /// Point compression: the y-coordinate together with the sign of x, where
    /// [`Sign::Negative`] means that the canonical x is odd (the RFC 8032 sign
    /// bit).
    pub fn compress(&self) -> (FieldElement, Sign) {
        let (x, y) = self.to_affine();
        let sign = if x.is_odd().is_true() {
            Sign::Negative
        } else {
            Sign::Positive
        };
        (y, sign)
    }

    /// Point decompression: recover the point from a y-coordinate and the sign
    /// of x (see [`Point::compress`]).
    ///
    /// Returns `None` if no curve point has this y-coordinate, and for the
    /// non-canonical [`Sign::Negative`] of an x equal to 0 (`y = ±1`), which
    /// RFC 8032 section 5.2.3 rejects.
    pub fn decompress(y: &FieldElement, x_sign: Sign) -> Option<Self> {
        // x^2 = (y^2 - 1) / (d*y^2 - 1) ; the denominator is never zero, as
        // d*y^2 = 1 would make d a square
        let one = FieldElement::one();
        let yy = y.square();
        let u = &yy - &one;
        let v = -&(&yy.mul_neg_d() + &one); // d*y^2 - 1
        let x = FieldElement::sqrt_div(&u, &v).into_option()?;
        let want_odd = Choice::from(x_sign == Sign::Negative);
        if x.is_zero() && want_odd.is_true() {
            return None;
        }
        let flip = x.is_odd().ct_eq(&want_odd).negate();
        let x = FieldElement::ct_select(flip, &-&x, &x);
        Some(Point::from_affine(&x, y))
    }

    /// `4 * self`: the multiplication by the cofactor, which sends every point
    /// into the prime-order subgroup.
    pub fn mul_by_cofactor(&self) -> Point {
        self.double_repeat(2)
    }

    /// Whether the point lies in the 4-torsion (its order divides the cofactor
    /// 4), the points a protocol may want to reject. Constant time.
    pub fn is_small_order(&self) -> bool {
        self.mul_by_cofactor().is_identity()
    }

    /// Whether the point lies in the prime-order subgroup: `q * self` is the
    /// identity. Constant time (a full scalar multiplication).
    pub fn is_torsion_free(&self) -> bool {
        self.scale_bytes(&ORDER_BYTES).is_identity()
    }

    /// The u-coordinate of the image of this point on curve448, in constant
    /// time: `u = y^2 / x^2` (see [`Point::to_montgomery`]).
    ///
    /// The points where the map is undefined (`x = 0`: the identity and the
    /// point `(0, -1)` of order 2) yield 0, the value the Montgomery ladder
    /// likewise reports for the point at infinity.
    pub fn to_montgomery_u_ct(&self) -> FieldElement {
        // y / x = Y / X, so the projective coordinates are read directly
        (&self.y * &self.x.invert_or_zero()).square()
    }

    /// The u-coordinate `y^2 / x^2` of the image of this point on curve448.
    ///
    /// Returns `None` when `x = 0`.
    pub fn to_montgomery_u(&self) -> Option<FieldElement> {
        if self.x.is_zero() {
            None
        } else {
            Some(self.to_montgomery_u_ct())
        }
    }

    /// The image `(u, v)` of this point on curve448 by the 4-isogeny of
    /// RFC 7748 section 4.2:
    ///
    /// ```text
    /// (u, v) = (y^2/x^2, (2 - x^2 - y^2)*y/x^3)
    /// ```
    ///
    /// The map is a group homomorphism, so `(k·P).to_montgomery_u()` is the
    /// u-coordinate the X448 ladder computes for `k` and `P.to_montgomery_u()`,
    /// and it sends [`Point::GENERATOR`] to the curve448 base point `u = 5`. It
    /// is not a birational map: its kernel is the 4-torsion, and
    /// [`Point::from_montgomery`] is its dual, not its inverse.
    ///
    /// Returns `None` when `x = 0`.
    pub fn to_montgomery(&self) -> Option<(FieldElement, FieldElement)> {
        let (x, y) = self.to_affine();
        if x.is_zero() {
            return None;
        }
        let x_inv = x.inverse();
        let y_over_x = &y * &x_inv;
        let u = y_over_x.square();
        let two_minus = &FieldElement::from_u64(2) - &(&x.square() + &y.square());
        let v = &(&two_minus * &y_over_x) * &x_inv.square();
        Some((u, v))
    }

    /// The image of the curve448 point `(u, v)` on edwards448 by the
    /// 4-isogeny of RFC 7748 section 4.2:
    ///
    /// ```text
    /// x = 4*v*(u^2 - 1) / (u^4 - 2*u^2 + 4*v^2 + 1)
    /// y = -(u^5 - 2*u^3 - 4*u*v^2 + u) / (u^5 - 2*u^2*v^2 - 2*u^3 - 2*v^2 + u)
    /// ```
    ///
    /// This is the dual of [`Point::to_montgomery`], not its inverse: the
    /// composition of the two is the multiplication by 4, so
    /// `Point::from_montgomery(P.to_montgomery())` is `P.mul_by_cofactor()`.
    ///
    /// Returns `None` when `(u, v)` is not on curve448 or a denominator
    /// vanishes.
    pub fn from_montgomery(u: &FieldElement, v: &FieldElement) -> Option<Self> {
        let one = FieldElement::one();
        let uu = u.square();
        let vv = v.square();
        let uuu = &uu * u;
        let u5 = &uuu * &uu;
        let vv2 = vv.double();
        let x_num = &v.double().double() * &(&uu - &one);
        let x_den = &(&(&uu.square() - &uu.double()) + &vv2.double()) + &one;
        // u^5 - 2u^3 + u, common to both terms of y
        let common = &(&u5 - &uuu.double()) + u;
        let y_num = -&(&common - &(u * &vv2.double()));
        let y_den = &(&common - &(&uu * &vv2)) - &vv2;
        if x_den.is_zero() || y_den.is_zero() {
            return None;
        }
        let x = &x_num * &x_den.inverse();
        let y = &y_num * &y_den.inverse();
        Point::from_coordinate(&x, &y)
    }
}

/// A point with the table of its odd multiples precomputed, for multiplying by
/// the *same* point over and over in variable time.
///
/// [`Point::scale_vartime`] and [`Point::double_scalar_mul_base_vartime`]
/// build a width-5 table of the point they are given and throw it away when
/// they return. When the point is fixed across many multiplications, for
/// example a public key verifying many signatures, that table is worth
/// building once, wider (width 7, 32 points) and normalised to `Z = 1`.
#[derive(Clone)]
pub struct PrecomputedPoint {
    /// the odd multiples `1*P, 3*P, …, (2^(WNAF_W_PRECOMP - 1) - 1)*P`, the
    /// entry for an odd digit `d` sitting at `table[d >> 1]`
    table: [CachedPointAffine; WNAF_LEN_PRECOMP],
}

impl PrecomputedPoint {
    /// Precompute the odd multiples of `p`.
    pub fn new(p: &Point) -> Self {
        PrecomputedPoint {
            table: odd_multiples_affine::<WNAF_LEN_PRECOMP>(p),
        }
    }

    /// Variable-time scalar multiplication `k * P`, `P` being the precomputed
    /// point. The same as [`Point::scale_vartime`], reading the precomputed
    /// table instead of building one.
    ///
    /// Only for a public scalar.
    pub fn scale_vartime(&self, k: &Scalar) -> Point {
        scale_wnaf_vartime(k, WNAF_W_PRECOMP, |q, digit| {
            add_wnaf_multiple_affine(q, &self.table, digit)
        })
    }

    /// Variable-time double-scalar multiplication `s * B + k * P`, where `B` is
    /// the curve generator and `P` the precomputed point. The same as
    /// [`Point::double_scalar_mul_base_vartime`], reading the precomputed
    /// table of `P` instead of building one.
    ///
    /// Only for public scalars.
    pub fn double_scalar_mul_base_vartime(&self, s: &Scalar, k: &Scalar) -> Point {
        double_scalar_mul_base_wnaf_vartime(s, k, WNAF_W_PRECOMP, |q, digit| {
            add_wnaf_multiple_affine(q, &self.table, digit)
        })
    }
}

impl CtSelect for Point {
    fn ct_select(cond: Choice, a: &Point, b: &Point) -> Point {
        Point {
            x: FieldElement::ct_select(cond, &a.x, &b.x),
            y: FieldElement::ct_select(cond, &a.y, &b.y),
            z: FieldElement::ct_select(cond, &a.z, &b.z),
            t: FieldElement::ct_select(cond, &a.t, &b.t),
        }
    }
    fn ct_assign(&mut self, cond: Choice, other: &Point) {
        *self = Self::ct_select(cond, other, self);
    }
}

impl PartialEq for Point {
    fn eq(&self, other: &Self) -> bool {
        // (X1:Y1:Z1) == (X2:Y2:Z2) iff X1 * Z2 == X2 * Z1 and Y1 * Z2 == Y2 * Z1
        let x1z2 = &self.x * &other.z;
        let x2z1 = &other.x * &self.z;
        let y1z2 = &self.y * &other.z;
        let y2z1 = &other.y * &self.z;
        (x1z2.ct_eq(&x2z1) & y1z2.ct_eq(&y2z1)).is_true()
    }
}
impl Eq for Point {}

impl Neg for Point {
    type Output = Point;
    fn neg(self) -> Point {
        self.negate()
    }
}
impl<'a> Neg for &'a Point {
    type Output = Point;
    fn neg(self) -> Point {
        self.negate()
    }
}

impl<'a, 'b> Add<&'b Point> for &'a Point {
    type Output = Point;
    fn add(self, other: &'b Point) -> Point {
        Point::add(self, other)
    }
}
impl<'b> Add<&'b Point> for Point {
    type Output = Point;
    fn add(self, other: &'b Point) -> Point {
        &self + other
    }
}
impl<'a> Add<Point> for &'a Point {
    type Output = Point;
    fn add(self, other: Point) -> Point {
        self + &other
    }
}
impl Add<Point> for Point {
    type Output = Point;
    fn add(self, other: Point) -> Point {
        &self + &other
    }
}
impl<'a, 'b> Sub<&'b Point> for &'a Point {
    type Output = Point;
    fn sub(self, other: &'b Point) -> Point {
        Point::add(self, &other.negate())
    }
}
impl<'b> Sub<&'b Point> for Point {
    type Output = Point;
    fn sub(self, other: &'b Point) -> Point {
        &self - other
    }
}
impl<'a> Sub<Point> for &'a Point {
    type Output = Point;
    fn sub(self, other: Point) -> Point {
        self - &other
    }
}
impl Sub<Point> for Point {
    type Output = Point;
    fn sub(self, other: Point) -> Point {
        &self - &other
    }
}

impl<'a, 'b> Mul<&'b Scalar> for &'a Point {
    type Output = Point;
    fn mul(self, k: &'b Scalar) -> Point {
        self.scale(k)
    }
}
impl<'b> Mul<&'b Scalar> for Point {
    type Output = Point;
    fn mul(self, k: &'b Scalar) -> Point {
        self.scale(k)
    }
}
impl<'a, 'b> Mul<&'b Point> for &'a Scalar {
    type Output = Point;
    fn mul(self, p: &'b Point) -> Point {
        p.scale(self)
    }
}

impl crate::curve::group::CurveGroup for Point {
    type Scalar = Scalar;

    const IDENTITY: Self = Point::IDENTITY;
    const GENERATOR: Self = Point::GENERATOR;

    fn double(&self) -> Self {
        Point::double(self)
    }
    fn mul_base(scalar: &Scalar) -> Self {
        Point::mul_base(scalar)
    }
    fn mul_vartime(&self, scalar: &Scalar) -> Self {
        self.scale_vartime(scalar)
    }
}

#[cfg(test)]
mod tests {
    mod fe {
        use super::super::FieldElement;
        use crate::{fiat_field_sqrt_unittest, fiat_field_unittest};
        fiat_field_unittest!(FieldElement);
        crate::fiat_field_safegcd_unittest!(FieldElement);
        fiat_field_sqrt_unittest!(FieldElement);

        /// Left-to-right square-and-multiply by a big-endian exponent, the
        /// plain reference for the addition chains.
        fn pow_reference(x: &FieldElement, exp_be: &[u8]) -> FieldElement {
            let mut acc = FieldElement::one();
            for byte in exp_be {
                for bit in (0..8).rev() {
                    acc = acc.square();
                    if (byte >> bit) & 1 == 1 {
                        acc = &acc * x;
                    }
                }
            }
            acc
        }

        fn samples() -> [FieldElement; 6] {
            let one = FieldElement::one();
            [
                FieldElement::zero(),
                one.clone(),
                -&one,
                FieldElement::from_u64(5),
                FieldElement::from_bytes_le(&[0x5au8; 56]).unwrap(),
                FieldElement::from_bytes_le(&core::array::from_fn(|i| {
                    (i as u8).wrapping_mul(37).wrapping_add(1)
                }))
                .unwrap(),
            ]
        }

        #[test]
        fn ladder_a24_matches_curve_parameter() {
            use super::super::{Curve, fe_mul_a24, fe_relax};
            use crate::curve::montgomery::MontgomeryCurve;
            let a24 = <Curve as MontgomeryCurve>::A24;
            assert_eq!(a24, FieldElement::from_u64(39082));
            for x in samples()
                .iter()
                .chain([FieldElement::from_u64(u64::MAX)].iter())
            {
                let got = FieldElement(fe_mul_a24(&fe_relax(&x.0)));
                assert_eq!(got, &a24 * x);
            }
        }

        #[test]
        fn mul_neg_d_matches_curve_parameter() {
            use super::super::EdCurve;
            use crate::curve::edwards::EdwardsCurve;
            for x in samples()
                .iter()
                .chain([FieldElement::from_u64(u64::MAX)].iter())
            {
                assert_eq!(x.mul_neg_d(), -&(&EdCurve::D * x));
            }
        }

        #[test]
        fn pow_p34_matches_reference() {
            // (p - 3) / 4 = 2^446 - 2^222 - 1, big-endian
            let mut e = [0xffu8; 56];
            e[0] = 0x3f;
            e[28] = 0xbf;
            for x in samples() {
                assert_eq!(x.pow_p34(), pow_reference(&x, &e));
            }
        }

        #[test]
        fn invert_or_zero_matches_fermat() {
            // zero, and zero in a non-canonical representation (the limbs of p)
            assert_eq!(FieldElement::zero().invert_or_zero(), FieldElement::zero());
            assert_eq!(
                (-&FieldElement::zero()).invert_or_zero(),
                FieldElement::zero()
            );
            for x in samples().iter().skip(1) {
                assert_eq!(x.invert_or_zero(), x.inverse_fermat());
                assert_eq!(x * &x.invert_or_zero(), FieldElement::one());
            }
        }

        #[test]
        fn sqrt_of_squares() {
            for x in samples() {
                let r = x.square().sqrt().into_option().expect("a square");
                assert!(r == x || r == -&x);
            }
            // -1 is not a square, as p = 3 mod 4
            assert!((-&FieldElement::one()).sqrt().into_option().is_none());
        }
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
            // -1 encodes as q - 1, and q - 1 + 1 wraps to zero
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

    mod edwards {
        use super::super::*;

        fn fe_le(bytes: &[u8; 56]) -> FieldElement {
            FieldElement::from_bytes_le(bytes).expect("valid field element")
        }

        fn sc_le(bytes: &[u8; 56]) -> Scalar {
            Scalar::from_bytes_le(bytes).expect("valid scalar")
        }

        /// The RFC 8032 57-byte encoding, built from `compress`.
        fn encode(p: &Point) -> [u8; 57] {
            let (y, sign) = p.compress();
            let mut out = [0u8; 57];
            out[..56].copy_from_slice(&y.to_bytes_le());
            if sign == Sign::Negative {
                out[56] = 0x80;
            }
            out
        }

        /// The points of order 2 and 4: `(0, -1)` and `(1, 0)`.
        fn torsion() -> (Point, Point) {
            let zero = FieldElement::zero();
            let one = FieldElement::one();
            let t2 = Point::from_coordinate(&zero, &-&one).expect("(0, -1) on curve");
            let t4 = Point::from_coordinate(&one, &zero).expect("(1, 0) on curve");
            (t2, t4)
        }

        fn sample_scalars() -> [Scalar; 4] {
            [
                Scalar::from_u64(7),
                Scalar::init_from_bytes_mod_order_le(&[0xa5u8; 114]),
                -&Scalar::one(),
                Scalar::init_from_bytes_mod_order_le(&core::array::from_fn::<u8, 114, _>(|i| {
                    (i as u8).wrapping_mul(29).wrapping_add(11)
                })),
            ]
        }

        #[test]
        fn generator_on_curve() {
            let (x, y) = Point::GENERATOR.to_affine();
            assert!(Point::from_coordinate(&x, &y).is_some());
            // the stored extended T must equal x*y
            assert_eq!(&x * &y, FieldElement::from_bytes_unchecked_be(&ED_GT_BYTES));
            assert_eq!(EdCurve::D2, EdCurve::D.double());
            assert_eq!(EdCurve::D, -&FieldElement::from_u64(39081));
        }

        #[test]
        fn identity_laws() {
            let g = Point::GENERATOR;
            assert!(Point::IDENTITY.is_identity());
            assert!(!g.is_identity());
            assert_eq!(&g + &Point::IDENTITY, g);
            assert_eq!(&Point::IDENTITY + &g, g);
            assert!((&g - &g).is_identity());
            assert_eq!(Point::IDENTITY.double(), Point::IDENTITY);
        }

        #[test]
        fn double_matches_add() {
            let g = Point::GENERATOR;
            assert_eq!(g.double(), &g + &g);
            assert_eq!(g.double_repeat(3), g.double().double().double());
            assert_eq!(g.scale_bytes(&[2]), g.double());
            assert_eq!(g.scale_bytes(&[3]), &g.double() + &g);
        }

        #[test]
        fn scale_matches_repeated_addition() {
            // every window entry, and a two-byte scalar
            let g = Point::GENERATOR;
            let mut acc = Point::IDENTITY;
            for k in 0u16..300 {
                assert_eq!(g.scale_bytes(&k.to_be_bytes()), acc, "k={}", k);
                assert_eq!(g.scale_vartime(&Scalar::from_u64(k as u64)), acc, "k={}", k);
                acc = &acc + &g;
            }
        }

        #[test]
        fn generator_has_order_q() {
            assert!(Point::GENERATOR.scale_bytes(&ORDER_BYTES).is_identity());
            assert!(Point::GENERATOR.is_torsion_free());
            // q - 1 is -1
            let m1 = -&Scalar::one();
            assert_eq!(Point::GENERATOR.scale(&m1), -&Point::GENERATOR);
            assert_eq!(Point::GENERATOR.scale_vartime(&m1), -&Point::GENERATOR);
        }

        #[test]
        fn torsion_points() {
            let (t2, t4) = torsion();
            let g = Point::GENERATOR;
            assert_eq!(t4.double(), t2);
            assert_eq!(&t4 + &t4, t2);
            assert!(t2.double().is_identity());
            assert!((&t2 + &t2).is_identity());
            assert_eq!(&t4 + &t2, -&t4);
            for p in [&Point::IDENTITY, &t2, &t4] {
                assert!(p.is_small_order());
                assert!(p.mul_by_cofactor().is_identity());
            }
            assert!(!g.is_small_order());
            assert!(!t4.is_torsion_free());
            assert!(!(&g + &t4).is_torsion_free());
            assert!(!(&g + &t2).is_torsion_free());
            // the cofactor multiplication kills the torsion component
            assert_eq!((&g + &t4).mul_by_cofactor(), g.mul_by_cofactor());
            assert!((&g + &t4).mul_by_cofactor().is_torsion_free());
            // the complete formulas: doubling and adding a mixed-order point
            let p = &g.scale_bytes(&[9]) + &t4;
            assert_eq!(p.double(), &p + &p);
            assert_eq!(&(&p + &t4) + &t4, &p + &t2);
        }

        // independently (sage/curve448.sage) computed (k, x, y) of k*G,
        // little-endian
        #[rustfmt::skip]
        const KAT: &[([u8; 56], [u8; 56], [u8; 56])] = &[
        (
            // k = 0x2
            [
                0x02,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
            ],
            [
                0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,
                0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,0x55,
                0xa9,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,
                0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,0xaa,
            ],
            [
                0xed,0x86,0x93,0xea,0xcd,0xfb,0xea,0xda,0x6b,0xa0,0xcd,0xd1,0xbe,0xb2,
                0xbc,0xbb,0x98,0x30,0x2a,0x3a,0x83,0x65,0x65,0x0d,0xb8,0xc4,0xd8,0x8a,
                0x72,0x6d,0xe3,0xb7,0xd7,0x4d,0x88,0x35,0xa0,0xd7,0x6e,0x03,0xb0,0xc2,
                0x86,0x50,0x20,0xd6,0x59,0xb3,0x8d,0x04,0xd7,0x4a,0x63,0xe9,0x05,0xae,
            ],
        ),
        (
            // k = 0x3
            [
                0x03,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
            ],
            [
                0x8f,0x2f,0xff,0x86,0x32,0x17,0x28,0x57,0x57,0xa8,0x5d,0x46,0x69,0xb7,
                0x62,0xe8,0xd6,0x1f,0x27,0xf6,0xf7,0xcb,0xa9,0xda,0xe8,0xcf,0x3f,0x4a,
                0x7a,0x07,0xba,0xe2,0xc7,0x82,0xda,0x8c,0x8b,0x1b,0x24,0x32,0x33,0x94,
                0xb6,0x6c,0x31,0x64,0xbd,0x55,0x64,0xaf,0x08,0x91,0x6b,0x88,0x65,0x08,
            ],
            [
                0xfc,0xd6,0x8e,0x58,0x13,0xac,0x22,0xb8,0xaf,0x2d,0xd0,0xfe,0x68,0x9a,
                0xfa,0xbf,0xf0,0x67,0x67,0xdb,0x1b,0x33,0x3a,0xbb,0x58,0x1d,0x4e,0xec,
                0x82,0x3c,0xe4,0xfc,0xb9,0xc3,0x56,0x23,0x95,0x8d,0x4a,0x9a,0x44,0xa6,
                0x3a,0xd4,0x7a,0xda,0xcb,0x06,0xf7,0x5c,0x12,0xd5,0xdb,0xa8,0x05,0xe0,
            ],
        ),
        (
            // k = 0x5
            [
                0x05,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
            ],
            [
                0x34,0x00,0x03,0x92,0x10,0x9d,0xa9,0xd0,0x50,0xf9,0xc6,0xef,0x8c,0x2d,
                0x7b,0xf0,0x96,0x3c,0x0c,0x92,0x7a,0xd5,0xc0,0x8b,0x80,0x12,0x88,0x95,
                0xe8,0x61,0xd7,0x56,0xa7,0xad,0x62,0x85,0x72,0xcf,0xcb,0x80,0xef,0x0d,
                0xb5,0xed,0x1e,0x60,0xa7,0x2b,0x0e,0xcb,0x8d,0xa4,0x35,0x93,0x9f,0x7a,
            ],
            [
                0xeb,0x35,0xf4,0x72,0x14,0x73,0xb4,0x43,0x54,0x22,0x1f,0x88,0x12,0x55,
                0x40,0x58,0x3c,0xb3,0xd2,0x59,0xee,0xa4,0xd7,0x27,0x71,0x01,0x98,0xb6,
                0xf7,0x51,0x65,0xd8,0xce,0x8f,0xb1,0x3a,0x82,0xa1,0x0c,0x26,0xde,0x0a,
                0x58,0xfd,0xe4,0x9c,0x10,0xb9,0xd3,0xed,0x17,0x25,0x1a,0x75,0xfd,0xad,
            ],
        ),
        (
            // k = 0x64
            [
                0x64,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
            ],
            [
                0x62,0x16,0xba,0xd6,0x77,0x5b,0x0a,0x11,0x71,0xb2,0x03,0x26,0xa4,0xbb,
                0x77,0x71,0x15,0x6a,0xf4,0x36,0x5c,0x6a,0x0c,0x38,0xd0,0x3e,0x96,0x4b,
                0x8b,0x95,0x66,0x7f,0xa0,0x6d,0xa5,0x07,0xf4,0xc8,0xe9,0x50,0x74,0x6b,
                0xf6,0x7c,0x4d,0x1c,0xfe,0x1c,0xe8,0x3b,0x13,0x17,0xd6,0xfd,0xf7,0x98,
            ],
            [
                0x5a,0xc7,0xa9,0x95,0xff,0xd2,0x6a,0x63,0xcc,0x30,0xe3,0xe8,0x85,0x90,
                0x5e,0x4a,0x7b,0xc6,0xe5,0x1d,0x6f,0xc6,0x37,0x93,0x7a,0x3a,0xaa,0x6d,
                0x13,0x2b,0x6d,0xf7,0xc2,0x7d,0x87,0x25,0x94,0x60,0x2f,0x2f,0x59,0xf5,
                0x97,0x44,0xfc,0x1d,0x23,0xe0,0xda,0xd0,0x11,0x0e,0x2b,0x33,0x5b,0x50,
            ],
        ),
        (
            // k = 0x3e8
            [
                0xe8,0x03,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
            ],
            [
                0x8f,0x68,0xe1,0xfb,0x4b,0x92,0x4b,0xc2,0x59,0x59,0xcb,0xdf,0x2a,0x31,
                0xa8,0x64,0x53,0xc5,0x73,0x64,0x54,0xc3,0x5f,0xda,0x67,0x08,0x5b,0xeb,
                0x47,0x82,0x09,0x05,0x2a,0x5c,0x0b,0xb0,0x14,0x43,0x73,0x04,0x39,0xa1,
                0x9b,0x20,0xaf,0x98,0x04,0x8c,0x0c,0xf7,0xe2,0xdc,0x8c,0x67,0x65,0x96,
            ],
            [
                0x18,0x90,0x33,0x61,0xf7,0x17,0xa5,0xb5,0xb8,0x50,0x14,0x17,0x44,0x77,
                0x02,0x39,0x65,0x06,0x70,0xfe,0xd9,0xd0,0x01,0x67,0x10,0xdb,0xbc,0x1d,
                0x16,0xf1,0x5d,0x1a,0xd6,0x6b,0x58,0x57,0xd3,0xc9,0x4c,0xe5,0xe2,0xc7,
                0xda,0x24,0xc7,0xe7,0xbb,0x7e,0xa8,0x72,0x71,0x22,0x84,0x77,0x72,0xf2,
            ],
        ),
        (
            // k = 0x123456789abcdef
            [
                0xef,0xcd,0xab,0x89,0x67,0x45,0x23,0x01,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
                0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,
            ],
            [
                0x22,0x80,0x8a,0x88,0x10,0x64,0x3c,0xd3,0xf6,0x16,0xee,0x91,0x3d,0x9c,
                0x5f,0x96,0x82,0x3b,0xf1,0x9b,0x7a,0xcd,0x45,0xb0,0x07,0x5b,0x41,0xcb,
                0x11,0x47,0x6f,0x5d,0x59,0x9e,0x6f,0x8c,0x1e,0x33,0x44,0x41,0x34,0x3b,
                0xa4,0x0d,0x54,0x7e,0x98,0xcc,0xdd,0x04,0x04,0x3e,0xa3,0x39,0x29,0xef,
            ],
            [
                0xf9,0xed,0x06,0x94,0x52,0x8c,0xd8,0x78,0xc3,0x49,0x9c,0x2e,0x9b,0xcc,
                0x49,0xea,0x4b,0x14,0xf3,0x76,0xd2,0x9e,0x79,0xce,0x47,0x20,0xfb,0xe6,
                0xde,0xb1,0x26,0xbe,0xb7,0xa2,0xa1,0x7b,0xc1,0xf3,0xb7,0x7e,0xd9,0xce,
                0x0e,0xde,0xf8,0xba,0x25,0x88,0x5e,0x89,0x01,0x95,0xe4,0x44,0xd0,0x4d,
            ],
        ),
        (
            // k = 0x3fffffffffffffffffffffffffffffffffffffffffffffffffffffff7cca23e9c44edb49aed63690216cc2728dc58f552378c292ab5844f2
            [
                0xf2,0x44,0x58,0xab,0x92,0xc2,0x78,0x23,0x55,0x8f,0xc5,0x8d,0x72,0xc2,
                0x6c,0x21,0x90,0x36,0xd6,0xae,0x49,0xdb,0x4e,0xc4,0xe9,0x23,0xca,0x7c,
                0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,
                0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0xff,0x3f,
            ],
            [
                0xa1,0x3f,0xf3,0x38,0xd4,0x57,0xd9,0xd9,0x71,0x6c,0xff,0x74,0x1e,0x7f,
                0xc4,0xbc,0xee,0x9a,0x49,0xd5,0x08,0xe5,0x51,0xed,0x9b,0x5b,0x2c,0x5c,
                0xda,0x1c,0x92,0x15,0x98,0xe8,0xf0,0xb8,0x8f,0x9a,0xeb,0x61,0x25,0xc9,
                0x40,0xdd,0x59,0xea,0xe2,0xdd,0x12,0xf2,0x12,0x94,0x39,0x8f,0xe6,0xb0,
            ],
            [
                0x14,0xfa,0x30,0xf2,0x5b,0x79,0x08,0x98,0xad,0xc8,0xd7,0x4e,0x2c,0x13,
                0xbd,0xfd,0xc4,0x39,0x7c,0xe6,0x1c,0xff,0xd3,0x3a,0xd7,0xc2,0xa0,0x05,
                0x1e,0x9c,0x78,0x87,0x40,0x98,0xa3,0x6c,0x73,0x73,0xea,0x4b,0x62,0xc7,
                0xc9,0x56,0x37,0x20,0x76,0x88,0x24,0xbc,0xb6,0x6e,0x71,0x46,0x3f,0x69,
            ],
        ),
        (
            // k = 0x47d766f68615a534c453e373029221b140d06fff8f1eae3dcd5cec8c7256ad81bffdffc2ad50d53298bd97234be2390ed3ba0f9c160801d
            [
                0x1d,0x80,0x60,0xc1,0xf9,0xa0,0x3b,0xed,0x90,0x23,0xbe,0x34,0x72,0xd9,
                0x8b,0x29,0x53,0x0d,0xd5,0x2a,0xfc,0xdf,0xff,0x1b,0xd8,0x6a,0x25,0xc7,
                0xc8,0xce,0xd5,0xdc,0xe3,0xea,0xf1,0xf8,0xff,0x06,0x0d,0x14,0x1b,0x22,
                0x29,0x30,0x37,0x3e,0x45,0x4c,0x53,0x5a,0x61,0x68,0x6f,0x76,0x7d,0x04,
            ],
            [
                0x50,0x9b,0xd9,0xa4,0x24,0x78,0x50,0x7b,0xaa,0xfe,0xa5,0x5f,0xc4,0x86,
                0xcb,0xa7,0x50,0x0d,0x24,0xd2,0x02,0xf3,0x10,0x44,0x80,0x03,0x94,0xca,
                0x43,0x3c,0x0a,0x91,0xdc,0x83,0x17,0xd6,0x0a,0x42,0xf5,0xb4,0x16,0xe1,
                0xb2,0x8e,0xcb,0x5c,0x71,0xa7,0xdc,0x2f,0x9c,0x90,0x96,0x53,0xc5,0xf2,
            ],
            [
                0x8b,0xa2,0x8a,0xd2,0xef,0x80,0x9c,0xcf,0xb3,0x46,0x07,0x72,0x82,0xd8,
                0x47,0xf3,0xbf,0x54,0x3f,0xd6,0x2e,0x51,0xd8,0x81,0xa0,0xa6,0xe8,0xfe,
                0x9f,0x14,0x47,0x43,0x8a,0xcf,0xa0,0x7d,0x52,0xc6,0x13,0x5f,0xfd,0xab,
                0xa1,0xd5,0x2f,0x28,0x7a,0xc0,0x89,0x1c,0x91,0x89,0xbb,0xf1,0xf7,0xea,
            ],
        ),
        ];

        #[test]
        fn scale_kat() {
            let g = Point::GENERATOR;
            for (k, x, y) in KAT {
                let k = sc_le(k);
                let expected = Point::from_coordinate(&fe_le(x), &fe_le(y)).expect("on curve");
                let (px, py) = g.scale(&k).to_affine();
                assert_eq!((px, py), (fe_le(x), fe_le(y)));
                assert_eq!(g.scale_vartime(&k), expected);
                assert_eq!(Point::mul_base(&k), expected);
                assert_eq!(&g * &k, expected);
            }
        }

        #[test]
        fn rfc8032_public_keys() {
            // RFC 8032 section 7.4: the clamped secret scalars s (computed from
            // the seeds by sage/curve448.sage) and the public keys s*B
            let vectors = [
                (
                    "e83930a0cea0808ec7ed6667f472a588b411f0545ba4f3ee75025e1d38519cb9\
                     05c036d81eeed17483f9f56615ceee4fa70501a71fc0bbb700",
                    "5fd7449b59b461fd2ce787ec616ad46a1da1342485a70e1f8a0ea75d80e96778\
                     edf124769b46c7061bd6783df1e50f6cd1fa1abeafe8256180",
                ),
                (
                    "88a95e9035704f23c3797c2c82bac0c61577e0764bfeec45f763dcc6aa955151\
                     afde0316048e0e01dc144bc269c3f98f3521ad8fd23afef200",
                    "43ba28f430cdff456ae531545f7ecd0ac834a55d9358c0372bfa0c6c6798c086\
                     6aea01eb00742802b8438ea4cb82169c235160627b4c3a9480",
                ),
            ];
            fn hex57(s: &str) -> [u8; 57] {
                core::array::from_fn(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).unwrap())
            }
            for (s, a) in vectors {
                let s = Scalar::init_from_bytes_mod_order_le(&hex57(s));
                let a = hex57(a);
                let p = Point::mul_base(&s);
                assert_eq!(encode(&p), a);
                // and decoding the public key gives the point back
                let mut y = [0u8; 56];
                y.copy_from_slice(&a[..56]);
                let sign = if a[56] & 0x80 != 0 {
                    Sign::Negative
                } else {
                    Sign::Positive
                };
                assert_eq!(Point::decompress(&fe_le(&y), sign), Some(p));
            }
        }

        #[test]
        fn compress_roundtrip() {
            let g = Point::GENERATOR;
            let (t2, t4) = torsion();
            let mut points = vec![Point::IDENTITY, t2, t4.clone(), -&t4];
            for k in [1u8, 2, 3, 7, 50, 255] {
                let p = g.scale_bytes(&[k]);
                points.push(&p + &t4);
                points.push(-&p);
                points.push(p);
            }
            for p in points {
                let (y, sign) = p.compress();
                assert_eq!(Point::decompress(&y, sign), Some(p));
            }
        }

        #[test]
        fn decompress_rejects() {
            let one = FieldElement::one();
            // x = 0 has no negative encoding
            assert_eq!(
                Point::decompress(&one, Sign::Positive),
                Some(Point::IDENTITY)
            );
            assert_eq!(Point::decompress(&one, Sign::Negative), None);
            assert_eq!(Point::decompress(&-&one, Sign::Positive), Some(torsion().0));
            assert_eq!(Point::decompress(&-&one, Sign::Negative), None);
            // about half of the y-coordinates are not on the curve, and the
            // others decompress to a curve point of the requested sign
            let (mut some, mut none) = (0, 0);
            for v in 2..40u64 {
                let y = FieldElement::from_u64(v);
                for sign in [Sign::Positive, Sign::Negative] {
                    match Point::decompress(&y, sign) {
                        None => none += 1,
                        Some(p) => {
                            some += 1;
                            let (x, py) = p.to_affine();
                            assert_eq!(py, y);
                            assert!(Point::from_coordinate(&x, &py).is_some());
                            assert_eq!(p.compress().1, sign);
                        }
                    }
                }
            }
            assert!(some > 0 && none > 0);
        }

        #[test]
        fn sqrt_div() {
            let u = FieldElement::from_u64(1234567);
            let v = FieldElement::from_u64(89);
            let r = (&u * &v.inverse()).square();
            // a square quotient
            let x = FieldElement::sqrt_div(&r, &FieldElement::one())
                .into_option()
                .unwrap();
            assert_eq!(x.square(), r);
            let rv = &r * &v;
            let x = FieldElement::sqrt_div(&rv, &v).into_option().unwrap();
            assert_eq!(x.square(), r);
            // -1 is not a square, p = 3 mod 4
            assert!(
                FieldElement::sqrt_div(&-&r, &FieldElement::one())
                    .into_option()
                    .is_none()
            );
            // u = 0 gives 0, v = 0 nothing
            let zero = FieldElement::zero();
            assert!(
                FieldElement::sqrt_div(&zero, &v)
                    .into_option()
                    .unwrap()
                    .is_zero()
            );
            assert!(FieldElement::sqrt_div(&u, &zero).into_option().is_none());
        }

        #[test]
        fn double_scalar_mul() {
            let p = Point::GENERATOR.scale(&Scalar::from_u64(0xdead_beef));
            let (_, t4) = torsion();
            for s in sample_scalars() {
                for k in sample_scalars() {
                    for q in [&p, &(&p + &t4)] {
                        let expected = &Point::mul_base(&s) + &q.scale(&k);
                        assert_eq!(Point::double_scalar_mul_base_vartime(&s, &k, q), expected);
                    }
                }
            }
            let zero = Scalar::zero();
            assert!(Point::double_scalar_mul_base_vartime(&zero, &zero, &p).is_identity());
            // every digit of the generator's recoding, positive and negative
            // (w = 8 with the table: 255 = 256 - 1 recodes to a -1 digit)
            for s in 0..300u64 {
                let s = Scalar::from_u64(s);
                assert_eq!(
                    Point::double_scalar_mul_base_vartime(&s, &zero, &p),
                    Point::mul_base(&s)
                );
            }
        }

        #[test]
        fn montgomery_isogeny() {
            let g = Point::GENERATOR;
            // the base points correspond
            assert_eq!(g.to_montgomery_u(), Some(MontgomeryPoint::GENERATOR.u()));
            // the map is a homomorphism: it commutes with the X448 ladder
            for k in sample_scalars() {
                let p = g.scale(&k);
                let ladder = MontgomeryPoint::GENERATOR.scale(&k);
                assert_eq!(p.to_montgomery_u_ct(), ladder.u());
                assert_eq!(p.to_montgomery_u(), Some(ladder.u()));
                // (u, v) is on curve448: v^2 = u^3 + A*u^2 + u
                let (u, v) = p.to_montgomery().unwrap();
                assert_eq!(u, ladder.u());
                let a = <Curve as MontgomeryCurve>::A;
                assert_eq!(
                    v.square(),
                    &(&(&u.square() * &u) + &(&a * &u.square())) + &u
                );
                // and the dual isogeny back is the multiplication by 4
                assert_eq!(Point::from_montgomery(&u, &v), Some(p.mul_by_cofactor()));
            }
            // the 4-torsion is in the kernel: x = 0 points have no image, and the
            // points of order 4 map to (0, 0), of order 2 on curve448
            let (t2, t4) = torsion();
            assert!(Point::IDENTITY.to_montgomery_u_ct().is_zero());
            assert!(t2.to_montgomery_u_ct().is_zero());
            assert_eq!(Point::IDENTITY.to_montgomery(), None);
            assert_eq!(t2.to_montgomery_u(), None);
            let (u, v) = t4.to_montgomery().unwrap();
            assert!(u.is_zero() && v.is_zero());
            // off-curve input is refused
            let five = FieldElement::from_u64(5);
            assert_eq!(Point::from_montgomery(&five, &five), None);
        }

        #[test]
        fn mul_base_matches_scale() {
            // small scalars exercise every digit and carry pattern of the low
            // windows, the sample scalars the high ones (q - 1 included)
            let g = Point::GENERATOR;
            for k in (0..300u64).chain([0xffff_ffff, u64::MAX]) {
                let k = Scalar::from_u64(k);
                assert_eq!(Point::mul_base(&k), g.scale(&k));
            }
            for k in sample_scalars() {
                assert_eq!(Point::mul_base(&k), g.scale(&k));
            }
            // a scalar of all 8s and of all 7s: every digit at the edge of
            // the signed range, with and without a carry
            for nibble in [0x77u8, 0x88, 0xff] {
                let mut bytes = [nibble; 56];
                bytes[55] = 0x37 & nibble; // q = 0x3fff...: stay below it
                let k = Scalar::from_bytes_le(&bytes).expect("below q");
                assert_eq!(Point::mul_base(&k), g.scale(&k));
            }
        }

        #[cfg(feature = "table")]
        #[test]
        fn signed_comb_digits_recombine() {
            for k in sample_scalars() {
                let digits = signed_comb_digits(&k);
                assert!(digits.iter().all(|d| (-8..=7).contains(d)));
                // sum(digits[i] * 16^i), by Horner from the top digit
                let sixteen = Scalar::from_u64(16);
                let mut acc = Scalar::zero();
                for d in digits.iter().rev() {
                    let digit = Scalar::from_u64(d.unsigned_abs() as u64);
                    let digit = if *d < 0 { -&digit } else { digit };
                    acc = &(&acc * &sixteen) + &digit;
                }
                assert_eq!(acc, k);
            }
        }

        #[cfg(feature = "table")]
        #[test]
        fn comb_table_entries() {
            // window i, entry j is (j + 1) * 16^i * G
            let mut base = Point::GENERATOR;
            for window in generator_comb().iter() {
                let mut multiple = base.clone();
                for entry in window.iter() {
                    let (x, y) = multiple.to_affine();
                    assert_eq!(entry.x, x);
                    assert_eq!(entry.y, y);
                    assert_eq!(entry.td, &EdCurve::D * &(&x * &y));
                    multiple = &multiple + &base;
                }
                base = base.double_repeat(4);
            }
        }

        #[cfg(feature = "table")]
        #[test]
        fn wnaf_base_table_entries() {
            // entry i is (2i + 1) * G
            let g = Point::GENERATOR;
            let g2 = g.double();
            let mut multiple = g.clone();
            for entry in GENERATOR_WNAF.iter() {
                let (x, y) = multiple.to_affine();
                assert_eq!(entry.x, x);
                assert_eq!(entry.y, y);
                assert_eq!(entry.td, &EdCurve::D * &(&x * &y));
                multiple = &multiple + &g2;
            }
        }

        #[cfg(feature = "table")]
        #[test]
        fn add_cached_affine_matches_add() {
            // the mixed formula is the complete addition: identity, doubling,
            // opposites and the 4-torsion included
            let g = Point::GENERATOR;
            let (t2, t4) = torsion();
            let points = [
                Point::IDENTITY,
                g.clone(),
                g.double(),
                -&g,
                g.scale_bytes(&[7]),
                t2,
                t4.clone(),
                &g + &t4,
            ];
            for p in points.iter() {
                // a Z other than 1 on the left-hand side
                let p = &p.double() - p;
                for q in points.iter() {
                    let (qx, qy) = q.to_affine();
                    let cached = CachedPointAffine::from_affine(&qx, &qy);
                    assert_eq!(p.add_cached_affine(&cached), &p + q);
                    assert_eq!(p.add_cached_affine(&cached.ct_negate(Choice::TRUE)), &p - q);
                    assert_eq!(
                        p.add_cached_affine(&cached.ct_negate(Choice::FALSE)),
                        &p + q
                    );
                    assert_eq!(p.sub_cached_affine(&cached), &p - q);
                }
                assert_eq!(p.add_cached_affine(&CachedPointAffine::IDENTITY), p);
            }
        }

        #[cfg(feature = "table")]
        #[test]
        fn select_from_table_digits() {
            let window = &generator_comb()[0];
            let g = Point::GENERATOR;
            for digit in -8i8..=8 {
                let expected = g.scale(&if digit < 0 {
                    -&Scalar::from_u64(digit.unsigned_abs() as u64)
                } else {
                    Scalar::from_u64(digit as u64)
                });
                let selected = Point::select_from_table(window, digit);
                assert_eq!(
                    Point::IDENTITY.add_cached_affine(&selected),
                    expected,
                    "digit {}",
                    digit
                );
            }
        }

        #[test]
        fn odd_multiples_affine_matches_odd_multiples() {
            // the batch-normalised table holds the same points as the
            // projective one, d*x*y included, which only shows when an entry
            // is added to something other than the identity
            let (_, t4) = torsion();
            for base in [Point::GENERATOR, Point::GENERATOR.scale_bytes(&[11]), t4] {
                let projective = odd_multiples(&base);
                let affine = odd_multiples_affine::<WNAF_LEN>(&base);
                for (i, (a, p)) in affine.iter().zip(projective.iter()).enumerate() {
                    assert_eq!(Point::IDENTITY.add_cached_affine(a), *p, "entry {}", i);
                    let g = Point::GENERATOR.double();
                    assert_eq!(g.add_cached_affine(a), &g + p, "entry {}", i);
                }
            }
        }

        #[test]
        fn precomputed_point_matches_point() {
            let (_, t4) = torsion();
            let bases = [
                Point::IDENTITY,
                Point::GENERATOR,
                Point::GENERATOR.scale(&Scalar::from_u64(0xdead_beef)),
                &Point::GENERATOR + &t4,
            ];
            let zero = Scalar::zero();
            for base in bases.iter() {
                let precomputed = PrecomputedPoint::new(base);
                for k in sample_scalars().iter().chain([zero.clone()].iter()) {
                    assert_eq!(precomputed.scale_vartime(k), base.scale(k));
                    for s in sample_scalars() {
                        assert_eq!(
                            precomputed.double_scalar_mul_base_vartime(&s, k),
                            Point::double_scalar_mul_base_vartime(&s, k, base)
                        );
                    }
                }
                // every digit of the width-7 recoding, positive and negative
                for k in 0..300u64 {
                    let k = Scalar::from_u64(k);
                    assert_eq!(precomputed.scale_vartime(&k), base.scale(&k));
                }
            }
        }
    }
}
