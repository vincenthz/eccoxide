//! Curve p521r1 as defined over the prime field of order 2^521 - 1

use crate::curve::fiat::p521_64::*;
use crate::curve::fiat::p521_scalar_64::*;
use crate::curve::field::{Field, FieldSqrt, Sign};
use crate::curve::{
    affine, projective,
    weierstrass::{WeierstrassCurve, WeierstrassCurveAM3},
};
use crate::mp::ct::{Choice, CtEqual, CtOption, CtZero};
use crate::params::sec2::p521r1::*;
use crate::{
    fiat_define_weierstrass_curve, fiat_define_weierstrass_curve_am3,
    fiat_define_weierstrass_points,
};
use crate::{fiat_field_montgomery_impl, fiat_field_solinas_impl, fiat_field_sqrt_define};

const GM_LIMBS_SIZE: usize = 9;
const FE_LIMBS_SIZE: usize = 9;

fn fiat_p521_nonzero(out: &mut u64, fe: &[u64; FE_LIMBS_SIZE]) -> () {
    let mut bytes = [0u8; 66];
    let fe_tight = fiat_p521_tight_field_element(*fe);
    fiat_p521_to_bytes(&mut bytes, &fe_tight);
    *out = bytes.ct_nonzero().0;
}

const fn fiat_p521_carry_add(
    out: &mut fiat_p521_tight_field_element,
    a: &fiat_p521_tight_field_element,
    b: &fiat_p521_tight_field_element,
) {
    let mut loose = fiat_p521_loose_field_element([0u64; FE_LIMBS_SIZE]);
    fiat_p521_add(&mut loose, a, b);
    fiat_p521_carry(out, &loose)
}

const fn fiat_p521_carry_sub(
    out: &mut fiat_p521_tight_field_element,
    a: &fiat_p521_tight_field_element,
    b: &fiat_p521_tight_field_element,
) {
    let mut loose = fiat_p521_loose_field_element([0u64; FE_LIMBS_SIZE]);
    fiat_p521_sub(&mut loose, a, b);
    fiat_p521_carry(out, &loose);
}

const fn fiat_p521_mul_tight(
    out: &mut fiat_p521_tight_field_element,
    a: &fiat_p521_tight_field_element,
    b: &fiat_p521_tight_field_element,
) {
    let mut a_relaxed = fiat_p521_loose_field_element([0u64; FE_LIMBS_SIZE]);
    let mut b_relaxed = fiat_p521_loose_field_element([0u64; FE_LIMBS_SIZE]);

    fiat_p521_relax(&mut a_relaxed, a);
    fiat_p521_relax(&mut b_relaxed, b);
    fiat_p521_carry_mul(out, &a_relaxed, &b_relaxed);
}

const fn fiat_p521_carry_opp(
    out: &mut fiat_p521_tight_field_element,
    a: &fiat_p521_tight_field_element,
) {
    let mut loose = fiat_p521_loose_field_element([0u64; FE_LIMBS_SIZE]);
    fiat_p521_opp(&mut loose, a);
    fiat_p521_carry(out, &loose)
}

const fn fiat_p521_square_tight(
    out: &mut fiat_p521_tight_field_element,
    a: &fiat_p521_tight_field_element,
) {
    let mut loose = fiat_p521_loose_field_element([0u64; FE_LIMBS_SIZE]);
    fiat_p521_relax(&mut loose, a);
    fiat_p521_carry_square(out, &loose);
}

fiat_field_solinas_impl!(
    #[doc = "Element of the prime field Fp where p = 2^521-1"]
    FieldElement,
    521,
    P_BYTES,
    FE_LIMBS_SIZE,
    fiat_p521_tight_field_element,
    fiat_p521_loose_field_element,
    fiat_p521_carry,
    fiat_p521_relax,
    fiat_p521_nonzero,
    fiat_p521_carry_add,
    fiat_p521_carry_sub,
    fiat_p521_mul_tight,
    fiat_p521_square_tight,
    fiat_p521_carry_opp,
    fiat_p521_to_bytes,
    fiat_p521_from_bytes,
    fiat_p521_selectznz
);
fiat_field_sqrt_define!(FieldElement);

impl FieldElement {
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
        // p-2 = 1*519,0*1,1*1
        assert!(!self.is_zero());

        let x2 = self.square() * self;
        let x3 = x2.square() * self;
        let x6 = x3.square_rep(3) * &x3;
        let x9 = x6.square_rep(3) * &x3;
        let x12 = x6.square_rep(6) * &x6;
        let x24 = x12.square_rep(12) * &x12;
        let x48 = x24.square_rep(24) * &x24;
        let x51 = x48.square_rep(3) * &x3;
        let x102 = x51.square_rep(51) * &x51;
        let x204 = x102.square_rep(102) * &x102;
        let x408 = x204.square_rep(204) * &x204;
        let x510 = x408.square_rep(102) * &x102;
        let x519 = x510.square_rep(9) * &x9;
        x519.square_rep(2) * self
    }

    /// Compute the square root 'x' of the field element such that x*x = self
    pub fn sqrt(&self) -> CtOption<Self> {
        // (p+1)/4 = 1*1,0*519
        let r = self.square_rep(519);
        let r2 = &r * &r;
        CtOption::from((CtEqual::ct_eq(&r2, self), r))
    }
}

fiat_field_montgomery_impl!(
    #[doc = "Element of the prime field Fp for scalar where p is the order of the SECP521R1 curve"]
    Scalar,
    521,
    ORDER_LIMBS,
    GM_LIMBS_SIZE,
    fiat_p521_scalar_non_montgomery_domain_field_element,
    fiat_p521_scalar_nonzero,
    fiat_p521_scalar_add,
    fiat_p521_scalar_sub,
    fiat_p521_scalar_mul,
    fiat_p521_scalar_square,
    fiat_p521_scalar_opp,
    fiat_p521_scalar_to_bytes,
    fiat_p521_scalar_from_bytes,
    fiat_p521_scalar_montgomery_domain_field_element,
    fiat_p521_scalar_to_montgomery,
    fiat_p521_scalar_from_montgomery,
    fiat_p521_scalar_selectznz,
    fiat_p521_scalar_msat,
    fiat_p521_scalar_divstep,
    fiat_p521_scalar_divstep_precomp
);

impl Scalar {
    /// Get the multiplicative inverse
    ///
    /// Note that 0 doesn't have a multiplicative inverse and will result in a panic
    pub fn inverse(&self) -> Self {
        self.inverse_safegcd()
    }

    /// Get the multiplicative inverse
    ///
    /// Note that 0 doesn't have a multiplicative inverse and will result in a panic
    /// TODO this will change to being a method of NonZeroScalar
    pub fn inverse_fermat(&self) -> Self {
        // p-2 = 1*262,0*1,1*1,0*2,1*1,0*1,1*1,0*3,1*2,0*4,1*2,0*1,1*1,0*4,1*4,0*5,1*3,0*1,1*6,0*2,1*1,0*1,1*5,0*2,1*1,0*1,1*2,0*2,1*2,0*1,1*1,0*1,1*2,0*1,1*9,0*2,1*2,0*9,1*1,0*1,1*1,0*2,1*1,0*3,1*4,0*1,1*3,0*4,1*1,0*2,1*2,0*1,1*1,0*2,1*1,0*1,1*3,0*1,1*1,0*6,1*3,0*1,1*3,0*1,1*2,0*1,1*1,0*1,1*3,0*2,1*1,0*2,1*2,0*1,1*3,0*3,1*1,0*3,1*1,0*2,1*2,0*2,1*3,0*3,1*1,0*3,1*4,0*1,1*1,0*1,1*3,0*1,1*1,0*1,1*3,0*1,1*2,0*1,1*2,0*1,1*5,0*1,1*2,0*1,1*3,0*3,1*4,0*1,1*1,0*2,1*1,0*3,1*1,0*2,1*3,0*4,1*2,0*2,1*1,0*7,1*3
        assert!(!self.is_zero());

        let x2 = self.square() * self;
        let x3 = x2.square() * self;
        let x4 = x3.square() * self;
        let x5 = x4.square() * self;
        let x6 = x5.square() * self;
        let x9 = x6.square_rep(3) * &x3;
        let x15 = x9.square_rep(6) * &x6;
        let x30 = x15.square_rep(15) * &x15;
        let x60 = x30.square_rep(30) * &x30;
        let x65 = x60.square_rep(5) * &x5;
        let x130 = x65.square_rep(65) * &x65;
        let x260 = x130.square_rep(130) * &x130;
        let x262 = x260.square_rep(2) * &x2;

        let mut t1 = x262.square_rep(2) * self; // 0*1 1*1
        t1 = t1.square_rep(3) * self; // 0*2 1*1
        t1 = t1.square_rep(2) * self; // 0*1 1*1
        t1 = t1.square_rep(5) * &x2; // 0*3 1*2
        t1 = t1.square_rep(6) * &x2; // 0*4 1*2
        t1 = t1.square_rep(2) * self; // 0*1 1*1
        t1 = t1.square_rep(8) * &x4; // 0*4 1*4
        t1 = t1.square_rep(8) * &x3; // 0*5 1*3
        t1 = t1.square_rep(7) * &x6; // 0*1 1*6
        t1 = t1.square_rep(3) * self; // 0*2 1*1
        t1 = t1.square_rep(6) * &x5; // 0*1 1*5
        t1 = t1.square_rep(3) * self; // 0*2 1*1
        t1 = t1.square_rep(3) * &x2; // 0*1 1*2
        t1 = t1.square_rep(4) * &x2; // 0*2 1*2
        t1 = t1.square_rep(2) * self; // 0*1 1*1
        t1 = t1.square_rep(3) * &x2; // 0*1 1*2
        t1 = t1.square_rep(10) * &x9; // 0*1 1*9
        t1 = t1.square_rep(4) * &x2; // 0*2 1*2
        t1 = t1.square_rep(10) * self; // 0*9 1*1
        t1 = t1.square_rep(2) * self; // 0*1 1*1
        t1 = t1.square_rep(3) * self; // 0*2 1*1
        t1 = t1.square_rep(7) * &x4; // 0*3 1*4
        t1 = t1.square_rep(4) * &x3; // 0*1 1*3
        t1 = t1.square_rep(5) * self; // 0*4 1*1
        t1 = t1.square_rep(4) * &x2; // 0*2 1*2
        t1 = t1.square_rep(2) * self; // 0*1 1*1
        t1 = t1.square_rep(3) * self; // 0*2 1*1
        t1 = t1.square_rep(4) * &x3; // 0*1 1*3
        t1 = t1.square_rep(2) * self; // 0*1 1*1
        t1 = t1.square_rep(9) * &x3; // 0*6 1*3
        t1 = t1.square_rep(4) * &x3; // 0*1 1*3
        t1 = t1.square_rep(3) * &x2; // 0*1 1*2
        t1 = t1.square_rep(2) * self; // 0*1 1*1
        t1 = t1.square_rep(4) * &x3; // 0*1 1*3
        t1 = t1.square_rep(3) * self; // 0*2 1*1
        t1 = t1.square_rep(4) * &x2; // 0*2 1*2
        t1 = t1.square_rep(4) * &x3; // 0*1 1*3
        t1 = t1.square_rep(4) * self; // 0*3 1*1
        t1 = t1.square_rep(4) * self; // 0*3 1*1
        t1 = t1.square_rep(4) * &x2; // 0*2 1*2
        t1 = t1.square_rep(5) * &x3; // 0*2 1*3
        t1 = t1.square_rep(4) * self; // 0*3 1*1
        t1 = t1.square_rep(7) * &x4; // 0*3 1*4
        t1 = t1.square_rep(2) * self; // 0*1 1*1
        t1 = t1.square_rep(4) * &x3; // 0*1 1*3
        t1 = t1.square_rep(2) * self; // 0*1 1*1
        t1 = t1.square_rep(4) * &x3; // 0*1 1*3
        t1 = t1.square_rep(3) * &x2; // 0*1 1*2
        t1 = t1.square_rep(3) * &x2; // 0*1 1*2
        t1 = t1.square_rep(6) * &x5; // 0*1 1*5
        t1 = t1.square_rep(3) * &x2; // 0*1 1*2
        t1 = t1.square_rep(4) * &x3; // 0*1 1*3
        t1 = t1.square_rep(7) * &x4; // 0*3 1*4
        t1 = t1.square_rep(2) * self; // 0*1 1*1
        t1 = t1.square_rep(3) * self; // 0*2 1*1
        t1 = t1.square_rep(4) * self; // 0*3 1*1
        t1 = t1.square_rep(5) * &x3; // 0*2 1*3
        t1 = t1.square_rep(6) * &x2; // 0*4 1*2
        t1 = t1.square_rep(3) * self; // 0*2 1*1
        t1 = t1.square_rep(10) * &x3; // 0*7 1*3
        t1
    }
}

fiat_define_weierstrass_curve!(FieldElement);
fiat_define_weierstrass_points!(FieldElement);
fiat_define_weierstrass_curve_am3!(FieldElement);

// RFC 9380 hashing to the curve
#[cfg(feature = "hash-to-curve")]
use crate::params::sec2_h2c::p521r1 as h2c_params;

#[cfg(feature = "hash-to-curve")]
crate::curve::hash_to_curve::sswu_suite! {
    params: h2c_params,
    hash: crate::curve::hash_to_curve::sha512,
    block: crate::curve::hash_to_curve::SHA512_BLOCK_BYTES,
    l: 98,
    map: direct,
    ro: "P521_XMD:SHA-512_SSWU_RO_",
    nu: "P521_XMD:SHA-512_SSWU_NU_",
}

#[cfg(test)]
mod tests {
    mod fe {
        use super::super::FieldElement;
        use crate::{fiat_field_sqrt_unittest, fiat_field_unittest};

        fiat_field_unittest!(FieldElement);
        crate::fiat_field_safegcd_unittest!(FieldElement);
        fiat_field_sqrt_unittest!(FieldElement);
    }
    mod gm {
        use super::super::Scalar;
        use crate::fiat_field_unittest;
        fiat_field_unittest!(Scalar);
        crate::fiat_field_safegcd_unittest!(Scalar);
    }

    mod point {
        crate::fiat_curve_point_unittest!();
    }
}
