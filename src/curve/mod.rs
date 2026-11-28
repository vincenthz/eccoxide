//! Generic Curve mathematic and some known specific curve implementation
//!
//! For the generic mathematic:
//! * field: Field abstractions
//! * group: Curve point group abstraction
//! * affine: Affine point on short weierstrass curve
//! * projective: Projective point on short weierstrass curve (complete formulas)
//! * jacobian: Jacobian point on short weierstrass curve (faster, incomplete formulas)
//! * weierstrass: Abstraction for short weierstrass curve
//! * montgomery: Abstraction for montgomery curve
//! * edwards: Abstraction for (twisted) edwards curve
//! * wnaf: utilities for Windowed Non Adjacent Form
//! * hash_to_curve: hashing to curves (RFC 9380), with the suites of each curve
//!
//! For implementation of specific curve:
//! * sec2 (e.g. p192r1, p5p256k1, p256k1, p384r1, p521r1)

pub(crate) mod fiat;

pub mod affine;
pub mod edwards;
pub mod field;
pub mod group;
pub mod jacobian;
pub mod montgomery;
pub mod projective;
pub mod weierstrass;
pub mod wnaf;

#[cfg(feature = "hash-to-curve")]
pub mod hash_to_curve;

pub use field::Sign;
pub use group::CurveGroup;

// exports the SEC2 curves
pub mod sec2;

// SM2 (GB/T 32918 / GM/T 0003): 256-bit prime-field Weierstrass curve, a = -3
#[cfg(feature = "sm2")]
pub mod sm2;

// curve25519 / edwards25519
#[cfg(feature = "curve25519")]
pub mod curve25519;

// curve448 ("Goldilocks")
#[cfg(feature = "curve448")]
pub mod curve448;

// bls12-381
#[cfg(feature = "bls12-381")]
pub mod bls12_381;

// jubjub (twisted Edwards curve over the BLS12-381 scalar field)
#[cfg(feature = "jubjub")]
pub mod jubjub;
