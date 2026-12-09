//! Constant related to known elliptic curves

pub mod sec2;

#[cfg(feature = "hash-to-curve")]
pub mod sec2_h2c;

#[cfg(feature = "sm2")]
pub mod sm2;

#[cfg(feature = "bls12-381")]
pub mod bls12_381;

#[cfg(feature = "jubjub")]
pub mod jubjub;

#[cfg(all(feature = "curve25519", feature = "table"))]
pub mod curve25519;

#[cfg(all(feature = "curve25519", feature = "hash-to-curve"))]
pub mod curve25519_h2c;

#[cfg(all(feature = "curve448", feature = "table"))]
pub mod curve448;
