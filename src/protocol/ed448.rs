//! Ed448 signature scheme (RFC 8032), on edwards448.
//!
//! Two variants of RFC 8032 section 5.2 are available:
//!
//! * Ed448, the PureEdDSA variant, which signs the message itself:
//!   [`Keypair::sign`] and [`PublicKey::verify`], with an empty context, or
//!   [`Keypair::sign_ctx`] and [`PublicKey::verify_ctx`] with a [`Context`].
//! * Ed448ph, the HashEdDSA variant, which signs the 64-byte SHAKE256 digest
//!   of the message ([`prehash`]): [`Keypair::sign_prehashed`] and
//!   [`PublicKey::verify_prehashed`]. The message can then be hashed in a
//!   streaming fashion, by any SHAKE256 implementation.
//!
//! The context is the optional (up to 255 bytes) string RFC 8032 binds the
//! signature to, so that signatures made for one purpose are not valid for
//! another. Ed448 and Ed448ph are domain separated from each other as well:
//! a signature of one variant is never valid in the other.
//!
//! Keys, signatures and encoded points use the RFC 8032 little-endian wire
//! format: 57-byte keys and 114-byte signatures. SHAKE256 is provided by the
//! `cryptoxide` crate.
//!
//! To verify many signatures under one key, [`PublicKey::precompute`] decodes
//! the key and builds the table of its multiples once: see
//! [`PrecomputedPublicKey`].
//!
//! Verification is the cofactored check `[4][S]B = [4]R + [4][k]A` that RFC
//! 8032 section 5.2.7 specifies, which accepts any signature the cofactorless
//! check `[S]B = R + [k]A` accepts, and also the ones whose `R` or `A` carry
//! a small-order component.
//!
//! ```
//! use eccoxide::protocol::ed448::{prehash, Context, Keypair};
//!
//! let keypair = Keypair::from_seed([42u8; 57]);
//!
//! let signature = keypair.sign(b"message");
//! assert!(keypair.public().verify(b"message", &signature));
//!
//! let context = Context::new(b"my protocol").expect("at most 255 bytes");
//! let signature = keypair.sign_ctx(&context, b"message");
//! assert!(keypair.public().verify_ctx(&context, b"message", &signature));
//! assert!(!keypair.public().verify(b"message", &signature));
//!
//! let digest = prehash(b"message");
//! let signature = keypair.sign_prehashed(&Context::EMPTY, &digest);
//! assert!(keypair.public().verify_prehashed(&Context::EMPTY, &digest, &signature));
//! ```

use crate::curve::curve448::{FieldElement, Point, PrecomputedPoint, Scalar};
use crate::curve::field::Sign;
use cryptoxide::hashing::shake::Shake256;

/// Size of a secret key (the seed), in bytes
pub const SECRET_KEY_LENGTH: usize = 57;

/// Size of a public key (an encoded point), in bytes
pub const PUBLIC_KEY_LENGTH: usize = 57;

/// Size of a signature (`R || S`), in bytes
pub const SIGNATURE_LENGTH: usize = 114;

/// Size of the message digest that Ed448ph signs, in bytes
pub const PREHASH_LENGTH: usize = 64;

/// Maximum size of a [`Context`], in bytes
pub const CONTEXT_MAX_LENGTH: usize = 255;

/// Size of the SHAKE256 outputs the scheme reduces into scalars
const DIGEST_LENGTH: usize = 114;

/// The message digest of Ed448ph: SHAKE256 of the message with a 64-byte
/// output, as RFC 8032 section 5.2 defines `PH`.
///
/// Any SHAKE256 implementation computes the same digest, so long messages can
/// be hashed incrementally and their digest handed to
/// [`Keypair::sign_prehashed`] or [`PublicKey::verify_prehashed`].
pub fn prehash(message: &[u8]) -> [u8; PREHASH_LENGTH] {
    let mut h = Shake256::new();
    h.update_mut(message);
    h.finalize()
}

/// A context string: up to 255 bytes that RFC 8032 binds a signature to.
///
/// A signature made under a context only verifies under the same context.
/// The empty context, [`Context::EMPTY`], is the one [`Keypair::sign`] and
/// [`PublicKey::verify`] use.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Context<'a>(&'a [u8]);

impl<'a> Context<'a> {
    /// The empty context.
    pub const EMPTY: Context<'static> = Context(&[]);

    /// A context from its bytes, or `None` if there are more than
    /// [`CONTEXT_MAX_LENGTH`] of them.
    pub const fn new(context: &'a [u8]) -> Option<Self> {
        if context.len() > CONTEXT_MAX_LENGTH {
            None
        } else {
            Some(Context(context))
        }
    }

    /// The bytes of the context.
    pub const fn as_bytes(&self) -> &'a [u8] {
        self.0
    }
}

/// What the scheme signs: the message itself (Ed448) or its digest (Ed448ph),
/// the `F` flag of `dom4(F, C)`.
#[derive(Clone, Copy)]
enum Variant {
    Pure = 0,
    Prehashed = 1,
}

/// SHAKE256 of `dom4(variant, context)` followed by the concatenation of all
/// the given slices, with a 114-byte output, reduced modulo q.
///
/// The `dom4` prefix is `"SigEd448" || octet(F) || octet(len(C)) || C`.
/// Unlike Ed25519, Ed448 always includes it, empty context included.
fn hash_to_scalar(variant: Variant, context: &Context, slices: &[&[u8]]) -> Scalar {
    let mut h = Shake256::new();
    h.update_mut(b"SigEd448");
    // a Context is at most 255 bytes long, so its length fits the octet
    h.update_mut(&[variant as u8, context.0.len() as u8]);
    h.update_mut(context.0);
    for s in slices {
        h.update_mut(s);
    }
    let digest: [u8; DIGEST_LENGTH] = h.finalize();
    Scalar::init_from_bytes_mod_order_le(&digest)
}

/// Encode a point to its 57-byte RFC 8032 representation: little-endian y with
/// the low bit of x stored in the most significant bit of the last byte.
fn encode_point(p: &Point) -> [u8; PUBLIC_KEY_LENGTH] {
    let (y, x_sign) = p.compress();
    let mut out = [0u8; PUBLIC_KEY_LENGTH];
    out[..56].copy_from_slice(&y.to_bytes_le());
    if x_sign == Sign::Negative {
        out[56] = 0x80;
    }
    out
}

/// Decode a 57-byte RFC 8032 point, rejecting non-canonical or off-curve
/// inputs.
fn decode_point(bytes: &[u8; PUBLIC_KEY_LENGTH]) -> Option<Point> {
    // y is the 455 low bits: bits 448 to 454 set means y >= p
    if bytes[56] & 0x7f != 0 {
        return None;
    }
    let mut y_le = [0u8; 56];
    y_le.copy_from_slice(&bytes[..56]);
    // y must be a canonical field element (< p)
    let y = FieldElement::from_bytes_le(&y_le)?;
    let x_sign = if bytes[56] >> 7 == 1 {
        Sign::Negative
    } else {
        Sign::Positive
    };
    // rejects the x = 0 with the sign bit set encodings as well
    Point::decompress(&y, x_sign)
}

/// Decode the 57-byte little-endian S of a signature, rejecting S >= q.
fn decode_scalar(bytes: &[u8]) -> Option<Scalar> {
    // q < 2^446, so the last byte of a canonical S is zero
    if bytes[56] != 0 {
        return None;
    }
    let mut s_le = [0u8; 56];
    s_le.copy_from_slice(&bytes[..56]);
    Scalar::from_bytes_le(&s_le)
}

/// Expand a 57-byte seed into the secret scalar (mod q) and the nonce prefix.
fn expand_secret(seed: &[u8; SECRET_KEY_LENGTH]) -> (Scalar, [u8; 57]) {
    let mut h = Shake256::new();
    h.update_mut(seed);
    let digest: [u8; DIGEST_LENGTH] = h.finalize();

    // clamp: clear the 2 low bits (the cofactor 4), set the highest bit of
    // the 448-bit scalar, and clear the last byte
    let mut s = [0u8; 57];
    s.copy_from_slice(&digest[..57]);
    s[0] &= 0xfc;
    s[55] |= 0x80;
    s[56] = 0;

    let mut prefix = [0u8; 57];
    prefix.copy_from_slice(&digest[57..]);
    (Scalar::init_from_bytes_mod_order_le(&s), prefix)
}

/// Core signing, given the expanded secret scalar `s`, the nonce `prefix`, the
/// *already-encoded* public key `public` (A), and the message or digest
/// `message` (`PH(M)`) signed under `variant` and `context`.
fn sign_with_public(
    s: &Scalar,
    prefix: &[u8; 57],
    public: &[u8; PUBLIC_KEY_LENGTH],
    variant: Variant,
    context: &Context,
    message: &[u8],
) -> [u8; SIGNATURE_LENGTH] {
    // r = SHAKE256(dom4(F, C) || prefix || PH(M), 114) mod q ; R = [r]B
    let r = hash_to_scalar(variant, context, &[&prefix[..], message]);
    let r_encoded = encode_point(&Point::mul_base(&r));

    // k = SHAKE256(dom4(F, C) || R || A || PH(M), 114) mod q
    let k = hash_to_scalar(variant, context, &[&r_encoded[..], &public[..], message]);

    // S = (r + k * s) mod q, on 57 bytes: the last one is zero
    let big_s = &r + &(&k * s);

    let mut sig = [0u8; SIGNATURE_LENGTH];
    sig[..57].copy_from_slice(&r_encoded);
    sig[57..113].copy_from_slice(&big_s.to_bytes_le());
    sig
}

fn sign(
    seed: &[u8; SECRET_KEY_LENGTH],
    variant: Variant,
    context: &Context,
    message: &[u8],
) -> [u8; SIGNATURE_LENGTH] {
    // A bare seed has no cached public key, so A must be derived here.
    let (s, prefix) = expand_secret(seed);
    let public = encode_point(&Point::mul_base(&s));
    sign_with_public(&s, &prefix, &public, variant, context, message)
}

/// The verification equation, common to [`PublicKey`] and
/// [`PrecomputedPublicKey`], which differ in how they reach `-A`.
///
/// `lhs` is handed `(S, k)` and must return `[S]B + [k](-A)`.
fn verify_equation(
    public: &[u8; PUBLIC_KEY_LENGTH],
    variant: Variant,
    context: &Context,
    message: &[u8],
    sig: &[u8; SIGNATURE_LENGTH],
    lhs: impl FnOnce(&Scalar, &Scalar) -> Point,
) -> bool {
    let mut r_encoded = [0u8; 57];
    r_encoded.copy_from_slice(&sig[..57]);
    let r_point = match decode_point(&r_encoded) {
        Some(p) => p,
        None => return false,
    };
    let big_s = match decode_scalar(&sig[57..]) {
        Some(s) => s,
        None => return false,
    };

    // k = SHAKE256(dom4(F, C) || R || A || PH(M), 114) mod q
    let k = hash_to_scalar(variant, context, &[&r_encoded[..], &public[..], message]);

    // accept iff [4]([S]B - [k]A - R) is the identity. Every value is public,
    // so the two multiplications interleave into one variable-time operation
    let check = &lhs(&big_s, &k) - &r_point;
    check.mul_by_cofactor().is_identity()
}

fn verify(
    public: &[u8; PUBLIC_KEY_LENGTH],
    variant: Variant,
    context: &Context,
    message: &[u8],
    sig: &[u8; SIGNATURE_LENGTH],
) -> bool {
    let neg_a = match decode_point(public) {
        Some(p) => -&p,
        None => return false,
    };
    verify_equation(public, variant, context, message, sig, |s, k| {
        Point::double_scalar_mul_base_vartime(s, k, &neg_a)
    })
}

/// An Ed448 secret key: the 57-byte seed from which everything is derived.
#[derive(Clone)]
pub struct SecretKey([u8; SECRET_KEY_LENGTH]);

/// An Ed448 public key (57-byte compressed point).
#[derive(Clone, PartialEq, Eq)]
pub struct PublicKey([u8; PUBLIC_KEY_LENGTH]);

/// An Ed448 signature (114 bytes: `R || S`).
///
/// Ed448 and Ed448ph signatures share this format, and so does every context;
/// what a signature was made for is only checked by verifying it.
#[derive(Clone, PartialEq, Eq)]
pub struct Signature([u8; SIGNATURE_LENGTH]);

/// An Ed448 keypair.
///
/// Holds the expanded secret (the scalar and nonce prefix) and the public key,
/// all derived once at construction, so signing needs neither to re-hash the
/// seed nor to recompute the public key.
#[derive(Clone)]
pub struct Keypair {
    secret: SecretKey,
    public: PublicKey,
    // expanded secret, cached for fast repeated signing
    scalar: Scalar,
    prefix: [u8; 57],
}

impl SecretKey {
    pub fn from_bytes(seed: [u8; SECRET_KEY_LENGTH]) -> Self {
        SecretKey(seed)
    }
    pub fn to_bytes(&self) -> [u8; SECRET_KEY_LENGTH] {
        self.0
    }

    /// Derive the matching public key.
    pub fn public_key(&self) -> PublicKey {
        let (s, _) = expand_secret(&self.0);
        PublicKey(encode_point(&Point::mul_base(&s)))
    }

    /// Sign a message (Ed448, empty context).
    pub fn sign(&self, message: &[u8]) -> Signature {
        self.sign_ctx(&Context::EMPTY, message)
    }

    /// Sign a message under a context (Ed448).
    pub fn sign_ctx(&self, context: &Context, message: &[u8]) -> Signature {
        Signature(sign(&self.0, Variant::Pure, context, message))
    }

    /// Sign the [`prehash`] digest of a message under a context (Ed448ph).
    pub fn sign_prehashed(&self, context: &Context, digest: &[u8; PREHASH_LENGTH]) -> Signature {
        Signature(sign(&self.0, Variant::Prehashed, context, digest))
    }
}

impl PublicKey {
    pub fn from_bytes(bytes: [u8; PUBLIC_KEY_LENGTH]) -> Self {
        PublicKey(bytes)
    }
    pub fn to_bytes(&self) -> [u8; PUBLIC_KEY_LENGTH] {
        self.0
    }

    /// Verify an Ed448 signature over `message`, made with the empty context.
    pub fn verify(&self, message: &[u8], signature: &Signature) -> bool {
        self.verify_ctx(&Context::EMPTY, message, signature)
    }

    /// Verify an Ed448 signature over `message`, made under `context`.
    pub fn verify_ctx(&self, context: &Context, message: &[u8], signature: &Signature) -> bool {
        verify(&self.0, Variant::Pure, context, message, &signature.0)
    }

    /// Verify an Ed448ph signature over the [`prehash`] digest of a message,
    /// made under `context`.
    pub fn verify_prehashed(
        &self,
        context: &Context,
        digest: &[u8; PREHASH_LENGTH],
        signature: &Signature,
    ) -> bool {
        verify(&self.0, Variant::Prehashed, context, digest, &signature.0)
    }

    /// Do the part of verification that depends on the key alone, once, for
    /// verifying many signatures under this key.
    ///
    /// `None` if the key is not a valid point encoding
    pub fn precompute(&self) -> Option<PrecomputedPublicKey> {
        PrecomputedPublicKey::new(self)
    }
}

/// An Ed448 public key with the per-key half of verification already done.
///
/// [`PublicKey::verify`] starts every signature by decompressing the 57 bytes
/// of the key into a curve point (a field square root), and builds a small
/// table of the multiples of that point for the double-scalar
/// multiplication. A `PrecomputedPublicKey` pays for both once, with a wider
/// table, which makes verifying many signatures under the *same* key faster.
///
/// This is a *precomputation*, not batch verification: signatures are still
/// verified one by one, with exactly the same accept/reject decision as
/// [`PublicKey`] makes, for every variant and context.
///
/// ```
/// # use eccoxide::protocol::ed448::Keypair;
/// let keypair = Keypair::from_seed([42u8; 57]);
/// let messages: [&[u8]; 2] = [b"first", b"second"];
/// let signatures = messages.map(|m| keypair.sign(m));
///
/// let public = keypair.public().precompute().expect("a key we just built");
/// for (message, signature) in messages.iter().zip(signatures.iter()) {
///     assert!(public.verify(message, signature));
/// }
/// ```
#[derive(Clone)]
pub struct PrecomputedPublicKey {
    /// the key as it sits on the wire: `k = H(dom4 || R || A || PH(M))`
    /// hashes the encoding, not the point, so the bytes are needed as well as
    /// the table
    encoded: [u8; PUBLIC_KEY_LENGTH],
    /// the multiples of `-A`, the form the verification equation reads
    neg_multiples: PrecomputedPoint,
}

impl PrecomputedPublicKey {
    /// Precompute the verification table of `public`, or `None` if it is not a
    /// valid point encoding.
    pub fn new(public: &PublicKey) -> Option<Self> {
        let a_point = decode_point(&public.0)?;
        Some(PrecomputedPublicKey {
            encoded: public.0,
            neg_multiples: PrecomputedPoint::new(&-&a_point),
        })
    }

    /// The public key the precomputation was built from.
    pub fn public_key(&self) -> PublicKey {
        PublicKey(self.encoded)
    }

    pub fn to_bytes(&self) -> [u8; PUBLIC_KEY_LENGTH] {
        self.encoded
    }

    /// Verify an Ed448 signature over `message`, made with the empty context,
    /// accepting exactly what [`PublicKey::verify`] accepts.
    pub fn verify(&self, message: &[u8], signature: &Signature) -> bool {
        self.verify_ctx(&Context::EMPTY, message, signature)
    }

    /// Verify an Ed448 signature over `message`, made under `context`,
    /// accepting exactly what [`PublicKey::verify_ctx`] accepts.
    pub fn verify_ctx(&self, context: &Context, message: &[u8], signature: &Signature) -> bool {
        self.verify_variant(Variant::Pure, context, message, signature)
    }

    /// Verify an Ed448ph signature over the [`prehash`] digest of a message,
    /// made under `context`, accepting exactly what
    /// [`PublicKey::verify_prehashed`] accepts.
    pub fn verify_prehashed(
        &self,
        context: &Context,
        digest: &[u8; PREHASH_LENGTH],
        signature: &Signature,
    ) -> bool {
        self.verify_variant(Variant::Prehashed, context, digest, signature)
    }

    fn verify_variant(
        &self,
        variant: Variant,
        context: &Context,
        message: &[u8],
        signature: &Signature,
    ) -> bool {
        verify_equation(
            &self.encoded,
            variant,
            context,
            message,
            &signature.0,
            |s, k| self.neg_multiples.double_scalar_mul_base_vartime(s, k),
        )
    }
}

impl Signature {
    pub fn from_bytes(bytes: [u8; SIGNATURE_LENGTH]) -> Self {
        Signature(bytes)
    }
    pub fn to_bytes(&self) -> [u8; SIGNATURE_LENGTH] {
        self.0
    }
}

impl Keypair {
    /// Build a keypair from a 57-byte seed.
    pub fn from_seed(seed: [u8; SECRET_KEY_LENGTH]) -> Self {
        // expand the seed once, reusing it for both the public key and the
        // cached signing material
        let (scalar, prefix) = expand_secret(&seed);
        let public = PublicKey(encode_point(&Point::mul_base(&scalar)));
        Keypair {
            secret: SecretKey::from_bytes(seed),
            public,
            scalar,
            prefix,
        }
    }

    pub fn public(&self) -> &PublicKey {
        &self.public
    }
    pub fn secret(&self) -> &SecretKey {
        &self.secret
    }

    /// Sign a message (Ed448, empty context).
    ///
    /// Uses the cached expanded secret and public key, so this performs a single
    /// fixed-base scalar multiplication (for the nonce point R) instead of the
    /// two that signing from a bare seed would need.
    pub fn sign(&self, message: &[u8]) -> Signature {
        self.sign_ctx(&Context::EMPTY, message)
    }

    /// Sign a message under a context (Ed448).
    pub fn sign_ctx(&self, context: &Context, message: &[u8]) -> Signature {
        Signature(sign_with_public(
            &self.scalar,
            &self.prefix,
            &self.public.0,
            Variant::Pure,
            context,
            message,
        ))
    }

    /// Sign the [`prehash`] digest of a message under a context (Ed448ph).
    pub fn sign_prehashed(&self, context: &Context, digest: &[u8; PREHASH_LENGTH]) -> Signature {
        Signature(sign_with_public(
            &self.scalar,
            &self.prefix,
            &self.public.0,
            Variant::Prehashed,
            context,
            digest,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use alloc::vec::Vec;

    fn hex<const N: usize>(s: &str) -> [u8; N] {
        assert_eq!(s.len(), 2 * N);
        let mut out = [0u8; N];
        for (i, b) in out.iter_mut().enumerate() {
            *b = u8::from_str_radix(&s[i * 2..i * 2 + 2], 16).unwrap();
        }
        out
    }

    fn hex_vec(s: &str) -> Vec<u8> {
        (0..s.len() / 2)
            .map(|i| u8::from_str_radix(&s[i * 2..i * 2 + 2], 16).unwrap())
            .collect()
    }

    struct Vector {
        secret: &'static str,
        public: &'static str,
        message: &'static str,
        context: &'static str,
        signature: &'static str,
    }

    // RFC 8032, section 7.4 (Ed448) and 7.5 (Ed448ph). Cross-checked against
    // an independent implementation of RFC 8032 section 5.2.
    const ED448_VECTORS: &[Vector] = &[
        // Blank
        Vector {
            secret: concat!(
                "6c82a562cb808d10d632be89c8513ebf6c929f34ddfa8c9f63c9960ef6e348a3",
                "528c8a3fcc2f044e39a3fc5b94492f8f032e7549a20098f95b",
            ),
            public: concat!(
                "5fd7449b59b461fd2ce787ec616ad46a1da1342485a70e1f8a0ea75d80e96778",
                "edf124769b46c7061bd6783df1e50f6cd1fa1abeafe8256180",
            ),
            message: "",
            context: "",
            signature: concat!(
                "533a37f6bbe457251f023c0d88f976ae2dfb504a843e34d2074fd823d41a591f",
                "2b233f034f628281f2fd7a22ddd47d7828c59bd0a21bfd3980ff0d2028d4b18a",
                "9df63e006c5d1c2d345b925d8dc00b4104852db99ac5c7cdda8530a113a0f4db",
                "b61149f05a7363268c71d95808ff2e652600",
            ),
        },
        // 1 octet
        Vector {
            secret: concat!(
                "c4eab05d357007c632f3dbb48489924d552b08fe0c353a0d4a1f00acda2c463a",
                "fbea67c5e8d2877c5e3bc397a659949ef8021e954e0a12274e",
            ),
            public: concat!(
                "43ba28f430cdff456ae531545f7ecd0ac834a55d9358c0372bfa0c6c6798c086",
                "6aea01eb00742802b8438ea4cb82169c235160627b4c3a9480",
            ),
            message: "03",
            context: "",
            signature: concat!(
                "26b8f91727bd62897af15e41eb43c377efb9c610d48f2335cb0bd0087810f435",
                "2541b143c4b981b7e18f62de8ccdf633fc1bf037ab7cd779805e0dbcc0aae1cb",
                "cee1afb2e027df36bc04dcecbf154336c19f0af7e0a6472905e799f1953d2a0f",
                "f3348ab21aa4adafd1d234441cf807c03a00",
            ),
        },
        // 1 octet (with context)
        Vector {
            secret: concat!(
                "c4eab05d357007c632f3dbb48489924d552b08fe0c353a0d4a1f00acda2c463a",
                "fbea67c5e8d2877c5e3bc397a659949ef8021e954e0a12274e",
            ),
            public: concat!(
                "43ba28f430cdff456ae531545f7ecd0ac834a55d9358c0372bfa0c6c6798c086",
                "6aea01eb00742802b8438ea4cb82169c235160627b4c3a9480",
            ),
            message: "03",
            context: "666f6f",
            signature: concat!(
                "d4f8f6131770dd46f40867d6fd5d5055de43541f8c5e35abbcd001b32a89f7d2",
                "151f7647f11d8ca2ae279fb842d607217fce6e042f6815ea000c85741de5c8da",
                "1144a6a1aba7f96de42505d7a7298524fda538fccbbb754f578c1cad10d54d0d",
                "5428407e85dcbc98a49155c13764e66c3c00",
            ),
        },
        // 11 octets
        Vector {
            secret: concat!(
                "cd23d24f714274e744343237b93290f511f6425f98e64459ff203e8985083ffd",
                "f60500553abc0e05cd02184bdb89c4ccd67e187951267eb328",
            ),
            public: concat!(
                "dcea9e78f35a1bf3499a831b10b86c90aac01cd84b67a0109b55a36e9328b1e3",
                "65fce161d71ce7131a543ea4cb5f7e9f1d8b00696447001400",
            ),
            message: "0c3e544074ec63b0265e0c",
            context: "",
            signature: concat!(
                "1f0a8888ce25e8d458a21130879b840a9089d999aaba039eaf3e3afa090a09d3",
                "89dba82c4ff2ae8ac5cdfb7c55e94d5d961a29fe0109941e00b8dbdeea6d3b05",
                "1068df7254c0cdc129cbe62db2dc957dbb47b51fd3f213fb8698f064774250a5",
                "028961c9bf8ffd973fe5d5c206492b140e00",
            ),
        },
        // 12 octets
        Vector {
            secret: concat!(
                "258cdd4ada32ed9c9ff54e63756ae582fb8fab2ac721f2c8e676a72768513d93",
                "9f63dddb55609133f29adf86ec9929dccb52c1c5fd2ff7e21b",
            ),
            public: concat!(
                "3ba16da0c6f2cc1f30187740756f5e798d6bc5fc015d7c63cc9510ee3fd44adc",
                "24d8e968b6e46e6f94d19b945361726bd75e149ef09817f580",
            ),
            message: "64a65f3cdedcdd66811e2915",
            context: "",
            signature: concat!(
                "7eeeab7c4e50fb799b418ee5e3197ff6bf15d43a14c34389b59dd1a7b1b85b4a",
                "e90438aca634bea45e3a2695f1270f07fdcdf7c62b8efeaf00b45c2c96ba457e",
                "b1a8bf075a3db28e5c24f6b923ed4ad747c3c9e03c7079efb87cb110d3a99861",
                "e72003cbae6d6b8b827e4e6c143064ff3c00",
            ),
        },
        // 13 octets
        Vector {
            secret: concat!(
                "7ef4e84544236752fbb56b8f31a23a10e42814f5f55ca037cdcc11c64c9a3b29",
                "49c1bb60700314611732a6c2fea98eebc0266a11a93970100e",
            ),
            public: concat!(
                "b3da079b0aa493a5772029f0467baebee5a8112d9d3a22532361da294f7bb381",
                "5c5dc59e176b4d9f381ca0938e13c6c07b174be65dfa578e80",
            ),
            message: "64a65f3cdedcdd66811e2915e7",
            context: "",
            signature: concat!(
                "6a12066f55331b6c22acd5d5bfc5d71228fbda80ae8dec26bdd306743c5027cb",
                "4890810c162c027468675ecf645a83176c0d7323a2ccde2d80efe5a1268e8aca",
                "1d6fbc194d3f77c44986eb4ab4177919ad8bec33eb47bbb5fc6e28196fd1caf5",
                "6b4e7e0ba5519234d047155ac727a1053100",
            ),
        },
        // 64 octets
        Vector {
            secret: concat!(
                "d65df341ad13e008567688baedda8e9dcdc17dc024974ea5b4227b6530e339bf",
                "f21f99e68ca6968f3cca6dfe0fb9f4fab4fa135d5542ea3f01",
            ),
            public: concat!(
                "df9705f58edbab802c7f8363cfe5560ab1c6132c20a9f1dd163483a26f8ac53a",
                "39d6808bf4a1dfbd261b099bb03b3fb50906cb28bd8a081f00",
            ),
            message: concat!(
                "bd0f6a3747cd561bdddf4640a332461a4a30a12a434cd0bf40d766d9c6d458e5",
                "512204a30c17d1f50b5079631f64eb3112182da3005835461113718d1a5ef944",
            ),
            context: "",
            signature: concat!(
                "554bc2480860b49eab8532d2a533b7d578ef473eeb58c98bb2d0e1ce488a98b1",
                "8dfde9b9b90775e67f47d4a1c3482058efc9f40d2ca033a0801b63d45b3b722e",
                "f552bad3b4ccb667da350192b61c508cf7b6b5adadc2c8d9a446ef003fb05cba",
                "5f30e88e36ec2703b349ca229c2670833900",
            ),
        },
        // 256 octets
        Vector {
            secret: concat!(
                "2ec5fe3c17045abdb136a5e6a913e32ab75ae68b53d2fc149b77e504132d3756",
                "9b7e766ba74a19bd6162343a21c8590aa9cebca9014c636df5",
            ),
            public: concat!(
                "79756f014dcfe2079f5dd9e718be4171e2ef2486a08f25186f6bff43a9936b9b",
                "fe12402b08ae65798a3d81e22e9ec80e7690862ef3d4ed3a00",
            ),
            message: concat!(
                "15777532b0bdd0d1389f636c5f6b9ba734c90af572877e2d272dd078aa1e567c",
                "fa80e12928bb542330e8409f3174504107ecd5efac61ae7504dabe2a602ede89",
                "e5cca6257a7c77e27a702b3ae39fc769fc54f2395ae6a1178cab4738e543072f",
                "c1c177fe71e92e25bf03e4ecb72f47b64d0465aaea4c7fad372536c8ba516a60",
                "39c3c2a39f0e4d832be432dfa9a706a6e5c7e19f397964ca4258002f7c0541b5",
                "90316dbc5622b6b2a6fe7a4abffd96105eca76ea7b98816af0748c10df048ce0",
                "12d901015a51f189f3888145c03650aa23ce894c3bd889e030d565071c59f409",
                "a9981b51878fd6fc110624dcbcde0bf7a69ccce38fabdf86f3bef6044819de11",
            ),
            context: "",
            signature: concat!(
                "c650ddbb0601c19ca11439e1640dd931f43c518ea5bea70d3dcde5f4191fe53f",
                "00cf966546b72bcc7d58be2b9badef28743954e3a44a23f880e8d4f1cfce2d7a",
                "61452d26da05896f0a50da66a239a8a188b6d825b3305ad77b73fbac0836ecc6",
                "0987fd08527c1a8e80d5823e65cafe2a3d00",
            ),
        },
        // 1023 octets
        Vector {
            secret: concat!(
                "872d093780f5d3730df7c212664b37b8a0f24f56810daa8382cd4fa3f77634ec",
                "44dc54f1c2ed9bea86fafb7632d8be199ea165f5ad55dd9ce8",
            ),
            public: concat!(
                "a81b2e8a70a5ac94ffdbcc9badfc3feb0801f258578bb114ad44ece1ec0e799d",
                "a08effb81c5d685c0c56f64eecaef8cdf11cc38737838cf400",
            ),
            message: concat!(
                "6ddf802e1aae4986935f7f981ba3f0351d6273c0a0c22c9c0e8339168e675412",
                "a3debfaf435ed651558007db4384b650fcc07e3b586a27a4f7a00ac8a6fec2cd",
                "86ae4bf1570c41e6a40c931db27b2faa15a8cedd52cff7362c4e6e23daec0fbc",
                "3a79b6806e316efcc7b68119bf46bc76a26067a53f296dafdbdc11c77f7777e9",
                "72660cf4b6a9b369a6665f02e0cc9b6edfad136b4fabe723d2813db3136cfde9",
                "b6d044322fee2947952e031b73ab5c603349b307bdc27bc6cb8b8bbd7bd32321",
                "9b8033a581b59eadebb09b3c4f3d2277d4f0343624acc817804728b25ab79717",
                "2b4c5c21a22f9c7839d64300232eb66e53f31c723fa37fe387c7d3e50bdf9813",
                "a30e5bb12cf4cd930c40cfb4e1fc622592a49588794494d56d24ea4b40c89fc0",
                "596cc9ebb961c8cb10adde976a5d602b1c3f85b9b9a001ed3c6a4d3b1437f520",
                "96cd1956d042a597d561a596ecd3d1735a8d570ea0ec27225a2c4aaff26306d1",
                "526c1af3ca6d9cf5a2c98f47e1c46db9a33234cfd4d81f2c98538a09ebe76998",
                "d0d8fd25997c7d255c6d66ece6fa56f11144950f027795e653008f4bd7ca2dee",
                "85d8e90f3dc315130ce2a00375a318c7c3d97be2c8ce5b6db41a6254ff264fa6",
                "155baee3b0773c0f497c573f19bb4f4240281f0b1f4f7be857a4e59d416c06b4",
                "c50fa09e1810ddc6b1467baeac5a3668d11b6ecaa901440016f389f80acc4db9",
                "77025e7f5924388c7e340a732e554440e76570f8dd71b7d640b3450d1fd5f041",
                "0a18f9a3494f707c717b79b4bf75c98400b096b21653b5d217cf3565c9597456",
                "f70703497a078763829bc01bb1cbc8fa04eadc9a6e3f6699587a9e75c94e5bab",
                "0036e0b2e711392cff0047d0d6b05bd2a588bc109718954259f1d86678a579a3",
                "120f19cfb2963f177aeb70f2d4844826262e51b80271272068ef5b3856fa8535",
                "aa2a88b2d41f2a0e2fda7624c2850272ac4a2f561f8f2f7a318bfd5caf969614",
                "9e4ac824ad3460538fdc25421beec2cc6818162d06bbed0c40a387192349db67",
                "a118bada6cd5ab0140ee273204f628aad1c135f770279a651e24d8c14d75a605",
                "9d76b96a6fd857def5e0b354b27ab937a5815d16b5fae407ff18222c6d1ed263",
                "be68c95f32d908bd895cd76207ae726487567f9a67dad79abec316f683b17f2d",
                "02bf07e0ac8b5bc6162cf94697b3c27cd1fea49b27f23ba2901871962506520c",
                "392da8b6ad0d99f7013fbc06c2c17a569500c8a7696481c1cd33e9b14e40b82e",
                "79a5f5db82571ba97bae3ad3e0479515bb0e2b0f3bfcd1fd33034efc6245eddd",
                "7ee2086ddae2600d8ca73e214e8c2b0bdb2b047c6a464a562ed77b73d2d841c4",
                "b34973551257713b753632efba348169abc90a68f42611a40126d7cb21b58695",
                "568186f7e569d2ff0f9e745d0487dd2eb997cafc5abf9dd102e62ff66cba87",
            ),
            context: "",
            signature: concat!(
                "e301345a41a39a4d72fff8df69c98075a0cc082b802fc9b2b6bc503f926b65bd",
                "df7f4c8f1cb49f6396afc8a70abe6d8aef0db478d4c6b2970076c6a0484fe76d",
                "76b3a97625d79f1ce240e7c576750d295528286f719b413de9ada3e8eb78ed57",
                "3603ce30d8bb761785dc30dbc320869e1a00",
            ),
        },
    ];
    const ED448PH_VECTORS: &[Vector] = &[
        // TEST abc
        Vector {
            secret: concat!(
                "833fe62409237b9d62ec77587520911e9a759cec1d19755b7da901b96dca3d42",
                "ef7822e0d5104127dc05d6dbefde69e3ab2cec7c867c6e2c49",
            ),
            public: concat!(
                "259b71c19f83ef77a7abd26524cbdb3161b590a48f7d17de3ee0ba9c52beb743",
                "c09428a131d6b1b57303d90d8132c276d5ed3d5d01c0f53880",
            ),
            message: "616263",
            context: "",
            signature: concat!(
                "822f6901f7480f3d5f562c592994d9693602875614483256505600bbc281ae38",
                "1f54d6bce2ea911574932f52a4e6cadd78769375ec3ffd1b801a0d9b3f4030cd",
                "433964b6457ea39476511214f97469b57dd32dbc560a9a94d00bff07620464a3",
                "ad203df7dc7ce360c3cd3696d9d9fab90f00",
            ),
        },
        // TEST abc (with context)
        Vector {
            secret: concat!(
                "833fe62409237b9d62ec77587520911e9a759cec1d19755b7da901b96dca3d42",
                "ef7822e0d5104127dc05d6dbefde69e3ab2cec7c867c6e2c49",
            ),
            public: concat!(
                "259b71c19f83ef77a7abd26524cbdb3161b590a48f7d17de3ee0ba9c52beb743",
                "c09428a131d6b1b57303d90d8132c276d5ed3d5d01c0f53880",
            ),
            message: "616263",
            context: "666f6f",
            signature: concat!(
                "c32299d46ec8ff02b54540982814dce9a05812f81962b649d528095916a2aa48",
                "1065b1580423ef927ecf0af5888f90da0f6a9a85ad5dc3f280d91224ba9911a3",
                "653d00e484e2ce232521481c8658df304bb7745a73514cdb9bf3e15784ab7128",
                "4f8d0704a608c54a6b62d97beb511d132100",
            ),
        },
    ];

    #[test]
    fn rfc8032_ed448() {
        for v in ED448_VECTORS {
            let seed: [u8; 57] = hex(v.secret);
            let expected_pub: [u8; 57] = hex(v.public);
            let expected_sig: [u8; 114] = hex(v.signature);
            let message = hex_vec(v.message);
            let context_bytes = hex_vec(v.context);
            let context = Context::new(&context_bytes).unwrap();

            let sk = SecretKey::from_bytes(seed);
            let pk = sk.public_key();
            assert_eq!(pk.to_bytes(), expected_pub, "public key mismatch");

            let sig = sk.sign_ctx(&context, &message);
            assert_eq!(sig.to_bytes(), expected_sig, "signature mismatch");

            let kp = Keypair::from_seed(seed);
            assert!(kp.public() == &pk);
            assert_eq!(kp.sign_ctx(&context, &message).to_bytes(), expected_sig);
            if context_bytes.is_empty() {
                assert_eq!(kp.sign(&message).to_bytes(), expected_sig);
                assert_eq!(sk.sign(&message).to_bytes(), expected_sig);
                assert!(pk.verify(&message, &sig));
            }

            let pk = PublicKey::from_bytes(expected_pub);
            assert!(pk.verify_ctx(&context, &message, &sig), "rejected");
            // never valid as an Ed448ph signature of the same bytes
            let digest = prehash(&message);
            assert!(!pk.verify_prehashed(&context, &digest, &sig));
        }
    }

    #[test]
    fn rfc8032_ed448ph() {
        for v in ED448PH_VECTORS {
            let seed: [u8; 57] = hex(v.secret);
            let expected_pub: [u8; 57] = hex(v.public);
            let expected_sig: [u8; 114] = hex(v.signature);
            let message = hex_vec(v.message);
            let context_bytes = hex_vec(v.context);
            let context = Context::new(&context_bytes).unwrap();
            let digest = prehash(&message);

            let sk = SecretKey::from_bytes(seed);
            assert_eq!(sk.public_key().to_bytes(), expected_pub);
            let sig = sk.sign_prehashed(&context, &digest);
            assert_eq!(sig.to_bytes(), expected_sig, "signature mismatch");
            let kp = Keypair::from_seed(seed);
            assert_eq!(
                kp.sign_prehashed(&context, &digest).to_bytes(),
                expected_sig
            );

            let pk = PublicKey::from_bytes(expected_pub);
            assert!(pk.verify_prehashed(&context, &digest, &sig), "rejected");
            // never valid as an Ed448 signature, of the message or the digest
            assert!(!pk.verify_ctx(&context, &message, &sig));
            assert!(!pk.verify_ctx(&context, &digest, &sig));
        }
    }

    #[test]
    fn context_length() {
        let long = [7u8; 256];
        assert!(Context::new(&long[..255]).is_some());
        assert!(Context::new(&long).is_none());
        assert_eq!(Context::new(&[]), Some(Context::EMPTY));

        // the longest context signs and verifies
        let kp = Keypair::from_seed([1u8; 57]);
        let context = Context::new(&long[..255]).unwrap();
        let sig = kp.sign_ctx(&context, b"long context");
        assert!(kp.public().verify_ctx(&context, b"long context", &sig));
        let shorter = Context::new(&long[..254]).unwrap();
        assert!(!kp.public().verify_ctx(&shorter, b"long context", &sig));
    }

    #[test]
    fn contexts_are_separated() {
        let kp = Keypair::from_seed([2u8; 57]);
        let message = b"separation";
        let foo = Context::new(b"foo").unwrap();
        let bar = Context::new(b"bar").unwrap();

        let sig = kp.sign_ctx(&foo, message);
        assert!(kp.public().verify_ctx(&foo, message, &sig));
        assert!(!kp.public().verify_ctx(&bar, message, &sig));
        assert!(!kp.public().verify(message, &sig));

        let sig = kp.sign(message);
        assert!(kp.public().verify_ctx(&Context::EMPTY, message, &sig));
        assert!(!kp.public().verify_ctx(&foo, message, &sig));
    }

    #[test]
    fn tampered_signature_and_message_rejected() {
        let kp = Keypair::from_seed(hex(ED448_VECTORS[1].secret));
        let msg = b"attack at dawn";
        let sig = kp.sign(msg);
        assert!(kp.public().verify(msg, &sig));

        // wrong message
        assert!(!kp.public().verify(b"attack at dusk", &sig));

        // flipped bits in R, in S, and the sign bit of R
        for byte in [0usize, 10, 56, 57, 100, 112] {
            let mut bad = sig.to_bytes();
            bad[byte] ^= if byte == 56 { 0x80 } else { 1 };
            assert!(!kp.public().verify(msg, &Signature::from_bytes(bad)));
        }

        // wrong public key
        let other = Keypair::from_seed(hex(ED448_VECTORS[0].secret));
        assert!(!other.public().verify(msg, &sig));
    }

    #[test]
    fn non_canonical_s_rejected() {
        let kp = Keypair::from_seed([3u8; 57]);
        let msg = b"malleability";
        let sig = kp.sign(msg).to_bytes();

        // S + q is the same scalar, but not its canonical encoding
        let q_le: [u8; 57] = hex(concat!(
            "f34458ab92c27823558fc58d72c26c219036d6ae49db4ec4e923ca7cffffffff",
            "ffffffffffffffffffffffffffffffffffffffffffffff3f00",
        ));
        let mut s_plus_q = sig;
        let mut carry = 0u16;
        for i in 0..57 {
            let v = sig[57 + i] as u16 + q_le[i] as u16 + carry;
            s_plus_q[57 + i] = v as u8;
            carry = v >> 8;
        }
        assert_eq!(carry, 0);
        assert!(!kp.public().verify(msg, &Signature::from_bytes(s_plus_q)));

        // any bit set in the last byte
        let mut last = sig;
        last[113] = 1;
        assert!(!kp.public().verify(msg, &Signature::from_bytes(last)));
    }

    /// Decoding written the straightforward way, as the reference
    /// `decode_point` has to match.
    fn decode_point_reference(bytes: &[u8; 57]) -> Option<Point> {
        // y is the integer of the 455 low bits, which fails when >= p
        let mut y = [0u8; 57];
        y.copy_from_slice(bytes);
        y[56] &= 0x7f;
        let mut p_le = [0xffu8; 57];
        p_le[28] = 0xfe;
        p_le[56] = 0;
        if y.iter().rev().cmp(p_le.iter().rev()) != core::cmp::Ordering::Less {
            return None;
        }
        let y = FieldElement::from_bytes_le(&y[..56].try_into().unwrap()).unwrap();
        let x_sign = if bytes[56] & 0x80 != 0 {
            Sign::Negative
        } else {
            Sign::Positive
        };
        let p = Point::decompress(&y, x_sign)?;
        let (x, _) = p.to_affine();
        if x_sign == Sign::Negative && x.is_zero() {
            return None;
        }
        Some(p)
    }

    #[test]
    fn decode_point_cases() {
        let mut cases: Vec<[u8; 57]> = Vec::new();

        // the curve points with x = 0: y = 1 and y = p - 1, with and without
        // the (non-canonical) sign bit
        let mut y_one = [0u8; 57];
        y_one[0] = 1;
        // p - 1 = 2^448 - 2^224 - 2
        let mut y_minus_one = [0xffu8; 57];
        y_minus_one[0] = 0xfe;
        y_minus_one[28] = 0xfe;
        y_minus_one[56] = 0;
        for base in [y_one, y_minus_one] {
            let p = decode_point(&base).expect("x = 0 points decode");
            assert_eq!(p.to_affine().0, FieldElement::zero());
            cases.push(base);
            let mut sign_set = base;
            sign_set[56] |= 0x80;
            assert!(decode_point(&sign_set).is_none());
            cases.push(sign_set);
        }

        // y = p, and y with a bit above 448 set
        let mut y_p = y_minus_one;
        y_p[0] = 0xff;
        assert!(decode_point(&y_p).is_none());
        cases.push(y_p);
        for bit in 0..7 {
            let mut high = encode_point(&Point::GENERATOR);
            high[56] |= 1 << bit;
            assert!(decode_point(&high).is_none());
            cases.push(high);
        }

        // genuine points, with the sign bit left alone and flipped
        for k in 1..20u64 {
            let encoded = encode_point(&Point::mul_base(&Scalar::from_u64(k)));
            assert_eq!(
                decode_point(&encoded),
                Some(Point::mul_base(&Scalar::from_u64(k)))
            );
            cases.push(encoded);
            let mut flipped = encoded;
            flipped[56] ^= 0x80;
            assert_eq!(
                decode_point(&flipped),
                Some(-&Point::mul_base(&Scalar::from_u64(k)))
            );
            cases.push(flipped);
        }

        // pseudo-random strings: mostly off-curve or non-canonical
        let mut h = prehash(b"ed448 decode cases");
        for i in 0..200u8 {
            let mut bytes = [0u8; 57];
            bytes[..56].copy_from_slice(&h[..56]);
            bytes[56] = h[56] & 0x80;
            cases.push(bytes);
            h = prehash(&[&h[..], &[i]].concat());
        }

        let mut accepted = 0;
        for bytes in cases {
            let decoded = decode_point(&bytes);
            accepted += decoded.is_some() as usize;
            assert_eq!(
                decoded,
                decode_point_reference(&bytes),
                "decoding disagrees for {:02x?}",
                bytes
            );
        }
        assert!(accepted > 40, "only {} accepted", accepted);
    }

    #[test]
    fn verification_is_cofactored() {
        // a signer that adds the 4-torsion point (1, 0) to its nonce point: R
        // then has a small-order component, which the cofactorless equation
        // rejects and RFC 8032's cofactored one accepts
        let seed = [4u8; 57];
        let message = b"torsion";
        let (s, prefix) = expand_secret(&seed);
        let public = encode_point(&Point::mul_base(&s));
        let t4 = Point::from_coordinate(&FieldElement::one(), &FieldElement::zero()).unwrap();

        let r = hash_to_scalar(Variant::Pure, &Context::EMPTY, &[&prefix[..], message]);
        let r_point = &Point::mul_base(&r) + &t4;
        let r_encoded = encode_point(&r_point);
        let k = hash_to_scalar(
            Variant::Pure,
            &Context::EMPTY,
            &[&r_encoded[..], &public[..], message],
        );
        let big_s = &r + &(&k * &s);
        let mut sig = [0u8; 114];
        sig[..57].copy_from_slice(&r_encoded);
        sig[57..113].copy_from_slice(&big_s.to_bytes_le());

        let a_point = decode_point(&public).unwrap();
        let cofactorless = Point::double_scalar_mul_base_vartime(&big_s, &k, &-&a_point);
        assert!(cofactorless != r_point);
        assert!(PublicKey::from_bytes(public).verify(message, &Signature::from_bytes(sig)));
    }

    #[test]
    fn precomputed_verify_matches_rfc_vectors() {
        for v in ED448_VECTORS.iter().chain(ED448PH_VECTORS.iter()) {
            let pk = PublicKey::from_bytes(hex(v.public));
            let sig = Signature::from_bytes(hex(v.signature));
            let message = hex_vec(v.message);
            let context_bytes = hex_vec(v.context);
            let context = Context::new(&context_bytes).unwrap();
            let precomputed = pk.precompute().expect("RFC public key decodes");

            assert_eq!(precomputed.to_bytes(), pk.to_bytes());
            assert!(precomputed.public_key() == pk);
            let digest = prehash(&message);
            assert_eq!(
                precomputed.verify_ctx(&context, &message, &sig),
                pk.verify_ctx(&context, &message, &sig)
            );
            assert_eq!(
                precomputed.verify_prehashed(&context, &digest, &sig),
                pk.verify_prehashed(&context, &digest, &sig)
            );
            // and each vector verifies under its own variant
            assert!(
                precomputed.verify_ctx(&context, &message, &sig)
                    || precomputed.verify_prehashed(&context, &digest, &sig)
            );
        }
    }

    #[test]
    fn precomputed_verify_agrees_with_plain_verify() {
        // the same decision on every case, accepted or rejected: the table is
        // an optimisation, not a different check
        let keypairs: Vec<Keypair> = [[1u8; 57], [2u8; 57], hex(ED448_VECTORS[1].secret)]
            .into_iter()
            .map(Keypair::from_seed)
            .collect();
        let foo = Context::new(b"foo").unwrap();

        for kp in keypairs.iter() {
            let precomputed = kp.public().precompute().expect("derived key decodes");
            for len in [0usize, 1, 57, 150] {
                let message: Vec<u8> = (0..len).map(|i| (i * 7 + 5) as u8).collect();
                let sig = kp.sign(&message);

                let mut cases = alloc::vec![
                    (message.clone(), sig.to_bytes()),
                    (alloc::vec![0xaa; len + 1], sig.to_bytes()),
                ];
                // damage to R, its sign bit, S, and an S past the group order
                for (byte, flip) in [(0usize, 1u8), (56, 0x80), (57, 1), (112, 0x40)] {
                    let mut bad = sig.to_bytes();
                    bad[byte] ^= flip;
                    cases.push((message.clone(), bad));
                }

                for (m, sig_bytes) in cases {
                    let signature = Signature::from_bytes(sig_bytes);
                    assert_eq!(
                        precomputed.verify(&m, &signature),
                        kp.public().verify(&m, &signature)
                    );
                    assert_eq!(
                        precomputed.verify_ctx(&foo, &m, &signature),
                        kp.public().verify_ctx(&foo, &m, &signature)
                    );
                }
                assert!(precomputed.verify(&message, &sig));

                // under the wrong keys
                for other in keypairs.iter() {
                    let other_precomputed =
                        other.public().precompute().expect("derived key decodes");
                    assert_eq!(
                        other_precomputed.verify(&message, &sig),
                        other.public().verify(&message, &sig)
                    );
                }
            }
        }
    }

    #[test]
    fn precompute_rejects_what_verify_rejects() {
        let kp = Keypair::from_seed([9u8; 57]);
        let message = b"precomputation";
        let sig = kp.sign(message);

        let mut bad_keys: Vec<[u8; 57]> = alloc::vec![
            // x = 0 with the sign bit set: a non-canonical encoding
            {
                let mut y_one = [0u8; 57];
                y_one[0] = 1;
                y_one[56] = 0x80;
                y_one
            },
        ];
        // strings that are mostly off-curve or non-canonical
        let mut h = prehash(b"ed448 precompute rejection");
        for i in 0..32u8 {
            let mut bytes = [0u8; 57];
            bytes[..56].copy_from_slice(&h[..56]);
            bytes[56] = h[56] & 0x80;
            bad_keys.push(bytes);
            h = prehash(&[&h[..], &[i]].concat());
        }

        let mut rejected = 0;
        for bytes in bad_keys {
            let pk = PublicKey::from_bytes(bytes);
            match pk.precompute() {
                None => {
                    rejected += 1;
                    assert!(!pk.verify(message, &sig), "undecodable key still verifies");
                }
                Some(precomputed) => {
                    assert_eq!(precomputed.verify(message, &sig), pk.verify(message, &sig));
                }
            }
        }
        assert!(rejected > 10, "only {} keys rejected", rejected);
    }

    #[test]
    fn precomputed_verification_is_cofactored() {
        // the torsion signature of `verification_is_cofactored`, through the
        // precomputed path
        let seed = [4u8; 57];
        let message = b"torsion";
        let (s, prefix) = expand_secret(&seed);
        let public = encode_point(&Point::mul_base(&s));
        let t4 = Point::from_coordinate(&FieldElement::one(), &FieldElement::zero()).unwrap();
        let r = hash_to_scalar(Variant::Pure, &Context::EMPTY, &[&prefix[..], message]);
        let r_encoded = encode_point(&(&Point::mul_base(&r) + &t4));
        let k = hash_to_scalar(
            Variant::Pure,
            &Context::EMPTY,
            &[&r_encoded[..], &public[..], message],
        );
        let mut sig = [0u8; 114];
        sig[..57].copy_from_slice(&r_encoded);
        sig[57..113].copy_from_slice(&(&r + &(&k * &s)).to_bytes_le());

        let precomputed = PublicKey::from_bytes(public).precompute().unwrap();
        assert!(precomputed.verify(message, &Signature::from_bytes(sig)));
    }

    #[test]
    fn roundtrip_various_messages() {
        let kp = Keypair::from_seed([7u8; 57]);
        let sk = kp.secret().clone();
        for len in [0usize, 1, 56, 57, 114, 135, 136, 137, 300] {
            let msg: Vec<u8> = (0..len).map(|i| (i * 3 + 1) as u8).collect();
            let sig = kp.sign(&msg);
            assert_eq!(sig.to_bytes(), sk.sign(&msg).to_bytes());
            assert!(kp.public().verify(&msg, &sig), "len={}", len);

            let digest = prehash(&msg);
            let sig = kp.sign_prehashed(&Context::EMPTY, &digest);
            assert!(
                kp.public().verify_prehashed(&Context::EMPTY, &digest, &sig),
                "len={}",
                len
            );
        }
    }
}
