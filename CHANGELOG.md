# Changelog

## Unreleased

- **curve448**: `Scalar`, the scalar field of prime order
  2^446 - 13818066809895115352007386748515426880336692474882178609894547503885
  using fiat-crypto word-by-word Montgomery backend
- **edwards448**: `curve448::Point`, the Ed448 group (RFC 8032) with complete
  `a = 1` extended-coordinates formulas: constant-time and wNAF scalar
  multiplication, double-scalar multiplication, compression, cofactor and
  subgroup checks, and the RFC 7748 4-isogeny to and from curve448.
  `sage/curve448.sage` derives the constants and test vectors.
- **curve448**: `MontgomeryPoint::scale` by a `Scalar`
- **ed448**: Ed448 and Ed448ph signatures (RFC 8032) with contexts, in
  `protocol::ed448` behind the `ed448` feature (part of `protocols`), pulling
  cryptoxide for SHAKE256
- **edwards448**: with the `table` feature, `Point::mul_base` uses a
  precomputed signed 4-bit comb of the generator (~3.8x faster), and so do
  Ed448 key generation and signing
- **edwards448**: with the `table` feature, `double_scalar_mul_base_vartime`
  reads the generator's multiples from a precomputed width-8 wNAF table
  (~10% faster Ed448 verification)
- **curve448**: the field square root, the Fermat inverse (used by X448) and
  the point decompression use a dedicated addition chain for
  `x^((p-3)/4)` (445 squarings, 12 multiplications) instead of a generic
  windowed exponentiation
- **edwards448**: `curve448::PrecomputedPoint`, a point with a width-7 table of
  its odd multiples, for repeated variable-time `scale_vartime` and
  `double_scalar_mul_base_vartime`
- **ed448**: `PublicKey::precompute` / `PrecomputedPublicKey`, verifying many
  signatures (any variant or context) under one key with the key decoded and
  its table built once
- **curve448**: the fiat-crypto field backend gains `carry_scmul_39082` and
  `carry_scmul_39081`: the X448 ladder multiplies by `(A+2)/4` and the
  edwards448 addition by `d = -39081` with them instead of a general field
  multiplication (~10% faster X448 and edwards448 point addition)
- **curve448**: `curve448-optimised` feature (enabled by `curve448`): hand-written
  Karatsuba multiplication and squaring for the base field, using
  `φ^2 = φ + 1` with `φ = 2^224` (48 and 30 word multiplications against
  fiat-crypto's 98 and 56), ~25% faster field multiplication and ~15-20%
  faster X448 and Ed448. Tested limb for limb against the fiat-crypto routines
- **safegcd**: each batch of divsteps runs as two 30-step halves with a matrix
  row packed per word, which also stops LLVM vectorising the loop: constant-time
  inversion 1.4-1.9x faster on every curve (edwards448 compression 1.5x)
- **curve448**: the squaring runs of the addition chains keep the limbs in
  registers: square root and edwards448 decompression ~12% faster
- **curve448**: the X448 ladder and `Point::to_montgomery_u_ct` invert with
  safegcd (now also defined at zero) instead of the Fermat exponentiation
  (~4% faster X448)

## 0.6.0 - 2026-12-07

- **no_std**: the crate is `no_std` and no longer depends on `alloc` (apart from tests)
- **Weierstrass curves**: the variable-time wNAF recoding reads its windows
  directly from the scalar bytes in linear time, instead of shifting a working
  copy of the scalar at every digit. `mul_vartime` is a bit faster.
- **Breaking**: the variable-time `scale`, `scale_a0` and `scale_am3` of the
  projective and jacobian points take `n: &impl ScalarBytes`, implemented for
  byte arrays `[u8; N]`, instead of a `&[u8]` slice; the array length sizes the
  wNAF digit buffer on the stack. Calls passing an array, e.g.
  `&scalar.to_bytes()`, are unchanged.
- **Breaking**: `bls12_381::pairing::multi_miller_loop` takes a fixed-size
  array of terms, `&[(&g1::PointAffine, &g2::PointAffine); N]`, instead of a
  slice. For a number of terms only known at runtime, multiply the results of
  fixed-size groups of terms.
- **Breaking**: the minimum supported Rust version (`rust-version`) is now 1.90.
  The code already needed it (`slice::reverse` in a `const fn`); the 1.85
  declared up to 0.5.1 did not build.
- **Hash to curve**: a generic `curve::hash_to_curve` module (new
  `hash-to-curve` feature, on by default) holds the RFC 9380 pieces shared
  between suites: `expand_message_xmd`, generic over the hash function (given
  as a closure, with its block size as a const parameter; `sha256`, `sha384`
  and `sha512` provided), `hash_to_field`, the Simplified SWU map and the
  isogeny evaluation. The BLS12-381 suites now build on it, unchanged; its
  `bls12_381::hash_to_curve::expand_message_xmd` remains, as the SHA-256
  instance.
- **SEC2 curves**: `Point::hash_to_curve` / `Point::encode_to_curve`, the RFC
  9380 suites `P256_XMD:SHA-256_SSWU_{RO,NU}_`,
  `P384_XMD:SHA-384_SSWU_{RO,NU}_`, `P521_XMD:SHA-512_SSWU_{RO,NU}_` and
  `secp256k1_XMD:SHA-256_SSWU_{RO,NU}_` (through the 3-isogeny of appendix
  E.1), on p256r1, p384r1, p521r1 and p256k1.
- **curve25519**: `Point::hash_to_curve` / `Point::encode_to_curve`, the
  `edwards25519_XMD:SHA-512_ELL2_{RO,NU}_` suites of RFC 9380 (Elligator 2 and
  the rational map to edwards25519), and `MontgomeryPoint::hash_to_curve` /
  `MontgomeryPoint::encode_to_curve`, the `curve25519_XMD:SHA-512_ELL2_{RO,NU}_`
  ones, computed through edwards25519 since a `MontgomeryPoint` only holds `u`.
- All the new suites are checked against the RFC 9380 appendix J vectors, step
  by step, and `expand_message_xmd` with SHA-512 against appendix K.3. The
  constants the RFC does not publish are derived, with the relations they have
  to satisfy asserted, by `sage/hash_to_curve.sage`.
- **a=-3 Weierstrass curves** (p192r1, p224r1, p256r1, p384r1, p521r1, sm2, …):
  `Point::mul_vartime` runs in jacobian coordinates, whose doubling is much
  cheaper than the complete projective one: 1.37x (p256r1) to 1.66x (p521r1)
  faster, and ECDSA verify 1.29x faster on p384r1.
- **p384r1**: the base field multiplication and squaring are hand-written for
  p = 2^384 - 2^128 - 2^96 + 2^32 - 1 instead of using the generic fiat-crypto
  ones (1.6x / 1.9x faster; 1.3x to 1.45x on point operations, scalar
  multiplication and ECDSA). Enabled by the `p384r1-optimised` feature, itself
  enabled by `p384r1`; without it the fiat-crypto ones are used.
- Safegcd: use Choice/CtSelect instead of hand-rolled masking

## 0.5.1 - 2026-10-09

- **Ed25519**: the scheme is parametrized by its hash function. Every operation
  that need a hash algorithm has a `_with` variant. the plain API is the
  standard ED25519 pre-applied to `sha512`. The new `ed25519-blake2`
  feature flag adds `blake2b512` and an `ed25519::blake2b` module exposing similar API.
- **Weierstrass curves**: add a generic jacobian point module
- **X25519** / **X448**: Montgomery Points now hold just a u-coordinate, and use
  faster implementation using fiat crypto loose/tight domains instead of the
  field element only tightened operation. Also for curve25519, use the optimised
  small multiplication `carry_scmul_121666`. use the fixed-base comb through the
  edwards curve (by birationally equivalent mapping)
- **no_std groundwork**: the crate no longer reaches for `std` anywhere except
  one construct.
- **curve25519**: point doubling is a bit faster (85.7ns to 81.1ns)
- **curve25519**: `Point::mul_base` is faster. The
  fixed-base comb reads *signed* 4-bit digits, so a window holds the eight
  magnitudes `1..=8` instead of fifteen digits and a constant-time lookup walks
  half as much table; the entries are stored in the "niels" form the addition
  formula reads (`y - x`, `y + x`, `2d*x*y`) rather than as affine `(x, y)`, a
  quarter less again and nothing to recompute per addition; and since their `z`
  is one, the addition is the mixed-coordinate one, seven field
  multiplications instead of nine. The embedded table is 12KB smaller for it.
- **All curves**: `init_from_wide_bytes_be` / `_le`, which reduce a
  double-width buffer into a field or scalar, evaluate the wide integer in
  half-field-wide digits instead of one byte at a time.
- **BLS12-381**: optimise `Fp6` squaring.
- **curve25519**: Ed25519 verification is faster. two scalar
  multiplications are now a single variable-time double-scalar multiplication,
  `Point::double_scalar_mul_base_vartime`
- **curve25519**: `Point::decompress` is about twice as fast: it takes the
  square root of `(y² - 1) / (d·y² + 1)` as a quotient, one exponentiation over
  the shared `u·v³·(u·v⁷)^((p-5)/8)` candidate, instead of inverting the
  denominator and then rooting, which cost two. The RFC 9496 `SQRT_RATIO_M1` of
  ristretto255 now shares that candidate.
- **Ed25519**: verification is faster: Decoding a point no longer recovers `x`
  to reject the non-canonical `(x = 0, sign = 1)` encodings: on the curve `x` is
  zero exactly for `y = ±1`, so the test is on `y` and the field inversion it
  used to cost is gone.
- **curve25519**: `Point::scale_vartime` is the width-5 wNAF variable-time
  scalar multiplication on its own, about twice as fast as the constant-time
  `Point::scale`, and is what `CurveGroup::mul_vartime` now uses.
- **Ed25519**: `PublicKey::precompute` returns a `PrecomputedPublicKey`, the
  same key with the part of verification that depends on it alone already done:
  the point decompression, and a table of the multiples of `-A` that the
  verification equation reads. Multiple verifications (verifications >= 3) with
  it is faster The accept/reject decision is exactly the one `PublicKey::verify`
  makes — this is a precomputation, not batch verification.
- **curve25519**: `PrecomputedPoint` holds the odd multiples of a point for
  repeated variable-time multiplication by it, through `scale_vartime` and
  `double_scalar_mul_base_vartime`.
- **All curves**: `inverse_safegcd` runs the Bernstein-Yang divsteps in batches
  of 62 instead of one at a time, which makes it 3x to 9x faster.
  this is also faster than the Fermat addition-chain `inverse` on every field
  (by 2.5x to 10x).
- **curve25519**: the odd-multiple tables no longer allocate
- **All curves**: every field now exposes both inversions, `inverse_fermat` and
  `inverse_safegcd`, and `inverse` is whichever of the two is faster for that
  field.
- **p256r1**: optimised the base field multiplication and squaring are hand-written for
  p = 2^256 - 2^224 + 2^192 + 2^96 - 1 instead of using the generic fiat-crypto
  ones. This is only enabled when `p256r1-optimised` feature is enabled, when
  the feature is disabled, the previous fiat-crypto using generic multiplication
  and squaring are used.

## 0.5.0 - 2026-08-18

- **BLS12-381**: `is_in_subgroup` on the `Point` / `PointAffine` types of `g1`
  and `g2` tells the prime-order-`r` subgroup apart from the curve it sits in,
  which the curve equation alone does not. Both are the fast endomorphism checks
  of <https://eprint.iacr.org/2021/1130>: `σ(P) = [-x²]P` for G1 (`σ` being the
  cube-root-of-unity endomorphism) and `ψ(Q) = [x]Q` for G2 (`ψ` being
  untwist-Frobenius-twist), which cost a couple of multiplications by the 64-bit
  seed instead of one by `r`.
- **BLS12-381**: hashing to the groups, behind the new
  `bls12-381-hash-to-curve` feature (on by default): `Point::hash_to_curve` and
  `Point::encode_to_curve` on `g1` and `g2` implement the four RFC 9380 suites
  `BLS12381G{1,2}_XMD:SHA-256_SSWU_{RO,NU}_`, and the `hash_to_curve` module
  exposes `expand_message_xmd` on its own. The RFC's test vectors are checked
  against, down to the intermediate field elements and pre-cofactor points.
- **BLS12-381**: `clear_cofactor` on the `Point` / `PointAffine` types of `g1`
  and `g2` sends an arbitrary point of the curve (resp. the twist) into the
  prime-order subgroup, the step hash-to-curve ends with. G1 multiplies by
  `1 - x`, G2 uses the endomorphism chain of
  <https://eprint.iacr.org/2017/419>; both are the `h_eff` of RFC 9380 section
  8.8, so neither pays for a multiplication by the cofactor itself (126 and 507
  bits).
- **BLS12-381**: `from_compressed` / `from_uncompressed` now reject points
  outside the prime-order subgroup; `from_compressed_oncurve_only` /
  `from_uncompressed_oncurve_only` keep decoding any point of the curve, for when
  membership is known or checked elsewhere.
- **BLS12-381**: the two halves of the pairing are now public API: `miller_loop`
  returns a `MillerLoopResult` (which multiplies) and
  `MillerLoopResult::final_exponentiation` completes it.
- **BLS12-381**: G1 and G2 points serialize to the standard zcash/IETF
  compressed and uncompressed encodings, through `to_compressed` /
  `from_compressed` / `to_uncompressed` / `from_uncompressed` on `Point` and
  `PointAffine`. Encoding is constant time, the identity included. Decoding
  validates the flag bits, the canonicity of each coordinate and the curve
  equation;
- **Breaking**: `Fp2::to_bytes` and `Fp2::from_bytes_unchecked` now use the
  `c1 || c0` component order, the imaginary part first, instead of `c0 || c1`.
  This is the order the standard BLS12-381 encodings use, so `Fp2` bytes are now
  directly comparable with published constants and test vectors. The change is
  silent for code that only round-trips through the crate, but bytes persisted
  by an earlier version decode to the conjugate-swapped element and have to be
  swapped on read. The BLS12-381 parameters and the G2 comb table were re-encoded
  accordingly; no other API is affected.
- `Fp2` gained `from_bytes` (the canonicity-checking counterpart of
  `from_bytes_unchecked`), plus the `from_slice` / `to_slice` pair and the
  constant-time `from_bytes_ct`, mirroring what `Fp` already provides.
- Every fiat field element gained `from_bytes_ct`, the constant-time
  counterpart of `from_bytes` in the type's default byte order, and affine
  points gained `from_coordinate_ct`, which checks the curve equation without
  branching on the coordinates.

## 0.4.3 - 2026-08-01

- **SM2**: the recommended 256-bit prime-field curve of the Chinese SM2 standard
  (GB/T 32918 / GM/T 0003), a short Weierstrass curve with `a = -3` wired like
  the SEC2 `r1` curves, including a fixed-base comb table.
- **The BLS12-381 pairing is roughly 24x faster** (~28.7 ms to ~1.2 ms):
- `PointAffine::decompress` is now constant time.
- Updated `cryptoxide` to 0.6.

## 0.4.2 - 2026-07-18

- **BLS12-381**: the base field `Fp`, the scalar field, the full `Fp2`/`Fp6`/`Fp12`
  extension tower, the G1 and G2 groups, and the optimal-ate pairing
  `e: G1 x G2 -> Fp12`, plus the fiat-crypto extraction for both fields
  (64-bit only).
- **Jubjub**: the twisted Edwards curve defined over the BLS12-381 scalar field.

## 0.4.1 - 2026-07-11

- **ECDSA** signatures over the SEC2 Weierstrass curves.
- **ristretto255**, built on top of curve25519.

## 0.4.0 - 2026-06-22

- **curve25519 / edwards25519**, with the **X25519** and **Ed25519** protocols,
  the Edwards and Montgomery form abstractions, and a generator table.
- **curve448** and the **X448** protocol.
- Fixed-base (generator) comb precomputation tables and `mul_base`, enabled by
  default through the new `table` feature.
- Variable-time scalar multiplication `mul_vartime` using wNAF (window non-adjacent form)
- Bernstein-Yang safegcd modular inversion.
- `init_from_wide_bytes` support.
- Ed25519 keypair signing
- Benchmarks for the SEC2 curves, curve25519 and x448.
- Point addition on several curves now uses the complete addition formulas
  instead of branching on equality to choose between add and double.

## 0.3.1 - 2021-10-24

- Support for the fiat-crypto `unsaturated_solinas` representation.

## 0.3.0 - 2020-10-29

- **secp192r1**, **secp192k1**, **secp224r1** and **secp224k1**

## 0.2.0 - 2020-10-01

- **secp256r1**, **secp384r1** and **secp521r1**
- Point negation, exposed curve parameters, and a `Sign` type.
- Sage-generated known-answer tests.
- Documentation.

## 0.1.0

- Initial version: **secp256k1**
