/// Emit the unsuffixed `from_bytes` / `to_bytes` / `from_bytes_unchecked`
/// aliases that point at the native default byte order (`be` or `le`).
#[doc(hidden)]
#[macro_export]
macro_rules! fiat_field_serde_default_bytes {
    ($FE:ident, be) => {
        impl $FE {
            /// Initialize from the (default big-endian) bytes representation
            /// without size check. See [`Self::from_bytes_unchecked_be`].
            pub const fn from_bytes_unchecked(bytes: &[u8; Self::SIZE_BYTES]) -> Self {
                Self::from_bytes_unchecked_be(bytes)
            }
            /// Initialize from the (default big-endian) bytes representation.
            /// See [`Self::from_bytes_be`].
            pub fn from_bytes(bytes: &[u8; Self::SIZE_BYTES]) -> Option<Self> {
                Self::from_bytes_be(bytes)
            }
            /// Initialize from the (default big-endian) bytes representation,
            /// in constant time. See [`Self::from_bytes_be_ct`].
            pub fn from_bytes_ct(bytes: &[u8; Self::SIZE_BYTES]) -> crate::mp::ct::CtOption<Self> {
                Self::from_bytes_be_ct(bytes)
            }
            /// Output the (default big-endian) bytes representation.
            /// See [`Self::to_bytes_be`].
            pub const fn to_bytes(&self) -> [u8; Self::SIZE_BYTES] {
                self.to_bytes_be()
            }
        }
    };
    ($FE:ident, le) => {
        impl $FE {
            /// Initialize from the (default little-endian) bytes representation
            /// without size check. See [`Self::from_bytes_unchecked_le`].
            pub const fn from_bytes_unchecked(bytes: &[u8; Self::SIZE_BYTES]) -> Self {
                Self::from_bytes_unchecked_le(bytes)
            }
            /// Initialize from the (default little-endian) bytes representation.
            /// See [`Self::from_bytes_le`].
            pub fn from_bytes(bytes: &[u8; Self::SIZE_BYTES]) -> Option<Self> {
                Self::from_bytes_le(bytes)
            }
            /// Initialize from the (default little-endian) bytes representation,
            /// in constant time. See [`Self::from_bytes_le_ct`].
            pub fn from_bytes_ct(bytes: &[u8; Self::SIZE_BYTES]) -> crate::mp::ct::CtOption<Self> {
                Self::from_bytes_le_ct(bytes)
            }
            /// Output the (default little-endian) bytes representation.
            /// See [`Self::to_bytes_le`].
            pub const fn to_bytes(&self) -> [u8; Self::SIZE_BYTES] {
                self.to_bytes_le()
            }
        }
    };
}

/// Emit the unsuffixed `from_slice` / `to_slice` / `init_from_wide_bytes`
/// aliases that point at the native default byte order (`be` or `le`).
#[doc(hidden)]
#[macro_export]
macro_rules! fiat_field_serde_default_slice {
    ($FE:ident, be) => {
        impl $FE {
            /// Like [`Self::from_bytes`] (default big-endian) but from a slice.
            pub fn from_slice(slice: &[u8]) -> Option<Self> {
                Self::from_slice_be(slice)
            }
            /// Output the (default big-endian) bytes representation to a slice.
            pub fn to_slice(&self, slice: &mut [u8]) {
                self.to_slice_be(slice)
            }
            /// Reduce a wide (default big-endian) random buffer into the field.
            pub fn init_from_wide_bytes(random: [u8; Self::SIZE_BYTES * 2]) -> Self {
                Self::init_from_wide_bytes_be(random)
            }
        }
    };
    ($FE:ident, le) => {
        impl $FE {
            /// Like [`Self::from_bytes`] (default little-endian) but from a slice.
            pub fn from_slice(slice: &[u8]) -> Option<Self> {
                Self::from_slice_le(slice)
            }
            /// Output the (default little-endian) bytes representation to a slice.
            pub fn to_slice(&self, slice: &mut [u8]) {
                self.to_slice_le(slice)
            }
            /// Reduce a wide (default little-endian) random buffer into the field.
            pub fn init_from_wide_bytes(random: [u8; Self::SIZE_BYTES * 2]) -> Self {
                Self::init_from_wide_bytes_le(random)
            }
        }
    };
}

#[doc(hidden)]
#[macro_export]
macro_rules! fiat_field_common_impl {
    ($(#[$outer:meta])* $FE:ident, $SIZE_BITS:expr, $FE_LIMBS_SIZE:expr, $fiat_constr:ident, $fiat_add:ident, $fiat_sub:ident, $fiat_mul:ident, $fiat_square:ident, $fiat_opp:ident, $fiat_nonzero:ident, $fiat_selectznz:ident, $endian:ident) => {
        $(#[$outer])*
        #[derive(Clone)]
        pub struct $FE($fiat_constr);

        impl PartialEq for $FE {
            fn eq(&self, other: &Self) -> bool {
                self.ct_eq(other).is_true()
            }
        }
        impl Eq for $FE {}

        impl core::fmt::Debug for $FE {
            fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
                for b in &self.to_bytes()[..] {
                    write!(f, "{:02x}", b)?
                }
                Ok(())
            }
        }

        impl core::fmt::Display for $FE {
            fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
                for b in &self.to_bytes()[..] {
                    write!(f, "{:02x}", b)?
                }
                Ok(())
            }
        }

        impl CtZero for $FE {
            fn ct_zero(&self) -> Choice {
                let mut out = 0u64;
                $fiat_nonzero(&mut out, &self.0.0);
                out.ct_zero()
            }
            fn ct_nonzero(&self) -> Choice {
                let mut out = 0u64;
                $fiat_nonzero(&mut out, &self.0.0);
                out.ct_nonzero()
            }
        }

        impl CtEqual<$FE> for $FE {
            fn ct_eq(&self, other: &$FE) -> Choice {
                let r = self - other;
                r.ct_zero()
            }
        }

        impl $FE {
            /// Size in bits of this element of the field
            pub const SIZE_BITS: usize = $SIZE_BITS;

            /// Size in bytes of this element of the field
            pub const SIZE_BYTES: usize = (Self::SIZE_BITS + 7) / 8;

            /// the zero constant (additive identity)
            pub const fn zero() -> Self {
                Self::init([0u64; $FE_LIMBS_SIZE])
            }

            pub fn is_zero(&self) -> bool {
                let mut cond = 0;
                $fiat_nonzero(&mut cond, &self.0.0);
                cond == 0
            }

            /// The one constant (multiplicative identity)
            pub const fn one() -> Self {
                let mut limbs = [0u64; $FE_LIMBS_SIZE];
                limbs[0] = 1;
                Self::init(limbs)
            }

            /// Multiply two elements, usable in const context (e.g. to build
            /// static precomputed tables). Same as `self * other`.
            pub(crate) const fn mul_const(&self, other: &Self) -> Self {
                let mut out = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_mul(&mut out, &self.0, &other.0);
                $FE(out)
            }

            /// Return a new element that is the square of this one
            ///
            /// Always true: `self.square() == self * self`
            pub fn square(&self) -> Self {
                let mut out = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_square(&mut out, &self.0);
                Self(out)
            }

            /// Repeadtly square
            ///
            /// This is a helper for hand-written Fermat inversion / square-root
            /// addition chains; fields that rely on the generic safegcd
            /// inversion instead may legitimately never use it.
            #[allow(dead_code)]
            fn square_rep(&self, count: usize) -> Self {
                let mut x = self.square();
                for _ in 1..count {
                    x = x.square();
                }
                x
            }

            /// Double the field element, this is equivalent to 2*self or self+self, but can be implemented faster
            pub const fn double(&self) -> Self {
                let mut out = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_add(&mut out, &self.0, &self.0);
                $FE(out)
            }

            /// Compute the field element raised to a power of n, modulus p
            pub fn power_u64(&self, n: u64) -> Self {
                if n == 0 {
                    Self::one()
                } else if n == 1 {
                    self.clone()
                } else if n == 2 {
                    self.square()
                } else {
                    let mut a = self.clone();
                    let mut q = Self::one();

                    for i in 0..64 {
                        if n & (1 << i) != 0 {
                            q = q * &a;
                        }
                        a = a.square();
                    }
                    q
                }
            }

            /// Compute the field element raised to a power of n, modulus p
            pub fn power(&self, limbs: &[u8]) -> Self {
                let mut a = self.clone();
                let mut q = Self::one();

                for limb in limbs.iter().rev() {
                    for i in 0..8 {
                        if limb & (1 << i) != 0 {
                            q = q * &a;
                        }
                        a = a.square();
                    }
                }
                q
            }

            /// Similar to 'from_bytes_be' but take values from a slice.
            ///
            /// If the slice is not of the right size, then None is returned
            pub fn from_slice_be(slice: &[u8]) -> Option<Self> {
                if slice.len() != Self::SIZE_BYTES {
                    return None;
                }
                let mut buf = [0u8; Self::SIZE_BYTES];
                buf.copy_from_slice(slice);
                Self::from_bytes_be(&buf)
            }

            /// Similar to 'from_bytes_le' but take values from a slice.
            ///
            /// If the slice is not of the right size, then None is returned
            pub fn from_slice_le(slice: &[u8]) -> Option<Self> {
                if slice.len() != Self::SIZE_BYTES {
                    return None;
                }
                let mut buf = [0u8; Self::SIZE_BYTES];
                buf.copy_from_slice(slice);
                Self::from_bytes_le(&buf)
            }

            /// Output the big-endian bytes representation to the mutable slice
            ///
            /// the slice needs to be of the correct size
            pub fn to_slice_be(&self, slice: &mut [u8]) {
                assert_eq!(slice.len(), Self::SIZE_BYTES);
                slice.copy_from_slice(&self.to_bytes_be()[..]);
            }

            /// Output the little-endian bytes representation to the mutable slice
            ///
            /// the slice needs to be of the correct size
            pub fn to_slice_le(&self, slice: &mut [u8]) {
                assert_eq!(slice.len(), Self::SIZE_BYTES);
                slice.copy_from_slice(&self.to_bytes_le()[..]);
            }

            /// Byte width of the digits [`Self::init_from_wide_bytes_be`]
            /// evaluates the wide integer in.
            ///
            /// Half a field element, so a digit always represents a value below
            /// the characteristic for any field of at least 2 bytes.
            const WIDE_DIGIT_BYTES: usize = Self::SIZE_BYTES / 2;

            /// `2^(8 * WIDE_DIGIT_BYTES) mod p`, the radix from_wide_bytes evaluates in
            ///
            /// this is done at compile time.
            const WIDE_DIGIT_RADIX: Self = {
                let mut acc = Self::ONE;
                let mut i = 0;
                while i < Self::WIDE_DIGIT_BYTES * 8 {
                    acc = acc.double();
                    i += 1;
                }
                acc
            };

            /// Decode a big-endian digit of at most [`Self::WIDE_DIGIT_BYTES`]
            /// bytes, zero-padded up to a full field element.
            fn from_wide_digit_be(digit: &[u8]) -> Self {
                let mut buf = [0u8; Self::SIZE_BYTES];
                buf[Self::SIZE_BYTES - digit.len()..].copy_from_slice(digit);
                Self::from_bytes_unchecked_be(&buf)
            }

            /// Initialize from a wide buffer of random data, interpreted as a
            /// big-endian integer and reduced modulo the field characteristic.
            ///
            /// The difference with 'from_bytes' or 'from_slice' is that it takes
            /// a random initialized buffer and used modulo operation to initialize
            /// as a field element, but due to inherent bias in modulo operation
            /// we take a double sized buffer.
            ///
            /// This runs in constant time with respect to the input
            pub fn init_from_wide_bytes_be(random: [u8; Self::SIZE_BYTES * 2]) -> Self {
                // Reduce the wide big-endian integer modulo p with Horner's
                // method, in nested form: acc = acc * radix + digit. The digits
                // are half a field element wide rather than single bytes, so
                // this costs a handful of field multiplications instead of two
                // per byte of the buffer.
                //
                // process the leading digit to prevent a dummy multiplication
                // to radix of 0 and an addition with 0
                let total = Self::SIZE_BYTES * 2;
                let width = Self::WIDE_DIGIT_BYTES;
                let lead = match total % width {
                    0 => width,
                    rest => rest,
                };

                let mut acc = Self::from_wide_digit_be(&random[..lead]);
                let mut at = lead;
                while at < total {
                    acc = &(&acc * &Self::WIDE_DIGIT_RADIX)
                        + &Self::from_wide_digit_be(&random[at..at + width]);
                    at += width;
                }
                acc
            }

            /// Initialize from a wide buffer of random data, interpreted as a
            /// little-endian integer and reduced modulo the field characteristic.
            ///
            /// See [`Self::init_from_wide_bytes_be`].
            pub fn init_from_wide_bytes_le(mut random: [u8; Self::SIZE_BYTES * 2]) -> Self {
                random.reverse();
                Self::init_from_wide_bytes_be(random)
            }
        }

        // unsuffixed `from_slice` / `to_slice` / `init_from_wide_bytes` aliases,
        // pointing at the native default for this field ($endian)
        $crate::fiat_field_serde_default_slice!($FE, $endian);

        impl core::ops::Neg for $FE {
            type Output = $FE;

            fn neg(self) -> Self::Output {
                let mut out = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_opp(&mut out, &self.0);
                $FE(out)
            }
        }

        impl core::ops::Neg for &$FE {
            type Output = $FE;

            fn neg(self) -> Self::Output {
                let mut out = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_opp(&mut out, &self.0);
                $FE(out)
            }
        }

        // ****************
        // Scalar Addition
        // ****************

        impl<'a, 'b> core::ops::Add<&'b $FE> for &'a $FE {
            type Output = $FE;

            fn add(self, other: &'b $FE) -> $FE {
                let mut out = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_add(&mut out, &self.0, &other.0);
                $FE(out)
            }
        }

        impl<'a> core::ops::Add<$FE> for &'a $FE {
            type Output = $FE;

            fn add(self, other: $FE) -> $FE {
                self + &other
            }
        }

        impl<'b> core::ops::Add<&'b $FE> for $FE {
            type Output = $FE;

            fn add(self, other: &'b $FE) -> $FE {
                &self + other
            }
        }

        impl core::ops::Add<$FE> for $FE {
            type Output = $FE;

            fn add(self, other: $FE) -> $FE {
                &self + &other
            }
        }

        // *******************
        // Scalar Subtraction
        // *******************

        impl<'a, 'b> core::ops::Sub<&'b $FE> for &'a $FE {
            type Output = $FE;

            fn sub(self, other: &'b $FE) -> $FE {
                let mut out = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_sub(&mut out, &self.0, &other.0);
                $FE(out)
            }
        }

        impl<'a> core::ops::Sub<$FE> for &'a $FE {
            type Output = $FE;

            fn sub(self, other: $FE) -> $FE {
                self - &other
            }
        }

        impl<'b> core::ops::Sub<&'b $FE> for $FE {
            type Output = $FE;

            fn sub(self, other: &'b $FE) -> $FE {
                &self - other
            }
        }

        impl core::ops::Sub<$FE> for $FE {
            type Output = $FE;

            fn sub(self, other: $FE) -> $FE {
                &self - &other
            }
        }

        // **********************
        // Scalar Multiplication
        // **********************

        impl<'a, 'b> core::ops::Mul<&'b $FE> for &'a $FE {
            type Output = $FE;

            fn mul(self, other: &'b $FE) -> $FE {
                self.mul_const(other)
            }
        }

        impl<'b> core::ops::Mul<&'b $FE> for $FE {
            type Output = $FE;

            fn mul(self, other: &'b $FE) -> $FE {
                &self * other
            }
        }

        impl<'a, 'b> core::ops::Mul<$FE> for &'a $FE {
            type Output = $FE;

            fn mul(self, other: $FE) -> $FE {
                self * &other
            }
        }

        impl core::ops::Mul<$FE> for $FE {
            type Output = $FE;

            fn mul(self, other: $FE) -> $FE {
                &self * &other
            }
        }

        impl From<u64> for $FE {
            fn from(v: u64) -> $FE {
                $FE::from_u64(v)
            }
        }

        impl Field for $FE {
            const ZERO : $FE = $FE::zero();
            const ONE : $FE = $FE::one();

            fn is_zero(&self) -> bool {
                self.is_zero()
            }
            fn sign(&self) -> Sign {
                self.sign()
            }
            fn double(&self) -> $FE {
                self.double()
            }
            fn inverse(&self) -> $FE {
                self.inverse()
            }
            fn square(&self) -> $FE {
                self.square()
            }
            fn cube(&self) -> $FE {
                self.square() * self
            }
        }

        impl crate::mp::ct::CtSelect for $FE {
            /// Constant-time select: returns `a` if `cond` is true, otherwise `b`.
            ///
            /// Delegates to the fiat-crypto `selectznz` routine, which performs
            /// a branch-free limb-by-limb conditional move. This works whatever
            /// the internal representation is, as a field element and its limbs
            /// are in a one-to-one correspondence.
            fn ct_select(cond: Choice, a: &$FE, b: &$FE) -> $FE {
                // selectznz(out, c, x, y) computes `out = if c == 0 { x } else { y }`,
                // so pass `b` then `a` to return `a` when `cond` is true.
                let mut out = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_selectznz(&mut out.0, cond.to_u1(), &b.0 .0, &a.0 .0);
                $FE(out)
            }
            fn ct_assign(&mut self, cond: Choice, other: &$FE) {
                *self = Self::ct_select(cond, other, self);
            }
        }
    };
}

#[doc(hidden)]
#[macro_export]
macro_rules! fiat_field_montgomery_impl {
    // Backward-compatible arm: no explicit default endianness defaults to
    // big-endian (the native wire order for the SEC2 curves).
    ($(#[$outer:meta])* $FE:ident, $SIZE_BITS:expr, $FIELD_P_LIMBS:expr, $FE_LIMBS_SIZE:expr, $fiat_constr:ident, $fiat_nonzero:ident, $fiat_add:ident, $fiat_sub:ident, $fiat_mul:ident, $fiat_square:ident, $fiat_opp:ident, $fiat_to_bytes:ident, $fiat_from_bytes:ident, $fiat_constr_montgomery:ident, $fiat_to_montgomery:ident, $fiat_from_montgomery:ident, $fiat_selectznz:ident, $fiat_msat:ident, $fiat_divstep:ident, $fiat_divstep_precomp:ident) => {
        crate::fiat_field_montgomery_impl!(
            $(#[$outer])* $FE, $SIZE_BITS, $FIELD_P_LIMBS, $FE_LIMBS_SIZE,
            $fiat_constr, $fiat_nonzero, $fiat_add, $fiat_sub, $fiat_mul,
            $fiat_square, $fiat_opp, $fiat_to_bytes, $fiat_from_bytes,
            $fiat_constr_montgomery, $fiat_to_montgomery, $fiat_from_montgomery,
            $fiat_selectznz, $fiat_msat, $fiat_divstep, $fiat_divstep_precomp,
            be
        );
    };

    ($(#[$outer:meta])* $FE:ident, $SIZE_BITS:expr, $FIELD_P_LIMBS:expr, $FE_LIMBS_SIZE:expr, $fiat_constr:ident, $fiat_nonzero:ident, $fiat_add:ident, $fiat_sub:ident, $fiat_mul:ident, $fiat_square:ident, $fiat_opp:ident, $fiat_to_bytes:ident, $fiat_from_bytes:ident, $fiat_constr_montgomery:ident, $fiat_to_montgomery:ident, $fiat_from_montgomery:ident, $fiat_selectznz:ident, $fiat_msat:ident, $fiat_divstep:ident, $fiat_divstep_precomp:ident, $endian:ident) => {
        crate::fiat_field_common_impl!(
            $(#[$outer])*
            $FE,
            $SIZE_BITS,
            $FE_LIMBS_SIZE,
            $fiat_constr_montgomery,
            $fiat_add,
            $fiat_sub,
            $fiat_mul,
            $fiat_square,
            $fiat_opp,
            $fiat_nonzero,
            $fiat_selectznz,
            $endian
        );

        impl $FE {
            const fn init(current: [u64; $FE_LIMBS_SIZE]) -> Self {
                let mut out = $fiat_constr_montgomery([0u64; $FE_LIMBS_SIZE]);
                $fiat_to_montgomery(&mut out, &$fiat_constr(current));
                Self(out)
            }

            pub const fn from_u64(n: u64) -> Self {
                let mut limbs = [0u64; $FE_LIMBS_SIZE];
                limbs[0] = n;
                Self::init(limbs)
            }


            /// Get the sign of the field element
            pub fn sign(&self) -> Sign {
                let mut out = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_from_montgomery(&mut out, &self.0);
                if out[0] & 1 == 1 {
                    Sign::Negative
                } else {
                    Sign::Positive
                }
            }

            // there's no really negative number in Fp, but if high bit is set ...
            pub fn is_negative(&self) -> bool {
                let mut out = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_from_montgomery(&mut out, &self.0);
                (out[0] & 1) != 0
            }

            /// Initialize a new scalar from its little-endian bytes representation
            /// without size check.
            ///
            /// This is the native byte order of the underlying fiat-crypto
            /// representation. It doesn't verify if the element represented fits
            /// in the field, so it runs the risk of having elements that are
            /// greater or equal to the order of the field.
            pub const fn from_bytes_unchecked_le(bytes: &[u8; Self::SIZE_BYTES]) -> Self {
                let mut out = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                let mut out_mont = $fiat_constr_montgomery([0u64; $FE_LIMBS_SIZE]);
                $fiat_from_bytes(&mut out.0, bytes);
                $fiat_to_montgomery(&mut out_mont, &out);
                $FE(out_mont)
            }

            /// Initialize a new scalar from its big-endian bytes representation
            /// without size check. See [`Self::from_bytes_unchecked_le`].
            pub const fn from_bytes_unchecked_be(bytes: &[u8; Self::SIZE_BYTES]) -> Self {
                let mut buf = [0u8; Self::SIZE_BYTES];
                buf.copy_from_slice(bytes);
                buf.reverse(); // swap endianness to the native little-endian
                Self::from_bytes_unchecked_le(&buf)
            }

            /// Initialize a new scalar from its little-endian bytes
            /// representation, in constant time.
            ///
            /// The returned [`crate::mp::ct::CtOption`] is marked absent when
            /// the represented value is not canonical (greater or equal to
            /// the field order); the carried element is then zero.
            pub fn from_bytes_le_ct(
                bytes: &[u8; Self::SIZE_BYTES],
            ) -> crate::mp::ct::CtOption<Self> {
                use crate::mp::ct::{CtLesser, CtSelect};
                use crate::mp::limbs::LimbsLE;

                let mut out = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                let mut out_mont = $fiat_constr_montgomery([0u64; $FE_LIMBS_SIZE]);
                $fiat_from_bytes(&mut out.0, bytes);

                // modulus limbs, least-significant first
                let mut p = [0u64; $FE_LIMBS_SIZE];
                for (dst, src) in p.iter_mut().zip($FIELD_P_LIMBS.iter().rev()) {
                    *dst = *src;
                }

                // canonical when strictly less than the modulus
                let valid = LimbsLE::ct_lt(LimbsLE(&out.0), LimbsLE(&p));

                // conversion below always runs on an in-range value
                out.0.ct_assign(valid.negate(), &[0u64; $FE_LIMBS_SIZE]);
                $fiat_to_montgomery(&mut out_mont, &out);
                crate::mp::ct::CtOption::from((valid, $FE(out_mont)))
            }

            /// Initialize a new scalar from its big-endian bytes
            /// representation, in constant time.
            /// See [`Self::from_bytes_le_ct`].
            pub fn from_bytes_be_ct(
                bytes: &[u8; Self::SIZE_BYTES],
            ) -> crate::mp::ct::CtOption<Self> {
                let mut buf = [0u8; Self::SIZE_BYTES];
                buf.copy_from_slice(bytes);
                buf.reverse(); // swap endianness to the native little-endian
                Self::from_bytes_le_ct(&buf)
            }

            /// Initialize a new scalar from its little-endian bytes representation.
            ///
            /// If the represented value overflow the field element size,
            /// then None is returned.
            pub fn from_bytes_le(bytes: &[u8; Self::SIZE_BYTES]) -> Option<Self> {
                Self::from_bytes_le_ct(bytes).into_option()
            }

            /// Initialize a new scalar from its big-endian bytes representation.
            ///
            /// If the represented value overflow the field element size,
            /// then None is returned.
            pub fn from_bytes_be(bytes: &[u8; Self::SIZE_BYTES]) -> Option<Self> {
                let mut buf = [0u8; Self::SIZE_BYTES];
                buf.copy_from_slice(bytes);
                buf.reverse(); // swap endianness to the native little-endian
                Self::from_bytes_le(&buf)
            }

            /// Output the little-endian bytes representation (the native order).
            pub const fn to_bytes_le(&self) -> [u8; Self::SIZE_BYTES] {
                let mut out_normal = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                let mut out = [0u8; Self::SIZE_BYTES];
                $fiat_from_montgomery(&mut out_normal, &self.0);
                $fiat_to_bytes(&mut out, &out_normal.0);
                out
            }

            /// Output the big-endian bytes representation.
            pub const fn to_bytes_be(&self) -> [u8; Self::SIZE_BYTES] {
                let mut out = self.to_bytes_le();
                out.reverse(); // swap endianness
                out
            }

            /// Get the multiplicative inverse using the Bernstein-Yang
            /// "safegcd" constant-time modular inversion algorithm.
            ///
            /// This is an alternative to the Fermat-little-theorem based
            /// `inverse` (which computes `self^(p-2)` via a curve-specific
            /// addition chain), and does not need a hand-written addition
            /// chain per field. It runs in constant time with respect to the
            /// input.
            ///
            /// The divsteps are run in batches by [`crate::mp::safegcd`]: the
            /// fiat-crypto `divstep` primitive is a single step, which would
            /// mean one full-width pass per step (~741 of them for a 256-bit
            /// modulus), so only `msat` is used from the generated code here.
            ///
            /// Note that 0 doesn't have a multiplicative inverse and will
            /// result in a panic
            pub fn inverse_safegcd(&self) -> Self {
                assert!(!self.is_zero());

                // the saturated two's-complement representation of f and g
                // uses one extra limb compared to a field element.
                const SAT_LIMBS: usize = $FE_LIMBS_SIZE + 1;

                // f starts as the modulus m (in saturated form)
                let mut msat = [0u64; SAT_LIMBS];
                $fiat_msat(&mut msat);

                let iterations = crate::mp::safegcd::iterations(&msat);

                // g starts as the integer value of self, i.e. taken out of the
                // Montgomery domain; the accumulator is seeded with the
                // Montgomery one so that the result comes back as a Montgomery
                // representative.
                let mut a_std = $fiat_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_from_montgomery(&mut a_std, &self.0);

                let (v, f_is_negative) = crate::mp::safegcd::inverse::<
                    { $FE_LIMBS_SIZE },
                    { $FE_LIMBS_SIZE + 1 },
                >(
                    &msat, &a_std.0, &(Self::one().0).0, iterations
                );

                // the batched accumulator already carries the division by
                // 2^steps, so all that is left is the sign of f
                let v_fe = $FE($fiat_constr_montgomery(v));
                let neg_v = -&v_fe;
                <$FE as crate::mp::ct::CtSelect>::ct_select(f_is_negative, &neg_v, &v_fe)
            }
        }

        // unsuffixed `from_bytes` / `to_bytes` / `from_bytes_unchecked` aliases,
        // pointing at the native default for this field ($endian)
        $crate::fiat_field_serde_default_bytes!($FE, $endian);
    };
}

#[doc(hidden)]
#[macro_export]
macro_rules! fiat_field_solinas_impl {
    // Backward-compatible arm: no explicit default endianness defaults to
    // big-endian (the native wire order for the SEC2 curves).
    ($(#[$outer:meta])* $FE:ident, $SIZE_BITS:expr, $FIELD_P_BYTES:expr, $FE_LIMBS_SIZE:expr, $fiat_tight_constr:ident, $fiat_loose_constr:ident, $fiat_tighten:ident, $fiat_relax:ident, $fiat_nonzero:ident, $fiat_add:ident, $fiat_sub:ident, $fiat_mul:ident, $fiat_square:ident, $fiat_opp:ident, $fiat_to_bytes:ident, $fiat_from_bytes:ident, $fiat_selectznz:ident) => {
        crate::fiat_field_solinas_impl!(
            $(#[$outer])* $FE, $SIZE_BITS, $FIELD_P_BYTES, $FE_LIMBS_SIZE,
            $fiat_tight_constr, $fiat_loose_constr, $fiat_tighten, $fiat_relax,
            $fiat_nonzero, $fiat_add, $fiat_sub, $fiat_mul, $fiat_square,
            $fiat_opp, $fiat_to_bytes, $fiat_from_bytes, $fiat_selectznz,
            be
        );
    };

    ($(#[$outer:meta])* $FE:ident, $SIZE_BITS:expr, $FIELD_P_BYTES:expr, $FE_LIMBS_SIZE:expr, $fiat_tight_constr:ident, $fiat_loose_constr:ident, $fiat_tighten:ident, $fiat_relax:ident, $fiat_nonzero:ident, $fiat_add:ident, $fiat_sub:ident, $fiat_mul:ident, $fiat_square:ident, $fiat_opp:ident, $fiat_to_bytes:ident, $fiat_from_bytes:ident, $fiat_selectznz:ident, $endian:ident) => {
        crate::fiat_field_common_impl!(
            $FE,
            $SIZE_BITS,
            $FE_LIMBS_SIZE,
            $fiat_tight_constr,
            $fiat_add,
            $fiat_sub,
            $fiat_mul,
            $fiat_square,
            $fiat_opp,
            $fiat_nonzero,
            $fiat_selectznz,
            $endian
        );

        impl $FE {
            // build from a little endian limbs size
            //
            // probably should be removed from unsaturated solinas strategy, as this easy
            // to introduce serious bugs..
            const fn init(current: [u64; $FE_LIMBS_SIZE]) -> Self {
                Self($fiat_tight_constr(current))
            }

            pub const fn from_u64(n: u64) -> Self {
                // unsatured solinas run the risk of overflow, so use from_bytes
                // no risk of running into the P limit with a u64
                let [n0, n1, n2, n3, n4, n5, n6, n7] = n.to_be_bytes();
                let mut bytes = [0u8; Self::SIZE_BYTES];
                bytes[Self::SIZE_BYTES - 8] = n0;
                bytes[Self::SIZE_BYTES - 7] = n1;
                bytes[Self::SIZE_BYTES - 6] = n2;
                bytes[Self::SIZE_BYTES - 5] = n3;
                bytes[Self::SIZE_BYTES - 4] = n4;
                bytes[Self::SIZE_BYTES - 3] = n5;
                bytes[Self::SIZE_BYTES - 2] = n6;
                bytes[Self::SIZE_BYTES - 1] = n7;
                //bytes[Self::SIZE_BYTES - 8..].copy_from_slice(&n.to_be_bytes());
                Self::from_bytes_unchecked_be(&bytes)
            }

            /// Get the sign of the field element
            pub fn sign(&self) -> Sign {
                let out = &self.0;
                if out[0] & 1 == 1 {
                    Sign::Negative
                } else {
                    Sign::Positive
                }
            }

            // there's no really negative number in Fp, but if high bit is set ...
            pub fn is_negative(&self) -> bool {
                let out = &self.0;
                (out[0] & 1) != 0
            }

            /// Initialize a new scalar from its little-endian bytes representation
            /// without size check.
            ///
            /// This is the native byte order of the underlying fiat-crypto
            /// representation. It doesn't verify if the element represented fits
            /// in the field, so it runs the risk of having elements that are
            /// greater or equal than the order of the field.
            pub const fn from_bytes_unchecked_le(bytes: &[u8; Self::SIZE_BYTES]) -> Self {
                let mut out = $fiat_tight_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_from_bytes(&mut out, bytes);
                $FE(out)
            }

            /// Initialize a new scalar from its big-endian bytes representation
            /// without size check. See [`Self::from_bytes_unchecked_le`].
            pub const fn from_bytes_unchecked_be(bytes: &[u8; Self::SIZE_BYTES]) -> Self {
                let mut buf = [0u8; Self::SIZE_BYTES];
                buf.copy_from_slice(bytes);
                buf.reverse(); // swap endianness to the native little-endian
                Self::from_bytes_unchecked_le(&buf)
            }

            /// Initialize a new scalar from its little-endian bytes
            /// representation, in constant time.
            ///
            /// The returned [`crate::mp::ct::CtOption`] is marked absent when
            /// the represented value is not canonical (greater or equal to
            /// the field order); the carried element is then zero.
            pub fn from_bytes_le_ct(
                bytes: &[u8; Self::SIZE_BYTES],
            ) -> crate::mp::ct::CtOption<Self> {
                use crate::mp::ct::{CtLesser, CtSelect};

                // the canonical check compares against the big-endian modulus
                let mut be = [0u8; Self::SIZE_BYTES];
                be.copy_from_slice(bytes);
                be.reverse();
                let valid = <&[u8; Self::SIZE_BYTES]>::ct_lt(&be, &$FIELD_P_BYTES);

                // decode an in-range value whatever the outcome: the input
                // bytes when canonical, zero otherwise
                let safe = <[u8; Self::SIZE_BYTES]>::ct_select(
                    valid,
                    bytes,
                    &[0u8; Self::SIZE_BYTES],
                );
                let mut out = $fiat_tight_constr([0u64; $FE_LIMBS_SIZE]);
                $fiat_from_bytes(&mut out, &safe);
                crate::mp::ct::CtOption::from((valid, $FE(out)))
            }

            /// Initialize a new scalar from its big-endian bytes
            /// representation, in constant time.
            /// See [`Self::from_bytes_le_ct`].
            pub fn from_bytes_be_ct(
                bytes: &[u8; Self::SIZE_BYTES],
            ) -> crate::mp::ct::CtOption<Self> {
                let mut buf = [0u8; Self::SIZE_BYTES];
                buf.copy_from_slice(bytes);
                buf.reverse(); // swap endianness to the native little-endian
                Self::from_bytes_le_ct(&buf)
            }

            /// Initialize a new scalar from its little-endian bytes representation.
            ///
            /// If the represented value overflow the field element size,
            /// then None is returned.
            pub fn from_bytes_le(bytes: &[u8; Self::SIZE_BYTES]) -> Option<Self> {
                Self::from_bytes_le_ct(bytes).into_option()
            }

            /// Initialize a new scalar from its big-endian bytes representation.
            ///
            /// If the represented value overflow the field element size,
            /// then None is returned.
            pub fn from_bytes_be(bytes: &[u8; Self::SIZE_BYTES]) -> Option<Self> {
                let mut buf = [0u8; Self::SIZE_BYTES];
                buf.copy_from_slice(bytes);
                buf.reverse(); // swap endianness to the native little-endian
                Self::from_bytes_le(&buf)
            }

            /// Output the little-endian bytes representation (the native order).
            pub const fn to_bytes_le(&self) -> [u8; Self::SIZE_BYTES] {
                let mut out = [0u8; Self::SIZE_BYTES];
                $fiat_to_bytes(&mut out, &self.0);
                out
            }

            /// Output the big-endian bytes representation.
            pub const fn to_bytes_be(&self) -> [u8; Self::SIZE_BYTES] {
                let mut out = self.to_bytes_le();
                out.reverse(); // swap endianness
                out
            }

            /// Get the multiplicative inverse using the Bernstein-Yang
            /// "safegcd" constant-time modular inversion algorithm.
            ///
            /// The unsaturated-Solinas representation cannot be handed to
            /// [`crate::mp::safegcd`] the way a Montgomery field's limbs can,
            /// since safegcd works on saturated two's-complement limbs. It
            /// goes through the canonical byte encoding instead, which is the
            /// saturated form; the two conversions are a few tens of cycles
            /// against an inversion's several thousand.
            ///
            /// There being no Montgomery domain here, the accumulator is
            /// seeded with a plain one and the result comes back as the plain
            /// integer.
            ///
            /// Note that 0 doesn't have a multiplicative inverse and will
            /// result in a panic
            pub fn inverse_safegcd(&self) -> Self {
                assert!(!self.is_zero());
                self.inverse_safegcd_or_zero()
            }

            /// [`Self::inverse_safegcd`] without the non-zero precondition:
            /// returns 0 for 0, in constant time, as the Fermat inverse
            /// `self^(p-2)` does.
            pub(crate) fn inverse_safegcd_or_zero(&self) -> Self {
                /// saturated 64-bit limbs a field element occupies
                const SAT: usize = ($FE::SIZE_BITS + 63) / 64;
                /// bytes of the canonical encoding
                const NB: usize = $FE::SIZE_BYTES;
                /// the modulus, saturated little-endian
                const MODULUS: [u64; SAT] =
                    $crate::mp::limbs::limbs_from_be::<NB, SAT>(&$FIELD_P_BYTES);

                // f starts as the modulus, in the one-limb-wider form that
                // leaves room for the sign of f and g
                let mut msat = [0u64; SAT + 1];
                let mut i = 0;
                while i < SAT {
                    msat[i] = MODULUS[i];
                    i += 1;
                }

                let a = $crate::mp::limbs::limbs_from_le::<NB, SAT>(&self.to_bytes_le());
                let mut one = [0u64; SAT];
                one[0] = 1;

                let iterations = $crate::mp::safegcd::iterations(&msat);
                let (v, f_is_negative) =
                    $crate::mp::safegcd::inverse::<SAT, { SAT + 1 }>(&msat, &a, &one, iterations);

                // the accumulator is reduced, so the encoding round-trips
                let v_fe = Self::from_bytes_unchecked_le(
                    &$crate::mp::limbs::limbs_to_le::<SAT, NB>(&v),
                );
                let neg_v = -&v_fe;
                <$FE as $crate::mp::ct::CtSelect>::ct_select(f_is_negative, &neg_v, &v_fe)
            }
        }

        // unsuffixed `from_bytes` / `to_bytes` / `from_bytes_unchecked` aliases,
        // pointing at the native default for this field ($endian)
        $crate::fiat_field_serde_default_bytes!($FE, $endian);
    };
}

#[doc(hidden)]
#[macro_export]
macro_rules! fiat_field_sqrt_define {
    ($FE:ident) => {
        impl FieldSqrt for $FE {
            fn sqrt(&self) -> CtOption<$FE> {
                self.sqrt()
            }
        }
    };
}

#[doc(hidden)]
#[macro_export]
macro_rules! fiat_field_unittest {
    ($FE:ident) => {
        fn fe_u64(i: u64) -> $FE {
            let mut x8 = [0u8; $FE::SIZE_BYTES];
            let b7 = (i >> 56) as u8;
            let b6 = (i >> 48) as u8;
            let b5 = (i >> 40) as u8;
            let b4 = (i >> 32) as u8;
            let b3 = (i >> 24) as u8;
            let b2 = (i >> 16) as u8;
            let b1 = (i >> 8) as u8;
            let b0 = i as u8;

            x8[$FE::SIZE_BYTES - 8] = b7;
            x8[$FE::SIZE_BYTES - 7] = b6;
            x8[$FE::SIZE_BYTES - 6] = b5;
            x8[$FE::SIZE_BYTES - 5] = b4;
            x8[$FE::SIZE_BYTES - 4] = b3;
            x8[$FE::SIZE_BYTES - 3] = b2;
            x8[$FE::SIZE_BYTES - 2] = b1;
            x8[$FE::SIZE_BYTES - 1] = b0;

            // x8 is laid out big-endian, so decode it as such regardless of
            // the type's default byte order.
            $FE::from_bytes_be(&x8).expect("working fe_u64")
        }

        fn random_fe_small() -> [$FE; 4] {
            [fe_u64(250), fe_u64(255), fe_u64(256), fe_u64(280)]
        }

        fn eq_small(v1: u64, v2: u64) {
            let f1 = $FE::from_u64(v1);
            let f2 = $FE::from_u64(v2);
            assert_eq!(f1 == f2, v1 == v2, "{} == {}", v1, v2)
        }

        fn ne_small(v1: u64, v2: u64) {
            let f1 = $FE::from_u64(v1);
            let f2 = $FE::from_u64(v2);
            assert_eq!(f1 != f2, v1 != v2, "{} != {}", v1, v2)
        }

        fn add_small(v1: u64, v2: u64) {
            let f1 = $FE::from_u64(v1);
            let f2 = $FE::from_u64(v2);
            let fr = $FE::from_u64(v1 + v2);
            assert_eq!(f1 + f2, fr)
        }

        fn square_small(v1: u64) {
            let f1 = $FE::from_u64(v1);
            let fr = $FE::from_u64(v1 * v1);
            assert_eq!(f1.square(), fr)
        }

        fn mul_small(v1: u64, v2: u64) {
            let f1 = $FE::from_u64(v1);
            let f2 = $FE::from_u64(v2);
            let fr = $FE::from_u64(v1 * v2);
            assert_eq!(f1 * f2, fr)
        }

        fn power_small(v1: u64, v2: u32) {
            let f1 = $FE::from_u64(v1);
            let fr = $FE::from_u64(v1.pow(v2));
            assert_eq!(f1.power_u64(v2 as u64), fr)
        }

        #[test]
        fn eq() {
            for i in 1..56 {
                eq_small(i, i);
                eq_small(i, i + 1);
                eq_small(i - 1, i);
                ne_small(i, i);
                ne_small(i, i + 1);
                ne_small(i - 1, i);
            }
        }

        #[test]
        fn add() {
            add_small(3, 24);
            add_small(0xff01, 1);
            add_small(0x10001, 0x100);
        }

        #[test]
        fn square() {
            square_small(3);
            square_small(0xff01);
            square_small(0x10001);
        }

        #[test]
        fn mul() {
            mul_small(3, 24);
            mul_small(0x0, 1);
            mul_small(0xff01, 1);
            mul_small(0x10001, 0x100);
        }

        #[test]
        fn power() {
            power_small(3, 24);
            power_small(0x2, 9);
            power_small(0xff01, 4);
            power_small(0x13, 13);
        }

        #[test]
        fn sub() {
            let f1 = $FE::from_u64(49);
            let f2 = $FE::from_u64(24);
            let fr = $FE::from_u64(25);

            assert_eq!(f1 - f2, fr)
        }

        #[test]
        fn sub_and_opp_add() {
            for fe in random_fe_small() {
                let zero1 = &fe + (-&fe);
                let zero2 = &fe - &fe;
                assert_eq!(zero1, $FE::zero(), "add opposite not zero");
                assert_eq!(zero2, $FE::zero(), "sub same not zero");
            }
        }

        #[test]
        fn u64_constructor() {
            for i in 250..260 {
                let f1 = $FE::from_u64(i);
                let f2 = fe_u64(i);
                assert_eq!(f1, f2)
            }
        }

        #[test]
        fn inverse() {
            for i in 1..124 {
                let fe = $FE::from_u64(i);
                let r = &fe * fe.inverse();
                println!("{} * {} = {}", fe, fe.inverse(), r);
                assert_eq!($FE::one(), r);
            }
        }

        #[test]
        fn endianness() {
            // le and be are exact reverses; both round-trip; cross-decode agrees.
            for i in [1u64, 2, 255, 256, 0x0102_0304_0506_0708] {
                let a = fe_u64(i);

                let le = a.to_bytes_le();
                let be = a.to_bytes_be();
                let mut le_reversed = le;
                le_reversed.reverse();
                assert_eq!(le_reversed, be, "le.reverse() != be for {}", i);

                assert_eq!($FE::from_bytes_le(&le).expect("le roundtrip"), a);
                assert_eq!($FE::from_bytes_be(&be).expect("be roundtrip"), a);
                assert_eq!($FE::from_bytes_unchecked_le(&le), a);
                assert_eq!($FE::from_bytes_unchecked_be(&be), a);

                // from_bytes_be(b) == from_bytes_le(reverse(b))
                let mut be_reversed = be;
                be_reversed.reverse();
                assert_eq!(
                    $FE::from_bytes_be(&be).unwrap(),
                    $FE::from_bytes_le(&be_reversed).unwrap()
                );

                // slice variants round-trip too
                let mut sl = [0u8; $FE::SIZE_BYTES];
                a.to_slice_le(&mut sl);
                assert_eq!($FE::from_slice_le(&sl).expect("le slice"), a);
                a.to_slice_be(&mut sl);
                assert_eq!($FE::from_slice_be(&sl).expect("be slice"), a);
            }
        }

        #[test]
        fn wide_bytes() {
            // The same value evaluated one byte at a time: the slow but plainly
            // correct Horner the digit-wise reduction has to agree with.
            fn reference(random: &[u8; $FE::SIZE_BYTES * 2]) -> $FE {
                let c256 = $FE::from_u64(256);
                let mut acc = $FE::zero();
                for b in random.iter() {
                    acc = &acc * &c256 + $FE::from_u64(*b as u64);
                }
                acc
            }

            // the test buffers are laid out big-endian, so reduce them as such
            // regardless of the type's default byte order.
            assert_eq!(
                $FE::init_from_wide_bytes_be([0u8; $FE::SIZE_BYTES * 2]),
                $FE::zero()
            );

            let mut wide = [0u8; $FE::SIZE_BYTES * 2];
            wide[$FE::SIZE_BYTES * 2 - 1] = 5;
            assert_eq!($FE::init_from_wide_bytes_be(wide), $FE::from_u64(5));

            // the largest input, 2^(16 * SIZE_BYTES) - 1, against that power of
            // two reached by doubling — a path that shares no code with either
            // reduction
            let mut two_pow = $FE::one();
            for _ in 0..($FE::SIZE_BYTES * 16) {
                two_pow = two_pow.double();
            }
            assert_eq!(
                $FE::init_from_wide_bytes_be([0xffu8; $FE::SIZE_BYTES * 2]),
                &two_pow - &$FE::one()
            );

            // a spread of full-width buffers against the byte-at-a-time
            // reference, each also read back through the little-endian entry
            // point to check the two agree on the byte order
            for seed in [0x01u8, 0x7f, 0x80, 0xa5, 0xfe].iter() {
                let mut wide = [0u8; $FE::SIZE_BYTES * 2];
                let mut x = *seed;
                for b in wide.iter_mut() {
                    *b = x;
                    x = x.wrapping_mul(31).wrapping_add(17);
                }
                let expected = reference(&wide);
                assert_eq!($FE::init_from_wide_bytes_be(wide), expected);

                let mut le = wide;
                le.reverse();
                assert_eq!($FE::init_from_wide_bytes_le(le), expected);
            }
        }

        #[test]
        fn from_bytes_ct() {
            // a canonical value (large: p - constant) roundtrips as present
            let x = -$FE::from_u64(0x1234_5678_9abc_def0);
            let (present, y) = $FE::from_bytes_le_ct(&x.to_bytes_le()).into_parts();
            assert!(present.is_true());
            assert_eq!(y, x);
            let (present, y) = $FE::from_bytes_be_ct(&x.to_bytes_be()).into_parts();
            assert!(present.is_true());
            assert_eq!(y, x);

            // the modulus itself must be rejected: take the encoding of -1
            // (p - 1) and add one to its little-endian bytes
            let mut p_le = (-$FE::one()).to_bytes_le();
            for b in p_le.iter_mut() {
                let (v, carry) = b.overflowing_add(1);
                *b = v;
                if !carry {
                    break;
                }
            }
            let opt = $FE::from_bytes_le_ct(&p_le);
            assert!(opt.is_present().is_false(), "p itself must be rejected");
            // the carried placeholder must be the (safe) zero element
            assert_eq!(opt.into_parts().1, $FE::zero());
            // and the Option variant built on top must agree
            assert!($FE::from_bytes_le(&p_le).is_none());

            // all-ones is >= p for any field whose modulus fits SIZE_BYTES
            let ff = [0xffu8; $FE::SIZE_BYTES];
            assert!($FE::from_bytes_le_ct(&ff).is_present().is_false());
        }
    };
}

#[doc(hidden)]
#[macro_export]
macro_rules! fiat_field_safegcd_unittest {
    ($FE:ident) => {
        #[test]
        fn inverse_safegcd_matches_fermat() {
            // Cross-check the two inversions against each other and against
            // the defining property a*a^-1 = 1. These must name the two
            // implementations directly: `inverse` is whichever of them is
            // faster for this field, so comparing against it would compare
            // one of them with itself.
            for i in 1..200u64 {
                let fe = $FE::from_u64(i);
                let via_fermat = fe.inverse_fermat();
                let via_safegcd = fe.inverse_safegcd();
                assert_eq!(via_fermat, via_safegcd, "safegcd != fermat for {}", i);
                assert_eq!(&fe * &via_safegcd, $FE::one(), "a * a^-1 != 1 for {}", i);
                // and `inverse` has to be one of them
                assert_eq!(
                    fe.inverse(),
                    via_safegcd,
                    "inverse != either path for {}",
                    i
                );
            }

            // also exercise some large/structured values built from bytes
            // (big-endian, top byte zeroed to stay below the modulus)
            let mut bytes = [0xa5u8; $FE::SIZE_BYTES];
            bytes[0] = 0; // keep it below the modulus
            let fe = $FE::from_bytes_be(&bytes).expect("below modulus");
            assert_eq!(fe.inverse_fermat(), fe.inverse_safegcd());
            assert_eq!(&fe * &fe.inverse_safegcd(), $FE::one());

            // A deterministic sweep of full-width values: squaring spreads a
            // small seed across the whole field, so unlike the small integers
            // above these exercise every limb, both signs of the final `f`,
            // and the batching boundaries of the safegcd inversion.
            let mut acc = $FE::from_u64(0x9e37_79b9_7f4a_7c15);
            for i in 0..64u64 {
                acc = acc.square() * &$FE::from_u64(i | 1);
                if acc.is_zero() {
                    continue;
                }
                assert_eq!(
                    acc.inverse_fermat(),
                    acc.inverse_safegcd(),
                    "safegcd != fermat at sweep {}",
                    i
                );
                assert_eq!(&acc * &acc.inverse_safegcd(), $FE::one());
            }
        }
    };
}

#[doc(hidden)]
#[macro_export]
macro_rules! fiat_field_sqrt_unittest {
    ($FE:ident) => {
        #[test]
        fn sqrt() {
            let mut found = 0;
            let tested = 56;
            for i in 2..tested {
                let f = $FE::from_u64(i);
                match f.sqrt().into_option() {
                    None => println!("{} no sqrt", i),
                    Some(r) => {
                        assert_eq!(&r * &r, f, "$FE returns a sqrt for {} that is not valid", i);
                        found += 1
                    }
                }
            }
            assert!(
                found > 1,
                "not enough sqrt found={} tested={}",
                found,
                tested - 1
            )
        }
    };
}
