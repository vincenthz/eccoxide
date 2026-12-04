//! Montgomery multiplication specialised for the p384 base field.
//!
//! Hand-written replacement for the fiat-crypto generated `fiat_p384_mul` and
//! `fiat_p384_square`, exploiting the shape of
//!
//! ```text
//! p = 2^384 - 2^128 - 2^96 + 2^32 - 1
//!   = [0x00000000ffffffff, 0xffffffff00000000, 0xfffffffffffffffe,
//!      0xffffffffffffffff, 0xffffffffffffffff, 0xffffffffffffffff]   (LE limbs)
//! ```
//!
//! The schoolbook multiplication is unchanged, only the reduction is
//! optimised for the special form of `p`, and every addition is written so
//! that the carries stay in a single `adds`/`adcs` flag chain, instead of
//! being returned as values as fiat does.
//!
//! # The reduction
//!
//! `p = 2^32 - 1 (mod 2^64)`, so `-p^-1 = 2^32 + 1 (mod 2^64)` and the
//! Montgomery multiplier of a reduction round is `w = d0 + (d0 << 32)`: a
//! shift and an add, no multiplication. Writing `K = 2^384 - p = 2^128 + 2^96
//! - 2^32 + 1`, adding `w*p` to the accumulator `d` is
//!
//! ```text
//! d + w*p = d + w*2^384 - w*K
//! ```
//!
//! `w` is chosen so that `d + w*p = 0 (mod 2^64)`, i.e. the low limb of `w*K`
//! is exactly `d0`: it never needs computing, and the subtraction of the low
//! limb never borrows. One round, dividing by `2^64`, is therefore
//!
//! ```text
//! [d5 d4 d3 d2 d1 d0]  ->  [w d5 d4 d3 d2 d1] - [0 0 0 k3 k2 k1]
//! ```
//!
//! with `[k3 k2 k1] = floor(w*K / 2^64)`. `K` has three non-zero limbs
//! `[1, 0x00000000ffffffff, 0xffffffff00000001]`, so that is two widening
//! multiplies by constants, which the backend is free to strength-reduce,
//! a three-limb add chain and a six-limb subtract chain. The generic
//! word-by-word Montgomery reduction issues seven products per round, one
//! for the multiplier and one per limb of `p`.
//!
//! This is the same round as s2n-bignum's `montreds` (`bignum_montmul_p384`).
//!
//! # Why reduce the low half rather than interleave (CIOS)
//!
//! p256 interleaves the rows of the product with the reduction rounds, in a
//! five-limb accumulator. The same layout does not fit in seven limbs here:
//! the accumulator before a round is bounded by `p*(2^64 + 1)`, which for
//! p384 exceeds `2^448`, as `p` is much closer to `2^384` than p256's
//! is to `2^256`. So the full `2*6`-limb product `a*b = H*2^384 + L` is
//! formed first, and the six rounds only run over the low half `L`.
//!
//! # Bounds
//!
//! With `a, b < p`:
//!
//! * a round maps a 6-limb `d < 2^384` to `(d + w*p) / 2^64 <= p + (2^384 - 1 -
//!   p) / 2^64 < 2^384`: the result fits in six limbs again, so the top
//!   subtraction never borrows out, and nothing carries beyond the window.
//! * after the six rounds, `R = (L + M*p) / 2^384` for some `M < 2^384`, so
//!   `R < (2^384 + 2^384*p) / 2^384 = p + 1`.
//! * `H = floor(a*b / 2^384) < p`, so `R + H < 2p < 2^385`, which fits in six
//!   limbs and a carry bit, and a single conditional subtraction of `p`
//!   canonicalises it.
//!
//! `R + H = (a*b + M*p) / 2^384 = a*b*2^-384 (mod p)`, the Montgomery product.

#[cfg(not(feature = "p384r1-optimised"))]
use crate::curve::fiat::p384_64::fiat_p384_montgomery_domain_field_element;

#[cfg(feature = "p384r1-optimised")]
mod optimised {
    use crate::curve::fiat::p384_64::fiat_p384_montgomery_domain_field_element;

    /// `p`, little-endian limbs.
    const P: [u64; 6] = [
        0x0000_0000_ffff_ffff,
        0xffff_ffff_0000_0000,
        0xffff_ffff_ffff_fffe,
        0xffff_ffff_ffff_ffff,
        0xffff_ffff_ffff_ffff,
        0xffff_ffff_ffff_ffff,
    ];

    /// Limb 0 of `K = 2^384 - p = 2^128 + 2^96 - 2^32 + 1`.
    const K0: u64 = 0xffff_ffff_0000_0001;
    /// Limb 1 of `K`; limb 2 is 1 and the rest are zero.
    const K1: u64 = 0x0000_0000_ffff_ffff;

    /// Widening multiply, returning `(low, high)`.
    #[inline(always)]
    const fn wide(a: u64, b: u64) -> (u64, u64) {
        let t = (a as u128) * (b as u128);
        (t as u64, (t >> 64) as u64)
    }

    /// `a + b + carry`, returning the sum and the carry out.
    #[inline(always)]
    const fn adc(a: u64, b: u64, carry: bool) -> (u64, bool) {
        let (x, c1) = a.overflowing_add(b);
        let (y, c2) = x.overflowing_add(carry as u64);
        // at most one of c1, c2 can be set
        (y, c1 | c2)
    }

    /// `a - b - borrow`, returning the difference and the borrow out.
    ///
    /// Written as the two's complement addition `a + !b + !borrow`, whose
    /// carry out is the complement of the borrow out. The backend recognises
    /// it as an add chain and keeps it in the flags (on aarch64 it is
    /// exactly `sbcs`, whose carry flag is the inverted borrow). The direct
    /// form, a pair of `overflowing_sub`, is not recognised there and breaks
    /// the chain into a `subs`/`cset` per limb.
    #[inline(always)]
    const fn sbb(a: u64, b: u64, borrow: bool) -> (u64, bool) {
        let (d, carry) = adc(a, !b, !borrow);
        (d, !carry)
    }

    /// `a - b`, returning the difference and the borrow out: the head of a
    /// subtract chain. `sbb(a, b, false)` computes the same, but its `+ 1`
    /// carry-in is not folded back into a single `subs`.
    #[inline(always)]
    const fn sub(a: u64, b: u64) -> (u64, bool) {
        a.overflowing_sub(b)
    }

    /// `t += a * bi * 2^(64*I)`: one row of the schoolbook product.
    ///
    /// Done as two passes so that each is a single carry chain: first the low
    /// halves of the six products, landing on limbs `I..I+5` and carrying into
    /// the still empty limb `I+6`, then the high halves on limbs `I+1..I+6`.
    /// The second pass does not carry out of limb `I+6`, the partial product
    /// being below `2^(384 + 64(I+1))`.
    ///
    /// `I` is a const parameter, and the rows are called one by one rather than
    /// from a loop, so that every limb index is a constant: the backend does
    /// not unroll a loop over the rows by itself, and would otherwise keep the
    /// 12-limb accumulator in memory.
    #[inline(always)]
    const fn row<const I: usize>(t: &mut [u64; 12], a: &[u64; 6], bi: u64) {
        let mut lo = [0u64; 6];
        let mut hi = [0u64; 6];
        let mut k = 0;
        while k < 6 {
            (lo[k], hi[k]) = wide(a[k], bi);
            k += 1;
        }

        let mut c = false;
        k = 0;
        while k < 6 {
            (t[I + k], c) = adc(t[I + k], lo[k], c);
            k += 1;
        }
        t[I + 6] = c as u64;

        c = false;
        k = 0;
        while k < 6 {
            (t[I + 1 + k], c) = adc(t[I + 1 + k], hi[k], c);
            k += 1;
        }
    }

    /// One reduction round, `(d + w*p) / 2^64`; see the module documentation.
    #[inline(always)]
    const fn reduce_round(d: [u64; 6]) -> [u64; 6] {
        let w = d[0].wrapping_add(d[0] << 32);

        // [k3 k2 k1] = floor(w * K / 2^64); the dropped low limb is d[0]
        let (_, h0) = wide(w, K0);
        let (l1, h1) = wide(w, K1);
        let (k1, c) = adc(h0, l1, false);
        let (k2, c) = adc(h1, w, c);
        let k3 = c as u64;

        // [w d5 d4 d3 d2 d1] - [0 0 0 k3 k2 k1], which never borrows out
        let (n0, brw) = sub(d[1], k1);
        let (n1, brw) = sbb(d[2], k2, brw);
        let (n2, brw) = sbb(d[3], k3, brw);
        let (n3, brw) = sbb(d[4], 0, brw);
        let (n4, brw) = sbb(d[5], 0, brw);
        let (n5, _) = sbb(w, 0, brw);
        [n0, n1, n2, n3, n4, n5]
    }

    /// `a * b * 2^-384 mod p`, for `a` and `b` already reduced.
    #[inline(always)]
    const fn mont_mul(a: &[u64; 6], b: &[u64; 6]) -> [u64; 6] {
        // the 12-limb product a * b = H * 2^384 + L
        let mut t = [0u64; 12];
        row::<0>(&mut t, a, b[0]);
        row::<1>(&mut t, a, b[1]);
        row::<2>(&mut t, a, b[2]);
        row::<3>(&mut t, a, b[3]);
        row::<4>(&mut t, a, b[4]);
        row::<5>(&mut t, a, b[5]);

        // R = L * 2^-384 (mod p), six rounds over the low half
        let mut d = [t[0], t[1], t[2], t[3], t[4], t[5]];
        d = reduce_round(d);
        d = reduce_round(d);
        d = reduce_round(d);
        d = reduce_round(d);
        d = reduce_round(d);
        d = reduce_round(d);

        // r = R + H < 2p, six limbs and a carry
        let (r0, c) = adc(d[0], t[6], false);
        let (r1, c) = adc(d[1], t[7], c);
        let (r2, c) = adc(d[2], t[8], c);
        let (r3, c) = adc(d[3], t[9], c);
        let (r4, c) = adc(d[4], t[10], c);
        let (r5, c) = adc(d[5], t[11], c);
        let r6 = c as u64;

        // subtract p once if that does not borrow
        let (s0, brw) = sub(r0, P[0]);
        let (s1, brw) = sbb(r1, P[1], brw);
        let (s2, brw) = sbb(r2, P[2], brw);
        let (s3, brw) = sbb(r3, P[3], brw);
        let (s4, brw) = sbb(r4, P[4], brw);
        let (s5, brw) = sbb(r5, P[5], brw);
        let (_, brw) = sbb(r6, 0, brw);

        let keep = 0u64.wrapping_sub(brw as u64);
        [
            (r0 & keep) | (s0 & !keep),
            (r1 & keep) | (s1 & !keep),
            (r2 & keep) | (s2 & !keep),
            (r3 & keep) | (s3 & !keep),
            (r4 & keep) | (s4 & !keep),
            (r5 & keep) | (s5 & !keep),
        ]
    }

    /// Montgomery multiplication in the p384 base field.
    ///
    /// Drop-in replacement for `fiat_p384_mul`: `out1 = arg1 * arg2 * 2^-384 mod p`,
    /// with both arguments and the result in the Montgomery domain and reduced.
    pub const fn p384_mul(
        out1: &mut fiat_p384_montgomery_domain_field_element,
        arg1: &fiat_p384_montgomery_domain_field_element,
        arg2: &fiat_p384_montgomery_domain_field_element,
    ) {
        out1.0 = mont_mul(&arg1.0, &arg2.0);
    }

    /// Montgomery squaring in the p384 base field.
    ///
    /// Drop-in replacement for `fiat_p384_square`. Like the fiat routine it reuses
    /// the multiplication schedule rather than a symmetry-exploiting one, but since
    /// [`mont_mul`] is inlined here the backend gets to share the `a[i]*a[j]` and
    /// `a[j]*a[i]` products.
    pub const fn p384_square(
        out1: &mut fiat_p384_montgomery_domain_field_element,
        arg1: &fiat_p384_montgomery_domain_field_element,
    ) {
        out1.0 = mont_mul(&arg1.0, &arg1.0);
    }
}

#[cfg(feature = "p384r1-optimised")]
pub use optimised::{p384_mul, p384_square};

#[cfg(not(feature = "p384r1-optimised"))]
#[inline]
pub const fn p384_mul(
    out1: &mut fiat_p384_montgomery_domain_field_element,
    arg1: &fiat_p384_montgomery_domain_field_element,
    arg2: &fiat_p384_montgomery_domain_field_element,
) {
    use super::super::fiat::p384_64::fiat_p384_mul;
    fiat_p384_mul(out1, arg1, arg2)
}

#[cfg(not(feature = "p384r1-optimised"))]
#[inline]
pub const fn p384_square(
    out1: &mut fiat_p384_montgomery_domain_field_element,
    arg1: &fiat_p384_montgomery_domain_field_element,
) {
    use super::super::fiat::p384_64::fiat_p384_square;
    fiat_p384_square(out1, arg1)
}

#[cfg(test)]
mod tests {
    use super::{p384_mul, p384_square};
    use crate::curve::fiat::p384_64::{
        fiat_p384_montgomery_domain_field_element as Fe, fiat_p384_mul, fiat_p384_square,
    };

    const P: [u64; 6] = [
        0x0000_0000_ffff_ffff,
        0xffff_ffff_0000_0000,
        0xffff_ffff_ffff_fffe,
        0xffff_ffff_ffff_ffff,
        0xffff_ffff_ffff_ffff,
        0xffff_ffff_ffff_ffff,
    ];

    fn lt_p(x: &[u64; 6]) -> bool {
        for i in (0..6).rev() {
            if x[i] != P[i] {
                return x[i] < P[i];
            }
        }
        false
    }

    /// `p - x`, for `0 < x <= p`.
    fn p_minus(x: &[u64; 6]) -> [u64; 6] {
        let mut out = [0u64; 6];
        let mut borrow = false;
        for i in 0..6 {
            let (d, b1) = P[i].overflowing_sub(x[i]);
            let (d, b2) = d.overflowing_sub(borrow as u64);
            out[i] = d;
            borrow = b1 | b2;
        }
        assert!(!borrow);
        out
    }

    /// splitmix64, enough to spread inputs over all the limbs
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }
        /// A reduced element; biased towards the top of the range, where the
        /// carries are, about half of the time.
        fn fe(&mut self) -> [u64; 6] {
            loop {
                let mut x = [0u64; 6];
                for l in x.iter_mut() {
                    *l = self.next();
                }
                if self.next() & 1 == 0 {
                    x = p_minus(&[x[0] & 0xffff, 0, 0, 0, 0, 0]);
                    x[0] = x[0].wrapping_sub(1);
                    if x == [0; 6] {
                        continue;
                    }
                }
                if lt_p(&x) {
                    return x;
                }
            }
        }
    }

    fn edge_cases() -> Vec<[u64; 6]> {
        // 2^384 mod p = K, Montgomery one
        let k = [0xffff_ffff_0000_0001, 0x0000_0000_ffff_ffff, 1, 0, 0, 0];
        let one = [1, 0, 0, 0, 0, 0];
        let two = [2, 0, 0, 0, 0, 0];
        let mut v = vec![
            [0; 6],
            one,
            two,
            k,
            p_minus(&one),
            p_minus(&two),
            p_minus(&k),
            // (p - 1) / 2 and (p + 1) / 2
            [
                0x0000_0000_7fff_ffff,
                0x7fff_ffff_8000_0000,
                0xffff_ffff_ffff_ffff,
                0xffff_ffff_ffff_ffff,
                0xffff_ffff_ffff_ffff,
                0x7fff_ffff_ffff_ffff,
            ],
            [
                0x0000_0000_8000_0000,
                0x7fff_ffff_8000_0000,
                0xffff_ffff_ffff_ffff,
                0xffff_ffff_ffff_ffff,
                0xffff_ffff_ffff_ffff,
                0x7fff_ffff_ffff_ffff,
            ],
            // all-ones low limbs, top limbs of p
            [u64::MAX, 0xffff_ffff_0000_0000 - 1, P[2], P[3], P[4], P[5]],
            [u64::MAX; 6].map(|x| x >> 1),
            [0, 0, 0, 0, 0, 1 << 63],
            [u64::MAX, u64::MAX, u64::MAX, u64::MAX, u64::MAX, 0],
        ];
        for x in v.iter() {
            assert!(lt_p(x), "edge case not reduced: {:x?}", x);
        }
        v.sort();
        v.dedup();
        v
    }

    fn check(a: &[u64; 6], b: &[u64; 6]) {
        let (fa, fb) = (Fe(*a), Fe(*b));
        let mut expected = Fe([0; 6]);
        let mut got = Fe([0; 6]);
        fiat_p384_mul(&mut expected, &fa, &fb);
        p384_mul(&mut got, &fa, &fb);
        assert_eq!(got.0, expected.0, "mul({:x?}, {:x?})", a, b);
        assert!(lt_p(&got.0), "mul({:x?}, {:x?}) not reduced", a, b);
    }

    fn check_square(a: &[u64; 6]) {
        let fa = Fe(*a);
        let mut expected = Fe([0; 6]);
        let mut got = Fe([0; 6]);
        fiat_p384_square(&mut expected, &fa);
        p384_square(&mut got, &fa);
        assert_eq!(got.0, expected.0, "square({:x?})", a);
        assert!(lt_p(&got.0), "square({:x?}) not reduced", a);
    }

    #[test]
    fn matches_fiat_on_edge_cases() {
        let edges = edge_cases();
        for a in edges.iter() {
            check_square(a);
            for b in edges.iter() {
                check(a, b);
            }
        }
    }

    #[test]
    fn matches_fiat_on_random_inputs() {
        let mut rng = Rng(0x0123_4567_89ab_cdef);
        for _ in 0..4096 {
            let (a, b) = (rng.fe(), rng.fe());
            check(&a, &b);
            check_square(&a);
        }
        for e in edge_cases().iter() {
            for _ in 0..256 {
                let r = rng.fe();
                check(e, &r);
                check(&r, e);
            }
        }
    }

    #[test]
    fn matches_fiat_on_long_chains() {
        // feed results back in, as the point formulas do
        let mut rng = Rng(42);
        let (mut x, mut y) = (Fe(rng.fe()), Fe(rng.fe()));
        let (mut fx, mut fy) = (Fe(x.0), Fe(y.0));
        for _ in 0..20000 {
            let mut t = Fe([0; 6]);
            let mut ft = Fe([0; 6]);
            p384_mul(&mut t, &x, &y);
            fiat_p384_mul(&mut ft, &fx, &fy);
            let mut s = Fe([0; 6]);
            let mut fs = Fe([0; 6]);
            p384_square(&mut s, &t);
            fiat_p384_square(&mut fs, &ft);
            assert_eq!(t.0, ft.0);
            assert_eq!(s.0, fs.0);
            (x, y) = (s, t);
            (fx, fy) = (fs, ft);
        }
    }
}
