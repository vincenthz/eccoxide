//! Karatsuba multiplication and squaring in the curve448 base field, behind
//! the `curve448-optimised` feature.
//!
//! Drop-in replacements for `fiat_p448_carry_mul` and `fiat_p448_carry_square`:
//! same representation (8 unsaturated limbs of 56 bits), same contract (loose
//! inputs, every limb at most `3 * 2^56`, to a tight output, every limb at
//! most `2^56`) and the same final carry chain. They are hand-written, not
//! generated and proven by fiat-crypto, so the tests below check them against
//! the fiat routines.
//!
//! # The Goldilocks trick
//!
//! With `t = 2^56` and `φ = t^4 = 2^224`, the prime is `p = φ^2 - φ - 1`, so
//! `φ^2 = φ + 1` modulo p. Splitting `a = a_lo + a_hi·φ` and `b` alike into
//! halves of 4 limbs:
//!
//! ```text
//! a·b = a_lo·b_lo + (a_lo·b_hi + a_hi·b_lo)·φ + a_hi·b_hi·φ^2
//!     = (P0 + P1) + (P2 - P0)·φ                           (mod p)
//!
//! P0 = a_lo·b_lo,   P1 = a_hi·b_hi,   P2 = (a_lo + a_hi)·(b_lo + b_hi)
//! ```
//!
//! three 4×4 limb products: 48 word multiplications, against the 98 the fiat
//! routine issues (64 for the schoolbook product, and more where it recomputes
//! the products folded by the reduction). Squaring needs three 4-limb squares,
//! 30 word multiplications against 56.
//!
//! Each `P` has 7 coefficients in `t`; `(P0 + P1) + (P2 - P0)·t^4` has 11, and
//! `t^8 = t^4 + 1` folds the top 3 back onto the low and middle limbs.
//! `P2 - P0` never goes negative coefficient-wise, as `P2` contains every
//! product `P0` does.
//!
//! # Bounds
//!
//! With input limbs at most `3·2^56`, the half sums are at most `6·2^56`
//! (doubled for the squaring's cross products, `12·2^56 < 2^64`) and every
//! uncarried output limb stays below `2^120`, so it all fits `u128`. The
//! carry chain then leaves every limb at most `2^56`, the tight bound of the
//! fiat representation.

use crate::curve::fiat::p448_solinas_64::{
    fiat_p448_loose_field_element, fiat_p448_tight_field_element,
};

const MASK: u128 = (1 << 56) - 1;

#[inline(always)]
const fn wide(a: u64, b: u64) -> u128 {
    (a as u128) * (b as u128)
}

/// The 7 coefficients of the product of two 4-limb polynomials.
#[inline(always)]
const fn mul4(a: &[u64; 4], b: &[u64; 4]) -> [u128; 7] {
    [
        wide(a[0], b[0]),
        wide(a[0], b[1]) + wide(a[1], b[0]),
        wide(a[0], b[2]) + wide(a[1], b[1]) + wide(a[2], b[0]),
        wide(a[0], b[3]) + wide(a[1], b[2]) + wide(a[2], b[1]) + wide(a[3], b[0]),
        wide(a[1], b[3]) + wide(a[2], b[2]) + wide(a[3], b[1]),
        wide(a[2], b[3]) + wide(a[3], b[2]),
        wide(a[3], b[3]),
    ]
}

/// The 7 coefficients of the square of a 4-limb polynomial, the cross
/// products computed once and doubled.
#[inline(always)]
const fn sqr4(a: &[u64; 4]) -> [u128; 7] {
    let (a0x2, a1x2, a2x2) = (a[0] * 2, a[1] * 2, a[2] * 2);
    [
        wide(a[0], a[0]),
        wide(a0x2, a[1]),
        wide(a0x2, a[2]) + wide(a[1], a[1]),
        wide(a0x2, a[3]) + wide(a1x2, a[2]),
        wide(a1x2, a[3]) + wide(a[2], a[2]),
        wide(a2x2, a[3]),
        wide(a[3], a[3]),
    ]
}

/// The low and high halves of a field element, and their sum.
#[inline(always)]
const fn halves(a: &[u64; 8]) -> ([u64; 4], [u64; 4], [u64; 4]) {
    let lo = [a[0], a[1], a[2], a[3]];
    let hi = [a[4], a[5], a[6], a[7]];
    let sum = [a[0] + a[4], a[1] + a[5], a[2] + a[6], a[3] + a[7]];
    (lo, hi, sum)
}

/// Combine the three half products into the reduced, carried field element.
#[inline(always)]
const fn combine(p0: &[u128; 7], p1: &[u128; 7], p2: &[u128; 7]) -> [u64; 8] {
    // lo = P0 + P1 and hi = P2 - P0, coefficient-wise
    let lo = [
        p0[0] + p1[0],
        p0[1] + p1[1],
        p0[2] + p1[2],
        p0[3] + p1[3],
        p0[4] + p1[4],
        p0[5] + p1[5],
        p0[6] + p1[6],
    ];
    let hi = [
        p2[0] - p0[0],
        p2[1] - p0[1],
        p2[2] - p0[2],
        p2[3] - p0[3],
        p2[4] - p0[4],
        p2[5] - p0[5],
        p2[6] - p0[6],
    ];
    // lo + hi·t^4, with t^(8+j) = t^(4+j) + t^j
    let mut r0 = lo[0] + hi[4];
    let mut r1 = lo[1] + hi[5];
    let mut r2 = lo[2] + hi[6];
    let mut r3 = lo[3];
    let mut r4 = lo[4] + hi[0] + hi[4];
    let mut r5 = lo[5] + hi[1] + hi[5];
    let mut r6 = lo[6] + hi[2] + hi[6];
    let mut r7 = hi[3];

    // the carry chain of fiat_p448_carry_mul (3, 7, 4, 0, 5, 1, 6, 2, 7, 3,
    // 4, 0); a carry out of limb 7 is worth t^8 = t^4 + 1, so it goes to both
    // limb 0 and limb 4
    let mut c;
    c = r3 >> 56;
    r3 &= MASK;
    r4 += c;
    c = r7 >> 56;
    r7 &= MASK;
    r0 += c;
    r4 += c;
    c = r4 >> 56;
    r4 &= MASK;
    r5 += c;
    c = r0 >> 56;
    r0 &= MASK;
    r1 += c;
    c = r5 >> 56;
    r5 &= MASK;
    r6 += c;
    c = r1 >> 56;
    r1 &= MASK;
    r2 += c;
    c = r6 >> 56;
    r6 &= MASK;
    r7 += c;
    c = r2 >> 56;
    r2 &= MASK;
    r3 += c;
    // every limb is now below 2^64 (an interval bound over the loose input
    // range, the inputs all at their maximum): the rest of the chain fits u64
    let mask = MASK as u64;
    let (mut r0, mut r1, r2, mut r3) = (r0 as u64, r1 as u64, r2 as u64, r3 as u64);
    let (mut r4, mut r5, r6, mut r7) = (r4 as u64, r5 as u64, r6 as u64, r7 as u64);
    let c = r7 >> 56;
    r7 &= mask;
    r0 += c;
    r4 += c;
    let c = r3 >> 56;
    r3 &= mask;
    r4 += c;
    let c = r4 >> 56;
    r4 &= mask;
    r5 += c;
    let c = r0 >> 56;
    r0 &= mask;
    r1 += c;
    [r0, r1, r2, r3, r4, r5, r6, r7]
}

/// `a * b`, from loose operands to a tight result: the contract of
/// `fiat_p448_carry_mul`.
#[inline]
pub(crate) const fn carry_mul(
    out: &mut fiat_p448_tight_field_element,
    a: &fiat_p448_loose_field_element,
    b: &fiat_p448_loose_field_element,
) {
    let (a_lo, a_hi, a_sum) = halves(&a.0);
    let (b_lo, b_hi, b_sum) = halves(&b.0);
    let p0 = mul4(&a_lo, &b_lo);
    let p1 = mul4(&a_hi, &b_hi);
    let p2 = mul4(&a_sum, &b_sum);
    out.0 = combine(&p0, &p1, &p2);
}

/// The square of loose limbs, as tight limbs.
#[inline(always)]
const fn square_limbs(a: &[u64; 8]) -> [u64; 8] {
    let (a_lo, a_hi, a_sum) = halves(a);
    let p0 = sqr4(&a_lo);
    let p1 = sqr4(&a_hi);
    let p2 = sqr4(&a_sum);
    combine(&p0, &p1, &p2)
}

/// `a^2`, from a loose operand to a tight result: the contract of
/// `fiat_p448_carry_square`.
#[inline]
pub(crate) const fn carry_square(
    out: &mut fiat_p448_tight_field_element,
    a: &fiat_p448_loose_field_element,
) {
    out.0 = square_limbs(&a.0);
}

/// `a^(2^n)`, tight to tight: `n` successive squarings, the runs of the
/// exponentiation addition chains.
///
/// Each squaring's tight output is a valid loose input for the next, and the
/// whole run is one loop with the squaring inlined, so the limbs stay in
/// registers. Through [`carry_square`], a call per squaring, they would go
/// through memory each time, on the critical path of a chain where every
/// squaring waits for the previous one.
pub(crate) const fn square_n(
    a: &fiat_p448_tight_field_element,
    n: usize,
) -> fiat_p448_tight_field_element {
    let mut x = a.0;
    let mut i = 0;
    while i < n {
        x = square_limbs(&x);
        i += 1;
    }
    fiat_p448_tight_field_element(x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::fiat::p448_solinas_64::{fiat_p448_carry_mul, fiat_p448_carry_square};

    /// The loose bound of the fiat representation, inclusive.
    const LOOSE_MAX: u64 = 0x300000000000000;
    /// The tight bound of the fiat representation, inclusive.
    const TIGHT_MAX: u64 = 0x100000000000000;

    const TIGHT_ZERO: fiat_p448_tight_field_element = fiat_p448_tight_field_element([0; 8]);

    /// xorshift64*, enough to spread test inputs over the loose range.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
        }
        /// A limb in `0..=LOOSE_MAX`, biased towards the edges of the range.
        fn limb(&mut self) -> u64 {
            const EDGES: [u64; 8] = [
                0,
                1,
                (1 << 56) - 1,
                1 << 56,
                (2 << 56) - 1,
                2 << 56,
                LOOSE_MAX - 1,
                LOOSE_MAX,
            ];
            let r = self.next();
            if r & 3 == 0 {
                EDGES[(r >> 2) as usize & 7]
            } else {
                (r >> 2) % (LOOSE_MAX + 1)
            }
        }
        fn loose(&mut self) -> fiat_p448_loose_field_element {
            fiat_p448_loose_field_element(core::array::from_fn(|_| self.limb()))
        }
    }

    fn check_mul(a: &fiat_p448_loose_field_element, b: &fiat_p448_loose_field_element) {
        let (mut ours, mut fiat) = (TIGHT_ZERO, TIGHT_ZERO);
        carry_mul(&mut ours, a, b);
        fiat_p448_carry_mul(&mut fiat, a, b);
        assert!(
            ours.0.iter().all(|&l| l <= TIGHT_MAX),
            "not tight: {:x?}",
            ours.0
        );
        // the same coefficients through the same carry chain: the same limbs
        assert_eq!(ours.0, fiat.0, "a = {:x?}, b = {:x?}", a.0, b.0);
    }

    fn check_square(a: &fiat_p448_loose_field_element) {
        let (mut ours, mut fiat) = (TIGHT_ZERO, TIGHT_ZERO);
        carry_square(&mut ours, a);
        fiat_p448_carry_square(&mut fiat, a);
        assert!(
            ours.0.iter().all(|&l| l <= TIGHT_MAX),
            "not tight: {:x?}",
            ours.0
        );
        assert_eq!(ours.0, fiat.0, "a = {:x?}", a.0);
    }

    #[test]
    fn extremes() {
        let fills = [0, 1, TIGHT_MAX - 1, TIGHT_MAX, LOOSE_MAX - 1, LOOSE_MAX];
        for &x in fills.iter() {
            for &y in fills.iter() {
                let a = fiat_p448_loose_field_element([x; 8]);
                let b = fiat_p448_loose_field_element([y; 8]);
                check_mul(&a, &b);
            }
            check_square(&fiat_p448_loose_field_element([x; 8]));
        }
        // a single limb at the maximum, everywhere: each fold path on its own
        for i in 0..8 {
            for j in 0..8 {
                let mut a = [0u64; 8];
                let mut b = [0u64; 8];
                a[i] = LOOSE_MAX;
                b[j] = LOOSE_MAX;
                check_mul(
                    &fiat_p448_loose_field_element(a),
                    &fiat_p448_loose_field_element(b),
                );
            }
        }
    }

    #[test]
    fn matches_fiat_on_random_loose_inputs() {
        let mut rng = Rng(0x0123_4567_89ab_cdef);
        for _ in 0..100_000 {
            let a = rng.loose();
            let b = rng.loose();
            check_mul(&a, &b);
            check_square(&a);
        }
    }

    #[test]
    fn square_n_is_repeated_squaring() {
        let mut rng = Rng(0xfedc_ba98_7654_3210);
        for n in [0, 1, 2, 3, 27, 111] {
            // a tight starting point: square once from a loose one
            let mut a = TIGHT_ZERO;
            fiat_p448_carry_square(&mut a, &rng.loose());
            let mut expected = a;
            for _ in 0..n {
                let mut next = TIGHT_ZERO;
                fiat_p448_carry_square(&mut next, &fiat_p448_loose_field_element(expected.0));
                expected = next;
            }
            assert_eq!(square_n(&a, n).0, expected.0, "n = {n}");
        }
    }
}
