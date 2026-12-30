//! Checked exact rationals over i128, in the house style of camel-exact:
//! every arithmetic operation is checked; overflow is reported as
//! [`crate::Error::Overflow`] rather than wrapping or saturating; no floating
//! point anywhere in this crate.

use core::cmp::Ordering;

use crate::{wide, Error};

/// Exact rational number num/den with den > 0, stored fully reduced.
///
/// Canonical form: gcd(num, den) = 1 and den > 0, so structural equality is
/// mathematical equality.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Rat {
    num: i128,
    den: i128,
}

/// `2^shift` as i128, or [`Error::Overflow`].
fn pow2_i128(shift: u32) -> Result<i128, Error> {
    1i128.checked_shl(shift).ok_or(Error::Overflow)
}

impl Rat {
    /// The rational 0.
    pub const fn zero() -> Rat {
        Rat { num: 0, den: 1 }
    }

    /// The rational 1.
    pub const fn one() -> Rat {
        Rat { num: 1, den: 1 }
    }

    /// Build a normalized rational from an integer.
    pub const fn from_i128(num: i128) -> Rat {
        Rat { num, den: 1 }
    }

    /// Build `num / den`, normalized. `den == 0` is [`Error::ZeroDenominator`].
    pub fn new(num: i128, den: i128) -> Result<Rat, Error> {
        if den == 0 {
            return Err(Error::ZeroDenominator);
        }
        let (mut num, mut den) = (num, den);
        if den < 0 {
            num = num.checked_neg().ok_or(Error::Overflow)?;
            den = den.checked_neg().ok_or(Error::Overflow)?;
        }
        if num == 0 {
            return Ok(Rat { num: 0, den: 1 });
        }
        let g = gcd_i128(num, den);
        Ok(Rat {
            num: num / g,
            den: den / g,
        })
    }

    /// Numerator (always with positive denominator).
    pub const fn num(&self) -> i128 {
        self.num
    }

    /// Positive denominator.
    pub const fn den(&self) -> i128 {
        self.den
    }

    /// True iff this is zero.
    pub const fn is_zero(&self) -> bool {
        self.num == 0
    }

    /// Checked additive inverse.
    pub fn neg(&self) -> Result<Rat, Error> {
        Ok(Rat {
            num: self.num.checked_neg().ok_or(Error::Overflow)?,
            den: self.den,
        })
    }

    /// Checked addition.
    pub fn add(&self, other: &Rat) -> Result<Rat, Error> {
        let n1 = wide::mul_i128(self.num, other.den);
        let n2 = wide::mul_i128(other.num, self.den);
        let num = add_wide(&n1, &n2)?;
        let den = wide::mul_i128(self.den, other.den);
        Self::from_wide(num, den)
    }

    /// Checked subtraction.
    pub fn sub(&self, other: &Rat) -> Result<Rat, Error> {
        let n1 = wide::mul_i128(self.num, other.den);
        let n2 = wide::mul_i128(other.num, self.den);
        let num = sub_wide(&n1, &n2)?;
        let den = wide::mul_i128(self.den, other.den);
        Self::from_wide(num, den)
    }

    /// Checked multiplication.
    pub fn mul(&self, other: &Rat) -> Result<Rat, Error> {
        let num = wide::mul_i128(self.num, other.num);
        let den = wide::mul_i128(self.den, other.den);
        Self::from_wide(num, den)
    }

    /// Checked division by `other` (must be nonzero).
    pub fn div(&self, other: &Rat) -> Result<Rat, Error> {
        if other.is_zero() {
            return Err(Error::ZeroDivisor);
        }
        let num = wide::mul_i128(self.num, other.den);
        let den = wide::mul_i128(self.den, other.num);
        Self::from_wide(num, den)
    }

    /// Rebuild from wide (256-bit) products, checked for the i128 range, then
    /// reduced.
    fn from_wide(num: (i128, u128), den: (i128, u128)) -> Result<Rat, Error> {
        let num = fit_i128(num)?;
        let d = fit_i128(den)?;
        Self::new(num, d)
    }

    /// Exact comparison via cross multiplication in 256-bit arithmetic.
    pub fn cmp_rat(&self, other: &Rat) -> Ordering {
        let a = wide::mul_i128(self.num, other.den);
        let b = wide::mul_i128(other.num, self.den);
        cmp_wide(&a, &b)
    }

    /// Floor of `self * 2^shift` as an i128 (exact; [`Error::Overflow`] if the
    /// result leaves i128).
    pub fn fixed_floor(&self, shift: u32) -> Result<i128, Error> {
        self.floor_and_exact(shift).map(|(f, _)| f)
    }

    /// Ceiling of `self * 2^shift` as an i128.
    pub fn fixed_ceil(&self, shift: u32) -> Result<i128, Error> {
        let (f, exact) = self.floor_and_exact(shift)?;
        if exact {
            Ok(f)
        } else {
            f.checked_add(1).ok_or(Error::Overflow)
        }
    }

    /// floor(self * 2^shift) together with whether the value is an exact
    /// integer at that scale. Exact division by binary search on the
    /// quotient with 256-bit comparisons — no floating point, no
    /// remainder-chunk pitfalls.
    fn floor_and_exact(&self, shift: u32) -> Result<(i128, bool), Error> {
        let two = pow2_i128(shift)?;
        let n = wide::mul_i128(self.num, two);
        let den = self.den;
        if den == 0 {
            return Err(Error::ZeroDenominator);
        }
        let den_pos = if den < 0 {
            den.checked_neg().ok_or(Error::Overflow)?
        } else {
            den
        };
        // magnitude |num| * 2^shift as a nonneg 256-bit value
        let mag = if self.num >= 0 { n } else { neg_wide(&n)? };
        if mag.0 < 0 {
            return Err(Error::Invariant);
        }
        let mag_u = (mag.0 as u128, mag.1);
        let q = quotient_floor_u(&mag_u, den_pos)?;
        let exact = {
            let prod = wide::mul_u128_wide(q, den_pos as u128);
            prod.0 == mag_u.0 && prod.1 == mag_u.1
        };
        if q > i128::MAX as u128 {
            return Err(Error::Overflow);
        }
        let q = q as i128;
        let positive = (self.num >= 0) == (den > 0);
        if positive {
            Ok((q, exact))
        } else {
            // floor(-x) = -ceil(x) = -(q + (exact ? 0 : 1))
            let f = if exact {
                q.checked_neg().ok_or(Error::Overflow)?
            } else {
                q.checked_neg()
                    .ok_or(Error::Overflow)?
                    .checked_sub(1)
                    .ok_or(Error::Overflow)?
            };
            Ok((f, exact))
        }
    }

    /// Rational value of a fixed-point integer `v / 2^shift` (exact).
    pub fn from_fixed(v: i128, shift: u32) -> Result<Rat, Error> {
        let den = pow2_i128(shift)?;
        if v == 0 {
            return Ok(Rat { num: 0, den: 1 });
        }
        let g = gcd_i128(v, den);
        Ok(Rat {
            num: v / g,
            den: den / g,
        })
    }
}

impl Ord for Rat {
    fn cmp(&self, other: &Rat) -> Ordering {
        self.cmp_rat(other)
    }
}
impl PartialOrd for Rat {
    fn partial_cmp(&self, other: &Rat) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// gcd of two i128 via unsigned magnitudes; gcd(0, 0) = 0.
fn gcd_i128(a: i128, b: i128) -> i128 {
    let mut x = a.unsigned_abs();
    let mut y = b.unsigned_abs();
    while y != 0 {
        let r = x % y;
        x = y;
        y = r;
    }
    x as i128
}

/// Largest q in [0, 2^128) with q * den <= mag (den > 0, mag a nonnegative
/// 256-bit value), found by binary search with exact 256-bit products.
/// Quotients >= 2^128 come back as 2^128 - 1 and are turned into
/// [`Error::Overflow`] by the caller's range guard.
fn quotient_floor_u(mag: &(u128, u128), den: i128) -> Result<u128, Error> {
    if den == 0 {
        return Err(Error::ZeroDenominator);
    }
    let d = den.unsigned_abs();
    let mut lo_q = 0u128;
    let mut hi_q = u128::MAX;
    while lo_q < hi_q {
        let mid = lo_q + (hi_q - lo_q) / 2 + 1;
        let prod = wide::mul_u128_wide(mid, d);
        if cmp_u_wide(&prod, mag) != Ordering::Greater {
            lo_q = mid;
        } else {
            hi_q = mid - 1;
        }
    }
    Ok(lo_q)
}

fn cmp_u_wide(a: &(u128, u128), b: &(u128, u128)) -> Ordering {
    match a.0.cmp(&b.0) {
        Ordering::Equal => a.1.cmp(&b.1),
        o => o,
    }
}

fn fit_i128(v: (i128, u128)) -> Result<i128, Error> {
    let (hi, lo) = v;
    if hi == 0 {
        if lo > i128::MAX as u128 {
            return Err(Error::Overflow);
        }
        return Ok(lo as i128);
    }
    if hi == -1 {
        // value = lo - 2^128; the u128 -> i128 cast is exactly that
        // subtraction when lo >= 2^127, and out of range otherwise.
        if lo >= 1u128 << 127 {
            return Ok(lo as i128);
        }
        return Err(Error::Overflow);
    }
    Err(Error::Overflow)
}

fn add_wide(a: &(i128, u128), b: &(i128, u128)) -> Result<(i128, u128), Error> {
    let lo = a.1.wrapping_add(b.1);
    let carry = if lo < a.1 { 1i128 } else { 0i128 };
    let hi =
        a.0.checked_add(b.0)
            .and_then(|t| t.checked_add(carry))
            .ok_or(Error::Overflow)?;
    Ok((hi, lo))
}

fn neg_wide(v: &(i128, u128)) -> Result<(i128, u128), Error> {
    let carry = if v.1 == 0 { 0i128 } else { 1i128 };
    let hi =
        v.0.checked_neg()
            .and_then(|t| t.checked_sub(carry))
            .ok_or(Error::Overflow)?;
    Ok((hi, v.1.wrapping_neg()))
}

fn sub_wide(a: &(i128, u128), b: &(i128, u128)) -> Result<(i128, u128), Error> {
    add_wide(a, &neg_wide(b)?)
}

fn cmp_wide(a: &(i128, u128), b: &(i128, u128)) -> Ordering {
    match a.0.cmp(&b.0) {
        Ordering::Equal => a.1.cmp(&b.1),
        o => o,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rat_basics() {
        let a = Rat::new(3, 6).unwrap();
        assert_eq!(a, Rat::new(1, 2).unwrap());
        let b = Rat::new(-2, 3).unwrap();
        assert_eq!(a.add(&b).unwrap(), Rat::new(-1, 6).unwrap());
        assert_eq!(a.sub(&b).unwrap(), Rat::new(7, 6).unwrap());
        assert_eq!(a.mul(&b).unwrap(), Rat::new(-1, 3).unwrap());
        // (1/2) / (-2/3) = -3/4
        assert_eq!(a.div(&b).unwrap(), Rat::new(-3, 4).unwrap());
        assert!(a.div(&Rat::zero()).is_err());
        assert_eq!(Rat::new(1, -3).unwrap(), Rat::new(-1, 3).unwrap());
        assert!(Rat::new(1, 0).is_err());
        assert_eq!(a.neg().unwrap(), Rat::new(-1, 2).unwrap());
    }

    #[test]
    fn rat_cmp_and_fixed() {
        let a = Rat::new(1, 3).unwrap();
        let b = Rat::new(1, 2).unwrap();
        assert!(a < b);
        let r = Rat::new(1, 4).unwrap();
        assert_eq!(r.fixed_floor(4).unwrap(), 4);
        assert_eq!(r.fixed_ceil(4).unwrap(), 4);
        let r2 = Rat::new(1, 3).unwrap();
        // 1/3 * 16 = 5.333 -> floor 5, ceil 6
        assert_eq!(r2.fixed_floor(4).unwrap(), 5);
        assert_eq!(r2.fixed_ceil(4).unwrap(), 6);
        let r3 = Rat::new(-1, 3).unwrap();
        assert_eq!(r3.fixed_floor(4).unwrap(), -6);
        assert_eq!(r3.fixed_ceil(4).unwrap(), -5);
        assert_eq!(Rat::from_fixed(5, 4).unwrap(), Rat::new(5, 16).unwrap());
        assert_eq!(Rat::from_fixed(-5, 4).unwrap(), Rat::new(-5, 16).unwrap());
    }

    #[test]
    fn wide_mul_matches() {
        // -42 = (-1) * 2^128 + (2^128 - 42)
        assert_eq!(wide::mul_i128(7, -6), (-1i128, u128::MAX - 41));
        // i128::MAX * 2 = 2^128 - 2 (needs no high limb)
        assert_eq!(
            wide::mul_i128(i128::MAX, 2),
            (0i128, (i128::MAX as u128) * 2)
        );
        // i128::MIN * -1 = 2^127
        assert_eq!(wide::mul_i128(i128::MIN, -1), (0i128, 1u128 << 127));
    }
}
