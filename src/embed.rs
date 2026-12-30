//! Minimal strict interval core and a deterministic trigonometric table,
//! both from integer arithmetic only.
//!
//! House context: the estate's `interval-core` / `continued-fractions` crates
//! are the published pattern (checked i128 endpoints, directed rounding), but
//! this crate ships ZERO third-party dependencies, so a minimal bounded
//! reimplementation lives here instead of depending on them. Everything is
//! fixed-point at scale 2^64 in i128 endpoints; every rounding is directed
//! outward, so every enclosure is proven, not estimated. No floating point.
//!
//! Determinism: pi is computed from the Machin identity with a rigorous
//! alternating-series tail bound; cos/sin of 2 pi j / n come from Taylor
//! series with a rigorous first-omitted-term remainder bound. The same input
//! always produces bit-identical output.

use alloc::vec::Vec;
use core::cmp::Ordering;

use crate::cyclo::CycloElem;
use crate::rat::Rat;
use crate::{wide, Error};

/// Fixed-point scale exponent: the value x is represented by x * 2^64.
pub const SHIFT: u32 = 64;
/// 2^64 as i128 (the fixed-point unit for 1.0).
pub const SCALE: i128 = 1i128 << 64;

/// A strict interval [lo, hi] of fixed-point values (scale 2^64), invariant
/// lo <= hi. Endpoints are exact integers; the enclosed real interval is
/// [lo / 2^64, hi / 2^64].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Iv {
    /// Lower endpoint (fixed-point, scale 2^64).
    pub lo: i128,
    /// Upper endpoint (fixed-point, scale 2^64).
    pub hi: i128,
}

impl Iv {
    /// The point interval 0.
    pub const fn zero() -> Iv {
        Iv { lo: 0, hi: 0 }
    }

    /// The point interval 1.
    pub const fn one() -> Iv {
        Iv {
            lo: SCALE,
            hi: SCALE,
        }
    }

    /// Exact point interval for an integer value (checked: |v| <= 2^63).
    pub fn from_i128(v: i128) -> Result<Iv, Error> {
        let s = v.checked_mul(SCALE).ok_or(Error::Overflow)?;
        Ok(Iv { lo: s, hi: s })
    }

    /// Outward-rounded enclosure of a rational (checked).
    pub fn from_rat(r: &Rat) -> Result<Iv, Error> {
        Ok(Iv {
            lo: r.fixed_floor(SHIFT)?,
            hi: r.fixed_ceil(SHIFT)?,
        })
    }

    /// Checked addition (endpoint-wise; exact at fixed scale).
    pub fn add(&self, other: &Iv) -> Result<Iv, Error> {
        Ok(Iv {
            lo: self.lo.checked_add(other.lo).ok_or(Error::Overflow)?,
            hi: self.hi.checked_add(other.hi).ok_or(Error::Overflow)?,
        })
    }

    /// Checked subtraction.
    pub fn sub(&self, other: &Iv) -> Result<Iv, Error> {
        Ok(Iv {
            lo: self.lo.checked_sub(other.hi).ok_or(Error::Overflow)?,
            hi: self.hi.checked_sub(other.lo).ok_or(Error::Overflow)?,
        })
    }

    /// Checked negation.
    pub fn neg(&self) -> Result<Iv, Error> {
        Ok(Iv {
            lo: self.hi.checked_neg().ok_or(Error::Overflow)?,
            hi: self.lo.checked_neg().ok_or(Error::Overflow)?,
        })
    }

    /// Scale by an integer (directed: sign-aware).
    pub fn scale(&self, c: i128) -> Result<Iv, Error> {
        if c >= 0 {
            Ok(Iv {
                lo: self.lo.checked_mul(c).ok_or(Error::Overflow)?,
                hi: self.hi.checked_mul(c).ok_or(Error::Overflow)?,
            })
        } else {
            Ok(Iv {
                lo: self.hi.checked_mul(c).ok_or(Error::Overflow)?,
                hi: self.lo.checked_mul(c).ok_or(Error::Overflow)?,
            })
        }
    }

    /// Multiply by a positive integer (directed division of endpoints).
    pub fn div_pos(&self, d: i128) -> Result<Iv, Error> {
        if d <= 0 {
            return Err(Error::ZeroDivisor);
        }
        Ok(Iv {
            lo: div_floor_i128(self.lo, d),
            hi: div_ceil_i128(self.hi, d),
        })
    }

    /// Strict interval multiplication: the four corner products are computed
    /// exactly in 256 bits, the true extreme corners are selected, and only
    /// then are they rounded outward to fixed scale.
    pub fn mul(&self, other: &Iv) -> Result<Iv, Error> {
        let p00 = wide::mul_i128(self.lo, other.lo);
        let p01 = wide::mul_i128(self.lo, other.hi);
        let p10 = wide::mul_i128(self.hi, other.lo);
        let p11 = wide::mul_i128(self.hi, other.hi);
        let mut min = p00;
        let mut max = p00;
        for p in [p01, p10, p11] {
            if cmp_wide(&p, &min) == Ordering::Less {
                min = p;
            }
            if cmp_wide(&p, &max) == Ordering::Greater {
                max = p;
            }
        }
        Ok(Iv {
            lo: floor_shift(min)?,
            hi: ceil_shift(max)?,
        })
    }

    /// True iff the rational r lies inside this interval (exact test, via
    /// cross multiplication in 256 bits — no division, works for any
    /// denominator).
    pub fn contains(&self, r: &Rat) -> Result<bool, Error> {
        // r in [lo/2^64, hi/2^64]  <=>  r.num * 2^64 in [lo * r.den, hi * r.den]
        // (r.den > 0 always; all products exact in 256 bits)
        let lhs = wide::mul_i128(r.num(), SCALE);
        let a = wide::mul_i128(self.lo, r.den());
        let b = wide::mul_i128(self.hi, r.den());
        Ok(cmp_wide(&lhs, &a) != Ordering::Less && cmp_wide(&lhs, &b) != Ordering::Greater)
    }

    /// The interval as an exact rational pair (lo, hi).
    pub fn to_rats(&self) -> Result<(Rat, Rat), Error> {
        Ok((
            Rat::from_fixed(self.lo, SHIFT)?,
            Rat::from_fixed(self.hi, SHIFT)?,
        ))
    }
}

fn cmp_wide(a: &(i128, u128), b: &(i128, u128)) -> Ordering {
    match a.0.cmp(&b.0) {
        Ordering::Equal => a.1.cmp(&b.1),
        o => o,
    }
}

/// floor(w / 2^64) for a 256-bit product w = (hi, lo).
fn floor_shift(w: (i128, u128)) -> Result<i128, Error> {
    let (hi, lo) = w;
    let base = hi.checked_mul(SCALE).ok_or(Error::Overflow)?;
    let frac = (lo >> 64) as i128;
    base.checked_add(frac).ok_or(Error::Overflow)
}

/// ceil(w / 2^64) for a 256-bit product w = (hi, lo).
fn ceil_shift(w: (i128, u128)) -> Result<i128, Error> {
    let f = floor_shift(w)?;
    let rem = w.1 & ((1u128 << 64) - 1);
    if rem != 0 {
        f.checked_add(1).ok_or(Error::Overflow)
    } else {
        Ok(f)
    }
}

fn div_floor_i128(num: i128, den: i128) -> i128 {
    let q = num / den;
    let r = num % den;
    if r != 0 && r < 0 {
        q - 1
    } else {
        q
    }
}

fn div_ceil_i128(num: i128, den: i128) -> i128 {
    let q = num / den;
    let r = num % den;
    if r > 0 {
        q + 1
    } else {
        q
    }
}

/// arctan(1/k) for integer k >= 2, as a strict interval, via the alternating
/// Taylor series with a rigorous decreasing-term tail bound.
fn arctan_inv(k: u32) -> Result<Iv, Error> {
    if k < 2 {
        return Err(Error::Invariant);
    }
    let kf = (k * k) as i128;
    let mut sum = Iv::zero();
    let mut kpow = k as i128; // k^(2t+1), starting at t = 0
    let mut t = 0u32;
    loop {
        let denom = (2i128 * (t as i128) + 1)
            .checked_mul(kpow)
            .ok_or(Error::Overflow)?;
        if denom <= 0 {
            return Err(Error::Overflow);
        }
        let q = SCALE / denom;
        let r = SCALE % denom;
        if q == 0 {
            // term < 1 ulp; the remaining tail is bounded by the first
            // omitted term times 1/(1 - 1/k^2) <= 4/3 ulp for k >= 2;
            // enclose with +/- 2 ulp.
            return Ok(Iv {
                lo: sum.lo.checked_sub(2).ok_or(Error::Overflow)?,
                hi: sum.hi.checked_add(2).ok_or(Error::Overflow)?,
            });
        }
        let term = Iv {
            lo: q,
            hi: if r != 0 { q + 1 } else { q },
        };
        if t % 2 == 0 {
            sum = sum.add(&term)?;
        } else {
            sum = sum.sub(&term)?;
        }
        kpow = kpow.checked_mul(kf).ok_or(Error::Overflow)?;
        t += 1;
        if t > 64 {
            return Err(Error::Invariant);
        }
    }
}

/// pi as a strict interval (Machin: pi/4 = 4 arctan(1/5) - arctan(1/239)).
/// Enclosure width is a few thousand fixed-point ulps (~1e-16); plenty for
/// the interval-certified fallback of v0.1, and fully deterministic.
pub fn pi_iv() -> Result<Iv, Error> {
    let a = arctan_inv(5)?;
    let b = arctan_inv(239)?;
    let pi_over_4 = a.scale(4)?.sub(&b)?;
    pi_over_4.scale(4)
}

/// (cos theta, sin theta) for theta in [0, 2 pi), as strict intervals, via
/// Taylor series. Terms decrease from k >= 24 onward (theta^2 < 40 <
/// (2k-1)(2k) there), so the remainder is bounded by the first omitted term.
fn cos_sin(theta: &Iv) -> Result<(Iv, Iv), Error> {
    let t2 = theta.mul(theta)?;
    let mut tc = Iv::one(); // cos term t_0 = 1
    let mut ts = *theta; // sin term s_0 = theta
    let mut sc = Iv::one(); // cos partial sum includes t_0
    let mut ss = *theta; // sin partial sum includes s_0 = theta
    let mut k = 1u32;
    loop {
        let den_c = (2 * k - 1) as i128 * (2 * k) as i128;
        let den_s = (2 * k) as i128 * (2 * k + 1) as i128;
        let next_c = tc.mul(&t2)?.div_pos(den_c)?;
        let next_s = ts.mul(&t2)?.div_pos(den_s)?;
        tc = next_c;
        ts = next_s;
        if k % 2 == 1 {
            sc = sc.sub(&tc)?;
            ss = ss.sub(&ts)?;
        } else {
            sc = sc.add(&tc)?;
            ss = ss.add(&ts)?;
        }
        if tc.hi <= 1 && k >= 24 {
            let den_next = (2 * k + 1) as i128 * (2 * k + 2) as i128;
            let bound = tc.mul(&t2)?.div_pos(den_next)?;
            let bnd = bound.hi;
            return Ok((
                Iv {
                    lo: sc.lo.checked_sub(bnd).ok_or(Error::Overflow)?,
                    hi: sc.hi.checked_add(bnd).ok_or(Error::Overflow)?,
                },
                Iv {
                    lo: ss.lo.checked_sub(bnd).ok_or(Error::Overflow)?,
                    hi: ss.hi.checked_add(bnd).ok_or(Error::Overflow)?,
                },
            ));
        }
        k += 1;
        if k > 96 {
            return Err(Error::Invariant);
        }
    }
}

/// Strict enclosures of (cos(2 pi j / n), sin(2 pi j / n)) for j = 0..n.
pub fn trig_table(n: u32) -> Result<Vec<(Iv, Iv)>, Error> {
    if n < 1 {
        return Err(Error::InvalidN);
    }
    let pi = pi_iv()?;
    let two_pi = pi.scale(2)?;
    let mut out = Vec::with_capacity(n as usize);
    for j in 0..n {
        let theta = two_pi.scale(j as i128)?.div_pos(n as i128)?;
        out.push(cos_sin(&theta)?);
    }
    Ok(out)
}

/// Embed a field element into the plane under the principal embedding
/// (zeta_n -> e^{2 pi i / n}), returning strict interval enclosures of the
/// real and imaginary parts. The table must be `trig_table(f.n())`.
pub fn embed(z: &CycloElem<'_>, table: &[(Iv, Iv)]) -> Result<(Iv, Iv), Error> {
    let coeffs = z.coeffs();
    if coeffs.len() > table.len() {
        return Err(Error::Invariant);
    }
    let mut re = Iv::zero();
    let mut im = Iv::zero();
    for (i, &c) in coeffs.iter().enumerate() {
        let (cos, sin) = table[i];
        let ci = Iv::from_i128(c)?;
        re = re.add(&ci.mul(&cos)?)?;
        im = im.add(&ci.mul(&sin)?)?;
    }
    let d = z.den();
    Ok((re.div_pos(d)?, im.div_pos(d)?))
}

/// Strict rational enclosure (lower, upper) of |z|^2 for z a difference
/// vector in the plane. This is the interval-certified fallback of
/// [`crate::unit::unit_distance`].
pub fn distance_squared_interval(
    z: &CycloElem<'_>,
    table: &[(Iv, Iv)],
) -> Result<(Rat, Rat), Error> {
    let (re, im) = embed(z, table)?;
    let r2 = re.mul(&re)?;
    let i2 = im.mul(&im)?;
    let s = r2.add(&i2)?;
    s.to_rats()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cyclo::ZetaField;

    #[test]
    fn pi_enclosure_sane() {
        // pi in [3, 4] and 355/113 - 1e-6 < pi < 355/113 + 1e-6 is far too
        // coarse; instead check the enclosure width is tiny and the interval
        // sits between 3 and 4 as exact rationals.
        let pi = pi_iv().unwrap();
        assert!(pi.lo > 3 * SCALE);
        assert!(pi.hi < 4 * SCALE);
        let (lo, hi) = pi.to_rats().unwrap();
        assert!(lo < hi);
        let width = hi.sub(&lo).unwrap();
        assert!(width < Rat::new(1, 1_000_000).unwrap());
    }

    #[test]
    fn trig_exact_values() {
        // n = 6: cos(2 pi / 6) = cos(pi/3) = 1/2 exactly; sin = sqrt(3)/2.
        let table = trig_table(6).unwrap();
        let (cos1, sin1) = table[1];
        assert!(cos1.contains(&Rat::new(1, 2).unwrap()).unwrap());
        // sqrt(3)/2 to 20 digits (well inside the ~1e-17 enclosure width)
        let sqrt3_2 = Rat::new(86602540378443864676i128, 100_000_000_000_000_000_000i128).unwrap();
        assert!(sin1.contains(&sqrt3_2).unwrap());
        // j = 3: theta = pi: cos = -1, sin = 0.
        let (cos3, sin3) = table[3];
        assert!(cos3.contains(&Rat::new(-1, 1).unwrap()).unwrap());
        assert!(sin3.contains(&Rat::zero()).unwrap());
        // n = 4: j = 1: theta = pi/2: cos = 0, sin = 1.
        let table4 = trig_table(4).unwrap();
        assert!(table4[1].0.contains(&Rat::zero()).unwrap());
        assert!(table4[1].1.contains(&Rat::one()).unwrap());
    }

    #[test]
    fn embed_zeta3_and_distance() {
        let f = ZetaField::new(3).unwrap();
        let table = trig_table(3).unwrap();
        let z = f.zeta().unwrap();
        let (re, im) = embed(&z, &table).unwrap();
        // zeta_3 = -1/2 + i sqrt(3)/2
        assert!(re.contains(&Rat::new(-1, 2).unwrap()).unwrap());
        let sqrt3_2 = Rat::new(86602540378443864676i128, 100_000_000_000_000_000_000i128).unwrap();
        assert!(im.contains(&sqrt3_2).unwrap());
        // |zeta_3 - 1|^2 = (-3/2)^2 + 3/4 = 3 exactly (rational!)
        let d = f.one().sub(&z).unwrap();
        let (lo, hi) = distance_squared_interval(&d, &table).unwrap();
        let three = Rat::new(3, 1).unwrap();
        assert!(lo <= three && three <= hi);
    }

    #[test]
    fn interval_mul_directed() {
        // [0, 1] * [0, 1] = [0, 1]
        let a = Iv { lo: 0, hi: SCALE };
        let b = Iv { lo: 0, hi: SCALE };
        let p = a.mul(&b).unwrap();
        assert_eq!(p, Iv { lo: 0, hi: SCALE });
        // [-1, 0] * [0, 1] = [-1, 0]
        let c = Iv { lo: -SCALE, hi: 0 };
        let q = c.mul(&b).unwrap();
        assert_eq!(q, Iv { lo: -SCALE, hi: 0 });
        // width sanity: [1/2, 1] * [1/2, 1] subset of [1/4, 1]
        let h = Iv {
            lo: SCALE / 2,
            hi: SCALE,
        };
        let r = h.mul(&h).unwrap();
        assert!(r.lo >= SCALE / 4 - 2);
        assert!(r.hi <= SCALE + 2);
    }
}
