//! Integer and rational polynomials in one variable, plus the Möbius
//! inversion construction of the cyclotomic polynomials.
//!
//! Conventions: little-endian coefficient vectors (`coeffs[i]` is the
//! coefficient of x^i), canonical form without trailing zero coefficients
//! (except the zero polynomial, stored as the empty vector).

use alloc::{vec, vec::Vec};

use crate::{rat::Rat, Error};

/// Polynomial with integer coefficients, little-endian, canonical.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IntPoly {
    coeffs: Vec<i128>,
}

impl IntPoly {
    /// The zero polynomial.
    pub fn zero() -> IntPoly {
        IntPoly { coeffs: Vec::new() }
    }

    /// The polynomial 1.
    pub fn one() -> IntPoly {
        IntPoly { coeffs: vec![1] }
    }

    /// Build from a coefficient vector, trimming trailing zeros.
    pub fn from_vec(coeffs: Vec<i128>) -> IntPoly {
        let mut c = coeffs;
        while c.last() == Some(&0) {
            c.pop();
        }
        IntPoly { coeffs: c }
    }

    /// Raw coefficient slice (canonical form).
    pub fn coeffs(&self) -> &[i128] {
        &self.coeffs
    }

    /// True for the zero polynomial.
    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    /// Degree, or `None` for the zero polynomial.
    pub fn deg(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    /// Coefficient of x^i (0 beyond the degree).
    pub fn coeff(&self, i: usize) -> i128 {
        self.coeffs.get(i).copied().unwrap_or(0)
    }

    /// Checked addition.
    pub fn add(&self, other: &IntPoly) -> Result<IntPoly, Error> {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            out.push(
                self.coeff(i)
                    .checked_add(other.coeff(i))
                    .ok_or(Error::Overflow)?,
            );
        }
        Ok(IntPoly::from_vec(out))
    }

    /// Checked subtraction.
    pub fn sub(&self, other: &IntPoly) -> Result<IntPoly, Error> {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            out.push(
                self.coeff(i)
                    .checked_sub(other.coeff(i))
                    .ok_or(Error::Overflow)?,
            );
        }
        Ok(IntPoly::from_vec(out))
    }

    /// Checked schoolbook multiplication.
    pub fn mul(&self, other: &IntPoly) -> Result<IntPoly, Error> {
        if self.is_zero() || other.is_zero() {
            return Ok(IntPoly::zero());
        }
        let mut out = vec![0i128; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                let p = a.checked_mul(b).ok_or(Error::Overflow)?;
                out[i + j] = out[i + j].checked_add(p).ok_or(Error::Overflow)?;
            }
        }
        Ok(IntPoly::from_vec(out))
    }

    /// Multiply by the integer `c` (checked).
    pub fn scale(&self, c: i128) -> Result<IntPoly, Error> {
        let mut out = Vec::with_capacity(self.coeffs.len());
        for &a in &self.coeffs {
            out.push(a.checked_mul(c).ok_or(Error::Overflow)?);
        }
        Ok(IntPoly::from_vec(out))
    }

    /// Division with remainder by a MONIC polynomial: self = q * m + r with
    /// deg r < deg m. Because m is monic, the quotient and remainder keep
    /// integer coefficients. Non-monic or zero m is [`Error::Invariant`].
    pub fn div_qr_monic(&self, m: &IntPoly) -> Result<(IntPoly, IntPoly), Error> {
        let dm = match m.deg() {
            Some(d) if m.coeff(d) == 1 => d,
            _ => return Err(Error::Invariant),
        };
        let ds = match self.deg() {
            Some(d) => d,
            None => return Ok((IntPoly::zero(), IntPoly::zero())),
        };
        let mut r = self.coeffs.clone();
        let mut q = vec![0i128; ds.saturating_sub(dm) + 1];
        let mut i = ds as isize;
        while i >= dm as isize {
            let lead = r[i as usize];
            if lead != 0 {
                let base = (i - dm as isize) as usize;
                q[base] = lead;
                for k in 0..=dm {
                    let p = lead.checked_mul(m.coeff(k)).ok_or(Error::Overflow)?;
                    r[base + k] = r[base + k].checked_sub(p).ok_or(Error::Overflow)?;
                }
            }
            i -= 1;
        }
        Ok((IntPoly::from_vec(q), IntPoly::from_vec(r)))
    }

    /// x^d - 1 as an integer polynomial (monic for d >= 1; for d = 0 this is
    /// the zero polynomial and is rejected by callers).
    fn xd_minus_1(d: u32) -> IntPoly {
        let mut c = vec![0i128; d as usize + 1];
        c[0] = -1;
        c[d as usize] = 1;
        IntPoly::from_vec(c)
    }
}

/// Polynomial with rational coefficients, little-endian, canonical.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RatPoly {
    coeffs: Vec<Rat>,
}

impl RatPoly {
    /// The zero polynomial.
    pub fn zero() -> RatPoly {
        RatPoly { coeffs: Vec::new() }
    }

    /// The polynomial 1.
    pub fn one() -> RatPoly {
        RatPoly {
            coeffs: vec![Rat::one()],
        }
    }

    /// Build from a coefficient vector, trimming trailing zeros.
    pub fn from_vec(coeffs: Vec<Rat>) -> RatPoly {
        let mut c = coeffs;
        while c.last().is_some_and(|r| r.is_zero()) {
            c.pop();
        }
        RatPoly { coeffs: c }
    }

    /// True for the zero polynomial.
    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    /// Degree, or `None` for the zero polynomial.
    pub fn deg(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    /// Checked addition.
    pub fn add(&self, other: &RatPoly) -> Result<RatPoly, Error> {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.coeff(i);
            let b = other.coeff(i);
            out.push(a.add(&b)?);
        }
        Ok(RatPoly::from_vec(out))
    }

    /// Coefficient of x^i (zero beyond the degree).
    pub fn coeff(&self, i: usize) -> Rat {
        self.coeffs.get(i).copied().unwrap_or_else(Rat::zero)
    }

    /// Checked subtraction.
    pub fn sub(&self, other: &RatPoly) -> Result<RatPoly, Error> {
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            out.push(self.coeff(i).sub(&other.coeff(i))?);
        }
        Ok(RatPoly::from_vec(out))
    }

    /// Checked schoolbook multiplication.
    pub fn mul(&self, other: &RatPoly) -> Result<RatPoly, Error> {
        if self.is_zero() || other.is_zero() {
            return Ok(RatPoly::zero());
        }
        let mut out = vec![Rat::zero(); self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                let p = a.mul(&b)?;
                out[i + j] = out[i + j].add(&p)?;
            }
        }
        Ok(RatPoly::from_vec(out))
    }

    /// Division with remainder over Q: self = q * other + r, deg r < deg other.
    /// `other` must be nonzero.
    pub fn div_qr(&self, other: &RatPoly) -> Result<(RatPoly, RatPoly), Error> {
        let dm = match other.deg() {
            Some(d) => d,
            None => return Err(Error::ZeroDivisor),
        };
        let lead_inv = other.coeff(dm);
        let ds = match self.deg() {
            Some(d) => d,
            None => return Ok((RatPoly::zero(), RatPoly::zero())),
        };
        let mut r: Vec<Rat> = self.coeffs.clone();
        let mut q = vec![Rat::zero(); ds.saturating_sub(dm) + 1];
        let mut i = ds as isize;
        while i >= dm as isize {
            let lead = r[i as usize];
            if !lead.is_zero() {
                let base = (i - dm as isize) as usize;
                let qc = lead.div(&lead_inv)?;
                q[base] = qc;
                for k in 0..=dm {
                    let p = qc.mul(&other.coeff(k))?;
                    r[base + k] = r[base + k].sub(&p)?;
                }
            }
            i -= 1;
        }
        Ok((RatPoly::from_vec(q), RatPoly::from_vec(r)))
    }

    /// Least common multiple of all coefficient denominators (checked).
    pub fn lcm_denoms(&self) -> Result<i128, Error> {
        let mut l: i128 = 1;
        for c in &self.coeffs {
            l = lcm_i128(l, c.den())?;
        }
        Ok(l)
    }

    /// Multiply every coefficient by the integer `c` (checked); exact when c
    /// is a common denominator multiple.
    pub fn scale(&self, c: i128) -> Result<RatPoly, Error> {
        let mut out = Vec::with_capacity(self.coeffs.len());
        for &a in &self.coeffs {
            out.push(a.mul(&Rat::from_i128(c))?);
        }
        Ok(RatPoly::from_vec(out))
    }

    /// Clear all coefficients to integers by `l`, a multiple of every
    /// denominator (exact integer arithmetic: each cleared coefficient is
    /// `num * (l / den)`, never an unreduced rational product — which would
    /// overflow i128 even when the reduced value fits).
    /// [`Error::Invariant`] if some denominator does not divide l.
    pub fn clear_to_int(&self, l: i128) -> Result<IntPoly, Error> {
        let mut out = Vec::with_capacity(self.coeffs.len());
        for c in &self.coeffs {
            if l % c.den() != 0 {
                return Err(Error::Invariant);
            }
            let k = l / c.den();
            out.push(c.num().checked_mul(k).ok_or(Error::Overflow)?);
        }
        Ok(IntPoly::from_vec(out))
    }

    /// Reinterpret as an integer polynomial; every coefficient must already
    /// be an integer, else [`Error::Invariant`].
    pub fn to_int_poly(&self) -> Result<IntPoly, Error> {
        let mut out = Vec::with_capacity(self.coeffs.len());
        for c in &self.coeffs {
            if c.den() != 1 {
                return Err(Error::Invariant);
            }
            out.push(c.num());
        }
        Ok(IntPoly::from_vec(out))
    }
}

pub(crate) fn lcm_i128(a: i128, b: i128) -> Result<i128, Error> {
    if a == 0 || b == 0 {
        return Ok(0);
    }
    let g = gcd_u128(a.unsigned_abs(), b.unsigned_abs());
    let prod = a
        .checked_mul(b)
        .ok_or(Error::Overflow)?
        .unsigned_abs()
        .checked_div(g)
        .ok_or(Error::Overflow)?;
    if prod > i128::MAX as u128 {
        return Err(Error::Overflow);
    }
    Ok(prod as i128)
}

pub(crate) fn gcd_u128(a: u128, b: u128) -> u128 {
    let mut x = a;
    let mut y = b;
    while y != 0 {
        let r = x % y;
        x = y;
        y = r;
    }
    x
}

/// Extended gcd over Q[x]: returns (g, s, t) with s*a + t*b = g, where g is
/// the gcd up to a nonzero rational scalar. If b is zero the result is
/// (a, 1, 0).
pub fn extgcd_rat(a: &RatPoly, b: &RatPoly) -> Result<(RatPoly, RatPoly, RatPoly), Error> {
    let mut old_r = a.clone();
    let mut r = b.clone();
    let mut old_s = RatPoly::one();
    let mut s = RatPoly::zero();
    let mut old_t = RatPoly::zero();
    let mut t = RatPoly::one();
    while !r.is_zero() {
        let (q, rem) = old_r.div_qr(&r)?;
        old_r = r;
        r = rem;
        // s_new = s0 - q * s1 (with s0, s1 the PRE-update values)
        let qs = q.mul(&s)?;
        let s_new = old_s.sub(&qs)?;
        old_s = s;
        s = s_new;
        let qt = q.mul(&t)?;
        let t_new = old_t.sub(&qt)?;
        old_t = t;
        t = t_new;
    }
    Ok((old_r, old_s, old_t))
}

/// Trial-division factorization of n into (prime, exponent) pairs.
fn factorize(n: u32) -> Result<Vec<(u32, u32)>, Error> {
    if n < 1 {
        return Err(Error::InvalidN);
    }
    let mut out = Vec::new();
    let mut m = n;
    let mut p: u32 = 2;
    while (p as u64) * (p as u64) <= m as u64 {
        if m % p == 0 {
            let mut e = 0u32;
            while m % p == 0 {
                m /= p;
                e += 1;
            }
            out.push((p, e));
        }
        p += 1;
    }
    if m > 1 {
        out.push((m, 1));
    }
    Ok(out)
}

/// Möbius function mu(n), computed from the factorization.
fn mobius(n: u32) -> Result<i32, Error> {
    let fac = factorize(n)?;
    if fac.iter().any(|&(_, e)| e >= 2) {
        return Ok(0);
    }
    Ok(if fac.len() % 2 == 0 { 1 } else { -1 })
}

/// Euler phi(n) from the factorization: prod over (p, e) of p^(e-1) (p - 1).
/// phi(n) <= n always, so the checked products cannot overflow in practice;
/// they are checked anyway (no-panic policy).
fn phi_of(fac: &[(u32, u32)]) -> Result<u32, Error> {
    let mut r = 1u32;
    for &(p, e) in fac {
        let term = p
            .checked_pow(e - 1)
            .ok_or(Error::Overflow)?
            .checked_mul(p - 1)
            .ok_or(Error::Overflow)?;
        r = r.checked_mul(term).ok_or(Error::Overflow)?;
    }
    Ok(r)
}

/// The n-th cyclotomic polynomial Phi_n via Möbius inversion over the integer
/// polynomials:
///
/// `Phi_n(x) = prod_{d | n} (x^d - 1)^{mu(n/d)}`
///
/// Computation groups the Möbius factors by sign: A is the product of
/// (x^d - 1) over divisors with mu(n/d) = +1, B the product over those with
/// mu(n/d) = -1 (both pure multiplications, always exact over Z). Then
/// Phi_n = A / B by a single exact division: B divides A in Z[x] because
/// A = Phi_n * B identically, and B is monic (a product of monic factors),
/// so the division stays in Z[x]. Sequential per-divisor division would NOT
/// be exact at intermediate steps (e.g. n = 6), which is why the product is
/// grouped. The result is checked to have degree phi(n).
pub fn cyclotomic_poly(n: u32) -> Result<IntPoly, Error> {
    if n < 1 {
        return Err(Error::InvalidN);
    }
    let fac = factorize(n)?;
    // all divisors of n, ascending
    let mut divs: Vec<u32> = vec![1];
    for &(p, e) in &fac {
        let mut next = Vec::with_capacity(divs.len() * (e as usize + 1));
        let mut pk = 1u32;
        for i in 0..=e {
            if i > 0 {
                pk = pk.checked_mul(p).ok_or(Error::Overflow)?;
            }
            for &d in &divs {
                next.push(d.checked_mul(pk).ok_or(Error::Overflow)?);
            }
        }
        divs = next;
    }
    divs.sort_unstable();

    let mut a_prod = IntPoly::one();
    let mut b_prod = IntPoly::one();
    for &d in &divs {
        let mu = mobius(n / d)?;
        if mu == 0 {
            continue;
        }
        let xd1 = IntPoly::xd_minus_1(d);
        if mu == 1 {
            a_prod = a_prod.mul(&xd1)?;
        } else {
            b_prod = b_prod.mul(&xd1)?;
        }
    }
    let (phi_poly, rem) = a_prod.div_qr_monic(&b_prod)?;
    if !rem.is_zero() {
        // Mathematically impossible: B divides A in Z[x].
        return Err(Error::Invariant);
    }
    let expect = phi_of(&fac)? as usize;
    if phi_poly.deg() != Some(expect) {
        return Err(Error::Invariant);
    }
    Ok(phi_poly)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_cyclotomics() {
        // Phi_1 = x - 1, Phi_2 = x + 1, Phi_3 = x^2 + x + 1,
        // Phi_4 = x^2 + 1, Phi_6 = x^2 - x + 1
        let p1 = cyclotomic_poly(1).unwrap();
        assert_eq!(p1.coeffs(), &[-1, 1]);
        let p2 = cyclotomic_poly(2).unwrap();
        assert_eq!(p2.coeffs(), &[1, 1]);
        let p3 = cyclotomic_poly(3).unwrap();
        assert_eq!(p3.coeffs(), &[1, 1, 1]);
        let p4 = cyclotomic_poly(4).unwrap();
        assert_eq!(p4.coeffs(), &[1, 0, 1]);
        let p6 = cyclotomic_poly(6).unwrap();
        assert_eq!(p6.coeffs(), &[1, -1, 1]);
        // Phi_21 (the Hadwiger-Nelson G418 field):
        // x^12 - x^11 + x^9 - x^8 + x^6 - x^4 + x^3 - x + 1
        let p21 = cyclotomic_poly(21).unwrap();
        // little-endian: coeffs[k] is x^k
        let expect = [1i128, -1, 0, 1, -1, 0, 1, 0, -1, 1, 0, -1, 1];
        assert_eq!(p21.coeffs().len(), 13);
        for (k, &e) in expect.iter().enumerate() {
            assert_eq!(p21.coeff(k), e, "coeff of x^{k}");
        }
        assert!(cyclotomic_poly(0).is_err());
    }

    #[test]
    fn div_qr_monic_exact() {
        // (x^3 - 1) / (x - 1) = x^2 + x + 1 exactly
        let a = IntPoly::from_vec(vec![-1, 0, 0, 1]);
        let m = IntPoly::from_vec(vec![-1, 1]);
        let (q, r) = a.div_qr_monic(&m).unwrap();
        assert_eq!(q.coeffs(), &[1, 1, 1]);
        assert!(r.is_zero());
    }

    #[test]
    fn extgcd_bezout() {
        // gcd-style check on rationals: (2x+2, x^2+1) -> g constant-ish
        let a = RatPoly::from_vec(vec![Rat::new(2, 1).unwrap(), Rat::new(2, 1).unwrap()]);
        let b = RatPoly::from_vec(vec![
            Rat::new(1, 1).unwrap(),
            Rat::new(0, 1).unwrap(),
            Rat::new(1, 1).unwrap(),
        ]);
        let (g, s, t) = extgcd_rat(&a, &b).unwrap();
        // s*a + t*b == g
        let lhs = s.mul(&a).unwrap().add(&t.mul(&b).unwrap()).unwrap();
        assert_eq!(lhs, g);
    }
}
