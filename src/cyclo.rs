//! The cyclotomic field Q(zeta_n) as exact elements: integer coefficient
//! vectors modulo Phi_n with a positive integer denominator.
//!
//! An element is a pair (num, den) with `num` an integer coefficient vector of
//! length `deg Phi_n` reduced modulo Phi_n, and `den` a positive integer.
//! Its value is `num(zeta_n) / den` in the field Q(zeta_n) under the
//! principal embedding zeta_n -> e^{2 pi i / n}.
//!
//! Canonical form: gcd(all num coefficients, den) = 1, so structural equality
//! is mathematical equality. The integer-coefficient sub-vectors (den = 1)
//! are exactly the ring Z[zeta_n]; division produces general field elements
//! via extended gcd modulo Phi_n over Q (see [`CycloElem::div`]).
//!
//! Overflow policy (house style, as in camel-exact): every arithmetic
//! operation is checked; overflow is reported as [`crate::Error::Overflow`],
//! never wrapping, saturating, or panicking.

use alloc::{vec, vec::Vec};

use crate::poly::{cyclotomic_poly, extgcd_rat, gcd_u128, lcm_i128, IntPoly, RatPoly};
use crate::rat::Rat;
use crate::Error;

/// The field Q(zeta_n) with its cached Phi_n and unit group.
#[derive(Clone, Debug)]
pub struct ZetaField {
    n: u32,
    m: usize,
    phi_poly: IntPoly,
    units: Vec<u32>,
}

impl ZetaField {
    /// Build the field for n >= 1: Phi_n by Möbius inversion, cached.
    pub fn new(n: u32) -> Result<ZetaField, Error> {
        if n < 1 {
            return Err(Error::InvalidN);
        }
        let phi_poly = cyclotomic_poly(n)?;
        if phi_poly.coeff(phi_poly.coeffs().len() - 1) != 1 {
            return Err(Error::Invariant);
        }
        // m = deg Phi_n = phi(n): the coefficient-vector length of elements
        // (basis 1, zeta, ..., zeta^{m-1}).
        let m = phi_poly.coeffs().len() - 1;
        let mut units = Vec::new();
        for k in 0..n {
            if gcd_u32(k, n) == 1 {
                units.push(k);
            }
        }
        Ok(ZetaField {
            n,
            m,
            phi_poly,
            units,
        })
    }

    /// The modulus n.
    pub fn n(&self) -> u32 {
        self.n
    }

    /// Degree of the extension: phi(n) = deg Phi_n = length of coefficient
    /// vectors.
    pub fn degree(&self) -> usize {
        self.m
    }

    /// The n-th cyclotomic polynomial Phi_n (monic).
    pub fn phi(&self) -> &IntPoly {
        &self.phi_poly
    }

    /// Residues k mod n coprime to n (the Galois group, as exponents).
    pub fn units(&self) -> &[u32] {
        &self.units
    }

    /// The zero element.
    pub fn zero(&self) -> CycloElem<'_> {
        CycloElem {
            f: self,
            num: vec![0; self.m],
            den: 1,
        }
    }

    /// The multiplicative identity 1.
    pub fn one(&self) -> CycloElem<'_> {
        let mut num = vec![0i128; self.m];
        num[0] = 1;
        CycloElem {
            f: self,
            num,
            den: 1,
        }
    }

    /// zeta_n itself.
    pub fn zeta(&self) -> Result<CycloElem<'_>, Error> {
        let len = (self.n as usize).max(self.m) + 1;
        let mut raw = vec![0i128; len];
        if raw.len() > 1 {
            raw[1] = 1;
        }
        self.from_int_vec(raw)
    }

    /// An element from an integer coefficient vector (reduced mod Phi_n).
    pub fn from_int_vec(&self, coeffs: Vec<i128>) -> Result<CycloElem<'_>, Error> {
        let (num, den) = self.normalize(&coeffs, 1)?;
        Ok(CycloElem { f: self, num, den })
    }

    /// A rational number as a field element.
    pub fn from_rat(&self, r: &Rat) -> Result<CycloElem<'_>, Error> {
        let mut raw = vec![0i128; self.m];
        raw[0] = r.num();
        let (num, den) = self.normalize(&raw, r.den())?;
        Ok(CycloElem { f: self, num, den })
    }

    /// Reduce a raw integer vector mod Phi_n, fix signs, and gcd-reduce with
    /// the denominator to the canonical form. den must be nonzero.
    fn normalize(&self, raw: &[i128], den: i128) -> Result<(Vec<i128>, i128), Error> {
        if den == 0 {
            return Err(Error::ZeroDenominator);
        }
        let p = IntPoly::from_vec(raw.to_vec());
        let (_, r) = p.div_qr_monic(&self.phi_poly)?;
        let mut num = vec![0i128; self.m];
        for (i, &c) in r.coeffs().iter().enumerate() {
            num[i] = c;
        }
        let mut den = den;
        if den < 0 {
            for c in num.iter_mut() {
                *c = c.checked_neg().ok_or(Error::Overflow)?;
            }
            den = den.checked_neg().ok_or(Error::Overflow)?;
        }
        let mut g: u128 = den.unsigned_abs();
        for &c in num.iter() {
            g = gcd_u128(g, c.unsigned_abs());
            if g == 1 {
                break;
            }
        }
        if g > 1 {
            let g_i = g as i128;
            for c in num.iter_mut() {
                *c = checked_div_exact(*c, g_i)?;
            }
            den = checked_div_exact(den, g_i)?;
        }
        Ok((num, den))
    }

    fn check_same(&self, other: &CycloElem<'_>) -> Result<(), Error> {
        if self.n != other.f.n {
            return Err(Error::FieldMismatch);
        }
        Ok(())
    }
}

fn gcd_u32(a: u32, b: u32) -> u32 {
    let mut x = a;
    let mut y = b;
    while y != 0 {
        let r = x % y;
        x = y;
        y = r;
    }
    x
}

/// Exact division guarded for the canonical-form reductions (g divides both).
fn checked_div_exact(a: i128, g: i128) -> Result<i128, Error> {
    if g == 0 {
        return Err(Error::ZeroDivisor);
    }
    if a == i128::MIN && g == -1 {
        return Err(Error::Overflow);
    }
    Ok(a / g)
}

/// Checked i128 power.
fn pow_i128(base: i128, exp: usize) -> Result<i128, Error> {
    let mut acc = 1i128;
    for _ in 0..exp {
        acc = acc.checked_mul(base).ok_or(Error::Overflow)?;
    }
    Ok(acc)
}

/// An exact element of Q(zeta_n): integer coefficient vector `num` modulo
/// Phi_n, over a positive integer denominator `den`, in canonical form.
///
/// Value: (sum_i num[i] * zeta_n^i) / den.
#[derive(Clone, Debug)]
pub struct CycloElem<'a> {
    f: &'a ZetaField,
    num: Vec<i128>,
    den: i128,
}

impl<'a> CycloElem<'a> {
    /// The underlying field.
    pub fn field(&self) -> &'a ZetaField {
        self.f
    }

    /// Coefficient vector (length deg Phi_n, reduced mod Phi_n).
    pub fn coeffs(&self) -> &[i128] {
        &self.num
    }

    /// Positive integer denominator.
    pub fn den(&self) -> i128 {
        self.den
    }

    /// True iff this is the zero element.
    pub fn is_zero(&self) -> bool {
        self.num.iter().all(|&c| c == 0)
    }

    /// True iff this is the element 1.
    pub fn is_one(&self) -> bool {
        self.den == 1 && self.num[0] == 1 && self.num[1..].iter().all(|&c| c == 0)
    }

    /// The rational value, when this element lies in Q (all non-constant
    /// coefficients vanish). `Ok(None)` when it does not.
    pub fn to_rat(&self) -> Result<Option<Rat>, Error> {
        if self.num[1..].iter().all(|&c| c == 0) {
            Ok(Some(Rat::new(self.num[0], self.den)?))
        } else {
            Ok(None)
        }
    }

    /// Scale the numerator by an integer (checked); denominator unchanged.
    fn scale_num(&self, c: i128) -> Result<Vec<i128>, Error> {
        let mut out = Vec::with_capacity(self.num.len());
        for &a in &self.num {
            out.push(a.checked_mul(c).ok_or(Error::Overflow)?);
        }
        Ok(out)
    }

    /// Checked addition.
    pub fn add(&self, other: &CycloElem<'_>) -> Result<CycloElem<'a>, Error> {
        self.f.check_same(other)?;
        let a = self.scale_num(other.den)?;
        let b = other.scale_num(self.den)?;
        let mut num = Vec::with_capacity(self.num.len());
        for i in 0..self.num.len() {
            num.push(a[i].checked_add(b[i]).ok_or(Error::Overflow)?);
        }
        let den = self.den.checked_mul(other.den).ok_or(Error::Overflow)?;
        let (num, den) = self.f.normalize(&num, den)?;
        Ok(CycloElem {
            f: self.f,
            num,
            den,
        })
    }

    /// Checked subtraction.
    pub fn sub(&self, other: &CycloElem<'_>) -> Result<CycloElem<'a>, Error> {
        self.f.check_same(other)?;
        let a = self.scale_num(other.den)?;
        let b = other.scale_num(self.den)?;
        let mut num = Vec::with_capacity(self.num.len());
        for i in 0..self.num.len() {
            num.push(a[i].checked_sub(b[i]).ok_or(Error::Overflow)?);
        }
        let den = self.den.checked_mul(other.den).ok_or(Error::Overflow)?;
        let (num, den) = self.f.normalize(&num, den)?;
        Ok(CycloElem {
            f: self.f,
            num,
            den,
        })
    }

    /// Checked multiplication (polynomial product reduced mod Phi_n).
    pub fn mul(&self, other: &CycloElem<'_>) -> Result<CycloElem<'a>, Error> {
        self.f.check_same(other)?;
        let pa = IntPoly::from_vec(self.num.clone());
        let pb = IntPoly::from_vec(other.num.clone());
        let prod = pa.mul(&pb)?;
        let den = self.den.checked_mul(other.den).ok_or(Error::Overflow)?;
        let (num, den) = self.f.normalize(prod.coeffs(), den)?;
        Ok(CycloElem {
            f: self.f,
            num,
            den,
        })
    }

    /// Checked negation.
    pub fn neg(&self) -> Result<CycloElem<'a>, Error> {
        let num = self.scale_num(-1)?;
        Ok(CycloElem {
            f: self.f,
            num,
            den: self.den,
        })
    }
}

impl<'a> PartialEq for CycloElem<'a> {
    fn eq(&self, other: &Self) -> bool {
        self.f.n == other.f.n && self.num == other.num && self.den == other.den
    }
}

impl<'a> Eq for CycloElem<'a> {}

impl<'a> CycloElem<'a> {
    /// Conjugation automorphism sigma_k: zeta_n -> zeta_n^k, defined when
    /// gcd(k, n) = 1 (else [`Error::BadConjugateExponent`]).
    ///
    /// Memory: O(n) per call (v0.1 keeps the obvious exponent-accumulation
    /// route; a v0.2 could precompute the zeta^j table per field).
    pub fn conj(&self, k: u32) -> Result<CycloElem<'a>, Error> {
        let kr = k % self.f.n;
        if gcd_u32(kr, self.f.n) != 1 {
            return Err(Error::BadConjugateExponent);
        }
        let mut acc = vec![0i128; self.f.n as usize];
        for (i, &c) in self.num.iter().enumerate() {
            if c == 0 {
                continue;
            }
            let idx = ((i as u64) * (kr as u64) % (self.f.n as u64)) as usize;
            acc[idx] = acc[idx].checked_add(c).ok_or(Error::Overflow)?;
        }
        let (num, den) = self.f.normalize(&acc, self.den)?;
        Ok(CycloElem {
            f: self.f,
            num,
            den,
        })
    }

    /// Field division a / b via extended gcd modulo Phi_n over Q.
    ///
    /// Route: extgcd(b, Phi_n) = (c, s, t) over Q[x] with c a nonzero
    /// constant rational; clear denominators to get an integer Bezout
    /// s*b + t*Phi = c_val; then inv(b) = s / c_val and
    /// a / b = (u1 * D2 * s) / (D1 * c_val), reduced canonically.
    pub fn div(&self, other: &CycloElem<'_>) -> Result<CycloElem<'a>, Error> {
        self.f.check_same(other)?;
        if other.is_zero() {
            return Err(Error::ZeroDivisor);
        }
        // Fast path: rational divisor q — a / q = (u * q.den) / (D1 * q.num),
        // pure scalar arithmetic, no Bezout blowup. This is the Hadwiger-
        // Nelson G418 case: coordinates live over sevenths.
        if let Some(q) = other.to_rat()? {
            if q.is_zero() {
                return Err(Error::ZeroDivisor);
            }
            let mut num = Vec::with_capacity(self.num.len());
            for &c in &self.num {
                num.push(c.checked_mul(q.den()).ok_or(Error::Overflow)?);
            }
            let den = self.den.checked_mul(q.num()).ok_or(Error::Overflow)?;
            let (num, den) = self.f.normalize(&num, den)?;
            return Ok(CycloElem {
                f: self.f,
                num,
                den,
            });
        }
        let b_poly = RatPoly::from_vec(other.num.iter().map(|&c| Rat::from_i128(c)).collect());
        let phi_poly = RatPoly::from_vec(
            self.f
                .phi()
                .coeffs()
                .iter()
                .map(|&c| Rat::from_i128(c))
                .collect(),
        );
        let (g, s, _t) = extgcd_rat(&b_poly, &phi_poly)?;
        if g.deg() != Some(0) {
            // b and Phi_n coprime (Phi_n irreducible, b nonzero mod Phi_n),
            // so the gcd must be a nonzero constant.
            return Err(Error::Invariant);
        }
        let c = g.coeff(0);
        if c.is_zero() {
            return Err(Error::Invariant);
        }
        // Clear denominators exactly: l is a multiple of every denominator of
        // s and of c. Cleared values are integer products num * (l / den),
        // never unreduced rational products (which overflow i128 even when
        // the reduced value fits).
        let l = lcm_i128(s.lcm_denoms()?, c.den())?;
        let s_int = s.clear_to_int(l)?;
        if l % c.den() != 0 {
            return Err(Error::Invariant);
        }
        let c_val = c.num().checked_mul(l / c.den()).ok_or(Error::Overflow)?;
        let u1_scaled = self.scale_num(other.den)?;
        let pu = IntPoly::from_vec(u1_scaled);
        let num_raw = pu.mul(&s_int)?;
        let den_raw = self.den.checked_mul(c_val).ok_or(Error::Overflow)?;
        let (num, den) = self.f.normalize(num_raw.coeffs(), den_raw)?;
        Ok(CycloElem {
            f: self.f,
            num,
            den,
        })
    }

    /// The field norm N(z) = product of sigma_k(z) over all k coprime to n,
    /// which lands in Q. Computed naively as the product of phi(n)
    /// conjugates: O(phi(n) * (m^2 + n*m)) coefficient work — fine for the
    /// modest n of v0.1 (the G418 field Q(zeta_21) has phi = 12); a
    /// resultant/determinant route is a v0.2 concern.
    ///
    /// For a = u/D with D a positive integer: N(a) = N(u) / D^m.
    pub fn norm(&self) -> Result<Rat, Error> {
        let u = CycloElem {
            f: self.f,
            num: self.num.clone(),
            den: 1,
        };
        let mut prod = self.f.one();
        for &k in self.f.units() {
            let ck = u.conj(k)?;
            prod = prod.mul(&ck)?;
        }
        let nu = prod.to_rat()?.ok_or(Error::Invariant)?;
        let dm = pow_i128(self.den, self.f.m)?;
        nu.div(&Rat::from_i128(dm))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn field_21_basics() {
        let f = ZetaField::new(21).unwrap();
        assert_eq!(f.degree(), 12);
        let z = f.zeta().unwrap();
        // N(zeta_21) = product of primitive 21st roots = 1 (Phi_21(0) = 1,
        // phi even)
        assert_eq!(z.norm().unwrap(), Rat::one());
        // N(1 - zeta_21) = Phi_21(1) = 1 (21 not a prime power)
        let one = f.one();
        let omz = one.sub(&z).unwrap();
        assert_eq!(omz.norm().unwrap(), Rat::one());
    }

    #[test]
    fn field_5_norms() {
        let f = ZetaField::new(5).unwrap();
        let z = f.zeta().unwrap();
        assert_eq!(z.norm().unwrap(), Rat::one());
        // N(1 - zeta_5) = Phi_5(1) = 5
        let omz = f.one().sub(&z).unwrap();
        assert_eq!(omz.norm().unwrap(), Rat::new(5, 1).unwrap());
    }

    #[test]
    fn div_round_trip_and_rationals() {
        let f = ZetaField::new(21).unwrap();
        let z = f.zeta().unwrap();
        let seventh = f.from_rat(&Rat::new(1, 7).unwrap()).unwrap();
        assert_eq!(seventh.den(), 7);
        // z / seventh * seventh == z
        let q = z.div(&seventh).unwrap();
        assert_eq!(q.mul(&seventh).unwrap(), z);
        // 1 / z = zeta^{-1} = conj(20)
        let inv_z = f.one().div(&z).unwrap();
        assert_eq!(inv_z, z.conj(20).unwrap());
        // division by zero is typed
        assert!(f.one().div(&f.zero()).is_err());
        // (1/7) * 7 == 1
        let seven = f.from_rat(&Rat::new(7, 1).unwrap()).unwrap();
        assert_eq!(seventh.mul(&seven).unwrap(), f.one());
    }

    #[test]
    fn conj_validates_exponent() {
        let f = ZetaField::new(21).unwrap();
        let z = f.zeta().unwrap();
        // gcd(3, 21) = 3: not a Galois exponent
        assert!(z.conj(3).is_err());
        // sigma_2(zeta) = zeta^2
        assert_eq!(
            z.conj(2).unwrap(),
            f.zeta().unwrap().mul(&f.zeta().unwrap()).unwrap()
        );
    }

    #[test]
    fn overflow_is_typed_not_panic() {
        let f = ZetaField::new(5).unwrap();
        let big = f.from_int_vec(vec![i128::MAX, 0, 0, 0]).unwrap();
        // multiplying by 2 overflows the coefficient range
        let two = f.from_rat(&Rat::new(2, 1).unwrap()).unwrap();
        assert!(big.mul(&two).is_err());
        // adding big to itself overflows too
        assert!(big.add(&big).is_err());
        // but negation is fine (i128::MIN never stored: canonical form)
        assert!(big.neg().is_ok());
    }
}
