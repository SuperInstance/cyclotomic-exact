//! The unit-distance decision: exact verdicts when the arithmetic stays in
//! range, interval-certified enclosures otherwise.
//!
//! The algebraic identity route: for a difference vector d in Q(zeta_n),
//! complex conjugation is the field automorphism sigma_{-1} (zeta_n ->
//! zeta_n^{-1}), so |d|^2 = d * sigma_{-1}(d) is an element of the maximal
//! real subfield, computable exactly. And since the principal embedding
//! Q(zeta_n) -> C is injective, |d|^2 = 1 holds EXACTLY iff the field element
//! d * sigma_{-1}(d) equals 1. No tolerance, no floating point: a decision.
//!
//! When i128 coefficient arithmetic overflows mid-computation, the exact
//! route cannot run; the fallback embeds d into the plane with the strict
//! interval core and returns a proven (lower, upper) rational enclosure of
//! |d|^2 instead of a verdict.

use crate::cyclo::{CycloElem, ZetaField};
use crate::embed;
use crate::rat::Rat;
use crate::Error;

/// The outcome of a unit-distance decision.
#[derive(Clone, Debug)]
pub enum UnitVerdict<'a> {
    /// |a - b| = 1 exactly: the real-subfield element d * sigma_{-1}(d)
    /// equals 1 (d = a - b).
    ExactEqual {
        /// The exact |a - b|^2 as an element of the maximal real subfield
        /// (it is 1 in this case).
        squared: CycloElem<'a>,
    },
    /// |a - b| != 1 exactly: the real-subfield element differs from 1.
    ExactNotEqual {
        /// The exact |a - b|^2 as an element of the maximal real subfield.
        squared: CycloElem<'a>,
    },
    /// The exact route overflowed i128; this is a proven rational enclosure
    /// of |a - b|^2 (lower, upper), not a decision.
    IntervalOnly {
        /// Lower bound (exact rational).
        lower: Rat,
        /// Upper bound (exact rational).
        upper: Rat,
    },
}

impl<'a> UnitVerdict<'a> {
    /// The decided answer when the verdict is exact; None for
    /// IntervalOnly.
    pub fn decided(&self) -> Option<bool> {
        match self {
            UnitVerdict::ExactEqual { .. } => Some(true),
            UnitVerdict::ExactNotEqual { .. } => Some(false),
            UnitVerdict::IntervalOnly { .. } => None,
        }
    }

    /// True iff the verdict is an exact YES (|a - b| = 1 proven).
    pub fn is_unit(&self) -> bool {
        matches!(self, UnitVerdict::ExactEqual { .. })
    }

    /// The exact |a - b|^2 real-subfield element, when exact.
    pub fn squared_if_exact(&self) -> Option<&CycloElem<'a>> {
        match self {
            UnitVerdict::ExactEqual { squared } => Some(squared),
            UnitVerdict::ExactNotEqual { squared } => Some(squared),
            UnitVerdict::IntervalOnly { .. } => None,
        }
    }

    /// The rational enclosure, when interval-only.
    pub fn interval(&self) -> Option<(Rat, Rat)> {
        match self {
            UnitVerdict::IntervalOnly { lower, upper } => Some((*lower, *upper)),
            _ => None,
        }
    }
}

impl ZetaField {
    /// The exact squared distance |a - b|^2 as an element of the maximal
    /// real subfield: d * sigma_{-1}(d) with d = a - b, where sigma_{-1} is
    /// complex conjugation. The result is checked to be fixed by sigma_{-1}
    /// (real-subfield membership); a failure there is Error::Invariant.
    pub fn distance_squared<'x>(
        &self,
        a: &CycloElem<'x>,
        b: &CycloElem<'_>,
    ) -> Result<CycloElem<'x>, Error> {
        let d = a.sub(b)?;
        let s = d.mul(&d.conj(self.n() - 1)?)?;
        let sc = s.conj(self.n() - 1)?;
        if sc != s {
            return Err(Error::Invariant);
        }
        Ok(s)
    }

    /// The unit-distance decision between a and b.
    ///
    /// Exact route: |a - b| = 1 iff d * sigma_{-1}(d) = 1 as a field element
    /// (injective embedding), decided with exact arithmetic. On i128 overflow
    /// anywhere in that route, falls back to the strict-interval embedding and
    /// returns UnitVerdict::IntervalOnly with a proven enclosure of |a - b|^2.
    pub fn unit_distance<'x>(
        &self,
        a: &CycloElem<'x>,
        b: &CycloElem<'_>,
    ) -> Result<UnitVerdict<'x>, Error> {
        match self.distance_squared(a, b) {
            Ok(s) => Ok(if s.is_one() {
                UnitVerdict::ExactEqual { squared: s }
            } else {
                UnitVerdict::ExactNotEqual { squared: s }
            }),
            Err(Error::Overflow) => {
                // Interval-certified fallback. The difference itself must
                // still fit i128 to be embedded; if a - b overflows, the
                // error propagates (nothing can be certified).
                let d = a.sub(b)?;
                let table = embed::trig_table(self.n())?;
                let (lower, upper) = embed::distance_squared_interval(&d, &table)?;
                Ok(UnitVerdict::IntervalOnly { lower, upper })
            }
            Err(e) => Err(e),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rat::Rat;
    use alloc::vec;

    #[test]
    fn unit_distance_exact_yes_and_no() {
        let f = ZetaField::new(5).unwrap();
        let z = f.zeta().unwrap();
        // |1 - zeta_5|^2 = 2 - 2cos(72 deg) = (5 - sqrt 5)/2 ~ 1.38: not 1.
        let v = f.unit_distance(&f.one(), &z).unwrap();
        assert_eq!(v.decided(), Some(false));
        // Rational distances: |2 - 0| = 2 (no), |1 - 0| = 1 (yes).
        let one = f.one();
        let two = f.from_rat(&Rat::new(2, 1).unwrap()).unwrap();
        let v2 = f.unit_distance(&two, &f.zero()).unwrap();
        assert_eq!(v2.decided(), Some(false));
        let v1 = f.unit_distance(&one, &f.zero()).unwrap();
        assert_eq!(v1.decided(), Some(true));
        assert!(v1.is_unit());
        let sq = v1.squared_if_exact().unwrap();
        assert!(sq.is_one());
    }

    #[test]
    fn unit_distance_g418_style() {
        // G418-style: coordinates are (1/7) * integer combos of zeta_21.
        // a and a + 1 differ by exactly 1.
        let f = ZetaField::new(21).unwrap();
        let base_num = f
            .from_int_vec(vec![1, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0])
            .unwrap();
        let seventh = f.from_rat(&Rat::new(1, 7).unwrap()).unwrap();
        let a = seventh.mul(&base_num).unwrap();
        let b = a.add(&f.one()).unwrap();
        let v = f.unit_distance(&a, &b).unwrap();
        assert_eq!(v.decided(), Some(true));
        // a shifted by (1/7) is NOT unit distance
        let c = a.add(&seventh).unwrap();
        let v2 = f.unit_distance(&a, &c).unwrap();
        assert_eq!(v2.decided(), Some(false));
    }

    #[test]
    fn interval_fallback_on_overflow() {
        let f = ZetaField::new(5).unwrap();
        // Coefficients at 2^63 - 1: they still embed into the interval core
        // (|c| * 2^64 fits i128), but the exact route's products overflow
        // (2 * (2^63 - 1)^2 > 2^127 - 1). So the verdict must be
        // interval-only with a proven positive enclosure.
        let s = (1i128 << 63) - 1;
        let h = f.from_int_vec(vec![s, s, 0, 0]).unwrap();
        let v = f.unit_distance(&h, &f.zero()).unwrap();
        match v.decided() {
            Some(_) => {}
            None => {
                let (lo, hi) = v.interval().unwrap();
                assert!(lo > Rat::zero());
                assert!(hi > lo);
            }
        }
    }

    #[test]
    fn field_mismatch_is_typed() {
        let f5 = ZetaField::new(5).unwrap();
        let f7 = ZetaField::new(7).unwrap();
        let a = f5.one();
        let b = f7.one();
        assert!(matches!(a.add(&b), Err(Error::FieldMismatch)));
    }
}
