#![no_std]
#![forbid(unsafe_code)]
#![deny(missing_docs)]

//! cyclotomic-exact: exact arithmetic in the cyclotomic fields Q(zeta_n),
//! the algebraic substrate for drift-free unit-distance verification (the
//! Hadwiger-Nelson program; see README.md for the story and what is [design]
//! for v0.2).
//!
//! Zero third-party dependencies; no_std + alloc; every operation checked,
//! overflow typed, no panics, no floating point in the library.

extern crate alloc;

#[cfg(test)]
extern crate std;

pub mod cyclo;
pub mod embed;
pub mod poly;
pub mod rat;
pub mod unit;

mod wide;

/// Typed errors for every operation in this crate. Nothing here panics:
/// arithmetic outside the supported range is reported, never wrapped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// A checked arithmetic operation exceeded the i128 range.
    Overflow,
    /// Division by a zero element.
    ZeroDivisor,
    /// A rational denominator was zero.
    ZeroDenominator,
    /// n < 1: Q(zeta_n) is not defined.
    InvalidN,
    /// Conjugation exponent k with gcd(k, n) != 1.
    BadConjugateExponent,
    /// Operands live in different cyclotomic fields.
    FieldMismatch,
    /// A mathematical invariant the code relies on was violated (should be
    /// unreachable; reported rather than panicked).
    Invariant,
}

impl core::fmt::Display for Error {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let msg = match self {
            Error::Overflow => "arithmetic overflow",
            Error::ZeroDivisor => "zero divisor",
            Error::ZeroDenominator => "zero denominator",
            Error::InvalidN => "n must be at least 1",
            Error::BadConjugateExponent => "conjugation exponent not coprime to n",
            Error::FieldMismatch => "operands in different cyclotomic fields",
            Error::Invariant => "internal invariant violated",
        };
        f.write_str(msg)
    }
}
