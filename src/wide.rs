//! Minimal 256-bit helpers over i128/u128 (no external crates, no unsafe).
//! Used for exact cross multiplication in rational comparison and for
//! directed-rounding interval arithmetic.

/// Unsigned 128x128 -> 256 schoolbook multiplication, returns (hi, lo).
///
/// Accumulation is done with explicit 128-bit carry propagation so that no
/// intermediate sum can exceed 2^128: the true product is < 2^256 for any
/// u128 inputs, and every partial sum below is bounded accordingly.
pub(crate) fn mul_u128_wide(a: u128, b: u128) -> (u128, u128) {
    let (ah, al) = ((a >> 64) as u64, a as u64);
    let (bh, bl) = ((b >> 64) as u64, b as u64);
    let ll = (al as u128) * (bl as u128);
    let lh = (al as u128) * (bh as u128);
    let hl = (ah as u128) * (bl as u128);
    let hh = (ah as u128) * (bh as u128);
    let mut lo = ll;
    let mut hi = 0u128;
    // add lh * 2^64
    {
        let low_part = ((lh as u64) as u128) << 64;
        let new_lo = lo.wrapping_add(low_part);
        let carry = if new_lo < lo { 1u128 } else { 0u128 };
        lo = new_lo;
        hi = hi.wrapping_add(lh >> 64).wrapping_add(carry);
    }
    // add hl * 2^64
    {
        let low_part = ((hl as u64) as u128) << 64;
        let new_lo = lo.wrapping_add(low_part);
        let carry = if new_lo < lo { 1u128 } else { 0u128 };
        lo = new_lo;
        hi = hi.wrapping_add(hl >> 64).wrapping_add(carry);
    }
    // add hh (weight 2^128)
    hi = hi.wrapping_add(hh);
    (hi, lo)
}

/// Signed 128x128 -> 256 multiplication, returns (hi: i128, lo: u128).
///
/// For any inputs in the i128 range the magnitude of the product is at most
/// 2^254, so the high part is at most 2^126 in magnitude and the wrapping
/// negation below is exact (never actually wraps); the operation is still
/// total and panic-free by construction.
pub(crate) fn mul_i128(a: i128, b: i128) -> (i128, u128) {
    let neg = (a < 0) ^ (b < 0);
    let (hi_u, lo_u) = mul_u128_wide(a.unsigned_abs(), b.unsigned_abs());
    if !neg {
        (hi_u as i128, lo_u)
    } else {
        let lo = lo_u.wrapping_neg();
        let carry = if lo_u == 0 { 0i128 } else { 1i128 };
        let hi = (hi_u as i128).wrapping_neg().wrapping_sub(carry);
        (hi, lo)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The lower 128-bit limb of 2^128 + p for negative p (two's-complement
    /// representation of a negative 256-bit value).
    fn low_limb(p: i128) -> u128 {
        if p >= 0 {
            p as u128
        } else {
            u128::MAX - ((-p) as u128) + 1
        }
    }

    #[test]
    fn wide_mul_small_agree_with_i128() {
        // For products that fit in i128 the representation is canonical:
        // nonnegative -> (0, p); negative -> (-1, 2^128 + p).
        let cases: [(i128, i128); 12] = [
            (7, -6),
            (-1, -1),
            (0, 123),
            (12345, 6789),
            (-12345, 6789),
            (i64::MAX as i128, 2),
            (i64::MIN as i128, -1),
            (1i128 << 63, 1i128 << 63),
            (-1i128 << 63, -1i128 << 63),
            (1i128 << 64, 1i128 << 64),
            (3, 4),
            (-999999999999, 999999999999),
        ];
        for (a, b) in cases {
            let (hi, lo) = mul_i128(a, b);
            if let Some(p) = a.checked_mul(b) {
                if p >= 0 {
                    assert_eq!(hi, 0, "hi for a*b={a}*{b}");
                    assert_eq!(lo, p as u128);
                } else {
                    assert_eq!(hi, -1, "hi for a*b={a}*{b}");
                    assert_eq!(lo, low_limb(p));
                }
            } else {
                // product needs the high limb: hi != 0
                assert_ne!(hi, 0);
            }
        }
    }

    #[test]
    fn wide_mul_known_extremes() {
        // i128::MAX * 2 = 2^128 - 2 -> (0, 2^128 - 2)
        assert_eq!(mul_i128(i128::MAX, 2), (0i128, low_limb(-2)));
        // i128::MIN * -1 = 2^127 -> (0, 2^127)
        assert_eq!(mul_i128(i128::MIN, -1), (0i128, 1u128 << 127));
        // i128::MAX^2 = 2^254 - 2^128 + 1 -> (2^126 - 1, 1)
        assert_eq!(mul_i128(i128::MAX, i128::MAX), ((1i128 << 126) - 1, 1u128));
        // (-7) * 6 = -42 -> (-1, 2^128 - 42)
        assert_eq!(mul_i128(-7, 6), (-1i128, low_limb(-42)));
    }
}
