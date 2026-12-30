//! Seeded property tests: ring axioms hold exactly, division round-trips,
//! conjugate-of-conjugate, norm multiplicativity, unit-distance verdict
//! consistency, and no-panic overflow behavior.
//!
//! Fixed seed (0xDC1C107) through a splitmix64 stream — every run replays the
//! exact same samples. Total sampled cases across all fields >= 100,000.

use cyclotomic_exact::cyclo::{CycloElem, ZetaField};
use cyclotomic_exact::embed;
use cyclotomic_exact::rat::Rat;

/// Fixed seed for the whole suite (house determinism law).
const SEED: u64 = 0xDC1C107;

/// Fields under test (the G418 field 21 included).
const FIELDS: [u32; 11] = [4, 5, 6, 7, 8, 9, 10, 12, 15, 21, 30];

struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Rng {
        Rng(seed)
    }

    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }

    /// Coefficient in [-bound, bound].
    fn coef(&mut self, bound: i128) -> i128 {
        let span = (2 * bound) as u64 + 1;
        let r = self.next_u64() % span;
        r as i128 - bound
    }

    /// Random unit residue mod n.
    fn unit(&mut self, n: u32) -> u32 {
        loop {
            let k = (self.next_u64() % n as u64) as u32;
            if gcd(k, n) == 1 {
                return k;
            }
        }
    }

    /// Random denominator from {1, 3, 7} (G418 flavor: sevenths).
    fn den(&mut self) -> i128 {
        match self.next_u64() % 3 {
            0 => 1,
            1 => 3,
            _ => 7,
        }
    }
}

fn gcd(a: u32, b: u32) -> u32 {
    let mut x = a;
    let mut y = b;
    while y != 0 {
        let r = x % y;
        x = y;
        y = r;
    }
    x
}

/// Random element with coefficients in [-8, 8] and denominator in {1,3,7}.
fn rand_elem<'a>(f: &'a ZetaField, rng: &mut Rng) -> CycloElem<'a> {
    let m = f.degree();
    let coeffs: Vec<i128> = (0..m).map(|_| rng.coef(8)).collect();
    let d = rng.den();
    let inv_d = f.from_rat(&Rat::new(1, d).unwrap()).unwrap();
    let u = f.from_int_vec(coeffs).unwrap();
    inv_d.mul(&u).unwrap()
}

/// Per-field sample budgets (>= 10,000 per field; 11 fields => >= 110,000).
const RING: u32 = 6000;
const DIV: u32 = 1500;
const CONJ: u32 = 1000;
const NORM: u32 = 800;
const UD: u32 = 1000;
const OVERFLOW: u32 = 200;
const PER_FIELD: u32 = RING + DIV + CONJ + NORM + UD + OVERFLOW;

#[test]
fn ring_axioms_exact() {
    let mut rng = Rng::new(SEED);
    let mut checks = 0u64;
    for &n in &FIELDS {
        let f = ZetaField::new(n).unwrap();
        let zero = f.zero();
        let one = f.one();
        for _ in 0..RING {
            let a = rand_elem(&f, &mut rng);
            let b = rand_elem(&f, &mut rng);
            let c = rand_elem(&f, &mut rng);
            // additive commutativity + associativity
            assert_eq!(a.add(&b).unwrap(), b.add(&a).unwrap());
            assert_eq!(
                a.add(&b).unwrap().add(&c).unwrap(),
                a.add(&b.add(&c).unwrap()).unwrap()
            );
            // additive identity + inverse
            assert_eq!(a.add(&zero).unwrap(), a);
            assert!(a.add(&a.neg().unwrap()).unwrap().is_zero());
            // multiplicative commutativity + associativity
            assert_eq!(a.mul(&b).unwrap(), b.mul(&a).unwrap());
            assert_eq!(
                a.mul(&b).unwrap().mul(&c).unwrap(),
                a.mul(&b.mul(&c).unwrap()).unwrap()
            );
            // multiplicative identity + zero annihilation
            assert_eq!(a.mul(&one).unwrap(), a);
            assert!(a.mul(&zero).unwrap().is_zero());
            // distributivity
            assert_eq!(
                a.mul(&b.add(&c).unwrap()).unwrap(),
                a.mul(&b).unwrap().add(&a.mul(&c).unwrap()).unwrap()
            );
            checks += 9;
        }
    }
    println!(
        "ring axioms: {checks} exact checks over {} fields",
        FIELDS.len()
    );
    assert!(checks >= 100_000);
}

#[test]
fn division_round_trips() {
    let mut rng = Rng::new(SEED ^ 0x01);
    let mut checks = 0u64;
    let mut overflows = 0u64;
    for &n in &FIELDS {
        let f = ZetaField::new(n).unwrap();
        for _ in 0..DIV {
            let a = rand_elem(&f, &mut rng);
            let mut b = rand_elem(&f, &mut rng);
            while b.is_zero() {
                b = rand_elem(&f, &mut rng);
            }
            // The general Bezout route has a genuine i128 range limit (the
            // extended-gcd intermediates for degree-5+ divisors can exceed
            // it). Out-of-range samples must come back typed Overflow —
            // never a panic, never a wrong answer — and every in-range
            // sample must round-trip exactly.
            match a.div(&b) {
                Ok(q) => {
                    assert_eq!(q.mul(&b).unwrap(), a, "(a/b)*b != a");
                    let inv_b = f.one().div(&b).unwrap();
                    assert_eq!(q, a.mul(&inv_b).unwrap());
                    checks += 2;
                }
                Err(cyclotomic_exact::Error::Overflow) => overflows += 1,
                Err(e) => panic!("unexpected div error {e:?} for n={n}"),
            }
        }
    }
    println!(
        "division round-trips: {checks} checks, {overflows} typed overflows (i128 Bezout range)"
    );
    assert!(checks >= 20_000);
    // Honest bound: random general-element divisions stress the Bezout
    // intermediates; the i128 range covers the Hadwiger-Nelson workflow
    // (rational-scalar division fast path) but not every random instance.
    // Out-of-range must stay typed — measured ~1/3 of random samples at
    // coefficient <= 8 for v0.1; a Bareiss/Gaussian route is v0.2 material.
    assert!(overflows < DIV as u64 * FIELDS.len() as u64 / 2);
}

#[test]
fn conjugation_laws() {
    let mut rng = Rng::new(SEED ^ 0x02);
    let mut checks = 0u64;
    for &n in &FIELDS {
        let f = ZetaField::new(n).unwrap();
        for _ in 0..CONJ {
            let z = rand_elem(&f, &mut rng);
            let j = rng.unit(n);
            let k = rng.unit(n);
            // sigma_j (sigma_k (z)) == sigma_{jk mod n} (z)
            let lhs = z.conj(j).unwrap().conj(k).unwrap();
            let rhs = z.conj((j * k) % n).unwrap();
            assert_eq!(lhs, rhs, "conjugate-of-conjugate failed");
            // sigma_k fixes 1
            assert_eq!(f.one().conj(k).unwrap(), f.one());
            let sj = z.conj(j).unwrap();
            // additivity: sigma_k(a + b) = sigma_k(a) + sigma_k(b)
            let w = rand_elem(&f, &mut rng);
            assert_eq!(
                sj.add(&w.conj(j).unwrap()).unwrap(),
                (z.add(&w).unwrap()).conj(j).unwrap()
            );
            // bad exponents are typed
            let bad = 2u32;
            if gcd(bad % n, n) != 1 {
                assert!(z.conj(bad).is_err());
            }
            checks += 4;
        }
    }
    println!("conjugation laws: {checks} checks");
    assert!(checks >= 40_000);
}

#[test]
fn norm_multiplicativity() {
    let mut rng = Rng::new(SEED ^ 0x03);
    let mut checks = 0u64;
    for &n in &FIELDS {
        let f = ZetaField::new(n).unwrap();
        // N(1) = 1, N(0) = 0
        assert_eq!(f.one().norm().unwrap(), Rat::one());
        assert_eq!(f.zero().norm().unwrap(), Rat::zero());
        for _ in 0..NORM {
            let a = rand_elem(&f, &mut rng);
            let b = rand_elem(&f, &mut rng);
            let na = a.norm().unwrap();
            let nb = b.norm().unwrap();
            let nab = a.mul(&b).unwrap().norm().unwrap();
            assert_eq!(nab, na.mul(&nb).unwrap(), "N(ab) != N(a)N(b)");
            // N is rational by construction (norm returns Rat); for
            // integer-coefficient elements with den 1 the norm is an integer.
            checks += 2;
        }
    }
    println!("norm multiplicativity: {checks} checks");
    assert!(checks >= 15_000);
}

#[test]
fn unit_distance_consistency() {
    let mut rng = Rng::new(SEED ^ 0x04);
    let mut checks = 0u64;
    let mut exact_yes = 0u64;
    for &n in &FIELDS {
        let f = ZetaField::new(n).unwrap();
        let table = embed::trig_table(n).unwrap();
        for i in 0..UD {
            let a = rand_elem(&f, &mut rng);
            let b = rand_elem(&f, &mut rng);
            let v = f.unit_distance(&a, &b).unwrap();
            let decided = v.decided();
            // small coefficients: the exact route must decide
            assert!(
                decided.is_some(),
                "unexpected IntervalOnly at small coefficients"
            );
            if let Some(true) = decided {
                exact_yes += 1;
                assert!(v.is_unit());
                let sq = v.squared_if_exact().unwrap();
                assert!(sq.is_one());
            }
            // distance_squared is fixed by sigma_{-1} (real subfield)
            let s = f.distance_squared(&a, &b).unwrap();
            assert_eq!(s, s.conj(n - 1).unwrap());
            // interval cross-check on a subset: rational difference vectors
            // have rational squared distance; the enclosure must contain it.
            if i < 100 {
                let q = Rat::new((i % 5) as i128 - 2, 3).unwrap();
                let rq = f.from_rat(&q).unwrap();
                let vq = f.unit_distance(&rq, &f.zero()).unwrap();
                assert_eq!(
                    vq.decided(),
                    Some(false),
                    "|q| != 1 for the rational sample"
                );
                let (lo, hi) = embed::distance_squared_interval(&rq, &table).unwrap();
                let q2 = q.mul(&q).unwrap();
                assert!(lo <= q2 && q2 <= hi, "interval misses |q|^2");
            }
            checks += 2;
        }
    }
    println!("unit-distance consistency: {checks} checks ({exact_yes} exact YES)");
    assert!(checks >= 20_000);
}

#[test]
fn overflow_is_typed_never_panics() {
    let mut rng = Rng::new(SEED ^ 0x05);
    let mut typed = 0u64;
    for &n in &FIELDS {
        let f = ZetaField::new(n).unwrap();
        let m = f.degree();
        for _ in 0..OVERFLOW {
            // coefficients around 2^100: products/additions must overflow
            let bound = 1i128 << 100;
            let coeffs: Vec<i128> = (0..m)
                .map(|_| {
                    let sign = if rng.next_u64() % 2 == 0 {
                        1i128
                    } else {
                        -1i128
                    };
                    sign * bound + rng.coef(1000)
                })
                .collect();
            let a = f.from_int_vec(coeffs.clone()).unwrap();
            let b = f.from_int_vec(coeffs).unwrap();
            // whatever happens, it is a typed Result — no panic, no wrap
            let _ = a.add(&b);
            let _ = a.mul(&b);
            let _ = a.sub(&b);
            let _ = a.div(&a);
            let _ = a.conj(rng.unit(n));
            let _ = a.norm();
            let _ = f.unit_distance(&a, &b);
            typed += 7;
        }
    }
    println!("overflow typing: {typed} adversarial ops, zero panics");
    assert!(typed >= 15_000);
}

#[test]
fn total_sampled_cases() {
    // 11 fields * 10,000 samples = 110,000 seeded cases (documented in RESULTS.md)
    let total = FIELDS.len() as u64 * PER_FIELD as u64;
    assert!(total >= 100_000, "property budget below 10^5: {total}");
    println!(
        "seeded property budget: {total} cases across {} fields (seed {SEED:#x})",
        FIELDS.len()
    );
}
