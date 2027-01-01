# cyclotomic-exact

Exact arithmetic in the cyclotomic fields Q(zeta_n) — the algebraic substrate
for drift-free unit-distance verification in the Hadwiger-Nelson program.
First artifact of the order `cyclotomic-exact -> udg-verifier` (see
`.research-cache/clay-ns/qwen2/FAMILIES.md`, section 1).

**What this crate decides.** Given two points `a`, `b` with coordinates in
Q(zeta_n) (as exact elements below), it decides whether `|a - b| = 1` — with
no tolerance, no floating point, and no drift. The decision is exact because
the principal embedding Q(zeta_n) -> C is injective: for the difference
`d = a - b`, complex conjugation is the field automorphism sigma_{-1}
(zeta_n -> zeta_n^{-1}), so `|d|^2 = d * sigma_{-1}(d)` is an element of the
maximal real subfield, and `|d| = 1` holds exactly iff that element equals 1.
When i128 coefficient arithmetic overflows mid-computation, the crate does not
guess: it falls back to a strict-interval embedding and returns a proven
rational enclosure `(lower, upper)` of `|d|^2`, typed `IntervalOnly` — an
honest "not decided at this precision", never a wrong answer.

## The unit-distance story

Hadwiger-Nelson: 5 <= chi(R^2) <= 7, unchanged. The record 5-chromatic
faithful unit-distance graph is Banerjee's G418 (418 vertices, 2,072 edges,
vertex-critical, Dec 2026): its points live in the 21st cyclotomic field,
`p_i = (1/7) * sum a_ik zeta^k`, zeta = e^{2 pi i/21}, and every one of the
C(418,2) = 87,153 pairs is tested by exact arithmetic (reduce exponents mod
21, divide by Phi_21). This crate is that exact kernel, generalized: elements
of Q(zeta_n) as integer coefficient vectors modulo Phi_n with an integer
denominator, exact add/sub/mul/div, conjugation automorphisms, the field norm
down to Q, Phi_n from scratch by Mobius inversion, and an interval core for
the certified fallback. Re-verifying G418's 2,072 unit pairs byte-for-byte
against the published edges.txt is the next artifact's gate — it lands in the
`udg-verifier` lane, **not here** (see [design] below).

## What's inside (v0.1.0)

- `rat` — checked exact rationals over i128 (own implementation; no
  third-party anything), canonical reduced form, 256-bit cross multiplication
  for comparisons and directed fixed-point rounding.
- `poly` — integer and rational polynomials; exact division by monic
  polynomials; extended gcd over Q[x]; Phi_n via Mobius inversion
  `Phi_n = prod_{d|n} (x^d - 1)^{mu(n/d)}`, grouped into a numerator product
  A and denominator product B with one exact division A/B (per-divisor
  sequential division is not exact at intermediate steps — e.g. n = 6).
- `cyclo` — `ZetaField` (Phi_n cached, unit group) and `CycloElem`: value
  `num(zeta_n)/den`, canonical form gcd(coeffs, den) = 1 so structural
  equality is mathematical equality. Ring ops checked; division via extended
  gcd mod Phi_n over Q, with a rational-divisor fast path (pure scalar
  arithmetic — this is the G418 "over sevenths" case); conjugation
  sigma_k(zeta) = zeta^k for gcd(k, n) = 1; norm as the product of all
  phi(n) conjugates (naive but exact; see [design]).
- `embed` — minimal strict-interval core, fixed-point i128 endpoints at scale
  2^64, every rounding directed outward. pi from Machin's identity with a
  rigorous alternating-series tail bound; cos/sin of 2 pi j/n from Taylor
  series with rigorous first-omitted-term remainder bounds. Everything from
  integer arithmetic; fully deterministic. The estate publishes
  `interval-core`/`continued-fractions`, but this crate's zero-third-party-deps
  gate means a minimal bounded reimplementation lives here instead of
  depending on them — that is the deliberate choice, stated plainly.
- `unit` — `distance_squared` (exact, real-subfield element) and
  `unit_distance` (the typed decision: `ExactEqual` / `ExactNotEqual` /
  `IntervalOnly`).

## Overflow policy (house style, as in camel-exact)

Every arithmetic operation is checked. Overflow is reported as
`Error::Overflow` — never wrapping, never saturating, never panicking. No
floating-point type exists anywhere in the library. `#![forbid(unsafe_code)]`,
`no_std` + `alloc`, zero dependencies, edition 2021, MSRV 1.70 (verified with
`cargo +1.70.0 test`).

## Example

```rust
use cyclotomic_exact::cyclo::ZetaField;
use cyclotomic_exact::rat::Rat;

let f = ZetaField::new(21).unwrap();            // the G418 field
let z = f.zeta().unwrap();
// G418-style coordinate: (1/7) * (1 + zeta + 2 zeta^2)
let num = f.from_int_vec(vec![1, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0]).unwrap();
let a = f.from_rat(&Rat::new(1, 7).unwrap()).unwrap().mul(&num).unwrap();
let b = a.add(&f.one()).unwrap();               // a + 1: unit distance by construction
assert!(f.unit_distance(&a, &b).unwrap().is_unit());
```

## Known limits (v0.1, stated plainly)

- General-element division via extended gcd has a genuine i128 Bezout range
  limit: Bezout intermediates for degree-5+ divisors can exceed it (measured:
  5,343 of 16,500 sampled divisions with coefficients in [-8, 8] come back
  typed `Overflow` — 32.4%; see `tests/props.rs::division_round_trips`). The
  rational-divisor fast path covers the Hadwiger-Nelson workflow (coordinates
  over sevenths) with zero overflow. A Bareiss/Gaussian route is [design] for
  v0.2.
- The norm is the naive product of phi(n) conjugates: O(phi(n) * (m^2 + n*m)).
  Fine for the modest n of v0.1 (Q(zeta_21): phi = 12); resultant/determinant
  routes are [design] for v0.2.
- Interval precision: pi encloses to ~304 fixed-point ulps (~1.7e-17); trig
  table widths ~1e-16. Enough to certify well-separated distances and to say
  "undecided" otherwise — the typed verdicts never overclaim.
- Conjugation allocates O(n) per call; no caches yet.

## [design] for v0.2 (what is deliberately NOT here)

- Banerjee G418 verification (reproduce the 2,072 unit pairs byte-for-byte
  from the published zeta_21 coordinates) lands in the `udg-verifier` lane
  next — the faithful-UDG verifier, certificate checker, and
  determinism-harness replay consumer of this kernel. Not here.
- Bareiss/Gaussian division, resultant norm, cached trig tables, wider n
  support (the Mobius route is O(sqrt n) factorization + polynomial work;
  v0.1 is honest about modest n).

## Testing

- `goldens/phi_goldens.json`: Phi_n for n = 1..30 pinned, generated by
  `tools/gen_goldens.py` (sympy `cyclotomic_poly`, cross-checked against the
  QQ factorization of x^n - 1 with a primitivity test); `tests/goldens.rs`
  verifies all 30 against the crate's from-scratch Mobius construction.
- `tests/props.rs`: seeded property suite (fixed seed 0xDC1C107, splitmix64):
  ring axioms exactly, division round-trips, conjugate-of-conjugate, norm
  multiplicativity, unit-distance consistency, no-panic overflow typing.
  115,500 seeded cases across 11 fields (>= 10^5 budget); see RESULTS.md for
  measured counts.
- Gates: `cargo test`, `cargo test --release`, `cargo clippy --all-targets --
  -D warnings`, `cargo fmt --check`, `cargo +1.70.0 test` — all green at
  v0.1.0 (details in RESULTS.md).

## Licence

MIT OR Apache-2.0. The crate ships `LICENSE-MIT` and `LICENSE-APACHE`.
