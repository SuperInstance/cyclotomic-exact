#!/usr/bin/env python3
"""Generate the pinned Phi_n goldens for cyclotomic-exact (n = 1..30).

Primary source: sympy.cyclotomic_poly (sympy's own cyclotomic construction).
Independent cross-check: factor x^n - 1 over QQ (sympy's factorization
engine — a completely different algorithm) and pick the irreducible factor
of degree phi(n); both routes must agree coefficient-for-coefficient.

Coefficients are emitted little-endian (coeffs[k] = coefficient of x^k),
matching the crate's IntPoly convention.

Run from the crate root with the tools venv:
    tools/.venv/bin/python tools/gen_goldens.py
"""
import json
import os

import sympy as sp

N_MAX = 30


def main() -> None:
    x = sp.Symbol("x")
    entries = []
    for n in range(1, N_MAX + 1):
        phi = int(sp.totient(n))
        # route 1: sympy's cyclotomic polynomial
        p1 = sp.cyclotomic_poly(n, x)
        c1 = [int(c) for c in reversed(sp.Poly(p1, x).all_coeffs())]  # little-endian
        # route 2 (independent): factor x^n - 1 over QQ, then identify the
        # primitive factor: degree phi(n) AND it divides no x^d - 1 for a
        # proper divisor d of n (roots of Phi_n have order exactly n).
        fl = sp.factor_list(sp.Poly(x**n - 1, x), domain=sp.QQ)
        proper = [d for d in sp.divisors(n) if d < n]
        cands = []
        for f, _mult in fl[1]:
            if sp.degree(f, x) != phi:
                continue
            primitive = all(
                not sp.rem(sp.Poly(x**d - 1, x), f, domain=sp.QQ).is_zero
                for d in proper
            )
            if primitive:
                cands.append([int(c) for c in reversed(sp.Poly(f, x).all_coeffs())])
        assert len(cands) == 1, f"n={n}: expected exactly one primitive degree-{phi} factor"
        c2 = cands[0]
        assert c1 == c2, f"n={n}: routes disagree: {c1} vs {c2}"
        assert len(c1) == phi + 1, f"n={n}: length {len(c1)} != phi+1 = {phi + 1}"
        assert c1[-1] == 1, f"n={n}: not monic"
        entries.append({"n": n, "degree": phi, "coeffs": c1})

    out = {
        "generated_by": f"sympy {sp.__version__} cyclotomic_poly, cross-checked against QQ factorization of x^n - 1",
        "n_range": [1, N_MAX],
        "coeff_order": "little-endian (coeffs[k] is the coefficient of x^k)",
        "entries": entries,
    }
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, "..", "goldens", "phi_goldens.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
        fh.write("\n")
    print(f"wrote {os.path.normpath(path)} with {len(entries)} entries")
    for e in entries[:5]:
        print(f"  n={e['n']:2d} deg={e['degree']:2d} coeffs={e['coeffs']}")


if __name__ == "__main__":
    main()
