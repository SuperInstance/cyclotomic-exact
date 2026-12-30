//! Golden conformance: Phi_n for n = 1..30 against the pinned JSON produced
//! by tools/gen_goldens.py (sympy cyclotomic_poly, cross-checked against the
//! QQ factorization of x^n - 1). Zero dependencies: the JSON shape is ours,
//! so a minimal hand-rolled parser suffices.

use cyclotomic_exact::poly::cyclotomic_poly;

/// Parse the pinned golden file into (n, little-endian coeffs) pairs.
fn parse_goldens(json: &str) -> Vec<(u32, Vec<i128>)> {
    let mut out = Vec::new();
    let bytes = json.as_bytes();
    let mut i = 0usize;
    let mut current_n: Option<u32> = None;
    while i < bytes.len() {
        if json[i..].starts_with("\"n\":") {
            let mut j = i + 4; // past the colon of "n":
            while j < bytes.len() && (bytes[j] as char).is_whitespace() {
                j += 1;
            }
            let mut num = 0i64;
            let mut any = false;
            while j < bytes.len() && bytes[j].is_ascii_digit() {
                num = num * 10 + (bytes[j] - b'0') as i64;
                any = true;
                j += 1;
            }
            if any {
                current_n = Some(num as u32);
            }
            i = j;
        } else if json[i..].starts_with("\"coeffs\":") {
            let mut j = i + 8;
            while j < bytes.len() && bytes[j] != b'[' {
                j += 1;
            }
            j += 1; // skip '['
            let mut coeffs = Vec::new();
            let mut cur = 0i128;
            let mut neg = false;
            let mut any_digit = false;
            loop {
                if j >= bytes.len() {
                    break;
                }
                match bytes[j] {
                    b'-' => neg = true,
                    b'0'..=b'9' => {
                        cur = cur * 10 + (bytes[j] - b'0') as i128;
                        any_digit = true;
                    }
                    b']' => {
                        if any_digit {
                            coeffs.push(if neg { -cur } else { cur });
                        }
                        break;
                    }
                    b',' => {
                        if any_digit {
                            coeffs.push(if neg { -cur } else { cur });
                            cur = 0;
                            neg = false;
                            any_digit = false;
                        }
                    }
                    _ => {
                        if any_digit {
                            coeffs.push(if neg { -cur } else { cur });
                            cur = 0;
                            neg = false;
                            any_digit = false;
                        }
                    }
                }
                j += 1;
            }
            if let Some(n) = current_n {
                out.push((n, coeffs));
                current_n = None;
            }
            i = j;
        } else {
            i += 1;
        }
    }
    out
}

#[test]
fn phi_goldens_match() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/goldens/phi_goldens.json");
    let json = std::fs::read_to_string(path).expect("pinned goldens file missing");
    let entries = parse_goldens(&json);
    assert_eq!(entries.len(), 30, "expected 30 golden entries");
    let mut count = 0;
    for (n, coeffs) in &entries {
        assert!((1..=30).contains(n), "golden n out of range: {n}");
        let p = cyclotomic_poly(*n).expect("cyclotomic_poly failed");
        assert_eq!(
            p.coeffs(),
            coeffs.as_slice(),
            "Phi_{n} mismatch against sympy golden"
        );
        assert_eq!(p.deg(), Some(coeffs.len() - 1));
        count += 1;
    }
    assert_eq!(count, 30);
    println!("golden conformance: {count}/30 Phi_n verified against sympy goldens");
}
