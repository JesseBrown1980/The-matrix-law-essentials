#![forbid(unsafe_code)]
// Exact common-denominator 2x2 comparison gate; u64 products fit u128.
pub fn comparison(a: u64, c: u64, b: u64, q: u64, d: u64) -> bool {
    d > 0 && q < d && a <= q && c <= q
        && u128::from(b) * u128::from(b) <= u128::from(q-a) * u128::from(q-c)
}

#[test]
fn comparison_controls() {
    assert!(comparison(2, 3, 1, 4, 5));
    assert!(!comparison(2, 5, 0, 4, 5));
    assert!(!comparison(2, 3, 2, 4, 5));
    assert!(!comparison(2, 3, 0, 5, 5));
    assert!(comparison(0, 0, u64::MAX-1, u64::MAX-1, u64::MAX));
}

#[test]
fn exhaustive_quadratic_controls() {
    for a in 0..=8 {
        for c in 0..=8 {
            for b in 0..=8 {
                for q in 0..=8 {
                    if comparison(a,c,b,q,9) {
                        for x in 0..=8i64 {
                            for y in 0..=8i64 {
                                assert!((q-a) as i64*x*x+(q-c) as i64*y*y >= 2*b as i64*x*y);
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn portfolio_schedule() {
    for a in 1..=12 {
        for b in 1..=12 {
            for c in 1..=12 {
                let costs = [a,b,c];
                let mut remaining = costs;
                let mut work = 0;
                'race: loop {
                    for lane in &mut remaining {
                        *lane -= 1;
                        work += 1;
                        if *lane == 0 { break 'race; }
                    }
                }
                assert!(work <= 3 * a.min(b).min(c));
            }
        }
    }
}
