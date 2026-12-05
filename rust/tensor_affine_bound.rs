#![forbid(unsafe_code)]
// Exact homogeneous affine map; deliberately bounded u128 arithmetic.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Map { a: u128, b: u128, d: u128 }
impl Map {
    const ID: Self = Self { a: 1, b: 0, d: 1 };
    fn compose(self, inner: Self) -> Option<Self> {
        if self.d == 0 || inner.d == 0 { return None; }
        Some(Self {
            a: self.a.checked_mul(inner.a)?,
            b: self.a.checked_mul(inner.b)?.checked_add(self.b.checked_mul(inner.d)?)?,
            d: self.d.checked_mul(inner.d)?,
        })
    }
    fn jump(self, mut j: u32) -> Option<Self> {
        if self.d == 0 { return None; }
        let mut result = Self::ID;
        let mut power = self;
        while j > 0 {
            for _ in 0..j % 3 { result = power.compose(result)?; }
            j /= 3;
            if j > 0 { power = power.compose(power)?.compose(power)?; }
        }
        Some(result)
    }
    fn apply(self, n: u128, d: u128) -> Option<(u128,u128)> {
        if d == 0 || self.d == 0 { return None; }
        Some((self.a.checked_mul(n)?.checked_add(self.b.checked_mul(d)?)?,
              self.d.checked_mul(d)?))
    }
}
#[test]
fn direct_vs_ternary() {
    let mut cases = 0;
    for d in [2,3,5,7] {
        for a in 0..d {
            for b in [0,1,3] {
                let m = Map{a,b,d};
                let (mut n, mut den) = (37_u128, 11_u128);
                for j in 0..=32 {
                    assert_eq!(m.jump(j).unwrap().apply(37,11), Some((n,den)));
                    n = a*n+b*den; den *= d;
                    cases += 1;
                }
            }
        }
    }
    assert_eq!(cases, 1683);
}
#[test]
fn changed_source_and_invalid_controls() {
    let m = Map{a:1,b:4,d:3};
    let q = Map{a:2,b:1,d:5};
    let r = Map{a:1,b:2,d:7};
    assert_eq!(m.compose(q).unwrap().compose(r),m.compose(q.compose(r).unwrap()));
    assert_ne!(m.jump(2),q.compose(m));
    assert!(Map{a:1,b:0,d:0}.jump(0).is_none());
    assert!(Map{a:u128::MAX,b:0,d:1}.jump(2).is_none());
    assert!(m.apply(1,0).is_none());
}
