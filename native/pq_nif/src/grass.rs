//! Exact Grassmann algebra (pq_grass; decision GR1): polynomials in up to four commuting variables, cut off at a total degree,
//! with up to 48 anticommuting generators and coefficients in Q(i). An element has one common denominator.
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{CheckedAdd, CheckedMul, One, Signed, ToPrimitive, Zero};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

/// the generators in the high 48 bits, the exponents of the variables 1 .. 4 in four bits each below
pub type Key = u64;
pub const MAX_DEG: u32 = 15;

/// one multiplication; the keys are not chosen by an adversary
#[derive(Default)]
struct KeyHash(u64);
impl Hasher for KeyHash {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, _: &[u8]) {
        unreachable!("keys are u64")
    }
    fn write_u64(&mut self, k: u64) {
        let h = k.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        self.0 = h ^ (h >> 32);
    }
}
type Map<T> = HashMap<Key, (T, T), BuildHasherDefault<KeyHash>>;

#[derive(Clone, Debug, PartialEq)]
pub struct Grass {
    pub deg: u32,
    pub den: BigInt,
    /// sorted by key; no zero coefficient; den and the coefficients have no common factor
    pub terms: Vec<(Key, BigInt, BigInt)>,
}

fn degree(k: Key) -> u32 {
    ((k >> 12) & 15) as u32 + ((k >> 8) & 15) as u32 + ((k >> 4) & 15) as u32 + (k & 15) as u32
}

/// true if sorting the product of the sorted products a and b takes an odd number of exchanges
fn odd(a: u64, b: u64) -> bool {
    // bit j of s: the parity of the bits of a above j
    let mut s = a >> 1;
    for k in [1, 2, 4, 8, 16, 32] {
        s ^= s >> k;
    }
    (s & b).count_ones() & 1 == 1
}

impl Grass {
    /// sums equal keys, drops zeros and terms beyond the degree, reduces
    pub fn new(deg: u32, den: BigInt, terms: impl IntoIterator<Item = (Key, BigInt, BigInt)>) -> Grass {
        let mut m: Map<BigInt> = Map::default();
        for (k, re, im) in terms {
            if degree(k) <= deg {
                let c = m.entry(k).or_default();
                c.0 += re;
                c.1 += im;
            }
        }
        Self::reduced(deg, den, m.into_iter().map(|(k, (re, im))| (k, re, im)).collect())
    }

    fn reduced(deg: u32, den: BigInt, mut terms: Vec<(Key, BigInt, BigInt)>) -> Grass {
        terms.retain(|t| !(t.1.is_zero() && t.2.is_zero()));
        terms.sort_unstable_by_key(|t| t.0);
        let mut g = den.abs();
        for t in &terms {
            if g.is_one() {
                break;
            }
            g = g.gcd(&t.1).gcd(&t.2);
        }
        if den.is_negative() {
            g = -g;
        }
        if terms.is_empty() {
            return Grass { deg, den: BigInt::one(), terms };
        }
        if !g.is_one() {
            for t in &mut terms {
                t.1 = &t.1 / &g;
                t.2 = &t.2 / &g;
            }
        }
        Grass { deg, den: den / g, terms }
    }

    /// d/dx_j, j = 1 .. 4: exact to one degree less
    pub fn diff(&self, j: u32) -> Grass {
        let sh = 4 * (4 - j);
        let terms = self.terms.iter().filter(|t| (t.0 >> sh) & 15 > 0).map(|t| {
            let e = (t.0 >> sh) & 15;
            (t.0 - (1 << sh), &t.1 * e, &t.2 * e)
        });
        Self::reduced(self.deg, self.den.clone(), terms.collect())
    }

    /// the coefficient of the product of the generators in gens, taken out to the left or to the right
    pub fn part(&self, gens: u64, right: bool) -> Grass {
        let terms = self.terms.iter().filter(|t| (t.0 >> 16) & gens == gens).map(|t| {
            let rest = (t.0 >> 16) & !gens;
            let neg = if right { odd(rest, gens) } else { odd(gens, rest) };
            let k = (rest << 16) | (t.0 & 0xffff);
            if neg { (k, -&t.1, -&t.2) } else { (k, t.1.clone(), t.2.clone()) }
        });
        Self::reduced(self.deg, self.den.clone(), terms.collect())
    }
}

/// a sum over products, in i128 where nothing overflows, or in BigInt
fn accumulate<T: CheckedAdd + CheckedMul + Zero + Clone + std::ops::Neg<Output = T>>(
    pairs: &[(&Grass, &Grass)], factors: &[BigInt], deg: u32, conv: impl Fn(&BigInt) -> Option<T>,
) -> Option<Map<T>> {
    let mut m: Map<T> = Map::default();
    for ((a, b), f) in pairs.iter().zip(factors) {
        let f = conv(f)?;
        let read = |g: &Grass, f: Option<&T>| -> Option<Vec<(Key, T, T)>> {
            g.terms
                .iter()
                .map(|t| {
                    let (re, im) = (conv(&t.1)?, conv(&t.2)?);
                    Some(match f {
                        Some(f) => (t.0, re.checked_mul(f)?, im.checked_mul(f)?),
                        None => (t.0, re, im),
                    })
                })
                .collect()
        };
        let (ta, tb) = (read(a, Some(&f))?, read(b, None)?);
        for (ka, ra, ia) in &ta {
            let (ma, da) = (ka >> 16, degree(*ka));
            for (kb, rb, ib) in &tb {
                let mb = kb >> 16;
                if ma & mb != 0 || da + degree(*kb) > deg {
                    continue;
                }
                let mut re = ra.checked_mul(rb)?;
                let mut im = T::zero();
                if !ib.is_zero() {
                    im = ra.checked_mul(ib)?;
                }
                if !ia.is_zero() {
                    im = im.checked_add(&ia.checked_mul(rb)?)?;
                    if !ib.is_zero() {
                        re = re.checked_add(&-ia.checked_mul(ib)?)?;
                    }
                }
                if odd(ma, mb) {
                    re = -re;
                    im = -im;
                }
                // exponents add without a carry: their sum is at most deg <= 15
                let c = m.entry(ka + kb).or_insert_with(|| (T::zero(), T::zero()));
                c.0 = c.0.checked_add(&re)?;
                c.1 = c.1.checked_add(&im)?;
            }
        }
    }
    Some(m)
}

/// sum of a_i b_i
pub fn dot(pairs: &[(&Grass, &Grass)]) -> Grass {
    let deg = pairs.iter().map(|(a, b)| a.deg.min(b.deg)).min().unwrap_or(MAX_DEG);
    let dens: Vec<BigInt> = pairs.iter().map(|(a, b)| &a.den * &b.den).collect();
    let den = dens.iter().fold(BigInt::one(), |l, d| l.lcm(d));
    let factors: Vec<BigInt> = dens.iter().map(|d| &den / d).collect();
    // i128::MIN has no negative: numbers of 126 bits and more go to BigInt
    let small = |x: &BigInt| if x.bits() < 126 { x.to_i128() } else { None };
    let terms = match accumulate::<i128>(pairs, &factors, deg, small) {
        Some(mut m) => {
            // the common factor in machine words
            m.retain(|_, c| c.0 != 0 || c.1 != 0);
            let mut g = m.values().next().map_or(1, |c| c.0.gcd(&c.1));
            let r = &den % BigInt::from(g);
            g = g.gcd(&r.to_i128().expect("a remainder of an i128"));
            for c in m.values() {
                if g == 1 {
                    break;
                }
                g = g.gcd(&(c.0 % g)).gcd(&(c.1 % g));
            }
            let mut terms: Vec<_> = m.into_iter().map(|(k, (re, im))| (k, (re / g).into(), (im / g).into())).collect();
            terms.sort_unstable_by_key(|t: &(Key, BigInt, BigInt)| t.0);
            return if terms.is_empty() { Grass { deg, den: BigInt::one(), terms } } else { Grass { deg, den: den / g, terms } };
        }
        None => {
            let m = accumulate::<BigInt>(pairs, &factors, deg, |x| Some(x.clone())).expect("BigInt does not overflow");
            m.into_iter().map(|(k, (re, im))| (k, re, im)).collect()
        }
    };
    Grass::reduced(deg, den, terms)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn el(deg: u32, den: i64, terms: &[(Key, i64, i64)]) -> Grass {
        Grass::new(deg, den.into(), terms.iter().map(|&(k, r, i)| (k, r.into(), i.into())))
    }
    const G: fn(u32) -> Key = |i| 1 << (16 + i);

    #[test]
    fn signs_are_those_of_sorting() {
        for a in 0u64..64 {
            for b in 0u64..64 {
                let n: u32 = (0..6).filter(|j| b >> j & 1 == 1).map(|j| (a >> (j + 1)).count_ones()).sum();
                assert_eq!(odd(a, b), n & 1 == 1);
            }
        }
    }

    #[test]
    fn generators_anticommute_and_square_to_zero() {
        let (x, y) = (el(3, 2, &[(G(0), 1, 0)]), el(3, 1, &[(G(47), 0, 1)]));
        assert_eq!(dot(&[(&x, &y)]), el(3, 2, &[(G(0) + G(47), 0, 1)]));
        assert!(dot(&[(&x, &y), (&y, &x)]).terms.is_empty());
        assert!(dot(&[(&x, &x)]).terms.is_empty());
    }

    #[test]
    fn small_and_big_numbers_agree() {
        // (1 + 10^40 x + i t)^2 with an odd generator t: the middle term 2 10^40 x, and the odd one twice i t (1 + ...)
        let big = BigInt::from(10).pow(40);
        let a = Grass::new(2, 1.into(), [(0, 1.into(), 0.into()), (1 << 12, big.clone(), 0.into()), (G(3), 0.into(), 1.into())]);
        let s = dot(&[(&a, &a)]);
        let want = [(0, 1.into(), 0.into()), (1 << 12, &big * 2, 0.into()), (2 << 12, &big * &big, 0.into()), (G(3), 0.into(), 2.into()), (G(3) + (1 << 12), 0.into(), &big * 2)];
        assert_eq!(s, Grass::new(2, 1.into(), want));
    }

    #[test]
    fn parts_and_derivatives() {
        let a = el(4, 3, &[(G(0) + G(1) + G(2) + (2 << 4), 6, 3), (G(1), 1, 0)]);
        // t0 t1 t2 = -t1 (t0 t2) = -(t0 t2) t1
        assert_eq!(a.part(2, false), el(4, 3, &[(G(0) + G(2) + (2 << 4), -6, -3), (0, 1, 0)]));
        assert_eq!(a.part(4, true), el(4, 3, &[(G(0) + G(1) + (2 << 4), 6, 3)]));
        assert_eq!(a.diff(3), el(4, 1, &[(G(0) + G(1) + G(2) + (1 << 4), 4, 2)]));
    }
}
