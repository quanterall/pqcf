//! Real numbers of arbitrary precision, programs over them, and their tanh-sinh integrals (pq_mpk; decision MP1).
//! The representation and the rounding are pq_mp's: m 2^e with an integer m, each operation rounded to nearest (ties
//! away from zero) at a given number of bits. The functions use other algorithms than pq_mp where that is faster
//! (fixed-point series), so their last bits can differ; the tests compare the two.
#![forbid(unsafe_code)]
use num_bigint::{BigInt, Sign};
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

#[derive(Clone, Debug)]
pub struct Mp {
    pub m: BigInt,
    pub e: i64,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Fail {
    /// an argument outside a function's domain, or a division by zero: the function
    Domain(&'static str),
    /// a series or a quadrature that does not converge
    NoConvergence,
    Cancelled,
    /// a malformed program
    Program,
}
type R = Result<Mp, Fail>;

/// the largest |exponent| a result may have (2^40 bits are never a sensible value)
const MAX_EXP: i64 = 1 << 40;

pub fn norm(m: BigInt, e: i64, p: u64) -> Mp {
    let l = m.bits();
    if l == 0 {
        return zero();
    }
    if l > p {
        let s = l - p;
        let (sg, mut a) = m.into_parts();
        a += num_bigint::BigUint::one() << (s - 1);
        a >>= s;
        return Mp { m: BigInt::from_biguint(sg, a), e: e + s as i64 };
    }
    Mp { m, e }
}
pub fn zero() -> Mp {
    Mp { m: BigInt::zero(), e: 0 }
}
pub fn int(n: i64) -> Mp {
    Mp { m: BigInt::from(n), e: 0 }
}

impl Mp {
    /// 2^(mag - 1) <= |x| < 2^mag
    pub fn mag(&self) -> i64 {
        if self.m.is_zero() { i64::MIN / 4 } else { self.e + self.m.bits() as i64 }
    }
    pub fn is_zero(&self) -> bool {
        self.m.is_zero()
    }
    pub fn is_neg(&self) -> bool {
        self.m.is_negative()
    }
    pub fn neg(&self) -> Mp {
        Mp { m: -&self.m, e: self.e }
    }
    pub fn ldexp(&self, k: i64) -> Mp {
        Mp { m: self.m.clone(), e: self.e + k }
    }
    pub fn round(&self, p: u64) -> Mp {
        norm(self.m.clone(), self.e, p)
    }
    pub fn to_f64(&self) -> f64 {
        let r = norm(self.m.clone(), self.e, 53);
        let x = r.m.to_f64().unwrap_or(0.0);
        // in two steps: the exponent may pass f64's range while the value does not
        let (a, b) = (r.e.clamp(-2000, 2000) / 2, r.e.clamp(-2000, 2000) - r.e.clamp(-2000, 2000) / 2);
        x * 2f64.powi(a as i32) * 2f64.powi(b as i32)
    }
    /// floor(x 2^w)
    fn fixed(&self, w: u64) -> BigInt {
        let s = self.e + w as i64;
        if s >= 0 { &self.m << (s as u64) } else { &self.m >> ((-s) as u64) }
    }
}

pub fn add(a: &Mp, b: &Mp, p: u64) -> Mp {
    if a.is_zero() {
        return b.round(p);
    }
    if b.is_zero() {
        return a.round(p);
    }
    let (ta, tb) = (a.mag(), b.mag());
    let lim = p as i64 + 4;
    // a term far below the other's last bit only affects the rounding: kept to p + 4 bits of it, as pq_mp does
    let cut = |x: &Mp, low: i64| -> Mp {
        if low <= x.e { x.clone() } else { Mp { m: &x.m >> ((low - x.e) as u64), e: low } }
    };
    if ta - tb > lim {
        return add_aligned(a, &cut(b, ta - lim), p);
    }
    if tb - ta > lim {
        return add_aligned(&cut(a, tb - lim), b, p);
    }
    add_aligned(a, b, p)
}
fn add_aligned(a: &Mp, b: &Mp, p: u64) -> Mp {
    if a.is_zero() {
        return b.round(p);
    }
    if b.is_zero() {
        return a.round(p);
    }
    let e = a.e.min(b.e);
    norm((&a.m << ((a.e - e) as u64)) + (&b.m << ((b.e - e) as u64)), e, p)
}
pub fn sub(a: &Mp, b: &Mp, p: u64) -> Mp {
    add(a, &b.neg(), p)
}
pub fn mul(a: &Mp, b: &Mp, p: u64) -> Mp {
    norm(&a.m * &b.m, a.e + b.e, p)
}
pub fn div(a: &Mp, b: &Mp, p: u64) -> R {
    if b.is_zero() {
        return Err(Fail::Domain("divide"));
    }
    let s = (p as i64 + b.m.bits() as i64 - a.m.bits() as i64 + 2).max(0);
    Ok(norm((&a.m << (s as u64)) / &b.m, a.e - b.e - s, p))
}
pub fn sqrt(a: &Mp, p: u64) -> R {
    if a.is_neg() {
        return Err(Fail::Domain("sqrt"));
    }
    if a.is_zero() {
        return Ok(zero());
    }
    let mut s = (2 * p as i64 + 4 - a.m.bits() as i64).max(0);
    if (a.e - s) & 1 != 0 {
        s += 1;
    }
    Ok(norm((&a.m << (s as u64)).sqrt(), (a.e - s) / 2, p))
}
pub fn cmp(a: &Mp, b: &Mp) -> std::cmp::Ordering {
    sub(a, b, 64).m.cmp(&BigInt::zero())
}

/// constants in fixed point at w bits, kept
fn cached(which: u8, w: u64, make: impl Fn(u64) -> BigInt) -> BigInt {
    static C: OnceLock<Mutex<HashMap<(u8, u64), BigInt>>> = OnceLock::new();
    let c = C.get_or_init(Default::default);
    if let Some(v) = c.lock().unwrap_or_else(|e| e.into_inner()).get(&(which, w)) {
        return v.clone();
    }
    let v = make(w);
    let mut g = c.lock().unwrap_or_else(|e| e.into_inner());
    if g.len() > 256 {
        g.clear();
    }
    g.insert((which, w), v.clone());
    v
}
/// sum over odd k of (+-1) / (k n^k), at w bits: atanh(1/n) or, alternating, atan(1/n)
fn inv_series(n: u32, w: u64, alternating: bool) -> BigInt {
    let (mut t, n2) = ((BigInt::one() << w) / n, BigInt::from(n) * n);
    let (mut s, mut k, mut plus) = (BigInt::zero(), 1u32, true);
    while !t.is_zero() {
        if plus { s += &t / k } else { s -= &t / k }
        t /= &n2;
        k += 2;
        plus = !plus || !alternating;
    }
    s
}
fn pi_fixed(w: u64) -> BigInt {
    cached(0, w, |w| {
        let g = w + 16;
        ((inv_series(5, g, true) * 16) - (inv_series(239, g, true) * 4)) >> 16u32
    })
}
fn ln2_fixed(w: u64) -> BigInt {
    // ln 2 = 18 atanh(1/26) - 2 atanh(1/4801) + 8 atanh(1/8749)
    cached(1, w, |w| {
        let g = w + 16;
        (inv_series(26, g, false) * 18 - inv_series(4801, g, false) * 2 + inv_series(8749, g, false) * 8) >> 16u32
    })
}
pub fn pi(p: u64) -> Mp {
    norm(pi_fixed(p + 8), -(p as i64 + 8), p)
}

pub fn exp(x: &Mp, p: u64) -> R {
    if x.is_zero() {
        return Ok(int(1));
    }
    let mg = x.mag();
    if mg > 40 {
        return Err(Fail::Domain("exp"));
    }
    if mg < -(p as i64) - 8 {
        return Ok(add(&int(1), x, p));
    }
    let r = (((p as f64).sqrt() * 0.8) as u64).max(4); // halvings
    let w = p + 24 + r + mg.max(0) as u64;
    let (f, l2) = (x.fixed(w), ln2_fixed(w));
    let half = &l2 >> 1u32;
    let k = floor_div(&(&f + &half), &l2);
    let mut y: BigInt = f - &k * &l2;
    y >>= r;
    let one = BigInt::one() << w;
    let (mut s, mut t, mut j) = (&one + &y, y.clone(), 2u32);
    loop {
        t = ((t * &y) >> w) / j;
        if t.is_zero() || t == BigInt::from(-1) {
            break;
        }
        s += &t;
        j += 1;
    }
    for _ in 0..r {
        s = (&s * &s) >> w;
    }
    Ok(norm(s, k.to_i64().ok_or(Fail::Domain("exp"))? - w as i64, p))
}
fn floor_div(a: &BigInt, b: &BigInt) -> BigInt {
    num_integer::Integer::div_floor(a, b)
}

pub fn log(x: &Mp, p: u64) -> R {
    if x.is_zero() || x.is_neg() {
        return Err(Fail::Domain("log"));
    }
    // near 1 the result is small: work with more bits
    let d = sub(x, &int(1), 64);
    if d.is_zero() {
        let d = sub(x, &int(1), p);
        return Ok(d); // x = 1, or |x - 1| < 2^-64 of a longer number: then log x = x - 1 - .. below
    }
    let w = p + 24 + (-d.mag()).max(0) as u64;
    let k = x.mag();
    let y = x.ldexp(-k); // in [1/2, 1)
    let mut l = {
        let f = y.to_f64().ln();
        from_f64(f)
    };
    // Halley: l + 2 (y - e^l)/(y + e^l), three times the digits at each step
    let mut bits = 48u64;
    while bits < w + 8 {
        bits = (3 * bits).min(3 * w);
        let q = (bits + 16).min(w + 16);
        let el = exp(&l, q)?;
        l = add(&l, &div(&sub(&y, &el, q), &add(&y, &el, q), q)?.ldexp(1), q);
    }
    let kl = mul(&int(k), &norm(ln2_fixed(w + 48), -(w as i64 + 48), w + 40), w + 40);
    Ok(add(&l, &kl, w + 40).round(p))
}
pub fn from_f64(f: f64) -> Mp {
    if f == 0.0 || !f.is_finite() {
        return zero();
    }
    let b = f.to_bits();
    let (s, ex, fr) = (b >> 63, ((b >> 52) & 0x7ff) as i64, b & ((1 << 52) - 1));
    let (m, e) = if ex == 0 { (fr, -1074) } else { (fr | (1 << 52), ex - 1075) };
    Mp { m: BigInt::from_biguint(if s == 1 { Sign::Minus } else { Sign::Plus }, m.into()), e }
}

/// (sin x, cos x)
pub fn sin_cos(x: &Mp, p: u64) -> Result<(Mp, Mp), Fail> {
    if x.is_zero() {
        return Ok((zero(), int(1)));
    }
    let mg = x.mag();
    if mg > 4096 {
        return Err(Fail::Domain("sin"));
    }
    // near a multiple of pi/2 one of the two is small; a second pass gets the bits it lacks
    let mut extra = (-mg).max(0) as u64;
    if extra > 4 * p + 64 {
        return Ok((x.round(p), int(1)));
    }
    loop {
        let r = ((p as f64).sqrt() * 0.6) as u64 + 2;
        let w = p + 32 + 2 * r + mg.max(0) as u64 + extra;
        let f = x.fixed(w);
        let hp = pi_fixed(w) >> 1u32;
        let q = floor_div(&(&f + (&hp >> 1u32)), &hp);
        let y: BigInt = f - &q * &hp;
        // 1 - cos(y / 2^r) and sin(y / 2^r) by their series, then r doublings
        let z = &y >> r;
        let z2 = (&z * &z) >> w;
        let (mut t, mut s, mut j) = (z.clone(), z.clone(), 1u32);
        while !t.is_zero() && t != BigInt::from(-1) {
            t = -((t * &z2) >> w) / ((j + 1) * (j + 2));
            s += &t;
            j += 2;
        }
        let one = BigInt::one() << w;
        let mut v = { (&one << w) - &s * &s }.sqrt(); // cos > 0
        v = &one - v; // 1 - cos
        for _ in 0..r {
            // sin 2a = 2 sin a cos a, 1 - cos 2a = 2 sin^2 a
            let s2: BigInt = (&s * (&one - &v)) >> (w - 1);
            v = (&s * &s) >> (w - 1);
            s = s2;
        }
        let c = &one - &v;
        let qm = (&q & BigInt::from(3)).to_u8().unwrap_or(0);
        let (sn, cs) = match qm {
            0 => (s, c),
            1 => (c, -s),
            2 => (-s, -c),
            _ => (-c, s),
        };
        let low = sn.bits().min(cs.bits());
        if low + 8 < w - extra - 2 * r && extra < 3 * p {
            extra += (w - extra - 2 * r - low).max(p / 2) + 8;
            continue;
        }
        let wi = w as i64;
        return Ok((norm(sn, -wi, p), norm(cs, -wi, p)));
    }
}

pub fn atan(x: &Mp, p: u64) -> R {
    if x.is_zero() {
        return Ok(zero());
    }
    if x.mag() > 1 {
        // atan x = +-pi/2 - atan(1/x)
        let h = pi(p + 8).ldexp(-1);
        return Ok(sub(&if x.is_neg() { h.neg() } else { h }, &atan(&div(&int(1), x, p + 16)?, p + 8)?, p));
    }
    let small = (-x.mag()).max(0) as u64;
    if small > p / 2 + 8 {
        return Ok(x.round(p)); // the next term is x^3 / 3
    }
    let w = p + 24 + small;
    let mut y = if small > 500 { x.round(w) } else { from_f64(x.to_f64().atan()) };
    // y + z - z^3 / 3 with z = tan(atan x - y): five times the digits at each step
    let mut bits = 48u64;
    while bits < w {
        bits = (5 * bits).min(w);
        let q = bits + 16;
        let (s, c) = sin_cos(&y, q)?;
        let z = div(&sub(&mul(x, &c, q), &s, q), &add(&c, &mul(x, &s, q), q), q)?;
        let z3 = div(&mul(&mul(&z, &z, q), &z, q), &int(3), q)?;
        y = add(&y, &sub(&z, &z3, q), q);
    }
    Ok(y.round(p))
}

/// x^y: integer and half-integer y (|y| <= 512) by products and a square root
pub fn pow(x: &Mp, y: &Mp, p: u64) -> R {
    let t = y.ldexp(1);
    if t.mag() <= 11 && (t.e >= 0 || (&t.m & ((BigInt::one() << ((-t.e) as u64)) - BigInt::one())).is_zero()) {
        let n = t.fixed(0).to_i64().unwrap_or(0);
        let g = p + 16;
        let (b, k) = if n % 2 == 0 { (x.round(g), n / 2) } else { (sqrt(x, g)?, n) };
        let (mut b, mut k2, mut acc) = (b, k.unsigned_abs(), int(1));
        while k2 > 0 {
            if k2 & 1 == 1 {
                acc = mul(&acc, &b, g);
            }
            k2 >>= 1;
            if k2 > 0 {
                b = mul(&b, &b, g);
            }
        }
        return if k < 0 { div(&int(1), &acc, p) } else { Ok(acc.round(p)) };
    }
    if x.is_zero() && !y.is_neg() {
        return Ok(zero());
    }
    let g = p + 32 + y.mag().max(0) as u64 + 16;
    exp(&mul(y, &log(x, g)?, g), p)
}

/// the arithmetic-geometric mean of 1 and sqrt(m1), and sum 2^(n-1) c_n^2
fn agm(m1: &Mp, w: u64) -> Result<(Mp, Mp), Fail> {
    if m1.is_zero() || m1.is_neg() {
        return Err(Fail::Domain("elliptic"));
    }
    let (mut a, mut b) = (int(1), sqrt(m1, w)?);
    let mut s = sub(&int(1), m1, w).ldexp(-1);
    for n in 0..200 {
        let c = sub(&a, &b, w).ldexp(-1);
        let a1 = add(&a, &b, w).ldexp(-1);
        s = add(&s, &mul(&c, &c, w).ldexp(n), w);
        if c.is_zero() || c.mag() < a1.mag() - (w as i64) / 2 - 8 {
            return Ok((a1, s));
        }
        b = sqrt(&mul(&a, &b, w), w)?;
        a = a1;
    }
    Err(Fail::NoConvergence)
}
/// K, E and Pi(n | m) at m = 1 - m1
pub fn ell_k(m1: &Mp, p: u64) -> R {
    let w = p + 32;
    div(&pi(w), &agm(m1, w)?.0.ldexp(1), p)
}
pub fn ell_e(m1: &Mp, p: u64) -> R {
    if m1.is_zero() {
        return Ok(int(1));
    }
    let w = p + 32;
    let (a, s) = agm(m1, w)?;
    Ok(mul(&div(&pi(w), &a.ldexp(1), w)?, &sub(&int(1), &s, w), p))
}
pub fn ell_pi(n: &Mp, m1: &Mp, p: u64) -> R {
    let w = p + 32 + 2 * n.mag().max(0) as u64;
    let n1 = sub(&int(1), n, w);
    if n1.is_zero() || n1.is_neg() || m1.is_zero() || m1.is_neg() {
        return Err(Fail::Domain("elliptic"));
    }
    let (mut a, mut g, mut pn) = (int(1), sqrt(m1, w)?, sqrt(&n1, w)?);
    let (mut q, mut s) = (int(1), zero());
    for _ in 0..400 {
        s = add(&s, &q, w);
        let (ag, p2) = (mul(&a, &g, w), mul(&pn, &pn, w));
        let sum = add(&p2, &ag, w);
        let q1 = mul(&q, &div(&sub(&p2, &ag, w), &sum, w)?, w).ldexp(-1);
        let d = sub(&a, &g, w);
        if q1.mag() < -(w as i64) - 8 && d.mag() < a.mag() - w as i64 + 8 {
            let t = add(&int(2), &mul(&div(n, &n1, w)?, &s, w), w);
            return div(&mul(&pi(w), &t, w), &a.ldexp(2), p);
        }
        a = add(&a, &g, w).ldexp(-1);
        g = sqrt(&ag, w)?;
        pn = div(&sum, &pn.ldexp(1), w)?;
        q = q1;
    }
    Err(Fail::NoConvergence)
}

/// 2F1(a, b; c; z), |z| < 1, by its series; stops when the terms left cannot matter
pub fn hyp2f1(a: &Mp, b: &Mp, c: &Mp, z: &Mp, p: u64) -> R {
    if z.is_zero() {
        return Ok(int(1));
    }
    let az = z.to_f64().abs();
    if az >= 1.0 || az.is_nan() {
        return Err(Fail::Domain("hyp2f1"));
    }
    let w = p + 64;
    let tail = (-(1.0 - az).log2()).max(0.0) as i64 + 4;
    let (mut t, mut s) = (int(1), int(1));
    for j in 0..4_000_000i64 {
        let jm = int(j);
        let num = mul(&mul(&add(a, &jm, w), &add(b, &jm, w), w), z, w);
        t = div(&mul(&t, &num, w), &mul(&add(c, &jm, w), &int(j + 1), w), w)?;
        if t.is_zero() {
            return Ok(s.round(p));
        }
        s = add(&s, &t, w);
        let ratio = num.to_f64().abs() / ((c.to_f64() + j as f64) * (j + 1) as f64).abs();
        if ratio < 1.0 && t.mag() + tail < s.mag() - p as i64 - 8 {
            return Ok(s.round(p));
        }
    }
    Err(Fail::NoConvergence)
}

/// A program: operations on a stack, in postfix order
#[derive(Clone, Debug)]
pub enum Op {
    Const(Mp),
    /// a rational constant, rounded at the working precision
    Rat(BigInt, BigInt),
    Load(usize),
    /// the top of the stack kept as a slot (and removed)
    Store(usize),
    Add,
    Sub,
    Mul,
    Div,
    Pow,
    Neg,
    Sqrt,
    Exp,
    Log,
    Sin,
    Cos,
    Pi,
    EllK,
    EllE,
    EllPi,
    /// the same with 1 - m on the stack
    EllKc,
    EllEc,
    EllPic,
    Hyp2f1,
    Atan,
}

pub fn run(prog: &[Op], slots: &mut [Mp], p: u64) -> R {
    let mut st: Vec<Mp> = Vec::with_capacity(16);
    macro_rules! pop {
        () => {
            st.pop().ok_or(Fail::Program)?
        };
    }
    for op in prog {
        let v = match op {
            Op::Const(x) => x.round(p),
            Op::Rat(n, d) => div(&Mp { m: n.clone(), e: 0 }, &Mp { m: d.clone(), e: 0 }, p)?,
            Op::Load(i) => slots.get(*i).ok_or(Fail::Program)?.clone(),
            Op::Store(i) => {
                let x = pop!();
                *slots.get_mut(*i).ok_or(Fail::Program)? = x;
                continue;
            }
            Op::Pi => pi(p),
            Op::Add | Op::Sub | Op::Mul | Op::Div | Op::Pow | Op::EllPi | Op::EllPic => {
                let (b, a) = (pop!(), pop!());
                match op {
                    Op::Add => add(&a, &b, p),
                    Op::Sub => sub(&a, &b, p),
                    Op::Mul => mul(&a, &b, p),
                    Op::Div => div(&a, &b, p)?,
                    Op::Pow => pow(&a, &b, p)?,
                    Op::EllPi => ell_pi(&a, &sub(&int(1), &b, p + 32), p)?,
                    _ => ell_pi(&a, &b, p)?,
                }
            }
            Op::Hyp2f1 => {
                let (z, c, b, a) = (pop!(), pop!(), pop!(), pop!());
                hyp2f1(&a, &b, &c, &z, p)?
            }
            _ => {
                let a = pop!();
                match op {
                    Op::Neg => a.neg(),
                    Op::Sqrt => sqrt(&a, p)?,
                    Op::Exp => exp(&a, p)?,
                    Op::Log => log(&a, p)?,
                    Op::Sin => sin_cos(&a, p)?.0,
                    Op::Cos => sin_cos(&a, p)?.1,
                    Op::Atan => atan(&a, p)?,
                    Op::EllK => ell_k(&sub(&int(1), &a, p + 32), p)?,
                    Op::EllE => ell_e(&sub(&int(1), &a, p + 32), p)?,
                    Op::EllKc => ell_k(&a, p)?,
                    _ => ell_e(&a, p)?,
                }
            }
        };
        if v.e.abs() > MAX_EXP {
            return Err(Fail::Domain("exponent"));
        }
        st.push(v);
    }
    let r = pop!();
    if st.is_empty() { Ok(r) } else { Err(Fail::Program) }
}

pub struct Quad<'a> {
    pub prog: &'a [Op],
    /// the values of the slots; slot 0 is the variable of integration
    pub slots: Vec<Mp>,
    pub p: u64,
    pub max_level: u32,
    pub threads: usize,
    pub cancel: &'a (dyn Fn() -> bool + Sync),
}

/// the two points of a node and their weight; None beyond the cut
type Node = Option<(Mp, Mp, Mp)>;
type NodeAt<'a> = dyn Fn(&Mp) -> Result<Node, Fail> + 'a;

/// One node: the two points at end -+ distance and their common weight without the step; None beyond the cut
fn node(u: &Mp, lo: &Mp, hi: &Mp, h2: &Mp, pi2: &Mp, cut: &Mp, w: u64) -> Result<Node, Fail> {
    let eu = exp(u, w)?;
    let iu = div(&int(1), &eu, w)?;
    let (sinh, cosh) = (sub(&eu, &iu, w).ldexp(-1), add(&eu, &iu, w).ldexp(-1));
    let ev = exp(&mul(pi2, &sinh, w), w)?;
    let inv = div(&int(1), &ev, w)?;
    let ch = add(&ev, &inv, w);
    let dist = div(&mul(h2, &inv.ldexp(1), w), &ch, w)?;
    if cmp(&dist, cut).is_lt() {
        return Ok(None);
    }
    let wt = div(&mul(&mul(h2, pi2, w), &cosh.ldexp(2), w), &mul(&ch, &ch, w), w)?;
    Ok(Some((sub(hi, &dist, w), add(lo, &dist, w), wt)))
}

impl Quad<'_> {
    fn value(&self, x: Mp, w: u64) -> R {
        let mut s = self.slots.clone();
        *s.get_mut(0).ok_or(Fail::Program)? = x;
        run(self.prog, &mut s, w)
    }
    /// sum of w f over the nodes u = k 2^-l, k = 1, 1 + step, .. on both sides
    fn level(&self, l: u32, step: i64, g: &NodeAt, w: u64) -> R {
        let mut nodes = vec![];
        let mut k = 1i64;
        while let Some(n) = g(&int(k).ldexp(-(l as i64)))? {
            nodes.push(n);
            k += step;
        }
        let one = |n: &(Mp, Mp, Mp)| -> R {
            if (self.cancel)() {
                return Err(Fail::Cancelled);
            }
            Ok(mul(&add(&self.value(n.0.clone(), w)?, &self.value(n.1.clone(), w)?, w), &n.2, w))
        };
        // the terms in parallel, their sum in order: the result does not depend on the number of threads
        let t = self.threads.clamp(1, nodes.len().max(1));
        let terms: Vec<R> = if t == 1 {
            nodes.iter().map(one).collect()
        } else {
            let size = nodes.len().div_ceil(t);
            std::thread::scope(|sc| {
                let hs: Vec<_> = nodes.chunks(size).map(|c| sc.spawn(|| c.iter().map(one).collect::<Vec<R>>())).collect();
                hs.into_iter().flat_map(|h| h.join().unwrap_or_else(|_| vec![Err(Fail::Program)])).collect()
            })
        };
        let mut s = zero();
        for v in terms {
            s = add(&s, &v?, w);
        }
        Ok(s)
    }
    /// pq_quad's piece/7 with ends = 2
    pub fn piece(&self, lo: &Mp, hi: &Mp, w: u64) -> R {
        let p = self.p;
        let (c, len) = (add(lo, hi, w).ldexp(-1), sub(hi, lo, w));
        let (h2, pi2, cut) = (len.ldexp(-1), pi(w).ldexp(-1), len.ldexp(-(2 * p as i64 + 48)));
        let g = |u: &Mp| node(u, lo, hi, &h2, &pi2, &cut, w);
        let mut prev = add(&mul(&self.value(c, w)?, &mul(&h2, &pi2, w), w), &self.level(0, 1, &g, w)?, w);
        for l in 1..=self.max_level {
            let sum = add(&prev, &self.level(l, 2, &g, w)?, w);
            let (pv, sv) = (prev.ldexp(-(l as i64 - 1)), sum.ldexp(-(l as i64)));
            let d = sub(&sv, &pv, w);
            let scale = sv.mag().max(0);
            if l >= 3 && (d.is_zero() || d.mag() <= scale - p as i64 - 4) {
                return Ok(sv);
            }
            prev = sum;
        }
        Err(Fail::NoConvergence)
    }
    /// over the pieces between consecutive points (increasing)
    pub fn integrate(&self, pts: &[Mp]) -> R {
        let w = 2 * self.p + 96;
        let mut s = zero();
        for i in 1..pts.len() {
            let (a, b) = (&pts[i - 1], &pts[i]);
            let short = (a.mag().max(b.mag()) - sub(b, a, w).mag()).max(0) as u64;
            s = add(&s, &self.piece(a, b, w + short)?, w);
        }
        Ok(s.round(self.p))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn close(a: &Mp, b: &Mp, bits: i64) -> bool {
        let d = sub(a, b, 600);
        d.is_zero() || d.mag() < b.mag().max(-600) - bits
    }
    fn rat(n: i64, d: i64, p: u64) -> Mp {
        div(&int(n), &int(d), p).unwrap()
    }
    #[test]
    fn inverse_functions_and_identities() {
        for p in [64u64, 150, 400, 1000] {
            for (n, d) in [(1, 3), (7, 5), (-9, 4), (1000, 7), (1, 1 << 40), (-123_457, 1000)] {
                let x = rat(n, d, p + 40);
                let ex = exp(&x, p + 40 + x.mag().max(0) as u64).unwrap();
                assert!(close(&log(&ex, p + 40).unwrap(), &x, p as i64), "log exp {n}/{d} at {p}");
                let (s, c) = sin_cos(&x, p + 20).unwrap();
                assert!(close(&add(&mul(&s, &s, p + 40), &mul(&c, &c, p + 40), p + 40), &int(1), p as i64), "{n}/{d} at {p}");
                let (s2, _) = sin_cos(&x.ldexp(1), p + 20).unwrap();
                assert!(close(&mul(&s, &c, p + 40).ldexp(1), &s2, p as i64 - 4), "sin 2x {n}/{d} at {p}");
            }
            // relative accuracy next to a zero of the sine, and of the logarithm
            let (s, _) = sin_cos(&pi(p), p).unwrap();
            assert!(close(&s, &sub(&pi(2 * p + 40), &pi(p), 2 * p + 40), p as i64 - 8), "sin near pi at {p}");
            let h = int(1).ldexp(-90);
            let l = log(&add(&int(1), &h, 200), p).unwrap();
            assert!(close(&l, &sub(&h, &h.ldexp(-91), 400), 60), "log near 1 at {p}");
            let y = rat(5, 2, p);
            let x = rat(3, 7, p + 40);
            assert!(close(&pow(&x, &y, p).unwrap(), &exp(&mul(&y, &log(&x, p + 40).unwrap(), p + 40), p).unwrap(), p as i64 - 6));
        }
    }
    #[test]
    fn legendre_and_hypergeometric() {
        let p = 300;
        let (m, m1) = (rat(2, 7, p + 40), rat(5, 7, p + 40));
        let f = |g: fn(&Mp, u64) -> R, x: &Mp| g(x, p + 20).unwrap();
        let (k, e, k1, e1) = (f(ell_k, &m1), f(ell_e, &m1), f(ell_k, &m), f(ell_e, &m));
        let l = sub(&add(&mul(&e, &k1, p), &mul(&e1, &k, p), p), &mul(&k, &k1, p), p);
        assert!(close(&l, &pi(p).ldexp(-1), 290));
        let h = int(1).ldexp(-1);
        let hy = hyp2f1(&h, &h, &int(1), &m, p).unwrap();
        assert!(close(&mul(&hy, &pi(p), p).ldexp(-1), &k, 290));
        assert!(close(&ell_pi(&zero(), &m1, p).unwrap(), &k, 290));
        // Pi(n | 0) = pi / (2 sqrt(1 - n))
        let n = rat(-9, 1, p);
        assert!(close(&ell_pi(&n, &int(1), p).unwrap(), &div(&pi(p).ldexp(-1), &sqrt(&int(10), p).unwrap(), p).unwrap(), 290));
    }
    #[test]
    fn quadrature_with_end_singularities() {
        // int_0^1 dx / sqrt(x (1 - x)) = pi, on 1 and 3 threads
        let prog = [Op::Const(int(1)), Op::Load(0), Op::Const(int(1)), Op::Load(0), Op::Sub, Op::Mul, Op::Sqrt, Op::Div];
        let never = || false;
        let r: Vec<Mp> = [1, 3]
            .iter()
            .map(|&t| {
                let q = Quad { prog: &prog, slots: vec![zero()], p: 150, max_level: 14, threads: t, cancel: &never };
                q.integrate(&[zero(), rat(1, 3, 400), int(1)]).unwrap()
            })
            .collect();
        assert!(close(&r[0], &pi(200), 145));
        assert_eq!((&r[0].m, r[0].e), (&r[1].m, r[1].e));
    }
}
