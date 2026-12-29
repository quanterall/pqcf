//! Z -> l- l+ f- f+ at rest, one pair from a virtual photon of the other one: the loop of pq_pair_emission.erl. All masses are kept; both leptons couple to
//! the Z in the same way. Exact lowest order, one photon's source only, or the factorized form of arXiv:1706.05571. Relative to Z -> l- l+.
use crate::eehard::{Leg, Sp, V4, boost, current, propagate, slash, spinor};
use crate::topline::{dot, kallen, two_sides};
use std::f64::consts::PI;

#[derive(Clone, Copy, PartialEq)]
pub enum Kind {
    /// both pairs radiate
    Exact,
    /// only the first pair radiates
    First,
    /// four equal leptons
    Equal,
    /// the factorized form; the number is its parameter a
    Factor(f64),
}

pub struct Par {
    pub m: f64,
    /// mass of the first and of the second pair's leptons
    pub l: [f64; 2],
    /// couplings to the Z
    pub g: [f64; 2],
    pub alpha: f64,
    pub kind: Kind,
    /// greatest energy of the second pair, for Kind::First and Kind::Factor
    pub energy: f64,
    pub bins: usize,
}

/// of l-, l+, f-, f+ in this order, over M^2: masses^2 of l- l+, f- f+, l- l+ f+, l+ f- f+, l+ f-, l+ f+
const SETS: [&[usize]; 6] = [&[0, 1], &[2, 3], &[0, 1, 3], &[1, 2, 3], &[1, 2], &[1, 3]];

type J = [[f64; 8]; 2];

fn line(minus: &Sp, plus: &Sp) -> [f64; 8] {
    let c = current(minus, plus);
    std::array::from_fn(|i| c[0][i] + c[1][i])
}

/// the pair's two currents, left and right, with a virtual photon of polarization e, momentum q and mass^2 k
fn emitting(p: [&V4; 2], s: [&Sp; 2], m: f64, q: &V4, k: f64, e: &V4) -> J {
    let sum = |p: &V4, x: f64| -> V4 { std::array::from_fn(|i| x * (p[i] + q[i])) };
    let a = current(s[0], &propagate(&sum(p[1], -1.0), m, 2.0 * dot(p[1], q) + k, &slash(e, 1.0, 1.0, s[1])));
    let b = current(&propagate(&sum(p[0], 1.0), m, 2.0 * dot(p[0], q) + k, &slash(e, 1.0, 1.0, s[0])), s[1]);
    std::array::from_fn(|h| std::array::from_fn(|i| a[h][i] + b[h][i]))
}

/// amplitudes for the helicities (l-, l+, f-, f+) as bits and the Z along x, y, z: the first pair radiates the second
fn radiate(p: [&V4; 4], s: &[[Sp; 2]; 4], g: &[f64; 2], m: f64, at: [usize; 4], o: &mut [[(f64, f64); 3]; 16], sign: f64) {
    let q: V4 = std::array::from_fn(|i| p[2][i] + p[3][i]);
    let k = dot(&q, &q);
    for h in 0..4 {
        let c = line(&s[2][h / 2], &s[3][h % 2]);
        let (re, im): (V4, V4) = (std::array::from_fn(|i| c[2 * i]), std::array::from_fn(|i| c[2 * i + 1]));
        for n in 0..4 {
            let f = |e: &V4| emitting([p[0], p[1]], [&s[0][n / 2], &s[1][n % 2]], m, &q, k, e);
            let (x, y) = (f(&re), f(&im));
            let bit = ((n / 2) << at[0]) | ((n % 2) << at[1]) | ((h / 2) << at[2]) | ((h % 2) << at[3]);
            for j in 0..3 {
                for (c, gc) in g.iter().enumerate() {
                    let i = 2 * (j + 1);
                    o[bit][j].0 += sign * gc / k * (x[c][i] - y[c][i + 1]);
                    o[bit][j].1 += sign * gc / k * (x[c][i + 1] + y[c][i]);
                }
            }
        }
    }
}

fn spinors(p: &[V4; 4], m: [f64; 4]) -> [[Sp; 2]; 4] {
    std::array::from_fn(|i| std::array::from_fn(|h| spinor(if i % 2 == 0 { Leg::Out } else { Leg::AntiOut }, &p[i], m[i], h)))
}

/// sum over all helicities, without e^4; l-, l+, f-, f+
pub fn squared(p: &[V4; 4], par: &Par) -> f64 {
    let [a, b] = par.l;
    if let Kind::Factor(x) = par.kind {
        return factor(p, x) * born(par);
    }
    let s = spinors(p, [a, a, b, b]);
    let mut o = [[(0.0, 0.0); 3]; 16];
    radiate([&p[0], &p[1], &p[2], &p[3]], &s, &par.g, a, [0, 1, 2, 3], &mut o, 1.0);
    if par.kind != Kind::First {
        radiate([&p[2], &p[3], &p[0], &p[1]], &[s[2], s[3], s[0], s[1]], &par.g, b, [2, 3, 0, 1], &mut o, 1.0);
    }
    if par.kind == Kind::Equal {
        // l+ and f+ exchanged
        radiate([&p[0], &p[3], &p[2], &p[1]], &[s[0], s[3], s[2], s[1]], &par.g, a, [0, 3, 2, 1], &mut o, -1.0);
        radiate([&p[2], &p[1], &p[0], &p[3]], &[s[2], s[1], s[0], s[3]], &par.g, a, [2, 1, 0, 3], &mut o, -1.0);
    }
    o.iter().flatten().map(|z| z.0 * z.0 + z.1 * z.1).sum::<f64>() * if par.kind == Kind::Equal { 0.25 } else { 1.0 }
}

/// the square of the currents 2 p / (2 p.q) with the second pair's tensor, sum over its helicities: for a = 0 without recoil
fn factor(p: &[V4; 4], a: f64) -> f64 {
    let q: V4 = std::array::from_fn(|i| p[2][i] + p[3][i]);
    let k = dot(&q, &q);
    let part = |v: &V4| -> V4 { std::array::from_fn(|i| (2.0 * v[i] - a * q[i]) / (a * k - 2.0 * dot(v, &q))) };
    let (x, y) = (part(&p[0]), part(&p[1]));
    let s: V4 = std::array::from_fn(|i| x[i] - y[i]);
    // sum of (S.J)(S.J)^* = 4 (2 S.q1 S.q2 - S^2 k / 2)
    4.0 * (2.0 * dot(&s, &p[2]) * dot(&s, &p[3]) - dot(&s, &s) * k / 2.0) / (k * k)
}

/// sum over helicities for Z -> l- l+
pub fn born(par: &Par) -> f64 {
    let (e, m) = (par.m / 2.0, par.l[0]);
    let q = (e * e - m * m).sqrt();
    let (a, b) = ([e, 0.0, 0.0, q], [e, 0.0, 0.0, -q]);
    let mut o = 0.0;
    for h in 0..4 {
        let c = current(&spinor(Leg::Out, &a, m, h / 2), &spinor(Leg::AntiOut, &b, m, h % 2));
        for j in 2..8 {
            o += (par.g[0] * c[0][j] + par.g[1] * c[1][j]).powi(2);
        }
    }
    o
}

/// a way to generate the event: a pair of mass^2 k from the pair of mass^2 v. The limits of k and of the photon's energy
struct Way {
    /// leptons -, + of the source and of the photon
    who: [usize; 4],
    ms: f64,
    mp: f64,
}

impl Way {
    fn limits(&self, m: f64, energy: f64) -> (f64, f64) {
        (4.0 * self.mp * self.mp, (m - 2.0 * self.ms).min(energy).powi(2))
    }
    fn top(&self, m: f64, k: f64, energy: f64) -> f64 {
        ((m * m + k - 4.0 * self.ms * self.ms) / (2.0 * m)).min(energy)
    }
    /// velocity in the denominators 2 p.q + k = (..) (1 -+ b cos)
    fn slope(&self, m: f64, v: f64, k: f64) -> f64 {
        let d = m * m - v - k;
        (1.0 - 4.0 * self.ms * self.ms / v).max(0.0).sqrt() * kallen(m * m, v, k) / (d + 2.0 * k)
    }
    /// density of the event over four-body phase space dk dv dcos (each angle over its range)
    fn density(&self, m: f64, energy: f64, p: &[V4; 4]) -> f64 {
        let w = self.who;
        let q: V4 = std::array::from_fn(|i| p[w[2]][i] + p[w[3]][i]);
        let r: V4 = std::array::from_fn(|i| p[w[0]][i] + p[w[1]][i]);
        let (k, v) = (dot(&q, &q), dot(&r, &r));
        let (k0, k1) = self.limits(m, energy);
        let (e, e1) = ((m * m + k - v) / (2.0 * m), self.top(m, k, energy));
        if k <= k0 || k >= k1 || e >= e1 || e <= k.sqrt() {
            return 0.0;
        }
        let b = self.slope(m, v, k);
        let d = dot(&p[w[0]], &q) - dot(&p[w[1]], &q);
        let bc = -d / ((m * m - v - k) / 2.0 + k);
        let dk = 1.0 / (k * (k1 / k0).ln());
        let dv = 1.0 / (2.0 * m * e * (e1 / k.sqrt()).ln());
        let dc = b / ((1.0 - bc * bc).max(1.0e-300) * 2.0 * b.atanh());
        dk * dv * dc / (kallen(m * m, v, k) / (m * m) * (1.0 - 4.0 * self.ms * self.ms / v).sqrt() * (1.0 - 4.0 * self.mp * self.mp / k).sqrt())
    }
    fn event(&self, m: f64, energy: f64, u: &[f64; 5]) -> Option<[V4; 4]> {
        let (k0, k1) = self.limits(m, energy);
        if k1 <= k0 {
            return None;
        }
        let k = k0 * (u[0] * (k1 / k0).ln()).exp();
        let e1 = self.top(m, k, energy);
        let e0 = k.sqrt();
        if e1 <= e0 {
            return None;
        }
        let e = e0 * (u[1] * (e1 / e0).ln()).exp();
        let v = m * m + k - 2.0 * m * e;
        if v <= 4.0 * self.ms * self.ms {
            return None;
        }
        let pq = (e * e - k).max(0.0).sqrt();
        let (c, _) = two_sides(self.slope(m, v, k), u[2]);
        let (q, r) = ([e, 0.0, 0.0, pq], [m - e, 0.0, 0.0, -pq]);
        let two = |t: &V4, s: f64, mm: f64, c: f64, ph: f64| -> [V4; 2] {
            let w = s.sqrt();
            let h = (s / 4.0 - mm * mm).max(0.0).sqrt();
            let t0 = h * (1.0 - c * c).max(0.0).sqrt();
            let x = [t0 * ph.cos(), t0 * ph.sin(), h * c];
            [boost(t, w, &[w / 2.0, x[0], x[1], x[2]]), boost(t, w, &[w / 2.0, -x[0], -x[1], -x[2]])]
        };
        let a = two(&r, v, self.ms, c, 2.0 * PI * u[3]);
        let b = two(&q, k, self.mp, 2.0 * u[4] - 1.0, 0.0);
        let mut p = [[0.0; 4]; 4];
        for (i, x) in self.who.into_iter().zip([a[0], a[1], b[0], b[1]]) {
            p[i] = x;
        }
        Some(p)
    }
}

/// n points: the probability relative to Z -> l- l+ and six histograms of SETS from 0 to 1; every value over n
pub fn sum(p: &Par, x: &mut [f64; 5], n: u64) -> Vec<f64> {
    let g = (0..60).fold(1.1f64, |g, _| (1.0 + g).powf(1.0 / 6.0));
    let step: [f64; 5] = std::array::from_fn(|j| g.powf(-(j as f64 + 1.0)));
    let way = |who, ms, mp| Way { who, ms, mp };
    let [a, b] = p.l;
    let mut ways = vec![way([0, 1, 2, 3], a, b)];
    if matches!(p.kind, Kind::Exact | Kind::Equal) {
        ways.push(way([2, 3, 0, 1], b, a));
    }
    if p.kind == Kind::Equal {
        ways.push(way([0, 3, 2, 1], a, a));
        ways.push(way([2, 1, 0, 3], a, a));
    }
    let m2 = p.m * p.m;
    // phase space: dk dv / (2 pi)^2 and three times lambda^(1/2) / (8 pi s) with dcos / 2; over that of two bodies; e^4
    let two = (1.0 - 4.0 * a * a / m2).sqrt() / (8.0 * PI);
    let norm = 1.0 / (4.0 * PI * PI) / (8.0 * PI).powi(3) / 2.0 / two * (4.0 * PI * p.alpha).powi(2) / born(p);
    let mut o = vec![0.0; 1 + 6 * p.bins];
    for _ in 0..n {
        for j in 0..5 {
            let y = x[j] + step[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        for w in &ways {
            let Some(e) = w.event(p.m, p.energy, x) else { continue };
            let d: f64 = ways.iter().map(|w| w.density(p.m, p.energy, &e)).sum();
            let r = norm * squared(&e, p) / d;
            if !r.is_finite() {
                continue;
            }
            o[0] += r;
            for (i, s) in SETS.iter().enumerate() {
                let t: V4 = std::array::from_fn(|j| s.iter().map(|k| e[*k][j]).sum());
                let z = (dot(&t, &t) / m2 * p.bins as f64).clamp(0.0, p.bins as f64 - 1.0) as usize;
                o[1 + i * p.bins + z] += r;
            }
        }
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    fn par(kind: Kind, l: [f64; 2]) -> Par {
        Par { m: 91.0, l, g: [-0.27, 0.23], alpha: 1.0 / 137.0, kind, energy: 1.0e3, bins: 10 }
    }

    /// the photon's current is conserved: a polarization along its momentum gives nothing
    #[test]
    fn conserved() {
        let w = Way { who: [0, 1, 2, 3], ms: 1.7, mp: 0.5 };
        let p = w.event(91.0, 1.0e3, &[0.6, 0.7, 0.3, 0.2, 0.8]).unwrap();
        let q: V4 = std::array::from_fn(|i| p[2][i] + p[3][i]);
        let s = spinors(&p, [1.7, 1.7, 0.5, 0.5]);
        let f = |e: &V4| emitting([&p[0], &p[1]], [&s[0][0], &s[1][1]], 1.7, &q, dot(&q, &q), e);
        let size = |j: J| j.iter().flatten().map(|x| x.abs()).fold(0.0, f64::max);
        assert!(size(f(&q)) < 1.0e-10 * size(f(&[1.0, 2.0, 3.0, 4.0])) * 100.0);
        let t: V4 = std::array::from_fn(|i| p.iter().map(|x| x[i]).sum());
        assert!((t[0] - 91.0).abs() < 1.0e-9 && t[3].abs() < 1.0e-9, "{t:?}");
    }

    /// slow pairs: the exact square and the factorized form agree
    #[test]
    fn soft() {
        let w = Way { who: [0, 1, 2, 3], ms: 5.0, mp: 0.001 };
        let p = w.event(91.0, 0.05, &[0.3, 0.5, 0.3, 0.2, 0.8]).unwrap();
        let v = |k| squared(&p, &par(k, [5.0, 0.001]));
        let (a, b) = (v(Kind::First), v(Kind::Factor(0.0)));
        assert!((a / b - 1.0).abs() < 1.0e-2, "{a} {b}");
    }

    /// far from the exchanged pairing the square of equal leptons is symmetric under l+ <-> f+
    #[test]
    fn symmetric() {
        let w = Way { who: [0, 1, 2, 3], ms: 1.7, mp: 1.7 };
        let p = w.event(91.0, 1.0e3, &[0.6, 0.7, 0.3, 0.2, 0.8]).unwrap();
        let (a, b) = (squared(&p, &par(Kind::Equal, [1.7; 2])), squared(&[p[0], p[3], p[2], p[1]], &par(Kind::Equal, [1.7; 2])));
        assert!((a / b - 1.0).abs() < 1.0e-9);
    }
}
