//! p p -> gamma, Z -> l- l+ of longitudinally polarized protons with one-loop electroweak corrections: the loop of pq_dy_zpol.erl. As zpp.rs, but with the
//! helicities of quark and antiquark apart. Three sums: without polarization; the first proton polarized, that is half the difference of its helicities + and -;
//! both polarized, half the difference of equal and opposite helicities. All are averaged over what is not polarized.
#![allow(clippy::needless_range_loop)] // the indices are those of the formulas
use crate::eehard::V4;
use crate::gq::{self, beam2, densities, mass, neutral};
use crate::ncpair;
use crate::topline::dot;
use crate::zpp::{one_pair, table};
use std::f64::consts::PI;

pub struct Par {
    /// gq's parameters. The densities are those without polarization and then, in the same order, the differences of the helicities
    pub g: gq::Par,
    /// limits and bins of the histograms: rapidity of the pair, pseudorapidity of l+ and of l-, all with their sign (+ along the first proton)
    pub hist: [[f64; 2]; 3],
    pub bins: [usize; 3],
    /// least photon energy over sqrt(s) / 2
    pub cut: f64,
    /// ln sqrt(s); for up quarks of helicity - 1 and 1, then down quarks: corrections as in zpp.rs, in parts of the lowest order of this helicity
    pub le: Vec<f64>,
    pub weak: Vec<Vec<Vec<f64>>>,
    pub between: Vec<Vec<Vec<f64>>>,
}

/// lowest order, weak, photons, changed densities; each for the three sums: total and histograms
pub type Out = [[Vec<f64>; 3]; 4];

/// weight of the helicities of quark and antiquark
type Spins = [[f64; 2]; 2];
const SIGN: [f64; 2] = [-1.0, 1.0];

pub fn sum(p: &Par, x: &mut [f64; 8], n: u64) -> Out {
    let g = (0..60).fold(1.1f64, |g, _| (1.0 + g).powf(1.0 / 9.0));
    let a: [f64; 8] = std::array::from_fn(|j| g.powf(-(j as f64 + 1.0)));
    let mut o: Out = std::array::from_fn(|_| std::array::from_fn(|_| vec![0.0; 1 + p.bins.iter().sum::<usize>()]));
    for _ in 0..n {
        for j in 0..8 {
            let y = x[j] + a[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        for peak in [true, false] {
            if let Some((s, w)) = mass(&p.g, x[0], peak) {
                pair(p, s, w, x, &mut o);
                for channel in 0..4 {
                    photon(p, s, w, x, channel, &mut o[2]);
                }
            }
        }
    }
    o
}

/// the three sums for the quark in the first and in the second proton: a, b are the densities of the first and second proton
fn three(q: &(usize, usize, f64, usize), a: &[f64], b: &[f64], m: &Spins) -> [[f64; 2]; 3] {
    let (i, j, v, d) = (q.0, q.1, q.2, a.len() / 2);
    let all = |f: &dyn Fn(usize, usize) -> f64| v * (0..4).map(|h| f(h / 2, h % 2) * m[h / 2][h % 2]).sum::<f64>();
    let (none, quark, anti, both) = (all(&|_, _| 1.0), all(&|h, _| SIGN[h]), all(&|_, k| SIGN[k]), all(&|h, k| SIGN[h] * SIGN[k]));
    [[none * a[i] * b[j], none * a[j] * b[i]], [quark * a[d + i] * b[j], anti * a[d + j] * b[i]], [both * a[d + i] * b[d + j], both * a[d + j] * b[d + i]]]
}

fn add(o: &mut [[f64; 2]; 3], x: [[f64; 2]; 3]) {
    for (o, x) in o.iter_mut().zip(x) {
        o[0] += x[0];
        o[1] += x[1];
    }
}

/// l+ and l- in the partons' system, where the quark is along + z, and the system's rapidity
fn put(p: &Par, h: &mut [Vec<f64>; 3], l: &V4, n: &V4, y: f64, w: &[[f64; 2]; 3]) {
    let (g, a, b) = (&p.g, l[1].hypot(l[2]), n[1].hypot(n[2]));
    if a < g.pt[0] || b < g.pt[1] || !w.iter().flatten().sum::<f64>().is_finite() {
        return;
    }
    let q: V4 = std::array::from_fn(|i| l[i] + n[i]);
    if dot(&q, &q) < g.mass * g.mass {
        return;
    }
    let (ea, eb, r) = ((l[3] / a).asinh(), (n[3] / b).asinh(), 0.5 * ((q[0] + q[3]) / (q[0] - q[3])).ln());
    for (side, sg) in [1.0, -1.0].into_iter().enumerate() {
        let v = [sg * r + y, sg * ea + y, sg * eb + y];
        if v[1].abs() >= g.eta[0] || v[2].abs() >= g.eta[1] {
            continue;
        }
        let mut at = [Some(0), None, None, None];
        let mut first = 1;
        for i in 0..3 {
            let x = (v[i] - p.hist[i][0]) / (p.hist[i][1] - p.hist[i][0]) * p.bins[i] as f64;
            if x >= 0.0 && x < p.bins[i] as f64 {
                at[1 + i] = Some(first + x as usize);
            }
            first += p.bins[i];
        }
        for (h, w) in h.iter_mut().zip(w) {
            for i in at.into_iter().flatten() {
                h[i] += w[side];
            }
        }
    }
}

fn pair(p: &Par, s: f64, ws: f64, u: &[f64; 8], o: &mut Out) {
    let g = &p.g;
    let tau = s / (g.energy * g.energy);
    let ym = -tau.ln() / 2.0;
    let y = ym * (2.0 * u[1] - 1.0);
    let (x1, x2) = (tau.sqrt() * y.exp(), tau.sqrt() * (-y).exp());
    let cm = (1.0 - 4.0 * g.pt[0].max(g.pt[1]).powi(2) / s).max(0.0).sqrt();
    if cm == 0.0 {
        return;
    }
    let (a, b, da, db) = (densities(g, &g.pdf, x1, s), beam2(g, &g.pdf, x2, s), densities(g, &g.change, x1, s), beam2(g, &g.change, x2, s));
    let rs = s.sqrt();
    // cosine of l+ to the quark
    let z = 2.0 * u[2] - 1.0;
    let c = cm * z;
    let t = (1.0 - c * c).max(0.0).sqrt();
    let (l, n) = ([rs / 2.0, rs / 2.0 * t, 0.0, rs / 2.0 * c], [rs / 2.0, -rs / 2.0 * t, 0.0, -rs / 2.0 * c]);
    let mut m: [[Spins; 3]; 2] = [[[[0.0; 2]; 2]; 3]; 2];
    for class in 0..2 {
        let q = neutral(g, class);
        for h in 0..2 {
            let n = |j| { let a = q.exchange(s, h, j); a.0 * a.0 + a.1 * a.1 };
            let r = ws / s * 2.0 * ym * 2.0 * cm * g.norm * s * 3.0 / 8.0 * (n(h) * (1.0 - c) * (1.0 - c) + n(1 - h) * (1.0 + c) * (1.0 + c));
            let (we, be) = (table(&p.le, &p.weak[2 * class + h], s, z), table(&p.le, &p.between[2 * class + h], s, z));
            m[class][0][h][1 - h] = r;
            m[class][1][h][1 - h] = r * we;
            m[class][2][h][1 - h] = r * (be + q.q[0] * q.q[0] * one_pair(s, g.mq, p.cut) + q.q[1] * q.q[1] * one_pair(s, g.ml, p.cut));
        }
    }
    let mut w = [[[0.0; 2]; 3]; 4];
    for q in &g.pairs {
        for k in 0..3 {
            add(&mut w[k], three(q, &a, &b, &m[q.3][k]));
        }
        add(&mut w[3], three(q, &da, &b, &m[q.3][0]));
        add(&mut w[3], three(q, &a, &db, &m[q.3][0]));
    }
    for (o, w) in o.iter_mut().zip(&w) {
        put(p, o, &l, &n, y, w);
    }
}

fn photon(p: &Par, s: f64, ws: f64, u: &[f64; 8], channel: usize, o: &mut [Vec<f64>; 3]) {
    let g = &p.g;
    let with = |class| ncpair::Par { s, cut: p.cut * s.sqrt() / 2.0, pair: g.mass, ..neutral(g, class) };
    let par = [with(0), with(1)];
    let Some((w, s1, q, l, k)) = ncpair::event(&par[0], &[u[3], u[4], u[5], u[6], u[7]], channel) else { return };
    let (plus, minus) = (l[1], l[0]);
    if plus[1].hypot(plus[2]) < g.pt[0] || minus[1].hypot(minus[2]) < g.pt[1] {
        return;
    }
    let tau = s / (g.energy * g.energy);
    let ym = -tau.ln() / 2.0;
    let y = ym * (2.0 * u[1] - 1.0);
    // the scale is the mass of the leptons
    let (a, b) = (densities(g, &g.pdf, tau.sqrt() * y.exp(), s1), beam2(g, &g.pdf, tau.sqrt() * (-y).exp(), s1));
    let r = ws / s * 2.0 * ym * g.norm * w * 16.0 * PI * PI * 3.0 / (4.0 * s);
    let m = [0, 1].map(|c| ncpair::by_quarks(&par[c], s1, &q, &l, &k).map(|x| x.map(|v| v * r)));
    let mut v = [[0.0; 2]; 3];
    for q in &g.pairs {
        add(&mut v, three(q, &a, &b, &m[q.3]));
    }
    put(p, o, &plus, &minus, y, &v);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn par() -> ncpair::Par {
        ncpair::Par { s: 1.0e4, m: [0.05, 0.1], mz: 91.2, gz: 2.5, q: [2.0 / 3.0, -1.0], c: [-2.0 / 3.0, 0.8, -0.35, -0.6, 0.5], cut: 0.5, pair: 50.0 }
    }

    /// the helicities add up to the sum of all, and equal ones need a mass
    #[test]
    fn helicities() {
        for channel in 0..4 {
            let (_, s1, q, l, k) = ncpair::event(&par(), &[0.3, 0.4, 0.6, 0.2, 0.7], channel).unwrap();
            let m = ncpair::by_quarks(&par(), s1, &q, &l, &k);
            let all = ncpair::squared(&par(), s1, &q, &l, &k);
            assert!(((m[0][0] + m[0][1] + m[1][0] + m[1][1]) / all - 1.0).abs() < 1.0e-12);
            assert!((m[0][0] + m[1][1]) / all < 1.0e-3, "{m:?}");
        }
    }

    /// a soft photon leaves the ratio of the helicities as in the lowest order
    #[test]
    fn soft() {
        let p = ncpair::Par { cut: 1.0e-4, ..par() };
        let (_, s1, q, l, k) = ncpair::event(&p, &[0.001, 0.4, 0.6, 0.2, 0.7], 0).unwrap();
        let m = ncpair::by_quarks(&p, s1, &q, &l, &k);
        let c = -l[0][3] / l[0][0];
        let r = [0, 1].map(|h| {
            let n = |j| { let a = p.exchange(s1, h, j); a.0 * a.0 + a.1 * a.1 };
            n(h) * (1.0 - c) * (1.0 - c) + n(1 - h) * (1.0 + c) * (1.0 + c)
        });
        assert!((m[0][1] / m[1][0] / (r[0] / r[1]) - 1.0).abs() < 1.0e-3, "{} {}", m[0][1] / m[1][0], r[0] / r[1]);
    }
}
