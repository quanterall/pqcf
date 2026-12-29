//! p p -> gamma, Z -> l- l+ with one-loop electroweak corrections, cuts and histograms: the loop of pq_dy_z.erl. Densities, cuts and histograms are those of gq.rs.
use crate::gq::{self, beam2, densities, mass, neutral, put};
use crate::ncpair;
use crate::wpp::four;
use std::f64::consts::PI;

pub struct Par {
    /// gq's parameters; change is what the quarks' collinear photons take from the densities
    pub g: gq::Par,
    /// least photon energy over sqrt(s) / 2
    pub cut: f64,
    /// ln sqrt(s); for up and down quarks and each sqrt(s): correction in parts of the lowest order at the Chebyshev nodes of the cosine over its greatest
    /// value; weak, and virtual and soft photons between the pairs
    pub le: Vec<f64>,
    pub weak: [Vec<Vec<f64>>; 2],
    pub between: [Vec<Vec<f64>>; 2],
}

/// lowest order; weak; all photons; lowest order with changed densities. Each: total and histograms, in pb; the third in units of alpha / (4 pi)
pub type Out = [Vec<f64>; 4];

/// barycentric formula at the Chebyshev nodes cos((j + 1/2) pi / n), cubic in the energy
fn table(le: &[f64], t: &[Vec<f64>], s: f64, z: f64) -> f64 {
    let n = t[0].len();
    let (mut a, mut b) = (0.0, 0.0);
    let x = s.ln() / 2.0;
    for j in 0..n {
        let an = (j as f64 + 0.5) * PI / n as f64;
        let d = z - an.cos();
        let w = if j % 2 == 0 { an.sin() } else { -an.sin() } / if d.abs() < 1.0e-14 { 1.0e-14 } else { d };
        a += w * four(le, x, |i| t[i][j]);
        b += w;
    }
    a / b
}

/// virtual and soft photons of one pair with the charge 1, in units of alpha / (4 pi)
pub fn one_pair(s: f64, m: f64, cut: f64) -> f64 {
    let l = (s / (m * m)).ln();
    4.0 * (2.0 * (l - 1.0) * cut.ln() + 1.5 * l + PI * PI / 3.0 - 2.0)
}

pub fn sum(p: &Par, x: &mut [f64; 8], n: u64) -> Out {
    let g = (0..60).fold(1.1f64, |g, _| (1.0 + g).powf(1.0 / 9.0));
    let a: [f64; 8] = std::array::from_fn(|j| g.powf(-(j as f64 + 1.0)));
    let mut o: Out = std::array::from_fn(|_| vec![0.0; 1 + p.g.bins.iter().sum::<usize>()]);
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

/// both orientations' products of densities for up and down quarks
fn luminosities(p: &gq::Par, a: &[f64], b: &[f64]) -> [[f64; 2]; 2] {
    let mut o = [[0.0; 2]; 2];
    for &(i, j, v, class) in &p.pairs {
        o[class][0] += v * a[i] * b[j];
        o[class][1] += v * a[j] * b[i];
    }
    o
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
    let (l0, l1, l2) = (luminosities(g, &a, &b), luminosities(g, &da, &b), luminosities(g, &a, &db));
    let rs = s.sqrt();
    // cosine of l+ to the quark
    let z = 2.0 * u[2] - 1.0;
    let c = cm * z;
    let t = (1.0 - c * c).max(0.0).sqrt();
    let (l, n) = ([rs / 2.0, rs / 2.0 * t, 0.0, rs / 2.0 * c], [rs / 2.0, -rs / 2.0 * t, 0.0, -rs / 2.0 * c]);
    for class in 0..2 {
        let q = neutral(g, class);
        let (e, d) = q.strengths(s);
        let r = ws / s * 2.0 * ym * 2.0 * cm * g.norm * s * 3.0 / 8.0 * (e * (1.0 - c) * (1.0 - c) + d * (1.0 + c) * (1.0 + c));
        let photons = table(&p.le, &p.between[class], s, z) + q.q[0] * q.q[0] * one_pair(s, g.mq, p.cut) + one_pair(s, g.ml, p.cut);
        for (h, v) in [(0, r), (1, r * table(&p.le, &p.weak[class], s, z)), (2, r * photons)] {
            put(g, &mut o[h], &l, &n, y, &l0[class].map(|x| x * v));
        }
        put(g, &mut o[3], &l, &n, y, &[r * (l1[class][0] + l2[class][0]), r * (l1[class][1] + l2[class][1])]);
    }
}

fn photon(p: &Par, s: f64, ws: f64, u: &[f64; 8], channel: usize, o: &mut [f64]) {
    let g = &p.g;
    let with = |class| ncpair::Par { s, cut: p.cut * s.sqrt() / 2.0, pair: g.mass, ..neutral(g, class) };
    let up = with(0);
    let Some((w, s1, q, l, k)) = ncpair::event(&up, &[u[3], u[4], u[5], u[6], u[7]], channel) else { return };
    let (plus, minus) = (l[1], l[0]);
    if plus[1].hypot(plus[2]) < g.pt[0] || minus[1].hypot(minus[2]) < g.pt[1] {
        return;
    }
    let tau = s / (g.energy * g.energy);
    let ym = -tau.ln() / 2.0;
    let y = ym * (2.0 * u[1] - 1.0);
    // the scale is the mass of the leptons
    let (a, b) = (densities(g, &g.pdf, tau.sqrt() * y.exp(), s1), beam2(g, &g.pdf, tau.sqrt() * (-y).exp(), s1));
    let lum = luminosities(g, &a, &b);
    let mut v = [0.0; 2];
    for class in 0..2 {
        let r = ws / s * 2.0 * ym * g.norm * w * 16.0 * PI * PI * 3.0 / (4.0 * s) * ncpair::squared(&if class == 0 { up.clone() } else { with(1) }, s1, &q, &l, &k);
        v[0] += lum[class][0] * r;
        v[1] += lum[class][1] * r;
    }
    put(g, o, &plus, &minus, y, &v);
}
