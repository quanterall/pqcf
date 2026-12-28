//! nu q -> l- q' gamma, antinu q -> l+ q' gamma, and nu q -> nu q gamma for a left- or right-handed quark, at fixed y = p1.(p2 + k) / p1.k1, relative to the lowest order: the loop of pq_nu_dis.erl.
//! Variables: the mass^2 X of quark and photon, the photon's direction in their rest frame, where the cut is on its energy. The directions come
//! from densities 1 / (p.k) around the incoming quark and the charged lepton, of which every point uses both.
use crate::eehard::{Leg, V4, boost, mink};
use crate::topline::{Fermion, Par as Amplitude, dot, kallen, line, norm3, one_side, photon, split};
use std::f64::consts::PI;

const STEP: f64 = 1.2207440846057596;

pub struct Par {
    /// an antineutrino, or a right-handed quark next to a Z
    pub anti: bool,
    /// a Z instead of the W: only the quark radiates
    pub neutral: bool,
    pub s: f64,
    pub y: f64,
    /// incoming quark, outgoing quark, charged lepton
    pub m: [f64; 3],
    pub mw: f64,
    /// the incoming quark's charge
    pub q: f64,
    /// X > m^2 (1 + cut)
    pub cut: f64,
}

/// sum over n points of the correction in units of alpha / pi
pub fn sum(p: &Par, x: &mut [f64; 3], n: u64) -> f64 {
    let a: [f64; 3] = std::array::from_fn(|j| STEP.powf(-(j as f64 + 1.0)));
    let b = born(p);
    let mut s = 0.0;
    for _ in 0..n {
        for j in 0..3 {
            let y = x[j] + a[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        s += (point(p, x, 0) + point(p, x, 1)) / b;
    }
    s
}

fn amplitude(p: &Par) -> (Amplitude, [f64; 4]) {
    let q = if p.neutral { if p.anti { [p.q, p.q, 0.0, 0.0] } else { [0.0, 0.0, p.q, p.q] } } else if p.anti { [p.q, p.q - 1.0, 0.0, -1.0] } else { [0.0, -1.0, p.q + 1.0, p.q] };
    (Amplitude { kind: 0, heavy: true, compound: false, rs: 0.0, m: [0.0; 4], gt: 0.0, mw: p.mw, gw: 0.0, c: 1.0, cut: 0.0, charges: Some(q), real_products: false }, q)
}

/// neutrino, quark, lepton and the system of mass^2 x in the centre of mass
fn momenta(p: &Par, x: f64) -> Option<[V4; 4]> {
    let [m1, _, ml] = p.m;
    let rs = p.s.sqrt();
    let k = (p.s - m1 * m1) / (2.0 * rs);
    let e1 = (p.s + m1 * m1) / (2.0 * rs);
    let (el, pl) = ((p.s + ml * ml - x) / (2.0 * rs), kallen(p.s, ml * ml, x) / (2.0 * rs));
    // p1.kl = (1 - y) p1.k1, the quark along -z
    let c = ((1.0 - p.y) * (p.s - m1 * m1) / 2.0 - e1 * el) / (k * pl);
    if pl <= 0.0 || c.abs() > 1.0 {
        return None;
    }
    let t = (1.0 - c * c).sqrt();
    Some([[k, 0.0, 0.0, k], [e1, 0.0, 0.0, -k], [el, pl * t, 0.0, pl * c], [rs - el, -pl * t, 0.0, -pl * c]])
}

fn legs(p: &Par, v: &[V4; 4], out: V4) -> [Fermion; 4] {
    let f = |leg, p, m| Fermion { leg, p, m };
    let [m1, m2, ml] = p.m;
    let quarks = [f(Leg::In, v[1], m1), f(Leg::Out, out, m2)];
    let [a, b] = quarks;
    if p.anti { [a, b, f(Leg::AntiOut, v[2], ml), f(Leg::AntiIn, v[0], 0.0)] } else { [f(Leg::In, v[0], 0.0), f(Leg::Out, v[2], ml), a, b] }
}

fn born(p: &Par) -> f64 {
    let Some(v) = momenta(p, p.m[1] * p.m[1]) else { return f64::NAN };
    let l = legs(p, &v, v[3]);
    let q: V4 = std::array::from_fn(|i| v[0][i] - v[2][i]);
    let d = dot(&q, &q) - p.mw * p.mw;
    let mut o = 0.0;
    for x in line(&l[0], &l[1]) {
        for y in line(&l[2], &l[3]) {
            let z = mink(&x, &y);
            o += z.0 * z.0 + z.1 * z.1;
        }
    }
    o / (d * d)
}

fn point(p: &Par, u: &[f64; 3], channel: usize) -> f64 {
    let m2 = p.m[1] * p.m[1];
    let (d0, d1) = (m2 * p.cut, p.y * p.s);
    let l = (d1 / d0).ln();
    // 3 u^2 - 2 u^3 for the first two: the lattice needs an integrand that vanishes at both ends
    let ([v0, v1], w01) = ([u[0], u[1]].map(|u| u * u * (3.0 - 2.0 * u)), 36.0 * u[0] * (1.0 - u[0]) * u[1] * (1.0 - u[1]));
    let d = d0 * (v0 * l).exp();
    let x = m2 + d;
    let Some(v) = momenta(p, x) else { return 0.0 };
    let w = x.sqrt();
    let rest = [v[3][0], -v[3][1], -v[3][2], -v[3][3]];
    let e = d / (2.0 * w);
    // range of the logarithm and momentum of quark and lepton in the rest frame
    let r = [v[1], v[2]].map(|a| {
        let b = boost(&rest, w, &a);
        let n = norm3(&b);
        (((b[0] + n) / (b[0] - n)).ln(), n, b[0])
    });
    let (c, _) = one_side(r[channel].1 / r[channel].2, v1);
    let (k, out) = split(&v[3], x, &v[1 + channel], (0.0, p.m[1]), c, 2.0 * PI * u[2]);
    let g: f64 = (0..2).map(|j| e * r[j].1 / (r[j].0 * dot(&v[1 + j], &k))).sum();
    let (a, q) = amplitude(p);
    // dX / (2 pi) d / (8 pi X) dcos / 2 dphi / (2 pi), and e^2 = 4 pi^2 alpha / pi
    w01 * d * l / (2.0 * PI) * d / (8.0 * PI * x) / 2.0 / g * 4.0 * PI * PI * photon(&a, &q, &legs(p, &v, out), &k)
}
