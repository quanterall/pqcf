//! q antiq -> gamma, Z -> l- l+ gamma in the centre of mass, with all masses and the Z's width: the loop of pq_dy_nc.erl.
//! Four sets of variables, of which every point uses all: the photon along a lepton with the boson at s; along a quark with the boson at s', with s - s'
//! evenly in its logarithm, s' evenly in the resonance's arctangent, or s' evenly in its logarithm. Their weights are shares of the sum of the densities.
use crate::eehard::{Leg, V4, mink};
use crate::topline::{Fermion, dot, emitting_both, kallen, line_both, pols, split, two_sides};
use std::f64::consts::PI;

const STEP: f64 = 1.1347241384015194;

#[derive(Clone)]
pub struct Par {
    pub s: f64,
    /// masses of the quark and the lepton
    pub m: [f64; 2],
    pub mz: f64,
    pub gz: f64,
    /// charges with which quark and lepton radiate
    pub q: [f64; 2],
    /// product of the charges in the lowest order, couplings of the Z: quark left, right, lepton left, right
    pub c: [f64; 5],
    /// least energy of the photon, least mass of the lepton pair
    pub cut: f64,
    pub pair: f64,
}

impl Par {
    /// amplitude of the exchange at the virtuality x between the chiralities i and j: {real, imaginary}
    pub fn exchange(&self, x: f64, i: usize, j: usize) -> (f64, f64) {
        let (d, g) = (x - self.mz * self.mz, self.mz * self.gz);
        let z = self.c[1 + i] * self.c[3 + j] / (d * d + g * g);
        (self.c[0] / x + z * d, -z * g)
    }
    /// sums of |A|^2 for equal and for opposite chiralities
    pub fn strengths(&self, x: f64) -> (f64, f64) {
        let a = |i, j| self.exchange(x, i, j);
        let n = |z: (f64, f64)| z.0 * z.0 + z.1 * z.1;
        (n(a(0, 0)) + n(a(1, 1)), n(a(0, 1)) + n(a(1, 0)))
    }
    pub fn strength(&self, x: f64) -> f64 {
        (0..4).map(|h| self.exchange(x, h / 2, h % 2)).map(|a| a.0 * a.0 + a.1 * a.1).sum()
    }
}

/// sum over n points relative to the lowest order in units of alpha / (4 pi)
pub fn sum(p: &Par, x: &mut [f64; 5], n: u64) -> f64 {
    let a: [f64; 5] = std::array::from_fn(|j| STEP.powf(-(j as f64 + 1.0)));
    let mut t = 0.0;
    for _ in 0..n {
        for j in 0..5 {
            let y = x[j] + a[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        for channel in 0..4 {
            t += point(p, x, channel);
        }
    }
    t
}

fn point(p: &Par, u: &[f64; 5], channel: usize) -> f64 {
    event(p, u, channel).map_or(0.0, |(w, s1, q, l, k)| w * 16.0 * PI * PI * squared(p, s1, &q, &l, &k) / (4.0 * p.s * p.s / 3.0 * p.strength(p.s)))
}

/// weight without the matrix element, the pair's mass^2, the momenta of quark and antiquark (along + z and - z), of l- and l+, and of the photon
#[allow(clippy::type_complexity)]
pub fn event(p: &Par, u: &[f64; 5], channel: usize) -> Option<(f64, f64, [V4; 2], [V4; 2], V4)> {
    let [mq, ml] = p.m;
    let (s, rs) = (p.s, p.s.sqrt());
    let lo = (4.0 * ml * ml).max(p.pair * p.pair);
    let (d0, d1) = (2.0 * p.cut * rs, s - lo);
    if d0 >= d1 {
        return None;
    }
    let smooth = |u: f64| (u * u * (3.0 - 2.0 * u), 6.0 * u * (1.0 - u));
    let ((v0, w0), (v1, w1), (v2, w2)) = (smooth(u[0]), smooth(u[1]), smooth(u[2]));
    let (m2, g) = (p.mz * p.mz, p.mz * p.gz);
    let l = (d1 / d0).ln();
    let low = ((s - d0) / lo).ln();
    let (ta, tb) = (((lo - m2) / g).atan(), ((s - d0 - m2) / g).atan());
    let d = match channel {
        0 | 1 => d0 * (v0 * l).exp(),
        2 => s - m2 - g * (ta + (tb - ta) * v0).tan(),
        _ => s - lo * (v0 * low).exp(),
    };
    let s1 = s - d;
    if s1 <= lo || d < d0 {
        return None;
    }
    // densities in d
    let (flat, peak, small) = (1.0 / (d * l), g / (((s1 - m2).powi(2) + g * g) * (tb - ta)), 1.0 / (s1 * low));
    let e = d / (2.0 * rs);
    let pi = kallen(s, mq * mq, mq * mq) / (2.0 * rs);
    let (c, wc) = if channel == 0 { (1.0 - 2.0 * v1, 2.0) } else { two_sides(2.0 * pi / rs, v1) };
    let k = [e, e * (1.0 - c * c).max(0.0).sqrt(), 0.0, e * c];
    let pq = [rs - e, -k[1], 0.0, -k[3]];
    let kf = kallen(s1, ml * ml, ml * ml);
    let (cl, wl) = if channel == 0 { two_sides(kf / s1, v2) } else { (1.0 - 2.0 * v2, 2.0) };
    let (l1, l2) = split(&pq, s1, &k, (ml, ml), cl, 2.0 * PI * u[3]);
    let (q1, q2) = ([rs / 2.0, 0.0, 0.0, pi], [rs / 2.0, 0.0, 0.0, -pi]);
    // the angular densities without their norms; the shares need no more
    let (a, b) = ((1.0 / dot(&l1, &k) + 1.0 / dot(&l2, &k)) * p.strength(s), (1.0 / dot(&q1, &k) + 1.0 / dot(&q2, &k)) * p.strength(s1));
    let share = if channel == 0 { a / (a + b) / flat } else { b / (a + b) / (flat + peak + small) };
    // phase space over that of the pair at s alone, e^2 = (4 pi)^2 alpha / (4 pi); the lowest order's sum of squares is 4 s^2 / 3 for each pair of
    // chiralities over the angles
    let w = d / (8.0 * PI * s) * wc / 2.0 * (kf / s1) * wl / 2.0 / (2.0 * PI) * share * w0 * w1 * w2;
    Some((w, s1, [q1, q2], [l1, l2], k))
}

pub fn squared(p: &Par, s1: f64, q: &[V4; 2], l: &[V4; 2], k: &V4) -> f64 {
    let f = |leg, p, m| Fermion { leg, p, m };
    squared_lines(p, [s1, p.s], &[f(Leg::In, q[0], p.m[0]), f(Leg::AntiIn, q[1], p.m[0])], &[f(Leg::AntiOut, l[1], p.m[1]), f(Leg::Out, l[0], p.m[1])], k)
}

/// the same for any legs: each line from the first to the second fermion; the virtualities of the boson without the photon of the leptons, and with it
pub fn squared_lines(p: &Par, v: [f64; 2], q: &[Fermion; 2], l: &[Fermion; 2], k: &V4) -> f64 {
    by_first_line(p, v, q, l, k).iter().sum()
}

/// squared for each pair of helicities of quark and antiquark, 0 for - 1 and 1 for + 1
pub fn by_quarks(p: &Par, s1: f64, q: &[V4; 2], l: &[V4; 2], k: &V4) -> [[f64; 2]; 2] {
    let f = |leg, p, m| Fermion { leg, p, m };
    let o = by_first_line(p, [s1, p.s], &[f(Leg::In, q[0], p.m[0]), f(Leg::AntiIn, q[1], p.m[0])], &[f(Leg::AntiOut, l[1], p.m[1]), f(Leg::Out, l[0], p.m[1])], k);
    [[o[0], o[2]], [o[1], o[3]]]
}

/// the sum over the helicities of the second line and the photon, for those of the first: the first fermion's is the last bit
fn by_first_line(p: &Par, v: [f64; 2], q: &[Fermion; 2], l: &[Fermion; 2], k: &V4) -> [f64; 4] {
    let ([a, b], [c, d]) = (q, l);
    let (quark, lepton) = (line_both(a, b), line_both(c, d));
    let amplitudes: [[f64; 4]; 4] = std::array::from_fn(|h| {
        let (x, y) = (p.exchange(v[0], h / 2, h % 2), p.exchange(v[1], h / 2, h % 2));
        [x.0, x.1, y.0, y.1]
    });
    let mut o = [0.0; 4];
    for e in pols(k) {
        let (qe, le) = (emitting_both(a, b, k, &e, p.q[0]), emitting_both(c, d, k, &e, p.q[1]));
        for (n, (x, xe)) in quark.iter().zip(&qe).enumerate() {
            for (y, ye) in lepton.iter().zip(&le) {
                let (mut re, mut im) = (0.0, 0.0);
                for (h, z) in amplitudes.iter().enumerate() {
                    let (i, j) = (h / 2, h % 2);
                    let (u, v) = (mink(&xe[i], &y[j]), mink(&x[i], &ye[j]));
                    re += z[0] * u.0 - z[1] * u.1 + z[2] * v.0 - z[3] * v.1;
                    im += z[0] * u.1 + z[1] * u.0 + z[2] * v.1 + z[3] * v.0;
                }
                o[n] += re * re + im * im;
            }
        }
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    /// photons of one pair only do not depend on the sign of their charge, and those of both pairs contain the product
    #[test]
    fn charges() {
        let par = |q| Par { s: 1.0e4, m: [0.1, 0.1], mz: 91.2, gz: 2.5, q, c: [-2.0 / 3.0, 0.8, -0.35, -0.6, 0.5], cut: 0.01, pair: 50.0 };
        let run = |q| sum(&par(q), &mut [0.1, 0.2, 0.3, 0.4, 0.5], 3000);
        let (a, b, c, d) = (run([1.0, 0.0]), run([0.0, 1.0]), run([1.0, 1.0]), run([1.0, -1.0]));
        assert!((run([-1.0, 0.0]) / a - 1.0).abs() < 1.0e-12);
        assert!(((c + d) / (2.0 * (a + b)) - 1.0).abs() < 1.0e-12);
        assert!((c - d).abs() > 1.0e-3 * a);
    }

    /// the photon's current is conserved: its own momentum in the place of the polarisation gives nothing
    #[test]
    fn conserved_current() {
        let q = [[50.0, 0.0, 0.0, (2500.0f64 - 0.01).sqrt()], [50.0, 0.0, 0.0, -(2500.0f64 - 0.01).sqrt()]];
        let f = |leg, p| Fermion { leg, p, m: 0.1 };
        let k = [10.0, 6.0, 0.0, 8.0];
        for c in emitting_both(&f(Leg::In, q[0]), &f(Leg::AntiIn, q[1]), &k, &k, 1.0) {
            for x in c {
                assert!(x.iter().all(|v| v.abs() < 1.0e-9), "{x:?}");
            }
        }
    }
}
