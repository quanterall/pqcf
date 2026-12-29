//! p p -> W+ -> l+ nu with one-loop electroweak corrections, cuts and histograms: the loop of pq_dy_w.erl. The photon of the incoming quarks is apart, as in
//! the scheme of arXiv:0806.3822 where it is subtracted.
//! Every hard photon at the pair's s comes with the opposite weight at the lowest order's kinematics; the rate of these photons is known in closed form and is
//! added with the virtual part.
use crate::dycc::{self, amplitude, event};
use crate::eehard::V4;
use crate::topline::{dot, photon_parts};
use std::f64::consts::PI;

const ANGLES: usize = 4;
const QU: f64 = 2.0 / 3.0;
const QD: f64 = -1.0 / 3.0;

pub struct Par {
    pub ml: f64,
    pub mq: f64,
    pub mw: f64,
    pub gw: f64,
    /// energy of the protons, least photon energy over sqrt(s) / 2
    pub energy: f64,
    pub cut: f64,
    pub range: [f64; 2],
    /// least transverse momenta of lepton and neutrino, greatest pseudorapidity of the lepton
    pub pt: [f64; 2],
    pub eta: f64,
    /// ln x, and x f for each of u, c, anti-d, anti-s (and others for the second beam) with the slopes in ln x, one scale after the other
    pub lx: Vec<f64>,
    pub pdf: Vec<Vec<(f64, f64)>>,
    /// logarithms of the scales; with more than one the scale is the mass of lepton and neutrino, or with the photon the quarks' energy
    pub scales: Vec<f64>,
    pub with_photon: bool,
    /// which density stands for a flavour in the second beam
    pub other: Vec<usize>,
    /// squares of the mixing matrix: ud, us, cd, cs
    pub mix: [f64; 4],
    /// ln sqrt(s); for each: weak correction in parts of the lowest order at the Chebyshev nodes of cos over its greatest value
    pub lw: Vec<f64>,
    pub weak: Vec<Vec<f64>>,
    /// ln sqrt(s) and the hard photons' rate over the lowest order's in units of alpha / pi, without the photons of the quarks alone
    pub lh: Vec<f64>,
    pub hard: Vec<f64>,
    /// limits of the histograms: transverse mass, transverse momentum, |pseudorapidity|
    pub hist: [[f64; 2]; 3],
    pub bins: [usize; 3],
}

/// for each kind (lowest order; weak; other virtual, soft and hard photons; the quarks' photons; the third with the weak correction as a factor of each event):
/// total and histograms. The last three in units of alpha / pi
pub type Out = [Vec<f64>; 5];

fn cell(k: &[f64], x: f64) -> usize {
    k.partition_point(|y| *y <= x).clamp(1, k.len() - 1) - 1
}

/// cubic through values and slopes
pub fn hermite(k: &[f64], v: &[(f64, f64)], x: f64) -> f64 {
    let i = cell(k, x);
    let h = k[i + 1] - k[i];
    let t = (x - k[i]) / h;
    let ((a, da), (b, db)) = (v[i], v[i + 1]);
    let (t2, t3) = (t * t, t * t * t);
    (2.0 * t3 - 3.0 * t2 + 1.0) * a + (t3 - 2.0 * t2 + t) * h * da + (3.0 * t2 - 2.0 * t3) * b + (t3 - t2) * h * db
}

/// Lagrange's polynomial through the four nodes around x
pub fn four(k: &[f64], x: f64, f: impl Fn(usize) -> f64) -> f64 {
    let i = cell(k, x).clamp(1, k.len() - 3) - 1;
    (i..i + 4).map(|a| f(a) * (i..i + 4).filter(|b| *b != a).map(|b| (x - k[b]) / (k[a] - k[b])).product::<f64>()).sum()
}

fn li2(x: f64) -> f64 {
    if x < -1.0 {
        let l = (-x).ln();
        -PI * PI / 6.0 - l * l / 2.0 - li2(1.0 / x)
    } else if x < 0.0 {
        let l = (1.0 - x).ln();
        -li2(x / (x - 1.0)) - l * l / 2.0
    } else if x > 0.5 {
        if x >= 1.0 { PI * PI / 6.0 } else { PI * PI / 6.0 - x.ln() * (1.0 - x).ln() - li2(1.0 - x) }
    } else {
        let (mut o, mut p) = (0.0, 1.0);
        for k in 1..50 {
            p *= x;
            o += p / (k * k) as f64;
        }
        o
    }
}

/// virtual and soft photons of the lepton and of the interference, eqs. 9 and 10 of the paper with the charge of the up quark in the second logarithm;
/// c: cosine of the lepton to the up quark
pub fn soft_virtual(p: &Par, s: f64, c: f64) -> f64 {
    let y = (1.0 + c) / 2.0;
    let (lt, lu, l, e) = (-y.ln(), -(1.0 - y).ln(), (s / (p.ml * p.ml)).ln(), p.cut.ln());
    let m2 = p.mw * p.mw;
    let r = e + (m2 / (s - m2).hypot(p.mw * p.gw)).ln();
    2.0 * (QD * lt - QU * lu + 1.0) * r + QD * (lt * (lt + 1.0) / 2.0 + li2(1.0 - 1.0 / y)) - QU * (lu * (lu + 1.0) / 2.0 + li2(1.0 - 1.0 / (1.0 - y))) + PI * PI / 6.0 - 2.0
        + (l - 2.0) * e + 0.75 * l - PI * PI / 6.0
}

/// virtual and soft photons of the quarks, eq. 7
fn quarks(p: &Par, s: f64) -> f64 {
    let (q2, l, e, z) = (5.0 / 9.0, (s / (p.mq * p.mq)).ln(), p.cut.ln(), PI * PI / 6.0);
    (q2 * (l - 1.0) - 1.0) * e + q2 * (0.75 * l - 1.0 + z) + 1.0 - 2.0 * z
}

impl Par {
    fn weak(&self, s: f64, z: f64) -> f64 {
        let n = self.weak[0].len();
        // barycentric formula at the Chebyshev nodes cos((j + 1/2) pi / n)
        let (mut a, mut b) = (0.0, 0.0);
        let x = s.ln() / 2.0;
        for j in 0..n {
            let t = (j as f64 + 0.5) * PI / n as f64;
            let d = z - t.cos();
            let w = if j % 2 == 0 { t.sin() } else { -t.sin() } / if d.abs() < 1.0e-14 { 1.0e-14 } else { d };
            a += w * four(&self.lw, x, |i| self.weak[i][j]);
            b += w;
        }
        a / b
    }

    /// luminosities with the up quark along + z and along - z
    fn luminosity(&self, x1: f64, x2: f64, mass2: f64) -> [f64; 2] {
        let (m, ns) = (self.other.len(), self.scales.len());
        let (j, t) = if ns == 1 {
            (0, 0.0)
        } else {
            let l = (0.5 * mass2.ln()).clamp(self.scales[0], self.scales[ns - 1]);
            let j = self.scales.partition_point(|s| *s <= l).clamp(1, ns - 1) - 1;
            (j, (l - self.scales[j]) / (self.scales[j + 1] - self.scales[j]))
        };
        let at = |i: usize, x: f64| {
            let v = hermite(&self.lx, &self.pdf[j * m + i], x);
            if ns == 1 { v } else { (1.0 - t) * v + t * hermite(&self.lx, &self.pdf[(j + 1) * m + i], x) }
        };
        let a: [f64; 4] = std::array::from_fn(|i| at(i, x1.ln()));
        let b: [f64; 4] = std::array::from_fn(|i| at(self.other[i], x2.ln()));
        let l = |u: &[f64; 4], d: &[f64; 4]| self.mix[0] * u[0] * d[2] + self.mix[1] * u[0] * d[3] + self.mix[2] * u[1] * d[2] + self.mix[3] * u[1] * d[3];
        [l(&a, &b), l(&b, &a)]
    }

    /// adds the weights of both orientations; momenta in the quarks' system with the up quark along + z, y the system's rapidity
    fn put(&self, h: &mut [f64], l: &V4, n: &V4, y: f64, w: &[f64; 2]) {
        let (a, b) = (l[1].hypot(l[2]), n[1].hypot(n[2]));
        if a < self.pt[0] || b < self.pt[1] {
            return;
        }
        let mt = (2.0 * (a * b - l[1] * n[1] - l[2] * n[2])).max(0.0).sqrt();
        let eta = (l[3] / a).asinh();
        for (e, w) in [(eta + y, w[0]), (-eta + y, w[1])] {
            if e.abs() >= self.eta {
                continue;
            }
            h[0] += w;
            let mut first = 1;
            for (i, v) in [mt, a, e.abs()].into_iter().enumerate() {
                let x = (v - self.hist[i][0]) / (self.hist[i][1] - self.hist[i][0]) * self.bins[i] as f64;
                if x >= 0.0 && x < self.bins[i] as f64 {
                    h[first + x as usize] += w;
                }
                first += self.bins[i];
            }
        }
    }
}

/// n points; every value over n is the integral of tau dL / dy |s - M^2 + i M G|^-2 and corrections over s and y, with the quarks' angle's average
pub fn sum(p: &Par, x: &mut [f64; 8], n: u64) -> Out {
    let g = (0..60).fold(1.1f64, |g, _| (1.0 + g).powf(1.0 / 9.0));
    let a: [f64; 8] = std::array::from_fn(|j| g.powf(-(j as f64 + 1.0)));
    let mut o: Out = std::array::from_fn(|_| vec![0.0; 1 + p.bins.iter().sum::<usize>()]);
    for _ in 0..n {
        for j in 0..8 {
            let y = x[j] + a[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        for channel in 0..2 {
            point(p, x, channel, &mut o);
        }
    }
    o
}

fn point(p: &Par, u: &[f64; 8], channel: usize, o: &mut Out) {
    let (m2, g) = (p.mw * p.mw, p.mw * p.gw);
    let (lo, hi) = (p.range[0] * p.range[0], p.range[1] * p.range[1]);
    let (ta, tb) = (((lo - m2) / g).atan(), ((hi - m2) / g).atan());
    let l = (hi / lo).ln();
    let s = if channel == 0 { m2 + g * (ta + (tb - ta) * u[0]).tan() } else { lo * (l * u[0]).exp() };
    if !(s > lo && s < hi) {
        return;
    }
    let n = (s - m2).powi(2) + g * g;
    let density = g / (n * (tb - ta)) + 1.0 / (s * l);
    let tau = s / (p.energy * p.energy);
    let ym = -tau.ln() / 2.0;
    let y = ym * (2.0 * u[1] - 1.0);
    let (x1, x2) = (tau.sqrt() * y.exp(), tau.sqrt() * (-y).exp());
    let lum = p.luminosity(x1, x2, s);
    let w = 2.0 * ym / density / n;
    let rs = s.sqrt();
    // outside of cm the lowest order fails the cuts
    let cm = (1.0 - 4.0 * p.pt[0].max(p.pt[1]).powi(2) / s).max(0.0).sqrt();
    let pair = |c: f64| -> (V4, V4) {
        let t = (1.0 - c * c).max(0.0).sqrt();
        ([rs / 2.0, rs / 2.0 * t, 0.0, rs / 2.0 * c], [rs / 2.0, -rs / 2.0 * t, 0.0, -rs / 2.0 * c])
    };
    let share = |c: f64| 2.0 * cm * 3.0 / 8.0 * (1.0 - c) * (1.0 - c);
    let times = |w: f64| [lum[0] * w, lum[1] * w];
    let z = 2.0 * u[2] - 1.0;
    if cm > 0.0 {
        let c = cm * z;
        let (a, b) = pair(c);
        let v = w * share(c);
        p.put(&mut o[0], &a, &b, y, &times(v));
        let weak = p.weak(s, z);
        p.put(&mut o[1], &a, &b, y, &times(v * weak));
        let h = four(&p.lh, s.ln() / 2.0, |i| p.hard[i]);
        let photons = v * (soft_virtual(p, s, c) + h);
        p.put(&mut o[2], &a, &b, y, &times(photons));
        p.put(&mut o[4], &a, &b, y, &times(photons * weak));
        p.put(&mut o[3], &a, &b, y, &times(v * quarks(p, s)));
    }
    // photons
    let q = dycc::Par { s, m: [p.mq, p.mq, 1.0e-3 * p.ml, p.ml], mw: p.mw, gw: p.gw, q: [QU, QD, 0.0, -1.0], cut: p.cut * rs / 2.0, top: 1.0e9, bins: 0 };
    let t = amplitude(&q);
    for c in 0..3 {
        let Some((we, legs, k)) = event(&q, &[u[3], u[4], u[5], u[6]], c) else { continue };
        let (rest, before) = photon_parts(&t, &q.q, &legs, &k);
        let (rest, before) = (w * we * rest, w * we * before);
        if !(rest.is_finite() && before.is_finite()) {
            continue;
        }
        let now = if p.scales.len() == 1 || p.with_photon {
            lum
        } else {
            let q: V4 = std::array::from_fn(|i| legs[2].p[i] + legs[3].p[i]);
            p.luminosity(x1, x2, dot(&q, &q))
        };
        p.put(&mut o[2], &legs[2].p, &legs[3].p, y, &now.map(|l| l * rest / 4.0));
        // the weak correction at the quarks' energy and at the lepton's angle to them
        let v = &legs[2].p;
        let angle = v[3] / (v[1] * v[1] + v[2] * v[2] + v[3] * v[3]).sqrt();
        let weak = if cm > 0.0 { p.weak(s, (angle / cm).clamp(-1.0, 1.0)) } else { 0.0 };
        p.put(&mut o[4], &legs[2].p, &legs[3].p, y, &now.map(|l| l * rest / 4.0 * weak));
        p.put(&mut o[3], &legs[2].p, &legs[3].p, y, &now.map(|l| l * before / 4.0));
        if cm > 0.0 {
            for j in 0..ANGLES {
                let c = cm * (2.0 * (u[7] + j as f64) / ANGLES as f64 - 1.0);
                let (a, b) = pair(c);
                let v = -rest / 4.0 * share(c) / ANGLES as f64;
                p.put(&mut o[2], &a, &b, y, &times(v));
                p.put(&mut o[4], &a, &b, y, &times(v * p.weak(s, c / cm)));
            }
        }
    }
}
