//! Hadrons -> Z, gamma -> l- l+ (gamma) and W -> l nu (gamma) with the photon from the leptons, cuts and histograms: the loop of pq_dy_fsr.erl.
//! Every hard photon at the pair's mass^2 s comes with a pair of the lowest order at the same s and the opposite weight, at an independent angle. So the sum of
//! virtual, soft and hard photons leaves the rate at s unchanged; a constant correction is added in Erlang.
use crate::eehard::{Leg, V4};
use crate::ncpair;
use crate::topline::{Fermion, decay_photon, dot, kallen, split, two_sides};
use std::f64::consts::PI;

/// photons below this part of sqrt(s) / 2 are compensated at the lepton's own direction, others at ANGLES directions
const SOFT: f64 = 1.0e-3;
const ANGLES: usize = 8;

pub struct Par {
    /// the Z with u and with d quarks, or none for the W
    pub nc: Option<[ncpair::Par; 2]>,
    pub ml: f64,
    pub mass: f64,
    pub width: f64,
    /// limits of the pair's mass at the lowest order, least photon energy over sqrt(s) / 2
    pub range: [f64; 2],
    pub cut: f64,
    /// ln of tau dL / dtau at equal steps in ln sqrt(s) from range[0] to range[1], for each kind of quark
    pub lum: Vec<Vec<f64>>,
    /// least transverse momenta of the leptons, limits of the mass after radiation (l l) or of nothing (l nu); distance for the recombination or 0
    pub pt: [f64; 2],
    pub window: [f64; 2],
    pub cone: f64,
    /// histograms: lower and upper limit for mass or transverse mass, and for the transverse momentum
    pub hist: [[f64; 2]; 2],
    pub bins: usize,
}

pub struct Out {
    pub born: [Vec<f64>; 2],
    pub photon: [Vec<f64>; 2],
}

impl Par {
    fn resonance(&self, s: f64) -> f64 {
        // the width grows with s
        1.0 / ((s - self.mass * self.mass).powi(2) + (s * self.width / self.mass).powi(2))
    }
    fn luminosity(&self, kind: usize, s: f64) -> f64 {
        let t = &self.lum[kind];
        let x = (s.ln() / 2.0 - self.range[0].ln()) / (self.range[1] / self.range[0]).ln() * (t.len() - 1) as f64;
        let i = (x as usize).min(t.len() - 2);
        (t[i] + (x - i as f64) * (t[i + 1] - t[i])).exp()
    }
    /// bins of the two observables, if the event passes
    fn place(&self, l1: &V4, l2: &V4) -> Option<[Option<usize>; 2]> {
        let pt = |v: &V4| v[1].hypot(v[2]);
        let (a, b) = (pt(l1), pt(l2));
        if a < self.pt[0] || b < self.pt[1] {
            return None;
        }
        let m = if self.nc.is_some() {
            let q: V4 = std::array::from_fn(|i| l1[i] + l2[i]);
            let m = dot(&q, &q).sqrt();
            if m < self.window[0] || m > self.window[1] {
                return None;
            }
            m
        } else {
            (2.0 * (a * b - l1[1] * l2[1] - l1[2] * l2[2])).max(0.0).sqrt()
        };
        let bin = |x: f64, h: &[f64; 2]| {
            let y = (x - h[0]) / (h[1] - h[0]) * self.bins as f64;
            if y >= 0.0 && y < self.bins as f64 { Some(y as usize) } else { None }
        };
        Some([bin(m, &self.hist[0]), bin(a, &self.hist[1])])
    }
}

/// n points
pub fn sum(p: &Par, x: &mut [f64; 8], n: u64) -> Out {
    // the generalised golden ratio for eight dimensions
    let g = (0..60).fold(1.1f64, |g, _| (1.0 + g).powf(1.0 / 9.0));
    let a: [f64; 8] = std::array::from_fn(|j| g.powf(-(j as f64 + 1.0)));
    let zero = || [vec![0.0; p.bins], vec![0.0; p.bins]];
    let mut o = Out { born: zero(), photon: zero() };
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

fn add(h: &mut [Vec<f64>; 2], b: &Option<[Option<usize>; 2]>, w: f64) {
    if let Some(b) = b {
        for i in 0..2 {
            if let Some(j) = b[i] {
                h[i][j] += w;
            }
        }
    }
}

fn point(p: &Par, u: &[f64; 8], channel: usize, o: &mut Out) {
    // s: evenly in the resonance's arctangent, or in the logarithm
    let (m2, g) = (p.mass * p.mass, p.mass * p.width);
    let (lo, hi) = (p.range[0] * p.range[0], p.range[1] * p.range[1]);
    let (ta, tb) = (((lo - m2) / g).atan(), ((hi - m2) / g).atan());
    let l = (hi / lo).ln();
    let s = if channel == 0 { m2 + g * (ta + (tb - ta) * u[0]).tan() } else { lo * (l * u[0]).exp() };
    if !(s > lo && s < hi) {
        return;
    }
    let density = g / (((s - m2).powi(2) + g * g) * (tb - ta)) + 1.0 / (s * l);
    let rs = s.sqrt();
    let ml = p.ml;
    let mn = if p.nc.is_some() { ml } else { 1.0e-3 * ml };
    // the lowest order: d sigma / d s = tau dL / dtau sigma(s) / s
    // the amplitudes at this s, with the width that grows with s
    let nc: Option<[ncpair::Par; 2]> = p.nc.as_ref().map(|q| std::array::from_fn(|i| ncpair::Par { s, gz: p.width * s / m2, ..q[i].clone() }));
    let kinds: Vec<(f64, f64)> = match &nc {
        Some(q) => (0..2).map(|i| (p.luminosity(i, s), q[i].strength(s))).collect(),
        None => vec![(p.luminosity(0, s), p.resonance(s))],
    };
    // sigma is s times the squares over s^2
    let rate: f64 = kinds.iter().map(|(l, r)| l * r).sum();
    let w = rate / density;
    let pair = |c: f64| -> (V4, V4) {
        let k = kallen(s, ml * ml, mn * mn) / (2.0 * rs);
        let (e1, e2) = ((s + ml * ml - mn * mn) / (2.0 * rs), (s + mn * mn - ml * ml) / (2.0 * rs));
        let t = (1.0 - c * c).max(0.0).sqrt();
        ([e1, k * t, 0.0, k * c], [e2, -k * t, 0.0, -k * c])
    };
    // terms odd in the angle cancel between the two directions of the quark
    let c = 2.0 * u[5] - 1.0;
    let (b1, b2) = pair(c);
    let (place, wb) = (p.place(&b1, &b2), w * 0.75 * (1.0 + c * c));
    add(&mut o.born, &place, wb);
    // the photon
    let e0 = p.cut * rs / 2.0;
    let e1 = (s - (ml + mn) * (ml + mn)) / (2.0 * rs);
    let le = (e1 / e0).ln();
    let e = e0 * (le * u[1]).exp();
    let d = 2.0 * rs * e;
    let s1 = s - d;
    if s1 <= (ml + mn) * (ml + mn) {
        return;
    }
    let smooth = |u: f64| (u * u * (3.0 - 2.0 * u), 6.0 * u * (1.0 - u));
    let (v, wv) = smooth(u[2]);
    let ck = 2.0 * u[3] - 1.0;
    let k: V4 = [e, e * (1.0 - ck * ck).max(0.0).sqrt(), 0.0, e * ck];
    let q: V4 = [rs - e, -k[1], 0.0, -k[3]];
    let kf = kallen(s1, ml * ml, mn * mn);
    let (cl, wl) = two_sides(kf / (s1 + ml * ml - mn * mn), v);
    let (l1, l2) = split(&q, s1, &k, (ml, mn), cl, 2.0 * PI * u[4]);
    let h = rs / 2.0;
    let squares: f64 = match &nc {
        Some(x) => {
            let k0 = (h * h - x[0].m[0].powi(2)).sqrt();
            kinds.iter().zip(x).map(|((l, r), y)| l * r * ncpair::squared(y, s1, &[[h, 0.0, 0.0, k0], [h, 0.0, 0.0, -k0]], &[l1, l2], &k) / (4.0 * s * s / 3.0 * y.strength(s))).sum()
        }
        None => {
            let f = |leg, p, m| Fermion { leg, p, m };
            let z = [f(Leg::In, [h, 0.0, 0.0, h], 1.0e-4), f(Leg::AntiIn, [h, 0.0, 0.0, -h], 1.0e-4), f(Leg::AntiOut, l1, ml), f(Leg::Out, l2, mn)];
            rate * decay_photon((-1.0, 0.0), &z, &k) / (4.0 * s * s / 3.0)
        }
    };
    // phase space over the pair's as in dycc.rs and ncpair.rs, in units of alpha / (4 pi)
    let wh = squares * 16.0 * PI * PI * d / (8.0 * PI * s) * (kf / s1) * wl / 2.0 / (2.0 * PI) * wv * d * le / density;
    if !wh.is_finite() {
        return;
    }
    let direction = l1[3] / (l1[1] * l1[1] + l1[2] * l1[2] + l1[3] * l1[3]).sqrt();
    let (mut l1, mut l2) = (l1, l2);
    if p.cone > 0.0 {
        // the photon joins the nearer charged lepton within the cone
        let distance = |v: &V4| {
            let eta = |v: &V4| (v[3] / v[1].hypot(v[2])).asinh();
            let f = (v[2].atan2(v[1]) - k[2].atan2(k[1])).abs();
            (eta(v) - eta(&k)).hypot(f.min(2.0 * PI - f))
        };
        let (a, b) = (distance(&l1), if p.nc.is_some() { distance(&l2) } else { f64::INFINITY });
        if a.min(b) < p.cone {
            let l = if a <= b { &mut l1 } else { &mut l2 };
            *l = std::array::from_fn(|i| l[i] + k[i]);
        }
    }
    add(&mut o.photon, &p.place(&l1, &l2), wh);
    if e < SOFT * rs / 2.0 {
        // the lepton's own direction: it has the distribution of the lowest order up to terms of the photon's energy
        let (b1, b2) = pair(direction);
        add(&mut o.photon, &p.place(&b1, &b2), -wh);
    } else {
        for j in 0..ANGLES {
            let c = 2.0 * ((u[6] + j as f64) / ANGLES as f64) - 1.0;
            let (b1, b2) = pair(c);
            add(&mut o.photon, &p.place(&b1, &b2), -wh * 0.75 * (1.0 + c * c) / ANGLES as f64);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn par(z: bool, cut: f64) -> Par {
        let q = |c| ncpair::Par { s: 0.0, m: [1.0e-4, 0.5], mz: 91.19, gz: 2.5, q: [0.0, 1.0], c, cut: 0.0, pair: 0.0 };
        Par {
            nc: if z { Some([q([-2.0 / 3.0, 0.8, -0.35, -0.6, 0.5]), q([1.0 / 3.0, -1.0, 0.2, -0.6, 0.5])]) } else { None },
            ml: 0.5, mass: if z { 91.19 } else { 80.4 }, width: if z { 2.5 } else { 2.1 }, range: [50.0, 200.0], cut, lum: vec![vec![0.0, -4.0]; if z { 2 } else { 1 }],
            pt: [0.0; 2], window: [0.0, 1.0e9], cone: 0.0, hist: [[0.0, 201.0], [0.0, 101.0]], bins: 20,
        }
    }

    /// mean and its error for each bin of both histograms, from eight shifts of the points; first the lowest order, then the photons
    fn runs(p: &Par, first: u32) -> Vec<[f64; 3]> {
        let all: Vec<Out> = (0..8)
            .map(|j| sum(p, &mut std::array::from_fn(|d| (f64::from(first + j) * 0.754_877_666 + (d as f64 + 1.0) * 0.569_840_291).fract()), 60_000))
            .collect();
        (0..2)
            .flat_map(|i| (0..p.bins).map(move |b| (i, b)))
            .map(|(i, b)| {
                let mean = |f: &dyn Fn(&Out) -> f64| all.iter().map(f).sum::<f64>() / 8.0;
                let m = mean(&|o| o.photon[i][b]);
                [mean(&|o| o.born[i][b]), m, (mean(&|o| (o.photon[i][b] - m).powi(2)) / 7.0).sqrt()]
            })
            .collect()
    }

    /// without cuts the photons change no rate, and no bin depends on the least energy of a photon but for 0.05 % in alpha / (4 pi) at the resonance
    #[test]
    fn rate_and_cut() {
        for z in [true, false] {
            let (a, b) = (runs(&par(z, 1.0e-4), 1), runs(&par(z, 1.0e-5), 9));
            for h in a.chunks(20) {
                let (born, photon, error) = h.iter().fold((0.0, 0.0, 0.0), |s, x| (s.0 + x[0], s.1 + x[1], s.2 + x[2]));
                assert!(photon.abs() < 3.0 * error + 1.0e-3 * born, "{photon} {error} {born}");
            }
            for (x, y) in a.iter().zip(&b) {
                assert!((x[1] - y[1]).abs() < 6.0 * x[2].hypot(y[2]) + 0.9 * x[0], "{x:?} {y:?}");
            }
        }
    }
}
