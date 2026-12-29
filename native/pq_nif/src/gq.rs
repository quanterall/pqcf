//! gamma q -> q' l+ nu and gamma q -> q l- l+ at a proton collider with cuts and histograms: the loop of pq_dy_gq.erl. The amplitudes are those of
//! q antiq -> l l gamma with an incoming quark for the antiquark and the photon's momentum reversed.
//! A small quark mass keeps the collinear quarks finite. Events of the lowest order with changed densities remove it: a photon that splits into quarks, and for
//! the neutral current a quark that radiates a photon, which meets the other one and makes the pair.
use crate::eehard::{Leg, V4};
use crate::ncpair;
use crate::topline::{Fermion, Par as Charged, dot, kallen, photon, split, two_sides};
use std::f64::consts::PI;

pub struct Par {
    /// masses of quarks and leptons; a neutrino has a thousandth of the lepton's
    pub mq: f64,
    pub ml: f64,
    /// mass and width of the W or Z
    pub mv: f64,
    pub gv: f64,
    pub energy: f64,
    /// cuts: least mass of the pair, transverse momenta and greatest |pseudorapidity| of l+ and of the other lepton
    pub mass: f64,
    pub pt: [f64; 2],
    pub eta: [f64; 2],
    /// histograms: (transverse) mass, transverse momentum of l+, its |pseudorapidity|, |rapidity| of the pair
    pub hist: [[f64; 2]; 4],
    pub bins: [usize; 4],
    /// alpha of the additional photon
    pub alpha: f64,
    /// W: the lowest order of the partons is norm s / |s - M^2 + i M G|^2; Z: norm times s times ncpair's strength; in pb
    pub norm: f64,
    /// charges with which quarks and leptons radiate, if not their electric ones: 1 and 0 for gluons
    pub charges: Option<[f64; 2]>,
    /// empty for the W; for up and down quarks: product of charges and the Z's couplings, as ncpair
    pub neutral: Vec<[f64; 5]>,
    /// logarithms of the densities' scales; with more than one the scale is the pair's mass
    pub scales: Vec<f64>,
    /// for the second beam: which density stands for a flavour (an antiproton exchanges quarks and antiquarks)
    pub other: Vec<usize>,
    /// x f(x) over ln x with slopes, one scale after the other: quarks and the photon as the last one; what the collinear splittings add, in the same order
    pub lx: Vec<f64>,
    pub pdf: Vec<Vec<(f64, f64)>>,
    pub change: Vec<Vec<(f64, f64)>>,
    /// lowest order: quark, antiquark, weight, 0 up 1 down (neutral current)
    pub pairs: Vec<(usize, usize, f64, usize)>,
    /// quark that meets the photon, weight, 0 up 1 down, whether it is an antiquark
    pub quarks: Vec<(usize, f64, usize, bool)>,
}

/// lowest order; photon and quark; lowest order with changed quarks; pairs from two photons with a changed one, and with none. Each: total and histograms, in pb
pub type Out = [Vec<f64>; 5];

/// pq_dy_w's interpolation, constant below the first node and zero at the last
pub fn densities(p: &Par, t: &[Vec<(f64, f64)>], x: f64, mass2: f64) -> Vec<f64> {
    let (k, m, ns) = (&p.lx, p.other.len(), p.scales.len());
    let x = x.ln().max(k[0]);
    if x >= k[k.len() - 1] {
        return vec![0.0; m];
    }
    let at = |j: usize, i: usize| crate::wpp::hermite(k, &t[j * m + i], x);
    if ns == 1 {
        return (0..m).map(|i| at(0, i)).collect();
    }
    let l = (0.5 * mass2.ln()).clamp(p.scales[0], p.scales[ns - 1]);
    let j = p.scales.partition_point(|s| *s <= l).clamp(1, ns - 1) - 1;
    let f = (l - p.scales[j]) / (p.scales[j + 1] - p.scales[j]);
    (0..m).map(|i| (1.0 - f) * at(j, i) + f * at(j + 1, i)).collect()
}

/// the second beam
pub fn beam2(p: &Par, t: &[Vec<(f64, f64)>], x: f64, mass2: f64) -> Vec<f64> {
    let d = densities(p, t, x, mass2);
    p.other.iter().map(|i| d[*i]).collect()
}

pub fn neutral(p: &Par, class: usize) -> ncpair::Par {
    let q = if class == 0 { 2.0 / 3.0 } else { -1.0 / 3.0 };
    ncpair::Par { s: 1.0, m: [p.mq, p.ml], mz: p.mv, gz: p.gv, q: p.charges.unwrap_or([q, -1.0]), c: p.neutral[class], cut: 0.0, pair: 0.0 }
}

/// the pair's l+ and other lepton in the partons' system with rapidity y, for two orientations
pub fn put(p: &Par, h: &mut [f64], l: &V4, n: &V4, y: f64, w: &[f64; 2]) {
    let (a, b) = (l[1].hypot(l[2]), n[1].hypot(n[2]));
    if a < p.pt[0] || b < p.pt[1] || !(w[0] + w[1]).is_finite() {
        return;
    }
    let q: V4 = std::array::from_fn(|i| l[i] + n[i]);
    let m2 = dot(&q, &q);
    if m2 < p.mass * p.mass {
        return;
    }
    let m = if p.neutral.is_empty() { (2.0 * (a * b - l[1] * n[1] - l[2] * n[2])).max(0.0) } else { m2 }.sqrt();
    let (ea, eb, r) = ((l[3] / a).asinh(), (n[3] / b).asinh(), 0.5 * ((q[0] + q[3]) / (q[0] - q[3])).ln());
    for (sg, w) in [(1.0, w[0]), (-1.0, w[1])] {
        let ea = sg * ea + y;
        if ea.abs() >= p.eta[0] || (sg * eb + y).abs() >= p.eta[1] {
            continue;
        }
        h[0] += w;
        let mut first = 1;
        for (i, v) in [m, a, ea.abs(), (sg * r + y).abs()].into_iter().enumerate() {
            let x = (v - p.hist[i][0]) / (p.hist[i][1] - p.hist[i][0]) * p.bins[i] as f64;
            if x >= 0.0 && x < p.bins[i] as f64 {
                h[first + x as usize] += w;
            }
            first += p.bins[i];
        }
    }
}

/// n points; every value over n is the cross section
pub fn sum(p: &Par, x: &mut [f64; 6], n: u64) -> Out {
    let g = (0..60).fold(1.1f64, |g, _| (1.0 + g).powf(1.0 / 7.0));
    let a: [f64; 6] = std::array::from_fn(|j| g.powf(-(j as f64 + 1.0)));
    let mut o: Out = std::array::from_fn(|_| vec![0.0; 1 + p.bins.iter().sum::<usize>()]);
    for _ in 0..n {
        for j in 0..6 {
            let y = x[j] + a[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        for peak in [true, false] {
            if let Some((s, w)) = mass(p, x[0], peak) {
                lowest(p, s, w, x, &mut o);
                for c in 0..if p.quarks.is_empty() { 0 } else { 4 } {
                    event(p, s, w, x, (c / 2 == 0, c % 2 == 0), &mut o[1]);
                }
            }
        }
    }
    o
}

/// the pair's mass^2 s1, evenly in the resonance's arctangent or in its logarithm, and ds1 / du by the sum of both densities
/// (the cuts on the transverse momenta give no lower limit, as the pair recoils against the quark)
pub fn mass(p: &Par, u: f64, peak: bool) -> Option<(f64, f64)> {
    let (m2, g, lo, hi) = (p.mv * p.mv, p.mv * p.gv, (p.mass * p.mass).max(4.0 * p.ml * p.ml), p.energy * p.energy);
    let (ta, tb, l) = (((lo - m2) / g).atan(), ((hi - m2) / g).atan(), (hi / lo).ln());
    let s = if peak { m2 + g * (ta + (tb - ta) * u).tan() } else { lo * (l * u).exp() };
    (s > lo && s < hi).then(|| (s, 1.0 / (g / (((s - m2).powi(2) + g * g) * (tb - ta)) + 1.0 / (s * l))))
}

fn lowest(p: &Par, s: f64, ws: f64, u: &[f64; 6], o: &mut Out) {
    let tau = s / (p.energy * p.energy);
    let ym = -tau.ln() / 2.0;
    let y = ym * (2.0 * u[2] - 1.0);
    let (x1, x2) = (tau.sqrt() * y.exp(), tau.sqrt() * (-y).exp());
    let w = ws / s * 2.0 * ym;
    let ([a, b], [da, db]) = ([densities(p, &p.pdf, x1, s), beam2(p, &p.pdf, x2, s)], [densities(p, &p.change, x1, s), beam2(p, &p.change, x2, s)]);
    let cm = (1.0 - 4.0 * p.pt[0].max(p.pt[1]).powi(2) / s).max(0.0).sqrt();
    if cm == 0.0 {
        return;
    }
    let rs = s.sqrt();
    let pair = |c: f64| -> (V4, V4) {
        let t = (1.0 - c * c).max(0.0).sqrt();
        ([rs / 2.0, rs / 2.0 * t, 0.0, rs / 2.0 * c], [rs / 2.0, -rs / 2.0 * t, 0.0, -rs / 2.0 * c])
    };
    // cosine of l+ to the quark
    let c = cm * (2.0 * u[3] - 1.0);
    let (l, n) = pair(c);
    for &(i, j, v, class) in &p.pairs {
        let r = if p.neutral.is_empty() {
            let g = p.mv * p.gv;
            p.norm * s / ((s - p.mv * p.mv).powi(2) + g * g) * 3.0 / 8.0 * (1.0 - c) * (1.0 - c)
        } else {
            let q = neutral(p, class);
            let (e, d) = q.strengths(s);
            p.norm * s * 3.0 / 8.0 * (e * (1.0 - c) * (1.0 - c) + d * (1.0 + c) * (1.0 + c))
        };
        let r = r * v * w * 2.0 * cm;
        put(p, &mut o[0], &l, &n, y, &[r * a[i] * b[j], r * a[j] * b[i]]);
        put(p, &mut o[2], &l, &n, y, &[r * (a[i] * db[j] + da[i] * b[j]), r * (a[j] * db[i] + da[j] * b[i])]);
    }
    if !p.neutral.is_empty() && cm < 1.0 {
        let g = p.other.len() - 1;
        let t = cm.atanh();
        let c = (t * (2.0 * u[3] - 1.0)).tanh();
        let (l, n) = pair(c);
        // d sigma / d cos = 2 pi alpha^2 / s (1 + c^2) / (1 - c^2); norm is pi alpha^2 / 9
        let r = p.alpha_two_photons() * 2.0 * PI / s * (1.0 + c * c) * 2.0 * t * w;
        put(p, &mut o[3], &l, &n, y, &[r * a[g] * db[g], r * da[g] * b[g]]);
        put(p, &mut o[4], &l, &n, y, &[r * a[g] * b[g] / 2.0; 2]);
    }
}

impl Par {
    /// alpha^2 of the pair in pb
    fn alpha_two_photons(&self) -> f64 {
        self.norm * 9.0 / PI
    }
}

/// the quark along + z, the photon along - z. Choices: the pair's leptons towards the photon's direction and against it, or evenly in cos; z = s1 / s evenly in its
/// logarithm, where a heavy recoil needs a high energy, or evenly
fn event(p: &Par, s1: f64, ws: f64, u: &[f64; 6], (along, high): (bool, bool), o: &mut [f64]) {
    let zm = s1 / (p.energy * p.energy);
    let z = if high { zm.powf(u[1]) } else { zm + (1.0 - zm) * u[1] };
    let dz = 1.0 / (1.0 / (1.0 - zm) - 1.0 / (z * zm.ln()));
    let s = s1 / z;
    let rs = s.sqrt();
    if rs <= s1.sqrt() + p.mq {
        return;
    }
    let tau = s / (p.energy * p.energy);
    let ym = -tau.ln() / 2.0;
    let y = ym * (2.0 * u[2] - 1.0);
    let (a, b) = (densities(p, &p.pdf, tau.sqrt() * y.exp(), s1), beam2(p, &p.pdf, tau.sqrt() * (-y).exp(), s1));
    let m2 = p.mq * p.mq;
    let e = (s - m2) / (2.0 * rs);
    let (pa, k) = ([(s + m2) / (2.0 * rs), 0.0, 0.0, e], [e, 0.0, 0.0, -e]);
    let kf = kallen(s, m2, s1);
    let (ef, pf) = ((s + m2 - s1) / (2.0 * rs), kf / (2.0 * rs));
    let (c, wc) = two_sides(pf / ef, u[3]);
    let t = (1.0 - c * c).max(0.0).sqrt();
    let f = [ef, pf * t, 0.0, pf * c];
    let q = [rs - ef, -f[1], 0.0, -f[3]];
    let charged = p.neutral.is_empty();
    let mn = if charged { 1.0e-3 * p.ml } else { p.ml };
    let kl = kallen(s1, p.ml * p.ml, mn * mn);
    let beta = kl / (s1 + p.ml * p.ml - mn * mn);
    let (cl, wl) = if along { two_sides(beta, u[4]) } else { (1.0 - 2.0 * u[4], 2.0) };
    // both densities: 1/2, and 1 / (dcos/du) of two_sides at cl
    let peaked = beta / ((1.0 - beta * beta * cl * cl) * 2.0 * beta.atanh());
    let share = 1.0 / wl / (0.5 + peaked) * wl;
    let (l, n) = split(&q, s1, &k, (p.ml, mn), cl, 2.0 * PI * u[5]);
    // flux, spins of quark and photon (the colours give one), three-body phase space, densities
    let w = 1.0 / (8.0 * s) * ws / (2.0 * PI) * kf / (8.0 * PI * s) * wc / 2.0 * kl / (8.0 * PI * s1) * share / 2.0 * dz / z * 2.0 * ym * 4.0 * PI * p.alpha;
    // cuts first
    let out = |l: &V4, n: &V4| l[1].hypot(l[2]) < p.pt[0] || n[1].hypot(n[2]) < p.pt[1];
    if out(&l, &n) {
        return;
    }
    let back: V4 = std::array::from_fn(|i| -k[i]);
    let g = p.other.len() - 1;
    let fm = |leg, p: V4, m| Fermion { leg, p, m };
    let mut done: [Option<f64>; 4] = [None; 4];
    let mut sum = [0.0; 2];
    for &(i, v, class, anti) in &p.quarks {
        let lum = [v * a[i] * b[g], v * a[g] * b[i]];
        let amplitude = *done[class + 2 * anti as usize].get_or_insert_with(|| {
            let (x, y) = if anti { (fm(Leg::AntiOut, f, p.mq), fm(Leg::AntiIn, pa, p.mq)) } else { (fm(Leg::In, pa, p.mq), fm(Leg::Out, f, p.mq)) };
            let (lp, lm) = (fm(Leg::AntiOut, l, p.ml), fm(Leg::Out, n, mn));
            if charged {
                let c = Charged { kind: 0, heavy: true, compound: false, rs, m: [0.0; 4], gt: 0.0, mw: p.mv, gw: p.gv, c: 1.0, cut: 0.0, charges: None, real_products: false };
                144.0 * PI * p.norm * photon(&c, &[2.0 / 3.0, -1.0 / 3.0, 0.0, -1.0], &[x, y, lp, lm], &back)
            } else {
                let d: V4 = std::array::from_fn(|i| pa[i] - f[i]);
                144.0 * PI * p.norm * ncpair::squared_lines(&neutral(p, class), [s1, dot(&d, &d)], &[x, y], &[lp, lm], &back)
            }
        });
        for i in 0..2 {
            sum[i] += lum[i] * amplitude;
        }
    }
    put(p, o, &l, &n, y, &[w * sum[0], w * sum[1]]);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mass_of_the_quark_only_in_the_collinear_logarithm() {
        // rates at three masses in a geometric series: equal steps, as the rate is A + B log m
        let run = |mq: f64| {
            let lx: Vec<f64> = (0..41).map(|i| -11.0 + 11.0 * i as f64 / 40.0).collect();
            let flat = |c: f64| -> Vec<(f64, f64)> { lx.iter().map(|x| (c * (1.0 - x.exp()), -c * x.exp())).collect() };
            let p = Par { mq, ml: 0.1, mv: 80.4, gv: 2.1, energy: 2000.0, mass: 20.0, pt: [20.0, 20.0], eta: [1.0e3, 1.0e3], hist: [[0.0, 1.0]; 4], bins: [1; 4], alpha: 1.0 / 137.0, norm: 1.0, charges: None,
                neutral: vec![], pdf: vec![flat(1.0), flat(1.0)], change: vec![flat(0.0), flat(0.0)], lx, pairs: vec![], quarks: vec![(0, 1.0, 0, false)], scales: vec![0.0], other: vec![0, 1] };
            sum(&p, &mut [0.1, 0.2, 0.3, 0.4, 0.5, 0.6], 160000)[1][0]
        };
        let [a, b, c] = std::thread::scope(|t| [0.4, 0.025, 0.0015625].map(|m| t.spawn(move || run(m))).map(|h| h.join().unwrap()));
        assert!(b > a && ((c - b) / (b - a) - 1.0).abs() < 0.03, "{a} {b} {c}");
    }
}
