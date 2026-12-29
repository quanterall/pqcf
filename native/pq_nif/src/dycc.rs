//! u antid -> nu l+ gamma in the centre of mass, with all masses and the W's width: the loop of pq_dy_cc.erl, in total and in bins of the lepton's energy and angle.
//! Three sets of variables, of which every point uses all: the photon along the lepton with the W at s; along the quarks with the W at s', with s - s'
//! evenly in its logarithm, or s' evenly in the resonance's arctangent. Their weights are shares of the sum of the densities.
use crate::eehard::{Leg, V4};
use crate::topline::{Fermion, Par as Amplitude, dot, kallen, one_side, photon, split, two_sides};
use std::f64::consts::PI;

const STEP: f64 = 1.1347241384015194;

pub struct Par {
    pub s: f64,
    /// up, down, neutrino, lepton
    pub m: [f64; 4],
    pub mw: f64,
    pub gw: f64,
    /// charges of up, down, neutrino and lepton (the particle's, - 1)
    pub q: [f64; 4],
    /// least energy of the photon
    pub cut: f64,
    /// greatest energy of the lepton
    pub top: f64,
    pub bins: usize,
}

/// sum over n points relative to the lowest order in units of alpha / (4 pi): {total, bins in the lepton's energy up to rs / 2, bins in its cosine to the up quark}
pub fn sum(p: &Par, x: &mut [f64; 5], n: u64) -> (f64, Vec<f64>, Vec<f64>) {
    let a: [f64; 5] = std::array::from_fn(|j| STEP.powf(-(j as f64 + 1.0)));
    let (mut t, mut e, mut c) = (0.0, vec![0.0; p.bins], vec![0.0; p.bins]);
    let half = p.s.sqrt() / 2.0;
    let put = |b: &mut Vec<f64>, z: f64, w: f64| {
        let i = ((z * p.bins as f64) as usize).min(p.bins - 1);
        b[i] += w;
    };
    for _ in 0..n {
        for j in 0..5 {
            let y = x[j] + a[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        for channel in 0..3 {
            let Some((w, l)) = point(p, x, channel) else { continue };
            if l[0] > p.top {
                continue;
            }
            t += w;
            if p.bins > 0 {
                put(&mut e, l[0] / half, w);
                put(&mut c, (1.0 + l[3] / (l[1] * l[1] + l[2] * l[2] + l[3] * l[3]).sqrt()) / 2.0, w);
            }
        }
    }
    (t, e, c)
}

fn point(p: &Par, u: &[f64; 5], channel: usize) -> Option<(f64, V4)> {
    let (w, l, k) = event(p, &[u[0], u[1], u[2], u[3]], channel)?;
    Some((w * photon(&amplitude(p), &p.q, &l, &k), l[2].p))
}

pub fn amplitude(p: &Par) -> Amplitude {
    Amplitude { kind: 0, heavy: true, compound: false, rs: p.s.sqrt(), m: [0.0; 4], gt: 0.0, mw: p.mw, gw: p.gw, c: 1.0, cut: 0.0, charges: Some(p.q), real_products: false }
}

/// up, antidown, lepton, neutrino and the photon of one point, and the weight that belongs to the sum of squares
pub fn event(p: &Par, u: &[f64; 4], channel: usize) -> Option<(f64, [Fermion; 4], V4)> {
    let [mu, md, mn, ml] = p.m;
    let (s, rs) = (p.s, p.s.sqrt());
    let lo = (mn + ml) * (mn + ml);
    let (d0, d1) = (2.0 * p.cut * rs, s - lo);
    if d0 >= d1 {
        return None;
    }
    // 3 u^2 - 2 u^3 where the integrand does not vanish at the ends
    let smooth = |u: f64| (u * u * (3.0 - 2.0 * u), 6.0 * u * (1.0 - u));
    let ((v0, w0), (v1, w1), (v2, w2)) = (smooth(u[0]), smooth(u[1]), smooth(u[2]));
    let (m2, g) = (p.mw * p.mw, p.mw * p.gw);
    let n = |x: f64| (x - m2) * (x - m2) + g * g;
    let l = (d1 / d0).ln();
    let (ta, tb) = (((lo - m2) / g).atan(), ((s - d0 - m2) / g).atan());
    let d = if channel < 2 { d0 * (v0 * l).exp() } else { s - m2 - g * (ta + (tb - ta) * v0).tan() };
    let s1 = s - d;
    if s1 <= lo || d < d0 {
        return None;
    }
    // densities in d
    let (flat, peak) = (1.0 / (d * l), g / (n(s1) * (tb - ta)));
    let e = d / (2.0 * rs);
    let ki = kallen(s, mu * mu, md * md);
    let pi = ki / (2.0 * rs);
    let (eu, ed) = ((s + mu * mu - md * md) / (2.0 * rs), (s + md * md - mu * mu) / (2.0 * rs));
    let (c, wc) = if channel == 0 { (1.0 - 2.0 * v1, 2.0) } else { two_sides(pi / eu.max(ed), v1) };
    let k = [e, e * (1.0 - c * c).max(0.0).sqrt(), 0.0, e * c];
    let pq = [rs - e, -k[1], 0.0, -k[3]];
    let kf = kallen(s1, ml * ml, mn * mn);
    let (cl, wl) = if channel == 0 { one_side(kf / (s1 + ml * ml - mn * mn), v2) } else { (1.0 - 2.0 * v2, 2.0) };
    let (pl, pn) = split(&pq, s1, &k, (ml, mn), cl, 2.0 * PI * u[3]);
    let (pu, pd) = ([eu, 0.0, 0.0, pi], [ed, 0.0, 0.0, -pi]);
    // the angular densities without their norms: 1 / (l.k), and 1 / (u.k) + 1 / (d.k); the shares need no more
    let a = 1.0 / (dot(&pl, &k) * n(s));
    let b = (1.0 / dot(&pu, &k) + 1.0 / dot(&pd, &k)) / n(s1);
    let share = match channel {
        0 => a / (a + b) / flat,
        _ => b / (a + b) / (flat + peak),
    };
    let f = |leg, p, m| Fermion { leg, p, m };
    let legs = [f(Leg::In, pu, mu), f(Leg::AntiIn, pd, md), f(Leg::AntiOut, pl, ml), f(Leg::Out, pn, mn)];
    // phase space over that of the pair at s alone, e^2 = (4 pi)^2 alpha / (4 pi); the lowest order's sum of squares is 16 (u.l)^2 -> 4 s^2 / 3 over the angles
    let w = d / (8.0 * PI * s) * wc / 2.0 * (kf / s1) * wl / 2.0 / (2.0 * PI) * share * w0 * w1 * w2;
    Some((w * 16.0 * PI * PI * n(s) / (4.0 * s * s / 3.0), legs, k))
}

/// d(hard photons) / d cos of the lepton's angle to the up quark at cos = c, without a Monte Carlo method, relative to the lowest order over all angles in units of
/// alpha / (4 pi). ds: nodes and weights in d = s - s', the photon's energy times 2 sqrt(s); xs: nodes and weights on (0, 1) for each of the panels in the
/// logarithm of 1 - beta cos(angle to a charged particle); turns: points in the azimuth.
/// The sphere of the photon is shared between the directions of lepton, up and down quark by the squares of their collinear factors.
pub fn at_angle(p: &Par, c: f64, ds: &[(f64, f64)], xs: &[(f64, f64)], panels: usize, turns: usize) -> f64 {
    let [mu, md, mn, ml] = p.m;
    let (s, rs, m2, g) = (p.s, p.s.sqrt(), p.mw * p.mw, p.mw * p.gw);
    let pi = kallen(s, mu * mu, md * md) / (2.0 * rs);
    let (eu, ed) = ((s + mu * mu - md * md) / (2.0 * rs), (s + md * md - mu * mu) / (2.0 * rs));
    let (pu, pd) = ([eu, 0.0, 0.0, pi], [ed, 0.0, 0.0, -pi]);
    let n = (1.0 - c * c).max(0.0).sqrt();
    // axis, a vector across it, and 1 - velocity
    let axes = [([n, c], [c, -n], ml * ml / (0.5 * s)), ([0.0, 1.0], [1.0, 0.0], mu * mu / (eu * (eu + pi))), ([0.0, -1.0], [1.0, 0.0], md * md / (ed * (ed + pi)))];
    let amplitude = Amplitude { kind: 0, heavy: true, compound: false, rs, m: [0.0; 4], gt: 0.0, mw: p.mw, gw: p.gw, c: 1.0, cut: 0.0, charges: Some(p.q), real_products: false };
    let f = |leg, p, m| Fermion { leg, p, m };
    let mut total = 0.0;
    for &(d, wd) in ds {
        let (e, s1) = (d / (2.0 * rs), s - d);
        if s1 <= (mn + ml) * (mn + ml) {
            continue;
        }
        let mut sum = 0.0;
        for (i, (z, x, b)) in axes.iter().enumerate() {
            let (t0, t1) = (b.ln(), (2.0 - b).ln());
            for j in 0..panels {
                for &(u, wu) in xs {
                    let q = (t0 + (t1 - t0) * (j as f64 + u) / panels as f64).exp();
                    // 1 - cos of the angle to the axis
                    let v = ((q - b) / (1.0 - b)).clamp(0.0, 2.0);
                    let (cg, sg) = (1.0 - v, (v * (2.0 - v)).sqrt());
                    let mut ring = 0.0;
                    for k in 0..turns {
                        // the whole turn: with the W's width the square has a part that is odd across the plane of the pair
                        let phi = 2.0 * PI * (k as f64 + 0.5) / turns as f64;
                        let (a, y) = (sg * phi.cos(), sg * phi.sin());
                        let h = [cg * z[0] + a * x[0], y, cg * z[1] + a * x[1]];
                        let r = [(h[0] - n) * (h[0] - n) + y * y + (h[2] - c) * (h[2] - c), h[0] * h[0] + y * y + (h[2] - 1.0) * (h[2] - 1.0), h[0] * h[0] + y * y + (h[2] + 1.0) * (h[2] + 1.0)];
                        let near: [f64; 3] = std::array::from_fn(|m| 1.0 / (if m == i { q } else { axes[m].2 + (1.0 - axes[m].2) * r[m] / 2.0 }).powi(2));
                        // the lepton's energy: (sqrt(s) - e) E + e cos p = (s' + ml^2 - mn^2) / 2
                        let cl = 1.0 - if i == 0 { v } else { r[0] / 2.0 };
                        let (aa, bb, cc) = (rs - e, e * cl, (s1 + ml * ml - mn * mn) / 2.0);
                        let (den, root) = (aa * aa - bb * bb, cc * cc - ml * ml * (aa * aa - bb * bb));
                        if root <= 0.0 {
                            continue;
                        }
                        let el = (aa * cc - bb * root.sqrt()) / den;
                        let q2 = el * el - ml * ml;
                        if q2 <= 0.0 {
                            continue;
                        }
                        let ql = q2.sqrt();
                        let (kk, pl) = ([e, e * h[0], e * h[1], e * h[2]], [el, ql * n, 0.0, ql * c]);
                        let pn = [rs - e - el, -kk[1] - pl[1], -kk[2], -kk[3] - pl[3]];
                        let m = photon(&amplitude, &p.q, &[f(Leg::In, pu, mu), f(Leg::AntiIn, pd, md), f(Leg::AntiOut, pl, ml), f(Leg::Out, pn, mn)], &kk);
                        ring += near[i] / (near[0] + near[1] + near[2]) * m * ql / (aa + bb * el / ql).abs();
                    }
                    sum += ring * wu * q / (1.0 - b) * (t1 - t0) / panels as f64 * 2.0 * PI / turns as f64;
                }
            }
        }
        // e de d(photon) / (2 (2 pi)^3) times p^2 dp / (2 E (2 pi)^3) 2 pi delta, over the pair's 1 / (8 pi)
        total += sum * wd * e / (2.0 * rs) / (2.0 * (2.0 * PI).powi(3)) / (4.0 * (2.0 * PI).powi(3)) * 2.0 * PI * 2.0 * PI * 8.0 * PI;
    }
    total * 16.0 * PI * PI * ((s - m2) * (s - m2) + g * g) / (4.0 * s * s / 3.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eehard::mink;
    use crate::topline::line;

    #[test]
    fn lowest_order_squared() {
        let f = |leg, p| Fermion { leg, p, m: 1.0e-6 };
        let (u, d) = ([50.0, 0.0, 0.0, 50.0], [50.0, 0.0, 0.0, -50.0]);
        for c in [-0.7, 0.2, 0.9f64] {
            let x = 50.0 * (1.0 - c * c).sqrt();
            let (l, n) = ([50.0, x, 0.0, 50.0 * c], [50.0, -x, 0.0, -50.0 * c]);
            let mut o = 0.0;
            for a in line(&f(Leg::In, u), &f(Leg::AntiIn, d)) {
                for b in line(&f(Leg::AntiOut, l), &f(Leg::Out, n)) {
                    let z = mink(&a, &b);
                    o += z.0 * z.0 + z.1 * z.1;
                }
            }
            let e = 16.0 * dot(&u, &l) * dot(&u, &l);
            assert!((o / e - 1.0).abs() < 1.0e-9, "{c} {o} {e}");
        }
    }

    /// the bins add up to the total
    #[test]
    fn bins_add_up() {
        let p = Par { s: 40000.0, m: [0.066, 0.066, 1.0e-6, 0.10566], mw: 80.35, gw: 2.087, q: [2.0 / 3.0, -1.0 / 3.0, 0.0, -1.0], cut: 0.01, top: 95.0, bins: 20 };
        let (t, e, c) = sum(&p, &mut [0.1, 0.2, 0.3, 0.4, 0.5], 2000);
        for b in [e, c] {
            assert!((b.iter().sum::<f64>() / t - 1.0).abs() < 1.0e-12);
        }
    }

    /// over all angles it is the Monte Carlo loop's result
    #[test]
    fn angles_add_up() {
        let p = Par { s: 14400.0, m: [0.5, 0.5, 1.0e-6, 0.5], mw: 80.35, gw: 2.087, q: [2.0 / 3.0, -1.0 / 3.0, 0.0, -1.0], cut: 0.5, top: 1.0e9, bins: 0 };
        let gauss = |a: f64, b: f64| [(-0.8611363115940526, 0.34785484513745385), (-0.33998104358485626, 0.6521451548625461), (0.33998104358485626, 0.6521451548625461), (0.8611363115940526, 0.34785484513745385)]
            .map(|(x, w)| ((a + b) / 2.0 + (b - a) / 2.0 * x, (b - a) / 2.0 * w));
        let (d0, peak) = (2.0 * 0.5 * 120.0, 14400.0 - 80.35 * 80.35);
        let mut cuts: Vec<f64> = (0..8).map(|j| d0 * (4000.0f64 / d0).powf(j as f64 / 7.0)).collect();
        cuts.extend([-2000.0, -900.0, -400.0, -180.0, 0.0, 180.0, 400.0, 900.0, 2000.0, 4000.0, 6400.0].map(|x: f64| peak + x));
        let ds: Vec<(f64, f64)> = cuts.windows(2).flat_map(|w| gauss(w[0], w[1])).collect();
        let xs = gauss(0.0, 1.0);
        let all: f64 = (0..4).flat_map(|j| gauss(-1.0 + 0.5 * j as f64, -0.5 + 0.5 * j as f64)).map(|(c, w)| w * at_angle(&p, c, &ds, &xs, 4, 12)).sum();
        let n = 400_000;
        let t = sum(&p, &mut [0.1, 0.2, 0.3, 0.4, 0.5], n).0 / n as f64;
        assert!((all / t - 1.0).abs() < 0.01, "{all} {t}");
    }
}
