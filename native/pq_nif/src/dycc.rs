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
    let amplitude = Amplitude { kind: 0, heavy: true, compound: false, rs, m: [0.0; 4], gt: 0.0, mw: p.mw, gw: p.gw, c: 1.0, cut: 0.0, charges: Some(p.q), real_products: false };
    let m = photon(&amplitude, &p.q, &[f(Leg::In, pu, mu), f(Leg::AntiIn, pd, md), f(Leg::AntiOut, pl, ml), f(Leg::Out, pn, mn)], &k);
    // phase space over that of the pair at s alone, e^2 = (4 pi)^2 alpha / (4 pi); the lowest order's sum of squares is 16 (u.l)^2 -> 4 s^2 / 3 over the angles
    let w = d / (8.0 * PI * s) * wc / 2.0 * (kf / s1) * wl / 2.0 / (2.0 * PI) * share * w0 * w1 * w2;
    Some((w * 16.0 * PI * PI * m * n(s) / (4.0 * s * s / 3.0), pl))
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
}
