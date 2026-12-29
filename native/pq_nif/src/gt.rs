//! Single top quarks in the t channel from a gluon: g u -> t bbar d and g dbar -> t bbar ubar (the gluon at the line of the top quark), g b -> t d ubar (at the
//! light line). Loop of pq_top_hadron.erl. The amplitudes are topline's with the gluon's momentum reversed; small masses of the quarks into which the gluon
//! splits keep the collinear region finite.
#![allow(clippy::needless_range_loop)] // the indices are those of the formulas
use crate::eehard::{Leg, V4};
use crate::topline::{Fermion, kallen, line, one_side, pols, radiating, split, two_sides};
use std::f64::consts::PI;

const GEV2_PB: f64 = 3.8937937e8;

pub struct Par {
    /// 0: g u, 1: g dbar, 2: g b
    pub kind: i64,
    pub rs: f64,
    pub mt: f64,
    /// of the quarks from the gluon; the others have none
    pub mq: f64,
    pub mw: f64,
    /// g^4 of the weak coupling times alpha_s
    pub c: f64,
}

pub fn sum(p: &Par, x: &mut [f64; 4], n: u64) -> f64 {
    let g = (0..60).fold(1.1f64, |g, _| (1.0 + g).powf(1.0 / 5.0));
    let a: [f64; 4] = std::array::from_fn(|j| g.powf(-(j as f64 + 1.0)));
    let mut o = 0.0;
    for _ in 0..n {
        for j in 0..4 {
            let y = x[j] + a[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        let y = point(p, x).map_or(0.0, |(l, k, w)| w * squared(&l, &k, &pols(&k)));
        if y.is_finite() {
            o += y;
        }
    }
    o
}

/// spins summed, both currents left-handed; l: the line with the gluon (from, to), the other line (from, to)
fn squared(l: &[Fermion; 4], k: &V4, es: &[V4]) -> f64 {
    let plain = line(&l[2], &l[3]);
    let mut o = 0.0;
    for e in es {
        for x in radiating(&l[0], &l[1], k, e, (0.0, 0.0)) {
            for y in &plain {
                let z = crate::eehard::mink(&x, y);
                o += z.0 * z.0 + z.1 * z.1;
            }
        }
    }
    o
}

/// momenta and weight in pb: the gluon along + z. s1 is the mass^2 of the pair from the gluon, evenly in log s1, the exchanged W in log(M^2 - t)
fn point(p: &Par, u: &[f64; 4]) -> Option<([Fermion; 4], V4, f64)> {
    let (s, m) = (p.rs * p.rs, p.mq);
    let heavy = p.kind < 2;
    // the pair's masses (the one with the collinear peak first) and that of the third particle
    let (m1, m2, m3) = if heavy { (m, p.mt, 0.0) } else { (m, m, p.mt) };
    let (lo, hi) = ((m1 + m2).powi(2), (p.rs - m3).powi(2));
    if lo >= hi {
        return None;
    }
    let l = (hi / lo).ln();
    let s1 = lo * (l * u[0]).exp();
    let pf = kallen(s, s1, m3 * m3) / (2.0 * p.rs);
    let (e, w2) = (p.rs / 2.0, p.mw * p.mw);
    let e3 = (pf * pf + m3 * m3).sqrt();
    // t = (q - p3)^2 = m3^2 - 2 e (e3 - pf c3), c3 to the incoming quark
    let (tn, tx) = (2.0 * e * (e3 - pf) - m3 * m3, 2.0 * e * (e3 + pf) - m3 * m3);
    let lt = ((w2 + tx) / (w2 + tn)).ln();
    let d = (w2 + tn) * (lt * u[1]).exp();
    let c3 = ((e3 - (d - w2 + m3 * m3) / (2.0 * e)) / pf).clamp(-1.0, 1.0);
    let s3 = (1.0 - c3 * c3).max(0.0).sqrt();
    let (g, q): (V4, V4) = ([e, 0.0, 0.0, e], [e, 0.0, 0.0, -e]);
    let p3 = [e3, pf * s3, 0.0, -pf * c3];
    let pair = [p.rs - e3, -p3[1], 0.0, -p3[3]];
    let ks = kallen(s1, m1 * m1, m2 * m2) / (2.0 * s1.sqrt());
    let b = ks / (ks * ks + m1 * m1).sqrt();
    let (c, wc) = if heavy { one_side(b, u[2]) } else { two_sides(b, u[2]) };
    let (a, z) = split(&pair, s1, &g, (m1, m2), c, 2.0 * PI * u[3]);
    let f = |leg, p, m| Fermion { leg, p, m };
    let l4 = match p.kind {
        0 => [f(Leg::AntiOut, a, m), f(Leg::Out, z, p.mt), f(Leg::In, q, 0.0), f(Leg::Out, p3, 0.0)],
        1 => [f(Leg::AntiOut, a, m), f(Leg::Out, z, p.mt), f(Leg::AntiOut, p3, 0.0), f(Leg::AntiIn, q, 0.0)],
        _ => [f(Leg::AntiOut, a, m), f(Leg::Out, z, m), f(Leg::In, q, 0.0), f(Leg::Out, p3, p.mt)],
    };
    // three bodies: ds1 / (2 pi), dt dphi / (32 pi^2 e rs) with the azimuth integrated, pair in its rest frame
    let phase = s1 * l / (2.0 * PI) * d * lt / (2.0 * e) * 2.0 * PI / (16.0 * PI * PI * p.rs) * ks * wc * 2.0 * PI / (16.0 * PI * PI * s1.sqrt());
    // g^4 / 4, 4 pi alpha_s, colour 1/2, spins 1/4, flux 1 / (2 s)
    let w = GEV2_PB * p.c / 4.0 * 4.0 * PI / 2.0 / 4.0 / (2.0 * s) * phase / (d * d);
    Some((l4, [-g[0], 0.0, 0.0, -g[3]], w))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn par(kind: i64, rs: f64, mq: f64) -> Par {
        Par { kind, rs, mt: 172.9, mq, mw: 80.399, c: 1.0 }
    }

    /// momenta add up, all particles are on their mass shells, and with k for the polarisation the amplitude vanishes
    #[test]
    fn the_gluon_current_is_conserved() {
        for kind in 0..3 {
            let p = par(kind, 400.0, 1.0);
            let (l, k, w) = point(&p, &[0.6, 0.4, 0.3, 0.2]).unwrap();
            assert!(w > 0.0);
            let sg = |f: &Fermion| if matches!(f.leg, Leg::In | Leg::AntiIn) { 1.0 } else { -1.0 };
            for i in 0..4 {
                let t: f64 = l.iter().map(|f| sg(f) * f.p[i]).sum::<f64>() - k[i];
                assert!(t.abs() < 1.0e-9 * p.rs, "{kind} {i} {t}");
            }
            let (a, b) = (squared(&l, &k, &[k]) / (k[0] * k[0]), squared(&l, &k, &pols(&k)));
            assert!(b > 0.0 && a < 1.0e-16 * b, "{kind} {a} {b}");
        }
    }

    /// the mass of the light quarks only in alpha_s / (2 pi) int dz (z^2 + (1 - z)^2) / 2 log(mu^2 / m^2) sigma(z s)
    #[test]
    fn collinear_logarithm() {
        let (rs, n, w2, t2) = (600.0f64, 400_000, 80.399f64.powi(2), 172.9f64.powi(2));
        let run = |m| sum(&par(0, rs, m), &mut [0.1, 0.2, 0.3, 0.4], n) / n as f64;
        let step = (run(0.05) - run(0.5)) / 100.0f64.ln();
        // the lowest order b u -> t d with g^4 = 1
        let born = |s: f64| if s <= t2 { 0.0 } else { GEV2_PB * (s - t2).powi(2) / (64.0 * PI * s * w2 * (s - t2 + w2)) };
        let k = 20_000;
        let want: f64 = (0..k).map(|i| (i as f64 + 0.5) / k as f64).map(|z| (z * z + (1.0 - z).powi(2)) / 2.0 * born(z * rs * rs)).sum::<f64>() / k as f64 / (2.0 * PI);
        assert!((step / want - 1.0).abs() < 0.01, "{step} {want}");
    }
}
