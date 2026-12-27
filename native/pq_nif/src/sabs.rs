//! Small-angle Bhabha scattering with one hard photon: the Monte Carlo loop of pq_ee_sabs.erl, which has the formulas and the
//! selections. Same lattice and same order of operations.
use crate::eehard::{boost, V4};
use std::f64::consts::PI;

const GEV2_PB: f64 = 3.8937937e8;
const STEP: f64 = 1.1347241384015194;

/// sqrt(s), alpha, m, omega, theta1, theta2, limits of the angle of p4
#[derive(Clone, Copy)]
pub struct Par(pub [f64; 8]);

pub fn sum(p: &Par, sel: &[(u8, f64, f64)], x: &mut [f64; 5], n: u64) -> Vec<f64> {
    let a: [f64; 5] = std::array::from_fn(|j| STEP.powf(-(j as f64 + 1.0)));
    let mut s = vec![0.0; sel.len()];
    for _ in 0..n {
        for j in 0..5 {
            let y = x[j] + a[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        if let Some((w, p3, k, p4)) = point(p, x) {
            for (q, se) in s.iter_mut().zip(sel) {
                if pass(se, p, &p3, &k, &p4) {
                    *q += w;
                }
            }
        }
    }
    s
}

fn vers(t: f64) -> f64 {
    let x = (t / 2.0).sin();
    2.0 * x * x
}

fn squared(s: f64, u: f64, s1: f64, u1: f64, t: f64, k1: f64, k3: f64, m2: f64) -> f64 {
    -4.0 * ((s * s + u * u + s1 * s1 + u1 * u1) / (t * k1 * k3)
        + 2.0 * m2 / (t * t) * ((s1 * s1 + u * u) / (k1 * k1) + (s * s + u1 * u1) / (k3 * k3)))
}

fn point(p: &Par, r: &[f64; 5]) -> Option<(f64, V4, V4, V4)> {
    let [rs, al, me, w0, t1, _, lo, hi] = p.0;
    let (s, e, m2) = (rs * rs, rs / 2.0, me * me);
    let a0 = if lo == t1 { w0 * m2 / e } else { 0.01 * s };
    let la = (0.99 * s / a0).ln();
    let k3 = a0 * (r[0] * la).exp();
    let e4 = (s - k3) / (2.0 * rs);
    let xg = 1.0 - e4 / e;
    let (tm, q4) = (m2 * xg * xg / (1.0 - xg), 2.0 * e * e4);
    let v1 = (tm + q4 * vers(lo)).ln();
    let lv = (tm + q4 * vers(hi)).ln() - v1;
    let t = -(v1 + r[1] * lv).exp();
    let v = ((-t - tm) / q4).clamp(0.0, 2.0);
    let fl = 1.0 - 2.0 * m2 * xg * xg / (-t * (1.0 + (1.0 - xg) * (1.0 - xg)));
    let w2 = m2 + k3;
    let w = w2.sqrt();
    let a = w2 + m2 - t;
    let d = (a * a - 4.0 * m2 * w2).sqrt();
    let y0 = 2.0 * m2 / (a + d);
    let ly = ((a + d) / (2.0 * w2) / y0).ln();
    let y = y0 * (r[2] * ly).exp();
    let k1 = k3 * y;
    let s4 = (v * (2.0 - v)).sqrt();
    let p4 = [e4, e4 * s4, 0.0, -e4 * (1.0 - v)];
    let q = [rs - e4, -e4 * s4, 0.0, e4 * (1.0 - v)];
    let g = e * (q[0] - q[3]) / w;
    let f = (e + g) / (q[0] + w);
    let (ax, az) = (-f * q[1], e - f * q[3]);
    let an = (ax * ax + az * az).sqrt();
    let (ax, az) = (ax / an, az / an);
    let ks = k3 / (2.0 * w);
    let o = (2.0 * w2 * (y - y0) / d).clamp(0.0, 2.0);
    let (cs, ss, ph) = (1.0 - o, (o * (2.0 - o)).sqrt(), 2.0 * PI * r[3]);
    let (sc, sn) = (ss * ph.cos(), ss * ph.sin());
    let k = boost(&q, w, &[ks, ks * (cs * ax - sn * az), ks * sc, ks * (cs * az + sn * ax)]);
    if k[0] < w0 {
        return None;
    }
    let p3 = [q[0] - k[0], q[1] - k[1], q[2] - k[2], q[3] - k[3]];
    let (s1, us, uq) = (2.0 * dot(&p3, &p4), -2.0 * e * (p3[0] + p3[3]), -2.0 * e * e4 * (2.0 - v));
    let ee = 4.0 * PI * al;
    let wt = GEV2_PB / (2.0 * s) / (16.0 * PI * PI * s) / (16.0 * PI * PI * d) * ee * ee * ee * squared(s, us, s1, uq, t, k1, k3, m2) * fl * k3 * la * -t * lv * k1 * ly * 2.0 * PI;
    Some((wt, p3, k, p4))
}

fn dot(a: &V4, b: &V4) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}

fn theta(a: &V4) -> f64 {
    (a[1] * a[1] + a[2] * a[2]).sqrt().atan2(a[3])
}

fn pass(&(kind, z, t0): &(u8, f64, f64), p: &Par, p3: &V4, k: &V4, p4: &V4) -> bool {
    let [rs, _, _, _, t1, t2, lo, _] = p.0;
    if kind < 3 && lo != t1 {
        return false;
    }
    let e = rs / 2.0;
    let a3 = theta(p3);
    let inside = |a: f64| a > t1 && a < t2;
    // the photon's energy if it is within 0.010 rad of the lepton
    let near = |q: &V4| if dot(q, k) < q[0] * k[0] * 4.999958333472222e-5 { k[0] } else { 0.0 };
    match kind {
        0 => inside(a3) && 2.0 * dot(p3, p4) > z * rs * rs,
        1 => inside(a3) && (p3[0] + near(p3)) * (p4[0] + near(p4)) > z * e * e,
        2 => inside(a3) && p3[0] > z * e && p4[0] > z * e,
        _ => {
            let hits = [(a3, p3[0]), (theta(k), k[0]), (theta(p4), p4[0])].map(|(a, en)| if en > z * e { a } else { -1.0 });
            a3 >= t0 && PI - theta(p4) >= t0 && hits.iter().any(|&a| inside(a)) && hits.iter().any(|&a| inside(PI - a))
        }
    }
}
