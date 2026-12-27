//! q qbar -> gamma g g: the Monte Carlo loop of pq_qq_prompt.erl, which has the formulas. Same lattice, same order of operations.
use crate::eehard::{dot, propagate, slash, u_spinor, v_spinor, Cx, V4};
use std::f64::consts::PI;

const GEV2_PB: f64 = 3.8937937e8;
const STEP: f64 = 1.1347241384015194;

/// sqrt(s), alpha, alpha_s, charge, mass, omega, cos_max, Mgg
#[derive(Clone, Copy)]
pub struct Par(pub [f64; 8]);

pub fn sum(p: &Par, x: &mut [f64; 5], n: u64) -> [f64; 4] {
    let a: [f64; 5] = std::array::from_fn(|j| STEP.powf(-(j as f64 + 1.0)));
    let mut s = [0.0; 4];
    for _ in 0..n {
        for j in 0..5 {
            let y = x[j] + a[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        if let Some(w) = point(p, x) {
            for j in 0..4 {
                s[j] += w[j];
            }
        }
    }
    s
}

fn point(p: &Par, u: &[f64; 5]) -> Option<[f64; 4]> {
    let [rs, al, als, qf, m, w0, cm, mgg] = p.0;
    let (s, e) = (rs * rs, rs / 2.0);
    let la = (w0 / (1.0 - w0)).ln();
    let lx = (s / (mgg * mgg) - 1.0).ln() - la;
    let r = (la + u[0] * lx).exp();
    let x = r / (1.0 + r);
    let eta = cm.atanh();
    let c = (eta * (2.0 * u[1] - 1.0)).tanh();
    let si = (1.0 - c * c).sqrt();
    let eg = e * x;
    let kg = [eg, eg * si, 0.0, eg * c];
    let b = x / (2.0 - x);
    let t = b.atanh();
    let z = (t * (2.0 * u[2] - 1.0)).tanh();
    let cs = z / b;
    let ss = (1.0 - cs * cs).max(0.0).sqrt();
    let ph = 2.0 * PI * u[3];
    let eh = e * (1.0 - x / 2.0);
    let (e1, l1, pt) = (eh * (1.0 + z), eh * (b + cs), e * (1.0 - x).sqrt() * ss);
    let (tx, ty) = (pt * ph.cos(), pt * ph.sin());
    let k1 = [e1, -l1 * si + tx * c, ty, -l1 * c - tx * si];
    let k2 = [rs - eg - e1, -eg * si - k1[1], -k1[2], -eg * c - k1[3]];
    let inside = |k: &V4| k[0] > w0 * e && k[3].abs() < cm * k[0];
    if !(inside(&k1) && inside(&k2)) {
        return None;
    }
    let beta = (1.0 - m * m / (e * e)).sqrt();
    let w = GEV2_PB / (2.0 * s * beta) / 2.0 * s / (2.0 * PI) * x / (16.0 * PI) / (16.0 * PI) * x * (1.0 - x) * lx * (1.0 - c * c) * 2.0 * eta * (1.0 - z * z) / b * 2.0 * t
        * 4.0 * PI * al * qf * qf * 16.0 * PI * PI * als * als / 9.0;
    Some(squared(e, m, &kg, &k1, &k2).map(|v| w * v))
}

fn squared(e: f64, m: f64, kg: &V4, k1: &V4, k2: &V4) -> [f64; 4] {
    let p = (e * e - m * m).sqrt();
    let (pq, pa) = ([e, 0.0, 0.0, p], [e, 0.0, 0.0, -p]);
    let ks = [kg, k1, k2];
    let es = ks.map(pols);
    let u = [0, 1].map(|h| u_spinor(e, m, h));
    let v = [0, 1].map(|h| v_spinor(e, m, h));
    // [boson][polarisation][helicity]: the line's end with one boson attached
    let ends = |quark: bool| -> [[[[f64; 8]; 2]; 2]; 3] {
        std::array::from_fn(|i| {
            let k = ks[i];
            let (q, d) = if quark { (comb(1.0, &pq, -1.0, k), -2.0 * mink(&pq, k)) } else { (comb(1.0, k, -1.0, &pa), -2.0 * mink(&pa, k)) };
            std::array::from_fn(|l| std::array::from_fn(|h| propagate(&q, m, d, &slash(&es[i][l], 1.0, 1.0, if quark { &u[h] } else { &v[h] }))))
        })
    };
    let (us, vs) = (ends(true), ends(false));
    let mut o = [0.0; 4];
    for (g, eg) in es[0].iter().enumerate() {
        for (a, e1) in es[1].iter().enumerate() {
            for (b, e2) in es[2].iter().enumerate() {
                let d = 1.0 / (2.0 * mink(k1, k2));
                let j = comb(2.0 * d * mink(k2, e1), e2, -2.0 * d * mink(k1, e2), e1);
                let j = comb(1.0, &j, d * mink(e1, e2), &comb(1.0, k1, -1.0, k2));
                for hq in 0..2 {
                    let (ug, u1, u2) = (&us[0][g][hq], &us[1][a][hq], &us[2][b][hq]);
                    let on = |x: &V4, y: &[f64; 8]| slash(x, 1.0, 1.0, y);
                    let (ju, jug) = (on(&j, &u[hq]), on(&j, ug));
                    let (g1, g2, a1, a2) = (on(eg, u1), on(eg, u2), on(e1, ug), on(e2, ug));
                    let (b1, b2) = (on(e2, u1), on(e1, u2));
                    for ha in 0..2 {
                        let (vg, v1, v2) = (&vs[0][g][ha], &vs[1][a][ha], &vs[2][b][ha]);
                        let y = add(dot(&v[ha], &jug), dot(vg, &ju));
                        let x = add(add(add(dot(v2, &g1), dot(v2, &a1)), dot(vg, &b1)), y);
                        let w = add(add(add(dot(v1, &g2), dot(v1, &a2)), dot(vg, &b2)), (-y.0, -y.1));
                        o[2 * hq + ha] += 16.0 / 3.0 * (x.0 * x.0 + x.1 * x.1 + w.0 * w.0 + w.1 * w.1) - 4.0 / 3.0 * (x.0 * w.0 + x.1 * w.1);
                    }
                }
            }
        }
    }
    o
}

fn pols(k: &V4) -> [V4; 2] {
    let [e, x, y, z] = *k;
    let t = (x * x + y * y).sqrt();
    if t > 1.0e-12 * e {
        [[0.0, x * z / (e * t), y * z / (e * t), -t / e], [0.0, -y / t, x / t, 0.0]]
    } else {
        [[0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]]
    }
}

fn comb(a: f64, x: &V4, b: f64, y: &V4) -> V4 {
    std::array::from_fn(|i| a * x[i] + b * y[i])
}

fn mink(a: &V4, b: &V4) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}

fn add(a: Cx, b: Cx) -> Cx {
    (a.0 + b.0, a.1 + b.1)
}
