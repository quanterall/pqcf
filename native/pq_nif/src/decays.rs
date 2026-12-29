//! One photon in the decay of a W, Z or Higgs boson at rest into two fermions: the loop of pq_decay_photon.erl over the photon's energy and the
//! invariant k.p1, with the spin sums as traces of Dirac matrices. For the W boson the amplitude is in the three gauge-invariant parts of arXiv:hep-ph/0303260.
#![allow(clippy::needless_range_loop)] // the indices are those of the formulas
use nalgebra::Complex;
use std::f64::consts::PI;

type C = Complex<f64>;
type M4 = [[C; 4]; 4];
type V = [f64; 4];
const O: C = C::new(0.0, 0.0);
const COLS: usize = 5;
const END: f64 = 0.001;

pub struct Par {
    /// 0 W, 1 Z, 2 Higgs
    pub kind: u8,
    pub m: f64,
    /// masses of the charged fermion and of its partner
    pub f: [f64; 2],
    pub g: [f64; 2],
    pub alpha: f64,
    /// least photon energy over the boson's mass
    pub cut: f64,
    pub nk: usize,
    pub nl: usize,
    /// limits of the histograms: photon energy, energy of the first fermion, cos(photon, fermion), cos(fermion, partner)
    pub range: [[f64; 2]; 4],
    pub bins: usize,
}

fn mul(a: &M4, b: &M4) -> M4 {
    let mut r = [[O; 4]; 4];
    for i in 0..4 {
        for k in 0..4 {
            if a[i][k] != O {
                for j in 0..4 {
                    r[i][j] += a[i][k] * b[k][j];
                }
            }
        }
    }
    r
}

fn lin(t: &[(C, &M4)]) -> M4 {
    let mut r = [[O; 4]; 4];
    for (c, m) in t {
        for i in 0..4 {
            for j in 0..4 {
                r[i][j] += c * m[i][j];
            }
        }
    }
    r
}

fn re(x: f64) -> C {
    C::new(x, 0.0)
}

fn unit(l: f64, r: f64) -> M4 {
    let mut m = [[O; 4]; 4];
    for i in 0..4 {
        m[i][i] = re(if i < 2 { l } else { r });
    }
    m
}

/// p-slash in the chiral representation, gamma5 = diag(-1, -1, 1, 1)
fn slash(p: &V) -> M4 {
    let (a, b, c) = (re(p[3]), C::new(p[1], -p[2]), C::new(p[1], p[2]));
    let e = re(p[0]);
    [[O, O, e - a, -b], [O, O, -c, e + a], [e + a, b, O, O], [c, e - a, O, O]]
}

/// gamma0 A^+ gamma0
fn bar(a: &M4) -> M4 {
    let mut r = [[O; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            r[(i + 2) % 4][(j + 2) % 4] = a[j][i].conj();
        }
    }
    r
}

fn dot(a: &V, b: &V) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}

fn square(a: &M4, l: &M4, n: &M4) -> f64 {
    let (x, y) = (mul(l, a), mul(n, &bar(a)));
    let mut t = 0.0;
    for i in 0..4 {
        for j in 0..4 {
            t += (x[i][j] * y[j][i]).re;
        }
    }
    t
}

/// the boson's vertices for its polarisations
fn vertices(p: &Par) -> Vec<M4> {
    let c = unit(p.g[0], p.g[1]);
    if p.kind == 2 {
        return vec![c];
    }
    (1..4)
        .map(|i| {
            let mut e = [0.0; 4];
            e[i] = 1.0;
            mul(&slash(&e), &c)
        })
        .collect()
}

/// complete and truncated squared amplitude without e^2, at photon energy k0, fermion energies e1, e2
fn squares(p: &Par, vs: &[M4], k0: f64, e1: f64, e2: f64, kl: f64) -> ([f64; 2], [f64; 2]) {
    let p1 = (e1 * e1 - p.f[0] * p.f[0]).max(0.0).sqrt();
    let p2 = (e2 * e2 - p.f[1] * p.f[1]).max(0.0).sqrt();
    let c = ((k0 * e1 - kl) / (k0 * p1)).clamp(-1.0, 1.0);
    let s = ((p2 * p2 - (k0 + p1 * c).powi(2)).max(0.0)).sqrt();
    let k = [k0, 0.0, 0.0, k0];
    let l = [e1, s, 0.0, p1 * c];
    let n = [e2, -s, 0.0, -k0 - p1 * c];
    let kn = p.m * k0 - kl;
    let one = unit(1.0, 1.0);
    let ls = lin(&[(re(1.0), &slash(&l)), (re(p.f[0]), &one)]);
    let ns = lin(&[(re(1.0), &slash(&n)), (re(-p.f[1]), &one)]);
    let ks = slash(&k);
    let mut t = [0.0; 2];
    for e in [[0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]] {
        let es = slash(&e);
        let (ek, ke) = (mul(&es, &ks), mul(&ks, &es));
        for v in vs {
            let (a, b) = (mul(&ek, v), mul(v, &ke));
            if p.kind == 0 {
                // charges -1 of the lepton and of the boson; the boson is at rest
                let mq = p.m * k0;
                let ab = lin(&[(re(-dot(&l, &e) / kl), v), (re(-0.5 / kl), &a)]);
                let abc = lin(&[(re(1.0), &ab), (re(0.5 / mq), &b), (re(0.5 / mq), &a)]);
                t[0] += square(&abc, &ls, &ns);
                t[1] += square(&ab, &ls, &ns);
            } else {
                let x = lin(&[(re(dot(&l, &e) / kl - dot(&n, &e) / kn), v), (re(0.5 / kl), &a), (re(-0.5 / kn), &b)]);
                let y = square(&x, &ls, &ns);
                t[0] += y;
                t[1] += y;
            }
        }
    }
    (t, [c, (l[1] * n[1] + l[3] * n[3]) / (p1 * p2)])
}

fn momentum(p: &Par) -> f64 {
    let (a, b, c) = (p.m * p.m, p.f[0] * p.f[0], p.f[1] * p.f[1]);
    ((a - b - c).powi(2) - 4.0 * b * c).sqrt() / (2.0 * p.m)
}

/// the printed correction weight of the W boson
fn weight(p: &Par, k0: f64, e: f64, c: f64) -> f64 {
    let (m, r) = (p.m, (p.f[0] / p.m).powi(2));
    let b = (1.0 - (p.f[0] / e).powi(2)).max(0.0).sqrt();
    let d = (1.0 - r) * (4.0 - r);
    -8.0 * k0 * (1.0 - b * c) * (p.f[0] * p.f[0] * e / m.powi(4) / d + 2.0 * e * k0 / m.powi(3) / d)
}

/// the weight of the PHOTOS program for a photon from particle i over e^2 and the squared amplitude without a photon (arXiv:hep-ph/0607019, its "old" WT3
/// over WT1 WT2, where the pre-sampling factors cancel). Changes: the factor 1/z^2, z = 2 k/M, which the soft limit needs; beta is the velocity in the frame
/// of the pair. The printed formula is for scalar particles. For fermions the factor 2 (1 - x)/(1 + (1 - x)^2) stands with the mass term alone, which gives
/// the known rate of photons along a fermion, (1 + (1 - x)^2)/x (L - 1) + x.
fn photos_one(m: f64, a: f64, b: f64, k0: f64, kl: f64) -> f64 {
    let m2 = m * m;
    let z = 2.0 * k0 / m;
    let lam = |s: f64| ((1.0 - (a + b) / s).powi(2) - 4.0 * a * b / (s * s)).max(0.0).sqrt();
    let x = z * m2 / (m2 - (a.sqrt() + b.sqrt()).powi(2));
    // 1 - beta cos(theta)
    let d = 2.0 * kl / (m * k0 * (1.0 + (a - b) / (m2 * (1.0 - z))));
    let split = 1.0 + (1.0 - x).powi(2);
    let t = m2 * (1.0 - z);
    let mass = 4.0 * a / t / (1.0 + (a - b) / t).powi(2) * 2.0 * (1.0 - x) / split;
    8.0 / m2 * lam(m2 * (1.0 - z)) / (lam(m2) * z * z) * split / 2.0 * ((2.0 - d) / (2.0 * d) - mass / (2.0 * d * d))
}

/// PHOTOS for one charged particle (W) or for two, with the interference weight of the soft factors
fn photos(p: &Par, k0: f64, kl: f64) -> f64 {
    let (a, b, m2) = (p.f[0] * p.f[0], p.f[1] * p.f[1], p.m * p.m);
    let w1 = photos_one(p.m, a, b, k0, kl);
    if p.kind == 0 {
        return w1;
    }
    let kq = p.m * k0;
    let kn = kq - kl;
    // P.k1, P.k2, k1.k2
    let q2 = (m2 + b - a - 2.0 * kl) / 2.0;
    let q1 = (m2 + a - b - 2.0 * kn) / 2.0;
    let k12 = (m2 - 2.0 * kq - a - b) / 2.0;
    let e1 = 2.0 * q1 / (kl * kq) - a / (kl * kl) - m2 / (kq * kq);
    let e2 = 2.0 * q2 / (kn * kq) - b / (kn * kn) - m2 / (kq * kq);
    let e12 = 2.0 * k12 / (kl * kn) - a / (kl * kl) - b / (kn * kn);
    (w1 + photos_one(p.m, b, a, k0, kn)) * e12 / (e1 + e2)
}

/// rows lo .. hi of the grid: [complete, truncated, corrected, PHOTOS, corrected PHOTOS], over the rate without a photon, in total and then for each bin of each histogram
pub fn sum(p: &Par, lo: usize, hi: usize) -> Vec<f64> {
    let vs = vertices(p);
    let mut o = vec![0.0; COLS * (1 + 4 * p.bins)];
    let (a, b) = (p.f[0] * p.f[0], p.f[1] * p.f[1]);
    let p0 = momentum(p);
    let l = [(p0 * p0 + a).sqrt(), 0.0, 0.0, p0];
    let n = [(p0 * p0 + b).sqrt(), 0.0, 0.0, -p0];
    let one = unit(1.0, 1.0);
    let ls = lin(&[(re(1.0), &slash(&l)), (re(p.f[0]), &one)]);
    let ns = lin(&[(re(1.0), &slash(&n)), (re(-p.f[1]), &one)]);
    let born: f64 = vs.iter().map(|v| square(v, &ls, &ns)).sum();
    let f = p.alpha * p.m / (2.0 * PI * p0 * born);
    // even in ln(q / (1 + END - q)), q the photon's energy over its greatest: fine for soft photons and near the greatest energy
    let top = (p.m * p.m - (p.f[0] + p.f[1]).powi(2)) / (2.0 * p.m);
    let q1 = p.cut * p.m / top;
    let (k1, k2) = ((q1 / (1.0 + END - q1)).ln(), (1.0 / END).ln());
    for i in lo..hi.min(p.nk) {
        let u = (k1 + (k2 - k1) * (i as f64 + 0.5) / p.nk as f64).exp();
        let k0 = top * (1.0 + END) * u / (1.0 + u);
        let dk = k0 / (1.0 + u) * (k2 - k1) / p.nk as f64;
        let s = p.m * (p.m - 2.0 * k0);
        let (e, q) = ((s + a - b) / 2.0, (((s - a - b).powi(2) - 4.0 * a * b).max(0.0)).sqrt() / 2.0);
        let mk = p.m * k0;
        // k.p1 between y1 mk and y2 mk; the variable is ln(y/(1 - y)), for a massless partner ln y
        let (y1, y2) = (a / (e + q), (e + q) / s);
        let y1 = if a > 0.0 { y1 } else { (e - q) / s };
        let odds = p.f[1] > 0.0;
        let t = |y: f64| if odds { (y / (1.0 - y)).ln() } else { y.ln() };
        let (t1, t2) = (t(y1), t(y2));
        for j in 0..p.nl {
            let u = (t1 + (t2 - t1) * (j as f64 + 0.5) / p.nl as f64).exp();
            let (y, dy) = if odds { (u / (1.0 + u), u / (1.0 + u).powi(2)) } else { (u, u) };
            let kl = y * mk;
            let e2 = (p.m * p.m + b - a - 2.0 * kl) / (2.0 * p.m);
            let e1 = p.m - k0 - e2;
            let w = f * dk * dy * k0 * (t2 - t1) / p.nl as f64;
            let (x, c) = squares(p, &vs, k0, e1, e2, kl);
            let fix = if p.kind == 0 { 1.0 + weight(p, k0, e1, c[0]) } else { 1.0 };
            let ph = w * born * photos(p, k0, kl);
            let r = [w * x[0], w * x[1], w * x[1] * fix, ph, ph * fix];
            for h in 0..COLS {
                o[h] += r[h];
            }
            for (h, v) in [k0, e1, c[0], c[1]].iter().enumerate() {
                let z = (v - p.range[h][0]) / (p.range[h][1] - p.range[h][0]) * p.bins as f64;
                if z >= 0.0 && z <= p.bins as f64 {
                    let at = COLS * (1 + h * p.bins + (z as usize).min(p.bins - 1));
                    for d in 0..COLS {
                        o[at + d] += r[d];
                    }
                }
            }
        }
    }
    o
}
