//! A lepton line with a Z and two photons, with all masses: the loop of pq_z_gamma.erl for
//!   0: l- gamma -> l- Z gamma in the centre of mass, pb;   1: Z -> l- l+ gamma gamma, GeV;   2: the same at a fixed mass of the pair, d Gamma / d (mass).
//! Kind 0: photons near the incoming and near the outgoing lepton have their own variables, each with its share of 1 / (p1 k) + 1 / (p2 k).
//! Kinds 1, 2: energies x_i sqrt(s2) and angles of the photons are those in the rest frame of the lepton pair, of mass^2 s2; with
//! D = 1 + 2 x1 + 2 x2 + 2 x1 x2 (1 - cos) the Z's mass is M^2 = s2 D, and d Phi_4 = d Phi_2(s2) s2 / (M^2 D) prod s2 x_i dx_i dOmega_i / (16 pi^3).
use crate::eehard::{Leg, V4, boost, dot as bar, propagate, slash, spinor};
use crate::topline::{Fermion, dot, kallen, norm3, pols, two_sides};
use std::f64::consts::PI;

const STEP: f64 = 1.1347241384015194;
const GEV2_PB: f64 = 3.8937937e8;

pub struct Par {
    pub kind: u8,
    /// kind 0: energy; kind 2: mass of the pair
    pub rs: f64,
    pub m: f64,
    pub mz: f64,
    pub alpha: f64,
    /// couplings of the Z, left and right
    pub g: (f64, f64),
    /// least energy of a photon, in the rest frame of the Z for the decay
    pub cut: f64,
    /// Z and outgoing lepton within |cos| < cos_max, kind 0
    pub cos_max: f64,
}

/// a boson: +1 outgoing, -1 incoming
struct Boson {
    sg: f64,
    k: V4,
    m: f64,
    e: Vec<V4>,
    g: (f64, f64),
}

pub fn sum(p: &Par, x: &mut [f64; 5], n: u64) -> f64 {
    let a: [f64; 5] = std::array::from_fn(|j| STEP.powf(-(j as f64 + 1.0)));
    let mut t = 0.0;
    for _ in 0..n {
        for j in 0..5 {
            let y = x[j] + a[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        t += match p.kind {
            0 => near_in(p, x) + near_out(p, x),
            _ => decay(p, x),
        };
    }
    t
}

fn photon(sg: f64, k: V4) -> Boson {
    Boson { sg, k, m: 0.0, e: pols(&k).to_vec(), g: (-1.0, -1.0) }
}

fn heavy(p: &Par, sg: f64, k: V4) -> Boson {
    let n = norm3(&k).max(1.0e-300);
    // pols takes the energy for the momentum's length
    let mut e = pols(&[n, k[1], k[2], k[3]]).to_vec();
    let f = k[0] / (p.mz * n);
    e.push([n / p.mz, f * k[1], f * k[2], f * k[3]]);
    Boson { sg, k, m: p.mz, e, g: p.g }
}

/// p k without cancellation for k almost along p; k of mass zero or not
fn product(p: &V4, m: f64, b: &Boson) -> f64 {
    if b.m > 0.0 {
        return dot(p, &b.k);
    }
    let (n, w) = (norm3(p), b.k[0]);
    let d: f64 = (1..4).map(|i| (p[i] / n - b.k[i] / w).powi(2)).sum();
    w * (m * m / (p[0] + n) + n * d / 2.0)
}

/// the sum over all spins without the factor e^6
fn squared(a: &Fermion, b: &Fermion, bs: &[Boson; 3]) -> f64 {
    let (sa, sb) = (if a.leg == Leg::In { 1.0 } else { -1.0 }, if b.leg == Leg::Out { 1.0 } else { -1.0 });
    let m = a.m;
    let mut o = 0.0;
    for ha in 0..2 {
        // after the first boson and the vertex of the second one
        let u = spinor(a.leg, &a.p, m, ha);
        let mut us: Vec<Vec<Vec<Vec<[f64; 8]>>>> = Vec::with_capacity(3);
        for (i, x) in bs.iter().enumerate() {
            let q: V4 = std::array::from_fn(|j| sa * a.p[j] - x.sg * x.k[j]);
            let d = x.m * x.m - 2.0 * sa * x.sg * product(&a.p, m, x);
            us.push(
                x.e.iter()
                    .map(|e| {
                        let s = propagate(&q, m, d, &slash(e, x.g.0, x.g.1, &u));
                        bs.iter().enumerate().map(|(j, y)| if i == j { vec![] } else { y.e.iter().map(|f| slash(f, y.g.0, y.g.1, &s)).collect() }).collect()
                    })
                    .collect(),
            );
        }
        for hb in 0..2 {
            let v = spinor(b.leg, &b.p, m, hb);
            let vs: Vec<Vec<[f64; 8]>> = bs
                .iter()
                .map(|x| {
                    let q: V4 = std::array::from_fn(|j| sb * b.p[j] + x.sg * x.k[j]);
                    let d = x.m * x.m + 2.0 * sb * x.sg * product(&b.p, m, x);
                    x.e.iter().map(|e| propagate(&q, m, d, &slash(e, x.g.0, x.g.1, &v))).collect()
                })
                .collect();
            for i0 in 0..bs[0].e.len() {
                for i1 in 0..bs[1].e.len() {
                    for i2 in 0..bs[2].e.len() {
                        let ix = [i0, i1, i2];
                        let (mut x, mut y) = (0.0, 0.0);
                        for (i, j, k) in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)] {
                            let z = bar(&vs[k][ix[k]], &us[i][ix[i]][j][ix[j]]);
                            x += z.0;
                            y += z.1;
                        }
                        o += x * x + y * y;
                    }
                }
            }
        }
    }
    o
}

/// one half evenly in cos, the other in log(1 + d - cos): {1 - cos, 1 / density}
fn peaked(d: f64, u: f64) -> (f64, f64) {
    let l = ((2.0 + d) / d).ln();
    let y = if u < 0.5 { 4.0 * u } else { d * ((2.0 * u - 1.0) * l).exp() - d };
    let y = y.clamp(0.0, 2.0);
    (y, 1.0 / (0.25 + 0.5 / ((y + d) * l)))
}

/// the vector of length r at 1 - cos = y and the azimuth ph to the direction n
fn turned(n: &[f64; 3], r: f64, y: f64, ph: f64) -> [f64; 3] {
    let t = (n[0] * n[0] + n[1] * n[1]).sqrt();
    let (a, b) = if t > 1.0e-12 {
        ([n[0] * n[2] / t, n[1] * n[2] / t, -t], [-n[1] / t, n[0] / t, 0.0])
    } else {
        ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
    };
    let s = (y * (2.0 - y)).max(0.0).sqrt();
    std::array::from_fn(|i| r * (s * (ph.cos() * a[i] + ph.sin() * b[i]) + (1.0 - y) * n[i]))
}

fn unit(v: &V4) -> [f64; 3] {
    let n = norm3(v).max(1.0e-300);
    [v[1] / n, v[2] / n, v[3] / n]
}

/// two bodies of the momentum q and mass^2 s: the first at 1 - cos = y, ph to n in their rest frame
fn two(q: &V4, s: f64, m2: (f64, f64), n: &[f64; 3], y: f64, ph: f64) -> (V4, V4) {
    let w = s.sqrt();
    let p = kallen(s, m2.0, m2.1) / (2.0 * w);
    let v = turned(n, p, y, ph);
    let (a, b) = ((p * p + m2.0).sqrt(), (p * p + m2.1).sqrt());
    (boost(q, w, &[a, v[0], v[1], v[2]]), boost(q, w, &[b, -v[0], -v[1], -v[2]]))
}

/// the lepton along +z, the photon along -z
fn beams(p: &Par) -> (V4, V4) {
    let k = (p.rs * p.rs - p.m * p.m) / (2.0 * p.rs);
    ([p.rs - k, 0.0, 0.0, k], [k, 0.0, 0.0, -k])
}

/// everything but the phase space's weight
fn event(p: &Par, p2: V4, z: V4, k: V4, first: bool) -> f64 {
    let inside = |v: &V4| p.cos_max >= 1.0 || v[3].abs() < p.cos_max * norm3(v);
    if k[0] < p.cut || !inside(&p2) || !inside(&z) {
        return 0.0;
    }
    let (p1, k0) = beams(p);
    let bs = [photon(-1.0, k0), photon(1.0, k), heavy(p, 1.0, z)];
    let (a, b) = (1.0 / product(&p1, p.m, &bs[1]), 1.0 / product(&p2, p.m, &bs[1]));
    let share = if first { a } else { b } / (a + b);
    let e2 = 4.0 * PI * p.alpha;
    let f = |leg, p, m| Fermion { leg, p, m };
    GEV2_PB * share * e2.powi(3) / 4.0 / (2.0 * (p.rs * p.rs - p.m * p.m)) * squared(&f(Leg::In, p1, p.m), &f(Leg::Out, p2, p.m), &bs)
}

fn near_in(p: &Par, u: &[f64; 5]) -> f64 {
    let (s, m2, mz2) = (p.rs * p.rs, p.m * p.m, p.mz * p.mz);
    let w1 = (s - (p.mz + p.m).powi(2)) / (2.0 * p.rs);
    if w1 <= p.cut {
        return 0.0;
    }
    let l = (w1 / p.cut).ln();
    let w = p.cut * (u[0] * l).exp();
    let (p1, k0) = beams(p);
    let (y, jc) = peaked(m2 / (p1[0] * p1[0]), u[1]);
    let v = turned(&[0.0, 0.0, 1.0], w, y, 0.0);
    let k = [w, v[0], v[1], v[2]];
    let q = [p.rs - w, -k[1], -k[2], -k[3]];
    let s1 = s - 2.0 * p.rs * w;
    // the lepton's peak is along the incoming photon
    let back = [q[0], -q[1], -q[2], -q[3]];
    let n = unit(&boost(&back, s1.sqrt(), &k0));
    let (y2, j2) = peaked(4.0 * m2 * s1 / (s1 - mz2).powi(2).max(m2 * s1), u[2]);
    let (p2, z) = two(&q, s1, (m2, mz2), &n, y2, 2.0 * PI * u[3]);
    let ps = w * w * l / (16.0 * PI.powi(3)) * 2.0 * PI * jc * kallen(s1, m2, mz2) / (32.0 * PI * PI * s1) * j2 * 2.0 * PI;
    ps * event(p, p2, z, k, true)
}

fn near_out(p: &Par, u: &[f64; 5]) -> f64 {
    let (s, m2, mz2) = (p.rs * p.rs, p.m * p.m, p.mz * p.mz);
    let (y0, y1) = (p.cut * m2 / p.rs, (p.rs - p.mz).powi(2) - m2);
    if y1 <= y0 {
        return 0.0;
    }
    let l = (y1 / y0).ln();
    let y = y0 * (u[0] * l).exp();
    let s2 = y + m2;
    let (_, k0) = beams(p);
    let n = unit(&k0);
    let (yp, jp) = peaked(4.0 * m2 * s / (s - mz2).powi(2), u[1]);
    let (q, z) = two(&[p.rs, 0.0, 0.0, 0.0], s, (s2, mz2), &n, yp, 0.0);
    // the soft photon goes against the pair
    let back = unit(&[0.0, -q[1], -q[2], -q[3]]);
    let (yl, jl) = peaked((2.0 * p.cut / q[0]).min(1.0), u[2]);
    // yl is 1 - cos between photon and -q for the lepton that takes everything
    let (k, p2) = two(&q, s2, (0.0, m2), &back, yl, 2.0 * PI * u[3]);
    let ps = y * l / (2.0 * PI) * kallen(s, s2, mz2) / (32.0 * PI * PI * s) * jp * 2.0 * PI * (y / s2) / (32.0 * PI * PI) * jl * 2.0 * PI;
    ps * event(p, p2, z, k, false)
}

fn decay(p: &Par, u: &[f64; 5]) -> f64 {
    let (m2, mm) = (p.m * p.m, p.mz * p.mz);
    let x0 = p.cut / p.mz;
    let b = (1.0 - 4.0 * m2 / mm).sqrt();
    let ((c1, j1), (c2, j2)) = (two_sides(b, u[2]), two_sides(b, u[3]));
    let (s1, s2) = ((1.0 - c1 * c1).max(0.0).sqrt(), (1.0 - c2 * c2).max(0.0).sqrt());
    let ph = 2.0 * PI * u[4];
    let far = 1.0 - c1 * c2 - s1 * s2 * ph.cos();
    // {x1, x2, s of the pair, weight of the variables}
    let (xa, xb, s, w) = if p.kind == 1 {
        let l = ((mm / (4.0 * m2) - 1.0) / 2.0 / x0).ln();
        let (xa, xb) = (x0 * (u[0] * l).exp(), x0 * (u[1] * l).exp());
        let d = 1.0 + 2.0 * xa + 2.0 * xb + 2.0 * xa * xb * far;
        (xa, xb, mm / d, l * l * xa * xb / d)
    } else {
        // the softer photon's energy from the lattice, the other one's from the mass
        let (s, r) = (p.rs * p.rs, mm / (p.rs * p.rs));
        let l = ((r - 1.0) / 2.0 / x0).ln();
        if l <= 0.0 {
            return 0.0;
        }
        let xb = x0 * (u[0] * l).exp();
        let xa = (r - 1.0 - 2.0 * xb) / (2.0 * (1.0 + xb * far));
        if xa < xb {
            return 0.0;
        }
        (xa, xb, s, 2.0 * l * xb / (2.0 * s * (1.0 + xb * far)) * 2.0 * p.rs)
    };
    if s <= 4.0 * m2 {
        return 0.0;
    }
    let q = s.sqrt();
    let energy = |x: f64| s * (x + xa * xb * far) / p.mz;
    if energy(xa) < p.cut || energy(xb) < p.cut {
        return 0.0;
    }
    let (wa, wb) = (xa * q, xb * q);
    let ka = [wa, wa * s1, 0.0, wa * c1];
    let kb = [wb, wb * s2 * ph.cos(), wb * s2 * ph.sin(), wb * c2];
    let pl = kallen(s, m2, m2) / (2.0 * q);
    let z = [q + wa + wb, ka[1] + kb[1], kb[2], ka[3] + kb[3]];
    let f = |leg, z: f64| Fermion { leg, p: [q / 2.0, 0.0, 0.0, z], m: p.m };
    let bs = [photon(1.0, ka), photon(1.0, kb), heavy(p, -1.0, z)];
    let ps = kallen(s, m2, m2) / (8.0 * PI * s) * s / mm * w * s * s * xa * xb / (16.0 * PI.powi(3)).powi(2) * j1 * j2 * 4.0 * PI * PI;
    // two equal photons, three polarisations of the Z
    let e2 = 4.0 * PI * p.alpha;
    ps / 2.0 / 3.0 / (2.0 * p.mz) * e2.powi(3) * squared(&f(Leg::AntiOut, -pl), &f(Leg::Out, pl), &bs)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn par(kind: u8, rs: f64) -> Par {
        Par { kind, rs, m: 0.10566, mz: 91.1876, alpha: 1.0 / 128.0, g: (-0.64, 0.55), cut: 1.0, cos_max: 1.0 }
    }

    /// a photon's own momentum in the place of its polarisation gives nothing, in production and decay
    #[test]
    fn conserved_current() {
        let p = par(0, 300.0);
        let (p1, k0) = beams(&p);
        let k = [40.0, 24.0, 0.0, 32.0];
        let q = [260.0, -24.0, 0.0, -32.0];
        let (p2, z) = two(&q, 300.0f64.powi(2) - 600.0 * 40.0, (p.m * p.m, p.mz * p.mz), &[0.0, 0.0, 1.0], 0.7, 1.1);
        let f = |leg, q| Fermion { leg, p: q, m: p.m };
        let (a, b) = (f(Leg::In, p1), f(Leg::Out, p2));
        let mut bs = [photon(-1.0, k0), photon(1.0, k), heavy(&p, 1.0, z)];
        let x = squared(&a, &b, &bs);
        bs[1].e = vec![bs[1].k.map(|v| v / 40.0)];
        assert!(squared(&a, &b, &bs) < 1.0e-16 * x);
        bs[1] = photon(1.0, k);
        bs[0].e = vec![bs[0].k.map(|v| v / k0[0])];
        assert!(squared(&a, &b, &bs) < 1.0e-16 * x);
    }

    /// the width with two photons is the integral of the one at a fixed mass of the pair
    #[test]
    fn mass_distribution() {
        let run = |p: &Par, n: u64| sum(p, &mut [0.1, 0.2, 0.3, 0.4, 0.5], n) / n as f64;
        let total = run(&par(1, 0.0), 40000);
        // mass = lo + (hi - lo) sin(y) between the pair's threshold and the end left by a photon of the least energy
        let (n, lo) = (100, 2.0 * 0.10566);
        let hi = (91.1876f64 * (91.1876 - 2.0)).sqrt();
        let parts: f64 = (0..n)
            .map(|i| {
                let y = (i as f64 + 0.5) / n as f64 * PI / 2.0;
                run(&par(2, lo + (hi - lo) * y.sin()), 4000) * (hi - lo) * y.cos() * PI / 2.0 / n as f64
            })
            .sum();
        assert!((parts / total - 1.0).abs() < 0.03, "{parts} {total}");
    }
}
