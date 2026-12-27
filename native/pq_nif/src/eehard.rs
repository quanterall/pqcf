//! Hard photon radiation in e- e+ and e- e- collisions at tree level: the Monte Carlo loop of pq_ee_hard.erl, whose header has
//! the physics, the phase space and the sampling densities. Same lattice, same formulas, same order of operations as the Erlang
//! version, which stays the reference: the two agree to rounding (test/pq_ee_hard_tests.erl).
//!
//! Spinors are in the chiral representation, {L1, L2, R1, R2} as eight reals; polarisation vectors are real.
use std::f64::consts::PI;

pub type V4 = [f64; 4];
pub(crate) type Sp = [f64; 8];
pub(crate) type Cx = (f64, f64);
/// a complex four-vector, {re, im} of t, x, y, z
pub(crate) type Cur = [f64; 8];
/// left- and right-handed current
pub(crate) type Cur2 = [Cur; 2];

const GEV2_PB: f64 = 3.8937937e8;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Proc {
    Pair,
    Bhabha,
    Moller,
    HiggsZ,
    ZZ,
    GammaZ,
    GammaGamma,
    Exchange,
    AntiExchange,
}

#[derive(Clone, Copy, Debug)]
pub struct Par {
    pub proc: Proc,
    pub rs: f64,
    pub alpha: f64,
    pub mz: f64,
    pub mh: f64,
    pub gz: f64,
    pub me: f64,
    pub mf: f64,
    pub gl: f64,
    pub gr: f64,
    pub sw2: f64,
    pub omega: f64,
    pub cos_max: f64,
}

const STEP: f64 = 1.1347241384015194;

/// n points of the lattice from the state x on; returns the sums of the four helicity combinations --, -+, +-, ++
pub fn sum(p: &Par, x: &mut [f64; 5], n: u64) -> [f64; 4] {
    let mut a = [0.0; 5];
    for (j, v) in a.iter_mut().enumerate() {
        *v = STEP.powf(-(j as f64 + 1.0));
    }
    let mut s = [0.0; 4];
    for _ in 0..n {
        for j in 0..5 {
            let y = x[j] + a[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        let (w, t) = point(p, x);
        if w != 0.0 {
            for j in 0..4 {
                s[j] += w * t[j];
            }
        }
    }
    s
}

const ZERO: (f64, [f64; 4]) = (0.0, [0.0; 4]);

fn point(p: &Par, u: &[f64; 5]) -> (f64, [f64; 4]) {
    match p.proc {
        Proc::Pair | Proc::Bhabha | Proc::Moller | Proc::Exchange | Proc::AntiExchange => four(p, u),
        _ => bosons(p, u),
    }
}

// ---------------------------------------------------------------- two bosons and a photon

struct Boson {
    k: V4,
    d1: f64,
    d2: f64,
    g: (f64, f64),
    pol: Pols,
}

#[derive(Clone, Copy)]
struct Pols {
    e: [V4; 3],
    n: usize,
}

fn bosons(p: &Par, u: &[f64; 5]) -> (f64, [f64; 4]) {
    let (me, mz, rs) = (p.me, p.mz, p.rs);
    let (s, e) = (rs * rs, rs / 2.0);
    let pe = (e * e - me * me).sqrt();
    let be = pe / e;
    let (ma, mb) = match p.proc {
        Proc::HiggsZ => (mz, p.mh),
        Proc::ZZ => (mz, mz),
        Proc::GammaZ => (0.0, mz),
        _ => (0.0, 0.0),
    };
    let w0 = p.omega;
    let w1 = e - (ma + mb) * (ma + mb) / (4.0 * e);
    let dl = if ma == 0.0 { w0 } else { 0.02 * w1 };
    let la = (w1 / w0).ln();
    let lb = ((w1 - w0 + dl) / dl).ln();
    let w = if u[0] < 0.5 { w0 * (2.0 * u[0] * la).exp() } else { w1 + dl - dl * ((2.0 * u[0] - 1.0) * lb).exp() };
    let jw = 1.0 / (0.5 / (w * la) + 0.5 / ((w1 + dl - w) * lb));
    let y = ((1.0 + be) * e / me).ln();
    let eta = y * (2.0 * u[1] - 1.0);
    let c = eta.tanh() / be;
    let onem = 2.0 / (1.0 + (2.0 * eta).exp());
    let onep = 2.0 / (1.0 + (-2.0 * eta).exp());
    let jc = onem * onep / be * 2.0 * y;
    let d = me * me / (e * e * (1.0 + be));
    let si = ((onem - c * d) * (onep + c * d)).max(0.0).sqrt();
    let k1 = [w, w * si, 0.0, w * c];
    let (pk1, pk2) = (w * e * onem, w * e * onep);
    // recoil system
    let m2 = s - 2.0 * rs * w;
    let m = m2.sqrt();
    let q = [rs - w, -w * si, 0.0, -w * c];
    let ea = (m2 + ma * ma - mb * mb) / (2.0 * m);
    let pa = (ea * ea - ma * ma).max(0.0).sqrt();
    let dir = |sg: f64| {
        let bz = sg * pe;
        let g = (e * q[0] - bz * q[3]) / m;
        let f = (e + g) / (q[0] + m);
        unit(-f * q[1], bz - f * q[3])
    };
    let (b1, b2) = (dir(1.0), dir(-1.0));
    let aa = match p.proc {
        Proc::HiggsZ => 1.0e6,
        Proc::ZZ => ea / pa,
        _ => 1.0 + 1.0e-10,
    };
    let ll = ((aa + 1.0) / (aa - 1.0)).ln();
    let h = |cc: f64| 1.0 / (2.0 * PI * ll * (aa - cc));
    let v = (aa + 1.0) * (-u[2] * ll).exp();
    let cs = aa - v;
    let ss = ((v - (aa - 1.0)) * (1.0 + cs)).max(0.0).sqrt();
    let ph = 2.0 * PI * u[3];
    let b = if u[4] < 0.5 { b1 } else { b2 };
    let (sc, sn) = (ss * ph.cos(), ss * ph.sin());
    let (nx, ny, nz) = (cs * b.0 - sn * b.1, sc, cs * b.1 + sn * b.0);
    let den = 0.5 * h(nx * b1.0 + nz * b1.1) + 0.5 * h(nx * b2.0 + nz * b2.1);
    let kb = boost(&q, m, &[ea, pa * nx, pa * ny, pa * nz]);
    let kc = sub4(&q, &kb);
    if (ma == 0.0 && kb[0] < w0) || (mb == 0.0 && kc[0] < w0) {
        return ZERO;
    }
    let (cut, sym) = weight(p, &k1, &kb, &kc);
    if cut == 0.0 {
        return ZERO;
    }
    let ee = 4.0 * PI * p.alpha;
    let flux = 1.0 / (2.0 * s * be);
    let ps = w / (2.0 * (2.0 * PI).powi(2)) * pa / (16.0 * PI * PI * m);
    let wt = cut * sym * GEV2_PB * flux * ps * jw * jc / den;
    let ph1 = Boson { k: k1, d1: -2.0 * pk1, d2: -2.0 * pk2, g: (-1.0, -1.0), pol: pols(&k1, 0.0) };
    if p.proc == Proc::HiggsZ {
        let x = m2 - mz * mz;
        let f = ee * mz * mz / (p.sw2 * (1.0 - p.sw2)) / (x * x + mz * mz * p.gz * p.gz);
        return (wt * f * ee * ee, higgs_z(e, me, &ph1, (p.gl, p.gr), &pols(&kb, mz)));
    }
    let bs = [ph1, boson(p, kb, ma, e, pe), boson(p, kc, mb, e, pe)];
    (wt * ee * ee * ee, three(e, me, &bs))
}

fn unit(x: f64, z: f64) -> (f64, f64) {
    let n = (x * x + z * z).sqrt();
    (x / n, z / n)
}

fn boson(p: &Par, k: V4, m: f64, e: f64, pe: f64) -> Boson {
    if m == 0.0 {
        // p1.k and p2.k of a photon without cancellation
        let (t, z) = (k[0], k[3]);
        let t2 = k[1] * k[1] + k[2] * k[2];
        let d = (e - pe) * t;
        let (mi, pl) = if z > 0.0 { (t2 / (t + z), t + z) } else { (t - z, t2 / (t - z)) };
        Boson { k, d1: -2.0 * (pe * mi + d), d2: -2.0 * (pe * pl + d), g: (-1.0, -1.0), pol: pols(&k, 0.0) }
    } else {
        let (d1, d2) = (m * m - 2.0 * (e * k[0] - pe * k[3]), m * m - 2.0 * (e * k[0] + pe * k[3]));
        Boson { k, d1, d2, g: (p.gl, p.gr), pol: pols(&k, m) }
    }
}

fn weight(p: &Par, k1: &V4, kb: &V4, kc: &V4) -> (f64, f64) {
    let kt2 = |k: &V4| k[1] * k[1] + k[2] * k[2] + 1.0e-300;
    match p.proc {
        Proc::HiggsZ => (1.0, 1.0),
        Proc::ZZ => (1.0, 0.5),
        Proc::GammaZ => {
            let cm = p.cos_max;
            if cm >= 1.0 || (inside(kc, cm) && (inside(k1, cm) || inside(kb, cm))) {
                let (a, b) = (kt2(k1), kt2(kb));
                (b / (a + b), 1.0)
            } else {
                (0.0, 0.0)
            }
        }
        _ => {
            let n = [k1, kb, kc].iter().filter(|k| k[3].abs() < p.cos_max * k[0]).count();
            if n < 2 {
                return (0.0, 0.0);
            }
            let a = 1.0 / kt2(k1);
            (a / (a + 1.0 / kt2(kb) + 1.0 / kt2(kc)), 0.5)
        }
    }
}

fn inside(k: &V4, cm: f64) -> bool {
    cm >= 1.0 || k[3] * k[3] < cm * cm * (k[1] * k[1] + k[2] * k[2] + k[3] * k[3])
}

/// from the rest frame of q (mass m) to the frame where it is q
pub fn boost(q: &V4, m: f64, v: &V4) -> V4 {
    let qp = q[1] * v[1] + q[2] * v[2] + q[3] * v[3];
    let t1 = (q[0] * v[0] + qp) / m;
    let f = (v[0] + t1) / (q[0] + m);
    [t1, v[1] + f * q[1], v[2] + f * q[2], v[3] + f * q[3]]
}

fn sub4(a: &V4, b: &V4) -> V4 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}

/// real polarisation vectors of a boson
fn pols(k: &V4, m: f64) -> Pols {
    let [t, x, y, z] = *k;
    let pt = (x * x + y * y).sqrt();
    let p = (x * x + y * y + z * z).sqrt();
    let (cp, sp) = if pt > 0.0 { (x / pt, y / pt) } else { (1.0, 0.0) };
    let (c, s) = (z / p, pt / p);
    let (a, b) = ([0.0, c * cp, c * sp, -s], [0.0, -sp, cp, 0.0]);
    if m == 0.0 {
        Pols { e: [a, b, [0.0; 4]], n: 2 }
    } else {
        let f = t / (m * p);
        Pols { e: [[p / m, f * x, f * y, f * z], a, b], n: 3 }
    }
}

pub(crate) fn u_spinor(e: f64, m: f64, h: usize) -> Sp {
    let a = (e + (e * e - m * m).sqrt()).sqrt();
    let b = m / a;
    if h == 1 { [b, 0.0, 0.0, 0.0, a, 0.0, 0.0, 0.0] } else { [0.0, 0.0, a, 0.0, 0.0, 0.0, b, 0.0] }
}

pub(crate) fn v_spinor(e: f64, m: f64, h: usize) -> Sp {
    let a = (e + (e * e - m * m).sqrt()).sqrt();
    let b = m / a;
    if h == 1 { [a, 0.0, 0.0, 0.0, -b, 0.0, 0.0, 0.0] } else { [0.0, 0.0, b, 0.0, 0.0, 0.0, -a, 0.0] }
}

/// a-slash (gL PL + gR PR) psi
#[inline]
pub(crate) fn slash(a: &V4, gl: f64, gr: f64, s: &Sp) -> Sp {
    let [t, x, y, z] = *a;
    let [l1, m1, l2, m2, r1, s1, r2, s2] = *s;
    let (p, q) = (t + z, t - z);
    [
        gr * (q * r1 - x * r2 - y * s2),
        gr * (q * s1 - x * s2 + y * r2),
        gr * (p * r2 - x * r1 + y * s1),
        gr * (p * s2 - x * s1 - y * r1),
        gl * (p * l1 + x * l2 + y * m2),
        gl * (p * m1 + x * m2 - y * l2),
        gl * (q * l2 + x * l1 - y * m1),
        gl * (q * m2 + x * m1 + y * l1),
    ]
}

/// (q-slash + m) psi / d
#[inline]
pub(crate) fn propagate(q: &V4, m: f64, d: f64, a: &Sp) -> Sp {
    let b = slash(q, 1.0, 1.0, a);
    let i = 1.0 / d;
    let mut o = [0.0; 8];
    for j in 0..8 {
        o[j] = i * (b[j] + m * a[j]);
    }
    o
}

/// bar(chi) psi
#[inline]
pub(crate) fn dot(a: &Sp, c: &Sp) -> Cx {
    (
        a[0] * c[4] + a[1] * c[5] + a[2] * c[6] + a[3] * c[7] + a[4] * c[0] + a[5] * c[1] + a[6] * c[2] + a[7] * c[3],
        a[0] * c[5] - a[1] * c[4] + a[2] * c[7] - a[3] * c[6] + a[4] * c[1] - a[5] * c[0] + a[6] * c[3] - a[7] * c[2],
    )
}

fn three(e: f64, m: f64, b: &[Boson; 3]) -> [f64; 4] {
    let pz = (e * e - m * m).sqrt();
    // the electron after one boson and after two; the positron after one: [helicity][first boson][pol](second boson)[pol]
    let mut us = [[[[[[0.0; 8]; 3]; 3]; 3]; 3]; 2];
    let mut vs = [[[[0.0; 8]; 3]; 3]; 2];
    for h in 0..2 {
        let (u, v) = (u_spinor(e, m, h), v_spinor(e, m, h));
        for i in 0..3 {
            let k = &b[i].k;
            let qu = [e - k[0], -k[1], -k[2], pz - k[3]];
            let qv = [k[0] - e, k[1], k[2], k[3] + pz];
            for a in 0..b[i].pol.n {
                let ep = &b[i].pol.e[a];
                let s = propagate(&qu, m, b[i].d1, &slash(ep, b[i].g.0, b[i].g.1, &u));
                vs[h][i][a] = propagate(&qv, m, b[i].d2, &slash(ep, b[i].g.0, b[i].g.1, &v));
                for (j, c) in b.iter().enumerate() {
                    if j != i {
                        for f in 0..c.pol.n {
                            us[h][i][a][j][f] = slash(&c.pol.e[f], c.g.0, c.g.1, &s);
                        }
                    }
                }
            }
        }
    }
    let mut out = [0.0; 4];
    for h1 in 0..2 {
        for h2 in 0..2 {
            let mut t = 0.0;
            for a in 0..b[0].pol.n {
                for c in 0..b[1].pol.n {
                    for d in 0..b[2].pol.n {
                        let ix = [a, c, d];
                        let (mut x, mut y) = (0.0, 0.0);
                        // first boson i from u, the middle one j, the last one k from v
                        for (i, j, k) in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)] {
                            let z = dot(&vs[h2][k][ix[k]], &us[h1][i][ix[i]][j][ix[j]]);
                            x += z.0;
                            y += z.1;
                        }
                        t += x * x + y * y;
                    }
                }
            }
            out[2 * h1 + h2] = t;
        }
    }
    out
}

fn higgs_z(e: f64, m: f64, ph: &Boson, f: (f64, f64), zp: &Pols) -> [f64; 4] {
    let pz = (e * e - m * m).sqrt();
    let k = &ph.k;
    let qu = [e - k[0], -k[1], -k[2], pz - k[3]];
    let qv = [k[0] - e, k[1], k[2], k[3] + pz];
    let mut out = [0.0; 4];
    for h1 in 0..2 {
        let u = u_spinor(e, m, h1);
        for h2 in 0..2 {
            let v = v_spinor(e, m, h2);
            let mut t = 0.0;
            for ep in &ph.pol.e[..ph.pol.n] {
                let s = propagate(&qu, m, ph.d1, &slash(ep, ph.g.0, ph.g.1, &u));
                let r = propagate(&qv, m, ph.d2, &slash(ep, ph.g.0, ph.g.1, &v));
                for z in &zp.e[..zp.n] {
                    let (a, b) = (dot(&v, &slash(z, f.0, f.1, &s)), dot(&r, &slash(z, f.0, f.1, &u)));
                    let (x, y) = (a.0 + b.0, a.1 + b.1);
                    t += x * x + y * y;
                }
            }
            out[2 * h1 + h2] = t;
        }
    }
    out
}

// ---------------------------------------------------------------- four leptons and a photon

#[derive(Clone, Copy, PartialEq)]
enum Chan {
    A,
    B,
    C,
}

fn four(p: &Par, u: &[f64; 5]) -> (f64, [f64; 4]) {
    let (rs, mz, gz, me, cm) = (p.rs, p.mz, p.gz, p.me, p.cos_max);
    // the masses of the second beam and of the final leptons; the beams have the same momentum pe, and the energies e and e2
    let mb = if matches!(p.proc, Proc::Exchange | Proc::AntiExchange) { p.mf } else { me };
    let (m3, m4) = if p.proc == Proc::Pair { (p.mf, p.mf) } else { (me, mb) };
    let (s, de) = (rs * rs, (mb * mb - me * me) / rs);
    let e = (rs - de) / 2.0;
    let e2 = e + de;
    let pe = (e * e - me * me).sqrt();
    let be = pe / e;
    let w0 = p.omega;
    let m2a = (m3 + m4) * (m3 + m4);
    let w1 = (s - m2a) / (2.0 * rs);
    let fc = if p.proc == Proc::Bhabha { 0.2 } else { 0.0 };
    let fa = (1.0 - fc) / 2.0;
    let (chan, v1) = if u[0] < fa {
        (Chan::A, u[0] / fa)
    } else if u[0] < 2.0 * fa {
        (Chan::B, u[0] / fa - 1.0)
    } else {
        (Chan::C, (u[0] - 2.0 * fa) / fc)
    };
    let la = (w1 / w0).ln();
    let m2b = s - 2.0 * rs * w0;
    let lb = (m2b / m2a).ln();
    let t1 = ((m2a - mz * mz) / (mz * gz)).atan();
    let t2 = ((m2b - mz * mz) / (mz * gz)).atan();
    let qa = if p.proc == Proc::Pair { [0.35, 0.3, 0.3, 0.05] } else { [0.7, 0.0, 0.15, 0.15] };
    let (qb, qc) = ([0.7, 0.0, 0.0, 0.3], [0.0, 1.0, 0.0, 0.0]);
    let [q1, q2, q3, q4] = match chan {
        Chan::A => qa,
        Chan::B => qb,
        Chan::C => qc,
    };
    let vw = |x: f64| (x, (m2a * (1.0 + 1.0e-9)).max(s - 2.0 * rs * x));
    let (w, m2) = if v1 < q1 {
        vw(w0 * (v1 / q1 * la).exp())
    } else if v1 < q1 + q2 {
        let x2 = m2a * (1.0f64 + 1.0e-9).max(((v1 - q1) / q2 * lb).exp());
        ((s - x2) / (2.0 * rs), x2)
    } else if v1 < q1 + q2 + q3 {
        vw((s - mz * mz - mz * gz * (t1 + (v1 - q1 - q2) / q3 * (t2 - t1)).tan()) / (2.0 * rs))
    } else {
        vw(w0 + (v1 - q1 - q2 - q3) / q4 * (w1 - w0))
    };
    let m = m2.sqrt();
    let rho = |a: [f64; 4]| {
        a[0] / (w * la)
            + 2.0 * rs * (a[1] / (m2 * lb) + a[2] * mz * gz / (((m2 - mz * mz) * (m2 - mz * mz) + mz * mz * gz * gz) * (t2 - t1)))
            + a[3] / (w1 - w0)
    };
    let (rho_a, rho_b, rho_c) = (rho(qa), rho(qb), rho(qc));
    let yy = ((1.0 + be) * e / me).ln();
    let d = me * me / (e * e * (1.0 + be));
    let bo = w / (rs - w);
    let ca = ((cm - bo) / (1.0 - cm * bo)).max(0.05);
    let kc = (if p.proc == Proc::Pair { Shape::Flat } else { Shape::Both }, cm);
    let (ka1, ka2) = match p.proc {
        Proc::Pair => ((Shape::Flat, ca), (Shape::Flat, ca)),
        Proc::Moller => ((Shape::Both, ca), (Shape::Both, ca)),
        _ => ((Shape::Forward, ca), (Shape::Backward, ca)),
    };
    let (c, onem, onep) = if chan == Chan::A {
        let eta = yy * (2.0 * u[1] - 1.0);
        (eta.tanh() / be, 2.0 / (1.0 + (2.0 * eta).exp()), 2.0 / (1.0 + (-2.0 * eta).exp()))
    } else {
        let c0 = if chan == Chan::B { ang(kc, u[1]) } else { 2.0 * u[1] - 1.0 };
        (c0, 1.0 - be * c0, 1.0 + be * c0)
    };
    let hca = be / (onem * onep * 2.0 * yy);
    let hcb = dens(kc, c);
    let si = ((onem - c * d) * (onep + c * d)).max(0.0).sqrt();
    let k = [w, w * si, 0.0, w * c];
    let q = [rs - w, -w * si, 0.0, -w * c];
    // the pair's energies e3, e4 and momentum ps, and the velocity bs of the lighter one, the electron
    let dm = (m4 * m4 - m3 * m3) / m;
    let e3 = (m - dm) / 2.0;
    let ps = ((m2 - m2a) * (m2 - (m3 - m4) * (m3 - m4))).max(0.0).sqrt() / (2.0 * m);
    let bs = ps / e3;
    // axes in the pair's rest frame
    let dir = |t: f64, x: f64, z: f64| {
        let g = (t * q[0] - x * q[1] - z * q[3]) / m;
        let f = (t + g) / (q[0] + m);
        unit(x - f * q[1], z - f * q[3])
    };
    let (n1, n2, ng) = (dir(e, 0.0, pe), dir(e2, 0.0, -pe), dir(w, w * si, w * c));
    let yf = ((1.0 + bs) * e3 / m3).ln();
    let ph = 2.0 * PI * u[3];
    let (ax, cs, ss, g34) = match chan {
        Chan::C => {
            let cc = 2.0 * u[2] - 1.0;
            (n1, cc, (1.0 - cc * cc).sqrt(), None)
        }
        Chan::A => {
            let (n, kx) = if u[4] < 0.5 { (n1, ka1) } else { (n2, ka2) };
            let cc = ang(kx, u[2]);
            (n, cc, (1.0 - cc * cc).max(0.0).sqrt(), None)
        }
        Chan::B => {
            let et = yf * (2.0 * u[2] - 1.0);
            let cc = et.tanh() / bs;
            let (om, op) = (2.0 / (1.0 + (2.0 * et).exp()), 2.0 / (1.0 + (-2.0 * et).exp()));
            let df = m3 * m3 / (e3 * e3 * (1.0 + bs));
            (ng, cc, ((om - cc * df) * (op + cc * df)).max(0.0).sqrt(), Some((om, op)))
        }
    };
    let (sc, sn) = (ss * ph.cos(), ss * ph.sin());
    let (nx, ny, nz) = (cs * ax.0 - sn * ax.1, sc, cs * ax.1 + sn * ax.0);
    let dt = |a: (f64, f64)| nx * a.0 + nz * a.1;
    let (o3, o4) = g34.unwrap_or_else(|| {
        let cg = dt(ng);
        (1.0 - bs * cg, 1.0 + bs * cg)
    });
    let den = fc * rho_c * 0.5 / (4.0 * PI)
        + fa * rho_a * hca * 0.5 * (dens(ka1, dt(n1)) + dens(ka2, dt(n2))) / (2.0 * PI)
        + fa * rho_b * hcb * bs / (o3 * o4 * 2.0 * yf * 2.0 * PI);
    let p3 = boost(&q, m, &[e3, ps * nx, ps * ny, ps * nz]);
    let p4 = sub4(&q, &p3);
    // written so that a NaN fails too, as in the Erlang version's false branch
    if !(inside(&p3, cm) && inside(&p4, cm) && ss > 0.0) {
        return ZERO;
    }
    let wg = (s - m2) / (2.0 * m);
    let ee = 4.0 * PI * p.alpha;
    let sym = if p.proc == Proc::Moller { 0.5 } else { 1.0 };
    let wt = GEV2_PB / (4.0 * rs * pe) * w / (2.0 * (2.0 * PI).powi(2)) * (2.0 * ps / m) / (32.0 * PI * PI) / den * ee * ee * ee * sym;
    let l = |q: V4, m: f64, d: f64| Lep { p: q, m, d };
    let legs = [
        l([e, 0.0, 0.0, pe], me, w * e * onem),
        l([e2, 0.0, 0.0, -pe], mb, w * (e * onep + de)),
        l(p3, m3, wg * e3 * o3),
        l(p4, m4, wg * (e3 * o4 + dm)),
    ];
    (wt, squared(p, &legs, &k, &pols(&k, 0.0)))
}

#[derive(Clone, Copy, PartialEq)]
enum Shape {
    Flat,
    Forward,
    Backward,
    Both,
}

const A: f64 = 1.06;
const IN: f64 = 0.92;

fn ang(k: (Shape, f64), u: f64) -> f64 {
    if k.0 == Shape::Flat {
        2.0 * u - 1.0
    } else if u < IN {
        inner(k.0, k.1, u / IN)
    } else {
        outer(k.0, (u - IN) / (1.0 - IN))
    }
}

fn inner(k: Shape, cm: f64, u: f64) -> f64 {
    let fw = || 1.0 - 1.0 / (1.0 / (1.0 + cm) + u * (1.0 / (1.0 - cm) - 1.0 / (1.0 + cm)));
    match k {
        Shape::Backward => -fw(),
        Shape::Both => {
            let x = (2.0 * u - 1.0) * 2.0 * cm / (1.0 - cm * cm);
            x / (1.0 + (1.0 + x * x).sqrt())
        }
        _ => fw(),
    }
}

fn outer(k: Shape, u: f64) -> f64 {
    let fw = |u: f64| A - 1.0 / (1.0 / (A + 1.0) + u * (1.0 / (A - 1.0) - 1.0 / (A + 1.0)));
    match k {
        Shape::Backward => -fw(u),
        Shape::Both if u < 0.5 => fw(2.0 * u),
        Shape::Both => -fw(2.0 * u - 1.0),
        _ => fw(u),
    }
}

fn dens(k: (Shape, f64), c: f64) -> f64 {
    let (cm, din) = (k.1, |cm: f64, c: f64| (1.0 - cm * cm) / (2.0 * cm) / ((1.0 - c) * (1.0 - c)));
    let dout = |c: f64| (A * A - 1.0) / 2.0 / ((A - c) * (A - c));
    let (i, o) = match k.0 {
        Shape::Flat => return 0.5,
        Shape::Forward => (din(cm, c), dout(c)),
        Shape::Backward => (din(cm, -c), dout(-c)),
        Shape::Both => ((din(cm, c) + din(cm, -c)) / 2.0, (dout(c) + dout(-c)) / 2.0),
    };
    (if c.abs() < cm { IN * i } else { 0.0 }) + (1.0 - IN) * o
}

// ---------------------------------------------------------------- amplitudes of two lepton lines (pq_ee_four.erl)

struct Lep {
    p: V4,
    m: f64,
    /// p.k
    d: f64,
}

#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Leg {
    In,
    Out,
    AntiIn,
    AntiOut,
}

/// a line's currents by helicities, without and with the photon
struct Line {
    n: [[Cur2; 2]; 2],
    e: [[[Cur2; 2]; 2]; 2],
}

type G = [Cx; 3];

fn squared(p: &Par, l: &[Lep; 4], k: &V4, es: &Pols) -> [f64; 4] {
    let [p1, p2, p3, p4] = l;
    let g = |q2: f64| exchange(q2, p);
    match p.proc {
        Proc::Moller => {
            let a = line(Leg::In, p1, Leg::Out, p3, k, es);
            let b = line(Leg::In, p2, Leg::Out, p4, k, es);
            let c = line(Leg::In, p1, Leg::Out, p4, k, es);
            let d = line(Leg::In, p2, Leg::Out, p3, k, es);
            let (g13, g24, g14, g23) = (g(mq(p1, p3, -1.0)), g(mq(p2, p4, -1.0)), g(mq(p1, p4, -1.0)), g(mq(p2, p3, -1.0)));
            helicities(|h1, h2, h3, h4, e| {
                sub(
                    add(ex(&a.e[h1][h3][e], &b.n[h2][h4], &g24), ex(&a.n[h1][h3], &b.e[h2][h4][e], &g13)),
                    add(ex(&c.e[h1][h4][e], &d.n[h2][h3], &g23), ex(&c.n[h1][h4], &d.e[h2][h3][e], &g14)),
                )
            })
        }
        Proc::Exchange | Proc::AntiExchange => {
            let anti = p.proc == Proc::AntiExchange;
            let a = line(Leg::In, p1, Leg::Out, p3, k, es);
            let b = if anti { line(Leg::AntiOut, p4, Leg::AntiIn, p2, k, es) } else { line(Leg::In, p2, Leg::Out, p4, k, es) };
            let (g13, g24) = (g(mq(p1, p3, -1.0)), g(mq(p2, p4, -1.0)));
            helicities(|h1, h2, h3, h4, e| {
                let (i, j) = if anti { (h4, h2) } else { (h2, h4) };
                add(ex(&a.e[h1][h3][e], &b.n[i][j], &g24), ex(&a.n[h1][h3], &b.e[i][j][e], &g13))
            })
        }
        _ => {
            let a = line(Leg::In, p1, Leg::AntiIn, p2, k, es);
            let b = line(Leg::AntiOut, p4, Leg::Out, p3, k, es);
            let (gi, gf) = (g(mq(p3, p4, 1.0)), g(mq(p1, p2, 1.0)));
            let s = |h1: usize, h2: usize, h3: usize, h4: usize, e: usize| {
                add(ex(&a.e[h1][h2][e], &b.n[h4][h3], &gi), ex(&a.n[h1][h2], &b.e[h4][h3][e], &gf))
            };
            if p.proc == Proc::Pair {
                return helicities(s);
            }
            let c = line(Leg::In, p1, Leg::Out, p3, k, es);
            let d = line(Leg::AntiOut, p4, Leg::AntiIn, p2, k, es);
            let (g24, g13) = (g(mq(p2, p4, -1.0)), g(mq(p1, p3, -1.0)));
            helicities(|h1, h2, h3, h4, e| {
                sub(s(h1, h2, h3, h4, e), add(ex(&c.e[h1][h3][e], &d.n[h4][h2], &g24), ex(&c.n[h1][h3], &d.e[h4][h2][e], &g13)))
            })
        }
    }
}

fn helicities(f: impl Fn(usize, usize, usize, usize, usize) -> Cx) -> [f64; 4] {
    let mut o = [0.0; 4];
    for h1 in 0..2 {
        for h2 in 0..2 {
            let mut t = 0.0;
            for h3 in 0..2 {
                for h4 in 0..2 {
                    for e in 0..2 {
                        let z = f(h1, h2, h3, h4, e);
                        t += z.0 * z.0 + z.1 * z.1;
                    }
                }
            }
            o[2 * h1 + h2] = t;
        }
    }
    o
}

/// photon and Z exchange for LL, LR, RR, with the width where q^2 > 0
fn exchange(q: f64, p: &Par) -> G {
    let (l, r, m) = (p.gl, p.gr, p.mz);
    let d = q - m * m;
    let b = if q > 0.0 { m * p.gz } else { 0.0 };
    let n = d * d + b * b;
    let (x, y, i) = (d / n, -b / n, 1.0 / q);
    [(i + l * l * x, l * l * y), (i + l * r * x, l * r * y), (i + r * r * x, r * r * y)]
}

/// (a + s b)^2
fn mq(a: &Lep, b: &Lep, s: f64) -> f64 {
    let f = |i: usize| (a.p[i] + s * b.p[i]) * (a.p[i] + s * b.p[i]);
    f(0) - f(1) - f(2) - f(3)
}

fn line(t1: Leg, l1: &Lep, t2: Leg, l2: &Lep, k: &V4, es: &Pols) -> Line {
    let s1 = if t1 == Leg::In { -1.0 } else { 1.0 };
    let s2 = if t2 == Leg::Out { 1.0 } else { -1.0 };
    let m = l1.m;
    let comb = |a: f64, p: &V4, b: f64| [a * p[0] + b * k[0], a * p[1] + b * k[1], a * p[2] + b * k[2], a * p[3] + b * k[3]];
    let (qa, da) = (comb(-s1, &l1.p, -1.0), 2.0 * s1 * l1.d);
    let (qb, db) = (comb(s2, &l2.p, 1.0), 2.0 * s2 * l2.d);
    let (a, b) = ([spinor(t1, &l1.p, m, 0), spinor(t1, &l1.p, m, 1)], [spinor(t2, &l2.p, m, 0), spinor(t2, &l2.p, m, 1)]);
    let one = |q: &V4, d: f64, s: &Sp, e: usize| propagate(q, m, d, &slash(&es.e[e], 1.0, 1.0, s));
    let ae = [0, 1].map(|h| [0, 1].map(|e| one(&qa, da, &a[h], e)));
    let be = [0, 1].map(|h| [0, 1].map(|e| one(&qb, db, &b[h], e)));
    Line {
        n: [0, 1].map(|i| [0, 1].map(|j| current(&b[j], &a[i]))),
        e: [0, 1].map(|i| [0, 1].map(|j| [0, 1].map(|e| add2(&current(&b[j], &ae[i][e]), &current(&be[j][e], &a[i]))))),
    }
}

/// u or v of the momentum p; h = 0, 1 for helicity -1, 1
pub(crate) fn spinor(t: Leg, q: &V4, m: f64, h: usize) -> Sp {
    let [e, x, y, z] = *q;
    let p = (x * x + y * y + z * z).sqrt();
    let a = (e + p).sqrt();
    let b = m / a;
    let u = t == Leg::In || t == Leg::Out;
    let up = (h == 1) == u;
    let pt = (x * x + y * y).sqrt();
    let (cp, sp) = if pt > 0.0 { (x / pt, y / pt) } else { (1.0, 0.0) };
    let (ch, sh) = if z >= 0.0 {
        let c = ((p + z) / (2.0 * p)).sqrt();
        (c, pt / (2.0 * p * c))
    } else {
        let c = ((p - z) / (2.0 * p)).sqrt();
        (pt / (2.0 * p * c), c)
    };
    let c = if up { [ch, 0.0, sh * cp, sh * sp] } else { [-sh * cp, sh * sp, ch, 0.0] };
    let (l, r) = match (u, h) {
        (true, 1) => (b, a),
        (true, _) => (a, b),
        (false, 1) => (a, -b),
        (false, _) => (b, -a),
    };
    [l * c[0], l * c[1], l * c[2], l * c[3], r * c[0], r * c[1], r * c[2], r * c[3]]
}

#[inline]
pub(crate) fn current(a: &Sp, c: &Sp) -> Cur2 {
    [pauli(-1.0, &a[0..4], &c[0..4]), pauli(1.0, &a[4..8], &c[4..8])]
}

#[inline]
fn pauli(s: f64, a: &[f64], c: &[f64]) -> Cur {
    let (x11, y11) = (a[0] * c[0] + a[1] * c[1], a[0] * c[1] - a[1] * c[0]);
    let (x22, y22) = (a[2] * c[2] + a[3] * c[3], a[2] * c[3] - a[3] * c[2]);
    let (x12, y12) = (a[0] * c[2] + a[1] * c[3], a[0] * c[3] - a[1] * c[2]);
    let (x21, y21) = (a[2] * c[0] + a[3] * c[1], a[2] * c[1] - a[3] * c[0]);
    [x11 + x22, y11 + y22, s * (x12 + x21), s * (y12 + y21), s * (y12 - y21), s * (x21 - x12), s * (x11 - x22), s * (y11 - y22)]
}

fn add2(a: &Cur2, b: &Cur2) -> Cur2 {
    let mut o = *a;
    for i in 0..2 {
        for j in 0..8 {
            o[i][j] += b[i][j];
        }
    }
    o
}

#[inline]
fn ex(a: &Cur2, b: &Cur2, g: &G) -> Cx {
    let (x1, x2, x3, x4) = (mink(&a[0], &b[0]), mink(&a[0], &b[1]), mink(&a[1], &b[0]), mink(&a[1], &b[1]));
    let (u, v) = (x2.0 + x3.0, x2.1 + x3.1);
    (
        g[0].0 * x1.0 - g[0].1 * x1.1 + g[1].0 * u - g[1].1 * v + g[2].0 * x4.0 - g[2].1 * x4.1,
        g[0].0 * x1.1 + g[0].1 * x1.0 + g[1].0 * v + g[1].1 * u + g[2].0 * x4.1 + g[2].1 * x4.0,
    )
}

#[inline]
pub(crate) fn mink(a: &Cur, c: &Cur) -> Cx {
    (
        a[0] * c[0] - a[1] * c[1] - a[2] * c[2] + a[3] * c[3] - a[4] * c[4] + a[5] * c[5] - a[6] * c[6] + a[7] * c[7],
        a[0] * c[1] + a[1] * c[0] - a[2] * c[3] - a[3] * c[2] - a[4] * c[5] - a[5] * c[4] - a[6] * c[7] - a[7] * c[6],
    )
}

fn add(a: Cx, b: Cx) -> Cx {
    (a.0 + b.0, a.1 + b.1)
}

fn sub(a: Cx, b: Cx) -> Cx {
    (a.0 - b.0, a.1 - b.1)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn par(proc: Proc) -> Par {
        Par { proc, rs: 250.0, alpha: 1.0 / 137.036, mz: 91.1876, mh: 125.0, gz: 2.4998, me: 0.000511, mf: 0.10566, gl: -0.59, gr: 0.53, sw2: 0.2216, omega: 0.0125, cos_max: 0.9 }
    }

    /// parity: with equal couplings of both chiralities the opposite helicities have the same sums, point by point. Without a width:
    /// it allows a term odd in the angle out of the plane, which cancels only in the integral
    #[test]
    fn parity_with_vector_couplings() {
        for proc in [Proc::Pair, Proc::Bhabha, Proc::Moller, Proc::HiggsZ, Proc::ZZ, Proc::GammaZ, Proc::GammaGamma, Proc::Exchange, Proc::AntiExchange] {
            let p = Par { gl: 0.4, gr: 0.4, gz: 1e-7, ..par(proc) };
            let s = sum(&p, &mut [0.1, 0.2, 0.3, 0.4, 0.6], 3000);
            assert!(s[1] > 0.0 && (s[1] / s[2] - 1.0).abs() < 1e-8, "{proc:?} {s:?}");
            assert!((s[0] - s[3]).abs() < 1e-8 * s[1], "{proc:?} {s:?}");
        }
    }

    /// a run in two parts is the run in one
    #[test]
    fn lattice_continues() {
        let (mut x, mut y) = ([0.1, 0.2, 0.3, 0.4, 0.6], [0.1, 0.2, 0.3, 0.4, 0.6]);
        let a = sum(&par(Proc::Bhabha), &mut x, 700);
        let (b, c) = (sum(&par(Proc::Bhabha), &mut y, 300), sum(&par(Proc::Bhabha), &mut y, 400));
        assert_eq!(x, y);
        for j in 0..4 {
            assert!((b[j] + c[j] - a[j]).abs() < 1e-12 * a[j]);
        }
    }
}
