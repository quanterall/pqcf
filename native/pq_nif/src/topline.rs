//! t -> b W* -> b f f', q q' -> W* -> t b and b q -> t q' by exchange of a W, with a hard gluon: the Monte Carlo loop of pq_top_gluon.erl, which has the formulas.
//! Same lattice and same order of operations. The gluon couples to one of the two fermion lines; they do not interfere.
use crate::eehard::{boost, current, mink, propagate, slash, spinor, Cur, Cx, Leg, V4};
use std::f64::consts::PI;

const GEV2_PB: f64 = 3.8937937e8;
const STEP: f64 = 1.1347241384015194;

pub struct Par {
    /// 0: the decay; at the energy rs 1: q q' -> t b, 2: b u -> t d, 3: b antid -> t antiu
    pub kind: i64,
    /// radiation from the line of the top quark, or from the other
    pub heavy: bool,
    /// the cut on the gluon's energy in the frame of gluon and pair, instead of the top quark's rest frame
    pub compound: bool,
    pub rs: f64,
    /// top, bottom, up, down (or the leptons)
    pub m: [f64; 4],
    pub gt: f64,
    pub mw: f64,
    pub gw: f64,
    /// the product of couplings and colour factors
    pub c: f64,
    pub cut: f64,
    /// a photon instead of the gluon: the charges of top, bottom, up, down (or the leptons); the W radiates as well
    pub charges: Option<[f64; 4]>,
    /// products of two different propagators of the W without the part (M G)^2, as in https://arxiv.org/abs/hep-ph/0703043, eq. for CompHEP
    pub real_products: bool,
}

pub struct Fermion {
    pub leg: Leg,
    pub p: V4,
    pub m: f64,
}

pub fn sum(p: &Par, x: &mut [f64; 5], n: u64) -> f64 {
    let a: [f64; 5] = std::array::from_fn(|j| STEP.powf(-(j as f64 + 1.0)));
    let mut s = 0.0;
    for _ in 0..n {
        for j in 0..5 {
            let y = x[j] + a[j];
            x[j] = if y >= 1.0 { y - 1.0 } else { y };
        }
        s += match p.kind {
            0 => decay(p, x),
            1 => production(p, x),
            _ => exchange(p, x),
        };
    }
    s
}

/// the momentum of two bodies in their rest frame, times 2 M
pub fn kallen(s: f64, a: f64, b: f64) -> f64 {
    let d = s - a - b;
    (d * d - 4.0 * a * b).max(0.0).sqrt()
}

pub fn dot(a: &V4, b: &V4) -> f64 {
    a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
}

/// cos from u, evenly in log(1 / b - cos): {cos, dcos/du}
pub fn one_side(b: f64, u: f64) -> (f64, f64) {
    let (lo, hi) = ((1.0 - b) / b, (1.0 + b) / b);
    let l = (hi / lo).ln();
    let y = lo * (u * l).exp();
    (1.0 - (y - lo), y * l)
}

/// cos from u, evenly in artanh(b cos): {cos, dcos/du}
pub fn two_sides(b: f64, u: f64) -> (f64, f64) {
    let t = b.atanh();
    let z = (t * (2.0 * u - 1.0)).tanh();
    (z / b, (1.0 - z * z) / b * 2.0 * t)
}

pub fn norm3(v: &V4) -> f64 {
    (v[1] * v[1] + v[2] * v[2] + v[3] * v[3]).sqrt()
}

/// two members of a pair at pq, mass^2 s1, back to back in its rest frame, the first at c, ph to the gluon there
pub fn split(pq: &V4, s1: f64, k: &V4, m: (f64, f64), c: f64, ph: f64) -> (V4, V4) {
    let w = s1.sqrt();
    let back = [pq[0], -pq[1], -pq[2], -pq[3]];
    let ks = boost(&back, w, k);
    let n = norm3(&ks);
    let z = [ks[1] / n, ks[2] / n, ks[3] / n];
    // two axes across
    let t = (z[0] * z[0] + z[1] * z[1]).sqrt();
    let (x, y) = if t > 1.0e-12 { ([z[0] * z[2] / t, z[1] * z[2] / t, -t], [-z[1] / t, z[0] / t, 0.0]) } else { ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]) };
    let p = kallen(s1, m.0 * m.0, m.1 * m.1) / (2.0 * w);
    let si = (1.0 - c * c).max(0.0).sqrt();
    let (a, b) = (si * ph.cos(), si * ph.sin());
    let v: [f64; 3] = std::array::from_fn(|i| p * (a * x[i] + b * y[i] + c * z[i]));
    let (e1, e2) = ((p * p + m.0 * m.0).sqrt(), (p * p + m.1 * m.1).sqrt());
    (boost(pq, w, &[e1, v[0], v[1], v[2]]), boost(pq, w, &[e2, -v[0], -v[1], -v[2]]))
}

/// evenly in arctan((s - M^2) / (M G)): {s, ds / |s - M^2 + i M G|^2 / du}
fn resonance(p: &Par, lo: f64, hi: f64, u: f64) -> (f64, f64) {
    let (m2, g) = (p.mw * p.mw, p.mw * p.gw);
    let (a, b) = (((lo - m2) / g).atan(), ((hi - m2) / g).atan());
    (m2 + g * (a + (b - a) * u).tan(), (b - a) / g)
}

fn decay(p: &Par, u: &[f64; 5]) -> f64 {
    let [mt, mb, mu, md] = p.m;
    let (t2, b2) = (mt * mt, mb * mb);
    let (lo, hi) = ((mu + md) * (mu + md), (mt - mb) * (mt - mb));
    // the W's mass^2 is s1 (the pair) or s (pair and gluon); the difference d = s - s1 evenly in its logarithm
    let (sw, ws) = resonance(p, lo, hi, u[0]);
    let (d0, dm) = if p.heavy {
        (if p.compound { 2.0 * p.cut * (p.cut + (p.cut * p.cut + sw).sqrt()) } else { 2.0 * p.cut * sw / mt }, hi - sw)
    } else {
        (if p.compound { 2.0 * p.cut * sw.sqrt() } else { 2.0 * p.cut * sw / mt }, sw - lo)
    };
    if sw <= lo || d0 >= dm {
        return 0.0;
    }
    let l = (dm / d0).ln();
    let d = d0 * (u[1] * l).exp();
    let (s, s1) = if p.heavy { (sw + d, sw) } else { (sw, sw - d) };
    if s1 <= lo || s >= hi {
        return 0.0;
    }
    let rs = s.sqrt();
    let kt = kallen(t2, b2, s);
    let pb = kt / (2.0 * mt);
    let q = [(t2 + s - b2) / (2.0 * mt), 0.0, 0.0, pb];
    let bq = [mt - q[0], 0.0, 0.0, -pb];
    let e = d / (2.0 * rs);
    // the gluon against the b quark, which is at -z also in the system's frame
    let beta = pb * mt / (rs * ((t2 - b2 - s) / (2.0 * rs)));
    let (c, wc) = if p.heavy { one_side(beta, u[2]) } else { (1.0 - 2.0 * u[2], 2.0) };
    let si = (1.0 - c * c).max(0.0).sqrt();
    let k = boost(&q, rs, &[e, e * si, 0.0, -e * c]);
    if !p.compound && k[0] < p.cut {
        return 0.0;
    }
    let pq = [q[0] - k[0], -k[1], 0.0, q[3] - k[3]];
    let kp = kallen(s1, mu * mu, md * md);
    let bl = kp / (s1 - (mu * mu - md * md).abs());
    let (cu, wu) = if p.heavy { (1.0 - 2.0 * u[3], 2.0) } else { two_sides(bl, u[3]) };
    let (pu, pd) = split(&pq, s1, &k, (mu, md), cu, 2.0 * PI * u[4]);
    // at rest the spinor needs a direction
    let l4 = [
        Fermion { leg: Leg::In, p: [mt, 0.0, 0.0, 1.0e-30], m: mt },
        Fermion { leg: Leg::Out, p: bq, m: mb },
        Fermion { leg: Leg::AntiOut, p: pd, m: md },
        Fermion { leg: Leg::Out, p: pu, m: mu },
    ];
    // 1/(2 mt) 1/2 sum |M|^2; two-body phase spaces kallen/(8 pi M^2) dcos/2, each mass^2 with 1/(2 pi)
    let w = kt / (8.0 * PI * t2) * (d / (8.0 * PI * s) * wc / 2.0) * (kp / (8.0 * PI * s1) * wu / 2.0) / (4.0 * PI * PI) * ws * d * l;
    let m = match p.charges {
        None => squared(p, &l4, &k),
        Some(q) => {
            // the share of this set of variables: heavy for the photon along b, the other for that along the pair
            let (z, z1) = (denominator(p, s), denominator(p, s1));
            let (n, n1) = (z.0 * z.0 + z.1 * z.1, z1.0 * z1.0 + z1.1 * z1.1);
            let h = 1.0 / (dot(&l4[1].p, &k) * n1);
            let pair = [(q[3], &l4[2]), (q[2], &l4[3])].iter().map(|(c, f)| if *c == 0.0 { 0.0 } else { 1.0 / dot(&f.p, &k) }).sum::<f64>() / n;
            let (share, sampled) = if p.heavy { (h / (h + pair), n1) } else { (pair / (h + pair), n) };
            share * sampled * photon(p, &q, &l4, &k)
        }
    };
    w * p.c / (4.0 * mt) * m
}

/// s - M^2 + i M G
fn denominator(p: &Par, s: f64) -> Cx {
    (s - p.mw * p.mw, p.mw * p.gw)
}

fn mul(a: Cx, b: Cx) -> Cx {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

fn inv(a: Cx) -> Cx {
    let n = a.0 * a.0 + a.1 * a.1;
    (a.0 / n, -a.1 / n)
}

fn real(v: &V4) -> Cur {
    std::array::from_fn(|j| if j % 2 == 0 { v[j / 2] } else { 0.0 })
}

/// x + z y
fn plus(x: &Cur, z: Cx, y: &Cur) -> Cur {
    std::array::from_fn(|j| {
        let (r, m) = (y[j & !1], y[j | 1]);
        x[j] + if j % 2 == 0 { z.0 * r - z.1 * m } else { z.0 * m + z.1 * r }
    })
}

/// The sum of |A|^2 over helicities and polarisations with a photon, without e^2 and the W's couplings. The lines are l[0] -> l[1] from charge
/// 2/3 to -1/3, q[0] to q[1], and l[2] -> l[3] from q[3] to q[2]: t -> b f f' itself, or for production u -> d and b -> t with either end in
/// the initial or the final state. With a width of the top quark the sum over polarisations is - g, as the current is not conserved then
pub fn photon(p: &Par, q: &[f64; 4], l: &[Fermion; 4], k: &V4) -> f64 {
    if p.gt > 0.0 {
        let axes: [V4; 4] = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 }));
        photon_with(p, q, l, k, &axes[1..]) - photon_with(p, q, l, k, &axes[..1])
    } else {
        photon_with(p, q, l, k, &pols(k)) - if p.real_products { width_product(p, q, l, k) } else { 0.0 }
    }
}

/// what 1 / (z0 z1*) = (x0 x1 + (M G)^2 + i ...) / (|z0| |z1|)^2 loses without (M G)^2, between emission before and after the W. The two parts are not
/// conserved by themselves: - g for the sum over polarisations, as in Feynman's gauge
fn width_product(p: &Par, q: &[f64; 4], l: &[Fermion; 4], k: &V4) -> f64 {
    let sg = |f: &Fermion| if f.leg == Leg::In || f.leg == Leg::AntiIn { -1.0 } else { 1.0 };
    let q1: V4 = std::array::from_fn(|i| sg(&l[3]) * l[3].p[i] + sg(&l[2]) * l[2].p[i]);
    let q0: V4 = std::array::from_fn(|i| q1[i] + k[i]);
    let n = |v: &V4| (dot(v, v) - p.mw * p.mw).powi(2) + (p.mw * p.gw).powi(2);
    let (top, pair) = (line(&l[0], &l[1]), line(&l[2], &l[3]));
    let mut o = 0.0;
    for i in 0..4 {
        let e: V4 = std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 });
        let a = emitting(p, &l[0], &l[1], k, &e, (q[0], q[1]));
        let b = emitting(p, &l[2], &l[3], k, &e, (q[3], q[2]));
        let sign = if i == 0 { -1.0 } else { 1.0 };
        for (x, xe) in top.iter().zip(&a) {
            for (y, ye) in pair.iter().zip(&b) {
                let (u, v) = (mink(xe, y), mink(x, ye));
                o += sign * 2.0 * (u.0 * v.0 + u.1 * v.1);
            }
        }
    }
    o * (p.mw * p.gw).powi(2) / (n(&q0) * n(&q1))
}

/// for the polarisations es, in the unitary gauge, with M^2 - i M G in every propagator of the W, so that its width leaves the current conserved
fn photon_with(p: &Par, q: &[f64; 4], l: &[Fermion; 4], k: &V4, es: &[V4]) -> f64 {
    let sum = |a: &V4, b: &V4| -> V4 { std::array::from_fn(|i| a[i] + b[i]) };
    // the W's momentum from the first line to the second, after and before a photon of the W
    let sg = |f: &Fermion| if f.leg == Leg::In || f.leg == Leg::AntiIn { -1.0 } else { 1.0 };
    let q1: V4 = std::array::from_fn(|i| sg(&l[3]) * l[3].p[i] + sg(&l[2]) * l[2].p[i]);
    let q0 = sum(&q1, k);
    let (d0, d1) = (inv(denominator(p, dot(&q0, &q0))), inv(denominator(p, dot(&q1, &q1))));
    let mc = inv((p.mw * p.mw, -p.mw * p.gw));
    let project = |j: &Cur, v: &V4| -> Cur {
        let v = real(v);
        let z = mul(mc, mink(&v, j));
        plus(j, (-z.0, -z.1), &v)
    };
    let (top, pair) = (line(&l[0], &l[1]).map(|j| project(&j, &q0)), line(&l[2], &l[3]).map(|j| project(&j, &q1)));
    let twice = sum(&q0, &q1);
    let w = if q[0] == q[1] { 0.0 } else { 1.0 };
    let mut o = 0.0;
    for e in es {
        let a = emitting(p, &l[0], &l[1], k, e, (q[0], q[1]));
        let b = emitting(p, &l[2], &l[3], k, e, (q[3], q[2]));
        // e.(Q + q), and the vectors k - q = 2 k - Q and - k - Q that the vertex contracts with the two currents
        let ec = real(e);
        let eq = dot(e, &twice);
        let (kq, kp): (V4, V4) = (std::array::from_fn(|i| k[i] - q1[i]), std::array::from_fn(|i| -k[i] - q0[i]));
        let (kq, kp) = (real(&kq), real(&kp));
        for (x, xe) in top.iter().zip(&a) {
            for (y, ye) in pair.iter().zip(&b) {
                let v = [mink(x, y), mul(mink(&ec, y), mink(&kq, x)), mul(mink(&ec, x), mink(&kp, y))];
                let v = (eq * v[0].0 + v[1].0 + v[2].0, eq * v[0].1 + v[1].1 + v[2].1);
                // the boson's charge, 0 for a Z
                let v = (w * v.0, w * v.1);
                let t = [mul(d1, mink(xe, y)), mul(d0, mink(x, ye)), mul(mul(d0, d1), v)];
                let (re, im) = (t[0].0 + t[1].0 + t[2].0, t[0].1 + t[1].1 + t[2].1);
                o += re * re + im * im;
            }
        }
    }
    o
}

/// u antid -> nu l gamma with the photon of the incoming and of the outgoing particles apart: 1 / (D0 D1) = (1 / D1 - 1 / D0) / (D0 - D1) divides the W's
/// photon between a part with the W after the photon and one with the W before it. Each part is conserved by itself.
/// {|before + after|^2 - |before|^2, |before|^2}, where before is the photon of the incoming particles; summed as photon
pub fn photon_parts(p: &Par, q: &[f64; 4], l: &[Fermion; 4], k: &V4) -> (f64, f64) {
    parts_with(p, q, l, k, &pols(k))
}

fn parts_with(p: &Par, q: &[f64; 4], l: &[Fermion; 4], k: &V4, es: &[V4]) -> (f64, f64) {
    let q1: V4 = std::array::from_fn(|i| l[3].p[i] + l[2].p[i]);
    let q0: V4 = std::array::from_fn(|i| q1[i] + k[i]);
    let twice: V4 = std::array::from_fn(|i| q0[i] + q1[i]);
    let (s0, s1) = (dot(&q0, &q0), dot(&q1, &q1));
    let (d0, d1) = (inv(denominator(p, s0)), inv(denominator(p, s1)));
    // the masses of the light fermions in the longitudinal part are left to each part's own W
    let project = |j: &Cur, v: &V4, m2: f64| -> Cur {
        let v = real(v);
        let z = mink(&v, j);
        plus(j, (-z.0 / m2, -z.1 / m2), &v)
    };
    let (top, pair) = (line(&l[0], &l[1]).map(|j| project(&j, &q0, s0)), line(&l[2], &l[3]).map(|j| project(&j, &q1, s1)));
    let (kq, kp): (V4, V4) = (std::array::from_fn(|i| k[i] - q1[i]), std::array::from_fn(|i| -k[i] - q0[i]));
    let (kq, kp) = (real(&kq), real(&kp));
    let d = 1.0 / (2.0 * dot(k, &q1));
    let (mut rest, mut before) = (0.0, 0.0);
    for e in es {
        let a = emitting(p, &l[0], &l[1], k, e, (q[0], q[1]));
        let b = emitting(p, &l[2], &l[3], k, e, (q[3], q[2]));
        let (ec, eq) = (real(e), dot(e, &twice));
        for (x, xe) in top.iter().zip(&a) {
            for (y, ye) in pair.iter().zip(&b) {
                let v = [mink(x, y), mul(mink(&ec, y), mink(&kq, x)), mul(mink(&ec, x), mink(&kp, y))];
                let v = (d * (eq * v[0].0 + v[1].0 + v[2].0), d * (eq * v[0].1 + v[1].1 + v[2].1));
                let (i, f) = (mink(xe, y), mink(x, ye));
                let (i, f) = (mul(d1, (i.0 + v.0, i.1 + v.1)), mul(d0, (f.0 - v.0, f.1 - v.1)));
                before += i.0 * i.0 + i.1 * i.1;
                rest += f.0 * f.0 + f.1 * f.1 + 2.0 * (f.0 * i.0 + f.1 * i.1);
            }
        }
    }
    (rest, before)
}

/// u antid -> W -> l nu gamma with the photon from the decay of a W of mass^2 q0^2 alone, which is conserved by itself: |A|^2 summed, without the propagator of
/// this W, e^2 and couplings. l as in photon, charges of the fermion l[3] and of l[2], whose difference is the W's
pub fn decay_photon(q: (f64, f64), l: &[Fermion; 4], k: &V4) -> f64 {
    decay_with(q, l, k, &pols(k))
}

fn decay_with(q: (f64, f64), l: &[Fermion; 4], k: &V4, es: &[V4]) -> f64 {
    let q1: V4 = std::array::from_fn(|i| l[3].p[i] + l[2].p[i]);
    let q0: V4 = std::array::from_fn(|i| q1[i] + k[i]);
    let (m2, s1) = (dot(&q0, &q0), dot(&q1, &q1));
    let p = Par { kind: 0, heavy: true, compound: false, rs: m2.sqrt(), m: [0.0; 4], gt: 0.0, mw: m2.sqrt(), gw: 0.0, c: 1.0, cut: 0.0, charges: None, real_products: false };
    let project = |j: &Cur, v: &V4| -> Cur {
        let v = real(v);
        let z = mink(&v, j);
        plus(j, (-z.0 / m2, -z.1 / m2), &v)
    };
    let (top, pair) = (line(&l[0], &l[1]).map(|j| project(&j, &q0)), line(&l[2], &l[3]).map(|j| project(&j, &q1)));
    let mut o = 0.0;
    for e in es {
        let b = emitting(&p, &l[2], &l[3], k, e, q);
        let ec = real(e);
        let eq = 2.0 * dot(e, &q1) + dot(e, k);
        let (kq, kp): (V4, V4) = (std::array::from_fn(|i| k[i] - q1[i]), std::array::from_fn(|i| -k[i] - q0[i]));
        let (kq, kp) = (real(&kq), real(&kp));
        for x in &top {
            for (y, ye) in pair.iter().zip(&b) {
                let v = [mink(x, y), mul(mink(&ec, y), mink(&kq, x)), mul(mink(&ec, x), mink(&kp, y))];
                let d = (q.1 - q.0) / (s1 - m2);
                let a = mink(x, ye);
                let (re, im) = (a.0 + d * (eq * v[0].0 + v[1].0 + v[2].0), a.1 + d * (eq * v[0].1 + v[1].1 + v[2].1));
                o += re * re + im * im;
            }
        }
    }
    o
}

/// a line's currents with a photon, charges of the incoming and of the outgoing fermion; z / (z + i mt Gt) for the propagator of the top quark
fn emitting(p: &Par, a: &Fermion, b: &Fermion, k: &V4, e: &V4, q: (f64, f64)) -> [Cur; 4] {
    let (s1, s2) = (if a.leg == Leg::In { -1.0 } else { 1.0 }, if b.leg == Leg::Out { 1.0 } else { -1.0 });
    let comb = |x: f64, p: &V4, y: f64| -> V4 { std::array::from_fn(|i| x * p[i] + y * k[i]) };
    let (qa, da) = (comb(-s1, &a.p, -1.0), 2.0 * s1 * dot(&a.p, k));
    let (qb, db) = (comb(s2, &b.p, 1.0), 2.0 * s2 * dot(&b.p, k));
    let f = |c: f64, d: f64, m: f64| if p.gt > 0.0 && m == p.m[0] { mul((c * d, 0.0), inv((d, m * p.gt))) } else { (c, 0.0) };
    let (fa, fb) = (f(q.0, da, a.m), f(q.1, db, b.m));
    std::array::from_fn(|i| {
        let (ua, ub) = (spinor(a.leg, &a.p, a.m, i % 2), spinor(b.leg, &b.p, b.m, i / 2));
        let xa = current(&ub, &propagate(&qa, a.m, da, &slash(e, 1.0, 1.0, &ua)))[0];
        let xb = current(&propagate(&qb, b.m, db, &slash(e, 1.0, 1.0, &ub)), &ua)[0];
        plus(&plus(&[0.0; 8], fa, &xa), fb, &xb)
    })
}

/// a line's left- and right-handed currents, for the four pairs of helicities
pub fn line_both(a: &Fermion, b: &Fermion) -> [[Cur; 2]; 4] {
    std::array::from_fn(|i| current(&spinor(b.leg, &b.p, b.m, i / 2), &spinor(a.leg, &a.p, a.m, i % 2)))
}

/// the same with a photon of a fermion of charge q
pub fn emitting_both(a: &Fermion, b: &Fermion, k: &V4, e: &V4, q: f64) -> [[Cur; 2]; 4] {
    let (s1, s2) = (if a.leg == Leg::In { -1.0 } else { 1.0 }, if b.leg == Leg::Out { 1.0 } else { -1.0 });
    let comb = |x: f64, p: &V4, y: f64| -> V4 { std::array::from_fn(|i| x * p[i] + y * k[i]) };
    let (qa, da) = (comb(-s1, &a.p, -1.0), 2.0 * s1 * dot(&a.p, k));
    let (qb, db) = (comb(s2, &b.p, 1.0), 2.0 * s2 * dot(&b.p, k));
    std::array::from_fn(|i| {
        let (ua, ub) = (spinor(a.leg, &a.p, a.m, i % 2), spinor(b.leg, &b.p, b.m, i / 2));
        let xa = current(&ub, &propagate(&qa, a.m, da, &slash(e, 1.0, 1.0, &ua)));
        let xb = current(&propagate(&qb, b.m, db, &slash(e, 1.0, 1.0, &ub)), &ua);
        std::array::from_fn(|h| std::array::from_fn(|j| q * (xa[h][j] + xb[h][j])))
    })
}

fn production(p: &Par, u: &[f64; 5]) -> f64 {
    let [mt, mb, mu, md] = p.m;
    let s = p.rs * p.rs;
    let lo = (mt + mb) * (mt + mb);
    let d0 = 2.0 * p.cut * p.rs;
    if s - lo <= d0 {
        return 0.0;
    }
    let (d, l) = if p.charges.is_some() && !p.heavy {
        // evenly in log(d / (s - d)): far above the threshold a photon that leaves little energy is as likely as a soft one
        let (y0, y1) = ((d0 / (s - d0)).ln(), ((s - lo) / lo).ln());
        let y = (y0 + (y1 - y0) * u[1]).exp();
        let d = s * y / (1.0 + y);
        (d, (y1 - y0) * (s - d) / s)
    } else {
        let l = ((s - lo) / d0).ln();
        (d0 * (u[1] * l).exp(), l)
    };
    let s1 = s - d;
    let e = d / (2.0 * p.rs);
    let ki = kallen(s, mu * mu, md * md);
    let (eu, ed) = ((s + mu * mu - md * md) / (2.0 * p.rs), (s + md * md - mu * mu) / (2.0 * p.rs));
    let pi = ki / (2.0 * p.rs);
    let (c, wc) = if p.heavy { (1.0 - 2.0 * u[2], 2.0) } else { two_sides(pi / eu.max(ed), u[2]) };
    let k = [e, e * (1.0 - c * c).max(0.0).sqrt(), 0.0, e * c];
    let pq = [p.rs - e, -k[1], 0.0, -k[3]];
    let kf = kallen(s1, mb * mb, mt * mt);
    // the antiquark b against the gluon
    let (cb, wb) = if p.heavy { one_side(kf / (s1 + mb * mb - mt * mt), u[3]) } else { (1.0 - 2.0 * u[3], 2.0) };
    let (pb, pt) = split(&pq, s1, &k, (mb, mt), cb, 2.0 * PI * u[4]);
    let l4 = [
        Fermion { leg: Leg::AntiOut, p: pb, m: mb },
        Fermion { leg: Leg::Out, p: pt, m: mt },
        Fermion { leg: Leg::In, p: [eu, 0.0, 0.0, pi], m: mu },
        Fermion { leg: Leg::AntiIn, p: [ed, 0.0, 0.0, -pi], m: md },
    ];
    let m = match p.charges {
        None => squared(p, &l4, &k),
        Some(q) => {
            // as in the decay: the photon along b with the W at s, or along the incoming quarks with the W at s1
            let n = |s: f64| (s - p.mw * p.mw).powi(2) + (p.mw * p.gw).powi(2);
            let [b, t, u, d] = l4;
            let (h, i) = (1.0 / (dot(&b.p, &k) * n(s)), (1.0 / dot(&u.p, &k) + 1.0 / dot(&d.p, &k)) / n(s1));
            let (share, sampled) = if p.heavy { (h / (h + i), n(s)) } else { (i / (h + i), n(s1)) };
            share * sampled * photon(p, &q, &[u, d, b, t], &k)
        }
    };
    let sw = if p.heavy { s } else { s1 };
    let (x, y) = (sw - p.mw * p.mw, p.mw * p.gw);
    let w = (d / (8.0 * PI * s) * wc / 2.0) * (kf / (8.0 * PI * s1) * wb / 2.0) / (2.0 * PI) * d * l / (x * x + y * y);
    GEV2_PB * w * p.c / (2.0 * ki) / 4.0 * m
}

/// cos evenly in 1 / (a - b cos): {cos, dcos/du / (a - b cos)^2}
fn pole(a: f64, b: f64, u: f64) -> (f64, f64) {
    let (lo, hi) = (1.0 / (a + b), 1.0 / (a - b));
    let y = lo + (hi - lo) * u;
    ((a - 1.0 / y) / b, (hi - lo) / b)
}

/// M^2 - (p - p')^2 = a - b cos for p in the frame of the total momentum with mass w, p' of energy eo and momentum po there
fn exchanged(p: &Par, v: (f64, f64, f64), o: (f64, f64, f64)) -> (f64, f64) {
    (p.mw * p.mw - v.2 * v.2 - o.2 * o.2 + 2.0 * v.0 * o.0, 2.0 * v.1 * o.1)
}

/// b along +z, the light quark along -z. The line in -> out radiates, the other goes si -> so. Two sets of variables, for the gluon along
/// in and along out, with the weights (out.k) and (in.k) over their sum
fn exchange(p: &Par, u: &[f64; 5]) -> f64 {
    let [mt, mb, mu, md] = p.m;
    let (ma, mc) = if p.kind == 2 { (mu, md) } else { (md, mu) };
    let (rs, s) = (p.rs, p.rs * p.rs);
    let ki = kallen(s, mb * mb, ma * ma);
    let pi = ki / (2.0 * rs);
    let b = [(s + mb * mb - ma * ma) / (2.0 * rs), 0.0, 0.0, pi];
    let a = [(s + ma * ma - mb * mb) / (2.0 * rs), 0.0, 0.0, -pi];
    let (pin, si, m_out, m_si, m_so) = if p.heavy { (b, a, mt, ma, mc) } else { (a, b, mc, mb, mt) };
    // the squared amplitude times the share of the set of variables, for the photon along in (first) or along out
    let matrix = |out: V4, so: V4, k: &V4, first: bool| -> f64 {
        let (t, c) = if p.heavy { (out, so) } else { (so, out) };
        let light = if p.kind == 2 {
            [Fermion { leg: Leg::In, p: a, m: ma }, Fermion { leg: Leg::Out, p: c, m: mc }]
        } else {
            [Fermion { leg: Leg::AntiOut, p: c, m: mc }, Fermion { leg: Leg::AntiIn, p: a, m: ma }]
        };
        let [l0, l1] = light;
        let l4 = [Fermion { leg: Leg::In, p: b, m: mb }, Fermion { leg: Leg::Out, p: t, m: mt }, l0, l1];
        match p.charges {
            None => {
                let (di, d_o) = (dot(&pin, k), dot(&out, k));
                (if first { d_o } else { di }) / (di + d_o) * squared(p, &l4, k)
            }
            Some(q) => {
                // M^2 - t for either line's momentum transfer
                let n = |x: &V4, y: &V4| {
                    let v: V4 = std::array::from_fn(|i| x[i] - y[i]);
                    (p.mw * p.mw - dot(&v, &v)).powi(2)
                };
                let (nh, nl) = (n(&a, &c), n(&b, &t));
                let all = (1.0 / dot(&b, k) + 1.0 / dot(&t, k)) / nh + (1.0 / dot(&a, k) + 1.0 / dot(&c, k)) / nl;
                let x = if first { &pin } else { &out };
                let [l0, l1, l2, l3] = l4;
                1.0 / (dot(x, k) * all) * photon(p, &q, &[l2, l3, l0, l1], k)
            }
        }
    };
    let ph = 2.0 * PI * u[4];
    let mut o = 0.0;
    let top = (s - (mt + mc) * (mt + mc)) / (2.0 * rs);
    if top > p.cut {
        let l = (top / p.cut).ln();
        let e = p.cut * (u[1] * l).exp();
        let (c, wc) = one_side(pi / pin[0], u[2]);
        let k = [e, e * (1.0 - c * c).max(0.0).sqrt(), 0.0, e * c * pin[3].signum()];
        let q = [rs - e, -k[1], 0.0, -k[3]];
        let s1 = s - 2.0 * rs * e;
        let w = s1.sqrt();
        let v = boost(&[q[0], -q[1], -q[2], -q[3]], w, &si);
        let kf = kallen(s1, m_so * m_so, m_out * m_out);
        let (x, y) = exchanged(p, (v[0], norm3(&v), m_si), ((s1 + m_so * m_so - m_out * m_out) / (2.0 * w), kf / (2.0 * w), m_so));
        let (cs, ws) = pole(x, y, u[3]);
        let (so, out) = split(&q, s1, &si, (m_so, m_out), cs, ph);
        o += e * e * l * wc / (8.0 * PI * PI) * kf / (8.0 * PI * s1) * ws / 2.0 * matrix(out, so, &k, true);
    }
    let m2 = m_out * m_out;
    let (lo, hi) = (2.0 * p.cut * m2 / rs, (rs - m_so) * (rs - m_so) - m2);
    if hi > lo {
        let l = (hi / lo).ln();
        let d = lo * (u[1] * l).exp();
        let sx = m2 + d;
        let w = sx.sqrt();
        let kf = kallen(s, m_so * m_so, sx);
        let px = kf / (2.0 * rs);
        let (eo, ex) = ((s + m_so * m_so - sx) / (2.0 * rs), (s + sx - m_so * m_so) / (2.0 * rs));
        let es = d / (2.0 * w);
        let (e0, e1) = (p.cut.max(es * w / (ex + px)), es * (ex + px) / w);
        if e1 > e0 && px > 0.0 {
            let le = (e1 / e0).ln();
            let e = e0 * (u[2] * le).exp();
            let cx = ((e * w / es - ex) / px).clamp(-1.0, 1.0);
            let (x, y) = exchanged(p, (si[0], pi, m_si), (eo, px, m_so));
            let (cs, ws) = pole(x, y, u[3]);
            let sn = (1.0 - cs * cs).max(0.0).sqrt();
            let so = [eo, px * sn, 0.0, px * cs * si[3].signum()];
            let (k, out) = split(&[ex, -so[1], 0.0, -so[3]], sx, &so, (0.0, m_out), -cx, ph);
            o += d * l / (2.0 * PI) * kf / (8.0 * PI * s) * ws / 2.0 * d / (8.0 * PI * sx) * (w * e * le / (es * px)) / 2.0 * matrix(out, so, &k, false);
        }
    }
    GEV2_PB * p.c / (2.0 * ki) / 4.0 * o
}

/// the sum over all spins of |J1.J2|^2, left-handed currents, the gluon at the first line (heavy) or the second
fn squared(p: &Par, l: &[Fermion; 4], k: &V4) -> f64 {
    let (a, b) = if p.heavy { ((&l[0], &l[1]), (&l[2], &l[3])) } else { ((&l[2], &l[3]), (&l[0], &l[1])) };
    let plain = line(b.0, b.1);
    let t = |f: &Fermion| if p.heavy && f.m == p.m[0] { p.m[0] * p.gt } else { 0.0 };
    let mut o = 0.0;
    // -g for the sum over polarisations where the width spoils the conservation of the current
    let feynman = p.heavy && p.gt > 0.0;
    let axes: [V4; 4] = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { 1.0 } else { 0.0 }));
    let two = pols(k);
    for (sg, e) in if feynman { axes.iter().enumerate().map(|(i, e)| (if i == 0 { -1.0 } else { 1.0 }, e)).collect::<Vec<_>>() } else { two.iter().map(|e| (1.0, e)).collect() } {
        for x in radiating(a.0, a.1, k, e, (t(a.0), t(a.1))) {
            for y in &plain {
                let z = mink(&x, y);
                o += sg * (z.0 * z.0 + z.1 * z.1);
            }
        }
    }
    o
}

pub fn line(a: &Fermion, b: &Fermion) -> [Cur; 4] {
    std::array::from_fn(|i| current(&spinor(b.leg, &b.p, b.m, i / 2), &spinor(a.leg, &a.p, a.m, i % 2))[0])
}

/// a from which the line comes (In: u, AntiOut: v), b to which it goes; g the width times mass of either propagator: z/(z - i g)
pub fn radiating(a: &Fermion, b: &Fermion, k: &V4, e: &V4, g: (f64, f64)) -> [Cur; 4] {
    let s1 = if a.leg == Leg::In { -1.0 } else { 1.0 };
    let s2 = if b.leg == Leg::Out { 1.0 } else { -1.0 };
    let comb = |x: f64, p: &V4, y: f64| -> V4 { std::array::from_fn(|i| x * p[i] + y * k[i]) };
    // the propagators of the outer lines: q = p - k for the incoming quark, -(p + k) for the outgoing antiquark
    let (qa, da) = (comb(-s1, &a.p, -1.0), 2.0 * s1 * dot(&a.p, k));
    let (qb, db) = (comb(s2, &b.p, 1.0), 2.0 * s2 * dot(&b.p, k));
    let f = |d: f64, g: f64| {
        let n = d * d + g * g;
        (d * d / n, -d * g / n)
    };
    let (fa, fb) = (f(da, g.0), f(db, g.1));
    std::array::from_fn(|i| {
        let (ua, ub) = (spinor(a.leg, &a.p, a.m, i % 2), spinor(b.leg, &b.p, b.m, i / 2));
        let xa = current(&ub, &propagate(&qa, a.m, da, &slash(e, 1.0, 1.0, &ua)))[0];
        let xb = current(&propagate(&qb, b.m, db, &slash(e, 1.0, 1.0, &ub)), &ua)[0];
        std::array::from_fn(|j| {
            let (r, m) = (j & !1, j | 1);
            if j % 2 == 0 {
                fa.0 * xa[r] - fa.1 * xa[m] + fb.0 * xb[r] - fb.1 * xb[m]
            } else {
                fa.0 * xa[m] + fa.1 * xa[r] + fb.0 * xb[m] + fb.1 * xb[r]
            }
        })
    })
}

pub fn pols(k: &V4) -> [V4; 2] {
    let [e, x, y, z] = *k;
    let t = (x * x + y * y).sqrt();
    if t > 1.0e-12 * e.abs() {
        [[0.0, x * z / (e * t), y * z / (e * t), -t / e], [0.0, -y / t, x / t, 0.0]]
    } else {
        [[0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// both parts are conserved, and together they are the complete amplitude
    #[test]
    fn parts_are_conserved() {
        let (s, s1, m) = (95.0f64 * 95.0, 70.0f64 * 70.0, 1.0e-3);
        let e = (s - s1) / (2.0 * s.sqrt());
        let k = [e, 0.6 * e, 0.0, 0.8 * e];
        let pq = [s.sqrt() - e, -k[1], 0.0, -k[3]];
        let (pl, pn) = split(&pq, s1, &k, (m, m), 0.3, 1.1);
        let h = s.sqrt() / 2.0;
        let f = |leg, p| Fermion { leg, p, m };
        let l = [f(Leg::In, [h, 0.0, 0.0, h]), f(Leg::AntiIn, [h, 0.0, 0.0, -h]), f(Leg::AntiOut, pl), f(Leg::Out, pn)];
        let p = Par { kind: 0, heavy: true, compound: false, rs: s.sqrt(), m: [0.0; 4], gt: 0.0, mw: 80.4, gw: 2.08, c: 1.0, cut: 0.0, charges: None, real_products: false };
        let q = [2.0 / 3.0, -1.0 / 3.0, 0.0, -1.0];
        let (a, b) = photon_parts(&p, &q, &l, &k);
        let (c, d) = parts_with(&p, &q, &l, &k, &[k]);
        assert!(b > 0.0 && d / (e * e) < 1.0e-9 * b && c.abs() / (e * e) < 1.0e-9 * b, "{a} {b} {c} {d}");
        let t = photon(&p, &q, &l, &k);
        assert!(((a + b) / t - 1.0).abs() < 1.0e-6, "{a} {b} {t}");
    }

    /// the photon's current of the decay alone is conserved
    #[test]
    fn decay_current_is_conserved() {
        let (s, s1, ml) = (85.0f64 * 85.0, 60.0f64 * 60.0, 0.10566);
        let e = (s - s1) / (2.0 * s.sqrt());
        let k = [e, 0.6 * e, 0.0, 0.8 * e];
        let pq = [s.sqrt() - e, -k[1], 0.0, -k[3]];
        let (pl, pn) = split(&pq, s1, &k, (ml, 1.0e-4), 0.3, 1.1);
        let h = s.sqrt() / 2.0;
        let f = |leg, p, m| Fermion { leg, p, m };
        let l = [f(Leg::In, [h, 0.0, 0.0, h], 1.0e-4), f(Leg::AntiIn, [h, 0.0, 0.0, -h], 1.0e-4), f(Leg::AntiOut, pl, ml), f(Leg::Out, pn, 1.0e-4)];
        let (a, b) = (decay_with((-1.0, 0.0), &l, &k, &[k]) / (e * e), decay_photon((-1.0, 0.0), &l, &k));
        assert!(b > 0.0 && a < 1.0e-9 * b, "{a} {b}");
    }

    /// with k in the place of the polarisation the amplitude vanishes, also next to the resonance and with a width
    #[test]
    fn photon_current_is_conserved() {
        let m = [174.2, 4.7, 0.062, 0.083];
        for (q, u) in [([2.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0], 0.3), ([2.0 / 3.0, -1.0 / 3.0, 0.0, -1.0], 0.7)] {
            let p = Par { kind: 0, heavy: true, compound: false, rs: 0.0, m, gt: 0.0, mw: 80.403, gw: 2.141, c: 1.0, cut: 0.1, charges: Some(q), real_products: false };
            let (s, s1) = (90.0f64 * 90.0, 80.0f64 * 80.0);
            let (rs, kt) = (s.sqrt(), kallen(m[0] * m[0], m[1] * m[1], s));
            let pz = kt / (2.0 * m[0]);
            let w = [(pz * pz + s).sqrt(), 0.0, 0.0, pz];
            let e = (s - s1) / (2.0 * rs);
            let k = boost(&w, rs, &[e, e * 0.8, 0.0, e * 0.6]);
            let pq = std::array::from_fn(|i| w[i] - k[i]);
            let (pu, pd) = split(&pq, s1, &k, (m[2], m[3]), u, 1.1);
            let l = [
                Fermion { leg: Leg::In, p: [m[0], 0.0, 0.0, 1.0e-30], m: m[0] },
                Fermion { leg: Leg::Out, p: [(pz * pz + m[1] * m[1]).sqrt(), 0.0, 0.0, -pz], m: m[1] },
                Fermion { leg: Leg::AntiOut, p: pd, m: m[3] },
                Fermion { leg: Leg::Out, p: pu, m: m[2] },
            ];
            let (x, y) = (photon_with(&p, &q, &l, &k, &[k]), photon(&p, &q, &l, &k));
            assert!(x < 1.0e-18 * y * k[0] * k[0], "{x} {y}");
        }
    }
}
