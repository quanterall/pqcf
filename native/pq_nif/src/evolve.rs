//! Evolution of parton densities with the QCD kernels of the second order and photons of the first: the loop of pq_dglap.erl. The densities are x f at the
//! nodes of a grid in x, (1 - x)^4 times cubic polynomials in the logarithm of x / (1 - x) between them; the convolutions are matrices, the scale is integrated with Runge and Kutta.
use std::f64::consts::PI;

const CF: f64 = 4.0 / 3.0;
const CA: f64 = 3.0;
const TR: f64 = 0.5;
const ZETA3: f64 = 1.202_056_903_159_594_2;

/// A(z) / (1 - z)_+ + R(z) + D delta(1 - z), in units of alpha_s / (2 pi) or its square
pub struct Kernel {
    pub a: fn(f64, f64) -> f64,
    pub r: fn(f64, f64) -> f64,
    pub d: fn(f64) -> f64,
}

fn pqq(z: f64) -> f64 {
    2.0 / (1.0 - z) - 1.0 - z
}
fn pqg(z: f64) -> f64 {
    z * z + (1.0 - z) * (1.0 - z)
}
fn pgq(z: f64) -> f64 {
    (1.0 + (1.0 - z) * (1.0 - z)) / z
}
fn pgg(z: f64) -> f64 {
    1.0 / (1.0 - z) + 1.0 / z - 2.0 + z * (1.0 - z)
}

/// Li2(x) for x <= 1
pub fn li2(x: f64) -> f64 {
    if x > 0.5 {
        if x >= 1.0 {
            return PI * PI / 6.0;
        }
        return PI * PI / 6.0 - x.ln() * (1.0 - x).ln() - li2(1.0 - x);
    }
    if x < -1.0 {
        return -PI * PI / 6.0 - 0.5 * (-x).ln().powi(2) - li2(1.0 / x);
    }
    if x < -0.5 {
        return -li2(x / (x - 1.0)) - 0.5 * (1.0 - x).ln().powi(2);
    }
    let (mut s, mut p) = (0.0, 1.0);
    for k in 1..80 {
        p *= x;
        let t = p / (k * k) as f64;
        s += t;
        if t.abs() < 1.0e-17 {
            break;
        }
    }
    s
}

/// the integral of dz / z log((1 - z) / z) from x / (1 + x) to 1 / (1 + x)
fn s2(x: f64) -> f64 {
    -2.0 * li2(-x) + 0.5 * x.ln().powi(2) - 2.0 * x.ln() * (1.0 + x).ln() - PI * PI / 6.0
}

fn cusp(nf: f64) -> f64 {
    CF * (CA * (67.0 / 18.0 - PI * PI / 6.0) - TR * nf * 10.0 / 9.0)
}

/// quark to the same quark, second order, without the distributions at z = 1
fn valence(z: f64, nf: f64) -> f64 {
    let (l, m) = (z.ln(), (1.0 - z).ln());
    let p = pqq(z);
    CF * CF * (-(2.0 * l * m + 1.5 * l) * p - (1.5 + 3.5 * z) * l - 0.5 * (1.0 + z) * l * l - 5.0 * (1.0 - z))
        + CF * CA * ((0.5 * l * l + 11.0 / 6.0 * l) * p - (67.0 / 18.0 - PI * PI / 6.0) * (1.0 + z) + (1.0 + z) * l + 20.0 / 3.0 * (1.0 - z))
        + CF * TR * nf * (-2.0 / 3.0 * l * p + 10.0 / 9.0 * (1.0 + z) - 4.0 / 3.0 * (1.0 - z))
}
/// quark to its antiquark
fn anti(z: f64) -> f64 {
    let l = z.ln();
    CF * (CF - CA / 2.0) * (2.0 * (2.0 / (1.0 + z) - 1.0 + z) * s2(z) + 2.0 * (1.0 + z) * l + 4.0 * (1.0 - z))
}
/// quark to any quark or antiquark
fn sea(z: f64) -> f64 {
    let l = z.ln();
    CF * TR * (20.0 / (9.0 * z) - 2.0 + 6.0 * z - 56.0 / 9.0 * z * z + (1.0 + 5.0 * z + 8.0 / 3.0 * z * z) * l - (1.0 + z) * l * l)
}
fn delta_q(nf: f64) -> f64 {
    let z2 = PI * PI / 6.0;
    CF * CF * (0.375 - 3.0 * z2 + 6.0 * ZETA3) + CF * CA * (17.0 / 24.0 + 11.0 / 3.0 * z2 - 3.0 * ZETA3) - CF * TR * nf * (1.0 / 6.0 + 4.0 / 3.0 * z2)
}
/// gluon to one quark
fn qg1(z: f64) -> f64 {
    let (l, m) = (z.ln(), (1.0 - z).ln());
    let k = m - l;
    let p = pqg(z);
    CF * TR / 2.0 * (4.0 - 9.0 * z - (1.0 - 4.0 * z) * l - (1.0 - 2.0 * z) * l * l + 4.0 * m + (2.0 * k * k - 4.0 * k - 2.0 / 3.0 * PI * PI + 10.0) * p)
        + CA * TR / 2.0
            * (182.0 / 9.0 + 14.0 / 9.0 * z + 40.0 / (9.0 * z) + (136.0 / 3.0 * z - 38.0 / 3.0) * l - 4.0 * m - (2.0 + 8.0 * z) * l * l
                + (-l * l + 44.0 / 3.0 * l - 2.0 * m * m + 4.0 * m + PI * PI / 3.0 - 218.0 / 9.0) * p
                + 2.0 * pqg(-z) * s2(z))
}
fn gq1(z: f64, nf: f64) -> f64 {
    let (l, m) = (z.ln(), (1.0 - z).ln());
    let p = pgq(z);
    CF * CF * (-2.5 - 3.5 * z + (2.0 + 3.5 * z) * l - (1.0 - 0.5 * z) * l * l - 2.0 * z * m - (3.0 * m + m * m) * p)
        + CF * CA
            * (28.0 / 9.0 + 65.0 / 18.0 * z + 44.0 / 9.0 * z * z - (12.0 + 5.0 * z + 8.0 / 3.0 * z * z) * l + (4.0 + z) * l * l + 2.0 * z * m
                + s2(z) * pgq(-z)
                + (0.5 - 2.0 * l * m + 0.5 * l * l + 11.0 / 3.0 * m + m * m - PI * PI / 6.0) * p)
        + CF * TR * nf * (-4.0 / 3.0 * z - (20.0 / 9.0 + 4.0 / 3.0 * m) * p)
}
fn cusp_g(nf: f64) -> f64 {
    CA * CA * (67.0 / 9.0 - PI * PI / 3.0) - 20.0 / 9.0 * CA * TR * nf
}
fn gg1(z: f64, nf: f64) -> f64 {
    let (l, m) = (z.ln(), (1.0 - z).ln());
    let p = pgg(z);
    let rest = p - 1.0 / (1.0 - z);
    let minus = 1.0 / (1.0 + z) - 1.0 / z - 2.0 - z * (1.0 + z);
    CF * TR * nf * (-16.0 + 8.0 * z + 20.0 / 3.0 * z * z + 4.0 / (3.0 * z) - (6.0 + 10.0 * z) * l - (2.0 + 2.0 * z) * l * l)
        + CA * TR * nf * (2.0 - 2.0 * z + 26.0 / 9.0 * (z * z - 1.0 / z) - 4.0 / 3.0 * (1.0 + z) * l)
        + CA * CA
            * (13.5 * (1.0 - z) + 67.0 / 9.0 * (z * z - 1.0 / z) - (25.0 / 3.0 - 11.0 / 3.0 * z + 44.0 / 3.0 * z * z) * l + 4.0 * (1.0 + z) * l * l + 2.0 * minus * s2(z)
                + (-4.0 * l * m + l * l) * p)
        + cusp_g(nf) * rest
}
fn delta_g(nf: f64) -> f64 {
    CA * CA * (8.0 / 3.0 + 3.0 * ZETA3) - CF * TR * nf - 4.0 / 3.0 * CA * TR * nf
}

/// first order: q q, g to one quark, q g, g g; second: P+ and P- between quarks, any quark from a quark, g to one quark, q g, g g
pub const KERNELS: [Kernel; 10] = [
    Kernel { a: |_, _| 2.0 * CF, r: |z, _| -CF * (1.0 + z), d: |_| 1.5 * CF },
    Kernel { a: |_, _| 0.0, r: |z, _| TR * pqg(z), d: |_| 0.0 },
    Kernel { a: |_, _| 0.0, r: |z, _| CF * pgq(z), d: |_| 0.0 },
    Kernel { a: |_, _| 2.0 * CA, r: |z, _| 2.0 * CA * (1.0 / z - 2.0 + z * (1.0 - z)), d: |n| 11.0 / 6.0 * CA - 2.0 / 3.0 * TR * n },
    Kernel { a: |_, n| 2.0 * cusp(n), r: |z, n| valence(z, n) + anti(z), d: delta_q },
    Kernel { a: |_, n| 2.0 * cusp(n), r: |z, n| valence(z, n) - anti(z), d: delta_q },
    Kernel { a: |_, _| 0.0, r: |z, _| sea(z), d: |_| 0.0 },
    Kernel { a: |_, _| 0.0, r: |z, _| qg1(z), d: |_| 0.0 },
    Kernel { a: |_, _| 0.0, r: gq1, d: |_| 0.0 },
    Kernel { a: |_, n| cusp_g(n), r: gg1, d: delta_g },
];

const GX: [f64; 5] = [0.148_874_338_981_631_2, 0.433_395_394_129_247_2, 0.679_409_568_299_024_4, 0.865_063_366_688_984_5, 0.973_906_528_517_171_7];
const GW: [f64; 5] = [0.295_524_224_714_752_9, 0.269_266_719_309_996_35, 0.219_086_362_515_982_04, 0.149_451_349_150_580_6, 0.066_671_344_308_688_14];

fn gauss(a: f64, b: f64, mut f: impl FnMut(f64, f64)) {
    let (m, h) = ((a + b) / 2.0, (b - a) / 2.0);
    for (x, w) in GX.iter().zip(GW) {
        f(m - h * x, h * w);
        f(m + h * x, h * w);
    }
}

fn w(x: f64) -> f64 {
    (x / (1.0 - x)).ln()
}

/// moment: the integral of z^(n - 1) K(z), for the sum rules
#[cfg(test)]
pub fn moment(k: &Kernel, nf: f64, n: f64) -> f64 {
    let mut s = (k.d)(nf);
    for i in 0..60 {
        // geometric towards both ends
        let e = |j: i32| 0.5 * 0.5f64.powi(j);
        gauss(e(i + 1), e(i), |z, g| s += g * (z.powf(n - 1.0) * ((k.r)(z, nf) + (k.a)(z, nf) / (1.0 - z)) - (k.a)(1.0, nf) / (1.0 - z)));
        if i < 45 {
            gauss(e(i + 1), e(i), |y, g| {
                let z = 1.0 - y;
                s += g * (z.powf(n - 1.0) * (k.r)(z, nf) + ((k.a)(z, nf) * z.powf(n - 1.0) - (k.a)(1.0, nf)) / y);
            });
        }
    }
    s
}

/// row-wise matrix of F -> int_x^1 dz K(z) F(x / z), F = x f, on the nodes x (rising, the last one is below 1 and F vanishes at 1)
pub fn matrix(k: &Kernel, nf: f64, x: &[f64]) -> Vec<Vec<f64>> {
    let n = x.len();
    let u: Vec<f64> = x.iter().map(|x| w(*x)).collect();
    // values of the interpolation at y as four weights from node i on; above the last node a power of 1 - y
    let basis = |y: f64, c: usize, f: &mut dyn FnMut(usize, f64)| {
        if c + 1 >= n {
            f(n - 1, ((1.0 - y) / (1.0 - x[n - 1])).powi(4));
            return;
        }
        let i = c.saturating_sub(1).min(n - 4);
        let v = w(y);
        for j in i..i + 4 {
            let mut p = ((1.0 - y) / (1.0 - x[j])).powi(4);
            for m in i..i + 4 {
                if m != j {
                    p *= (v - u[m]) / (u[j] - u[m]);
                }
            }
            f(j, p);
        }
    };
    (0..n)
        .map(|i| {
            let mut r = vec![0.0; n];
            let a1 = (k.a)(1.0, nf);
            r[i] += (k.d)(nf) + a1 * (1.0 - x[i]).ln();
            for c in i..n {
                let (y0, y1) = (x[c], if c + 1 < n { x[c + 1] } else { 1.0 });
                // z = x / y from y1 to y0
                let (z0, z1) = (x[i] / y1, x[i] / y0);
                let mut cell = |a: f64, b: f64| {
                    gauss(a, b, |z, g| {
                        basis((x[i] / z).clamp(y0, y1.min(1.0 - 1.0e-16)), c, &mut |j, p| r[j] += g * p * ((k.r)(z, nf) + (k.a)(z, nf) / (1.0 - z)));
                        r[i] -= g * a1 / (1.0 - z);
                    })
                };
                if c == i {
                    let d = z1 - z0;
                    for j in 0..24 {
                        cell(z1 - d * 0.5f64.powi(j), z1 - d * 0.5f64.powi(j + 1));
                    }
                } else {
                    cell(z0, z1);
                }
            }
            r
        })
        .collect()
}

pub struct Setup {
    pub nf: usize,
    /// squared charges of the flavours
    pub e2: Vec<f64>,
    /// 1 or 2 for the QCD order
    pub order: usize,
    /// colour factor of a photon's splitting to quarks and what the leptons add to its sum of squared charges
    pub colour: f64,
    pub leptons: f64,
}

/// f: nf quarks, nf antiquarks, gluon, photon at the nodes; steps: (h, (a_s, a) at the start, the middle and the end), h in log mu^2, a = alpha / (2 pi)
pub fn evolve(s: &Setup, x: &[f64], f: &mut Vec<Vec<f64>>, steps: &[(f64, [(f64, f64); 3])]) {
    let nf = s.nf as f64;
    let m: Vec<Vec<Vec<f64>>> = std::thread::scope(|t| {
        let h: Vec<_> = KERNELS.iter().take(if s.order == 1 { 4 } else { 10 }).map(|k| t.spawn(move || matrix(k, nf, x))).collect();
        h.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let n = x.len();
    let mul = |k: &Vec<Vec<f64>>, v: &[f64]| -> Vec<f64> { (0..n).map(|i| (i..n.max(4)).map(|j| k[i][j] * v[j]).sum::<f64>() + (i.saturating_sub(3)..i).map(|j| k[i][j] * v[j]).sum::<f64>()).collect() };
    let rate = |f: &Vec<Vec<f64>>, a: f64, e: f64| -> Vec<Vec<f64>> {
        let (g, ph) = (&f[2 * s.nf], &f[2 * s.nf + 1]);
        let two = s.order > 1;
        let sum: Vec<f64> = (0..n).map(|i| (0..2 * s.nf).map(|q| f[q][i]).sum()).collect();
        let charged: Vec<f64> = (0..n).map(|i| (0..s.nf).map(|q| s.e2[q] * (f[q][i] + f[q + s.nf][i])).sum()).collect();
        let (qg, qp) = (mul(&m[1], g), mul(&m[1], ph));
        let (sea, qg1) = if two { (mul(&m[6], &sum), mul(&m[7], g)) } else { (vec![0.0; n], vec![0.0; n]) };
        let mut o = vec![vec![0.0; n]; 2 * s.nf + 2];
        for q in 0..s.nf {
            let plus: Vec<f64> = (0..n).map(|i| f[q][i] + f[q + s.nf][i]).collect();
            let minus: Vec<f64> = (0..n).map(|i| f[q][i] - f[q + s.nf][i]).collect();
            let (p0, m0) = (mul(&m[0], &plus), mul(&m[0], &minus));
            let (p1, m1) = if two { (mul(&m[4], &plus), mul(&m[5], &minus)) } else { (vec![0.0; n], vec![0.0; n]) };
            for i in 0..n {
                let c = a + e * s.e2[q] / CF;
                let source = a * qg[i] + a * a * (qg1[i] + sea[i]) + e * s.e2[q] * s.colour / TR * qp[i];
                let (dp, dm) = (c * p0[i] + a * a * p1[i], c * m0[i] + a * a * m1[i]);
                o[q][i] = (dp + dm) / 2.0 + source;
                o[q + s.nf][i] = (dp - dm) / 2.0 + source;
            }
        }
        let (gq, gg, pq) = (mul(&m[2], &sum), mul(&m[3], g), mul(&m[2], &charged));
        let (gq1, gg1) = if two { (mul(&m[8], &sum), mul(&m[9], g)) } else { (vec![0.0; n], vec![0.0; n]) };
        let all: f64 = s.e2.iter().sum::<f64>() * s.colour + s.leptons;
        for i in 0..n {
            o[2 * s.nf][i] = a * (gq[i] + gg[i]) + a * a * (gq1[i] + gg1[i]);
            o[2 * s.nf + 1][i] = e * (pq[i] / CF - 2.0 / 3.0 * all * ph[i]);
        }
        o
    };
    let add = |f: &Vec<Vec<f64>>, d: &Vec<Vec<f64>>, h: f64| -> Vec<Vec<f64>> { f.iter().zip(d).map(|(f, d)| f.iter().zip(d).map(|(f, d)| f + h * d).collect()).collect() };
    for (h, c) in steps {
        let k1 = rate(f, c[0].0, c[0].1);
        let k2 = rate(&add(f, &k1, h / 2.0), c[1].0, c[1].1);
        let k3 = rate(&add(f, &k2, h / 2.0), c[1].0, c[1].1);
        let k4 = rate(&add(f, &k3, *h), c[2].0, c[2].1);
        for q in 0..f.len() {
            for i in 0..n {
                f[q][i] += h / 6.0 * (k1[q][i] + 2.0 * k2[q][i] + 2.0 * k3[q][i] + k4[q][i]);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dilogarithm() {
        assert!((li2(-1.0) + PI * PI / 12.0).abs() < 1.0e-14 && (li2(0.5) - (PI * PI / 12.0 - 0.5 * 2f64.ln().powi(2))).abs() < 1.0e-14);
        assert!((li2(-3.0) + 1.939_375_420_766_708_9).abs() < 1.0e-12 && s2(1.0).abs() < 1.0e-14);
    }

    /// quark number and momentum are conserved in both orders
    #[test]
    fn sum_rules() {
        for nf in [3.0, 4.0, 5.0] {
            let m = |i: usize, n: f64| moment(&KERNELS[i], nf, n);
            let v = [m(0, 1.0), m(5, 1.0), m(0, 2.0) + m(2, 2.0), 2.0 * nf * m(1, 2.0) + m(3, 2.0), m(4, 2.0) + 2.0 * nf * m(6, 2.0) + m(8, 2.0), 2.0 * nf * m(7, 2.0) + m(9, 2.0)];
            assert!(v.iter().all(|v| v.abs() < 1.0e-8), "{nf} {v:?}");
        }
    }

    /// the matrix of a kernel applied to a power; twice the nodes, at least eight times the accuracy
    #[test]
    fn convolution() {
        for (n, limit) in [(120, 5.0e-4), (239, 5.0e-5)] {
        let x: Vec<f64> = (0..n).map(|i| { let u = -11.5 + 17.0 * i as f64 / (n - 1) as f64; u.exp() / (1.0 + u.exp()) }).collect();
        let f = |x: f64| x.sqrt() * (1.0 - x).powi(6);
        let v: Vec<f64> = x.iter().map(|x| f(*x)).collect();
        for k in [0, 3, 4, 9] {
            let m = matrix(&KERNELS[k], 4.0, &x);
            for i in [n / 4, 3 * n / 5, 3 * n / 4] {
                let got: f64 = m[i].iter().zip(&v).map(|(a, b)| a * b).sum();
                // with the plus distribution written out, geometric pieces towards z = 1
                let kr = &KERNELS[k];
                let mut s = f(x[i]) * ((kr.d)(4.0) + (kr.a)(1.0, 4.0) * (1.0 - x[i]).ln());
                let mut piece = |z0: f64, z1: f64| gauss(z0, z1, |z, g| s += g * ((kr.r)(z, 4.0) * f(x[i] / z) + (kr.a)(1.0, 4.0) * (f(x[i] / z) - f(x[i])) / (1.0 - z)));
                let q = (x[i] + 1.0) / 2.0;
                (0..40).for_each(|j| piece(x[i] * (q / x[i]).powf(j as f64 / 40.0), x[i] * (q / x[i]).powf((j + 1) as f64 / 40.0)));
                (0..30).for_each(|j| piece(1.0 - (1.0 - q) * 0.5f64.powi(j), 1.0 - (1.0 - q) * 0.5f64.powi(j + 1)));
                assert!((got - s).abs() < limit * (s.abs() + f(x[i])), "{n} {k} {i} {got} {s}");
            }
        }
        }
    }
}
