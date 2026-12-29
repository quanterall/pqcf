//! Photons along the lepton in the number of events above a transverse mass: the loops of pq_w_shift.erl. The numbers stand at equal steps h of log m.

/// events above the transverse masses a exp(i h), i = 0 .. steps: the share (3 c + c^3) / 4, c = sqrt(1 - m^2 / s), for a pair with s = M^2, over the
/// resonance with the mass w and the width g up to s = b^2 and a luminosity that falls like M^-power
pub fn lowest(w: f64, g: f64, power: f64, a: f64, b: f64, steps: usize) -> Vec<f64> {
    const K: usize = 1500;
    let (lo, hi) = (((a * a - w * w) / (w * g)).atan(), ((b * b - w * w) / (w * g)).atan());
    let ps: Vec<(f64, f64)> = (0..K).map(|j| w * w + w * g * (lo + (j as f64 + 0.5) * (hi - lo) / K as f64).tan()).map(|s| (s, s.powf(0.5 * (1.0 - power)))).collect();
    let h = (b / a).ln() / steps as f64;
    (0..=steps)
        .map(|i| {
            let m2 = (a * (h * i as f64).exp()).powi(2);
            ps.iter().filter(|p| p.0 > m2).map(|&(s, v)| (1.0 - m2 / s, v)).map(|(c2, v)| v * c2.sqrt() * (3.0 + c2) / 4.0).sum::<f64>() / K as f64
        })
        .collect()
}

/// weights of n(j h) - n(0), j = 1 .. len, for linear pieces of n in the integral of (1 + x^2) / (1 - x) over x = exp(-2 u)
pub fn weights(h: f64, len: usize) -> Vec<f64> {
    const G: [(f64, f64); 3] = [(0.238_619_186_083_196_9, 0.467_913_934_572_691), (0.661_209_386_466_264_5, 0.360_761_573_048_138_6), (0.932_469_514_203_152, 0.171_324_492_379_170_36)];
    let mut w = vec![0.0; len + 1];
    for j in 0..len {
        for (t, g) in G.iter().flat_map(|&(t, g)| [(-t, g), (t, g)]) {
            let y = 0.5 * (1.0 + t);
            let u = h * (j as f64 + y);
            let x = (-2.0 * u).exp();
            let v = 0.5 * g * h * 2.0 * x * (1.0 + x * x) / -(-2.0 * u).exp_m1();
            w[j] += v * (1.0 - y);
            w[j + 1] += v * y;
        }
    }
    w.remove(0);
    w
}

/// sum over j up to orders of (l K)^j / j! on n; beyond the grid there are no events
pub fn photons(n: &[f64], h: f64, l: f64, orders: usize) -> Vec<f64> {
    let w = weights(h, n.len());
    let total: f64 = w.iter().sum();
    let (mut term, mut sum) = (n.to_vec(), n.to_vec());
    for k in 1..=orders {
        term = (0..n.len()).map(|i| l / k as f64 * (term[i + 1..].iter().zip(&w).map(|(a, b)| a * b).sum::<f64>() - total * term[i])).collect();
        sum.iter_mut().zip(&term).for_each(|(s, t)| *s += t);
    }
    sum
}

/// a Gauss function of log m with the width s in steps; the ends keep their values
pub fn smear(n: &[f64], s: f64) -> Vec<f64> {
    if s < 0.5 {
        return n.to_vec();
    }
    let k = (5.0 * s).ceil() as i64;
    let g: Vec<f64> = (-k..=k).map(|j| (-((j * j) as f64) / 2.0 / s / s).exp()).collect();
    let (total, last) = (g.iter().sum::<f64>(), n.len() as i64 - 1);
    (0..=last).map(|i| g.iter().zip(-k..).map(|(a, j)| a * n[(i + j).clamp(0, last) as usize]).sum::<f64>() / total).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// n = exp(-a u) is multiplied by int (1 + x^2) / (1 - x) (x^(a / 2) - 1): this is -4 / 3 for a = 2 and -25 / 12 for a = 4
    #[test]
    fn powers() {
        let (h, len) = (0.002, 8000);
        for (a, want) in [(2.0, -4.0 / 3.0), (4.0, -25.0 / 12.0)] {
            let n: Vec<f64> = (0..len).map(|i| (-a * h * i as f64).exp()).collect();
            let one = photons(&n, h, 0.01, 1);
            assert!(((one[0] - n[0]) / 0.01 - want).abs() < 2e-4, "{} {want}", (one[0] - n[0]) / 0.01);
            let all = photons(&n, h, 0.01, 6);
            assert!((all[0] - (0.01 * want).exp()).abs() < 3e-6);
        }
    }

    /// a narrow resonance: the share of events above m is that of the mass w
    #[test]
    fn narrow() {
        let n = lowest(80.0, 1e-4, 3.0, 40.0, 160.0, 100);
        let c = (1.0f64 - 2.0f64.powf(-1.0)).sqrt();
        assert!((n[25] / n[0] - c * (3.0 + c * c) / (0.75f64.sqrt() * 3.75)).abs() < 1e-3);
        assert!(n.windows(2).all(|x| x[1] <= x[0]) && n[100] < 1e-6 * n[0]);
    }

    #[test]
    fn resolution() {
        let n: Vec<f64> = (0..2000).map(|i| (-0.001 * i as f64).exp()).collect();
        let s = smear(&n, 20.0);
        assert!((s[1000] / n[1000] - (0.5f64 * 0.02 * 0.02).exp()).abs() < 1e-7);
        assert_eq!(smear(&n, 0.1), n);
    }
}
