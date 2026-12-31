//! The programs of pq_ad: a list of operations on real matrices, each on the results of earlier ones.
//! A value is freed after its last use.

/// (code, a, b, f, rows, cols): the numbering of pq_ad:code/1; `b` is the second argument or the column offset.
pub type Op = (u8, usize, usize, f64, usize, usize);

#[derive(Debug, PartialEq)]
pub enum Fail {
    Program,
    Shape,
    NonFinite,
}

pub struct Mat {
    pub rows: usize,
    pub cols: usize,
    pub v: Vec<f64>,
}

fn args(code: u8) -> usize {
    match code {
        0 | 1 => 0,
        2 | 3 | 5 => 2,
        _ => 1,
    }
}

/// every argument earlier than its use, every shape the one the operation gives
fn check(ops: &[Op], inputs: &[Vec<f64>], outs: &[usize]) -> Result<(), Fail> {
    for (k, &(code, a, b, _, r, c)) in ops.iter().enumerate() {
        let n = args(code);
        if code > 18 || (n > 0 && a >= k) || (n > 1 && b >= k) || r == 0 || c == 0 {
            return Err(Fail::Program);
        }
        let size = r.checked_mul(c).filter(|&s| s <= isize::MAX as usize / 8).ok_or(Fail::Shape)?;
        let sh = |i: usize| (ops[i].4, ops[i].5);
        let ok = match code {
            0 => inputs.get(a).ok_or(Fail::Program)?.len() == size,
            1 => true,
            2 | 3 => sh(a) == (r, c) && sh(b) == (r, c),
            5 => sh(a).0 == r && sh(b).1 == c && sh(a).1 == sh(b).0,
            6 => sh(a) == (c, r),
            15 => r == 1 && sh(a).1 == c,
            16 => sh(a) == (1, c),
            17 => sh(a).0 == r && b.checked_add(c).is_some_and(|e| e <= sh(a).1),
            18 => sh(a).0 == r && b.checked_add(sh(a).1).is_some_and(|e| e <= c),
            _ => sh(a) == (r, c),
        };
        if !ok {
            return Err(Fail::Shape);
        }
    }
    if outs.iter().any(|&o| o >= ops.len()) {
        return Err(Fail::Program);
    }
    Ok(())
}

fn sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

pub fn run(ops: &[Op], mut inputs: Vec<Vec<f64>>, outs: &[usize]) -> Result<Vec<Mat>, Fail> {
    check(ops, &inputs, outs)?;
    let mut last = vec![0usize; ops.len()];
    for (k, op) in ops.iter().enumerate() {
        let n = args(op.0);
        if n > 0 {
            last[op.1] = k;
        }
        if n > 1 {
            last[op.2] = k;
        }
    }
    for &o in outs {
        last[o] = usize::MAX;
    }
    let mut vals: Vec<Vec<f64>> = Vec::with_capacity(ops.len());
    for (k, &(code, a, b, f, r, c)) in ops.iter().enumerate() {
        let map = |g: fn(f64) -> f64| vals[a].iter().map(|&x| g(x)).collect::<Vec<f64>>();
        let v = match code {
            // each input has one node (pq_ad gives a name one node), but a program may repeat it
            0 if ops[k + 1..].iter().any(|o| o.0 == 0 && o.1 == a) => inputs[a].clone(),
            0 => std::mem::take(&mut inputs[a]),
            1 => vec![f; r * c],
            2 => vals[a].iter().zip(&vals[b]).map(|(x, y)| x + y).collect(),
            3 => vals[a].iter().zip(&vals[b]).map(|(x, y)| x * y).collect(),
            4 => vals[a].iter().map(|x| f * x).collect(),
            5 => {
                let n = ops[a].5;
                let (x, y) = (&vals[a], &vals[b]);
                let mut z = vec![0.0; r * c];
                for (zr, xr) in z.chunks_exact_mut(c).zip(x.chunks_exact(n)) {
                    for (&s, yr) in xr.iter().zip(y.chunks_exact(c)) {
                        for (t, &u) in zr.iter_mut().zip(yr) {
                            *t += s * u;
                        }
                    }
                }
                z
            }
            6 => {
                let x = &vals[a];
                (0..r).flat_map(|i| (0..c).map(move |j| x[j * r + i])).collect()
            }
            7 => map(f64::tanh),
            8 => map(f64::exp),
            9 => map(f64::ln),
            10 => map(f64::sin),
            11 => map(f64::cos),
            12 => map(sigmoid),
            13 => map(|x| x.max(0.0) + (-x.abs()).exp().ln_1p()),
            14 => map(f64::recip),
            15 => {
                let mut z = vec![0.0; c];
                for row in vals[a].chunks_exact(c) {
                    for (t, &u) in z.iter_mut().zip(row) {
                        *t += u;
                    }
                }
                z
            }
            16 => vals[a].repeat(r),
            17 => vals[a].chunks_exact(ops[a].5).flat_map(|row| row[b..b + c].iter().copied()).collect(),
            _ => {
                let n = ops[a].5;
                let mut z = vec![0.0; r * c];
                for (zr, xr) in z.chunks_exact_mut(c).zip(vals[a].chunks_exact(n)) {
                    zr[b..b + n].copy_from_slice(xr);
                }
                z
            }
        };
        vals.push(v);
        let n = args(code);
        if n > 0 && last[a] == k {
            vals[a] = Vec::new();
        }
        if n > 1 && last[b] == k {
            vals[b] = Vec::new();
        }
    }
    outs.iter()
        .map(|&o| {
            let v = vals[o].clone();
            if v.iter().all(|x| x.is_finite()) {
                Ok(Mat { rows: ops[o].4, cols: ops[o].5, v })
            } else {
                Err(Fail::NonFinite)
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn product_and_slices() {
        // [1 2; 3 4] * [1; 1] = [3; 7], and column 1 padded into three
        let ops = [(0, 0, 0, 0.0, 2, 2), (1, 0, 0, 1.0, 2, 1), (5, 0, 1, 0.0, 2, 1), (17, 0, 1, 0.0, 2, 1), (18, 3, 1, 0.0, 2, 3)];
        let r = run(&ops, vec![vec![1.0, 2.0, 3.0, 4.0]], &[2, 4]).unwrap();
        assert_eq!(r[0].v, [3.0, 7.0]);
        assert_eq!(r[1].v, [0.0, 2.0, 0.0, 0.0, 4.0, 0.0]);
    }

    #[test]
    fn bad_programs() {
        assert_eq!(run(&[(7, 0, 0, 0.0, 1, 1)], vec![], &[0]).err(), Some(Fail::Program));
        assert_eq!(run(&[(1, 0, 0, 1.0, 1, 2), (6, 0, 0, 0.0, 1, 2)], vec![], &[1]).err(), Some(Fail::Shape));
        assert_eq!(run(&[(1, 0, 0, 0.0, 1, 1), (14, 0, 0, 0.0, 1, 1)], vec![], &[1]).err(), Some(Fail::NonFinite));
    }
}
