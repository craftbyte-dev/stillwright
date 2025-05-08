//! The few numerical methods the calculations lean on.

use crate::error::{Error, Result};

/// Find a root of `f` between `a` and `b`, which must bracket a sign change, by Brent's method.
///
/// `tol` is an absolute tolerance on the root. Returns an error when the ends do not bracket
/// a root or the iteration limit is reached.
pub fn brent(
    what: &'static str,
    mut f: impl FnMut(f64) -> f64,
    a: f64,
    b: f64,
    tol: f64,
) -> Result<f64> {
    let (mut a, mut b) = (a, b);
    let (mut fa, mut fb) = (f(a), f(b));
    if fa == 0.0 {
        return Ok(a);
    }
    if fb == 0.0 {
        return Ok(b);
    }
    if !(fa.is_finite() && fb.is_finite()) || fa.signum() == fb.signum() {
        return Err(Error::range(format!(
            "{what}: no root between {a:.6} and {b:.6}"
        )));
    }
    let (mut c, mut fc) = (a, fa);
    let mut d = b - a;
    let mut e = d;
    const LIMIT: usize = 200;
    for _ in 0..LIMIT {
        if fb.signum() == fc.signum() {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol1 = 2.0 * f64::EPSILON * b.abs() + 0.5 * tol;
        let m = 0.5 * (c - b);
        if m.abs() <= tol1 || fb == 0.0 {
            return Ok(b);
        }
        if e.abs() >= tol1 && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q);
            if a == c {
                p = 2.0 * m * s;
                q = 1.0 - s;
            } else {
                let qa = fa / fc;
                let r = fb / fc;
                p = s * (2.0 * m * qa * (qa - r) - (b - a) * (r - 1.0));
                q = (qa - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if p > 0.0 {
                q = -q;
            } else {
                p = -p;
            }
            if 2.0 * p < (3.0 * m * q - (tol1 * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = m;
                e = d;
            }
        } else {
            d = m;
            e = d;
        }
        a = b;
        fa = fb;
        b += if d.abs() > tol1 { d } else { tol1.copysign(m) };
        fb = f(b);
        if !fb.is_finite() {
            return Err(Error::range(format!(
                "{what}: the function failed at {b:.6}"
            )));
        }
    }
    Err(Error::NoConvergence {
        what,
        iterations: LIMIT,
    })
}

/// Widen `[a, b]` outward until `f` changes sign, at most `steps` times, doubling each time.
pub fn bracket(
    mut f: impl FnMut(f64) -> f64,
    mut a: f64,
    mut b: f64,
    steps: usize,
) -> Option<(f64, f64)> {
    let (mut fa, mut fb) = (f(a), f(b));
    for _ in 0..steps {
        if fa.is_finite() && fb.is_finite() && fa.signum() != fb.signum() {
            return Some((a, b));
        }
        let w = b - a;
        if fa.abs() < fb.abs() || !fb.is_finite() {
            a -= w;
            fa = f(a);
        } else {
            b += w;
            fb = f(b);
        }
    }
    None
}

/// Scale non negative amounts so they sum to one.
pub fn normalise(v: &[f64]) -> Result<Vec<f64>> {
    if v.iter().any(|x| !x.is_finite() || *x < 0.0) {
        return Err(Error::range(
            "a composition has a negative or missing amount",
        ));
    }
    let sum: f64 = v.iter().sum();
    if sum <= 0.0 {
        return Err(Error::range("a composition sums to nothing"));
    }
    Ok(v.iter().map(|x| x / sum).collect())
}

/// Solve a tridiagonal system a[j] x[j-1] + b[j] x[j] + c[j] x[j+1] = d[j] by the Thomas
/// algorithm. `a[0]` and the last `c` are ignored. Returns `None` on a zero pivot.
pub fn thomas(a: &[f64], b: &[f64], c: &[f64], d: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    if n == 0 || a.len() != n || c.len() != n || d.len() != n {
        return None;
    }
    let mut cp = vec![0.0; n];
    let mut dp = vec![0.0; n];
    let mut pivot = b[0];
    if pivot == 0.0 {
        return None;
    }
    cp[0] = c[0] / pivot;
    dp[0] = d[0] / pivot;
    for j in 1..n {
        pivot = b[j] - a[j] * cp[j - 1];
        if pivot == 0.0 || !pivot.is_finite() {
            return None;
        }
        cp[j] = if j + 1 < n { c[j] / pivot } else { 0.0 };
        dp[j] = (d[j] - a[j] * dp[j - 1]) / pivot;
    }
    let mut x = vec![0.0; n];
    x[n - 1] = dp[n - 1];
    for j in (0..n - 1).rev() {
        x[j] = dp[j] - cp[j] * x[j + 1];
    }
    Some(x)
}
