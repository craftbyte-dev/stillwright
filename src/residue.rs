//! Residue curves of a ternary mixture: the path the liquid in a simple still takes as it
//! boils away, dx/dxi = x - y(x). Every curve runs from a lightest point (an unstable node,
//! a pure component or a minimum boiling azeotrope) to a heaviest one (a stable node), and
//! the map of them shows which products a column can and cannot reach.

use crate::error::{Error, Result};
use crate::numeric::normalise;
use crate::vle::Mixture;

/// One end of a residue curve.
#[derive(Debug, Clone, PartialEq)]
pub struct Node {
    pub x: Vec<f64>,
    /// Boiling temperature, K.
    pub t: f64,
}

/// One residue curve, from its light end to its heavy end.
#[derive(Debug, Clone, PartialEq)]
pub struct ResidueCurve {
    pub points: Vec<Vec<f64>>,
    pub light: Node,
    pub heavy: Node,
}

/// The rate of change x - y at liquid `x`, with the bubble temperature.
fn field(mix: &Mixture, x: &[f64], p: f64) -> Result<(Vec<f64>, f64)> {
    let e = mix.bubble_t(x, p)?;
    Ok((x.iter().zip(&e.y).map(|(a, b)| a - b).collect(), e.t))
}

fn tidy(x: &[f64]) -> Vec<f64> {
    let kept: Vec<f64> = x.iter().map(|v| v.max(0.0)).collect();
    normalise(&kept).unwrap_or_else(|_| x.to_vec())
}

const MAX_STEPS: usize = 4000;
const STEP: f64 = 0.01;
const AT_NODE: f64 = 1e-5;

/// Follow the residue curve from `start`, toward the heavy end when `heavier` and toward the
/// light end otherwise, by fourth order Runge Kutta with steps of about 0.01 in composition.
pub fn trace(mix: &Mixture, p: f64, start: &[f64], heavier: bool) -> Result<(Vec<Vec<f64>>, Node)> {
    let sign = if heavier { 1.0 } else { -1.0 };
    let mut x = tidy(start);
    let mut path = vec![x.clone()];
    let f = |x: &[f64]| -> Result<Vec<f64>> {
        Ok(field(mix, x, p)?.0.iter().map(|v| sign * v).collect())
    };
    for _ in 0..MAX_STEPS {
        let k1 = f(&x)?;
        let size = k1.iter().map(|v| v.abs()).fold(0.0, f64::max);
        if size < AT_NODE {
            break;
        }
        let h = (STEP / size).min(200.0);
        let at = |k: &[f64], s: f64| -> Vec<f64> {
            tidy(&x.iter().zip(k).map(|(a, b)| a + s * b).collect::<Vec<_>>())
        };
        let k2 = f(&at(&k1, h / 2.0))?;
        let k3 = f(&at(&k2, h / 2.0))?;
        let k4 = f(&at(&k3, h))?;
        let next: Vec<f64> = (0..x.len())
            .map(|i| x[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]))
            .collect();
        x = tidy(&next);
        path.push(x.clone());
    }
    let x = polish(mix, p, &x)?;
    let t = mix.bubble_t(&x, p)?.t;
    path.push(x.clone());
    Ok((path, Node { x, t }))
}

/// Settle a point where a trace stopped onto the node it was heading for. Near a flat
/// azeotrope x - y fades long before the curve arrives, so the trace alone stops short: on an
/// edge the node is that binary's azeotrope, inside the triangle it is where x = y.
fn polish(mix: &Mixture, p: f64, x: &[f64]) -> Result<Vec<f64>> {
    const EDGE: f64 = 1e-6;
    let present: Vec<usize> = (0..x.len()).filter(|&i| x[i] > EDGE).collect();
    match present.as_slice() {
        [_] => Ok(x.to_vec()),
        [a, b] => {
            let pair = mix.reordered(&[*a, *b]);
            let near = crate::azeotrope::find(&pair, p)?
                .into_iter()
                .map(|z| z.x)
                .min_by(|u, v| (u - x[*a]).abs().total_cmp(&(v - x[*a]).abs()));
            Ok(match near {
                Some(za) if (za - x[*a]).abs() < 0.2 => {
                    let mut out = vec![0.0; x.len()];
                    out[*a] = za;
                    out[*b] = 1.0 - za;
                    out
                }
                _ => x.to_vec(),
            })
        }
        _ => Ok(newton_node(mix, p, x).unwrap_or_else(|| x.to_vec())),
    }
}

/// Newton's method on x - y = 0 in the first two fractions, with a numerical Jacobian.
fn newton_node(mix: &Mixture, p: f64, start: &[f64]) -> Option<Vec<f64>> {
    let g = |a: f64, b: f64| -> Option<(f64, f64)> {
        let x = [a, b, 1.0 - a - b];
        if x.iter().any(|v| *v < 0.0) {
            return None;
        }
        let (f, _) = field(mix, &x, p).ok()?;
        Some((f[0], f[1]))
    };
    let (mut a, mut b) = (start[0], start[1]);
    for _ in 0..50 {
        let (f0, f1) = g(a, b)?;
        if f0.abs().max(f1.abs()) < 1e-12 {
            return Some(vec![a, b, 1.0 - a - b]);
        }
        let h = 1e-7;
        let (fa0, fa1) = g(a + h, b)?;
        let (fb0, fb1) = g(a, b + h)?;
        let (j00, j01, j10, j11) = (
            (fa0 - f0) / h,
            (fb0 - f0) / h,
            (fa1 - f1) / h,
            (fb1 - f1) / h,
        );
        let det = j00 * j11 - j01 * j10;
        if det.abs() < 1e-14 {
            return None;
        }
        a -= (f0 * j11 - f1 * j01) / det;
        b -= (f1 * j00 - f0 * j10) / det;
    }
    None
}

/// The whole residue curve through `start`.
pub fn curve(mix: &Mixture, p: f64, start: &[f64]) -> Result<ResidueCurve> {
    if mix.len() != 3 {
        return Err(Error::spec(
            "residue curve maps are drawn for three components",
        ));
    }
    let (mut up, light) = trace(mix, p, start, false)?;
    let (down, heavy) = trace(mix, p, start, true)?;
    up.reverse();
    up.extend(down.into_iter().skip(1));
    Ok(ResidueCurve {
        points: up,
        light,
        heavy,
    })
}

/// Distinct nodes with the number of curves that reach each.
pub type Tally = Vec<(Node, usize)>;

/// Curves through a triangular grid of interior seeds, `k` divisions to a side.
pub fn map(mix: &Mixture, p: f64, k: usize) -> Result<Vec<ResidueCurve>> {
    let k = k.max(3);
    let mut out = Vec::new();
    for i in 1..k {
        for j in 1..k - i {
            let a = i as f64 / k as f64;
            let b = j as f64 / k as f64;
            out.push(curve(mix, p, &[a, b, 1.0 - a - b])?);
        }
    }
    Ok(out)
}

/// The distinct nodes the curves of a map end at, lightest first, with how many curves reach
/// each: the light ends and the heavy ends kept apart.
pub fn nodes(curves: &[ResidueCurve]) -> (Tally, Tally) {
    let gather = |pick: &dyn Fn(&ResidueCurve) -> &Node| {
        let mut found: Vec<(Node, usize)> = Vec::new();
        for c in curves {
            let n = pick(c);
            match found
                .iter_mut()
                .find(|(m, _)| m.x.iter().zip(&n.x).all(|(a, b)| (a - b).abs() < 2e-3))
            {
                Some(entry) => entry.1 += 1,
                None => found.push((n.clone(), 1)),
            }
        }
        found.sort_by(|a, b| a.0.t.total_cmp(&b.0.t));
        found
    };
    (gather(&|c| &c.light), gather(&|c| &c.heavy))
}
