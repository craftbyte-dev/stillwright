//! Batch distillation of a binary charge.
//!
//! Three ways to run a still: simple distillation with no column (Rayleigh's equation); a
//! column of fixed stages at constant reflux, where the distillate gets leaner as the still
//! is stripped; and a column whose reflux is raised as the still is stripped so that the
//! distillate keeps one composition. Fractions are of the lighter (first) component and the
//! still counts as an equilibrium stage.

use crate::error::{Error, Result};
use crate::mccabe::Curve;
use crate::numeric::brent;

/// A point along a batch run.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point {
    /// Liquid left in the still, kmol, and its light fraction.
    pub still: f64,
    pub x_still: f64,
    /// Light fraction of the distillate being drawn at this moment.
    pub x_distillate: f64,
    /// Reflux ratio at this moment; zero for simple distillation.
    pub reflux: f64,
}

/// The outcome of a batch run.
#[derive(Debug, Clone, PartialEq)]
pub struct Run {
    pub points: Vec<Point>,
    /// Distillate collected, kmol, and its average light fraction.
    pub distillate: f64,
    pub x_distillate: f64,
    /// Vapour boiled over the run, kmol.
    pub boiled: f64,
}

impl Run {
    /// The still at the end of the run.
    pub fn last(&self) -> Point {
        *self.points.last().expect("a run has points")
    }
}

fn check(x0: f64, x_end: f64, charge: f64) -> Result<()> {
    if !(0.0 < x_end && x_end < x0 && x0 < 1.0) {
        return Err(Error::spec(format!(
            "the still must be stripped from {x0} down to a smaller fraction above nothing, got {x_end}"
        )));
    }
    if !(charge > 0.0 && charge.is_finite()) {
        return Err(Error::spec("the charge must be a positive amount"));
    }
    Ok(())
}

/// Simpson's rule on `n` (made even) panels.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let n = n.max(2) + n % 2;
    let h = (b - a) / n as f64;
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

const PANELS: usize = 200;
const POINTS: usize = 21;

/// Simple batch distillation from `x0` until the still holds `x_end`, by Rayleigh's equation
/// ln(W0 / W) = integral of dx / (y* - x) from x_end to x0.
pub fn rayleigh(curve: &Curve, charge: f64, x0: f64, x_end: f64) -> Result<Run> {
    check(x0, x_end, charge)?;
    let integrand = |x: f64| {
        let y = curve.y(x).unwrap_or(f64::NAN);
        1.0 / (y - x)
    };
    if !(curve.y(x_end)? > x_end && curve.y(x0)? > x0) {
        return Err(Error::spec(
            "the vapour is not richer than the liquid over this range",
        ));
    }
    let mut points = Vec::with_capacity(POINTS);
    for k in 0..POINTS {
        let x = x0 - (x0 - x_end) * k as f64 / (POINTS - 1) as f64;
        let w = charge * (-simpson(integrand, x, x0, PANELS)).exp();
        points.push(Point {
            still: w,
            x_still: x,
            x_distillate: curve.y(x)?,
            reflux: 0.0,
        });
    }
    finish(points, charge, x0, |_| 0.0)
}

/// The still fraction reached by stepping `stages` equilibrium stages down from a distillate
/// `xd` at reflux ratio `r`, the still being the last stage.
pub fn step_down(curve: &Curve, xd: f64, r: f64, stages: usize) -> Result<f64> {
    let mut y = xd;
    let mut x = xd;
    for _ in 0..stages {
        x = curve.x(y)?;
        y = r / (r + 1.0) * x + xd / (r + 1.0);
    }
    Ok(x)
}

/// Batch rectification at constant reflux `r` with `stages` stages (the still included),
/// until the still holds `x_end`.
pub fn constant_reflux(
    curve: &Curve,
    charge: f64,
    x0: f64,
    x_end: f64,
    stages: usize,
    r: f64,
) -> Result<Run> {
    check(x0, x_end, charge)?;
    if stages == 0 || !(r > 0.0 && r.is_finite()) {
        return Err(Error::spec(
            "a batch column needs at least the still and a positive reflux",
        ));
    }
    let distillate_for = |xw: f64| -> Result<f64> {
        brent(
            "batch distillate",
            |xd| {
                step_down(curve, xd, r, stages)
                    .map(|x| x - xw)
                    .unwrap_or(f64::NAN)
            },
            xw,
            1.0 - 1e-12,
            1e-12,
        )
    };
    let mut points = Vec::with_capacity(POINTS);
    let mut ln_ratio = 0.0;
    let mut last: Option<f64> = None;
    for k in 0..POINTS {
        let xw = x0 - (x0 - x_end) * k as f64 / (POINTS - 1) as f64;
        let xd = distillate_for(xw)?;
        if let Some(px) = last {
            // integrate dx / (xD - x) over the slice with a finer inner rule
            ln_ratio += simpson(
                |x| {
                    let d = distillate_for(x).unwrap_or(f64::NAN);
                    1.0 / (d - x)
                },
                xw,
                px,
                8,
            );
        }
        last = Some(xw);
        points.push(Point {
            still: charge * (-ln_ratio).exp(),
            x_still: xw,
            x_distillate: xd,
            reflux: r,
        });
    }
    finish(points, charge, x0, |_| r)
}

/// Totals for a run from its points: distillate by balance and boilup by integrating
/// (R + 1) dD along the run.
fn finish(points: Vec<Point>, charge: f64, x0: f64, reflux: impl Fn(&Point) -> f64) -> Result<Run> {
    let end = *points.last().expect("points");
    let distillate = charge - end.still;
    let light = charge * x0 - end.still * end.x_still;
    let mut boiled = 0.0;
    for w in points.windows(2) {
        let d = w[0].still - w[1].still;
        boiled += d * (0.5 * (reflux(&w[0]) + reflux(&w[1])) + 1.0);
    }
    Ok(Run {
        points,
        distillate,
        x_distillate: light / distillate,
        boiled,
    })
}

/// The reflux at which `stages` stages make distillate `xd` from still fraction `xw`, or an
/// error when even total reflux cannot.
pub fn reflux_for(curve: &Curve, xd: f64, xw: f64, stages: usize) -> Result<f64> {
    let reach = |ln_r: f64| {
        step_down(curve, xd, ln_r.exp(), stages)
            .map(|x| x - xw)
            .unwrap_or(f64::NAN)
    };
    let hi = 1e5f64.ln();
    if reach(hi) > 0.0 {
        return Err(Error::spec(format!(
            "{stages} stages cannot make {xd} from a still at {xw:.4} even at total reflux"
        )));
    }
    Ok(brent("batch reflux", reach, 1e-4f64.ln(), hi, 1e-12)?.exp())
}

/// Batch rectification holding the distillate at `xd` by raising the reflux, until the still
/// holds `x_end`.
pub fn constant_composition(
    curve: &Curve,
    charge: f64,
    x0: f64,
    x_end: f64,
    stages: usize,
    xd: f64,
) -> Result<Run> {
    check(x0, x_end, charge)?;
    if !(xd > x0 && xd < 1.0) {
        return Err(Error::spec(
            "the distillate must be richer than the charge and below 1",
        ));
    }
    if stages == 0 {
        return Err(Error::spec("a batch column needs at least the still"));
    }
    let mut points = Vec::with_capacity(POINTS);
    for k in 0..POINTS {
        let xw = x0 - (x0 - x_end) * k as f64 / (POINTS - 1) as f64;
        let r = reflux_for(curve, xd, xw, stages)?;
        // the light balance fixes the still: W (xd - xw) = W0 (xd - x0)
        points.push(Point {
            still: charge * (xd - x0) / (xd - xw),
            x_still: xw,
            x_distillate: xd,
            reflux: r,
        });
    }
    finish(points, charge, x0, |p| p.reflux)
}

/// A multicomponent simple distillation at constant relative volatility.
#[derive(Debug, Clone, PartialEq)]
pub struct Multi {
    /// Relative volatility of each component to the heaviest, at the charge's bubble point.
    pub alpha: Vec<f64>,
    /// Component amounts left in the still and collected overhead, kmol.
    pub still: Vec<f64>,
    pub distillate: Vec<f64>,
}

/// Boil off `share` of a charge (component amounts in kmol) in a simple still, by Rayleigh's
/// equation for constant relative volatility: each component's remaining fraction is the
/// heaviest component's remaining fraction raised to its volatility.
pub fn rayleigh_multi(
    mix: &crate::vle::Mixture,
    charge: &[f64],
    share: f64,
    p: f64,
) -> Result<Multi> {
    if !(share > 0.0 && share < 1.0) {
        return Err(Error::spec(
            "boil off a share of the charge between 0 and 1",
        ));
    }
    if charge.len() != mix.len() || charge.iter().any(|c| !(c.is_finite() && *c >= 0.0)) {
        return Err(Error::spec(
            "the charge needs one non negative amount per component",
        ));
    }
    let total: f64 = charge.iter().sum();
    if total <= 0.0 {
        return Err(Error::spec("the charge holds nothing"));
    }
    let z: Vec<f64> = charge.iter().map(|c| c / total).collect();
    let e = mix.bubble_t(&z, p)?;
    let k = mix.k_values(&e.x, e.t, p);
    let k_min = k.iter().cloned().fold(f64::INFINITY, f64::min);
    let alpha: Vec<f64> = k.iter().map(|k| k / k_min).collect();
    let left = total * (1.0 - share);
    let held = |s: f64| -> f64 {
        charge
            .iter()
            .zip(&alpha)
            .map(|(c, a)| c * s.powf(*a))
            .sum::<f64>()
            - left
    };
    let s = brent("multicomponent Rayleigh", held, 1e-300, 1.0, 1e-14)?;
    let still: Vec<f64> = charge
        .iter()
        .zip(&alpha)
        .map(|(c, a)| c * s.powf(*a))
        .collect();
    let distillate = charge.iter().zip(&still).map(|(c, w)| c - w).collect();
    Ok(Multi {
        alpha,
        still,
        distillate,
    })
}
