//! McCabe Thiele stage stepping for a binary column with constant molal overflow.
//!
//! Fractions are of the lighter (first) component. The column has a total condenser and a
//! partial reboiler, which counts as an equilibrium stage. Stages are stepped from the top,
//! switching to the stripping line at the first stage whose liquid is below the point where
//! the operating lines cross, which is the optimum feed stage.

use crate::error::{Error, Result};
use crate::numeric::brent;
use crate::vle::Mixture;

/// The equilibrium curve of a binary at one pressure, with a Murphree vapour efficiency.
pub struct Curve<'a> {
    pub mix: &'a Mixture,
    /// kPa
    pub p: f64,
}

impl Curve<'_> {
    /// The vapour in equilibrium with liquid `x`.
    pub fn y(&self, x: f64) -> Result<f64> {
        let x = x.clamp(0.0, 1.0);
        Ok(self.mix.bubble_t(&[x, 1.0 - x], self.p)?.y[0])
    }

    /// The liquid in equilibrium with vapour `y`.
    pub fn x(&self, y: f64) -> Result<f64> {
        let y = y.clamp(0.0, 1.0);
        Ok(self.mix.dew_t(&[y, 1.0 - y], self.p)?.x[0])
    }
}

/// What a binary column has to do.
#[derive(Debug, Clone, PartialEq)]
pub struct Spec {
    /// Feed, kmol/h.
    pub feed: f64,
    /// Feed fraction of the light component.
    pub zf: f64,
    /// Thermal condition of the feed.
    pub q: f64,
    /// Distillate fraction of the light component.
    pub xd: f64,
    /// Bottoms fraction of the light component.
    pub xb: f64,
    /// External reflux ratio L/D.
    pub reflux: f64,
    /// Murphree vapour efficiency, 1 for ideal stages.
    pub murphree: f64,
}

impl Spec {
    /// Check the fractions are in order and the numbers are usable.
    pub fn validate(&self) -> Result<()> {
        if !(0.0 < self.xb && self.xb < self.zf && self.zf < self.xd && self.xd < 1.0) {
            return Err(Error::spec(format!(
                "the fractions must run bottoms < feed < distillate inside 0 to 1, got {} < {} < {}",
                self.xb, self.zf, self.xd
            )));
        }
        if self.feed <= 0.0 || !self.feed.is_finite() {
            return Err(Error::spec("the feed must be a positive flow"));
        }
        if self.reflux <= 0.0 || !self.reflux.is_finite() {
            return Err(Error::spec("the reflux ratio must be positive"));
        }
        if !(self.murphree > 0.0 && self.murphree <= 1.0) {
            return Err(Error::spec(
                "a Murphree efficiency lies above 0 and at most 1",
            ));
        }
        if !self.q.is_finite() {
            return Err(Error::spec("the q value must be a number"));
        }
        Ok(())
    }
}

/// Flows and stages of one design.
#[derive(Debug, Clone, PartialEq)]
pub struct Design {
    /// Distillate and bottoms, kmol/h.
    pub d: f64,
    pub b: f64,
    pub reflux: f64,
    /// Boilup ratio V'/B.
    pub boilup: f64,
    /// Liquid and vapour above the feed, kmol/h.
    pub l: f64,
    pub v: f64,
    /// Liquid and vapour below the feed, kmol/h.
    pub l_strip: f64,
    pub v_strip: f64,
    /// Where the operating lines cross the q line.
    pub cross: (f64, f64),
    /// Liquid and vapour leaving each stage, top first; the last is the reboiler.
    pub steps: Vec<(f64, f64)>,
    /// Equilibrium stages including the reboiler, with the last one fractional.
    pub stages: f64,
    /// The feed stage counted from the top.
    pub feed_stage: usize,
}

impl Design {
    /// The rectifying line at liquid fraction `x`.
    pub fn rectifying(&self, x: f64, xd: f64) -> f64 {
        self.l / self.v * x + self.d * xd / self.v
    }

    /// The stripping line at liquid fraction `x`.
    pub fn stripping(&self, x: f64, xb: f64) -> f64 {
        self.l_strip / self.v_strip * x - self.b * xb / self.v_strip
    }
}

/// Where the q line through (zf, zf) meets the rectifying line of slope L/V through (xd, xd).
pub fn crossing(zf: f64, q: f64, xd: f64, reflux: f64) -> (f64, f64) {
    let s = reflux / (reflux + 1.0);
    let c = xd / (reflux + 1.0);
    if (q - 1.0).abs() < 1e-12 {
        return (zf, s * zf + c);
    }
    // q line: y = q/(q-1) x - zf/(q-1)
    let m = q / (q - 1.0);
    let k = -zf / (q - 1.0);
    let x = (c - k) / (m - s);
    (x, s * x + c)
}

/// The most stages stepping will try before calling the design pinched.
pub const STAGE_LIMIT: usize = 400;

/// Flows for a spec, before any stages are stepped.
pub fn flows(spec: &Spec) -> Design {
    let d = spec.feed * (spec.zf - spec.xb) / (spec.xd - spec.xb);
    let b = spec.feed - d;
    let l = spec.reflux * d;
    let v = l + d;
    let l_strip = l + spec.q * spec.feed;
    let v_strip = v - (1.0 - spec.q) * spec.feed;
    Design {
        d,
        b,
        reflux: spec.reflux,
        boilup: v_strip / b,
        l,
        v,
        l_strip,
        v_strip,
        cross: crossing(spec.zf, spec.q, spec.xd, spec.reflux),
        steps: Vec::new(),
        stages: 0.0,
        feed_stage: 0,
    }
}

/// Step off the stages of a design.
pub fn design(curve: &Curve, spec: &Spec) -> Result<Design> {
    spec.validate()?;
    let mut out = flows(spec);
    if out.v_strip <= 0.0 {
        return Err(Error::spec(
            "the feed is so superheated that no vapour is left to boil up below it",
        ));
    }
    if out.cross.1 > curve.y(out.cross.0)? {
        return Err(Error::spec(format!(
            "a reflux ratio of {} is below the minimum: the operating lines cross above the equilibrium curve",
            spec.reflux
        )));
    }
    let e = spec.murphree;
    let mut y = spec.xd;
    let mut stripping = false;
    let mut last_x = spec.xd;
    for n in 1..=STAGE_LIMIT {
        let op = |x: f64| {
            if stripping {
                out.stripping(x, spec.xb)
            } else {
                out.rectifying(x, spec.xd)
            }
        };
        // the stage's liquid: where the pseudo equilibrium curve reaches the vapour y
        let x = if e >= 1.0 {
            curve.x(y)?
        } else {
            let pseudo = |x: f64| {
                let yo = op(x);
                yo + e * (curve.y(x).unwrap_or(f64::NAN) - yo) - y
            };
            brent("Murphree step", pseudo, 0.0, last_x, 1e-12)?
        };
        out.steps.push((x, y));
        if x <= spec.xb {
            out.stages = (n - 1) as f64 + (last_x - spec.xb) / (last_x - x);
            if out.feed_stage == 0 {
                out.feed_stage = n;
            }
            return Ok(out);
        }
        if !stripping && x < out.cross.0 {
            stripping = true;
            out.feed_stage = n;
        }
        y = if stripping {
            out.stripping(x, spec.xb)
        } else {
            out.rectifying(x, spec.xd)
        };
        if y <= x + 1e-12 && n > 1 {
            break;
        }
        last_x = x;
    }
    Err(Error::spec(format!(
        "no design within {STAGE_LIMIT} stages: the operating lines pinch the equilibrium curve"
    )))
}
