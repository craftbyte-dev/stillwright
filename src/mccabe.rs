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
    let out = flows(spec);
    if out.v_strip <= 0.0 {
        return Err(Error::spec(
            "the feed is so superheated that no vapour is left to boil up below it",
        ));
    }
    step(curve, spec, out)
}

/// Design a column stripped by live steam instead of a reboiler. The steam carries none of
/// the light component and enters under the bottom stage, so the stripping line runs through
/// (xb, 0) with the bottoms as its liquid and the steam as its vapour; the stages counted are
/// all in the column.
pub fn open_steam(curve: &Curve, spec: &Spec) -> Result<Design> {
    spec.validate()?;
    let d = spec.feed * (spec.zf - spec.q * spec.xb) / (spec.xd + spec.reflux * spec.xb);
    let l = spec.reflux * d;
    let v = l + d;
    let b = l + spec.q * spec.feed;
    let steam = v - (1.0 - spec.q) * spec.feed;
    if steam <= 0.0 || d <= 0.0 {
        return Err(Error::spec(
            "the feed is so superheated that no steam is needed below it: there is no stripping section",
        ));
    }
    let out = Design {
        d,
        b,
        reflux: spec.reflux,
        boilup: steam / b,
        l,
        v,
        l_strip: b,
        v_strip: steam,
        cross: crossing(spec.zf, spec.q, spec.xd, spec.reflux),
        steps: Vec::new(),
        stages: 0.0,
        feed_stage: 0,
    };
    step(curve, spec, out)
}

/// Step off the stages for flows already worked out.
fn step(curve: &Curve, spec: &Spec, mut out: Design) -> Result<Design> {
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

/// Where the q line through (zf, zf) meets the equilibrium curve.
pub fn q_pinch(curve: &Curve, zf: f64, q: f64) -> Result<(f64, f64)> {
    if (q - 1.0).abs() < 1e-12 {
        return Ok((zf, curve.y(zf)?));
    }
    let line = |x: f64| (q * x - zf) / (q - 1.0);
    let gap = |x: f64| curve.y(x).unwrap_or(f64::NAN) - line(x);
    let x = if q > 1.0 {
        brent("q line pinch", gap, zf, 1.0, 1e-12)?
    } else {
        brent("q line pinch", gap, 0.0, zf, 1e-12)?
    };
    Ok((x, curve.y(x)?))
}

/// The minimum reflux ratio and the point that sets it.
#[derive(Debug, Clone, PartialEq)]
pub struct Minimum {
    pub reflux: f64,
    /// The point of the equilibrium curve the operating line touches.
    pub pinch: (f64, f64),
    /// True when the touch is a tangent away from the q line.
    pub tangent: bool,
}

/// Search `[a, b]` on a grid and then by golden section for the largest value of `f`.
fn argmax(f: impl Fn(f64) -> f64, a: f64, b: f64) -> (f64, f64) {
    const GRID: usize = 200;
    let mut best = (a, f(a));
    for i in 1..=GRID {
        let x = a + (b - a) * i as f64 / GRID as f64;
        let v = f(x);
        if v > best.1 {
            best = (x, v);
        }
    }
    let h = (b - a) / GRID as f64;
    let (mut lo, mut hi) = ((best.0 - h).max(a), (best.0 + h).min(b));
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..60 {
        let c = hi - g * (hi - lo);
        let d = lo + g * (hi - lo);
        if f(c) > f(d) {
            hi = d;
        } else {
            lo = c;
        }
    }
    let x = 0.5 * (lo + hi);
    let v = f(x);
    if v > best.1 {
        (x, v)
    } else {
        best
    }
}

/// The minimum reflux ratio: the least slope of the rectifying line, through (xd, xd), that
/// keeps both operating lines below the equilibrium curve, found by pinching at the q line
/// and checking for a tangent pinch on either side of it.
pub fn minimum_reflux(curve: &Curve, zf: f64, q: f64, xd: f64, xb: f64) -> Result<Minimum> {
    // an azeotrope between the products puts the distillate out of reach at any reflux
    for i in 0..=100 {
        let x = xb + (xd - xb) * i as f64 / 100.0;
        if curve.y(x)? <= x {
            return Err(Error::spec(format!(
                "the equilibrium curve meets the diagonal near {x:.3}, between the bottoms and the distillate: an azeotrope is in the way"
            )));
        }
    }
    let (xq, yq) = q_pinch(curve, zf, q)?;
    if yq <= xq {
        return Err(Error::spec(
            "the equilibrium curve is at or below the diagonal where the feed enters",
        ));
    }
    let slope_r = |x: f64| (xd - curve.y(x).unwrap_or(f64::NAN)) / (xd - x);
    let (xr, s) = argmax(slope_r, xq, xd - 1e-6 * (xd - xq));
    let at_q = slope_r(xq);
    let mut best = Minimum {
        reflux: s / (1.0 - s),
        pinch: (xr, curve.y(xr)?),
        tangent: s > at_q * (1.0 + 1e-9) + 1e-12,
    };
    // the stripping line from (xb, xb) has its slope limited by the steepest chord below
    let slope_s = |x: f64| -(curve.y(x).unwrap_or(f64::NAN) - xb) / (x - xb);
    let (xs, neg_m) = argmax(slope_s, xb + 1e-6 * (xq - xb), xq);
    let m = -neg_m;
    let chord_q = (yq - xb) / (xq - xb);
    if m < chord_q * (1.0 - 1e-9) {
        // the stripping line of slope m meets the q line at P below the pinch
        let (px, py) = if (q - 1.0).abs() < 1e-12 {
            (zf, xb + m * (zf - xb))
        } else {
            let qm = q / (q - 1.0);
            let x = (xb - m * xb + zf / (q - 1.0)) / (qm - m);
            (x, xb + m * (x - xb))
        };
        let sp = (xd - py) / (xd - px);
        let r = sp / (1.0 - sp);
        if r > best.reflux {
            best = Minimum {
                reflux: r,
                pinch: (xs, curve.y(xs)?),
                tangent: true,
            };
        }
    }
    Ok(best)
}

/// Stages at total reflux, stepping between the diagonal and the equilibrium curve; returns
/// the fractional count (reboiler included) and the steps.
pub fn minimum_stages(curve: &Curve, xd: f64, xb: f64) -> Result<(f64, Vec<(f64, f64)>)> {
    let mut steps = Vec::new();
    let mut y = xd;
    let mut last_x = xd;
    for n in 1..=STAGE_LIMIT {
        let x = curve.x(y)?;
        if x >= y {
            return Err(Error::spec(format!(
                "the equilibrium curve meets the diagonal at {y:.4}: the distillate lies beyond an azeotrope"
            )));
        }
        steps.push((x, y));
        if x <= xb {
            return Ok(((n - 1) as f64 + (last_x - xb) / (last_x - x), steps));
        }
        last_x = x;
        y = x;
    }
    Err(Error::NoConvergence {
        what: "stepping at total reflux",
        iterations: STAGE_LIMIT,
    })
}

/// A design with a saturated liquid side stream drawn from the rectifying section.
#[derive(Debug, Clone, PartialEq)]
pub struct SideDesign {
    /// The top and bottom sections as in an ordinary design.
    pub design: Design,
    /// Side stream, kmol/h, and the liquid fraction it is drawn at.
    pub side: f64,
    pub xs: f64,
    /// Liquid between the side draw and the feed, kmol/h.
    pub l_middle: f64,
    /// The stage the side stream is drawn from, from the top.
    pub side_stage: usize,
}

impl SideDesign {
    /// The middle operating line at liquid fraction `x`.
    pub fn middle(&self, x: f64, xd: f64) -> f64 {
        let d = &self.design;
        self.l_middle / d.v * x + (d.d * xd + self.side * self.xs) / d.v
    }
}

/// Design a column that draws `side` kmol/h of liquid at fraction `xs` from the rectifying
/// section, from the first stage whose liquid falls to `xs`.
pub fn side_draw(curve: &Curve, spec: &Spec, side: f64, xs: f64) -> Result<SideDesign> {
    spec.validate()?;
    if !(xs > spec.zf && xs < spec.xd) {
        return Err(Error::spec(
            "a rectifying side stream lies between the feed and the distillate",
        ));
    }
    if !(side > 0.0 && side < spec.feed) {
        return Err(Error::spec(
            "the side stream must be a positive part of the feed",
        ));
    }
    let f = spec.feed;
    let d = (f * spec.zf - side * xs - (f - side) * spec.xb) / (spec.xd - spec.xb);
    let b = f - side - d;
    if d <= 0.0 || b <= 0.0 {
        return Err(Error::spec(
            "the side stream takes more of the light component than the feed brings",
        ));
    }
    let l = spec.reflux * d;
    let v = l + d;
    let l_middle = l - side;
    if l_middle <= 0.0 {
        return Err(Error::spec(
            "the side stream takes all the reflux: raise the reflux ratio",
        ));
    }
    let l_strip = l_middle + spec.q * f;
    let v_strip = v - (1.0 - spec.q) * f;
    let mut out = SideDesign {
        design: Design {
            d,
            b,
            reflux: spec.reflux,
            boilup: v_strip / b,
            l,
            v,
            l_strip,
            v_strip,
            cross: (0.0, 0.0),
            steps: Vec::new(),
            stages: 0.0,
            feed_stage: 0,
        },
        side,
        xs,
        l_middle,
        side_stage: 0,
    };
    // where the middle line meets the q line
    let mid_slope = l_middle / v;
    let mid_cut = (d * spec.xd + side * xs) / v;
    out.design.cross = if (spec.q - 1.0).abs() < 1e-12 {
        (spec.zf, mid_slope * spec.zf + mid_cut)
    } else {
        let m = spec.q / (spec.q - 1.0);
        let k = -spec.zf / (spec.q - 1.0);
        let x = (mid_cut - k) / (m - mid_slope);
        (x, mid_slope * x + mid_cut)
    };
    if out.design.cross.1 > curve.y(out.design.cross.0)? {
        return Err(Error::spec(
            "the operating lines cross above the equilibrium curve: raise the reflux",
        ));
    }
    let mut section = 0;
    let mut y = spec.xd;
    let mut last_x = spec.xd;
    for n in 1..=STAGE_LIMIT {
        let x = curve.x(y)?;
        out.design.steps.push((x, y));
        if x <= spec.xb {
            out.design.stages = (n - 1) as f64 + (last_x - spec.xb) / (last_x - x);
            if out.design.feed_stage == 0 {
                out.design.feed_stage = n;
            }
            return Ok(out);
        }
        if section == 0 && x <= xs {
            section = 1;
            out.side_stage = n;
        }
        if section == 1 && x < out.design.cross.0 {
            section = 2;
            out.design.feed_stage = n;
        }
        y = match section {
            0 => out.design.rectifying(x, spec.xd),
            1 => out.middle(x, spec.xd),
            _ => out.design.stripping(x, spec.xb),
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
