//! Shortcut design of a multicomponent column: Fenske for the minimum stages and the split of
//! the components between the keys, Underwood for the minimum reflux, Gilliland for the
//! stages at a working reflux and Kirkbride for the feed stage.
//!
//! Flows are component flows in kmol/h. Relative volatilities are to the heavy key, taken as
//! the geometric mean of their values at the top (bubble point of the distillate) and at the
//! bottom (bubble point of the bottoms) and refined as the split changes.

use crate::error::{Error, Result};
use crate::vle::Mixture;

/// The two key components and how much of each must go the right way.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Keys {
    pub light: usize,
    pub heavy: usize,
    /// Fraction of the light key fed that leaves in the distillate.
    pub light_recovery: f64,
    /// Fraction of the heavy key fed that leaves in the bottoms.
    pub heavy_recovery: f64,
}

/// The product split at total reflux.
#[derive(Debug, Clone, PartialEq)]
pub struct Split {
    /// Component flows in the distillate and bottoms, kmol/h.
    pub d: Vec<f64>,
    pub b: Vec<f64>,
    /// Mean relative volatility of each component to the heavy key.
    pub alpha: Vec<f64>,
    /// Minimum equilibrium stages, reboiler included.
    pub nmin: f64,
    /// Bubble points of the distillate and the bottoms, K.
    pub t_top: f64,
    pub t_bottom: f64,
}

impl Split {
    /// Total distillate, kmol/h.
    pub fn distillate(&self) -> f64 {
        self.d.iter().sum()
    }

    /// Total bottoms, kmol/h.
    pub fn bottoms(&self) -> f64 {
        self.b.iter().sum()
    }

    /// Distillate mole fractions.
    pub fn xd(&self) -> Vec<f64> {
        let total = self.distillate();
        self.d.iter().map(|v| v / total).collect()
    }

    /// Bottoms mole fractions.
    pub fn xb(&self) -> Vec<f64> {
        let total = self.bottoms();
        self.b.iter().map(|v| v / total).collect()
    }
}

impl Keys {
    /// Check the keys against a mixture of `n` components.
    pub fn validate(&self, n: usize) -> Result<()> {
        if self.light >= n || self.heavy >= n || self.light == self.heavy {
            return Err(Error::spec(
                "the light and heavy keys must be two different components",
            ));
        }
        for r in [self.light_recovery, self.heavy_recovery] {
            if !(r > 0.0 && r < 1.0) {
                return Err(Error::spec(format!(
                    "a key recovery of {r} must lie strictly between 0 and 1"
                )));
            }
        }
        Ok(())
    }
}

/// Relative volatilities to the heavy key with the liquid `x` at its bubble point.
fn alphas(mix: &Mixture, x: &[f64], p: f64, heavy: usize) -> Result<(Vec<f64>, f64)> {
    let e = mix.bubble_t(x, p)?;
    let k = mix.k_values(&e.x, e.t, p);
    Ok((k.iter().map(|ki| ki / k[heavy]).collect(), e.t))
}

/// The smallest flow kept in a product so its composition stays defined, kmol/h.
const TRACE: f64 = 1e-12;

/// Fenske minimum stages and the distribution of every component at total reflux.
pub fn fenske(mix: &Mixture, feed: &[f64], p: f64, keys: Keys) -> Result<Split> {
    keys.validate(mix.len())?;
    if feed.len() != mix.len() || feed.iter().any(|f| !(f.is_finite() && *f >= 0.0)) {
        return Err(Error::spec(
            "the feed needs one non negative flow per component",
        ));
    }
    let total: f64 = feed.iter().sum();
    let z: Vec<f64> = feed.iter().map(|f| f / total).collect();
    let (lk, hk) = (keys.light, keys.heavy);
    let (a_feed, _) = alphas(mix, &z, p, hk)?;
    if a_feed[lk] <= 1.0 {
        return Err(Error::spec(format!(
            "{} is not more volatile than {} in this feed",
            mix.components[lk].name, mix.components[hk].name
        )));
    }
    // first guess: a sharp split of the non keys by volatility
    let mut d: Vec<f64> = (0..feed.len())
        .map(|i| {
            if i == lk {
                feed[i] * keys.light_recovery
            } else if i == hk {
                feed[i] * (1.0 - keys.heavy_recovery)
            } else if a_feed[i] > a_feed[lk] {
                feed[i]
            } else if a_feed[i] < 1.0 {
                0.0
            } else {
                0.5 * feed[i]
            }
        })
        .collect();
    let mut last_n = f64::NAN;
    for _ in 0..50 {
        let b: Vec<f64> = feed.iter().zip(&d).map(|(f, d)| f - d).collect();
        let xd = normalise_flows(&d);
        let xb = normalise_flows(&b);
        let (top, t_top) = alphas(mix, &xd, p, hk)?;
        let (bottom, t_bottom) = alphas(mix, &xb, p, hk)?;
        let alpha: Vec<f64> = top
            .iter()
            .zip(&bottom)
            .map(|(a, b)| (a * b).sqrt())
            .collect();
        let ratio = (d[lk] / b[lk]) * (b[hk] / d[hk]);
        let nmin = ratio.ln() / alpha[lk].ln();
        let hk_ratio = d[hk] / b[hk];
        for i in 0..feed.len() {
            if i == lk || i == hk {
                continue;
            }
            let r = alpha[i].powf(nmin) * hk_ratio;
            d[i] = feed[i] * r / (1.0 + r);
        }
        if (nmin - last_n).abs() < 1e-10 {
            let b: Vec<f64> = feed.iter().zip(&d).map(|(f, d)| f - d).collect();
            return Ok(Split {
                d,
                b,
                alpha,
                nmin,
                t_top,
                t_bottom,
            });
        }
        last_n = nmin;
    }
    Err(Error::NoConvergence {
        what: "the Fenske distribution",
        iterations: 50,
    })
}

fn normalise_flows(v: &[f64]) -> Vec<f64> {
    let kept: Vec<f64> = v.iter().map(|f| f.max(TRACE)).collect();
    let total: f64 = kept.iter().sum();
    kept.iter().map(|f| f / total).collect()
}

/// The Underwood roots and the minimum reflux they give.
#[derive(Debug, Clone, PartialEq)]
pub struct Underwood {
    /// Roots of the feed equation between the heavy and light key volatilities.
    pub thetas: Vec<f64>,
    /// Minimum external reflux ratio L/D.
    pub reflux_min: f64,
}

/// Solve sum(alpha z / (alpha - theta)) = 1 - q for every root lying between the heavy key
/// (alpha 1) and the light key, one between each pair of neighbouring volatilities, then take
/// the largest reflux sum(alpha xD / (alpha - theta)) - 1 over them.
pub fn underwood(split: &Split, z: &[f64], q: f64, keys: Keys) -> Result<Underwood> {
    let a = &split.alpha;
    let a_lk = a[keys.light];
    let a_hk = a[keys.heavy];
    let mut bounds: Vec<f64> = a
        .iter()
        .zip(z)
        .filter(|(ai, zi)| **zi > 0.0 && **ai >= a_hk && **ai <= a_lk)
        .map(|(ai, _)| *ai)
        .collect();
    bounds.sort_by(|x, y| y.total_cmp(x));
    bounds.dedup_by(|x, y| (*x - *y).abs() < 1e-12);
    let feed_eq = |t: f64| -> f64 {
        a.iter()
            .zip(z)
            .map(|(ai, zi)| ai * zi / (ai - t))
            .sum::<f64>()
            - (1.0 - q)
    };
    let xd = split.xd();
    let mut thetas = Vec::new();
    let mut reflux_min = f64::NEG_INFINITY;
    for w in bounds.windows(2) {
        let (hi, lo) = (w[0], w[1]);
        let eps = 1e-10 * (hi - lo);
        let theta = crate::numeric::brent("Underwood root", feed_eq, lo + eps, hi - eps, 1e-13)?;
        let r = a
            .iter()
            .zip(&xd)
            .map(|(ai, x)| ai * x / (ai - theta))
            .sum::<f64>()
            - 1.0;
        thetas.push(theta);
        reflux_min = reflux_min.max(r);
    }
    if thetas.is_empty() {
        return Err(Error::spec(
            "the keys are not both in the feed, so there is no Underwood root between them",
        ));
    }
    if reflux_min <= 0.0 {
        return Err(Error::spec(
            "Underwood gives no positive minimum reflux: the feed is already as rich as the distillate",
        ));
    }
    Ok(Underwood { thetas, reflux_min })
}

/// Gilliland's correlation in Molokanov's form: (N - Nmin)/(N + 1) from
/// X = (R - Rmin)/(R + 1). Returns the equilibrium stages N.
pub fn gilliland(nmin: f64, reflux_min: f64, reflux: f64) -> Result<f64> {
    if reflux <= reflux_min {
        return Err(Error::spec(format!(
            "a reflux ratio of {reflux:.4} is not above the minimum of {reflux_min:.4}"
        )));
    }
    let x = (reflux - reflux_min) / (reflux + 1.0);
    let y = 1.0 - (((1.0 + 54.4 * x) / (11.0 + 117.2 * x)) * ((x - 1.0) / x.sqrt())).exp();
    Ok((nmin + y) / (1.0 - y))
}

/// Kirkbride's ratio of stages above the feed to stages below it.
pub fn kirkbride(z: &[f64], split: &Split, keys: Keys) -> f64 {
    let (lk, hk) = (keys.light, keys.heavy);
    let xd = split.xd();
    let xb = split.xb();
    let ratio =
        (z[hk] / z[lk]) * (xb[lk] / xd[hk]).powi(2) * (split.bottoms() / split.distillate());
    ratio.powf(0.206)
}

/// A complete shortcut design.
#[derive(Debug, Clone, PartialEq)]
pub struct Shortcut {
    pub split: Split,
    pub underwood: Underwood,
    pub q: f64,
    pub reflux: f64,
    /// Equilibrium stages, reboiler included.
    pub stages: f64,
    /// Stages above and below the feed by Kirkbride; they add to `stages`.
    pub above_feed: f64,
    pub below_feed: f64,
}

impl Shortcut {
    /// The feed stage counted from the top, rounded to a whole stage.
    pub fn feed_stage(&self) -> usize {
        (self.above_feed.round() as usize + 1).max(1)
    }
}

/// Fenske, Underwood, Gilliland and Kirkbride in turn. `reflux` turns the minimum reflux into
/// the working one, as in `|rmin| 1.3 * rmin`.
pub fn design(
    mix: &Mixture,
    feed: &[f64],
    p: f64,
    q: f64,
    keys: Keys,
    reflux: impl Fn(f64) -> f64,
) -> Result<Shortcut> {
    let split = fenske(mix, feed, p, keys)?;
    let total: f64 = feed.iter().sum();
    let z: Vec<f64> = feed.iter().map(|f| f / total).collect();
    let under = underwood(&split, &z, q, keys)?;
    let r = reflux(under.reflux_min);
    let stages = gilliland(split.nmin, under.reflux_min, r)?;
    let k = kirkbride(&z, &split, keys);
    let above = stages * k / (1.0 + k);
    Ok(Shortcut {
        q,
        reflux: r,
        stages,
        above_feed: above,
        below_feed: stages - above,
        split,
        underwood: under,
    })
}
