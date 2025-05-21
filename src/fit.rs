//! Fitting binary activity coefficient constants to measured equilibrium data.
//!
//! Each data point is a liquid fraction with the vapour fraction measured over it and, when
//! known, the boiling temperature, all at one pressure. The constants minimise the squared
//! error in the vapour fraction, plus the squared error in temperature scaled so that one
//! kelvin weighs as much as a hundredth in the vapour.

use crate::activity::Activity;
use crate::component::Component;
use crate::error::{Error, Result};
use crate::numeric::nelder_mead;
use crate::vle::Mixture;

/// One measured point: liquid and vapour fractions of the first component and, if measured,
/// the temperature in kelvin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point {
    pub x: f64,
    pub y: f64,
    pub t: Option<f64>,
}

/// Which model to fit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Model {
    Margules,
    VanLaar,
    Wilson,
}

/// A fitted model and how well it follows the data.
#[derive(Debug, Clone, PartialEq)]
pub struct Fitted {
    pub activity: Activity,
    /// Root mean square error in the vapour fraction.
    pub rms_y: f64,
    /// Root mean square error in temperature, K, over the points that have one.
    pub rms_t: Option<f64>,
}

fn build(model: Model, c: &[f64]) -> Activity {
    match model {
        Model::Margules => Activity::Margules {
            a12: c[0],
            a21: c[1],
        },
        Model::VanLaar => Activity::VanLaar {
            a12: c[0],
            a21: c[1],
        },
        Model::Wilson => Activity::Wilson {
            a: vec![vec![0.0, c[0]], vec![c[1], 0.0]],
        },
    }
}

/// Read data from CSV text with a header naming the columns x, y and optionally t (in C).
pub fn parse_csv(text: &str) -> Result<Vec<Point>> {
    let mut lines = text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'));
    let header: Vec<String> = lines
        .next()
        .ok_or_else(|| Error::spec("the data file is empty"))?
        .split(',')
        .map(|h| h.trim().to_ascii_lowercase())
        .collect();
    let col = |name: &str| header.iter().position(|h| h == name);
    let (ix, iy) = match (col("x"), col("y")) {
        (Some(a), Some(b)) => (a, b),
        _ => return Err(Error::spec("the data file needs x and y columns")),
    };
    let it = col("t");
    let mut out = Vec::new();
    for (n, line) in lines.enumerate() {
        let cells: Vec<&str> = line.split(',').map(str::trim).collect();
        let num = |i: usize| -> Result<f64> {
            cells
                .get(i)
                .and_then(|c| c.parse::<f64>().ok())
                .filter(|v| v.is_finite())
                .ok_or_else(|| Error::spec(format!("data row {} has a bad number", n + 1)))
        };
        let x = num(ix)?;
        let y = num(iy)?;
        if !(0.0..=1.0).contains(&x) || !(0.0..=1.0).contains(&y) {
            return Err(Error::spec(format!(
                "data row {} has a fraction outside 0 to 1",
                n + 1
            )));
        }
        let t = match it {
            Some(i) => Some(num(i)? + crate::units::ZERO_CELSIUS),
            None => None,
        };
        out.push(Point { x, y, t });
    }
    if out.len() < 3 {
        return Err(Error::spec(
            "fitting two constants needs at least three points",
        ));
    }
    Ok(out)
}

/// The squared errors of a model over the data: vapour and temperature parts.
fn errors(mix: &Mixture, data: &[Point], p: f64) -> Option<(f64, f64, usize)> {
    let mut sy = 0.0;
    let mut st = 0.0;
    let mut nt = 0;
    for d in data {
        let e = mix.bubble_t(&[d.x, 1.0 - d.x], p).ok()?;
        sy += (e.y[0] - d.y).powi(2);
        if let Some(t) = d.t {
            st += (e.t - t).powi(2);
            nt += 1;
        }
    }
    Some((sy, st, nt))
}

/// Wilson energies matching the infinite dilution coefficients of a van Laar fit at the
/// mean temperature of the data, or of the pure boiling points when no temperatures are given.
fn wilson_start(comps: &[Component], data: &[Point], p: f64) -> Result<[f64; 2]> {
    let vl = fit(comps, data, p, Model::VanLaar)?;
    let Activity::VanLaar { a12, a21 } = vl.activity else {
        unreachable!("a van Laar fit returns van Laar constants")
    };
    let temps: Vec<f64> = data.iter().filter_map(|d| d.t).collect();
    let t = if temps.is_empty() {
        0.5 * (comps[0].normal_boiling_point() + comps[1].normal_boiling_point())
    } else {
        temps.iter().sum::<f64>() / temps.len() as f64
    };
    let (l12, l21) = crate::activity::wilson_from_dilution(a12, a21)
        .ok_or_else(|| Error::range("the van Laar fit is beyond what Wilson can follow"))?;
    let v = |c: &Component| c.molar_mass / c.density;
    let (v1, v2) = (v(&comps[0]), v(&comps[1]));
    Ok([-t * (l12 * v1 / v2).ln(), -t * (l21 * v2 / v1).ln()])
}

/// Fit `model` to `data` for the pair `comps` at `p` kPa.
pub fn fit(comps: &[Component], data: &[Point], p: f64, model: Model) -> Result<Fitted> {
    if comps.len() != 2 {
        return Err(Error::spec("fitting is for binary pairs"));
    }
    let start: [f64; 2] = match model {
        Model::Margules | Model::VanLaar => [0.5, 0.5],
        // Wilson's energies are easy to send down a poor valley from a guess; start from the
        // van Laar fit carried over through the infinite dilution coefficients instead
        Model::Wilson => wilson_start(comps, data, p)?,
    };
    let step = match model {
        Model::Wilson => 200.0,
        _ => 0.5,
    };
    let objective = |c: &[f64]| -> f64 {
        let mix = Mixture {
            components: comps.to_vec(),
            activity: build(model, c),
        };
        match errors(&mix, data, p) {
            Some((sy, st, _)) => sy + st * 1e-4,
            None => 1e9,
        }
    };
    let (best, _) = nelder_mead(objective, &start, step, 1e-12, 4000);
    let mix = Mixture {
        components: comps.to_vec(),
        activity: build(model, &best),
    };
    let (sy, st, nt) =
        errors(&mix, data, p).ok_or_else(|| Error::range("the fitted model fails on the data"))?;
    Ok(Fitted {
        activity: mix.activity,
        rms_y: (sy / data.len() as f64).sqrt(),
        rms_t: (nt > 0).then(|| (st / nt as f64).sqrt()),
    })
}
