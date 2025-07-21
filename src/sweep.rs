//! Stages against reflux: the trade every design makes between the height of the column and
//! the energy it burns.

use crate::design;
use crate::error::{Error, Result};
use crate::spec::{Column, Reflux};

/// One reflux of a sweep.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point {
    pub times_minimum: f64,
    pub reflux: f64,
    /// Equilibrium stages with the reboiler.
    pub stages: f64,
    pub feed_stage: usize,
    /// kW
    pub reboiler: f64,
}

/// Design the column at `steps` multiples of the minimum reflux from `from` to `to`.
pub fn run(col: &Column, from: f64, to: f64, steps: usize) -> Result<Vec<Point>> {
    if !(from > 1.0 && to > from) || steps < 2 {
        return Err(Error::spec(
            "sweep from above the minimum reflux to a larger multiple in two steps or more",
        ));
    }
    (0..steps)
        .map(|i| {
            let k = from + (to - from) * i as f64 / (steps - 1) as f64;
            let c = Column {
                reflux: Reflux::TimesMinimum(k),
                ..col.clone()
            };
            let d = design::run(&c)?;
            Ok(Point {
                times_minimum: k,
                reflux: d.reflux,
                stages: d.stages,
                feed_stage: d.feed_stage,
                reboiler: d.duties.reboiler,
            })
        })
        .collect()
}

/// The multiple of the minimum beyond which another tenth of reflux saves less than one
/// stage: where the curve flattens out.
pub fn knee(points: &[Point]) -> Option<f64> {
    points.windows(2).find_map(|w| {
        let per_tenth =
            (w[0].stages - w[1].stages) / (w[1].times_minimum - w[0].times_minimum) * 0.1;
        (per_tenth < 1.0).then_some(w[0].times_minimum)
    })
}
