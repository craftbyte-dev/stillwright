//! Choosing a tray to control the column's temperature on.
//!
//! Two common tests: the slope criterion picks the tray where the temperature changes most
//! from one tray to the next, and the sensitivity criterion the tray whose temperature moves
//! most when the product split moves. Both are worked from the energy balanced simulation,
//! the sensitivity by nudging the distillate up and down by a small share of the feed.

use crate::error::{Error, Result};
use crate::rigorous::{self, Setup};
use crate::vle::Mixture;

/// How each stage answers.
#[derive(Debug, Clone, PartialEq)]
pub struct Stage {
    /// Counted from 1 at the condenser.
    pub stage: usize,
    /// K
    pub t: f64,
    /// Temperature rise to the stage below, K.
    pub slope: f64,
    /// Temperature change per percent of feed moved into the distillate, K.
    pub gain: f64,
}

/// The stage table and the two recommendations.
#[derive(Debug, Clone, PartialEq)]
pub struct Choice {
    pub stages: Vec<Stage>,
    /// Stage with the steepest slope and stage with the largest gain.
    pub by_slope: usize,
    pub by_gain: usize,
}

/// Work out the slope and gain of every stage between the condenser and the reboiler.
pub fn choose(mix: &Mixture, setup: &Setup, nudge: f64) -> Result<Choice> {
    if !(nudge > 0.0 && nudge < 0.05) {
        return Err(Error::spec(
            "nudge the distillate by a small share of the feed, under 5%",
        ));
    }
    let step = nudge * setup.feed;
    let base = rigorous::simulate_energy(mix, setup)?;
    let up = rigorous::simulate_energy(
        mix,
        &Setup {
            distillate: setup.distillate + step,
            ..setup.clone()
        },
    )?;
    let down = rigorous::simulate_energy(
        mix,
        &Setup {
            distillate: setup.distillate - step,
            ..setup.clone()
        },
    )?;
    let n = setup.stages;
    let stages: Vec<Stage> = (1..n - 1)
        .map(|j| Stage {
            stage: j + 1,
            t: base.t[j],
            slope: base.t[j + 1] - base.t[j],
            gain: (up.t[j] - down.t[j]) / (2.0 * nudge * 100.0),
        })
        .collect();
    let pick = |f: &dyn Fn(&Stage) -> f64| {
        stages
            .iter()
            .max_by(|a, b| f(a).abs().total_cmp(&f(b).abs()))
            .map(|s| s.stage)
            .unwrap_or(2)
    };
    Ok(Choice {
        by_slope: pick(&|s| s.slope),
        by_gain: pick(&|s| s.gain),
        stages,
    })
}
