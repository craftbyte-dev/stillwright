//! Heating a cold feed with the hot bottoms.
//!
//! The bottoms leave the reboiler at their boiling point; a subcooled feed can take some of
//! that heat on its way in, which lowers its q and with it the reboiler duty. The feed is
//! warmed no further than its bubble point, so the exchanger never boils it, and the bottoms
//! no closer than an approach to the cold feed. Heat capacities are taken as steady across
//! the exchanger.

use crate::design::{self, Summary};
use crate::error::{Error, Result};
use crate::spec::Column;
use crate::thermo::{self, FeedState};

/// The feed and bottoms exchanger and what it saves.
#[derive(Debug, Clone, PartialEq)]
pub struct Preheat {
    /// Heat passed from the bottoms to the feed, kW.
    pub duty: f64,
    /// Feed temperatures in and out, K.
    pub feed_in: f64,
    pub feed_out: f64,
    /// Bottoms temperatures in and out, K.
    pub bottoms_in: f64,
    pub bottoms_out: f64,
    /// Feed q before and after.
    pub q_before: f64,
    pub q_after: f64,
    /// The column redesigned with the warmer feed.
    pub after: Summary,
    /// Reboiler duty saved, kW.
    pub saved: f64,
    /// Exchanger area at the given overall coefficient, m2.
    pub area: f64,
}

/// Mean molar liquid heat capacity of a mixture, kJ/(kmol K).
fn cp(col: &Column, x: &[f64]) -> f64 {
    col.mix
        .components
        .iter()
        .zip(x)
        .map(|(c, x)| x * c.cp_liquid)
        .sum()
}

/// Heat the feed of a designed column with its bottoms, `approach` kelvin apart at the cold
/// end, with an overall coefficient `u` in kW/(m2 K).
pub fn evaluate(col: &Column, d: &Summary, approach: f64, u: f64) -> Result<Preheat> {
    if approach <= 0.0 || u <= 0.0 {
        return Err(Error::spec(
            "the approach and the heat transfer coefficient must be positive",
        ));
    }
    let z = col.z();
    let f = col.total_feed();
    let bubble = col.mix.bubble_t(&z, col.p)?.t;
    let feed_in = match col.feed_state {
        FeedState::Temperature(t) => t,
        _ => {
            return Err(Error::spec(
                "preheating needs the feed temperature in the column file, not just its q",
            ))
        }
    };
    if feed_in >= bubble - approach {
        return Err(Error::spec(
            "the feed already arrives at its bubble point: there is nothing to preheat",
        ));
    }
    let xb: Vec<f64> = d.b.iter().map(|b| b / d.bottoms()).collect();
    let cp_b = cp(col, &xb);
    let cp_f = cp(col, &z);
    let bottoms_in = d.duties.t_reboiler;
    let from_bottoms = d.bottoms() * cp_b * (bottoms_in - feed_in - approach) / 3600.0;
    let to_bubble =
        f * (thermo::liquid(&col.mix, &z, bubble) - thermo::liquid(&col.mix, &z, feed_in)) / 3600.0;
    let duty = from_bottoms.min(to_bubble);
    if duty <= 0.0 {
        return Err(Error::spec(
            "the bottoms are no hotter than the feed: there is nothing to recover",
        ));
    }
    let feed_out = feed_in + duty * 3600.0 / (f * cp_f);
    let bottoms_out = bottoms_in - duty * 3600.0 / (d.bottoms() * cp_b);
    let warmer = Column {
        feed_state: FeedState::Temperature(feed_out.min(bubble)),
        ..col.clone()
    };
    let after = design::run(&warmer)?;
    let (dt1, dt2) = (bottoms_in - feed_out, bottoms_out - feed_in);
    let lmtd = if (dt1 - dt2).abs() < 1e-9 {
        dt1
    } else {
        (dt1 - dt2) / (dt1 / dt2).ln()
    };
    Ok(Preheat {
        duty,
        feed_in,
        feed_out,
        bottoms_in,
        bottoms_out,
        q_before: d.q,
        q_after: after.q,
        saved: d.duties.reboiler - after.duties.reboiler,
        area: duty / (u * lmtd),
        after,
    })
}
