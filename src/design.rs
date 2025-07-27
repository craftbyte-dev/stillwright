//! One design from a column description: McCabe Thiele for a binary, the shortcut methods
//! for anything larger, with flows, duties and end temperatures in a single summary that the
//! sizing and reporting steps build on.

use serde::Serialize;

use crate::energy::{self, Duties, Stream};
use crate::error::{Error, Result};
use crate::mccabe;
use crate::shortcut;
use crate::spec::Column;

/// How the stages were counted.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum Method {
    #[serde(rename = "mccabe_thiele")]
    McCabeThiele,
    #[serde(rename = "shortcut")]
    Shortcut,
}

impl Method {
    pub fn describe(self) -> &'static str {
        match self {
            Method::McCabeThiele => "McCabe Thiele",
            Method::Shortcut => "Fenske, Underwood, Gilliland and Kirkbride",
        }
    }
}

/// Everything later steps need to know about a design.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Summary {
    pub method: Method,
    pub q: f64,
    pub reflux: f64,
    pub reflux_min: f64,
    /// Minimum and working equilibrium stages, reboiler included.
    pub nmin: f64,
    pub stages: f64,
    /// Feed stage from the top.
    pub feed_stage: usize,
    /// Component flows in the products, kmol/h.
    pub d: Vec<f64>,
    pub b: Vec<f64>,
    /// Internal flows above and below the feed, kmol/h.
    pub l: f64,
    pub v: f64,
    pub l_strip: f64,
    pub v_strip: f64,
    pub duties: Duties,
    /// McCabe Thiele steps when the column is a binary, top first.
    pub steps: Vec<(f64, f64)>,
    /// True when the condenser is partial and so the first equilibrium stage.
    pub partial_condenser: bool,
    /// Live steam blown in under the bottom tray instead of a reboiler, kmol/h; zero when the
    /// column has a reboiler.
    pub steam: f64,
}

impl Summary {
    pub fn distillate(&self) -> f64 {
        self.d.iter().sum()
    }

    pub fn bottoms(&self) -> f64 {
        self.b.iter().sum()
    }

    /// Whole equilibrium stages, the reboiler included.
    pub fn whole_stages(&self) -> usize {
        self.stages.ceil() as usize
    }

    /// Equilibrium stages inside the shell, the reboiler included: a partial condenser is a
    /// stage of the design but stands outside the column.
    pub fn shell_stages(&self) -> f64 {
        // with live steam every stage is a tray; the one added back stands in for the
        // reboiler that the tray count leaves out
        self.stages - if self.partial_condenser { 1.0 } else { 0.0 }
            + if self.steam > 0.0 { 1.0 } else { 0.0 }
    }

    /// The feed stage counted from the top of the shell.
    pub fn shell_feed_stage(&self) -> usize {
        let drop = usize::from(self.partial_condenser);
        self.feed_stage.saturating_sub(drop).max(1)
    }
}

/// The binary product fractions that meet the key recoveries.
pub fn binary_targets(col: &Column) -> (f64, f64) {
    let (lk, hk) = (col.keys.light, col.keys.heavy);
    let d_l = col.feed[lk] * col.keys.light_recovery;
    let d_h = col.feed[hk] * (1.0 - col.keys.heavy_recovery);
    let b_l = col.feed[lk] - d_l;
    let b_h = col.feed[hk] - d_h;
    (d_l / (d_l + d_h), b_l / (b_l + b_h))
}

/// Design a column from its description.
pub fn run(col: &Column) -> Result<Summary> {
    let q = col.q()?;
    let z = col.z();
    let total = col.total_feed();
    let mut s = if col.mix.len() == 2 {
        binary(col, q)?
    } else {
        let r = shortcut::design(&col.mix, &col.feed, col.p, q, col.keys, |rmin| {
            col.reflux.resolve(rmin)
        })?;
        let d_total: f64 = r.split.d.iter().sum();
        let l = r.reflux * d_total;
        let v = l + d_total;
        Summary {
            method: Method::Shortcut,
            q,
            reflux: r.reflux,
            reflux_min: r.underwood.reflux_min,
            nmin: r.split.nmin,
            stages: r.stages,
            feed_stage: r.feed_stage(),
            l,
            v,
            l_strip: l + q * total,
            v_strip: v - (1.0 - q) * total,
            d: r.split.d,
            b: r.split.b,
            duties: placeholder_duties(),
            steps: Vec::new(),
            partial_condenser: col.partial_condenser,
            steam: 0.0,
        }
    };
    let balance = if col.partial_condenser {
        energy::duties_partial
    } else {
        energy::duties
    };
    s.duties = balance(
        &col.mix,
        &Stream { flow: total, z },
        q,
        &Stream::from_flows(&s.d),
        &Stream::from_flows(&s.b),
        s.reflux,
        col.p,
    )?;
    if s.steam > 0.0 {
        // the steam brings its own heat: there is no reboiler duty to pay
        s.duties.reboiler = 0.0;
    }
    Ok(s)
}

fn placeholder_duties() -> Duties {
    Duties {
        condenser: 0.0,
        reboiler: 0.0,
        t_condenser_in: 0.0,
        t_condenser_out: 0.0,
        t_reboiler: 0.0,
    }
}

fn binary(col: &Column, q: f64) -> Result<Summary> {
    let (xd, xb) = binary_targets(col);
    // McCabe Thiele works in the fraction of the first component; make that the light key
    let flip = col.keys.light != 0;
    let zf = col.z()[col.keys.light];
    let mix = if flip {
        col.mix.reordered(&[1, 0])
    } else {
        col.mix.clone()
    };
    let curve = mccabe::Curve {
        mix: &mix,
        p: col.p,
    };
    let min = mccabe::minimum_reflux(&curve, zf, q, xd, xb)?;
    let (nmin, _) = mccabe::minimum_stages(&curve, xd, xb)?;
    let spec = mccabe::Spec {
        feed: col.total_feed(),
        zf,
        q,
        xd,
        xb,
        reflux: col.reflux.resolve(min.reflux),
        murphree: col.murphree,
    };
    let m = if col.open_steam {
        if flip {
            return Err(Error::spec(
                "live steam is the heavy component: list it second",
            ));
        }
        mccabe::open_steam(&curve, &spec)?
    } else {
        mccabe::design(&curve, &spec)?
    };
    let split = |total: f64, x: f64| -> Vec<f64> {
        let light = total * x;
        let heavy = total - light;
        if flip {
            vec![heavy, light]
        } else {
            vec![light, heavy]
        }
    };
    Ok(Summary {
        method: Method::McCabeThiele,
        q,
        reflux: m.reflux,
        reflux_min: min.reflux,
        nmin,
        stages: m.stages,
        feed_stage: m.feed_stage,
        d: split(m.d, xd),
        b: split(m.b, xb),
        l: m.l,
        v: m.v,
        l_strip: m.l_strip,
        v_strip: m.v_strip,
        duties: placeholder_duties(),
        steps: m.steps,
        partial_condenser: col.partial_condenser,
        steam: if col.open_steam { m.v_strip } else { 0.0 },
    })
}
