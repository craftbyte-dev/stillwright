//! Stage by stage simulation of a column by Wang and Henke's bubble point method.
//!
//! Stages run from 1 at the top (a total condenser, whose liquid is split into reflux and
//! distillate) to N at the bottom (a partial reboiler). The feed joins stage `feed_stage`,
//! its liquid with the liquid there and its vapour with the vapour leaving it. With the flows
//! fixed, the component balances on every stage form one tridiagonal system per component;
//! solving them gives the liquid compositions, and the bubble points of those liquids give the
//! next stage temperatures. The flows either follow constant molal overflow or come from the
//! stage energy balances, solved for the vapour leaving each stage once the temperatures and
//! compositions of a pass are known.

// the stage balances index several parallel tables by stage and component at once
#![allow(clippy::needless_range_loop)]

use serde::Serialize;

use crate::error::{Error, Result};
use crate::numeric::{normalise, thomas};
use crate::thermo;
use crate::vle::Mixture;

/// What the simulated column is.
#[derive(Debug, Clone, PartialEq)]
pub struct Setup {
    /// Stages including the condenser and the reboiler.
    pub stages: usize,
    /// The stage the feed joins, counted from 1 at the condenser.
    pub feed_stage: usize,
    /// Feed, kmol/h, its mole fractions and its q value.
    pub feed: f64,
    pub z: Vec<f64>,
    pub q: f64,
    /// Distillate, kmol/h, and reflux ratio.
    pub distillate: f64,
    pub reflux: f64,
    /// Pressure at the condenser and the drop per stage below it, kPa.
    pub p_top: f64,
    pub p_drop: f64,
    /// Murphree vapour efficiency of the stages between the condenser and the reboiler.
    pub murphree: f64,
    /// A saturated liquid drawn from one stage.
    pub side: Option<SideDraw>,
}

/// A liquid side stream.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SideDraw {
    /// The stage it is drawn from, counted from 1 at the condenser.
    pub stage: usize,
    /// kmol/h
    pub flow: f64,
}

impl Setup {
    fn validate(&self, n_comp: usize) -> Result<()> {
        if self.stages < 3 {
            return Err(Error::spec(
                "a column needs a condenser, a reboiler and a stage between",
            ));
        }
        if self.feed_stage < 2 || self.feed_stage >= self.stages {
            return Err(Error::spec(format!(
                "the feed must join a stage between the condenser and the reboiler, 2 to {}",
                self.stages - 1
            )));
        }
        if self.z.len() != n_comp {
            return Err(Error::spec("the feed needs one fraction per component"));
        }
        if !(self.distillate > 0.0 && self.distillate < self.feed) {
            return Err(Error::spec(
                "the distillate must lie between nothing and the whole feed",
            ));
        }
        if !(self.reflux.is_finite() && self.reflux > 0.0) || self.p_top <= 0.0 || self.p_drop < 0.0
        {
            return Err(Error::spec(
                "the reflux, top pressure and stage drop must be positive",
            ));
        }
        if !(self.murphree > 0.0 && self.murphree <= 1.0) {
            return Err(Error::spec(
                "a Murphree efficiency lies above 0 and at most 1",
            ));
        }
        if let Some(side) = self.side {
            if side.stage < 2 || side.stage >= self.stages {
                return Err(Error::spec(
                    "a side stream is drawn from a stage between the condenser and the reboiler",
                ));
            }
            if !(side.flow > 0.0 && side.flow < self.feed - self.distillate) {
                return Err(Error::spec(
                    "the side stream must be positive and leave some bottoms",
                ));
            }
        }
        Ok(())
    }

    /// Pressure on stage `j` (from 1), kPa.
    pub fn pressure(&self, j: usize) -> f64 {
        self.p_top + self.p_drop * (j as f64 - 1.0)
    }
}

/// A converged column.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Profile {
    /// Stage temperatures, K, top first.
    pub t: Vec<f64>,
    /// Stage pressures, kPa.
    pub p: Vec<f64>,
    /// Liquid and vapour leaving each stage, kmol/h; the condenser sends no vapour up.
    pub l: Vec<f64>,
    pub v: Vec<f64>,
    /// Liquid and vapour mole fractions per stage.
    pub x: Vec<Vec<f64>>,
    pub y: Vec<Vec<f64>>,
    /// Component flows in the distillate and the bottoms, kmol/h.
    pub d: Vec<f64>,
    pub b: Vec<f64>,
    /// Condenser and reboiler duties, kW.
    pub condenser: f64,
    pub reboiler: f64,
    /// Component flows in the side stream, kmol/h; empty when there is none.
    pub side: Vec<f64>,
    pub iterations: usize,
}

/// Flows under constant molal overflow: liquid leaving each stage and vapour leaving each.
fn cmo_flows(s: &Setup) -> (Vec<f64>, Vec<f64>) {
    let n = s.stages;
    let f = s.feed_stage - 1;
    let lr = s.reflux * s.distillate;
    let vr = lr + s.distillate;
    let bottoms = s.feed - s.distillate;
    let mut l = vec![0.0; n];
    let mut v = vec![0.0; n];
    for j in 0..n {
        l[j] = if j < f { lr } else { lr + s.q * s.feed };
        v[j] = if j == 0 {
            0.0
        } else if j < f {
            vr
        } else {
            vr - (1.0 - s.q) * s.feed
        };
    }
    if let Some(side) = s.side {
        for lj in l.iter_mut().skip(side.stage - 1) {
            *lj -= side.flow;
        }
    }
    l[n - 1] = bottoms - s.side.map_or(0.0, |d| d.flow);
    (l, v)
}

impl Setup {
    /// Side stream leaving stage index `j` (from 0), kmol/h.
    fn draw_at(&self, j: usize) -> f64 {
        match self.side {
            Some(d) if d.stage - 1 == j => d.flow,
            _ => 0.0,
        }
    }

    /// Side stream drawn at or above stage index `j`, kmol/h.
    fn drawn_by(&self, j: usize) -> f64 {
        match self.side {
            Some(d) if d.stage - 1 <= j => d.flow,
            _ => 0.0,
        }
    }
}

/// The most passes before giving up.
pub const LIMIT: usize = 300;

/// Simulate a column with constant molal overflow.
pub fn simulate(mix: &Mixture, s: &Setup) -> Result<Profile> {
    s.validate(mix.len())?;
    let z = normalise(&s.z)?;
    let (l, v) = cmo_flows(s);
    if v.iter().skip(1).any(|v| *v <= 0.0) {
        return Err(Error::spec(
            "the vapour runs out below the feed: raise the reflux",
        ));
    }
    solve(mix, s, &z, l, v, false)
}

/// Simulate a column with flows from the stage energy balances.
pub fn simulate_energy(mix: &Mixture, s: &Setup) -> Result<Profile> {
    s.validate(mix.len())?;
    let z = normalise(&s.z)?;
    let (l, v) = cmo_flows(s);
    if v.iter().skip(1).any(|v| *v <= 0.0) {
        return Err(Error::spec(
            "the vapour runs out below the feed: raise the reflux",
        ));
    }
    solve(mix, s, &z, l, v, true)
}

/// Enthalpy of the feed from its q value, kJ/kmol.
fn feed_enthalpy(mix: &Mixture, s: &Setup, z: &[f64]) -> Result<f64> {
    let p = s.pressure(s.feed_stage);
    let h_l = thermo::liquid(mix, z, mix.bubble_t(z, p)?.t);
    let h_v = thermo::vapour(mix, z, mix.dew_t(z, p)?.t);
    Ok(h_v - s.q * (h_v - h_l))
}

/// Liquid and vapour enthalpies of every stage, kJ/kmol.
fn enthalpies(mix: &Mixture, t: &[f64], x: &[Vec<f64>], p: &[f64]) -> Result<(Vec<f64>, Vec<f64>)> {
    let mut h = Vec::with_capacity(t.len());
    let mut hv = Vec::with_capacity(t.len());
    for j in 0..t.len() {
        let k = mix.k_values(&x[j], t[j], p[j]);
        let y = normalise(&k.iter().zip(&x[j]).map(|(k, x)| k * x).collect::<Vec<_>>())?;
        h.push(thermo::liquid(mix, &x[j], t[j]));
        hv.push(thermo::vapour(mix, &y, t[j]));
    }
    Ok((h, hv))
}

/// New flows from the energy balances: the vapour into each stage from the stage above's
/// balance, worked down the column, and the liquid from the total balance.
fn energy_flows(s: &Setup, h: &[f64], hv: &[f64], hf: f64) -> Result<(Vec<f64>, Vec<f64>)> {
    let n = s.stages;
    let f = s.feed_stage - 1;
    let fed = |j: usize| if j >= f { s.feed } else { 0.0 };
    let mut v = vec![0.0; n];
    v[1] = (s.reflux + 1.0) * s.distillate;
    for j in 1..n - 1 {
        // balance on stage j, written for the vapour arriving from stage j + 1
        let here = if j == f { s.feed } else { 0.0 };
        let above = s.drawn_by(j - 1);
        let rhs = (fed(j) - s.distillate - above) * h[j]
            - (fed(j - 1) - s.distillate - above) * h[j - 1]
            - here * hf;
        let next = (rhs - v[j] * (h[j - 1] - hv[j])) / (hv[j + 1] - h[j]);
        if !(next.is_finite() && next > 0.0) {
            return Err(Error::spec(
                "the energy balance leaves no vapour on a stage: raise the reflux or warm the feed",
            ));
        }
        v[j + 1] = next;
    }
    let mut l = vec![0.0; n];
    for j in 0..n - 1 {
        l[j] = v[j + 1] + fed(j) - s.distillate - s.drawn_by(j);
    }
    l[n - 1] = s.feed - s.distillate - s.drawn_by(n - 1);
    Ok((l, v))
}

pub(crate) fn solve(
    mix: &Mixture,
    s: &Setup,
    z: &[f64],
    mut l: Vec<f64>,
    mut v: Vec<f64>,
    energy: bool,
) -> Result<Profile> {
    let hf = feed_enthalpy(mix, s, z)?;
    let n = s.stages;
    let c = mix.len();
    let f = s.feed_stage - 1;
    let p: Vec<f64> = (1..=n).map(|j| s.pressure(j)).collect();
    // start from a straight line between the feed's dew and bubble points
    let top = mix.dew_t(z, p[0])?.t;
    let bottom = mix.bubble_t(z, p[n - 1])?.t;
    let mut t: Vec<f64> = (0..n)
        .map(|j| top + (bottom - top) * j as f64 / (n - 1) as f64)
        .collect();
    let mut x: Vec<Vec<f64>> = vec![z.to_vec(); n];
    let mut y_prev: Option<Vec<Vec<f64>>> = None;
    // a Murphree efficiency below one turns each tray's K into E K + (1 - E) y_below / x,
    // with the vapour from below taken from the last pass
    let effective = |j: usize, k: Vec<f64>, x: &[f64], below: Option<&Vec<f64>>| -> Vec<f64> {
        match below {
            Some(yb) if s.murphree < 1.0 && j > 0 && j + 1 < n => k
                .iter()
                .zip(x)
                .zip(yb)
                .map(|((k, x), yb)| {
                    if *x > 1e-14 {
                        s.murphree * k + (1.0 - s.murphree) * yb / x
                    } else {
                        *k
                    }
                })
                .collect(),
            _ => k,
        }
    };
    for it in 1..=LIMIT {
        let k: Vec<Vec<f64>> = (0..n)
            .map(|j| {
                let below = y_prev.as_ref().and_then(|y| y.get(j + 1));
                effective(j, mix.k_values(&x[j], t[j], p[j]), &x[j], below)
            })
            .collect();
        let mut raw = vec![vec![0.0; c]; n];
        for i in 0..c {
            let mut a = vec![0.0; n];
            let mut b = vec![0.0; n];
            let mut cc = vec![0.0; n];
            let mut d = vec![0.0; n];
            for j in 0..n {
                a[j] = if j > 0 { l[j - 1] } else { 0.0 };
                let draw = if j == 0 { s.distillate } else { s.draw_at(j) };
                let up = if j == 0 { 0.0 } else { v[j] * k[j][i] };
                b[j] = -(l[j] + draw + up);
                cc[j] = if j + 1 < n {
                    v[j + 1] * k[j + 1][i]
                } else {
                    0.0
                };
                d[j] = if j == f { -s.feed * z[i] } else { 0.0 };
            }
            let col = thomas(&a, &b, &cc, &d)
                .ok_or_else(|| Error::range("the stage balances could not be solved"))?;
            for j in 0..n {
                raw[j][i] = col[j].max(0.0);
            }
        }
        let mut change = 0.0;
        y_prev = Some(
            (0..n)
                .map(|j| {
                    let xj = normalise(&raw[j]).unwrap_or_else(|_| x[j].clone());
                    let yj: Vec<f64> = k[j].iter().zip(&xj).map(|(k, x)| k * x).collect();
                    normalise(&yj).unwrap_or(yj)
                })
                .collect(),
        );
        for j in 0..n {
            let next = normalise(&raw[j])?;
            // compositions can still be moving when the temperatures have settled, as in a
            // nearly ideal pair, so both count toward convergence
            change += 1e4
                * next
                    .iter()
                    .zip(&x[j])
                    .map(|(a, b)| (a - b).powi(2))
                    .sum::<f64>();
            x[j] = next;
            let e = mix.bubble_t(&x[j], p[j])?;
            change += (e.t - t[j]).powi(2);
            t[j] = e.t;
        }
        if energy {
            let (h, hv) = enthalpies(mix, &t, &x, &p)?;
            let (nl, nv) = energy_flows(s, &h, &hv, hf)?;
            let shift: f64 = nv
                .iter()
                .zip(&v)
                .skip(1)
                .map(|(a, b)| ((a - b) / b).powi(2))
                .sum();
            change += shift;
            l = nl;
            v = nv;
        }
        if change < 1e-10 * n as f64 {
            let (h, hv) = enthalpies(mix, &t, &x, &p)?;
            let condenser = (v[1] * hv[1] - (l[0] + s.distillate) * h[0]) / 3600.0;
            let side_flow = s.side.map_or(0.0, |d| d.flow);
            let side_h = s.side.map_or(0.0, |d| h[d.stage - 1]);
            let reboiler = condenser
                + (s.distillate * h[0] + l[n - 1] * h[n - 1] + side_flow * side_h - s.feed * hf)
                    / 3600.0;
            let y: Vec<Vec<f64>> = y_prev.unwrap_or_default();
            // the distillate and side stream come from their stage liquids, which sum to their
            // flows exactly; the bottoms are what is left of the feed, so every component
            // balances exactly even before the last digit of convergence
            let d: Vec<f64> = x[0].iter().map(|x| x * s.distillate).collect();
            let side: Vec<f64> = match s.side {
                Some(d) => x[d.stage - 1].iter().map(|x| x * d.flow).collect(),
                None => Vec::new(),
            };
            let b: Vec<f64> = (0..c)
                .map(|i| {
                    let taken = d[i] + side.get(i).copied().unwrap_or(0.0);
                    (s.feed * z[i] - taken).max(0.0)
                })
                .collect();
            return Ok(Profile {
                t,
                p,
                l,
                v,
                x,
                y,
                d,
                b,
                condenser,
                reboiler,
                side,
                iterations: it,
            });
        }
    }
    Err(Error::NoConvergence {
        what: "the stage to stage simulation",
        iterations: LIMIT,
    })
}

/// Key recovery targets for `meet`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Targets {
    pub light: usize,
    pub heavy: usize,
    pub light_recovery: f64,
    pub heavy_recovery: f64,
}

/// The light key recovered in the distillate and the heavy key in the bottoms.
pub fn recoveries(p: &Profile, s: &Setup, t: &Targets) -> (f64, f64) {
    let fed = |i: usize| s.feed * s.z[i] / s.z.iter().sum::<f64>();
    (p.d[t.light] / fed(t.light), p.b[t.heavy] / fed(t.heavy))
}

/// Find the reflux ratio and distillate flow that make a column of fixed stages meet both key
/// recoveries, by Newton's method on the two misses with a numerical Jacobian, the steps cut
/// back when they would leave the feasible range. Works on the energy balanced simulation.
pub fn meet(mix: &Mixture, start: &Setup, t: &Targets) -> Result<(Setup, Profile)> {
    let run = |r: f64, d: f64| -> Result<(Profile, (f64, f64))> {
        let s = Setup {
            reflux: r,
            distillate: d,
            ..start.clone()
        };
        let p = simulate_energy(mix, &s)?;
        let (a, b) = recoveries(&p, &s, t);
        Ok((p, (a - t.light_recovery, b - t.heavy_recovery)))
    };
    let (mut r, mut d) = (start.reflux, start.distillate);
    let (mut profile, mut miss) = run(r, d)?;
    for _ in 0..40 {
        if miss.0.abs() < 1e-5 && miss.1.abs() < 1e-5 {
            let s = Setup {
                reflux: r,
                distillate: d,
                ..start.clone()
            };
            return Ok((s, profile));
        }
        let hr = 1e-4 * r;
        let hd = 1e-5 * start.feed;
        let (_, mr) = run(r + hr, d)?;
        let (_, md) = run(r, d + hd)?;
        let j = [
            [(mr.0 - miss.0) / hr, (md.0 - miss.0) / hd],
            [(mr.1 - miss.1) / hr, (md.1 - miss.1) / hd],
        ];
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if det.abs() < 1e-14 {
            break;
        }
        let dr = -(miss.0 * j[1][1] - miss.1 * j[0][1]) / det;
        let dd = -(miss.1 * j[0][0] - miss.0 * j[1][0]) / det;
        // keep the reflux within a factor of two a step and the distillate inside the feed
        let mut k = 1.0f64;
        while r + k * dr <= 0.5 * r
            || r + k * dr > 2.0 * r
            || d + k * dd <= 0.0
            || d + k * dd >= start.feed
        {
            k *= 0.5;
            if k < 1e-4 {
                break;
            }
        }
        let next = run(r + k * dr, d + k * dd);
        match next {
            Ok((p, m)) => {
                r += k * dr;
                d += k * dd;
                profile = p;
                miss = m;
            }
            Err(_) => {
                // a step into a starved column: go half way and try again
                r += 0.5 * k * dr.max(0.0);
                let (p, m) = run(r, d)?;
                profile = p;
                miss = m;
            }
        }
    }
    Err(Error::spec(format!(
        "no reflux and distillate meet both recoveries with {} stages: add stages or relax them",
        start.stages
    )))
}

impl Setup {
    /// The column a design describes: its stages plus a total condenser, its feed stage
    /// moved down one for the condenser, its distillate and reflux, ideal stages and no side
    /// stream, with `p_drop` kPa lost per stage.
    pub fn from_design(
        col: &crate::spec::Column,
        d: &crate::design::Summary,
        p_drop: f64,
    ) -> Setup {
        Setup {
            stages: d.whole_stages() + 1,
            feed_stage: d.feed_stage + 1,
            feed: col.total_feed(),
            z: col.z(),
            q: d.q,
            distillate: d.distillate(),
            reflux: d.reflux,
            p_top: col.p,
            p_drop,
            murphree: 1.0,
            side: None,
        }
    }
}
