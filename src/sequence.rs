//! Choosing the order in which a train of columns splits a multicomponent feed.
//!
//! With n components there are many ways to take them apart one cut at a time: the direct
//! sequence takes the lightest off first, the indirect the heaviest, and the rest mix the two.
//! Each column here is a sharp split between neighbours in boiling order, fed as a saturated
//! liquid, run at the pressure that condenses its distillate against cooling water (never
//! below one atmosphere), and costed by its vapour at 1.3 times Underwood's minimum reflux.
//! The total vapour of a sequence stands for both its energy and its size, which is the usual
//! first screen.

use crate::component::Component;
use crate::error::{Error, Result};
use crate::pressure;
use crate::shortcut::{self, Keys};
use crate::units::ATMOSPHERE;
use crate::vle::Mixture;

/// One column of a sequence.
#[derive(Debug, Clone, PartialEq)]
pub struct Cut {
    /// Components overhead and in the bottoms, as indices into the feed.
    pub overhead: Vec<usize>,
    pub bottoms: Vec<usize>,
    /// Operating pressure, kPa.
    pub pressure: f64,
    /// Minimum reflux and the vapour at 1.3 times it, kmol/h.
    pub reflux_min: f64,
    pub vapour: f64,
}

/// A whole sequence of cuts and its total vapour.
#[derive(Debug, Clone, PartialEq)]
pub struct Sequence {
    pub cuts: Vec<Cut>,
    pub vapour: f64,
}

/// Recoveries of the keys in every cut.
const RECOVERY: f64 = 0.995;
/// Working reflux as a multiple of the minimum.
const FACTOR: f64 = 1.3;
/// The most components a sequence is worked out for: past this the count of sequences grows
/// too fast to be worth listing.
pub const MAX_COMPONENTS: usize = 6;

/// Every way of cutting `group` (indices in boiling order) into single components, each as a
/// list of (overhead, bottoms) pairs.
pub fn orders(group: &[usize]) -> Vec<Vec<(Vec<usize>, Vec<usize>)>> {
    if group.len() < 2 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for k in 1..group.len() {
        let (top, bottom) = group.split_at(k);
        for a in orders(top) {
            for b in orders(bottom) {
                let mut seq = vec![(top.to_vec(), bottom.to_vec())];
                seq.extend(a.iter().cloned());
                seq.extend(b.iter().cloned());
                out.push(seq);
            }
        }
    }
    out
}

/// Cost one sharp split of the components in `overhead` from those in `bottoms`.
fn cut(comps: &[Component], flows: &[f64], overhead: &[usize], bottoms: &[usize]) -> Result<Cut> {
    let members: Vec<usize> = overhead.iter().chain(bottoms).copied().collect();
    let sub: Vec<Component> = members.iter().map(|&i| comps[i].clone()).collect();
    let mix = Mixture::with_builtin(sub);
    let feed: Vec<f64> = members.iter().map(|&i| flows[i]).collect();
    let n_top = overhead.len();
    let total: f64 = feed[..n_top].iter().sum();
    let xd: Vec<f64> = (0..members.len())
        .map(|j| if j < n_top { feed[j] / total } else { 0.0 })
        .collect();
    let p = pressure::condensing_pressure(&mix, &xd, 273.15 + 40.0)?.max(ATMOSPHERE);
    let keys = Keys {
        light: n_top - 1,
        heavy: n_top,
        light_recovery: RECOVERY,
        heavy_recovery: RECOVERY,
    };
    let s = shortcut::design(&mix, &feed, p, 1.0, keys, |r| FACTOR * r)?;
    let d: f64 = s.split.d.iter().sum();
    Ok(Cut {
        overhead: overhead.to_vec(),
        bottoms: bottoms.to_vec(),
        pressure: p,
        reflux_min: s.underwood.reflux_min,
        vapour: (s.reflux + 1.0) * d,
    })
}

/// Every sequence for a feed, cheapest first.
pub fn rank(comps: &[Component], flows: &[f64]) -> Result<Vec<Sequence>> {
    if comps.len() < 3 || comps.len() > MAX_COMPONENTS {
        return Err(Error::spec(format!(
            "sequences are worked out for 3 to {MAX_COMPONENTS} components"
        )));
    }
    if flows.len() != comps.len() || flows.iter().any(|f| !(f.is_finite() && *f > 0.0)) {
        return Err(Error::spec("every component needs a positive feed flow"));
    }
    let mut order: Vec<usize> = (0..comps.len()).collect();
    order.sort_by(|&a, &b| {
        comps[a]
            .normal_boiling_point()
            .total_cmp(&comps[b].normal_boiling_point())
    });
    let mut seen: std::collections::HashMap<(Vec<usize>, Vec<usize>), Cut> = Default::default();
    let mut out = Vec::new();
    for plan in orders(&order) {
        let mut cuts = Vec::with_capacity(plan.len());
        for (top, bottom) in plan {
            let key = (top.clone(), bottom.clone());
            let c = match seen.get(&key) {
                Some(c) => c.clone(),
                None => {
                    let c = cut(comps, flows, &top, &bottom)?;
                    seen.insert(key, c.clone());
                    c
                }
            };
            cuts.push(c);
        }
        let vapour = cuts.iter().map(|c| c.vapour).sum();
        out.push(Sequence { cuts, vapour });
    }
    out.sort_by(|a, b| a.vapour.total_cmp(&b.vapour));
    Ok(out)
}
