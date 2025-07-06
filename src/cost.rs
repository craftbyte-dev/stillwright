//! What a column costs to build and to run.
//!
//! The shell is sized by the ASME Section VIII cylinder formula, t = P R / (S E - 0.6 P),
//! plus a corrosion allowance, with a design pressure the larger of 10% and 170 kPa above the
//! operating pressure and a floor on the plate a shop can roll. Its mass with two 2:1
//! elliptical heads (about 1.09 D^2 of plate each) sets the vessel cost; trays, condenser and
//! reboiler are priced by area. All prices are in one currency of the user's choosing, and
//! the capital is spread over the years by a capital charge.

use std::f64::consts::PI;

use crate::design::Summary;
use crate::efficiency::{self, Allowances};
use crate::error::{Error, Result};
use crate::spec::Column;
use crate::trays;
use crate::units::ATMOSPHERE;
use crate::utilities::{self, Prices};

/// Material, fabrication and utility rates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rates {
    /// Allowable stress of the shell plate, kPa.
    pub stress: f64,
    /// Weld joint efficiency.
    pub joint: f64,
    /// Corrosion allowance, m.
    pub corrosion: f64,
    /// Installed price of a kilogram of fabricated vessel.
    pub vessel: f64,
    /// Installed price of a square metre of tray.
    pub tray: f64,
    /// Installed price of a square metre of exchanger surface.
    pub exchanger: f64,
    /// Overall heat transfer coefficients of the condenser and reboiler, kW/(m2 K).
    pub u_condenser: f64,
    pub u_reboiler: f64,
    /// Fraction of the capital charged each year.
    pub capital_charge: f64,
    pub prices: Prices,
}

impl Default for Rates {
    fn default() -> Self {
        Rates {
            stress: 137_900.0,
            joint: 0.85,
            corrosion: 0.003,
            vessel: 12.0,
            tray: 1500.0,
            exchanger: 600.0,
            u_condenser: 0.75,
            u_reboiler: 0.9,
            capital_charge: 0.2,
            prices: Prices::default(),
        }
    }
}

/// The pressure shell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Vessel {
    /// Design pressure, kPa gauge.
    pub design_pressure: f64,
    /// Wall thickness, m.
    pub thickness: f64,
    /// Mass of shell and heads, kg.
    pub mass: f64,
}

/// The thinnest plate worth rolling for a tower of diameter `d`, m.
pub fn minimum_plate(d: f64) -> f64 {
    if d <= 1.2 {
        0.006
    } else if d <= 2.4 {
        0.008
    } else {
        0.010
    }
}

/// Size the shell of a tower of diameter `d` and tangent height `h` running at `p` kPa
/// absolute.
pub fn vessel(d: f64, h: f64, p: f64, rates: &Rates) -> Result<Vessel> {
    if !(d > 0.0 && h > 0.0 && p > 0.0) {
        return Err(Error::spec(
            "a vessel needs a positive diameter, height and pressure",
        ));
    }
    let gauge = (p - ATMOSPHERE).max(0.0);
    let design_pressure = (gauge * 1.1).max(gauge + 170.0);
    let r = d / 2.0;
    let pressure_wall = design_pressure * r / (rates.stress * rates.joint - 0.6 * design_pressure)
        + rates.corrosion;
    let thickness = pressure_wall.max(minimum_plate(d));
    let plate = PI * d * h + 2.0 * 1.09 * d * d;
    Ok(Vessel {
        design_pressure,
        thickness,
        mass: plate * thickness * 7850.0,
    })
}

/// A costed design.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Costing {
    pub vessel: Vessel,
    pub diameter: f64,
    pub height: f64,
    pub trays: usize,
    /// Exchanger areas, m2.
    pub condenser_area: f64,
    pub reboiler_area: f64,
    /// Installed capital: shell, trays, exchangers and the total.
    pub shell_cost: f64,
    pub tray_cost: f64,
    pub exchanger_cost: f64,
    pub capital: f64,
    /// Yearly cost of capital, of utilities and both together.
    pub capital_per_year: f64,
    pub energy_per_year: f64,
    pub total_per_year: f64,
}

/// Cost a designed column with sieve trays at 600 mm spacing and 80% of flood.
pub fn cost(col: &Column, d: &Summary, rates: &Rates) -> Result<Costing> {
    let spacing = col.trays.spacing;
    let (top, bottom) = trays::loads(col, d)?;
    let a = trays::size(&top, spacing, col.trays.flood, col.trays.system_factor)?;
    let b = trays::size(&bottom, spacing, col.trays.flood, col.trays.system_factor)?;
    let diameter = trays::standard_diameter(a.diameter.max(b.diameter));
    let e = match col.trays.efficiency {
        Some(e) => e,
        None => efficiency::oconnell(col, d)?.overall,
    };
    let h = efficiency::height(
        d.shell_stages(),
        d.shell_feed_stage(),
        e,
        spacing,
        Allowances::default(),
    )?;
    let shell = vessel(diameter, h.height, col.p, rates)?;
    let tray_area = PI * diameter * diameter / 4.0;
    let u = utilities::draw(&d.duties, rates.prices)?;
    let water_out = rates.prices.water_in + rates.prices.water_rise;
    let hot = d.duties.t_condenser_out;
    let (dt1, dt2) = (hot - rates.prices.water_in, hot - water_out);
    let lmtd = if dt2 <= 0.0 {
        return Err(Error::spec(
            "the cooling water warms past the condensing temperature",
        ));
    } else if (dt1 - dt2).abs() < 1e-9 {
        dt1
    } else {
        (dt1 - dt2) / (dt1 / dt2).ln()
    };
    let condenser_area = d.duties.condenser / (rates.u_condenser * lmtd);
    let steam_t = u
        .steam_level
        .map(|l| l.temperature())
        .unwrap_or(d.duties.t_reboiler + rates.prices.approach);
    let reboiler_area = d.duties.reboiler / (rates.u_reboiler * (steam_t - d.duties.t_reboiler));
    let shell_cost = shell.mass * rates.vessel;
    let tray_cost = h.trays as f64 * tray_area * rates.tray;
    let exchanger_cost = (condenser_area + reboiler_area) * rates.exchanger;
    let capital = shell_cost + tray_cost + exchanger_cost;
    let capital_per_year = capital * rates.capital_charge;
    Ok(Costing {
        vessel: shell,
        diameter,
        height: h.height,
        trays: h.trays,
        condenser_area,
        reboiler_area,
        shell_cost,
        tray_cost,
        exchanger_cost,
        capital,
        capital_per_year,
        energy_per_year: u.cost,
        total_per_year: capital_per_year + u.cost,
    })
}

/// One reflux in an optimisation sweep.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Trial {
    /// Reflux as a multiple of the minimum, and the ratio itself.
    pub times_minimum: f64,
    pub reflux: f64,
    pub costing: Costing,
}

/// The sweep and the multiple of the minimum reflux that costs least per year.
#[derive(Debug, Clone, PartialEq)]
pub struct Optimum {
    pub trials: Vec<Trial>,
    /// Index of the cheapest trial.
    pub best: usize,
    /// The cheapest multiple, refined by a parabola through the cheapest trial and its
    /// neighbours.
    pub refined: f64,
}

/// Cost the column at `steps` multiples of the minimum reflux from `from` to `to`.
pub fn optimise(col: &Column, rates: &Rates, from: f64, to: f64, steps: usize) -> Result<Optimum> {
    if !(from > 1.0 && to > from) || steps < 3 {
        return Err(Error::spec(
            "sweep the reflux from above the minimum to a larger multiple in three steps or more",
        ));
    }
    let mut trials = Vec::with_capacity(steps);
    for i in 0..steps {
        let k = from + (to - from) * i as f64 / (steps - 1) as f64;
        let c = Column {
            reflux: crate::spec::Reflux::TimesMinimum(k),
            ..col.clone()
        };
        let d = crate::design::run(&c)?;
        trials.push(Trial {
            times_minimum: k,
            reflux: d.reflux,
            costing: cost(&c, &d, rates)?,
        });
    }
    let best = (0..trials.len())
        .min_by(|&a, &b| {
            trials[a]
                .costing
                .total_per_year
                .total_cmp(&trials[b].costing.total_per_year)
        })
        .unwrap_or(0);
    let refined = if best == 0 || best + 1 == trials.len() {
        trials[best].times_minimum
    } else {
        let (x0, x1, x2) = (
            trials[best - 1].times_minimum,
            trials[best].times_minimum,
            trials[best + 1].times_minimum,
        );
        let (y0, y1, y2) = (
            trials[best - 1].costing.total_per_year,
            trials[best].costing.total_per_year,
            trials[best + 1].costing.total_per_year,
        );
        let den = (x0 - x1) * (x0 - x2) * (x1 - x2);
        let a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den;
        let b = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / den;
        if a > 0.0 {
            (-b / (2.0 * a)).clamp(x0, x2)
        } else {
            x1
        }
    };
    Ok(Optimum {
        trials,
        best,
        refined,
    })
}
