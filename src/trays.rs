//! Sieve tray sizing: flooding by Fair's correlation and the column diameter that keeps the
//! vapour a set fraction below it.
//!
//! The capacity factor at flood uses Lygren and Kister's curve through Fair's chart,
//! C_sb = 0.0105 + 8.127e-4 TS^0.755 exp(-1.463 F_LV^0.842), with TS the tray spacing in mm
//! and C_sb in m/s at a surface tension of 20 mN/m. The flooding velocity is on the net area
//! (the tower area less one downcomer).

use std::f64::consts::PI;

use crate::design::Summary;
use crate::error::{Error, Result};
use crate::props::{self, Phases};
use crate::spec::Column;

/// The vapour and liquid loads at one point of the column.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Load {
    /// kmol/h
    pub vapour: f64,
    pub liquid: f64,
    pub props: Phases,
}

impl Load {
    /// Vapour mass flow, kg/s.
    pub fn vapour_mass(&self) -> f64 {
        self.vapour * self.props.m_v / 3600.0
    }

    /// Liquid mass flow, kg/s.
    pub fn liquid_mass(&self) -> f64 {
        self.liquid * self.props.m_l / 3600.0
    }

    /// Vapour volumetric flow, m3/s.
    pub fn vapour_volume(&self) -> f64 {
        self.vapour_mass() / self.props.rho_v
    }

    /// Liquid volumetric flow, m3/s.
    pub fn liquid_volume(&self) -> f64 {
        self.liquid_mass() / self.props.rho_l
    }

    /// The flow parameter (L/V) sqrt(rho_V / rho_L) on a mass basis.
    pub fn flow_parameter(&self) -> f64 {
        self.liquid_mass() / self.vapour_mass() * (self.props.rho_v / self.props.rho_l).sqrt()
    }
}

/// The capacity factor at flood for a tray spacing in metres and a flow parameter, m/s.
pub fn csb_flood(spacing: f64, flv: f64) -> f64 {
    let ts = spacing * 1000.0;
    0.0105 + 8.127e-4 * ts.powf(0.755) * (-1.463 * flv.powf(0.842)).exp()
}

/// The downcomer share of the tower area: a tenth up to a flow parameter of 0.1, a fifth
/// from 1.0, and a straight line between.
pub fn downcomer_fraction(flv: f64) -> f64 {
    if flv <= 0.1 {
        0.1
    } else if flv >= 1.0 {
        0.2
    } else {
        0.1 + (flv - 0.1) / 9.0
    }
}

/// The flooding velocity on the net area, m/s, corrected for surface tension and foaming.
pub fn flood_velocity(load: &Load, spacing: f64, system_factor: f64) -> f64 {
    let c = csb_flood(spacing, load.flow_parameter()) * (load.props.sigma / 20.0).powf(0.2);
    let rho = &load.props;
    system_factor * c * ((rho.rho_l - rho.rho_v) / rho.rho_v).sqrt()
}

/// How a tray section was sized.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sizing {
    pub flow_parameter: f64,
    /// Capacity factor at flood, m/s, before the surface tension correction.
    pub csb: f64,
    /// Flooding velocity on the net area, m/s.
    pub u_flood: f64,
    pub downcomer_fraction: f64,
    /// Net and tower areas, m2.
    pub net_area: f64,
    pub area: f64,
    /// Tower diameter, m.
    pub diameter: f64,
}

/// Size a section to run at `flood_fraction` of flood.
pub fn size(load: &Load, spacing: f64, flood_fraction: f64, system_factor: f64) -> Result<Sizing> {
    if !(flood_fraction > 0.0 && flood_fraction < 1.0) {
        return Err(Error::spec("design to a fraction of flood between 0 and 1"));
    }
    if !(0.15..=1.2).contains(&spacing) {
        return Err(Error::range(format!(
            "a tray spacing of {spacing} m is outside the 0.15 to 1.2 m the flooding chart covers"
        )));
    }
    if !(system_factor > 0.0 && system_factor <= 1.0) {
        return Err(Error::spec(
            "a system (foaming) factor lies above 0 and at most 1",
        ));
    }
    let flv = load.flow_parameter();
    let u_flood = flood_velocity(load, spacing, system_factor);
    let net_area = load.vapour_volume() / (flood_fraction * u_flood);
    let ad = downcomer_fraction(flv);
    let area = net_area / (1.0 - ad);
    Ok(Sizing {
        flow_parameter: flv,
        csb: csb_flood(spacing, flv),
        u_flood,
        downcomer_fraction: ad,
        net_area,
        area,
        diameter: (4.0 * area / PI).sqrt(),
    })
}

/// The fraction of flood a section runs at in a tower of the given diameter.
pub fn percent_flood(load: &Load, spacing: f64, diameter: f64, system_factor: f64) -> f64 {
    let ad = downcomer_fraction(load.flow_parameter());
    let net = PI * diameter * diameter / 4.0 * (1.0 - ad);
    load.vapour_volume() / net / flood_velocity(load, spacing, system_factor)
}

/// Round a diameter up to what a fabricator rolls: 50 mm steps to 1.5 m, then 100 mm.
pub fn standard_diameter(d: f64) -> f64 {
    let step = if d <= 1.5 { 0.05 } else { 0.1 };
    ((d / step) - 1e-9).ceil() * step
}

/// Loads at the top tray and at the bottom tray of a designed column.
///
/// At the top the vapour has the distillate composition at its dew point and the liquid is
/// the reflux at its bubble point; at the bottom the liquid has the bottoms composition and
/// the vapour is the boilup in equilibrium with it.
pub fn loads(col: &Column, d: &Summary) -> Result<(Load, Load)> {
    let xd = crate::numeric::normalise(&d.d)?;
    let xb = crate::numeric::normalise(&d.b)?;
    let top = col.mix.dew_t(&xd, col.p)?;
    let bottom = col.mix.bubble_t(&xb, col.p)?;
    let top_props = props::phases(&col.mix, &top.x, &xd, top.t, col.p);
    let bottom_props = props::phases(&col.mix, &xb, &bottom.y, bottom.t, col.p);
    Ok((
        Load {
            vapour: d.v,
            liquid: d.l,
            props: top_props,
        },
        Load {
            vapour: d.v_strip,
            liquid: d.l_strip,
            props: bottom_props,
        },
    ))
}

/// The layout of one sieve tray.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Layout {
    /// Tower diameter, m.
    pub diameter: f64,
    /// Tray spacing, m.
    pub spacing: f64,
    /// Downcomer share of the tower area.
    pub downcomer_fraction: f64,
    /// Outlet weir height, m.
    pub weir_height: f64,
    /// Hole diameter, m.
    pub hole_diameter: f64,
    /// Plate thickness, m.
    pub plate_thickness: f64,
    /// Hole area as a share of the active area.
    pub hole_fraction: f64,
}

impl Layout {
    /// A common starting layout: 50 mm weirs, 5 mm holes in 3 mm plate, holes a tenth of the
    /// active area.
    pub fn standard(diameter: f64, spacing: f64, downcomer_fraction: f64) -> Self {
        Layout {
            diameter,
            spacing,
            downcomer_fraction,
            weir_height: 0.05,
            hole_diameter: 0.005,
            plate_thickness: 0.003,
            hole_fraction: 0.1,
        }
    }

    /// Tower cross section, m2.
    pub fn area(&self) -> f64 {
        PI * self.diameter * self.diameter / 4.0
    }

    /// One downcomer, m2.
    pub fn downcomer_area(&self) -> f64 {
        self.downcomer_fraction * self.area()
    }

    /// Area open to vapour above the tray, the tower less one downcomer, m2.
    pub fn net_area(&self) -> f64 {
        self.area() - self.downcomer_area()
    }

    /// Bubbling area, the tower less the downcomer and the seal area opposite, m2.
    pub fn active_area(&self) -> f64 {
        self.area() - 2.0 * self.downcomer_area()
    }

    /// Total hole area, m2.
    pub fn hole_area(&self) -> f64 {
        self.hole_fraction * self.active_area()
    }

    /// The angle the downcomer chord subtends at the tower centre, radians.
    pub fn chord_angle(&self) -> f64 {
        // segment area over circle area is (theta - sin theta) / (2 pi)
        let f = self.downcomer_fraction;
        crate::numeric::brent(
            "weir chord",
            |t| (t - t.sin()) / (2.0 * PI) - f,
            1e-6,
            PI,
            1e-12,
        )
        .unwrap_or(PI)
    }

    /// Outlet weir length, m: the chord that cuts off the downcomer.
    pub fn weir_length(&self) -> f64 {
        self.diameter * (self.chord_angle() / 2.0).sin()
    }

    /// Check the layout makes geometric sense.
    pub fn validate(&self) -> Result<()> {
        let ok = self.diameter > 0.0
            && (0.05..=0.4).contains(&self.downcomer_fraction)
            && self.weir_height > 0.0
            && self.weir_height < self.spacing / 2.0
            && self.hole_diameter > 0.0
            && self.plate_thickness > 0.0
            && (0.04..=0.2).contains(&self.hole_fraction);
        if ok {
            Ok(())
        } else {
            Err(Error::spec(
                "a tray layout needs a positive diameter, a downcomer of 5 to 40% of the area, \
                 a weir below half the spacing and holes of 4 to 20% of the active area",
            ))
        }
    }
}

/// Height of liquid crest over the outlet weir by the Francis formula, m.
pub fn weir_crest(liquid_mass: f64, rho_l: f64, weir_length: f64) -> f64 {
    750.0 * (liquid_mass / (rho_l * weir_length)).powf(2.0 / 3.0) / 1000.0
}

/// Eduljee's weep point constant for a clear liquid height (weir plus crest) in metres: a
/// curve through the chart as reproduced in Sinnott, rising from 28 toward 31.5.
pub fn weep_constant(clear_liquid: f64) -> f64 {
    31.5 - 3.6 * (-0.022 * clear_liquid * 1000.0).exp()
}

/// The hole velocity below which a tray weeps, m/s.
pub fn weep_velocity(layout: &Layout, liquid_mass: f64, rho_l: f64, rho_v: f64) -> f64 {
    let how = weir_crest(liquid_mass, rho_l, layout.weir_length());
    let k2 = weep_constant(layout.weir_height + how);
    (k2 - 0.90 * (25.4 - layout.hole_diameter * 1000.0)) / rho_v.sqrt()
}

/// The weeping check at a turndown: the share of the design loads the tray must still run at.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Weeping {
    /// Hole velocity at turndown, m/s.
    pub hole_velocity: f64,
    /// Hole velocity below which the tray weeps, m/s.
    pub weep_velocity: f64,
}

impl Weeping {
    pub fn weeps(&self) -> bool {
        self.hole_velocity < self.weep_velocity
    }
}

/// Weeping at `turndown` times the design loads.
pub fn weeping(layout: &Layout, load: &Load, turndown: f64) -> Weeping {
    let lw = load.liquid_mass() * turndown;
    Weeping {
        hole_velocity: load.vapour_volume() * turndown / layout.hole_area(),
        weep_velocity: weep_velocity(layout, lw, load.props.rho_l, load.props.rho_v),
    }
}
