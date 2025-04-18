//! Physical properties of liquid and vapour mixtures at temperature.
//!
//! The library holds each property at one temperature; these move it to another:
//! - liquid density by the Rackett equation in Yamada and Gunn's form, with
//!   Z_RA = 0.29056 - 0.08775 omega, mixed by adding molar volumes;
//! - liquid viscosity by the Lewis and Squires chart, mu^-0.2661 rising linearly with
//!   temperature at 1/233 per kelvin (mu in mPa s), mixed on the log;
//! - surface tension by ((Tc - T)/(Tc - T0))^(11/9), mixed by mole fraction;
//! - vapour density from the ideal gas law.

use crate::component::Component;
use crate::units::GAS_CONSTANT;
use crate::vle::Mixture;

/// The temperature the library's liquid density and surface tension refer to, K.
const T_DENSITY: f64 = 293.15;
/// The temperature the library's viscosity refers to, K.
const T_VISCOSITY: f64 = 298.15;

/// Mean molar mass of a mixture, kg/kmol.
pub fn molar_mass(mix: &Mixture, z: &[f64]) -> f64 {
    mix.components
        .iter()
        .zip(z)
        .map(|(c, z)| c.molar_mass * z)
        .sum()
}

/// Liquid density of a pure component at `t` kelvin, kg/m3.
pub fn component_density(c: &Component, t: f64) -> f64 {
    let z_ra = 0.29056 - 0.08775 * c.omega;
    let tau = |t: f64| (1.0 - (t / c.tc).min(0.999_9)).powf(2.0 / 7.0);
    c.density * z_ra.powf(tau(T_DENSITY) - tau(t))
}

/// Liquid density of a mixture at `t` kelvin, kg/m3.
pub fn liquid_density(mix: &Mixture, x: &[f64], t: f64) -> f64 {
    let volume: f64 = mix
        .components
        .iter()
        .zip(x)
        .map(|(c, x)| x * c.molar_mass / component_density(c, t))
        .sum();
    molar_mass(mix, x) / volume
}

/// Vapour density of a mixture at `t` kelvin and `p` kPa, kg/m3.
pub fn vapour_density(mix: &Mixture, y: &[f64], t: f64, p: f64) -> f64 {
    p * molar_mass(mix, y) / (GAS_CONSTANT * t)
}

/// Liquid viscosity of a pure component at `t` kelvin, mPa s.
pub fn component_viscosity(c: &Component, t: f64) -> f64 {
    let base = c.viscosity.powf(-0.2661) + (t - T_VISCOSITY) / 233.0;
    // the chart is not meant for liquids pushed this far past their reference point
    base.max(0.05).powf(-1.0 / 0.2661)
}

/// Liquid viscosity of a mixture at `t` kelvin, mPa s.
pub fn liquid_viscosity(mix: &Mixture, x: &[f64], t: f64) -> f64 {
    mix.components
        .iter()
        .zip(x)
        .map(|(c, x)| x * component_viscosity(c, t).ln())
        .sum::<f64>()
        .exp()
}

/// Surface tension of a pure component at `t` kelvin, mN/m; zero at and above Tc.
pub fn component_surface_tension(c: &Component, t: f64) -> f64 {
    if t >= c.tc {
        return 0.0;
    }
    c.surface_tension * ((c.tc - t) / (c.tc - T_DENSITY)).powf(11.0 / 9.0)
}

/// Surface tension of a liquid mixture at `t` kelvin, mN/m.
pub fn surface_tension(mix: &Mixture, x: &[f64], t: f64) -> f64 {
    mix.components
        .iter()
        .zip(x)
        .map(|(c, x)| x * component_surface_tension(c, t))
        .sum()
}

/// Every property of a liquid and its vapour at one point of a column.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Phases {
    /// kg/m3
    pub rho_l: f64,
    pub rho_v: f64,
    /// kg/kmol
    pub m_l: f64,
    pub m_v: f64,
    /// mPa s
    pub mu_l: f64,
    /// mN/m
    pub sigma: f64,
}

/// Properties of liquid `x` and vapour `y` at `t` kelvin and `p` kPa.
pub fn phases(mix: &Mixture, x: &[f64], y: &[f64], t: f64, p: f64) -> Phases {
    Phases {
        rho_l: liquid_density(mix, x, t),
        rho_v: vapour_density(mix, y, t, p),
        m_l: molar_mass(mix, x),
        m_v: molar_mass(mix, y),
        mu_l: liquid_viscosity(mix, x, t),
        sigma: surface_tension(mix, x, t),
    }
}
