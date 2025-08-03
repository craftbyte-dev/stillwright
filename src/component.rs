//! Pure component data: the built in library and the Antoine vapour pressure equation.
//!
//! Antoine constants are in the common form log10(P / mmHg) = A - B / (T / C + C), with the
//! range of temperatures (in Celsius) they were fitted over. The other properties are single
//! values at or near room temperature and are used only where the correlations that need them
//! are themselves that coarse (tray hydraulics, efficiency, enthalpy balances).

use crate::error::{Error, Result};
use crate::units::{ATMOSPHERE, ZERO_CELSIUS};

/// Antoine constants in log10 mmHg and Celsius.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Antoine {
    pub a: f64,
    pub b: f64,
    pub c: f64,
    /// Lowest temperature of the fit, Celsius.
    pub t_min: f64,
    /// Highest temperature of the fit, Celsius.
    pub t_max: f64,
}

const MMHG: f64 = ATMOSPHERE / 760.0;

impl Antoine {
    /// Vapour pressure in kPa at a temperature in kelvin.
    pub fn pressure(&self, t: f64) -> f64 {
        let tc = t - ZERO_CELSIUS;
        10f64.powf(self.a - self.b / (tc + self.c)) * MMHG
    }

    /// The temperature in kelvin at which the vapour pressure is `p` kPa.
    pub fn temperature(&self, p: f64) -> f64 {
        self.b / (self.a - (p / MMHG).log10()) - self.c + ZERO_CELSIUS
    }

    /// d ln P / dT at a temperature in kelvin, used by Newton steps on bubble points.
    pub fn dlnp_dt(&self, t: f64) -> f64 {
        let tc = t - ZERO_CELSIUS;
        self.b * std::f64::consts::LN_10 / (tc + self.c).powi(2)
    }

    /// True when a temperature in kelvin lies inside the fitted range, with a degree of slack.
    pub fn covers(&self, t: f64) -> bool {
        let tc = t - ZERO_CELSIUS;
        tc >= self.t_min - 1.0 && tc <= self.t_max + 1.0
    }
}

/// One pure component.
#[derive(Debug, Clone, PartialEq)]
pub struct Component {
    pub name: String,
    pub formula: String,
    /// kg/kmol
    pub molar_mass: f64,
    pub antoine: Antoine,
    /// A second fit for the range above the first one's, where the library has one.
    pub antoine_high: Option<Antoine>,
    /// Critical temperature, K.
    pub tc: f64,
    /// Critical pressure, kPa.
    pub pc: f64,
    /// Acentric factor.
    pub omega: f64,
    /// Heat of vaporisation at the normal boiling point, kJ/kmol.
    pub hvap: f64,
    /// Liquid heat capacity near 25 C, kJ/(kmol K).
    pub cp_liquid: f64,
    /// Ideal gas heat capacity near 25 C, kJ/(kmol K).
    pub cp_vapour: f64,
    /// Liquid density near 20 C, kg/m3.
    pub density: f64,
    /// Liquid viscosity near 25 C, mPa s.
    pub viscosity: f64,
    /// Surface tension near 20 C, mN/m.
    pub surface_tension: f64,
}

impl Component {
    /// Vapour pressure in kPa at `t` kelvin.
    pub fn psat(&self, t: f64) -> f64 {
        match self.antoine_high {
            None => self.antoine.pressure(t),
            Some(high) => {
                // blend the logarithms over ten kelvin about the join so the curve and its
                // slope stay smooth for the root finders
                let join = self.antoine.t_max + ZERO_CELSIUS;
                let w = ((t - (join - 5.0)) / 10.0).clamp(0.0, 1.0);
                if w == 0.0 {
                    self.antoine.pressure(t)
                } else if w == 1.0 {
                    high.pressure(t)
                } else {
                    ((1.0 - w) * self.antoine.pressure(t).ln() + w * high.pressure(t).ln()).exp()
                }
            }
        }
    }

    /// Saturation temperature in kelvin at `p` kPa.
    pub fn tsat(&self, p: f64) -> f64 {
        let low = self.antoine.temperature(p);
        match self.antoine_high {
            None => low,
            Some(high) => {
                let join = self.antoine.t_max + ZERO_CELSIUS;
                if low <= join - 5.0 {
                    return low;
                }
                let guess = high.temperature(p);
                if guess >= join + 5.0 {
                    return guess;
                }
                crate::numeric::brent(
                    "saturation temperature",
                    |t| self.psat(t).ln() - p.ln(),
                    join - 10.0,
                    join + 10.0,
                    1e-10,
                )
                .unwrap_or(guess)
            }
        }
    }

    /// True when a temperature in kelvin lies inside either vapour pressure fit.
    pub fn covers(&self, t: f64) -> bool {
        self.antoine.covers(t) || self.antoine_high.is_some_and(|h| h.covers(t))
    }

    /// The highest temperature any vapour pressure fit reaches, Celsius.
    pub fn fitted_to(&self) -> f64 {
        self.antoine_high.map_or(self.antoine.t_max, |h| h.t_max)
    }

    /// Normal boiling point in kelvin.
    pub fn normal_boiling_point(&self) -> f64 {
        self.tsat(ATMOSPHERE)
    }

    /// Heat of vaporisation at `t` kelvin by the Watson relation, kJ/kmol; zero above Tc.
    pub fn hvap_at(&self, t: f64) -> f64 {
        let tb = self.normal_boiling_point();
        if t >= self.tc {
            return 0.0;
        }
        self.hvap * ((self.tc - t) / (self.tc - tb)).powf(0.38)
    }
}

/// One row of the built in table: name, formula, aliases, molar mass, Antoine A B C, range,
/// Tc K, Pc bar, omega, hvap kJ/mol, cp liquid and vapour J/(mol K), density, viscosity,
/// surface tension.
type Row = (
    &'static str,
    &'static str,
    &'static [&'static str],
    f64,
    [f64; 5],
    [f64; 3],
    f64,
    [f64; 2],
    [f64; 3],
);

#[rustfmt::skip]
const TABLE: &[Row] = &[
    ("water", "H2O", &["h2o"], 18.015,
        [8.07131, 1730.63, 233.426, 1.0, 100.0], [647.1, 220.64, 0.345], 40.66, [75.3, 33.6], [998.0, 0.890, 72.8]),
    ("methanol", "CH4O", &["meoh", "methyl alcohol"], 32.042,
        [8.08097, 1582.271, 239.726, 15.0, 84.0], [512.6, 80.97, 0.565], 35.21, [81.1, 44.1], [792.0, 0.544, 22.6]),
    ("ethanol", "C2H6O", &["etoh", "ethyl alcohol"], 46.069,
        [8.20417, 1642.89, 230.3, -57.0, 80.0], [513.9, 61.48, 0.645], 38.56, [112.3, 65.6], [789.0, 1.074, 22.3]),
    ("1-propanol", "C3H8O", &["propanol", "n-propanol"], 60.096,
        [7.84767, 1499.21, 204.64, 2.0, 120.0], [536.8, 51.69, 0.622], 41.44, [143.8, 85.6], [803.0, 1.945, 23.7]),
    ("isopropanol", "C3H8O", &["ipa", "2-propanol"], 60.096,
        [8.11778, 1580.92, 219.61, 0.0, 101.0], [508.3, 47.62, 0.665], 39.85, [155.0, 89.3], [786.0, 2.04, 23.0]),
    ("1-butanol", "C4H10O", &["butanol", "n-butanol"], 74.123,
        [7.4768, 1362.39, 178.77, 15.0, 131.0], [563.1, 44.23, 0.593], 43.29, [177.0, 108.4], [810.0, 2.54, 24.6]),
    ("acetone", "C3H6O", &["propanone"], 58.08,
        [7.11714, 1210.595, 229.664, -13.0, 55.0], [508.2, 47.01, 0.307], 29.1, [125.5, 74.5], [784.0, 0.306, 23.7]),
    ("ethyl acetate", "C4H8O2", &["etac", "ethylacetate"], 88.106,
        [7.10179, 1244.95, 217.88, 15.0, 76.0], [523.3, 38.8, 0.366], 31.94, [170.0, 113.6], [902.0, 0.423, 23.9]),
    ("acetic acid", "C2H4O2", &["ethanoic acid"], 60.052,
        [7.38782, 1533.313, 222.309, 17.0, 118.0], [591.95, 57.86, 0.467], 23.7, [123.1, 66.5], [1049.0, 1.056, 27.6]),
    ("diethyl ether", "C4H10O", &["ether"], 74.123,
        [6.92032, 1064.07, 228.8, -60.0, 20.0], [466.7, 36.4, 0.281], 26.52, [172.5, 119.5], [713.0, 0.224, 17.0]),
    ("chloroform", "CHCl3", &["trichloromethane"], 119.38,
        [6.95465, 1170.966, 226.232, -10.0, 60.0], [536.4, 54.72, 0.222], 29.24, [114.2, 65.7], [1489.0, 0.537, 27.2]),
    ("propane", "C3H8", &["c3", "nc3"], 44.097,
        [6.80398, 803.81, 246.99, -108.0, -25.0], [369.8, 42.48, 0.152], 19.04, [98.0, 73.6], [493.0, 0.10, 7.0]),
    ("n-butane", "C4H10", &["butane", "nc4"], 58.123,
        [6.80896, 935.86, 238.73, -78.0, 19.0], [425.1, 37.96, 0.2], 22.44, [140.9, 98.5], [579.0, 0.16, 12.5]),
    ("n-pentane", "C5H12", &["pentane", "nc5"], 72.15,
        [6.87632, 1075.78, 233.205, -50.0, 58.0], [469.7, 33.7, 0.252], 25.79, [167.2, 120.1], [626.0, 0.224, 16.0]),
    ("isopentane", "C5H12", &["ic5", "2-methylbutane"], 72.15,
        [6.78967, 1020.012, 233.097, -57.0, 49.0], [460.4, 33.8, 0.227], 24.69, [164.8, 118.8], [620.0, 0.214, 15.0]),
    ("n-hexane", "C6H14", &["hexane", "nc6"], 86.177,
        [6.87601, 1171.17, 224.41, -25.0, 92.0], [507.6, 30.25, 0.301], 28.85, [195.6, 143.1], [659.0, 0.300, 18.4]),
    ("cyclohexane", "C6H12", &["chx"], 84.161,
        [6.8413, 1201.53, 222.65, 20.0, 81.0], [553.6, 40.73, 0.211], 29.97, [156.0, 106.3], [779.0, 0.894, 25.0]),
    ("n-heptane", "C7H16", &["heptane", "nc7"], 100.204,
        [6.89677, 1264.9, 216.54, -2.0, 124.0], [540.2, 27.4, 0.35], 31.77, [224.7, 165.2], [684.0, 0.387, 20.1]),
    ("n-octane", "C8H18", &["octane", "nc8"], 114.231,
        [6.91868, 1351.99, 209.15, 19.0, 152.0], [568.7, 24.9, 0.399], 34.41, [254.6, 188.9], [703.0, 0.508, 21.6]),
    ("benzene", "C6H6", &["bz"], 78.114,
        [6.90565, 1211.033, 220.79, 8.0, 103.0], [562.2, 48.98, 0.21], 30.72, [136.0, 82.4], [877.0, 0.604, 28.9]),
    ("toluene", "C7H8", &["tol", "methylbenzene"], 92.141,
        [6.95464, 1344.8, 219.482, 6.0, 137.0], [591.75, 41.08, 0.264], 33.18, [157.0, 103.7], [867.0, 0.560, 28.4]),
    ("ethylbenzene", "C8H10", &["eb"], 106.167,
        [6.95719, 1424.255, 213.21, 26.0, 164.0], [617.2, 36.06, 0.303], 35.57, [183.2, 128.4], [867.0, 0.631, 29.2]),
    ("p-xylene", "C8H10", &["pxylene", "px"], 106.167,
        [6.99052, 1453.43, 215.31, 27.0, 166.0], [616.2, 35.11, 0.322], 35.67, [181.7, 126.9], [861.0, 0.603, 28.3]),
    ("o-xylene", "C8H10", &["oxylene", "ox"], 106.167,
        [6.99891, 1474.68, 213.69, 32.0, 172.0], [630.3, 37.32, 0.31], 36.24, [187.7, 133.3], [880.0, 0.760, 30.1]),
    ("styrene", "C8H8", &["vinylbenzene"], 104.152,
        [7.14016, 1574.51, 224.09, 30.0, 145.0], [636.0, 38.4, 0.297], 38.7, [182.0, 122.1], [906.0, 0.695, 32.0]),
];

/// Second Antoine fits, for the components that have one, above the range of the first.
#[rustfmt::skip]
const HIGH_RANGE: &[(&str, [f64; 5])] = &[
    ("water", [8.14019, 1810.94, 244.485, 100.0, 374.0]),
];

fn from_row(row: &Row) -> Component {
    let (name, formula, _, mw, a, crit, hvap, cp, liq) = *row;
    let antoine_high = HIGH_RANGE.iter().find(|h| h.0 == name).map(|h| Antoine {
        a: h.1[0],
        b: h.1[1],
        c: h.1[2],
        t_min: h.1[3],
        t_max: h.1[4],
    });
    Component {
        name: name.to_string(),
        formula: formula.to_string(),
        molar_mass: mw,
        antoine: Antoine {
            a: a[0],
            b: a[1],
            c: a[2],
            t_min: a[3],
            t_max: a[4],
        },
        antoine_high,
        tc: crit[0],
        pc: crit[1] * 100.0,
        omega: crit[2],
        hvap: hvap * 1000.0,
        cp_liquid: cp[0],
        cp_vapour: cp[1],
        density: liq[0],
        viscosity: liq[1],
        surface_tension: liq[2],
    }
}

fn simplify(name: &str) -> String {
    name.trim()
        .to_ascii_lowercase()
        .chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .collect()
}

/// Every component in the built in library, lightest boiling first.
pub fn library() -> Vec<Component> {
    let mut all: Vec<Component> = TABLE.iter().map(from_row).collect();
    all.sort_by(|a, b| {
        a.normal_boiling_point()
            .total_cmp(&b.normal_boiling_point())
    });
    all
}

/// The library's components whose normal boiling points lie between two temperatures in
/// kelvin, either way round, lightest first; all of them for `None`.
pub fn boiling_between(range: Option<(f64, f64)>) -> Vec<Component> {
    let all = library();
    match range {
        None => all,
        Some((a, b)) => {
            let (lo, hi) = (a.min(b), a.max(b));
            all.into_iter()
                .filter(|c| (lo..=hi).contains(&c.normal_boiling_point()))
                .collect()
        }
    }
}

/// Look a component up by name, formula is not used since isomers share one; aliases and
/// spellings without hyphens or spaces are accepted ("n-hexane", "nhexane", "hexane", "nC6").
pub fn find(name: &str) -> Result<Component> {
    let want = simplify(name);
    TABLE
        .iter()
        .find(|row| simplify(row.0) == want || row.2.iter().any(|a| simplify(a) == want))
        .map(from_row)
        .ok_or_else(|| Error::UnknownComponent(name.trim().to_string()))
}

/// Look up several components, keeping the given order and refusing repeats.
pub fn find_all(names: &[&str]) -> Result<Vec<Component>> {
    let mut out: Vec<Component> = Vec::with_capacity(names.len());
    for n in names {
        let c = find(n)?;
        if out.iter().any(|o| o.name == c.name) {
            return Err(Error::spec(format!("{} is listed twice", c.name)));
        }
        out.push(c);
    }
    Ok(out)
}
