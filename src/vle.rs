//! Vapour liquid equilibrium: K values, bubble and dew points, relative volatility.
//!
//! The vapour is an ideal gas and the liquid follows Raoult's law, corrected by an activity
//! coefficient where the mixture is not ideal: y P = x gamma Psat.

use crate::activity::{self, Activity};
use crate::component::Component;
use crate::error::{Error, Result};
use crate::numeric::{brent, normalise};

/// A mixture of components with the model that ties liquid and vapour together.
#[derive(Debug, Clone, PartialEq)]
pub struct Mixture {
    pub components: Vec<Component>,
    pub activity: Activity,
}

/// A point of equilibrium: temperature, pressure and the two phase compositions.
#[derive(Debug, Clone, PartialEq)]
pub struct Equilibrium {
    /// K
    pub t: f64,
    /// kPa
    pub p: f64,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
}

impl Equilibrium {
    /// K values y/x, with zero where the liquid holds none of a component.
    pub fn k(&self) -> Vec<f64> {
        self.x
            .iter()
            .zip(&self.y)
            .map(|(x, y)| if *x > 0.0 { y / x } else { 0.0 })
            .collect()
    }
}

const TOL_T: f64 = 1e-9;

impl Mixture {
    /// An ideal mixture of the given components.
    pub fn ideal(components: Vec<Component>) -> Self {
        Mixture {
            components,
            activity: Activity::Ideal,
        }
    }

    /// A mixture with the given activity model, checked against the number of components.
    pub fn new(components: Vec<Component>, activity: Activity) -> Result<Self> {
        activity.validate(components.len())?;
        Ok(Mixture {
            components,
            activity,
        })
    }

    /// A mixture using the built in model: van Laar for a known binary pair, Wilson built from
    /// the known pairs for more components, and an ideal liquid when no pair is known.
    pub fn with_builtin(components: Vec<Component>) -> Self {
        let model = match components.as_slice() {
            [a, b] => activity::builtin(&a.name, &b.name),
            many => activity::builtin_multicomponent(many),
        };
        Mixture {
            components,
            activity: model.unwrap_or(Activity::Ideal),
        }
    }

    /// The same mixture with its components in a new order: component `i` of the result is
    /// component `order[i]` of this one.
    pub fn reordered(&self, order: &[usize]) -> Mixture {
        Mixture {
            components: order.iter().map(|&i| self.components[i].clone()).collect(),
            activity: self.activity.reordered(order),
        }
    }

    /// The number of components.
    pub fn len(&self) -> usize {
        self.components.len()
    }

    /// True for a mixture of nothing.
    pub fn is_empty(&self) -> bool {
        self.components.is_empty()
    }

    /// Index of a component by its library name.
    pub fn index(&self, name: &str) -> Option<usize> {
        self.components.iter().position(|c| c.name == name)
    }

    /// Activity coefficients of the liquid at composition `x` and `t` kelvin.
    pub fn gamma(&self, x: &[f64], t: f64) -> Vec<f64> {
        self.activity.gamma(&self.components, x, t)
    }

    /// K values y/x at the liquid composition `x`, `t` kelvin and `p` kPa.
    pub fn k_values(&self, x: &[f64], t: f64, p: f64) -> Vec<f64> {
        let g = self.gamma(x, t);
        self.components
            .iter()
            .zip(g)
            .map(|(c, g)| g * c.psat(t) / p)
            .collect()
    }

    fn check(&self, z: &[f64]) -> Result<Vec<f64>> {
        if z.len() != self.len() {
            return Err(Error::spec(format!(
                "{} fractions given for {} components",
                z.len(),
                self.len()
            )));
        }
        normalise(z)
    }

    /// A temperature window that holds every bubble and dew point at `p` kPa.
    fn window(&self, p: f64) -> (f64, f64) {
        let ts = self.components.iter().map(|c| c.tsat(p));
        let lo = ts.clone().fold(f64::INFINITY, f64::min);
        let hi = ts.fold(f64::NEG_INFINITY, f64::max);
        (lo - 60.0, hi + 60.0)
    }

    /// Bubble point temperature of liquid `x` at `p` kPa.
    pub fn bubble_t(&self, x: &[f64], p: f64) -> Result<Equilibrium> {
        let x = self.check(x)?;
        let (lo, hi) = self.window(p);
        let f = |t: f64| {
            self.k_values(&x, t, p)
                .iter()
                .zip(&x)
                .map(|(k, x)| k * x)
                .sum::<f64>()
                .ln()
        };
        let t = brent("bubble point", f, lo, hi, TOL_T)?;
        let k = self.k_values(&x, t, p);
        let y = normalise(&k.iter().zip(&x).map(|(k, x)| k * x).collect::<Vec<_>>())?;
        Ok(Equilibrium { t, p, x, y })
    }

    /// Bubble point pressure of liquid `x` at `t` kelvin.
    pub fn bubble_p(&self, x: &[f64], t: f64) -> Result<Equilibrium> {
        let x = self.check(x)?;
        let g = self.gamma(&x, t);
        let parts: Vec<f64> = self
            .components
            .iter()
            .zip(&x)
            .zip(&g)
            .map(|((c, x), g)| x * g * c.psat(t))
            .collect();
        let p: f64 = parts.iter().sum();
        let y = parts.iter().map(|v| v / p).collect();
        Ok(Equilibrium { t, p, x, y })
    }

    /// The liquid in equilibrium with vapour `y` at `t` and `p`, found by successive
    /// substitution on the activity coefficients; returns the liquid and sum of y/K.
    fn dew_liquid(&self, y: &[f64], t: f64, p: f64) -> (Vec<f64>, f64) {
        let mut x: Vec<f64> = y.to_vec();
        let mut sum = 1.0;
        for _ in 0..100 {
            let k = self.k_values(&x, t, p);
            let raw: Vec<f64> = y.iter().zip(&k).map(|(y, k)| y / k).collect();
            sum = raw.iter().sum();
            let next: Vec<f64> = raw.iter().map(|v| v / sum).collect();
            let change = next
                .iter()
                .zip(&x)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0, f64::max);
            x = next;
            if change < 1e-12 {
                break;
            }
        }
        (x, sum)
    }

    /// Dew point temperature of vapour `y` at `p` kPa.
    pub fn dew_t(&self, y: &[f64], p: f64) -> Result<Equilibrium> {
        let y = self.check(y)?;
        let (lo, hi) = self.window(p);
        let t = brent(
            "dew point",
            |t| self.dew_liquid(&y, t, p).1.ln(),
            lo,
            hi,
            TOL_T,
        )?;
        let (x, _) = self.dew_liquid(&y, t, p);
        Ok(Equilibrium { t, p, x, y })
    }

    /// Dew point pressure of vapour `y` at `t` kelvin.
    pub fn dew_p(&self, y: &[f64], t: f64) -> Result<Equilibrium> {
        let y = self.check(y)?;
        // y/K sums to P times sum y/(gamma Psat), so iterate the pressure with the liquid
        let mut p = 1.0
            / y.iter()
                .zip(&self.components)
                .map(|(y, c)| y / c.psat(t))
                .sum::<f64>();
        for _ in 0..200 {
            let (_, sum) = self.dew_liquid(&y, t, p);
            let next = p / sum;
            if (next - p).abs() < 1e-10 * p {
                p = next;
                let (x, _) = self.dew_liquid(&y, t, p);
                return Ok(Equilibrium { t, p, x, y });
            }
            p = next;
        }
        Err(Error::NoConvergence {
            what: "dew pressure",
            iterations: 200,
        })
    }

    /// Relative volatility of component `i` to component `j` in liquid `x` at `t` and `p`.
    pub fn alpha(&self, i: usize, j: usize, x: &[f64], t: f64, p: f64) -> f64 {
        let k = self.k_values(x, t, p);
        k[i] / k[j]
    }

    /// The binary T-x-y curve at `p` kPa as `points` equally spaced liquid fractions of the
    /// first component, from 0 to 1.
    pub fn txy(&self, p: f64, points: usize) -> Result<Vec<Equilibrium>> {
        if self.len() != 2 {
            return Err(Error::spec("a T-x-y curve needs exactly two components"));
        }
        let n = points.max(2);
        (0..n)
            .map(|i| {
                let x1 = i as f64 / (n - 1) as f64;
                self.bubble_t(&[x1, 1.0 - x1], p)
            })
            .collect()
    }
}
