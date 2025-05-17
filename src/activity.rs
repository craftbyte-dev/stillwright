//! Liquid activity coefficient models.
//!
//! Margules and van Laar are binary models with two constants each (natural log basis).
//! Wilson and NRTL take one pair of energy parameters per binary pair, in kelvin, and so cover
//! any number of components:
//!
//! - Wilson: Lambda_ij = (V_j / V_i) exp(-a_ij / T), with V the liquid molar volume.
//! - NRTL: tau_ij = b_ij / T and G_ij = exp(-alpha_ij tau_ij).

use crate::component::Component;
use crate::error::{Error, Result};

/// An activity coefficient model and its constants.
#[derive(Debug, Clone, PartialEq)]
pub enum Activity {
    /// Raoult's law: every coefficient is one.
    Ideal,
    /// Two constant Margules: ln g1 = x2^2 (A12 + 2 (A21 - A12) x1).
    Margules { a12: f64, a21: f64 },
    /// Van Laar: ln g1 = A12 (1 + A12 x1 / (A21 x2))^-2.
    VanLaar { a12: f64, a21: f64 },
    /// Wilson energy parameters a_ij in kelvin (diagonal zero).
    Wilson { a: Vec<Vec<f64>> },
    /// NRTL energy parameters b_ij in kelvin and non randomness alpha_ij.
    Nrtl {
        b: Vec<Vec<f64>>,
        alpha: Vec<Vec<f64>>,
    },
}

impl Activity {
    /// A short name for printing.
    pub fn name(&self) -> &'static str {
        match self {
            Activity::Ideal => "ideal",
            Activity::Margules { .. } => "Margules",
            Activity::VanLaar { .. } => "van Laar",
            Activity::Wilson { .. } => "Wilson",
            Activity::Nrtl { .. } => "NRTL",
        }
    }

    /// Check the model fits a mixture of `n` components.
    pub fn validate(&self, n: usize) -> Result<()> {
        let square = |m: &Vec<Vec<f64>>| m.len() == n && m.iter().all(|r| r.len() == n);
        let ok = match self {
            Activity::Ideal => true,
            Activity::Margules { .. } | Activity::VanLaar { .. } => n == 2,
            Activity::Wilson { a } => square(a),
            Activity::Nrtl { b, alpha } => square(b) && square(alpha),
        };
        if ok {
            Ok(())
        } else {
            Err(Error::spec(format!(
                "the {} model does not fit a mixture of {n} components",
                self.name()
            )))
        }
    }

    /// The same model with the components taken in a new order: component `i` of the result
    /// is component `order[i]` of this one.
    pub fn reordered(&self, order: &[usize]) -> Activity {
        let table = |m: &Vec<Vec<f64>>| -> Vec<Vec<f64>> {
            order
                .iter()
                .map(|&i| order.iter().map(|&j| m[i][j]).collect())
                .collect()
        };
        let swap = order.first() == Some(&1);
        match self {
            Activity::Ideal => Activity::Ideal,
            Activity::Margules { a12, a21 } if swap => Activity::Margules {
                a12: *a21,
                a21: *a12,
            },
            Activity::VanLaar { a12, a21 } if swap => Activity::VanLaar {
                a12: *a21,
                a21: *a12,
            },
            Activity::Margules { .. } | Activity::VanLaar { .. } => self.clone(),
            Activity::Wilson { a } => Activity::Wilson { a: table(a) },
            Activity::Nrtl { b, alpha } => Activity::Nrtl {
                b: table(b),
                alpha: table(alpha),
            },
        }
    }

    /// Activity coefficients at liquid composition `x` and `t` kelvin.
    pub fn gamma(&self, comps: &[Component], x: &[f64], t: f64) -> Vec<f64> {
        match self {
            Activity::Ideal => vec![1.0; x.len()],
            Activity::Margules { a12, a21 } => {
                let (x1, x2) = (x[0], x[1]);
                let l1 = x2 * x2 * (a12 + 2.0 * (a21 - a12) * x1);
                let l2 = x1 * x1 * (a21 + 2.0 * (a12 - a21) * x2);
                vec![l1.exp(), l2.exp()]
            }
            Activity::VanLaar { a12, a21 } => van_laar(*a12, *a21, x[0], x[1]),
            Activity::Wilson { a } => wilson(comps, a, x, t),
            Activity::Nrtl { b, alpha } => nrtl(b, alpha, x, t),
        }
    }
}

fn van_laar(a12: f64, a21: f64, x1: f64, x2: f64) -> Vec<f64> {
    if a12 == 0.0 || a21 == 0.0 {
        return vec![1.0, 1.0];
    }
    let l1 = a12 * (1.0 + a12 * x1 / (a21 * x2)).powi(-2);
    let l2 = a21 * (1.0 + a21 * x2 / (a12 * x1)).powi(-2);
    // the limits at a pure end are finite: ln g1 tends to A12 as x1 goes to nothing
    let l1 = if x2 == 0.0 {
        0.0
    } else if x1 == 0.0 {
        a12
    } else {
        l1
    };
    let l2 = if x1 == 0.0 {
        0.0
    } else if x2 == 0.0 {
        a21
    } else {
        l2
    };
    vec![l1.exp(), l2.exp()]
}

/// Liquid molar volume in m3/kmol near room temperature.
fn volume(c: &Component) -> f64 {
    c.molar_mass / c.density
}

fn wilson(comps: &[Component], a: &[Vec<f64>], x: &[f64], t: f64) -> Vec<f64> {
    let n = x.len();
    let lam = |i: usize, j: usize| volume(&comps[j]) / volume(&comps[i]) * (-a[i][j] / t).exp();
    let s: Vec<f64> = (0..n)
        .map(|i| (0..n).map(|j| x[j] * lam(i, j)).sum())
        .collect();
    (0..n)
        .map(|i| {
            let tail: f64 = (0..n).map(|k| x[k] * lam(k, i) / s[k]).sum();
            (1.0 - s[i].ln() - tail).exp()
        })
        .collect()
}

fn nrtl(b: &[Vec<f64>], alpha: &[Vec<f64>], x: &[f64], t: f64) -> Vec<f64> {
    let n = x.len();
    let tau = |i: usize, j: usize| b[i][j] / t;
    let g = |i: usize, j: usize| (-alpha[i][j] * tau(i, j)).exp();
    // per column j: sum_k G_kj x_k and sum_k x_k tau_kj G_kj
    let den: Vec<f64> = (0..n)
        .map(|j| (0..n).map(|k| g(k, j) * x[k]).sum())
        .collect();
    let num: Vec<f64> = (0..n)
        .map(|j| (0..n).map(|k| x[k] * tau(k, j) * g(k, j)).sum())
        .collect();
    (0..n)
        .map(|i| {
            let first = num[i] / den[i];
            let second: f64 = (0..n)
                .map(|j| x[j] * g(i, j) / den[j] * (tau(i, j) - num[j] / den[j]))
                .sum();
            (first + second).exp()
        })
        .collect()
}

/// Van Laar constants for a few common non ideal pairs, of the kind tabulated in the
/// handbooks for one atmosphere. Good enough to show an azeotrope where there is one; check
/// them against data before designing to them.
#[rustfmt::skip]
const PAIRS: &[(&str, &str, f64, f64)] = &[
    ("ethanol", "water", 1.6798, 0.9227),
    ("methanol", "water", 0.8041, 0.5619),
    ("isopropanol", "water", 2.3405, 1.1551),
    ("1-propanol", "water", 2.9095, 1.1572),
    ("acetone", "water", 2.0500, 1.5461),
    ("acetone", "methanol", 0.6184, 0.5797),
    ("ethyl acetate", "ethanol", 0.8552, 0.7526),
];

/// The built in model for a binary of the two named components, in the given order.
pub fn builtin(first: &str, second: &str) -> Option<Activity> {
    PAIRS.iter().find_map(|&(a, b, a12, a21)| {
        if a == first && b == second {
            Some(Activity::VanLaar { a12, a21 })
        } else if a == second && b == first {
            Some(Activity::VanLaar { a12: a21, a21: a12 })
        } else {
            None
        }
    })
}

/// Every built in pair, for listing.
pub fn builtin_pairs() -> impl Iterator<Item = (&'static str, &'static str)> {
    PAIRS.iter().map(|p| (p.0, p.1))
}

/// Wilson constants Lambda12 and Lambda21 that reproduce the infinite dilution activity
/// coefficients ln g1 and ln g2 of a binary, from ln g1 = 1 - ln L12 - L21 and its mirror,
/// solved by Newton's method in the logarithms. `None` when Wilson cannot reach them.
pub fn wilson_from_dilution(ln_g1: f64, ln_g2: f64) -> Option<(f64, f64)> {
    // unknowns u = ln L12, v = ln L21; the Jacobian is singular where L12 L21 = 1, so start
    // from the small constants a strongly non ideal pair has rather than from one
    let (mut u, mut v) = (-ln_g1, -ln_g2);
    if (u + v).abs() < 1e-3 {
        u -= 0.1;
        v -= 0.1;
    }
    for _ in 0..100 {
        let f1 = 1.0 - u - v.exp() - ln_g1;
        let f2 = 1.0 - v - u.exp() - ln_g2;
        if f1.abs() < 1e-13 && f2.abs() < 1e-13 {
            return Some((u.exp(), v.exp()));
        }
        // Jacobian [[-1, -e^v], [-e^u, -1]]
        let (a, b, c, d) = (-1.0, -v.exp(), -u.exp(), -1.0);
        let det = a * d - b * c;
        if det.abs() < 1e-14 {
            return None;
        }
        let du = (-f1 * d + f2 * b) / det;
        let dv = (-f2 * a + f1 * c) / det;
        // damp long steps so the exponentials stay tame
        let scale = (1.0f64).min(2.0 / du.abs().max(dv.abs()).max(1e-300));
        u += du * scale;
        v += dv * scale;
        if !(u.is_finite() && v.is_finite()) {
            return None;
        }
    }
    None
}

/// A Wilson model for any number of components built from the built in binary pairs: each
/// known pair's infinite dilution coefficients are matched at the mean of the two normal
/// boiling points; pairs without data are set ideal at that temperature.
pub fn builtin_multicomponent(comps: &[Component]) -> Option<Activity> {
    let n = comps.len();
    let mut a = vec![vec![0.0; n]; n];
    let mut any = false;
    for i in 0..n {
        for j in i + 1..n {
            let t_ref = 0.5 * (comps[i].normal_boiling_point() + comps[j].normal_boiling_point());
            let (lij, lji) = match builtin(&comps[i].name, &comps[j].name) {
                Some(Activity::VanLaar { a12, a21 }) => {
                    any = true;
                    wilson_from_dilution(a12, a21)?
                }
                _ => (1.0, 1.0),
            };
            // Lambda_ij = (V_j / V_i) exp(-a_ij / T), so a_ij = -T ln(Lambda_ij V_i / V_j)
            let (vi, vj) = (volume(&comps[i]), volume(&comps[j]));
            a[i][j] = -t_ref * (lij * vi / vj).ln();
            a[j][i] = -t_ref * (lji * vj / vi).ln();
        }
    }
    any.then_some(Activity::Wilson { a })
}
