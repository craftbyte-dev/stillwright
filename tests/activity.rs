mod common;

use common::close;
use stillwright::activity::{self, Activity};
use stillwright::component::{self, Component};
use stillwright::vle::Mixture;

fn comps(names: &[&str]) -> Vec<Component> {
    component::find_all(names).unwrap()
}

#[test]
fn every_model_gives_one_for_a_pure_component() {
    let c = comps(&["ethanol", "water"]);
    let models = [
        Activity::Margules { a12: 1.2, a21: 0.7 },
        Activity::VanLaar {
            a12: 1.68,
            a21: 0.92,
        },
        Activity::Wilson {
            a: vec![vec![0.0, 160.0], vec![480.0, 0.0]],
        },
        Activity::Nrtl {
            b: vec![vec![0.0, -50.0], vec![600.0, 0.0]],
            alpha: vec![vec![0.0, 0.3], vec![0.3, 0.0]],
        },
    ];
    for m in &models {
        let g = m.gamma(&c, &[1.0, 0.0], 350.0);
        close(g[0], 1.0, 1e-12);
        let g = m.gamma(&c, &[0.0, 1.0], 350.0);
        close(g[1], 1.0, 1e-12);
    }
}

#[test]
fn margules_and_van_laar_reach_their_constants_at_infinite_dilution() {
    let c = comps(&["ethanol", "water"]);
    let g = Activity::Margules { a12: 1.2, a21: 0.7 }.gamma(&c, &[0.0, 1.0], 350.0);
    close(g[0].ln(), 1.2, 1e-12);
    let g = Activity::VanLaar {
        a12: 1.68,
        a21: 0.92,
    }
    .gamma(&c, &[1.0, 0.0], 350.0);
    close(g[1].ln(), 0.92, 1e-12);
    let g = Activity::VanLaar {
        a12: 1.68,
        a21: 0.92,
    }
    .gamma(&c, &[0.0, 1.0], 350.0);
    close(g[0].ln(), 1.68, 1e-12);
}

#[test]
fn equal_margules_constants_are_the_symmetric_model() {
    let c = comps(&["benzene", "toluene"]);
    let g = Activity::Margules { a12: 0.8, a21: 0.8 }.gamma(&c, &[0.3, 0.7], 360.0);
    close(g[0].ln(), 0.8 * 0.49, 1e-12);
    close(g[1].ln(), 0.8 * 0.09, 1e-12);
}

#[test]
fn coefficients_obey_gibbs_duhem() {
    // x1 dln g1 + x2 dln g2 = 0 at constant T for any consistent model
    let c = comps(&["ethanol", "water"]);
    let models = [
        Activity::Margules { a12: 1.2, a21: 0.7 },
        Activity::VanLaar {
            a12: 1.68,
            a21: 0.92,
        },
        Activity::Wilson {
            a: vec![vec![0.0, 160.0], vec![480.0, 0.0]],
        },
        Activity::Nrtl {
            b: vec![vec![0.0, -50.0], vec![600.0, 0.0]],
            alpha: vec![vec![0.0, 0.3], vec![0.3, 0.0]],
        },
    ];
    for m in &models {
        for x1 in [0.2, 0.5, 0.8] {
            let h = 1e-6;
            let lo = m.gamma(&c, &[x1 - h, 1.0 - x1 + h], 350.0);
            let hi = m.gamma(&c, &[x1 + h, 1.0 - x1 - h], 350.0);
            let d1 = (hi[0].ln() - lo[0].ln()) / (2.0 * h);
            let d2 = (hi[1].ln() - lo[1].ln()) / (2.0 * h);
            let sum = x1 * d1 + (1.0 - x1) * d2;
            assert!(sum.abs() < 1e-6, "{} at {x1}: {sum}", m.name());
        }
    }
}

#[test]
fn nrtl_with_zero_energies_is_ideal() {
    let c = comps(&["n-hexane", "n-heptane", "n-octane"]);
    let m = Activity::Nrtl {
        b: vec![vec![0.0; 3]; 3],
        alpha: vec![vec![0.3; 3]; 3],
    };
    for g in m.gamma(&c, &[0.2, 0.3, 0.5], 360.0) {
        close(g, 1.0, 1e-12);
    }
}

#[test]
fn wilson_with_zero_energies_leaves_only_the_volume_ratio() {
    // p-xylene and ethylbenzene share a molar mass and nearly a density, so with no energy
    // terms the Wilson coefficients sit within a hair of one
    let c = comps(&["p-xylene", "ethylbenzene"]);
    let m = Activity::Wilson {
        a: vec![vec![0.0; 2]; 2],
    };
    for g in m.gamma(&c, &[0.4, 0.6], 400.0) {
        assert!((g - 1.0).abs() < 1e-4, "{g}");
    }
}

#[test]
fn a_model_that_does_not_fit_the_mixture_is_refused() {
    let three = comps(&["methanol", "ethanol", "water"]);
    let e = Mixture::new(three.clone(), Activity::VanLaar { a12: 1.0, a21: 1.0 }).unwrap_err();
    assert!(
        e.to_string()
            .contains("van Laar model does not fit a mixture of 3"),
        "{e}"
    );
    let e = Mixture::new(
        three,
        Activity::Wilson {
            a: vec![vec![0.0; 2]; 2],
        },
    )
    .unwrap_err();
    assert!(e.to_string().contains("Wilson"));
}

#[test]
fn builtin_pairs_turn_round_with_the_order() {
    let a = activity::builtin("ethanol", "water").unwrap();
    let b = activity::builtin("water", "ethanol").unwrap();
    assert_eq!(
        a,
        Activity::VanLaar {
            a12: 1.6798,
            a21: 0.9227
        }
    );
    assert_eq!(
        b,
        Activity::VanLaar {
            a12: 0.9227,
            a21: 1.6798
        }
    );
    assert!(activity::builtin("benzene", "toluene").is_none());
    assert!(activity::builtin_pairs().count() >= 5);
    let m = Mixture::with_builtin(comps(&["water", "ethanol"]));
    assert_eq!(m.activity.name(), "van Laar");
    let m = Mixture::with_builtin(comps(&["benzene", "toluene"]));
    assert_eq!(m.activity, Activity::Ideal);
}

#[test]
fn ethanol_water_boils_below_both_pure_components_near_the_azeotrope() {
    let m = Mixture::with_builtin(comps(&["ethanol", "water"]));
    let e = m.bubble_t(&[0.89, 0.11], 101.325).unwrap();
    let t_c = e.t - 273.15;
    assert!(t_c < 78.3 && t_c > 77.5, "{t_c}");
    // near the azeotrope the vapour matches the liquid
    assert!((e.y[0] - 0.89).abs() < 0.01, "{}", e.y[0]);
    // and on the dilute side the vapour is far richer
    let e = m.bubble_t(&[0.05, 0.95], 101.325).unwrap();
    assert!(e.y[0] > 0.3, "{}", e.y[0]);
}

#[test]
fn methanol_water_has_no_azeotrope() {
    let m = Mixture::with_builtin(comps(&["methanol", "water"]));
    for i in 1..20 {
        let x1 = i as f64 / 20.0;
        let e = m.bubble_t(&[x1, 1.0 - x1], 101.325).unwrap();
        assert!(e.y[0] > x1, "{x1}");
    }
}
