mod common;

use stillwright::activity::Activity;
use stillwright::azeotrope::{self, Kind};
use stillwright::component;
use stillwright::vle::Mixture;

fn builtin(a: &str, b: &str) -> Mixture {
    Mixture::with_builtin(component::find_all(&[a, b]).unwrap())
}

#[test]
fn ethanol_water_has_one_minimum_boiling_azeotrope() {
    let found = azeotrope::find(&builtin("ethanol", "water"), 101.325).unwrap();
    assert_eq!(found.len(), 1);
    let z = &found[0];
    assert_eq!(z.kind, Kind::MinimumBoiling);
    assert!(z.x > 0.87 && z.x < 0.93, "{}", z.x);
    assert!((z.t - 273.15 - 78.2).abs() < 0.3, "{}", z.t);
}

#[test]
fn the_ethanol_azeotrope_moves_toward_water_as_pressure_rises() {
    let m = builtin("ethanol", "water");
    let low = azeotrope::find(&m, 50.0).unwrap()[0].x;
    let high = azeotrope::find(&m, 500.0).unwrap()[0].x;
    assert!(low > high, "{low} {high}");
}

#[test]
fn the_order_of_the_pair_mirrors_the_fraction() {
    let a = azeotrope::find(&builtin("isopropanol", "water"), 101.325).unwrap()[0].clone();
    let b = azeotrope::find(&builtin("water", "isopropanol"), 101.325).unwrap()[0].clone();
    assert!((a.x - (1.0 - b.x)).abs() < 1e-6);
    assert!((a.t - b.t).abs() < 1e-6);
}

#[test]
fn the_other_builtin_pairs_land_near_their_handbook_azeotropes() {
    for (a, b, x, t) in [
        ("isopropanol", "water", 0.68, 80.3),
        ("1-propanol", "water", 0.43, 87.7),
        ("acetone", "methanol", 0.80, 55.5),
        ("ethyl acetate", "ethanol", 0.54, 71.8),
    ] {
        let z = &azeotrope::find(&builtin(a, b), 101.325).unwrap()[0];
        assert!((z.x - x).abs() < 0.03, "{a}: {}", z.x);
        assert!((z.t - 273.15 - t).abs() < 0.6, "{a}: {}", z.t);
    }
}

#[test]
fn an_ideal_pair_and_acetone_water_have_none() {
    assert!(azeotrope::find(&builtin("benzene", "toluene"), 101.325)
        .unwrap()
        .is_empty());
    let m = builtin("acetone", "water");
    assert!(azeotrope::find(&m, 101.325).unwrap().is_empty());
    let (alpha, x) = azeotrope::tightest(&m, 101.325).unwrap();
    assert!(alpha > 1.0 && x > 0.9, "{alpha} at {x}");
}

#[test]
fn strong_negative_deviation_makes_a_maximum_boiling_azeotrope() {
    let comps = component::find_all(&["acetone", "chloroform"]).unwrap();
    let m = Mixture::new(
        comps,
        Activity::Margules {
            a12: -0.9,
            a21: -0.9,
        },
    )
    .unwrap();
    let found = azeotrope::find(&m, 101.325).unwrap();
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].kind, Kind::MaximumBoiling);
    let pure_hi = m
        .components
        .iter()
        .map(|c| c.normal_boiling_point())
        .fold(0.0, f64::max);
    assert!(found[0].t > pure_hi);
}

#[test]
fn close_boilers_read_as_a_pinch() {
    let m = builtin("p-xylene", "ethylbenzene");
    let (alpha, _) = azeotrope::tightest(&m, 101.325).unwrap();
    assert!(azeotrope::is_pinched(alpha), "{alpha}");
    assert!(!azeotrope::is_pinched(2.4));
}

#[test]
fn three_components_are_refused() {
    let m = Mixture::ideal(component::find_all(&["methanol", "ethanol", "water"]).unwrap());
    assert!(azeotrope::find(&m, 101.325).is_err());
    assert!(azeotrope::tightest(&m, 101.325).is_err());
}
