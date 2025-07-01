mod common;

use stillwright::component;
use stillwright::residue;
use stillwright::vle::Mixture;

fn ideal() -> Mixture {
    Mixture::ideal(component::find_all(&["benzene", "toluene", "p-xylene"]).unwrap())
}

#[test]
fn an_ideal_ternary_runs_from_the_lightest_to_the_heaviest_corner() {
    let m = ideal();
    let c = residue::curve(&m, 101.325, &[0.3, 0.4, 0.3]).unwrap();
    assert!(c.light.x[0] > 0.999, "{:?}", c.light.x);
    assert!(c.heavy.x[2] > 0.999, "{:?}", c.heavy.x);
    assert!(c.light.t < c.heavy.t);
}

#[test]
fn the_still_temperature_rises_along_every_curve() {
    let m = ideal();
    let c = residue::curve(&m, 101.325, &[0.2, 0.5, 0.3]).unwrap();
    let t: Vec<f64> = c
        .points
        .iter()
        .map(|x| m.bubble_t(x, 101.325).unwrap().t)
        .collect();
    for w in t.windows(2) {
        assert!(w[1] >= w[0] - 1e-6);
    }
    for x in &c.points {
        assert!((x.iter().sum::<f64>() - 1.0).abs() < 1e-9);
        assert!(x.iter().all(|v| *v >= 0.0));
    }
}

#[test]
fn every_curve_of_an_ideal_map_shares_two_nodes() {
    let m = ideal();
    let curves = residue::map(&m, 101.325, 5).unwrap();
    assert_eq!(curves.len(), 6);
    let (light, heavy) = residue::nodes(&curves);
    assert_eq!(light.len(), 1);
    assert_eq!(heavy.len(), 1);
    assert_eq!(light[0].1, 6);
}

#[test]
fn the_acetone_methanol_azeotrope_is_the_light_node_with_water_heaviest() {
    let m = Mixture::with_builtin(component::find_all(&["acetone", "methanol", "water"]).unwrap());
    let curves = residue::map(&m, 101.325, 5).unwrap();
    let (light, heavy) = residue::nodes(&curves);
    // every curve's light end settles on the one azeotrope
    assert_eq!(light.len(), 1, "{light:?}");
    assert_eq!(light[0].1, curves.len());
    let az = &light[0].0;
    assert!(
        az.x[0] > 0.6 && az.x[1] > 0.1 && az.x[2] < 0.01,
        "{:?}",
        az.x
    );
    assert!(az.t - 273.15 < 56.0, "{}", az.t);
    assert!(heavy.iter().any(|(n, _)| n.x[2] > 0.999), "{heavy:?}");
}

#[test]
fn a_binary_is_refused() {
    let m = Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap());
    assert!(residue::curve(&m, 101.325, &[0.5, 0.5]).is_err());
}

#[test]
fn a_curve_started_on_an_edge_stays_on_it() {
    let m = ideal();
    let c = residue::curve(&m, 101.325, &[0.5, 0.0, 0.5]).unwrap();
    assert!(
        c.points.iter().all(|x| x[1] < 1e-9),
        "{:?}",
        c.points.last()
    );
    assert!(c.light.x[0] > 0.999 && c.heavy.x[2] > 0.999);
}

#[test]
fn a_curve_started_at_a_node_has_nowhere_to_go() {
    let m = ideal();
    let c = residue::curve(&m, 101.325, &[1.0, 0.0, 0.0]).unwrap();
    assert_eq!(c.light.x, c.heavy.x);
    let m = Mixture::with_builtin(component::find_all(&["acetone", "methanol", "water"]).unwrap());
    let curves = residue::map(&m, 101.325, 4).unwrap();
    let (light, _) = residue::nodes(&curves);
    let az = light[0].0.x.clone();
    let still = residue::curve(&m, 101.325, &az).unwrap();
    assert!((still.light.t - still.heavy.t).abs() < 1e-6 || still.heavy.x[2] > 0.99);
}

#[test]
fn a_map_needs_at_least_a_few_seeds() {
    let m = ideal();
    // anything under three divisions is raised to three, which has one interior seed
    assert_eq!(residue::map(&m, 101.325, 1).unwrap().len(), 1);
}
