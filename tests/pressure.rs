mod common;

use common::close;
use stillwright::component;
use stillwright::pressure::{self, Basis, Condenser};
use stillwright::vle::Mixture;

fn mix(names: &[&str]) -> Mixture {
    Mixture::ideal(component::find_all(names).unwrap())
}

#[test]
fn benzene_toluene_runs_at_the_floor_with_a_total_condenser() {
    let m = mix(&["benzene", "toluene"]);
    let c = pressure::choose(&m, &[0.99, 0.01], &[0.01, 0.99], 30, Basis::default()).unwrap();
    // benzene at 40 C has a vapour pressure of about 24 kPa
    assert!(
        c.condensing > 20.0 && c.condensing < 30.0,
        "{}",
        c.condensing
    );
    assert_eq!(c.condenser, Condenser::Total);
    close(c.reflux_drum, pressure::FLOOR, 1e-12);
    close(c.top, 216.0, 1e-12);
    close(c.bottom, 216.0 + 21.0, 1e-12);
    assert!(!c.held_down);
    close(
        c.t_bottom,
        m.bubble_t(&[0.01, 0.99], c.bottom).unwrap().t,
        1e-9,
    );
}

#[test]
fn a_butane_overhead_sets_its_own_pressure() {
    let m = mix(&["n-butane", "n-pentane"]);
    let c = pressure::choose(&m, &[0.98, 0.02], &[0.02, 0.98], 30, Basis::default()).unwrap();
    assert_eq!(c.condenser, Condenser::Total);
    close(c.reflux_drum, c.condensing, 1e-12);
    assert!(
        c.condensing > 300.0 && c.condensing < 600.0,
        "{}",
        c.condensing
    );
}

#[test]
fn a_propane_overhead_needs_a_partial_or_refrigerated_condenser() {
    let m = mix(&["propane", "n-butane"]);
    let c = pressure::choose(&m, &[0.98, 0.02], &[0.02, 0.98], 30, Basis::default()).unwrap();
    // propane at 40 C is near 13.7 bar
    assert!(c.condensing > 1200.0, "{}", c.condensing);
    let cold = Basis {
        coolant: 318.15,
        ..Basis::default()
    };
    let hot = pressure::choose(&m, &[0.98, 0.02], &[0.02, 0.98], 30, cold).unwrap();
    assert_ne!(hot.condenser, Condenser::Total, "{hot:?}");
}

#[test]
fn a_bottoms_limit_brings_the_column_under_vacuum() {
    let m = mix(&["ethylbenzene", "styrene"]);
    // sixty ordinary trays would lose more than the 30 kPa the bottoms may boil at, which
    // is why this service goes to low pressure drop internals
    let ordinary = Basis {
        max_bottom: Some(273.15 + 105.0),
        ..Basis::default()
    };
    assert!(pressure::choose(&m, &[0.97, 0.03], &[0.01, 0.99], 60, ordinary).is_err());
    let basis = Basis {
        tray_drop: 0.25,
        ..ordinary
    };
    let c = pressure::choose(&m, &[0.97, 0.03], &[0.01, 0.99], 60, basis).unwrap();
    assert!(c.held_down);
    close(c.t_bottom, 378.15, 1e-12);
    assert!(c.bottom < 50.0, "{}", c.bottom);
    close(c.bottom - c.top, 60.0 * 0.25, 1e-9);
    close(m.bubble_t(&[0.01, 0.99], c.bottom).unwrap().t, 378.15, 1e-7);
}

#[test]
fn a_limit_that_leaves_no_room_for_the_trays_is_refused() {
    let m = mix(&["ethylbenzene", "styrene"]);
    let basis = Basis {
        max_bottom: Some(273.15 + 40.0),
        tray_drop: 1.0,
        ..Basis::default()
    };
    assert!(pressure::choose(&m, &[0.97, 0.03], &[0.01, 0.99], 80, basis).is_err());
}

#[test]
fn the_condensing_pressure_inverts_the_bubble_point() {
    let m = mix(&["n-pentane", "n-hexane"]);
    let p = pressure::condensing_pressure(&m, &[0.95, 0.05], 320.0).unwrap();
    close(m.bubble_t(&[0.95, 0.05], p).unwrap().t, 320.0, 1e-7);
}
