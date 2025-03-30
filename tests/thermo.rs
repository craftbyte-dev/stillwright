mod common;

use common::close;
use stillwright::component;
use stillwright::thermo::{self, FeedState, T_REF};
use stillwright::vle::Mixture;

fn bt() -> Mixture {
    Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap())
}

#[test]
fn the_reference_liquid_has_no_enthalpy() {
    assert_eq!(thermo::liquid(&bt(), &[0.4, 0.6], T_REF), 0.0);
}

#[test]
fn a_vapour_holds_the_heat_of_vaporisation_above_its_liquid() {
    let m = bt();
    let t = m.components[0].normal_boiling_point();
    let gap = thermo::vapour(&m, &[1.0, 0.0], t) - thermo::liquid(&m, &[1.0, 0.0], t);
    close(gap, 30720.0, 1e-9);
}

#[test]
fn a_saturated_liquid_has_q_one_and_a_saturated_vapour_zero() {
    let m = bt();
    let z = [0.4, 0.6];
    let b = m.bubble_t(&z, 101.325).unwrap().t;
    let d = m.dew_t(&z, 101.325).unwrap().t;
    close(
        thermo::q_value(&m, &z, 101.325, FeedState::Temperature(b)).unwrap(),
        1.0,
        1e-6,
    );
    let q = thermo::q_value(&m, &z, 101.325, FeedState::Temperature(d)).unwrap();
    assert!(q.abs() < 1e-6, "{q}");
}

#[test]
fn a_subcooled_feed_has_q_above_one_by_the_sensible_heat() {
    let m = bt();
    let z = [0.4, 0.6];
    let b = m.bubble_t(&z, 101.325).unwrap().t;
    let q = thermo::q_value(&m, &z, 101.325, FeedState::Temperature(b - 30.0)).unwrap();
    // cp about 148 kJ/(kmol K) over a heat of vaporisation near 31,000: roughly 1.14
    assert!(q > 1.1 && q < 1.2, "{q}");
}

#[test]
fn a_superheated_feed_has_negative_q() {
    let m = bt();
    let z = [0.4, 0.6];
    let d = m.dew_t(&z, 101.325).unwrap().t;
    let q = thermo::q_value(&m, &z, 101.325, FeedState::Temperature(d + 40.0)).unwrap();
    assert!(q < 0.0, "{q}");
}

#[test]
fn a_part_vaporised_feed_sits_between() {
    let m = bt();
    let z = [0.4, 0.6];
    let q = thermo::q_value(&m, &z, 101.325, FeedState::Temperature(370.0)).unwrap();
    assert!(q > 0.0 && q < 1.0, "{q}");
    assert_eq!(
        thermo::q_value(&m, &z, 101.325, FeedState::VapourFraction(0.3)).unwrap(),
        0.7
    );
    assert_eq!(
        thermo::q_value(&m, &z, 101.325, FeedState::Q(1.3)).unwrap(),
        1.3
    );
    assert!(thermo::q_value(&m, &z, 101.325, FeedState::VapourFraction(1.5)).is_err());
}

#[test]
fn an_adiabatic_flash_conserves_enthalpy_and_cools_the_feed() {
    let m = bt();
    let z = [0.4, 0.6];
    // a hot liquid under pressure let down to one atmosphere
    let h = thermo::feed(&m, &z, 400.0, 400.0).unwrap();
    let f = thermo::adiabatic(&m, &z, h, 101.325).unwrap();
    assert!(f.t < 400.0);
    assert!(f.vapour_fraction > 0.0 && f.vapour_fraction < 1.0);
    let after = thermo::feed(&m, &z, f.t, 101.325).unwrap();
    close(after, h, 1e-6);
}

#[test]
fn an_adiabatic_flash_of_a_cold_liquid_stays_liquid() {
    let m = bt();
    let z = [0.4, 0.6];
    let h = thermo::feed(&m, &z, 320.0, 300.0).unwrap();
    let f = thermo::adiabatic(&m, &z, h, 101.325).unwrap();
    close(f.t, 320.0, 1e-6);
    assert_eq!(f.vapour_fraction, 0.0);
}
