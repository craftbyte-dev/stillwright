mod common;

use common::close;
use stillwright::component;
use stillwright::flash::{self, rachford_rice, Phase};
use stillwright::vle::Mixture;

fn hydrocarbons() -> Mixture {
    Mixture::ideal(component::find_all(&["n-pentane", "n-hexane", "n-heptane"]).unwrap())
}

#[test]
fn rachford_rice_on_a_textbook_case() {
    // equal K about one side and the other split the feed evenly
    let beta = rachford_rice(&[0.5, 0.5], &[2.0, 0.5]).unwrap();
    close(beta, 0.5, 1e-12);
    assert!(rachford_rice(&[0.5, 0.5], &[0.9, 0.5]).is_none());
    assert!(rachford_rice(&[0.5, 0.5], &[3.0, 1.5]).is_none());
}

#[test]
fn a_flash_balances_every_component() {
    let m = hydrocarbons();
    let z = [0.3, 0.4, 0.3];
    let f = flash::isothermal(&m, &z, 345.0, 101.325).unwrap();
    assert_eq!(f.phase, Phase::TwoPhase);
    for (i, zi) in z.iter().enumerate() {
        let back = f.vapour_fraction * f.y[i] + (1.0 - f.vapour_fraction) * f.x[i];
        close(back, *zi, 1e-9);
    }
    close(f.x.iter().sum::<f64>(), 1.0, 1e-12);
    close(f.y.iter().sum::<f64>(), 1.0, 1e-9);
}

#[test]
fn the_phases_are_in_equilibrium_after_a_flash() {
    let m = hydrocarbons();
    let f = flash::isothermal(&m, &[0.3, 0.4, 0.3], 345.0, 101.325).unwrap();
    let b = m.bubble_t(&f.x, 101.325).unwrap();
    close(b.t, 345.0, 1e-7);
    let d = m.dew_t(&f.y, 101.325).unwrap();
    close(d.t, 345.0, 1e-7);
}

#[test]
fn below_the_bubble_point_and_above_the_dew_point_are_one_phase() {
    let m = hydrocarbons();
    let z = [0.3, 0.4, 0.3];
    let cold = flash::isothermal(&m, &z, 300.0, 101.325).unwrap();
    assert_eq!(cold.phase, Phase::Liquid);
    assert_eq!(cold.vapour_fraction, 0.0);
    assert_eq!(cold.x, z.to_vec());
    let hot = flash::isothermal(&m, &z, 400.0, 101.325).unwrap();
    assert_eq!(hot.phase, Phase::Vapour);
    assert_eq!(hot.vapour_fraction, 1.0);
}

#[test]
fn the_vapour_fraction_rises_with_temperature() {
    let m = hydrocarbons();
    let z = [0.3, 0.4, 0.3];
    let mut last = 0.0;
    for t in [335.0, 340.0, 345.0, 350.0, 355.0] {
        let f = flash::isothermal(&m, &z, t, 101.325).unwrap();
        assert!(f.vapour_fraction >= last, "{t}");
        last = f.vapour_fraction;
    }
}

#[test]
fn flashing_to_a_fraction_finds_the_temperature() {
    let m = hydrocarbons();
    let z = [0.3, 0.4, 0.3];
    let f = flash::at_fraction(&m, &z, 0.4, 101.325).unwrap();
    close(f.vapour_fraction, 0.4, 1e-6);
    let again = flash::isothermal(&m, &z, f.t, 101.325).unwrap();
    close(again.vapour_fraction, 0.4, 1e-6);
    let b = flash::at_fraction(&m, &z, 0.0, 101.325).unwrap();
    close(b.t, m.bubble_t(&z, 101.325).unwrap().t, 1e-9);
    assert!(flash::at_fraction(&m, &z, 1.2, 101.325).is_err());
}

#[test]
fn a_non_ideal_flash_converges_and_balances() {
    let m = Mixture::with_builtin(component::find_all(&["ethanol", "water"]).unwrap());
    let z = [0.3, 0.7];
    let f = flash::at_fraction(&m, &z, 0.5, 101.325).unwrap();
    assert_eq!(f.phase, Phase::TwoPhase);
    close(f.vapour_fraction, 0.5, 1e-6);
    close(0.5 * f.y[0] + 0.5 * f.x[0], 0.3, 1e-8);
    assert!(f.y[0] > 0.45, "{}", f.y[0]);
}

#[test]
fn every_phase_has_words_and_flashing_to_all_vapour_reaches_the_dew_point() {
    assert_eq!(Phase::Liquid.describe(), "all liquid");
    assert_eq!(Phase::TwoPhase.describe(), "two phase");
    assert_eq!(Phase::Vapour.describe(), "all vapour");
    let m = hydrocarbons();
    let z = [0.3, 0.4, 0.3];
    let f = flash::at_fraction(&m, &z, 1.0, 101.325).unwrap();
    close(f.t, m.dew_t(&z, 101.325).unwrap().t, 1e-9);
    assert_eq!(f.phase, Phase::Vapour);
}
