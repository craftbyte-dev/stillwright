mod common;

use common::close;
use stillwright::component;
use stillwright::rigorous::{self, Setup};
use stillwright::vle::Mixture;

fn bt() -> Mixture {
    Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap())
}

fn setup() -> Setup {
    Setup {
        stages: 14,
        feed_stage: 7,
        feed: 100.0,
        z: vec![0.5, 0.5],
        q: 1.0,
        distillate: 50.0,
        reflux: 2.0,
        p_top: 101.325,
        p_drop: 0.0,
    }
}

#[test]
fn the_column_balances_every_component() {
    let p = rigorous::simulate(&bt(), &setup()).unwrap();
    for i in 0..2 {
        close(p.d[i] + p.b[i], 50.0, 1e-6);
    }
    close(p.d.iter().sum::<f64>(), 50.0, 1e-9);
    close(p.b.iter().sum::<f64>(), 50.0, 1e-9);
}

#[test]
fn temperatures_rise_down_the_column_and_benzene_goes_up() {
    let p = rigorous::simulate(&bt(), &setup()).unwrap();
    for w in p.t.windows(2) {
        assert!(w[1] >= w[0] - 1e-9);
    }
    assert!(p.x[0][0] > 0.9, "{}", p.x[0][0]);
    assert!(p.x[13][0] < 0.1, "{}", p.x[13][0]);
}

#[test]
fn the_condenser_liquid_matches_the_vapour_from_stage_two() {
    let p = rigorous::simulate(&bt(), &setup()).unwrap();
    close(p.x[0][0], p.y[1][0], 1e-6);
    assert_eq!(p.v[0], 0.0);
    close(p.l[0], 100.0, 1e-12);
    close(p.v[1], 150.0, 1e-12);
    close(p.l[13], 50.0, 1e-12);
}

#[test]
fn stages_agree_with_mccabe_thiele_for_the_same_column() {
    use stillwright::mccabe::{self, Curve, Spec};
    let m = bt();
    let p = rigorous::simulate(&m, &setup()).unwrap();
    // step a McCabe design to the distillate the simulation reached; with 13 equilibrium
    // stages below the total condenser the counts should agree within one
    let xd = p.x[0][0];
    let xb = p.x[13][0];
    let spec = Spec {
        feed: 100.0,
        zf: 0.5,
        q: 1.0,
        xd,
        xb,
        reflux: 2.0,
        murphree: 1.0,
    };
    let d = mccabe::design(
        &Curve {
            mix: &m,
            p: 101.325,
        },
        &spec,
    )
    .unwrap();
    assert!((d.stages - 13.0).abs() < 1.0, "{}", d.stages);
}

#[test]
fn more_stages_sharpen_the_split() {
    let m = bt();
    let short = rigorous::simulate(
        &m,
        &Setup {
            stages: 8,
            feed_stage: 4,
            ..setup()
        },
    )
    .unwrap();
    let long = rigorous::simulate(&m, &setup()).unwrap();
    assert!(long.x[0][0] > short.x[0][0]);
}

#[test]
fn a_pressure_drop_warms_the_lower_stages() {
    let m = bt();
    let flat = rigorous::simulate(&m, &setup()).unwrap();
    let dropping = rigorous::simulate(
        &m,
        &Setup {
            p_drop: 0.7,
            ..setup()
        },
    )
    .unwrap();
    assert!(dropping.t[13] > flat.t[13]);
    close(dropping.p[13], 101.325 + 13.0 * 0.7, 1e-12);
}

#[test]
fn a_three_component_column_sends_the_middle_both_ways() {
    let m = Mixture::ideal(component::find_all(&["n-pentane", "n-hexane", "n-heptane"]).unwrap());
    let s = Setup {
        stages: 16,
        feed_stage: 8,
        z: vec![0.3, 0.4, 0.3],
        distillate: 45.0,
        reflux: 2.5,
        ..setup()
    };
    let p = rigorous::simulate(&m, &s).unwrap();
    assert!(p.d[0] > 29.0, "{:?}", p.d);
    assert!(p.b[2] > 29.0, "{:?}", p.b);
    for i in 0..3 {
        close(p.d[i] + p.b[i], 100.0 * s.z[i], 1e-6);
    }
}

#[test]
fn a_bad_setup_is_refused() {
    let m = bt();
    assert!(rigorous::simulate(
        &m,
        &Setup {
            stages: 2,
            ..setup()
        }
    )
    .is_err());
    assert!(rigorous::simulate(
        &m,
        &Setup {
            feed_stage: 1,
            ..setup()
        }
    )
    .is_err());
    assert!(rigorous::simulate(
        &m,
        &Setup {
            feed_stage: 14,
            ..setup()
        }
    )
    .is_err());
    assert!(rigorous::simulate(
        &m,
        &Setup {
            distillate: 120.0,
            ..setup()
        }
    )
    .is_err());
    assert!(rigorous::simulate(
        &m,
        &Setup {
            z: vec![1.0],
            ..setup()
        }
    )
    .is_err());
    let starved = Setup {
        q: -2.0,
        reflux: 0.3,
        ..setup()
    };
    assert!(rigorous::simulate(&m, &starved).is_err());
}
