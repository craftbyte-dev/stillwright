mod common;

use common::close;
use stillwright::component;
use stillwright::mccabe::{self, crossing, Curve, Spec};
use stillwright::vle::Mixture;

fn bt() -> Mixture {
    Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap())
}

fn spec(reflux: f64) -> Spec {
    Spec {
        feed: 100.0,
        zf: 0.5,
        q: 1.0,
        xd: 0.95,
        xb: 0.05,
        reflux,
        murphree: 1.0,
    }
}

#[test]
fn the_overall_balance_splits_the_feed() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let d = mccabe::design(&c, &spec(2.0)).unwrap();
    close(d.d, 50.0, 1e-12);
    close(d.b, 50.0, 1e-12);
    close(d.l, 100.0, 1e-12);
    close(d.v, 150.0, 1e-12);
    close(d.l_strip, 200.0, 1e-12);
    close(d.v_strip, 150.0, 1e-12);
    close(d.boilup, 3.0, 1e-12);
}

#[test]
fn benzene_toluene_needs_about_eleven_stages_at_twice_the_reflux() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let d = mccabe::design(&c, &spec(2.0)).unwrap();
    assert!(d.stages > 9.0 && d.stages < 13.0, "{}", d.stages);
    assert!(d.feed_stage > 3 && d.feed_stage < 8, "{}", d.feed_stage);
    assert_eq!(d.steps.len(), d.stages.ceil() as usize);
}

#[test]
fn more_reflux_takes_fewer_stages() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let mut last = f64::INFINITY;
    for r in [1.4, 1.8, 2.5, 4.0, 10.0] {
        let d = mccabe::design(&c, &spec(r)).unwrap();
        assert!(d.stages < last, "{r}: {}", d.stages);
        last = d.stages;
    }
}

#[test]
fn every_step_lies_on_the_equilibrium_curve_and_falls() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let d = mccabe::design(&c, &spec(2.0)).unwrap();
    for &(x, y) in &d.steps {
        close(c.y(x).unwrap(), y, 1e-8);
    }
    for w in d.steps.windows(2) {
        assert!(w[1].0 < w[0].0);
    }
    assert_eq!(d.steps[0].1, 0.95);
    assert!(d.steps.last().unwrap().0 <= 0.05);
}

#[test]
fn the_operating_lines_meet_on_the_q_line() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    for q in [1.3, 1.0, 0.5, 0.0, -0.2] {
        let s = Spec { q, ..spec(3.0) };
        let d = mccabe::design(&c, &s).unwrap();
        let (x, y) = d.cross;
        close(d.rectifying(x, s.xd), y, 1e-9);
        close(d.stripping(x, s.xb), y, 1e-9);
    }
}

#[test]
fn a_vertical_q_line_crosses_at_the_feed_fraction() {
    let (x, y) = crossing(0.5, 1.0, 0.95, 2.0);
    close(x, 0.5, 1e-12);
    close(y, 2.0 / 3.0 * 0.5 + 0.95 / 3.0, 1e-12);
    let (x, _) = crossing(0.5, 0.0, 0.95, 2.0);
    // a saturated vapour feed meets the line at y = zf
    close(2.0 / 3.0 * x + 0.95 / 3.0, 0.5, 1e-12);
}

#[test]
fn a_murphree_efficiency_adds_stages() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let ideal = mccabe::design(&c, &spec(2.0)).unwrap().stages;
    let real = mccabe::design(
        &c,
        &Spec {
            murphree: 0.7,
            ..spec(2.0)
        },
    )
    .unwrap()
    .stages;
    assert!(
        real > ideal * 1.2 && real < ideal / 0.7 * 1.2,
        "{ideal} {real}"
    );
}

#[test]
fn too_little_reflux_is_refused() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let e = mccabe::design(&c, &spec(0.9)).unwrap_err();
    assert!(e.to_string().contains("below the minimum"), "{e}");
}

#[test]
fn fractions_out_of_order_are_refused() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let bad = Spec {
        xb: 0.6,
        ..spec(2.0)
    };
    assert!(mccabe::design(&c, &bad).is_err());
    let bad = Spec {
        murphree: 1.2,
        ..spec(2.0)
    };
    assert!(mccabe::design(&c, &bad).is_err());
    let bad = Spec {
        feed: 0.0,
        ..spec(2.0)
    };
    assert!(mccabe::design(&c, &bad).is_err());
}

#[test]
fn a_superheated_feed_that_leaves_no_boilup_is_refused() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let s = Spec {
        q: -3.0,
        reflux: 1.0,
        ..spec(2.0)
    };
    assert!(mccabe::design(&c, &s).is_err());
}

#[test]
fn the_ethanol_water_curve_steps_below_the_azeotrope() {
    let m = Mixture::with_builtin(component::find_all(&["ethanol", "water"]).unwrap());
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let s = Spec {
        feed: 100.0,
        zf: 0.1,
        q: 1.0,
        xd: 0.8,
        xb: 0.005,
        reflux: 3.0,
        murphree: 1.0,
    };
    let d = mccabe::design(&c, &s).unwrap();
    assert!(d.stages > 8.0 && d.stages < 40.0, "{}", d.stages);
}
