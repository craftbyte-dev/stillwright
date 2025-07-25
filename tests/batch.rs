mod common;

use common::close;
use stillwright::batch;
use stillwright::component;
use stillwright::mccabe::Curve;
use stillwright::vle::Mixture;

fn bt() -> Mixture {
    Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap())
}

#[test]
fn rayleigh_matches_the_constant_volatility_closed_form() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let r = batch::rayleigh(&c, 100.0, 0.5, 0.2).unwrap();
    // with a constant alpha of about 2.45 the closed form gives W/W0 near 0.38
    let alpha: f64 = 2.45;
    let (x0, x1): (f64, f64) = (0.5, 0.2);
    let ln = (1.0 / (alpha - 1.0)) * ((x0 * (1.0 - x1)) / (x1 * (1.0 - x0))).ln()
        + ((1.0 - x1) / (1.0 - x0)).ln();
    let want = 100.0 * (-ln).exp();
    assert!(
        (r.last().still - want).abs() / want < 0.05,
        "{} {want}",
        r.last().still
    );
}

#[test]
fn a_simple_still_balances_and_its_distillate_is_richer_than_the_charge() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let r = batch::rayleigh(&c, 100.0, 0.5, 0.2).unwrap();
    let end = r.last();
    close(r.distillate + end.still, 100.0, 1e-12);
    close(
        r.distillate * r.x_distillate + end.still * end.x_still,
        50.0,
        1e-9,
    );
    assert!(
        r.x_distillate > 0.5 && r.x_distillate < 0.8,
        "{}",
        r.x_distillate
    );
    // with no reflux every mole boiled is a mole of distillate
    close(r.boiled, r.distillate, 1e-9);
    for w in r.points.windows(2) {
        assert!(w[1].still < w[0].still);
        assert!(w[1].x_distillate < w[0].x_distillate);
    }
}

#[test]
fn stepping_down_a_column_at_total_reflux_reaches_far() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let one = batch::step_down(&c, 0.9, 1e6, 1).unwrap();
    close(one, c.x(0.9).unwrap(), 1e-5);
    let five = batch::step_down(&c, 0.9, 3.0, 5).unwrap();
    assert!(five < one);
}

#[test]
fn a_column_gives_a_purer_distillate_than_a_simple_still() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let simple = batch::rayleigh(&c, 100.0, 0.5, 0.2).unwrap();
    let column = batch::constant_reflux(&c, 100.0, 0.5, 0.2, 6, 3.0).unwrap();
    assert!(column.x_distillate > simple.x_distillate + 0.1);
    // and it costs boilup: R + 1 moles per mole of distillate
    assert!(column.boiled > 3.5 * column.distillate);
    let end = column.last();
    close(
        column.distillate * column.x_distillate + end.still * end.x_still,
        50.0,
        1e-9,
    );
}

#[test]
fn constant_reflux_distillate_gets_leaner_as_the_still_is_stripped() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let r = batch::constant_reflux(&c, 100.0, 0.5, 0.1, 6, 3.0).unwrap();
    assert!(
        r.points[0].x_distillate > 0.95,
        "{}",
        r.points[0].x_distillate
    );
    for w in r.points.windows(2) {
        assert!(w[1].x_distillate < w[0].x_distillate);
    }
    for p in &r.points {
        close(
            batch::step_down(&c, p.x_distillate, 3.0, 6).unwrap(),
            p.x_still,
            1e-8,
        );
    }
}

#[test]
fn bad_runs_are_refused() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    assert!(batch::rayleigh(&c, 100.0, 0.5, 0.6).is_err());
    assert!(batch::rayleigh(&c, 0.0, 0.5, 0.2).is_err());
    assert!(batch::constant_reflux(&c, 100.0, 0.5, 0.2, 0, 3.0).is_err());
    assert!(batch::constant_reflux(&c, 100.0, 0.5, 0.2, 5, -1.0).is_err());
}

#[test]
fn holding_the_distillate_needs_ever_more_reflux() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let r = batch::constant_composition(&c, 100.0, 0.5, 0.15, 8, 0.95).unwrap();
    for w in r.points.windows(2) {
        assert!(w[1].reflux > w[0].reflux);
    }
    for p in &r.points {
        assert_eq!(p.x_distillate, 0.95);
        close(
            batch::step_down(&c, 0.95, p.reflux, 8).unwrap(),
            p.x_still,
            1e-7,
        );
    }
    close(r.x_distillate, 0.95, 1e-9);
    let end = r.last();
    close(r.distillate * 0.95 + end.still * end.x_still, 50.0, 1e-9);
    assert!(r.boiled > r.distillate * (1.0 + r.points[0].reflux));
}

#[test]
fn a_distillate_out_of_reach_is_refused() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let e = batch::constant_composition(&c, 100.0, 0.5, 0.05, 3, 0.999).unwrap_err();
    assert!(e.to_string().contains("even at total reflux"), "{e}");
    assert!(batch::constant_composition(&c, 100.0, 0.5, 0.2, 5, 0.4).is_err());
    assert!(batch::reflux_for(&c, 0.95, 0.4, 8).unwrap() > 0.0);
}

#[test]
fn multicomponent_rayleigh_balances_and_strips_the_lightest_first() {
    let m = Mixture::ideal(component::find_all(&["n-pentane", "n-hexane", "n-heptane"]).unwrap());
    let charge = [30.0, 40.0, 30.0];
    let r = batch::rayleigh_multi(&m, &charge, 0.4, 101.325).unwrap();
    for (i, c) in charge.iter().enumerate() {
        close(r.still[i] + r.distillate[i], *c, 1e-9);
    }
    close(r.still.iter().sum::<f64>(), 60.0, 1e-9);
    let recovered: Vec<f64> = (0..3).map(|i| r.distillate[i] / charge[i]).collect();
    assert!(
        recovered[0] > recovered[1] && recovered[1] > recovered[2],
        "{recovered:?}"
    );
    assert_eq!(r.alpha[2], 1.0);
    // the closed form holds for every component: still fraction = s^alpha
    let s = r.still[2] / charge[2];
    for (i, c) in charge.iter().enumerate() {
        close(r.still[i] / c, s.powf(r.alpha[i]), 1e-9);
    }
}

#[test]
fn a_binary_multicomponent_still_agrees_with_rayleigh_for_constant_volatility() {
    let m = bt();
    let r = batch::rayleigh_multi(&m, &[50.0, 50.0], 0.5, 101.325).unwrap();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let x_end = r.still[0] / (r.still[0] + r.still[1]);
    let exact = batch::rayleigh(&c, 100.0, 0.5, x_end).unwrap();
    // the volatility drifts as the still warms, so the two agree only roughly
    assert!(
        (exact.last().still - 50.0).abs() < 3.0,
        "{}",
        exact.last().still
    );
}

#[test]
fn a_multicomponent_still_refuses_bad_shares_and_charges() {
    let m = bt();
    assert!(batch::rayleigh_multi(&m, &[50.0, 50.0], 1.0, 101.325).is_err());
    assert!(batch::rayleigh_multi(&m, &[50.0], 0.5, 101.325).is_err());
    assert!(batch::rayleigh_multi(&m, &[0.0, 0.0], 0.5, 101.325).is_err());
}
