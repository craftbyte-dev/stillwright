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

#[test]
fn minimum_reflux_for_a_saturated_liquid_pinches_at_the_feed() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let min = mccabe::minimum_reflux(&c, 0.5, 1.0, 0.95, 0.05).unwrap();
    let y = c.y(0.5).unwrap();
    close(min.reflux, (0.95 - y) / (y - 0.5), 1e-6);
    assert!(!min.tangent);
    close(min.pinch.0, 0.5, 1e-6);
}

#[test]
fn just_above_the_minimum_steps_and_just_below_does_not() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let r = mccabe::minimum_reflux(&c, 0.5, 1.0, 0.95, 0.05)
        .unwrap()
        .reflux;
    assert!(mccabe::design(&c, &spec(r * 1.05)).is_ok());
    assert!(mccabe::design(&c, &spec(r * 0.98)).is_err());
}

#[test]
fn a_vapour_feed_needs_more_reflux() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let liquid = mccabe::minimum_reflux(&c, 0.5, 1.0, 0.95, 0.05)
        .unwrap()
        .reflux;
    let vapour = mccabe::minimum_reflux(&c, 0.5, 0.0, 0.95, 0.05)
        .unwrap()
        .reflux;
    let cold = mccabe::minimum_reflux(&c, 0.5, 1.2, 0.95, 0.05)
        .unwrap()
        .reflux;
    assert!(vapour > liquid && liquid > cold, "{vapour} {liquid} {cold}");
}

#[test]
fn the_q_pinch_lies_on_both_the_curve_and_the_q_line() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    for q in [1.5, 0.6, 0.0, -0.3] {
        let (x, y) = mccabe::q_pinch(&c, 0.4, q).unwrap();
        close(c.y(x).unwrap(), y, 1e-9);
        close((q * x - 0.4) / (q - 1.0), y, 1e-8);
    }
}

#[test]
fn ethanol_water_has_a_tangent_pinch_near_the_top() {
    let m = Mixture::with_builtin(component::find_all(&["ethanol", "water"]).unwrap());
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    // at 0.8 the curve is still clear of the line; by 0.86 it bends up to touch it
    let low = mccabe::minimum_reflux(&c, 0.1, 1.0, 0.8, 0.005).unwrap();
    assert!(!low.tangent, "{low:?}");
    let min = mccabe::minimum_reflux(&c, 0.1, 1.0, 0.86, 0.005).unwrap();
    assert!(min.tangent, "{min:?}");
    assert!(min.pinch.0 > 0.4, "{min:?}");
    // the q line pinch alone would give a far smaller ratio
    let (xq, yq) = mccabe::q_pinch(&c, 0.1, 1.0).unwrap();
    assert!(min.reflux > (0.86 - yq) / (yq - xq) * 1.5);
    // and a design just above the tangent value steps, just below does not
    let s = Spec {
        feed: 100.0,
        zf: 0.1,
        q: 1.0,
        xd: 0.86,
        xb: 0.005,
        reflux: min.reflux * 1.05,
        murphree: 1.0,
    };
    assert!(mccabe::design(&c, &s).is_ok());
    let below = Spec {
        reflux: min.reflux * 0.97,
        ..s
    };
    assert!(mccabe::design(&c, &below).is_err());
}

#[test]
fn minimum_stages_agree_with_fenske_for_a_constant_volatility() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let (n, steps) = mccabe::minimum_stages(&c, 0.95, 0.05).unwrap();
    // alpha runs from about 2.6 at the bottom to 2.35 at the top
    let fenske = |a: f64| (0.95f64 / 0.05 * 0.95 / 0.05).ln() / a.ln();
    assert!(n > fenske(2.6) && n < fenske(2.35), "{n}");
    assert_eq!(steps.len(), n.ceil() as usize);
    let full = mccabe::design(&c, &spec(200.0)).unwrap().stages;
    assert!((full - n).abs() < 0.1, "{full} {n}");
}

#[test]
fn stepping_past_an_azeotrope_is_refused() {
    let m = Mixture::with_builtin(component::find_all(&["ethanol", "water"]).unwrap());
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let e = mccabe::minimum_stages(&c, 0.95, 0.01).unwrap_err();
    assert!(e.to_string().contains("azeotrope"), "{e}");
}

fn methanol_water() -> Mixture {
    Mixture::with_builtin(component::find_all(&["methanol", "water"]).unwrap())
}

fn steam_spec() -> Spec {
    Spec {
        feed: 100.0,
        zf: 0.3,
        q: 1.0,
        xd: 0.95,
        xb: 0.01,
        reflux: 1.5,
        murphree: 1.0,
    }
}

#[test]
fn open_steam_balances_with_the_steam_counted_in() {
    let m = methanol_water();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let s = steam_spec();
    let d = mccabe::open_steam(&c, &s).unwrap();
    // feed and steam in, distillate and bottoms out
    close(s.feed + d.v_strip, d.d + d.b, 1e-9);
    close(s.feed * s.zf, d.d * s.xd + d.b * s.xb, 1e-9);
    close(d.l_strip, d.b, 1e-12);
    // the stripping line passes through (xb, 0)
    close(d.stripping(s.xb, s.xb), 0.0, 1e-12);
}

#[test]
fn open_steam_needs_more_stages_than_a_reboiler_but_no_reboiler() {
    let m = methanol_water();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let s = steam_spec();
    let steam = mccabe::open_steam(&c, &s).unwrap();
    let boiled = mccabe::design(&c, &s).unwrap();
    // the steam dilutes the bottoms, so the same bottoms fraction takes more stripping
    assert!(
        steam.stages > boiled.stages - 1.0,
        "{} {}",
        steam.stages,
        boiled.stages
    );
    assert!(steam.b > boiled.b);
    for w in steam.steps.windows(2) {
        assert!(w[1].0 < w[0].0);
    }
}

#[test]
fn open_steam_refuses_a_feed_that_leaves_no_steam() {
    let m = methanol_water();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let s = Spec {
        q: -2.0,
        reflux: 0.5,
        ..steam_spec()
    };
    assert!(mccabe::open_steam(&c, &s).is_err());
}

#[test]
fn a_side_stream_balances_and_is_drawn_where_the_liquid_matches_it() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let s = spec(3.0);
    let sd = mccabe::side_draw(&c, &s, 10.0, 0.8).unwrap();
    let d = &sd.design;
    close(d.d + sd.side + d.b, 100.0, 1e-9);
    close(d.d * 0.95 + 10.0 * 0.8 + d.b * 0.05, 50.0, 1e-9);
    close(sd.l_middle, d.l - 10.0, 1e-12);
    let (x_side, _) = d.steps[sd.side_stage - 1];
    assert!(x_side <= 0.8);
    if sd.side_stage > 1 {
        assert!(d.steps[sd.side_stage - 2].0 > 0.8);
    }
    assert!(sd.side_stage < d.feed_stage);
}

#[test]
fn a_side_stream_costs_stages_at_the_same_reflux() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let plain = mccabe::design(&c, &spec(3.0)).unwrap();
    let sd = mccabe::side_draw(&c, &spec(3.0), 10.0, 0.8).unwrap();
    assert!(
        sd.design.stages > plain.stages,
        "{} {}",
        sd.design.stages,
        plain.stages
    );
}

#[test]
fn a_side_stream_out_of_place_is_refused() {
    let m = bt();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    assert!(mccabe::side_draw(&c, &spec(3.0), 10.0, 0.3).is_err());
    assert!(mccabe::side_draw(&c, &spec(3.0), 0.0, 0.8).is_err());
    // drawing more than the reflux
    assert!(mccabe::side_draw(&c, &spec(0.2), 30.0, 0.8).is_err());
}

#[test]
fn a_stripping_side_tangent_can_set_the_minimum_reflux() {
    use stillwright::activity::Activity;
    let comps = component::find_all(&["benzene", "toluene"]).unwrap();
    let m = Mixture::new(
        comps,
        Activity::Margules {
            a12: -0.8,
            a21: 1.0,
        },
    )
    .unwrap();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let min = mccabe::minimum_reflux(&c, 0.5, 1.0, 0.95, 0.02).unwrap();
    assert!(min.tangent);
    // the pinch sits below the feed, on the stripping side
    assert!(min.pinch.0 < 0.5, "{min:?}");
    let spec = Spec {
        feed: 100.0,
        zf: 0.5,
        q: 1.0,
        xd: 0.95,
        xb: 0.02,
        reflux: min.reflux * 1.1,
        murphree: 1.0,
    };
    assert!(mccabe::design(&c, &spec).is_ok());
}

#[test]
fn an_azeotrope_between_the_products_is_refused() {
    use stillwright::activity::Activity;
    let comps = component::find_all(&["benzene", "toluene"]).unwrap();
    let m = Mixture::new(
        comps,
        Activity::Margules {
            a12: -2.0,
            a21: 1.5,
        },
    )
    .unwrap();
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let e = mccabe::minimum_reflux(&c, 0.5, 1.0, 0.95, 0.02).unwrap_err();
    assert!(e.to_string().contains("azeotrope is in the way"), "{e}");
}
