mod common;

use common::close;
use stillwright::component;
use stillwright::shortcut::{self, Keys};
use stillwright::vle::Mixture;

fn paraffins() -> Mixture {
    Mixture::ideal(
        component::find_all(&["n-pentane", "n-hexane", "n-heptane", "n-octane"]).unwrap(),
    )
}

fn keys() -> Keys {
    Keys {
        light: 1,
        heavy: 2,
        light_recovery: 0.98,
        heavy_recovery: 0.98,
    }
}

#[test]
fn the_keys_leave_by_their_recoveries() {
    let feed = [20.0, 30.0, 30.0, 20.0];
    let s = shortcut::fenske(&paraffins(), &feed, 101.325, keys()).unwrap();
    close(s.d[1], 29.4, 1e-12);
    close(s.b[2], 29.4, 1e-12);
    for (i, f) in feed.iter().enumerate() {
        close(s.d[i] + s.b[i], *f, 1e-12);
    }
    close(s.distillate() + s.bottoms(), 100.0, 1e-12);
}

#[test]
fn non_keys_go_almost_entirely_to_their_own_end() {
    let s = shortcut::fenske(&paraffins(), &[20.0, 30.0, 30.0, 20.0], 101.325, keys()).unwrap();
    assert!(s.d[0] / 20.0 > 0.999, "{}", s.d[0]);
    assert!(s.b[3] / 20.0 > 0.999, "{}", s.b[3]);
}

#[test]
fn the_fenske_count_follows_from_the_mean_volatility() {
    let s = shortcut::fenske(&paraffins(), &[20.0, 30.0, 30.0, 20.0], 101.325, keys()).unwrap();
    let want = (0.98f64 / 0.02 * 0.98 / 0.02).ln() / s.alpha[1].ln();
    close(s.nmin, want, 1e-9);
    // hexane over heptane is about 2.2 to 2.5
    assert!(s.alpha[1] > 2.0 && s.alpha[1] < 2.7, "{}", s.alpha[1]);
    assert_eq!(s.alpha[2], 1.0);
    assert!(s.alpha[0] > s.alpha[1] && s.alpha[3] < 1.0);
}

#[test]
fn the_top_is_colder_than_the_bottom() {
    let s = shortcut::fenske(&paraffins(), &[20.0, 30.0, 30.0, 20.0], 101.325, keys()).unwrap();
    assert!(s.t_top < s.t_bottom);
    let xd = s.xd();
    let xb = s.xb();
    close(xd.iter().sum::<f64>(), 1.0, 1e-12);
    close(xb.iter().sum::<f64>(), 1.0, 1e-12);
}

#[test]
fn a_binary_matches_the_mccabe_minimum() {
    use stillwright::mccabe::{self, Curve};
    let m = Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap());
    // 95 percent in each product from an equimolar feed
    let k = Keys {
        light: 0,
        heavy: 1,
        light_recovery: 0.95,
        heavy_recovery: 0.95,
    };
    let s = shortcut::fenske(&m, &[50.0, 50.0], 101.325, k).unwrap();
    let (n, _) = mccabe::minimum_stages(
        &Curve {
            mix: &m,
            p: 101.325,
        },
        0.95,
        0.05,
    )
    .unwrap();
    assert!((s.nmin - n).abs() < 0.3, "{} {n}", s.nmin);
}

#[test]
fn tighter_recoveries_need_more_stages() {
    let feed = [20.0, 30.0, 30.0, 20.0];
    let loose = shortcut::fenske(&paraffins(), &feed, 101.325, keys())
        .unwrap()
        .nmin;
    let k = Keys {
        light_recovery: 0.999,
        heavy_recovery: 0.999,
        ..keys()
    };
    let tight = shortcut::fenske(&paraffins(), &feed, 101.325, k)
        .unwrap()
        .nmin;
    assert!(tight > loose * 1.5, "{loose} {tight}");
}

#[test]
fn keys_in_the_wrong_order_or_out_of_range_are_refused() {
    let feed = [20.0, 30.0, 30.0, 20.0];
    let swapped = Keys {
        light: 2,
        heavy: 1,
        ..keys()
    };
    let e = shortcut::fenske(&paraffins(), &feed, 101.325, swapped).unwrap_err();
    assert!(e.to_string().contains("not more volatile"), "{e}");
    let same = Keys { heavy: 1, ..keys() };
    assert!(shortcut::fenske(&paraffins(), &feed, 101.325, same).is_err());
    let full = Keys {
        light_recovery: 1.0,
        ..keys()
    };
    assert!(shortcut::fenske(&paraffins(), &feed, 101.325, full).is_err());
    assert!(shortcut::fenske(&paraffins(), &feed[..3], 101.325, keys()).is_err());
    assert!(shortcut::fenske(&paraffins(), &[20.0, -1.0, 30.0, 20.0], 101.325, keys()).is_err());
}

#[test]
fn a_component_missing_from_the_feed_stays_missing() {
    let s = shortcut::fenske(&paraffins(), &[0.0, 40.0, 40.0, 20.0], 101.325, keys()).unwrap();
    assert_eq!(s.d[0], 0.0);
    assert_eq!(s.b[0], 0.0);
}

#[test]
fn the_underwood_root_satisfies_the_feed_equation() {
    let feed = [20.0, 30.0, 30.0, 20.0];
    let z: Vec<f64> = feed.iter().map(|f| f / 100.0).collect();
    let s = shortcut::fenske(&paraffins(), &feed, 101.325, keys()).unwrap();
    let u = shortcut::underwood(&s, &z, 1.0, keys()).unwrap();
    assert_eq!(u.thetas.len(), 1);
    let t = u.thetas[0];
    assert!(t > 1.0 && t < s.alpha[1]);
    let sum: f64 = s.alpha.iter().zip(&z).map(|(a, z)| a * z / (a - t)).sum();
    assert!(sum.abs() < 1e-9, "{sum}");
    assert!(u.reflux_min > 0.3 && u.reflux_min < 3.0, "{}", u.reflux_min);
}

#[test]
fn a_binary_underwood_minimum_is_near_the_mccabe_pinch() {
    use stillwright::mccabe::{self, Curve};
    let m = Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap());
    let k = Keys {
        light: 0,
        heavy: 1,
        light_recovery: 0.95,
        heavy_recovery: 0.95,
    };
    let s = shortcut::fenske(&m, &[50.0, 50.0], 101.325, k).unwrap();
    let u = shortcut::underwood(&s, &[0.5, 0.5], 1.0, k).unwrap();
    let curve = Curve {
        mix: &m,
        p: 101.325,
    };
    let r = mccabe::minimum_reflux(&curve, 0.5, 1.0, 0.95, 0.05)
        .unwrap()
        .reflux;
    // the McCabe curve's volatility at the pinch differs from the mean, so allow a tenth
    assert!((u.reflux_min - r).abs() / r < 0.1, "{} {r}", u.reflux_min);
}

#[test]
fn a_vapour_feed_raises_the_underwood_minimum() {
    let feed = [20.0, 30.0, 30.0, 20.0];
    let z: Vec<f64> = feed.iter().map(|f| f / 100.0).collect();
    let s = shortcut::fenske(&paraffins(), &feed, 101.325, keys()).unwrap();
    let liquid = shortcut::underwood(&s, &z, 1.0, keys()).unwrap().reflux_min;
    let vapour = shortcut::underwood(&s, &z, 0.0, keys()).unwrap().reflux_min;
    assert!(vapour > liquid);
}

#[test]
fn a_component_between_the_keys_gives_a_second_root() {
    let m = Mixture::ideal(
        component::find_all(&["n-pentane", "n-hexane", "cyclohexane", "n-heptane"]).unwrap(),
    );
    let feed = [25.0, 25.0, 25.0, 25.0];
    let z = [0.25; 4];
    // hexane and heptane as keys leave cyclohexane between them
    let k = Keys {
        light: 1,
        heavy: 3,
        light_recovery: 0.95,
        heavy_recovery: 0.95,
    };
    let s = shortcut::fenske(&m, &feed, 101.325, k).unwrap();
    assert!(s.alpha[2] > 1.0 && s.alpha[2] < s.alpha[1]);
    let u = shortcut::underwood(&s, &z, 1.0, k).unwrap();
    assert_eq!(u.thetas.len(), 2);
    assert!(u.thetas[0] > s.alpha[2] && u.thetas[1] < s.alpha[2]);
    // the cyclohexane splits between the products rather than going one way
    assert!(s.d[2] > 1.0 && s.b[2] > 1.0, "{} {}", s.d[2], s.b[2]);
}

#[test]
fn gilliland_runs_from_the_minimum_stages_to_infinity() {
    // at a vast reflux the stages approach the minimum
    let n = shortcut::gilliland(10.0, 1.0, 1e6).unwrap();
    assert!((n - 10.0).abs() < 0.05, "{n}");
    // close to the minimum reflux the count runs away
    let near = shortcut::gilliland(10.0, 1.0, 1.001).unwrap();
    assert!(near > 60.0, "{near}");
    assert!(shortcut::gilliland(10.0, 1.0, 1.0).is_err());
}

#[test]
fn gilliland_at_the_usual_working_reflux_is_about_twice_the_minimum_stages() {
    let n = shortcut::gilliland(10.0, 1.0, 1.3).unwrap();
    // X = 0.13, Molokanov Y = 0.524
    let x: f64 = 0.3 / 2.3;
    let y = 1.0 - (((1.0 + 54.4 * x) / (11.0 + 117.2 * x)) * ((x - 1.0) / x.sqrt())).exp();
    close(n, (10.0 + y) / (1.0 - y), 1e-12);
    assert!(n > 21.5 && n < 22.5, "{n}");
}

#[test]
fn the_full_shortcut_places_the_feed_inside_the_column() {
    let feed = [20.0, 30.0, 30.0, 20.0];
    let r = shortcut::design(&paraffins(), &feed, 101.325, 1.0, keys(), |rmin| 1.3 * rmin).unwrap();
    close(r.reflux, 1.3 * r.underwood.reflux_min, 1e-12);
    close(r.above_feed + r.below_feed, r.stages, 1e-12);
    assert!(r.stages > r.split.nmin * 1.5);
    let f = r.feed_stage();
    assert!(f > 1 && (f as f64) < r.stages, "{f}");
}

#[test]
fn kirkbride_moves_the_feed_up_for_a_lean_light_key() {
    let lean = [5.0, 10.0, 45.0, 40.0];
    let rich = [40.0, 45.0, 10.0, 5.0];
    let a = shortcut::design(&paraffins(), &lean, 101.325, 1.0, keys(), |r| 1.3 * r).unwrap();
    let b = shortcut::design(&paraffins(), &rich, 101.325, 1.0, keys(), |r| 1.3 * r).unwrap();
    let share = |s: &shortcut::Shortcut| s.above_feed / s.stages;
    assert!(share(&a) < share(&b), "{} {}", share(&a), share(&b));
}
