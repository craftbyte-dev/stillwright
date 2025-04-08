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
