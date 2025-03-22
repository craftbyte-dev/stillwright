mod common;

use common::close;
use stillwright::component;
use stillwright::vle::Mixture;

fn bt() -> Mixture {
    Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap())
}

#[test]
fn a_pure_liquid_boils_at_its_own_boiling_point() {
    let m = bt();
    let e = m.bubble_t(&[1.0, 0.0], 101.325).unwrap();
    close(e.t, m.components[0].normal_boiling_point(), 1e-9);
    let e = m.dew_t(&[0.0, 1.0], 101.325).unwrap();
    close(e.t, m.components[1].normal_boiling_point(), 1e-9);
}

#[test]
fn benzene_toluene_at_one_atmosphere() {
    // a textbook check: equimolar liquid boils near 92 C with y about 0.71 benzene
    let e = bt().bubble_t(&[0.5, 0.5], 101.325).unwrap();
    assert!((e.t - 273.15 - 92.2).abs() < 0.5, "{}", e.t);
    close(e.y[0], 0.713, 0.01);
    close(e.y.iter().sum::<f64>(), 1.0, 1e-12);
}

#[test]
fn bubble_and_dew_points_bracket_the_two_phase_region() {
    let m = bt();
    for z in [0.1, 0.3, 0.5, 0.7, 0.9] {
        let b = m.bubble_t(&[z, 1.0 - z], 101.325).unwrap();
        let d = m.dew_t(&[z, 1.0 - z], 101.325).unwrap();
        assert!(b.t < d.t, "{z}");
        // the dew liquid is richer in toluene than the vapour
        assert!(d.x[0] < z);
    }
}

#[test]
fn bubble_t_and_bubble_p_agree() {
    let m = bt();
    let x = [0.37, 0.63];
    let a = m.bubble_t(&x, 80.0).unwrap();
    let b = m.bubble_p(&x, a.t).unwrap();
    close(b.p, 80.0, 1e-9);
    close(b.y[0], a.y[0], 1e-9);
}

#[test]
fn dew_t_and_dew_p_agree() {
    let m = bt();
    let y = [0.62, 0.38];
    let a = m.dew_t(&y, 150.0).unwrap();
    let b = m.dew_p(&y, a.t).unwrap();
    close(b.p, 150.0, 1e-8);
    close(b.x[0], a.x[0], 1e-8);
}

#[test]
fn a_bubble_vapour_has_its_liquid_as_the_dew_liquid() {
    let m = bt();
    let b = m.bubble_t(&[0.25, 0.75], 101.325).unwrap();
    let d = m.dew_t(&b.y, 101.325).unwrap();
    close(d.t, b.t, 1e-8);
    close(d.x[0], 0.25, 1e-8);
}

#[test]
fn fractions_are_scaled_and_bad_ones_refused() {
    let m = bt();
    let a = m.bubble_t(&[2.0, 2.0], 101.325).unwrap();
    assert_eq!(a.x, vec![0.5, 0.5]);
    assert!(m.bubble_t(&[0.5], 101.325).is_err());
    assert!(m.bubble_t(&[-0.1, 1.1], 101.325).is_err());
    assert!(m.dew_t(&[0.0, 0.0], 101.325).is_err());
}

#[test]
fn three_components_bubble_between_the_extremes() {
    let m = Mixture::ideal(component::find_all(&["n-pentane", "n-hexane", "n-heptane"]).unwrap());
    let e = m.bubble_t(&[0.3, 0.4, 0.3], 101.325).unwrap();
    let lo = m.components[0].normal_boiling_point();
    let hi = m.components[2].normal_boiling_point();
    assert!(e.t > lo && e.t < hi);
    assert!(e.y[0] > 0.3 && e.y[2] < 0.3);
    let k = e.k();
    assert!(k[0] > 1.0 && k[2] < 1.0);
}

#[test]
fn relative_volatility_of_benzene_to_toluene_is_near_two_and_a_half() {
    let m = bt();
    let e = m.bubble_t(&[0.5, 0.5], 101.325).unwrap();
    let a = m.alpha(0, 1, &e.x, e.t, e.p);
    assert!(a > 2.3 && a < 2.6, "{a}");
    assert_eq!(m.index("toluene"), Some(1));
    assert_eq!(m.index("water"), None);
}

#[test]
fn the_txy_curve_runs_from_the_heavy_to_the_light_boiling_point() {
    let m = bt();
    let curve = m.txy(101.325, 21).unwrap();
    assert_eq!(curve.len(), 21);
    for w in curve.windows(2) {
        assert!(w[1].t < w[0].t);
        assert!(w[1].y[0] > w[0].y[0]);
    }
    let three = Mixture::ideal(component::find_all(&["water", "methanol", "ethanol"]).unwrap());
    assert!(three.txy(101.325, 5).is_err());
}
