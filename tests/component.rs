mod common;

use common::close;
use stillwright::component::{self, library};
use stillwright::units::ZERO_CELSIUS;
use stillwright::Error;

fn nbp_c(name: &str) -> f64 {
    component::find(name).unwrap().normal_boiling_point() - ZERO_CELSIUS
}

#[test]
fn normal_boiling_points_match_the_handbooks() {
    for (name, want) in [
        ("water", 100.0),
        ("methanol", 64.7),
        ("ethanol", 78.3),
        ("benzene", 80.1),
        ("toluene", 110.6),
        ("n-hexane", 68.7),
        ("n-heptane", 98.4),
        ("acetone", 56.1),
        ("p-xylene", 138.4),
    ] {
        let got = nbp_c(name);
        assert!((got - want).abs() < 0.6, "{name}: {got} against {want}");
    }
}

#[test]
fn vapour_pressure_and_saturation_temperature_invert_each_other() {
    for c in library() {
        for t_c in [
            c.antoine.t_min,
            0.5 * (c.antoine.t_min + c.antoine.t_max),
            c.antoine.t_max,
        ] {
            let t = t_c + ZERO_CELSIUS;
            close(c.tsat(c.psat(t)), t, 1e-10);
        }
    }
}

#[test]
fn benzene_at_its_boiling_point_is_one_atmosphere() {
    let bz = component::find("benzene").unwrap();
    close(bz.psat(bz.normal_boiling_point()), 101.325, 1e-12);
    // 25 C: 95.2 mmHg in the tables
    close(bz.psat(298.15), 95.2 * 101.325 / 760.0, 0.01);
}

#[test]
fn the_slope_of_ln_p_matches_a_finite_difference() {
    let tol = component::find("toluene").unwrap();
    let t = 370.0;
    let h = 1e-3;
    let fd = (tol.psat(t + h).ln() - tol.psat(t - h).ln()) / (2.0 * h);
    close(tol.antoine.dlnp_dt(t), fd, 1e-7);
}

#[test]
fn watson_scales_the_heat_of_vaporisation() {
    let w = component::find("water").unwrap();
    close(w.hvap_at(w.normal_boiling_point()), 40660.0, 1e-12);
    // at 25 C the steam tables give 43.99 kJ/mol
    close(w.hvap_at(298.15), 43990.0, 0.02);
    assert_eq!(w.hvap_at(w.tc + 1.0), 0.0);
}

#[test]
fn the_range_check_has_a_degree_of_slack() {
    let w = component::find("water").unwrap();
    assert!(w.antoine.covers(373.15));
    assert!(w.antoine.covers(373.15 + 0.9));
    assert!(!w.antoine.covers(373.15 + 1.5));
}

#[test]
fn names_aliases_and_spellings_all_find_the_component() {
    for n in [
        "n-hexane", "N-Hexane", "nhexane", "hexane", "nC6", " hexane ",
    ] {
        assert_eq!(component::find(n).unwrap().name, "n-hexane", "{n}");
    }
    assert_eq!(component::find("IPA").unwrap().name, "isopropanol");
    assert_eq!(
        component::find("ethyl acetate").unwrap().name,
        "ethyl acetate"
    );
    assert_eq!(
        component::find("ethylacetate").unwrap().name,
        "ethyl acetate"
    );
}

#[test]
fn an_unknown_name_and_a_repeat_are_refused() {
    assert_eq!(
        component::find("unobtainium"),
        Err(Error::UnknownComponent("unobtainium".into()))
    );
    let e = component::find_all(&["benzene", "bz"]).unwrap_err();
    assert!(e.to_string().contains("benzene is listed twice"), "{e}");
    let two = component::find_all(&["toluene", "benzene"]).unwrap();
    assert_eq!(two[0].name, "toluene");
}

#[test]
fn the_library_is_sorted_by_boiling_point_and_has_sane_properties() {
    let all = library();
    assert!(all.len() >= 25);
    for w in all.windows(2) {
        assert!(w[0].normal_boiling_point() <= w[1].normal_boiling_point());
    }
    for c in &all {
        assert!(c.normal_boiling_point() < c.tc, "{}", c.name);
        assert!(c.cp_liquid > c.cp_vapour, "{}", c.name);
        assert!(c.antoine.t_min < c.antoine.t_max, "{}", c.name);
        assert!(c.molar_mass > 10.0 && c.density > 400.0, "{}", c.name);
    }
    assert_eq!(all[0].name, "propane");
}

#[test]
fn water_above_its_boiling_point_follows_the_steam_tables() {
    let w = component::find("water").unwrap();
    // 476.2 kPa at 150 C and 1554.9 kPa at 200 C
    close(w.psat(423.15), 476.2, 0.01);
    close(w.psat(473.15), 1554.9, 0.015);
    for p in [80.0, 101.325, 105.0, 120.0, 500.0, 1500.0] {
        close(w.psat(w.tsat(p)), p, 1e-8);
    }
    assert!(w.covers(473.15));
    assert_eq!(w.fitted_to(), 374.0);
}

#[test]
fn the_two_water_fits_join_without_a_step() {
    let w = component::find("water").unwrap();
    let mut last = w.psat(360.0).ln();
    let mut last_slope = f64::NAN;
    for i in 1..=80 {
        let t = 360.0 + 0.5 * i as f64;
        let now = w.psat(t).ln();
        let slope = (now - last) / 0.5;
        assert!(slope > 0.0);
        if last_slope.is_finite() {
            // the slope of ln P drifts slowly, never jumps
            assert!(
                (slope - last_slope).abs() < 2e-3,
                "{t}: {slope} {last_slope}"
            );
        }
        last = now;
        last_slope = slope;
    }
}

#[test]
fn a_component_with_one_fit_reports_that_fit() {
    let b = component::find("benzene").unwrap();
    assert!(b.antoine_high.is_none());
    assert_eq!(b.fitted_to(), b.antoine.t_max);
    assert!(!b.covers(500.0));
}

#[test]
fn components_can_be_chosen_by_boiling_range() {
    let all = component::boiling_between(None);
    assert_eq!(all.len(), library().len());
    let mid = component::boiling_between(Some((333.15, 393.15)));
    assert!(mid.iter().all(|c| {
        let t = c.normal_boiling_point();
        (333.15..=393.15).contains(&t)
    }));
    let names: Vec<&str> = mid.iter().map(|c| c.name.as_str()).collect();
    assert!(names.contains(&"benzene") && names.contains(&"water") && names.contains(&"toluene"));
    assert!(!names.contains(&"n-pentane") && !names.contains(&"p-xylene"));
    // the ends may be given either way round
    assert_eq!(component::boiling_between(Some((393.15, 333.15))), mid);
    assert!(component::boiling_between(Some((150.0, 160.0))).is_empty());
}
