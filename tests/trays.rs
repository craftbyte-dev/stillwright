mod common;

use common::close;
use stillwright::design;
use stillwright::props::Phases;
use stillwright::spec;
use stillwright::trays::{self, Load};

fn load() -> Load {
    // a light hydrocarbon section: 300 kmol/h each way
    Load {
        vapour: 300.0,
        liquid: 270.0,
        props: Phases {
            rho_l: 620.0,
            rho_v: 6.0,
            m_l: 80.0,
            m_v: 75.0,
            mu_l: 0.2,
            sigma: 12.0,
        },
    }
}

#[test]
fn fairs_curve_matches_the_chart_at_two_points() {
    // 24 inch spacing at a flow parameter of 0.1 reads 0.3 to 0.36 ft/s on the chart
    let c = trays::csb_flood(0.6096, 0.1);
    assert!(c > 0.085 && c < 0.115, "{c}");
    // the curve itself, worked by hand: 0.0105 + 8.127e-4 x 126.7 x exp(-0.2111)
    close(
        c,
        0.0105 + 8.127e-4 * 609.6f64.powf(0.755) * (-1.463 * 0.1f64.powf(0.842)).exp(),
        1e-12,
    );
    // and the capacity falls away at high liquid loads
    assert!(trays::csb_flood(0.6096, 1.0) < 0.5 * c);
    // wider spacing gives more capacity
    assert!(trays::csb_flood(0.9, 0.1) > c);
}

#[test]
fn the_downcomer_share_grows_with_the_liquid() {
    assert_eq!(trays::downcomer_fraction(0.05), 0.1);
    close(trays::downcomer_fraction(0.55), 0.15, 1e-12);
    assert_eq!(trays::downcomer_fraction(1.5), 0.2);
}

#[test]
fn the_flow_parameter_is_on_a_mass_basis() {
    let l = load();
    let want = (270.0 * 80.0) / (300.0 * 75.0) * (6.0f64 / 620.0).sqrt();
    close(l.flow_parameter(), want, 1e-12);
    close(l.vapour_volume(), 300.0 * 75.0 / 3600.0 / 6.0, 1e-12);
}

#[test]
fn a_sized_section_runs_at_the_fraction_of_flood_it_was_sized_for() {
    let l = load();
    let s = trays::size(&l, 0.6, 0.8, 1.0).unwrap();
    close(trays::percent_flood(&l, 0.6, s.diameter, 1.0), 0.8, 1e-9);
    assert!(s.diameter > 1.0 && s.diameter < 3.0, "{}", s.diameter);
    close(s.net_area, s.area * (1.0 - s.downcomer_fraction), 1e-12);
}

#[test]
fn foaming_and_a_lower_surface_tension_widen_the_tower() {
    let l = load();
    let base = trays::size(&l, 0.6, 0.8, 1.0).unwrap().diameter;
    let foamy = trays::size(&l, 0.6, 0.8, 0.75).unwrap().diameter;
    close(foamy, base / 0.75f64.sqrt(), 1e-9);
    let mut thin = l;
    thin.props.sigma = 5.0;
    assert!(trays::size(&thin, 0.6, 0.8, 1.0).unwrap().diameter > base);
}

#[test]
fn bad_sizing_inputs_are_refused() {
    let l = load();
    assert!(trays::size(&l, 0.6, 1.1, 1.0).is_err());
    assert!(trays::size(&l, 0.05, 0.8, 1.0).is_err());
    assert!(trays::size(&l, 0.6, 0.8, 1.5).is_err());
}

#[test]
fn diameters_round_up_to_a_fabricators_step() {
    close(trays::standard_diameter(1.21), 1.25, 1e-12);
    close(trays::standard_diameter(1.25), 1.25, 1e-12);
    close(trays::standard_diameter(1.62), 1.7, 1e-12);
    close(trays::standard_diameter(0.4), 0.4, 1e-12);
}

#[test]
fn the_benzene_column_loads_are_heavier_at_the_bottom() {
    let col = spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap();
    let d = design::run(&col).unwrap();
    let (top, bottom) = trays::loads(&col, &d).unwrap();
    assert!(bottom.props.m_l > top.props.m_l);
    assert!(bottom.liquid > top.liquid);
    let a = trays::size(&top, 0.6, 0.8, 1.0).unwrap();
    let b = trays::size(&bottom, 0.6, 0.8, 1.0).unwrap();
    assert!(a.diameter > 1.0 && a.diameter < 3.5, "{}", a.diameter);
    assert!(b.flow_parameter > a.flow_parameter);
}

use stillwright::trays::Layout;

#[test]
fn the_layout_areas_add_up() {
    let t = Layout::standard(2.0, 0.6, 0.12);
    close(t.area(), std::f64::consts::PI, 1e-12);
    close(t.net_area() + t.downcomer_area(), t.area(), 1e-12);
    close(t.active_area(), t.area() * 0.76, 1e-12);
    close(t.hole_area(), 0.1 * t.active_area(), 1e-12);
    assert!(t.validate().is_ok());
}

#[test]
fn the_weir_length_matches_the_handbook_ratio() {
    // a downcomer of 12 percent of the area has a weir about 0.77 of the diameter
    let t = Layout::standard(2.0, 0.6, 0.12);
    close(t.weir_length() / 2.0, 0.77, 0.01);
    // and of 10 percent about 0.73
    let t = Layout::standard(1.0, 0.6, 0.10);
    close(t.weir_length(), 0.727, 0.01);
    // the chord cuts off exactly the downcomer
    let a = t.chord_angle();
    close((a - a.sin()) / (2.0 * std::f64::consts::PI), 0.10, 1e-9);
}

#[test]
fn a_silly_layout_is_refused() {
    let mut t = Layout::standard(2.0, 0.6, 0.12);
    t.weir_height = 0.4;
    assert!(t.validate().is_err());
    let mut t = Layout::standard(2.0, 0.6, 0.12);
    t.hole_fraction = 0.5;
    assert!(t.validate().is_err());
    assert!(Layout::standard(2.0, 0.6, 0.6).validate().is_err());
}

#[test]
fn the_weir_crest_follows_francis() {
    // 10 kg/s of 800 kg/m3 liquid over a 1.2 m weir: 750 x (0.0104)^(2/3) = 35.7 mm
    let how = trays::weir_crest(10.0, 800.0, 1.2);
    close(how, 0.750 * (10.0f64 / 960.0).powf(2.0 / 3.0), 1e-12);
    assert!((how - 0.0357).abs() < 0.0005, "{how}");
}

#[test]
fn the_weep_constant_rises_with_the_clear_liquid() {
    assert!(trays::weep_constant(0.0) < trays::weep_constant(0.05));
    // Sinnott reads 30.6 at 59 mm
    assert!((trays::weep_constant(0.059) - 30.6).abs() < 0.2);
    assert!(trays::weep_constant(0.5) < 31.5);
}

#[test]
fn a_tray_with_too_many_holes_weeps_at_turndown() {
    let l = load();
    let s = trays::size(&l, 0.6, 0.8, 1.0).unwrap();
    let mut t = Layout::standard(s.diameter, 0.6, s.downcomer_fraction);
    let fine = trays::weeping(&t, &l, 0.7);
    assert!(!fine.weeps(), "{fine:?}");
    t.hole_fraction = 0.2;
    let open = trays::weeping(&t, &l, 0.3);
    assert!(open.weeps(), "{open:?}");
    assert!(open.hole_velocity < fine.hole_velocity);
}
