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

#[test]
fn the_orifice_coefficient_reads_0_84_at_the_usual_point() {
    let mut t = Layout::standard(2.0, 0.6, 0.12);
    t.plate_thickness = t.hole_diameter;
    close(trays::orifice_coefficient(&t), 0.84, 1e-12);
    t.plate_thickness = 4.0 * t.hole_diameter;
    assert_eq!(trays::orifice_coefficient(&t), 0.95);
}

#[test]
fn the_heads_add_to_the_pressure_drop() {
    let l = load();
    let s = trays::size(&l, 0.6, 0.8, 1.0).unwrap();
    let t = Layout::standard(s.diameter, 0.6, s.downcomer_fraction);
    let h = trays::hydraulics(&t, &l, 0.7, 1.0);
    close(h.head, h.dry + t.weir_height + h.crest + h.residual, 1e-12);
    close(h.pressure_drop, 9.81 * h.head * 620.0, 1e-9);
    close(h.residual, 12.5 / 620.0, 1e-12);
    // a light hydrocarbon tray drops about 0.4 to 1 kPa
    assert!(
        h.pressure_drop > 300.0 && h.pressure_drop < 1200.0,
        "{}",
        h.pressure_drop
    );
    close(h.flood, 0.8, 1e-9);
    assert!(h.problems().is_empty(), "{:?}", h.problems());
}

#[test]
fn a_heavy_liquid_load_backs_up_the_downcomer() {
    let mut l = load();
    l.liquid = 3000.0;
    let s = trays::size(&l, 0.45, 0.8, 1.0).unwrap();
    let t = Layout::standard(s.diameter, 0.45, 0.1);
    let h = trays::hydraulics(&t, &l, 0.7, 1.0);
    let problems = h.problems().join("; ");
    assert!(problems.contains("downcomer"), "{problems}");
}

#[test]
fn an_undersized_tower_reports_flooding() {
    let l = load();
    let s = trays::size(&l, 0.6, 0.8, 1.0).unwrap();
    let t = Layout::standard(s.diameter * 0.85, 0.6, s.downcomer_fraction);
    let h = trays::hydraulics(&t, &l, 0.7, 1.0);
    assert!(h.flood > 1.0);
    assert!(h.problems()[0].contains("of flood"), "{:?}", h.problems());
}

#[test]
fn the_chosen_open_area_stops_weeping_with_the_least_margin() {
    let l = load();
    let s = trays::size(&l, 0.6, 0.8, 1.0).unwrap();
    let mut t = Layout::standard(s.diameter, 0.6, s.downcomer_fraction);
    let f = trays::open_area_for(&t, &[&l], 0.6).unwrap();
    t.hole_fraction = f;
    assert!(!trays::weeping(&t, &l, 0.6).weeps());
    t.hole_fraction = f + 0.01;
    if f + 0.01 <= 0.15 {
        assert!(trays::weeping(&t, &l, 0.6).weeps());
    }
    // a vapour so thin that even the fewest holes weep
    let mut thin = l;
    thin.vapour = 20.0;
    assert_eq!(trays::open_area_for(&t, &[&thin], 0.5), None);
}

#[test]
fn every_tray_of_a_simulated_column_is_rated() {
    use stillwright::rigorous::{self, Setup};
    let col = spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap();
    let d = design::run(&col).unwrap();
    let setup = Setup::from_design(&col, &d, 0.7);
    let p = rigorous::simulate_energy(&col.mix, &setup).unwrap();
    let loads = trays::stage_loads(&col.mix, &p);
    assert_eq!(loads.len(), setup.stages - 2);
    assert_eq!(loads[0].0, 2);
    let (top, bottom) = trays::loads(&col, &d).unwrap();
    let a = trays::size(&top, 0.6, 0.8, 1.0).unwrap();
    let b = trays::size(&bottom, 0.6, 0.8, 1.0).unwrap();
    let t = Layout::standard(
        trays::standard_diameter(a.diameter.max(b.diameter)),
        0.6,
        0.1,
    );
    let (rated, worst) = trays::rate(&t, &loads, 0.7, 1.0);
    assert_eq!(rated.len(), loads.len());
    let worst = worst.unwrap();
    let most = rated.iter().map(|(_, h)| h.flood).fold(0.0, f64::max);
    assert_eq!(
        rated.iter().find(|(s, _)| *s == worst).unwrap().1.flood,
        most
    );
    // the toluene rich trays below the feed carry the heaviest loads
    assert!(worst > setup.feed_stage, "{worst}");
    assert!(most < 0.9, "{most}");
}

#[test]
fn the_envelope_brackets_the_design_point() {
    let l = load();
    let s = trays::size(&l, 0.6, 0.8, 1.0).unwrap();
    let mut t = Layout::standard(s.diameter, 0.6, s.downcomer_fraction);
    t.hole_fraction = trays::open_area_for(&t, &[&l], 0.7).unwrap();
    let e = trays::envelope(&t, &l, 1.0);
    let (l0, v0) = e.design;
    // at the design liquid rate the tray floods above and weeps below the design vapour
    let near = |line: &[(f64, f64)]| {
        line.iter()
            .min_by(|a, b| (a.0 - l0).abs().total_cmp(&(b.0 - l0).abs()))
            .copied()
            .unwrap()
    };
    let (_, v_flood) = near(&e.flood);
    let (_, v_weep) = near(&e.weep);
    assert!(v_flood > v0 && v_weep < v0, "{v_weep} {v0} {v_flood}");
    // the design runs at 80% of flood along its own L/V; holding the liquid while the vapour
    // rises lowers the flow parameter and lifts the capacity, so the ratio falls a little lower
    let ratio = v0 / v_flood;
    assert!(ratio > 0.7 && ratio < 0.8, "{ratio}");
    // more liquid floods sooner
    assert!(e.flood.first().unwrap().1 > e.flood.last().unwrap().1);
    assert!(!e.backup.is_empty());
    // at the design vapour the downcomer still passes more than the design liquid
    let (x_backup, _) = e
        .backup
        .iter()
        .min_by(|a, b| (a.1 - v0).abs().total_cmp(&(b.1 - v0).abs()))
        .copied()
        .unwrap();
    assert!(x_backup > l0, "{x_backup} {l0}");
    // and more vapour backs the downcomer up sooner
    assert!(e.backup.first().unwrap().0 > e.backup.last().unwrap().0);
}

#[test]
fn the_envelope_draws_its_three_limits() {
    let l = load();
    let s = trays::size(&l, 0.6, 0.8, 1.0).unwrap();
    let t = Layout::standard(s.diameter, 0.6, s.downcomer_fraction);
    let e = trays::envelope(&t, &l, 1.0);
    let text = stillwright::svg::envelope(&e, "a tray");
    assert_eq!(text.matches("<polyline").count(), 4);
    for word in ["flooding", "weeping", "downcomer", "design"] {
        assert!(text.contains(word), "{word}");
    }
}

#[test]
fn laying_out_follows_the_column_settings() {
    let col = spec::load(std::path::Path::new("examples/depentaniser.toml")).unwrap();
    let d = design::run(&col).unwrap();
    let laid = trays::lay_out(&col, &d).unwrap();
    // the example asks for 700 mm spacing and a 60% turndown
    assert_eq!(laid.layout.spacing, 0.7);
    let wider = laid.top_size.diameter.max(laid.bottom_size.diameter);
    assert_eq!(laid.layout.diameter, trays::standard_diameter(wider));
    assert!(!trays::weeping(&laid.layout, &laid.top, 0.6).weeps());
    assert!(!trays::weeping(&laid.layout, &laid.bottom, 0.6).weeps());
    let fixed = std::fs::read_to_string("examples/depentaniser.toml")
        .unwrap()
        .replace("turndown = 0.6", "turndown = 0.6\nopen = 0.09");
    let col = spec::parse(&fixed).unwrap();
    assert_eq!(trays::lay_out(&col, &d).unwrap().layout.hole_fraction, 0.09);
}
