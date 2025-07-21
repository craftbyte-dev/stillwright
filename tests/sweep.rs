mod common;

use stillwright::spec;
use stillwright::sweep;

fn column() -> spec::Column {
    spec::load(std::path::Path::new("examples/benzene-toluene.toml")).unwrap()
}

#[test]
fn stages_fall_and_duty_rises_with_reflux() {
    let points = sweep::run(&column(), 1.05, 3.0, 8).unwrap();
    assert_eq!(points.len(), 8);
    for w in points.windows(2) {
        assert!(w[1].stages < w[0].stages);
        assert!(w[1].reboiler > w[0].reboiler);
        assert!(w[1].reflux > w[0].reflux);
    }
    assert!((points[0].times_minimum - 1.05).abs() < 1e-12);
    assert!((points[7].times_minimum - 3.0).abs() < 1e-12);
}

#[test]
fn the_knee_sits_where_the_curve_flattens() {
    let points = sweep::run(&column(), 1.05, 3.0, 20).unwrap();
    let k = sweep::knee(&points).unwrap();
    assert!(k > 1.05 && k < 2.0, "{k}");
    let flat = vec![
        sweep::Point {
            times_minimum: 1.0,
            reflux: 1.0,
            stages: 10.0,
            feed_stage: 5,
            reboiler: 1.0,
        },
        sweep::Point {
            times_minimum: 2.0,
            reflux: 2.0,
            stages: 9.5,
            feed_stage: 5,
            reboiler: 2.0,
        },
    ];
    assert_eq!(sweep::knee(&flat), Some(1.0));
    let steep = vec![
        sweep::Point {
            times_minimum: 1.0,
            reflux: 1.0,
            stages: 40.0,
            feed_stage: 5,
            reboiler: 1.0,
        },
        sweep::Point {
            times_minimum: 1.1,
            reflux: 1.1,
            stages: 20.0,
            feed_stage: 5,
            reboiler: 2.0,
        },
    ];
    assert_eq!(sweep::knee(&steep), None);
}

#[test]
fn a_bad_sweep_is_refused() {
    assert!(sweep::run(&column(), 0.9, 2.0, 5).is_err());
    assert!(sweep::run(&column(), 1.2, 1.1, 5).is_err());
    assert!(sweep::run(&column(), 1.1, 2.0, 1).is_err());
}

#[test]
fn the_sweep_drawing_has_both_curves() {
    let points = sweep::run(&column(), 1.1, 2.5, 5).unwrap();
    let text = stillwright::svg::sweep(&points, "sweep");
    assert_eq!(text.matches("<polyline").count(), 2);
    assert!(text.contains("reboiler kW"));
}
