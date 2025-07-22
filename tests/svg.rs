mod common;

use stillwright::component;
use stillwright::mccabe::{self, Curve, Spec};
use stillwright::svg::{self, Plot};
use stillwright::vle::Mixture;

#[test]
fn text_is_escaped() {
    assert_eq!(
        svg::escape("a<b & \"c\">"),
        "a&lt;b &amp; &quot;c&quot;&gt;"
    );
}

#[test]
fn the_plot_maps_corners_inside_the_margins() {
    let p = Plot::new(400.0, 300.0, (0.0, 10.0), (100.0, 200.0));
    assert_eq!(p.at(0.0, 100.0), (56.0, 244.0));
    assert_eq!(p.at(10.0, 200.0), (344.0, 56.0));
}

#[test]
fn a_finished_plot_is_one_svg_document() {
    let mut p = Plot::new(200.0, 200.0, (0.0, 1.0), (0.0, 1.0));
    p.axes((0.5, 0.5), ("x", "y"));
    p.line(&[(0.0, 0.0), (1.0, 1.0)], svg::INK, 1.0, true);
    p.line(&[(0.5, 0.5)], svg::INK, 1.0, false);
    p.dot(0.5, 0.5, svg::RED);
    p.label(0.5, 0.5, "<mid>", svg::INK);
    let text = p.finish("a & b");
    assert!(text.starts_with("<svg "));
    assert!(text.trim_end().ends_with("</svg>"));
    assert_eq!(
        text.matches("<polyline").count(),
        1,
        "a single point draws no line"
    );
    assert!(text.contains("stroke-dasharray"));
    assert!(text.contains("&lt;mid&gt;"));
    assert!(text.contains("a &amp; b"));
}

#[test]
fn the_mccabe_diagram_draws_every_stage() {
    let m = Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap());
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let spec = Spec {
        feed: 100.0,
        zf: 0.5,
        q: 1.0,
        xd: 0.95,
        xb: 0.05,
        reflux: 2.0,
        murphree: 1.0,
    };
    let d = mccabe::design(&c, &spec).unwrap();
    let curve: Vec<(f64, f64)> = (0..=20)
        .map(|i| {
            let x = i as f64 / 20.0;
            (x, c.y(x).unwrap())
        })
        .collect();
    let text = svg::mccabe(&curve, &d, &spec, "benzene and toluene");
    // diagonal, curve, q line, two operating lines and the stairs
    assert_eq!(text.matches("<polyline").count(), 6);
    let stairs = text
        .lines()
        .filter(|l| l.contains("<polyline"))
        .last()
        .unwrap();
    let corners = stairs
        .split("points=\"")
        .nth(1)
        .unwrap()
        .split('"')
        .next()
        .unwrap();
    assert_eq!(corners.split(' ').count(), 1 + 2 * d.steps.len());
    assert!(text.contains(">xD<") && text.contains(">zF<"));
    // the drop under the feed stage lands on the stripping line
    let pts: Vec<(f64, f64)> = corners
        .split(' ')
        .map(|c| {
            let (a, b) = c.split_once(',').unwrap();
            (a.parse().unwrap(), b.parse().unwrap())
        })
        .collect();
    let plot = Plot::new(640.0, 640.0, (0.0, 1.0), (0.0, 1.0));
    let (fx, _) = d.steps[d.feed_stage - 1];
    let want = plot.at(fx, d.stripping(fx, spec.xb));
    let got = pts[2 * d.feed_stage];
    assert!((got.1 - want.1).abs() < 0.1, "{got:?} against {want:?}");
}

#[test]
fn the_profile_draws_one_line_per_component_and_the_temperature() {
    let names = vec!["benzene".to_string(), "toluene".to_string()];
    let x = vec![
        vec![0.95, 0.05],
        vec![0.7, 0.3],
        vec![0.3, 0.7],
        vec![0.05, 0.95],
    ];
    let t = vec![81.0, 86.0, 98.0, 108.0];
    let text = svg::profile(&names, &x, &t, "a column");
    assert_eq!(text.matches("<polyline").count(), 3);
    assert!(text.contains(">benzene<") && text.contains(">toluene<"));
    assert!(text.contains(" C</text>"));
    // a flat profile still draws a temperature scale
    let flat = svg::profile(&names, &x, &[80.0; 4], "flat");
    assert!(flat.contains(" C</text>"));
}

#[test]
fn nice_steps_are_round() {
    assert_eq!(svg::nice_step(30.0), 5.0);
    assert_eq!(svg::nice_step(12.0), 2.0);
    assert_eq!(svg::nice_step(0.6), 0.1);
    assert_eq!(svg::nice_step(0.0), 1.0);
    assert_eq!(svg::nice_step(f64::NAN), 1.0);
}

#[test]
fn the_vle_diagrams_draw_their_lines() {
    let curve = vec![(0.0, 0.0, 110.0), (0.5, 0.71, 92.0), (1.0, 1.0, 80.0)];
    let t = svg::txy(&curve, "benzene", "benzene and toluene");
    assert_eq!(t.matches("<polyline").count(), 2);
    assert!(t.contains("bubble line") && t.contains("dew line"));
    let x = svg::xy(&curve, &[(0.4, 0.6), (0.6, 0.8)], "benzene", "fit");
    assert_eq!(x.matches("<polyline").count(), 2);
    assert_eq!(x.matches("<circle").count(), 2);
}

#[test]
fn the_column_sketch_draws_every_tray_or_every_bed() {
    let trayed = svg::Sketch {
        title: "a column".into(),
        diameter: 1.9,
        height: 23.0,
        top_space: 1.2,
        bottom_space: 1.8,
        trays: 34,
        feed_tray: 15,
        beds: Vec::new(),
        feed_depth: 0.0,
    };
    let text = svg::column(&trayed);
    // every tray is a line across the shell, plus the feed line
    assert_eq!(text.matches("<line ").count(), 35);
    assert!(text.contains("34 trays") && text.contains("1.9 m across"));
    assert!(text.contains("condenser") && text.contains("reboiler"));
    let packed = svg::Sketch {
        beds: vec![(1.2, 6.0), (6.6, 12.0)],
        feed_depth: 6.3,
        trays: 0,
        ..trayed
    };
    let text = svg::column(&packed);
    assert!(text.contains("2 packed beds"));
    assert_eq!(text.matches("fill=\"#dfe7ef\"").count(), 2);
}

#[test]
fn the_batch_drawing_shows_the_reflux_only_when_it_moves() {
    use stillwright::batch;
    use stillwright::mccabe::Curve;
    let m = Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap());
    let c = Curve {
        mix: &m,
        p: 101.325,
    };
    let steady = batch::constant_reflux(&c, 100.0, 0.5, 0.2, 6, 3.0).unwrap();
    let text = svg::batch(&steady, 100.0, "benzene", "steady");
    assert_eq!(text.matches("<polyline").count(), 2);
    assert!(!text.contains("reflux ratio"));
    let rising = batch::constant_composition(&c, 100.0, 0.5, 0.2, 8, 0.95).unwrap();
    let text = svg::batch(&rising, 100.0, "benzene", "rising");
    assert_eq!(text.matches("<polyline").count(), 3);
    assert!(text.contains("reflux ratio"));
}
