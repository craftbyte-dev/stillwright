mod common;

use stillwright::component;
use stillwright::sequence;

#[test]
fn the_number_of_orders_is_catalan() {
    for (n, want) in [(2, 1), (3, 2), (4, 5), (5, 14), (6, 42)] {
        let group: Vec<usize> = (0..n).collect();
        let all = sequence::orders(&group);
        assert_eq!(all.len(), want, "{n}");
        for plan in &all {
            assert_eq!(plan.len(), n - 1, "{n}");
        }
    }
}

#[test]
fn every_plan_ends_with_each_component_alone() {
    let group = vec![0, 1, 2, 3];
    for plan in sequence::orders(&group) {
        let mut singles: Vec<usize> = Vec::new();
        for (top, bottom) in &plan {
            for side in [top, bottom] {
                if side.len() == 1 {
                    singles.push(side[0]);
                }
            }
        }
        singles.sort();
        assert_eq!(singles, group, "{plan:?}");
    }
}

#[test]
fn a_lean_light_end_favours_the_direct_sequence_family() {
    // the heuristic: take off the most plentiful product early and do the hardest split last
    let comps = component::find_all(&["n-pentane", "n-hexane", "n-heptane"]).unwrap();
    let ranked = sequence::rank(&comps, &[10.0, 40.0, 50.0]).unwrap();
    assert_eq!(ranked.len(), 2);
    assert!(ranked[0].vapour <= ranked[1].vapour);
    for s in &ranked {
        let sum: f64 = s.cuts.iter().map(|c| c.vapour).sum();
        assert!((sum - s.vapour).abs() < 1e-9);
        for c in &s.cuts {
            assert!(c.pressure >= 101.325 - 1e-9);
            assert!(c.reflux_min > 0.0);
        }
    }
}

#[test]
fn a_butane_overhead_runs_above_atmospheric() {
    let comps = component::find_all(&["n-butane", "n-pentane", "n-hexane"]).unwrap();
    let ranked = sequence::rank(&comps, &[30.0, 30.0, 40.0]).unwrap();
    let butane_cut = ranked
        .iter()
        .flat_map(|s| &s.cuts)
        .find(|c| c.overhead == vec![0])
        .unwrap();
    assert!(butane_cut.pressure > 300.0, "{}", butane_cut.pressure);
}

#[test]
fn too_few_or_too_many_components_and_empty_flows_are_refused() {
    let two = component::find_all(&["benzene", "toluene"]).unwrap();
    assert!(sequence::rank(&two, &[1.0, 1.0]).is_err());
    let three = component::find_all(&["benzene", "toluene", "p-xylene"]).unwrap();
    assert!(sequence::rank(&three, &[1.0, 0.0, 1.0]).is_err());
    assert!(sequence::rank(&three, &[1.0, 1.0]).is_err());
}
