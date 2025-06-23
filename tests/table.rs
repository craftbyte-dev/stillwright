mod common;

use stillwright::component;
use stillwright::rigorous::{self, Setup};
use stillwright::table::{self, Csv};
use stillwright::vle::Mixture;

#[test]
fn cells_are_quoted_only_when_they_must_be() {
    assert_eq!(table::cell("plain"), "plain");
    assert_eq!(table::cell("a,b"), "\"a,b\"");
    assert_eq!(table::cell("say \"hi\""), "\"say \"\"hi\"\"\"");
    assert_eq!(table::cell("two\nlines"), "\"two\nlines\"");
}

#[test]
fn numbers_are_written_without_trailing_zeros() {
    let mut t = Csv::new(&["a".to_string(), "b".to_string()]);
    assert!(t.is_empty());
    t.numbers(&[1.5, 2.0]);
    t.numbers(&[0.123456789, -3.0]);
    assert_eq!(t.len(), 2);
    assert_eq!(t.text(), "a,b\n1.5,2\n0.12345679,-3\n");
}

#[test]
#[should_panic(expected = "a row must match the header")]
fn a_short_row_is_a_programming_error() {
    let mut t = Csv::new(&["a".to_string(), "b".to_string()]);
    t.numbers(&[1.0]);
}

#[test]
fn a_profile_table_has_a_row_per_stage_and_both_phases() {
    let m = Mixture::ideal(component::find_all(&["benzene", "toluene"]).unwrap());
    let s = Setup {
        stages: 10,
        feed_stage: 5,
        feed: 100.0,
        z: vec![0.5, 0.5],
        q: 1.0,
        distillate: 50.0,
        reflux: 2.0,
        p_top: 101.325,
        p_drop: 0.0,
        murphree: 1.0,
        side: None,
    };
    let p = rigorous::simulate(&m, &s).unwrap();
    let names = vec!["benzene".to_string(), "toluene".to_string()];
    let t = table::profile(&names, &p);
    assert_eq!(t.len(), 10);
    let text = t.text();
    let header = text.lines().next().unwrap();
    assert_eq!(
        header,
        "stage,t_c,p_kpa,l_kmol_h,v_kmol_h,x benzene,x toluene,y benzene,y toluene"
    );
    let first: Vec<f64> = text
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|c| c.parse().unwrap())
        .collect();
    assert_eq!(first.len(), 9);
    assert_eq!(first[0], 1.0);
    assert!((first[5] + first[6] - 1.0).abs() < 1e-6);
}
