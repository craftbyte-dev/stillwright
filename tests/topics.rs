mod common;

use common::run;
use stillwright::topics::{self, TOPICS};

#[test]
fn every_topic_has_a_summary_and_some_substance() {
    assert!(TOPICS.len() >= 10);
    for t in TOPICS {
        assert!(!t.summary.is_empty(), "{}", t.name);
        assert!(t.text.split_whitespace().count() > 40, "{}", t.name);
        assert!(!t.text.contains("  "), "double space in {}", t.name);
    }
    let mut names: Vec<&str> = TOPICS.iter().map(|t| t.name).collect();
    names.sort();
    names.dedup();
    assert_eq!(names.len(), TOPICS.len());
}

#[test]
fn topics_are_found_by_name_or_an_unambiguous_start() {
    assert_eq!(topics::find("mccabe").unwrap().name, "mccabe");
    assert_eq!(topics::find(" PACK ").unwrap().name, "packing");
    assert_eq!(topics::find("ri").unwrap().name, "rigorous");
    // "s" could be shortcut or swing
    assert!(topics::find("s").is_none());
    assert!(topics::find("lasers").is_none());
}

#[test]
fn wrapping_keeps_every_word_and_the_width() {
    let text = TOPICS[0].text;
    let wrapped = topics::wrap(text, 60);
    for line in wrapped.lines() {
        assert!(line.len() <= 60 || !line.contains(' '), "{line}");
    }
    let a: Vec<&str> = text.split_whitespace().collect();
    let b: Vec<&str> = wrapped.split_whitespace().collect();
    assert_eq!(a, b);
    assert_eq!(topics::wrap("", 10), "");
}

#[test]
fn explain_lists_and_shows_topics() {
    let (code, text) = run(&["explain"]);
    assert_eq!(code, 0);
    assert_eq!(text.lines().count(), TOPICS.len() + 1);
    let (code, text) = run(&["explain", "trays"]);
    assert_eq!(code, 0);
    assert!(text.starts_with("trays: sieve tray flooding"), "{text}");
    let (code, text) = run(&["explain", "magic"]);
    assert_eq!(code, 2);
    assert!(text.contains("no topic called"), "{text}");
}
