mod common;

use stillwright::report;
use stillwright::spec;

fn column(name: &str) -> spec::Column {
    spec::load(std::path::Path::new(&format!("examples/{name}.toml"))).unwrap()
}

#[test]
fn the_report_has_every_section_in_order() {
    let text = report::markdown(&column("benzene-toluene")).unwrap();
    let order = [
        "# Benzene toluene splitter",
        "## Feed and products",
        "## Stages",
        "## Sieve trays",
        "## Packed alternative",
        "## Energy",
        "## Review",
    ];
    let mut at = 0;
    for heading in order {
        let found = text[at..]
            .find(heading)
            .unwrap_or_else(|| panic!("{heading} missing"));
        at += found + heading.len();
    }
}

#[test]
fn the_product_table_has_a_row_per_component_and_a_total() {
    let text = report::markdown(&column("depentaniser")).unwrap();
    let rows = text.lines().filter(|l| l.starts_with("| ")).count();
    // feed table: header, four components and the total; two tray rows and their header
    assert_eq!(rows, 1 + 4 + 1 + 1 + 2, "{text}");
    assert!(text.contains("| n-hexane |"));
    assert!(text.contains("| total | 420.00 | 1 |"), "{text}");
}

#[test]
fn the_review_section_carries_the_findings() {
    let text = report::markdown(&column("depentaniser")).unwrap();
    let review = &text[text.find("## Review").unwrap()..];
    assert!(review.contains("note: "), "{review}");
    let clean = report::markdown(&column("benzene-toluene")).unwrap();
    assert!(clean.contains("Nothing to look at."));
}
