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
        "## Stage by stage check",
        "## Cost",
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
    // feed table: header, four components and the total; two tray rows and their header;
    // the cost table's header and its four items
    assert_eq!(rows, 1 + 4 + 1 + 1 + 2 + 1 + 4, "{text}");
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

#[test]
fn the_stage_by_stage_check_compares_the_recoveries() {
    let text = report::markdown(&column("benzene-toluene")).unwrap();
    let part = &text[text.find("## Stage by stage check").unwrap()..text.find("## Cost").unwrap()];
    assert!(part.contains("benzene "), "{part}");
    assert!(
        part.contains("% to the distillate (asked 99.00%)"),
        "{part}"
    );
    assert!(
        part.contains("answers the product split most strongly"),
        "{part}"
    );
    let cost = &text[text.find("## Cost").unwrap()..text.find("## Review").unwrap()];
    assert!(cost.contains("| total |"), "{cost}");
    assert!(cost.contains("Each year:"), "{cost}");
}
