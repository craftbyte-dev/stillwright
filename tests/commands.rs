//! Every subcommand answers --help, and every one the top level help lists is reachable.

mod common;

use common::run;

/// The subcommands as the top level help lists them.
fn listed() -> Vec<String> {
    let (code, text) = run(&["--help"]);
    assert_eq!(code, 0);
    let mut names = Vec::new();
    let mut inside = false;
    for line in text.lines() {
        if line.starts_with("Commands:") {
            inside = true;
            continue;
        }
        if inside {
            if line.trim().is_empty() || !line.starts_with("  ") {
                break;
            }
            if let Some(name) = line.split_whitespace().next() {
                if name != "help" {
                    names.push(name.to_string());
                }
            }
        }
    }
    names
}

#[test]
fn the_help_lists_every_command() {
    let names = listed();
    assert!(names.len() >= 35, "{names:?}");
    for want in [
        "convert",
        "components",
        "bubble",
        "dew",
        "vle",
        "azeotrope",
        "flash",
        "feed",
        "mccabe",
        "shortcut",
        "info",
        "design",
        "trays",
        "packing",
        "pressure",
        "utilities",
        "rigorous",
        "batch",
        "rayleigh",
        "residue",
        "fit",
        "swing",
        "check",
        "report",
        "cost",
        "optimise",
        "heatpump",
        "preheat",
        "control",
        "sequence",
        "draw",
        "sweep",
        "compare",
        "new",
        "explain",
    ] {
        assert!(
            names.iter().any(|n| n == want),
            "{want} is missing from {names:?}"
        );
    }
}

#[test]
fn every_command_answers_help() {
    for name in listed() {
        let (code, text) = run(&[&name, "--help"]);
        assert_eq!(code, 0, "{name}: {text}");
        assert!(text.contains("Usage: stillwright"), "{name}: {text}");
        assert!(text.contains(&name), "{name}: {text}");
    }
}

#[test]
fn the_version_matches_the_crate() {
    let (code, text) = run(&["--version"]);
    assert_eq!(code, 0);
    assert_eq!(
        text.trim(),
        format!("stillwright {}", env!("CARGO_PKG_VERSION"))
    );
}
