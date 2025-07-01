//! Bad input must come back as an error with exit code 2, never as a panic.

mod common;

use common::run;
use stillwright::spec;

#[test]
fn malformed_command_lines_are_errors() {
    let cases: &[&[&str]] = &[
        &["bubble"],
        &["bubble", "="],
        &["bubble", "benzene=", "toluene=1"],
        &["bubble", "benzene=1e400", "toluene=1"],
        &["bubble", "benzene=1", "toluene=1", "-p", "-5 bar"],
        &["dew", "benzene=1", "toluene=1", "-t", "0 K"],
        &["flash", "benzene=1", "toluene=1", "--fraction", "2"],
        &[
            "flash",
            "benzene=1",
            "toluene=1",
            "-t",
            "90 C",
            "-p",
            "0 kPa",
        ],
        &["vle", "benzene", "benzene"],
        &[
            "mccabe", "benzene", "toluene", "--zf", "0.5", "--xd", "0.4", "--xb", "0.05",
        ],
        &[
            "mccabe", "benzene", "toluene", "--zf", "0.5", "--xd", "0.95", "--xb", "0.05",
            "--reflux", "nan",
        ],
        &[
            "mccabe",
            "benzene",
            "toluene",
            "--zf",
            "0.5",
            "--xd",
            "0.95",
            "--xb",
            "0.05",
            "--murphree",
            "0",
        ],
        &[
            "shortcut",
            "benzene=1",
            "toluene=1",
            "--light",
            "toluene",
            "--heavy",
            "benzene",
        ],
        &[
            "batch", "benzene", "toluene", "--x0", "0.5", "--until", "0.9",
        ],
        &[
            "batch", "benzene", "toluene", "--x0", "0.5", "--until", "0.1", "--charge", "-3 kmol",
        ],
        &["azeotrope", "ethanol", "water", "-p", "nonsense"],
        &["fit", "ethanol", "water", "Cargo.toml"],
        &["residue", "benzene"],
        &["swing", "benzene", "toluene", "--zf", "0.3"],
        &["convert", "12", "C"],
        &["convert", "12 C", "kmol/h"],
        &["components", "no such thing"],
        &["new", "benzene=1"],
        &["explain", "everything"],
        &["info", "Cargo.toml"],
        &["design", "README.md"],
        &["trays", "examples/benzene-toluene.toml", "--flood", "1.5"],
        &[
            "packing",
            "examples/benzene-toluene.toml",
            "--packing",
            "spaghetti",
        ],
        &["rigorous", "examples/benzene-toluene.toml", "--stages", "2"],
        &[
            "rigorous",
            "examples/benzene-toluene.toml",
            "--murphree",
            "2",
        ],
        &["optimise", "examples/benzene-toluene.toml", "--from", "0.5"],
        &[
            "heatpump",
            "examples/benzene-toluene.toml",
            "--efficiency",
            "0",
        ],
        &["preheat", "examples/depentaniser.toml"],
    ];
    for args in cases {
        let (code, text) = run(args);
        assert_eq!(code, 2, "{args:?} gave {code}: {text}");
        assert!(text.starts_with("error: "), "{args:?}: {text}");
    }
}

/// A small xorshift generator for the mangling below.
fn rng(seed: &mut u64) -> u64 {
    *seed ^= *seed << 13;
    *seed ^= *seed >> 7;
    *seed ^= *seed << 17;
    *seed
}

#[test]
fn mangled_column_files_never_panic() {
    let base = std::fs::read_to_string("examples/depentaniser.toml").unwrap();
    let mut seed = 0x0bad_5eed_u64;
    let mut parsed = 0;
    for _ in 0..300 {
        let mut bytes: Vec<char> = base.chars().collect();
        for _ in 0..1 + rng(&mut seed) % 4 {
            let at = (rng(&mut seed) as usize) % bytes.len();
            match rng(&mut seed) % 3 {
                0 => {
                    bytes.remove(at);
                }
                1 => bytes.insert(
                    at,
                    ['"', '=', '[', '9', '-', ','][(rng(&mut seed) % 6) as usize],
                ),
                _ => bytes[at] = '0',
            }
        }
        let text: String = bytes.into_iter().collect();
        if let Ok(col) = spec::parse(&text) {
            parsed += 1;
            // whatever reads must design or fail cleanly
            let _ = stillwright::design::run(&col);
        }
    }
    assert!(parsed > 10, "the mangling broke every file: {parsed}");
}

#[test]
fn every_example_file_runs_through_the_main_commands() {
    let mut seen = 0;
    for entry in std::fs::read_dir("examples").unwrap() {
        let path = entry.unwrap().path();
        if path.extension().and_then(|e| e.to_str()) != Some("toml") {
            continue;
        }
        seen += 1;
        let p = path.to_str().unwrap();
        for cmd in ["info", "design", "check", "report"] {
            let (code, text) = run(&[cmd, p]);
            assert!(code == 0 || code == 3, "{cmd} {p}: {text}");
        }
    }
    assert!(seen >= 3, "{seen}");
}
