mod common;

use common::run;
use stillwright::cli::tidy;

#[test]
fn convert_prints_the_number_and_the_unit() {
    assert_eq!(run(&["convert", "100 C", "F"]), (0, "212 F\n".to_string()));
    assert_eq!(
        run(&["convert", "1 atm", "psia"]),
        (0, "14.6959 psia\n".to_string())
    );
}

#[test]
fn a_bad_quantity_is_an_error_with_exit_two() {
    let (code, text) = run(&["convert", "warm", "F"]);
    assert_eq!(code, 2);
    assert!(text.contains("cannot read a temperature"), "{text}");
}

#[test]
fn help_and_version_exit_cleanly() {
    let (code, text) = run(&["--help"]);
    assert_eq!(code, 0);
    assert!(text.contains("convert"));
    let (code, text) = run(&["--version"]);
    assert_eq!(code, 0);
    assert!(text.starts_with("stillwright "));
}

#[test]
fn an_unknown_command_is_an_error() {
    let (code, text) = run(&["distil"]);
    assert_eq!(code, 2);
    assert!(text.contains("error"));
}

#[test]
fn tidy_keeps_six_figures_and_drops_trailing_zeros() {
    assert_eq!(tidy(212.0), "212");
    assert_eq!(tidy(14.695948), "14.6959");
    assert_eq!(tidy(0.000123456789), "0.000123457");
    assert_eq!(tidy(123456789.0), "123456789");
    assert_eq!(tidy(0.0), "0");
    assert_eq!(tidy(-0.0000001), "-0.0000001");
}

#[test]
fn components_lists_the_library_and_shows_one_card() {
    let (code, text) = run(&["components"]);
    assert_eq!(code, 0);
    assert!(text.lines().count() > 25);
    assert!(text.contains("toluene"));
    let (code, text) = run(&["components", "ipa"]);
    assert_eq!(code, 0);
    assert!(text.starts_with("isopropanol\n"), "{text}");
    assert!(text.contains("normal boiling point"));
    let (code, _) = run(&["components", "kryptonite"]);
    assert_eq!(code, 2);
}

#[test]
fn bubble_and_dew_print_the_point_and_the_phases() {
    let (code, text) = run(&[
        "bubble",
        "benzene=0.5",
        "toluene=0.5",
        "--pressure",
        "1 atm",
    ]);
    assert_eq!(code, 0, "{text}");
    assert!(text.starts_with("bubble point 92."), "{text}");
    assert!(text.contains("benzene"));
    let (code, text) = run(&["dew", "benzene=1", "toluene=1", "-t", "100 C"]);
    assert_eq!(code, 0, "{text}");
    assert!(text.starts_with("dew point 100.00 C at "), "{text}");
}

#[test]
fn a_mixture_item_without_a_fraction_is_an_error() {
    let (code, text) = run(&["bubble", "benzene", "toluene=0.5"]);
    assert_eq!(code, 2);
    assert!(text.contains("name=fraction"), "{text}");
    let (code, text) = run(&["bubble", "benzene=half", "toluene=0.5"]);
    assert_eq!(code, 2);
    assert!(text.contains("a fraction"), "{text}");
}

#[test]
fn vle_prints_one_row_per_point() {
    let (code, text) = run(&["vle", "benzene", "toluene", "--points", "5"]);
    assert_eq!(code, 0, "{text}");
    assert_eq!(text.lines().count(), 7, "{text}");
    assert!(text.lines().last().unwrap().contains("1.0000"));
}

#[test]
fn azeotrope_reports_each_pressure() {
    let (code, text) = run(&["azeotrope", "ethanol", "water", "-p", "50 kPa,1 atm"]);
    assert_eq!(code, 0, "{text}");
    assert_eq!(text.lines().count(), 3, "{text}");
    assert!(text.contains("minimum boiling azeotrope at 0.9"), "{text}");
    let (code, text) = run(&["azeotrope", "benzene", "toluene"]);
    assert_eq!(code, 0);
    assert!(text.contains("no azeotrope"), "{text}");
}

#[test]
fn vle_names_the_liquid_model() {
    let (_, text) = run(&["vle", "ethanol", "water", "--points", "3"]);
    assert!(text.contains("van Laar liquid"), "{text}");
    let (_, text) = run(&["vle", "ethanol", "water", "--points", "3", "--ideal"]);
    assert!(text.contains("ideal liquid"), "{text}");
}

#[test]
fn flash_prints_the_phases() {
    let args = [
        "flash",
        "pentane=0.3",
        "hexane=0.4",
        "heptane=0.3",
        "-t",
        "72 C",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(text.starts_with("two phase at 72.00 C"), "{text}");
    assert_eq!(text.lines().count(), 5);
    let (code, text) = run(&["flash", "benzene=1", "toluene=1", "--fraction", "0.5"]);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("vapour fraction 0.5000"), "{text}");
    let (code, _) = run(&["flash", "benzene=1", "toluene=1"]);
    assert_eq!(code, 2);
}

#[test]
fn feed_prints_the_points_and_q() {
    let (code, text) = run(&["feed", "benzene=0.4", "toluene=0.6", "-t", "60 C"]);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("subcooled liquid"), "{text}");
    let (_, text) = run(&["feed", "benzene=0.4", "toluene=0.6"]);
    assert!(text.contains("q 1.0000 (saturated liquid)"), "{text}");
}

#[test]
fn flash_from_a_higher_pressure_crosses_a_valve() {
    let args = [
        "flash",
        "benzene=0.4",
        "toluene=0.6",
        "-t",
        "127 C",
        "--from",
        "4 bar",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(text.starts_with("two phase"), "{text}");
}

#[test]
fn every_q_has_words() {
    use stillwright::cli::describe_q;
    assert_eq!(describe_q(1.2), "subcooled liquid");
    assert_eq!(describe_q(1.0), "saturated liquid");
    assert_eq!(describe_q(0.5), "part vaporised");
    assert_eq!(describe_q(0.0), "saturated vapour");
    assert_eq!(describe_q(-0.2), "superheated vapour");
}

#[test]
fn mccabe_prints_the_design() {
    let args = [
        "mccabe", "benzene", "toluene", "--zf", "0.5", "--xd", "0.95", "--xb", "0.05",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("minimum reflux 1.1"), "{text}");
    assert!(text.contains("(1.30 times the minimum)"), "{text}");
    assert!(text.contains("feed on stage"), "{text}");
    let mut with_steps = args.to_vec();
    with_steps.extend(["--steps", "--reflux", "3"]);
    let (code, text) = run(&with_steps);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("reflux 3.000"), "{text}");
    assert!(text.lines().count() > 12, "{text}");
}

#[test]
fn mccabe_reads_a_feed_temperature() {
    let args = [
        "mccabe",
        "benzene",
        "toluene",
        "--zf",
        "0.5",
        "--xd",
        "0.95",
        "--xb",
        "0.05",
        "--feed-temperature",
        "40 C",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("subcooled liquid"), "{text}");
}

#[test]
fn reflux_reads_as_a_ratio_or_a_multiple() {
    use stillwright::cli::{parse_reflux, Reflux};
    assert_eq!(parse_reflux("2.5").unwrap(), Reflux::Ratio(2.5));
    assert_eq!(parse_reflux("1.3x").unwrap(), Reflux::TimesMinimum(1.3));
    assert_eq!(parse_reflux(" 1.2 X ").unwrap(), Reflux::TimesMinimum(1.2));
    assert!(parse_reflux("lots").is_err());
    assert!(parse_reflux("-1").is_err());
    assert!(parse_reflux("0x").is_err());
}

#[test]
fn mccabe_writes_a_diagram() {
    let dir = std::env::temp_dir().join(format!("stillwright-mccabe-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("bt.svg");
    let p = path.to_str().unwrap();
    let args = [
        "mccabe", "benzene", "toluene", "--zf", "0.5", "--xd", "0.95", "--xb", "0.05", "--svg", p,
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("diagram written to"), "{text}");
    let drawing = std::fs::read_to_string(&path).unwrap();
    assert!(drawing.starts_with("<svg"));
    std::fs::remove_dir_all(&dir).unwrap();
    let missing = dir.join("no-such-dir").join("x.svg");
    let mut bad = args.to_vec();
    let last = bad.len() - 1;
    let m = missing.to_str().unwrap().to_string();
    bad[last] = &m;
    let (code, text) = run(&bad);
    assert_eq!(code, 2);
    assert!(text.contains("x.svg"), "{text}");
}

#[test]
fn shortcut_prints_the_split_and_the_stages() {
    let args = [
        "shortcut",
        "pentane=20",
        "hexane=30",
        "heptane=30",
        "octane=20",
        "--light",
        "hexane",
        "--heavy",
        "heptane",
        "--recovery",
        "0.98",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("n-hexane to n-heptane"), "{text}");
    assert!(text.contains("minimum stages"), "{text}");
    assert!(text.contains("1.30 times the minimum"), "{text}");
    let mut bad = args.to_vec();
    bad[6] = "toluene";
    let (code, text) = run(&bad);
    assert_eq!(code, 2);
    assert!(text.contains("toluene is not in the feed"), "{text}");
}

#[test]
fn amounts_must_not_be_negative() {
    let (code, text) = run(&["bubble", "benzene=-1", "toluene=2"]);
    assert_eq!(code, 2);
    assert!(text.contains("negative"), "{text}");
}

#[test]
fn designs_report_their_duties() {
    let args = [
        "mccabe", "benzene", "toluene", "--zf", "0.5", "--xd", "0.95", "--xb", "0.05",
    ];
    let (_, text) = run(&args);
    assert!(
        text.contains("condenser ") && text.contains(" kW at "),
        "{text}"
    );
    let args = [
        "shortcut",
        "pentane=20",
        "hexane=30",
        "heptane=30",
        "octane=20",
        "--light",
        "hexane",
        "--heavy",
        "heptane",
    ];
    let (_, text) = run(&args);
    assert!(text.contains("reboiler "), "{text}");
}

#[test]
fn info_summarises_a_column_file() {
    let (code, text) = run(&["info", "examples/benzene-toluene.toml"]);
    assert_eq!(code, 0, "{text}");
    assert!(text.starts_with("Benzene toluene splitter\n"), "{text}");
    assert!(text.contains("subcooled liquid"), "{text}");
    assert!(
        text.contains("keys benzene (light, 99% to the distillate)"),
        "{text}"
    );
    let (code, _) = run(&["info", "examples/missing.toml"]);
    assert_eq!(code, 2);
}

#[test]
fn design_runs_a_column_file() {
    let (code, text) = run(&["design", "examples/depentaniser.toml"]);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("Fenske, Underwood"), "{text}");
    assert!(text.contains("total kmol/h"), "{text}");
    let (code, text) = run(&["design", "examples/benzene-toluene.toml", "--steps"]);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("McCabe Thiele"), "{text}");
    assert!(text.contains("stage        x        y"), "{text}");
}

#[test]
fn trays_sizes_both_ends() {
    let (code, text) = run(&["trays", "examples/depentaniser.toml"]);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("sized to 80% of flood"), "{text}");
    assert!(text.lines().any(|l| l.starts_with("top ")), "{text}");
    assert!(text.lines().any(|l| l.starts_with("bottom ")), "{text}");
    // the example's 700 mm spacing carries the vapour in a 1.9 m tower
    assert!(text.contains("\ndiameter 1.9 m, weir "), "{text}");
    let (code, _) = run(&["trays", "examples/depentaniser.toml", "--spacing", "3 in"]);
    assert_eq!(code, 2);
}

#[test]
fn trays_reports_hydraulics_and_flags_a_weeping_tray() {
    let (code, text) = run(&["trays", "examples/benzene-toluene.toml"]);
    assert!(text.contains("dP Pa"), "{text}");
    // with the open area chosen for it, the splitter has nothing to look at
    assert_eq!(code, 0, "{text}");
    assert!(
        text.contains("holes over 9.5% of the active area"),
        "{text}"
    );
    let args = [
        "trays",
        "examples/benzene-toluene.toml",
        "--open",
        "0.18",
        "--turndown",
        "0.4",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 3, "{text}");
    assert!(text.contains("check: top tray weeps at turndown"), "{text}");
}

#[test]
fn trays_turns_stages_into_real_trays() {
    let (_, text) = run(&["trays", "examples/benzene-toluene.toml"]);
    assert!(text.contains("O'Connell efficiency 0."), "{text}");
    assert!(text.contains("real trays, feed on tray"), "{text}");
    let (_, text) = run(&[
        "trays",
        "examples/benzene-toluene.toml",
        "--efficiency",
        "0.5",
    ]);
    assert!(text.contains("overall efficiency 0.5 as given"), "{text}");
}

#[test]
fn pressure_chooses_the_operating_pressures() {
    let (code, text) = run(&["pressure", "examples/benzene-toluene.toml"]);
    assert_eq!(code, 0, "{text}");
    assert!(
        text.contains("total condenser on the cooling medium"),
        "{text}"
    );
    assert!(text.contains("reflux drum 202 kPa"), "{text}");
    let args = [
        "pressure",
        "examples/benzene-toluene.toml",
        "--max-bottom",
        "90 C",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("held down to the bottoms limit"), "{text}");
}

#[test]
fn utilities_prices_the_column() {
    let (code, text) = run(&["utilities", "examples/benzene-toluene.toml"]);
    assert_eq!(code, 0, "{text}");
    assert!(
        text.contains("low pressure steam at 350 kPa gauge"),
        "{text}"
    );
    assert!(text.contains("running cost "), "{text}");
    // the overhead condenses at 86 C at 1.2 bar; water at 80 C leaves no approach
    let args = [
        "utilities",
        "examples/benzene-toluene.toml",
        "--water-in",
        "80 C",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 3, "{text}");
    assert!(text.contains("refrigerant"), "{text}");
}

#[test]
fn packing_sizes_a_bed_and_lists_the_catalogue() {
    let (code, text) = run(&["packing", "examples/benzene-toluene.toml"]);
    assert!(code == 0 || code == 3, "{text}");
    assert!(
        text.contains("metal pall rings 38 mm, sized to 70% of flood"),
        "{text}"
    );
    assert!(text.contains("packed height"), "{text}");
    let (code, text) = run(&[
        "packing",
        "examples/benzene-toluene.toml",
        "--packing",
        "list",
    ]);
    assert_eq!(code, 0);
    assert!(text.lines().count() > 12, "{text}");
    let (code, text) = run(&[
        "packing",
        "examples/benzene-toluene.toml",
        "--packing",
        "pall",
    ]);
    assert_eq!(code, 2);
    assert!(text.contains("matches 4 packings"), "{text}");
}

#[test]
fn plurals_read_naturally() {
    use stillwright::cli::plural;
    assert_eq!(plural(1, "bed"), "1 bed");
    assert_eq!(plural(2, "bed"), "2 beds");
    assert_eq!(plural(0, "tray"), "0 trays");
}

#[test]
fn rigorous_simulates_the_designed_column() {
    let dir = std::env::temp_dir().join(format!("stillwright-rig-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let svg = dir.join("profile.svg");
    let args = [
        "rigorous",
        "examples/benzene-toluene.toml",
        "--svg",
        svg.to_str().unwrap(),
    ];
    let (code, text) = run(&args);
    assert!(code == 0 || code == 3, "{text}");
    assert!(text.contains("energy balanced"), "{text}");
    assert!(text.contains("benzene to the distillate"), "{text}");
    let drawing = std::fs::read_to_string(&svg).unwrap();
    assert!(drawing.contains("temperature"));
    std::fs::remove_dir_all(&dir).unwrap();
    let args = [
        "rigorous",
        "examples/depentaniser.toml",
        "--constant-overflow",
        "--stage-drop",
        "0 kPa",
    ];
    let (code, text) = run(&args);
    assert!(code == 0 || code == 3, "{text}");
    assert!(text.contains("constant molal overflow"), "{text}");
}

#[test]
fn a_starved_column_reports_falling_short_of_its_recoveries() {
    let args = [
        "rigorous",
        "examples/benzene-toluene.toml",
        "--stages",
        "8",
        "--feed-stage",
        "4",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 3, "{text}");
}

#[test]
fn batch_runs_each_mode() {
    let base = [
        "batch", "benzene", "toluene", "--x0", "0.5", "--until", "0.2",
    ];
    let (code, text) = run(&base);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("simple distillation"), "{text}");
    let mut reflux = base.to_vec();
    reflux.extend(["--mode", "reflux", "--stages", "6"]);
    let (code, text) = run(&reflux);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("6 stages at a reflux of 3"), "{text}");
    let mut comp = base.to_vec();
    comp.extend(["--mode", "composition", "--stages", "8"]);
    let (code, text) = run(&comp);
    assert_eq!(code, 2);
    assert!(text.contains("--xd"), "{text}");
    comp.extend(["--xd", "0.95", "--boilup", "40 kmol/h"]);
    let (code, text) = run(&comp);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("h at 40 kmol/h"), "{text}");
}

#[test]
fn residue_maps_three_components() {
    let dir = std::env::temp_dir().join(format!("stillwright-res-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let svg = dir.join("map.svg");
    let args = [
        "residue",
        "acetone",
        "methanol",
        "water",
        "--seeds",
        "4",
        "--svg",
        svg.to_str().unwrap(),
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("Wilson liquid"), "{text}");
    assert!(text.contains("lightest 55."), "{text}");
    assert!(std::fs::read_to_string(&svg).unwrap().contains("<polyline"));
    std::fs::remove_dir_all(&dir).unwrap();
    let (code, text) = run(&["residue", "examples/depentaniser.toml", "--seeds", "3"]);
    assert_eq!(code, 0, "{text}");
    let (code, _) = run(&["residue", "acetone", "water"]);
    assert_eq!(code, 2);
}

#[test]
fn fit_reports_the_constants_and_the_azeotrope() {
    let args = ["fit", "ethanol", "water", "examples/ethanol-water-1atm.csv"];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("van Laar from 15 points"), "{text}");
    // the fitted van Laar puts it near 0.94, against 0.894 measured
    assert!(text.contains("minimum boiling azeotrope at 0.9"), "{text}");
    let (code, _) = run(&["fit", "ethanol", "water", "examples/none.csv"]);
    assert_eq!(code, 2);
}

#[test]
fn vle_and_fit_draw_their_diagrams() {
    let dir = std::env::temp_dir().join(format!("stillwright-vle-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let a = dir.join("txy.svg");
    let b = dir.join("xy.svg");
    let c = dir.join("fit.svg");
    let (code, _) = run(&["vle", "benzene", "toluene", "--svg", a.to_str().unwrap()]);
    assert_eq!(code, 0);
    assert!(std::fs::read_to_string(&a).unwrap().contains("dew line"));
    let (code, _) = run(&[
        "vle",
        "benzene",
        "toluene",
        "--svg",
        b.to_str().unwrap(),
        "--xy",
    ]);
    assert_eq!(code, 0);
    assert!(!std::fs::read_to_string(&b).unwrap().contains("dew line"));
    let args = [
        "fit",
        "ethanol",
        "water",
        "examples/ethanol-water-1atm.csv",
        "--svg",
        c.to_str().unwrap(),
    ];
    let (code, _) = run(&args);
    assert_eq!(code, 0);
    assert_eq!(
        std::fs::read_to_string(&c)
            .unwrap()
            .matches("<circle")
            .count(),
        15
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn check_exits_three_on_a_warning() {
    let (code, text) = run(&["check", "examples/benzene-toluene.toml"]);
    assert!(code == 0 || code == 3, "{text}");
    assert!(text.starts_with("Benzene toluene splitter: "), "{text}");
    let dir = std::env::temp_dir().join(format!("stillwright-check-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("cold.toml");
    let text = std::fs::read_to_string("examples/benzene-toluene.toml")
        .unwrap()
        .replace("pressure = \"1.2 bar\"", "pressure = \"15 kPa\"");
    std::fs::write(&path, text).unwrap();
    let (code, out) = run(&["check", path.to_str().unwrap()]);
    assert_eq!(code, 3, "{out}");
    assert!(out.contains("warning: the overhead condenses"), "{out}");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn report_prints_or_writes_markdown() {
    let (code, text) = run(&["report", "examples/benzene-toluene.toml"]);
    assert_eq!(code, 0, "{text}");
    assert!(text.starts_with("# Benzene toluene splitter\n"), "{text}");
    let dir = std::env::temp_dir().join(format!("stillwright-report-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("bt.md");
    let (code, text) = run(&[
        "report",
        "examples/benzene-toluene.toml",
        "-o",
        path.to_str().unwrap(),
    ]);
    assert_eq!(code, 0, "{text}");
    assert!(text.starts_with("report written to"));
    assert!(std::fs::read_to_string(&path)
        .unwrap()
        .contains("## Energy"));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn rigorous_can_meet_the_recoveries() {
    let args = ["rigorous", "examples/benzene-toluene.toml", "--meet"];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(
        text.contains("to the distillate 99.00% (asked 99%)"),
        "{text}"
    );
    assert!(
        text.contains("to the bottoms 98.50% (asked 98.5%)"),
        "{text}"
    );
}

#[test]
fn cost_prints_the_capital_and_the_yearly_cost() {
    let (code, text) = run(&["cost", "examples/benzene-toluene.toml"]);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("shell 8 mm thick"), "{text}");
    assert!(text.contains("each year: capital"), "{text}");
}

#[test]
fn optimise_marks_the_cheapest_reflux() {
    let args = [
        "optimise",
        "examples/benzene-toluene.toml",
        "--steps",
        "4",
        "--capital-charge",
        "0.6",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert_eq!(text.matches("  least").count(), 1, "{text}");
    assert!(text.contains("the cheapest reflux is about"), "{text}");
}

#[test]
fn mccabe_can_strip_with_live_steam() {
    let args = [
        "mccabe",
        "methanol",
        "water",
        "--zf",
        "0.3",
        "--xd",
        "0.95",
        "--xb",
        "0.01",
        "--open-steam",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("kmol/h of live water"), "{text}");
}

#[test]
fn mccabe_takes_a_side_stream() {
    let args = [
        "mccabe",
        "benzene",
        "toluene",
        "--zf",
        "0.5",
        "--xd",
        "0.95",
        "--xb",
        "0.05",
        "--reflux",
        "3",
        "--side-draw",
        "10 kmol/h",
        "--side-x",
        "0.8",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(
        text.contains("side stream 10 kmol/h at 0.8 from stage"),
        "{text}"
    );
}

#[test]
fn swing_lays_out_the_two_columns() {
    let args = [
        "swing",
        "ethanol",
        "water",
        "--zf",
        "0.1",
        "--pressures",
        "20 kPa,10 bar",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(
        text.contains("first column at 20 kPa takes the feed"),
        "{text}"
    );
    assert!(text.contains("recycled"), "{text}");
}

#[test]
fn swing_wants_exactly_two_pressures() {
    let args = [
        "swing",
        "ethanol",
        "water",
        "--zf",
        "0.1",
        "--pressures",
        "20 kPa",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 2);
    assert!(text.contains("exactly two pressures"), "{text}");
}

#[test]
fn the_us_flag_reports_in_customary_units() {
    let (code, text) = run(&["--us", "info", "examples/benzene-toluene.toml"]);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("psia"), "{text}");
    assert!(text.contains("lbmol/h"), "{text}");
    assert!(text.contains(" F"), "{text}");
    let (_, text) = run(&["design", "examples/depentaniser.toml", "--us"]);
    assert!(text.contains("MMBtu/h"), "{text}");
    assert!(text.contains("total lbmol/h"), "{text}");
    let (_, text) = run(&["utilities", "examples/depentaniser.toml", "--us"]);
    assert!(text.contains("gpm") && text.contains("lb/h"), "{text}");
}

#[test]
fn rigorous_and_mccabe_write_csv() {
    let dir = std::env::temp_dir().join(format!("stillwright-csv-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let a = dir.join("profile.csv");
    let b = dir.join("steps.csv");
    let (code, text) = run(&[
        "rigorous",
        "examples/benzene-toluene.toml",
        "--csv",
        a.to_str().unwrap(),
    ]);
    assert!(code == 0 || code == 3, "{text}");
    assert!(text.contains("stage table written to"), "{text}");
    let csv = std::fs::read_to_string(&a).unwrap();
    assert!(csv.starts_with("stage,t_c,"), "{csv}");
    let args = [
        "mccabe",
        "benzene",
        "toluene",
        "--zf",
        "0.5",
        "--xd",
        "0.95",
        "--xb",
        "0.05",
        "--csv",
        b.to_str().unwrap(),
    ];
    let (code, _) = run(&args);
    assert_eq!(code, 0);
    let csv = std::fs::read_to_string(&b).unwrap();
    assert!(csv.starts_with("stage,x,y\n1,"), "{csv}");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn rigorous_takes_a_murphree_efficiency_and_a_side_stream() {
    let args = [
        "rigorous",
        "examples/depentaniser.toml",
        "--murphree",
        "0.8",
        "--side-stage",
        "8",
        "--side-flow",
        "20 kmol/h",
    ];
    let (code, text) = run(&args);
    assert!(code == 0 || code == 3, "{text}");
    assert!(
        text.contains("side stream 20 kmol/h from stage 8: "),
        "{text}"
    );
}

#[test]
fn heatpump_weighs_power_against_steam() {
    let (code, text) = run(&["heatpump", "examples/benzene-toluene.toml"]);
    assert!(text.contains("coefficient of performance"), "{text}");
    assert!(code == 0 || code == 3, "{text}");
}

#[test]
fn preheat_reports_the_saving() {
    let (code, text) = run(&["preheat", "examples/benzene-toluene.toml"]);
    assert_eq!(code, 0, "{text}");
    assert!(
        text.contains("passes from the bottoms to the feed"),
        "{text}"
    );
    assert!(text.contains("saving"), "{text}");
}

#[test]
fn the_file_sets_tray_defaults_and_flags_override_them() {
    let (code, text) = run(&["trays", "examples/depentaniser.toml"]);
    assert!(text.contains("sieve trays at 700 mm spacing"), "{text}");
    assert_eq!(code, 0, "{text}");
    let (_, text) = run(&["trays", "examples/depentaniser.toml", "--spacing", "450 mm"]);
    assert!(text.contains("sieve trays at 450 mm spacing"), "{text}");
    let (_, text) = run(&["packing", "examples/depentaniser.toml"]);
    assert!(
        text.contains("structured 250 m2/m3 at 45 degrees"),
        "{text}"
    );
    let (_, text) = run(&[
        "packing",
        "examples/depentaniser.toml",
        "--packing",
        "pall 50",
    ]);
    assert!(text.contains("metal pall rings 50 mm"), "{text}");
}

#[test]
fn mccabe_counts_a_partial_condenser() {
    let args = [
        "mccabe",
        "benzene",
        "toluene",
        "--zf",
        "0.5",
        "--xd",
        "0.95",
        "--xb",
        "0.05",
        "--partial",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(
        text.contains("with the reboiler and the partial condenser"),
        "{text}"
    );
}

#[test]
fn sequence_ranks_the_ways_to_split_a_feed() {
    let args = [
        "sequence",
        "pentane=20",
        "hexane=30",
        "heptane=30",
        "octane=20",
        "--top",
        "2",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(
        text.starts_with("5 ways to separate 4 components"),
        "{text}"
    );
    assert!(
        text.contains("1. ") && text.contains("2. ") && !text.contains("3. "),
        "{text}"
    );
    assert_eq!(text.matches(" | ").count(), 6, "{text}");
}

#[test]
fn control_recommends_a_tray() {
    let (code, text) = run(&["control", "examples/benzene-toluene.toml"]);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("most sensitive"), "{text}");
    assert!(
        text.lines()
            .last()
            .unwrap()
            .starts_with("control on stage "),
        "{text}"
    );
}

#[test]
fn rigorous_rates_every_tray() {
    let (code, text) = run(&["rigorous", "examples/benzene-toluene.toml", "--rate"]);
    assert!(code == 0 || code == 3, "{text}");
    assert!(text.contains("trays rated in a 1.9 m tower"), "{text}");
    assert_eq!(text.matches("nearest flood").count(), 1, "{text}");
}

#[test]
fn equilibrium_and_sizing_commands_follow_the_us_flag() {
    let (_, text) = run(&[
        "--us",
        "flash",
        "pentane=0.3",
        "hexane=0.4",
        "heptane=0.3",
        "-t",
        "72 C",
    ]);
    assert!(
        text.starts_with("two phase at 161.60 F and 14.7 psia"),
        "{text}"
    );
    let (_, text) = run(&["--us", "feed", "benzene=0.4", "toluene=0.6"]);
    assert!(
        text.contains(" F, dew point ") && text.contains("psia"),
        "{text}"
    );
    let (_, text) = run(&["--us", "azeotrope", "ethanol", "water"]);
    assert!(
        text.contains("14.7 psia: minimum boiling azeotrope"),
        "{text}"
    );
    let (_, text) = run(&["--us", "bubble", "benzene=0.5", "toluene=0.5"]);
    assert!(text.starts_with("bubble point 19"), "{text}");
    let (_, text) = run(&["--us", "pressure", "examples/benzene-toluene.toml"]);
    assert!(text.contains("reflux drum 29.3 psia"), "{text}");
    let (_, text) = run(&["--us", "trays", "examples/benzene-toluene.toml"]);
    assert!(text.contains(" ft tangent to tangent"), "{text}");
}

#[test]
fn trays_draws_the_operating_envelope() {
    let dir = std::env::temp_dir().join(format!("stillwright-env-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("envelope.svg");
    let (code, text) = run(&[
        "trays",
        "examples/benzene-toluene.toml",
        "--svg",
        path.to_str().unwrap(),
    ]);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("envelope written to"), "{text}");
    assert!(std::fs::read_to_string(&path).unwrap().contains("flooding"));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn draw_sketches_the_trayed_and_the_packed_column() {
    let dir = std::env::temp_dir().join(format!("stillwright-draw-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let a = dir.join("trays.svg");
    let b = dir.join("packed.svg");
    let (code, text) = run(&[
        "draw",
        "examples/benzene-toluene.toml",
        "-o",
        a.to_str().unwrap(),
    ]);
    assert_eq!(code, 0, "{text}");
    assert!(std::fs::read_to_string(&a)
        .unwrap()
        .contains("trays</text>"));
    let (code, _) = run(&[
        "draw",
        "examples/depentaniser.toml",
        "-o",
        b.to_str().unwrap(),
        "--packed",
    ]);
    assert_eq!(code, 0);
    assert!(std::fs::read_to_string(&b).unwrap().contains("packed beds"));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn sweep_prints_the_trade_and_its_knee() {
    let (code, text) = run(&["sweep", "examples/benzene-toluene.toml", "--steps", "10"]);
    assert_eq!(code, 0, "{text}");
    assert_eq!(
        text.lines().filter(|l| l.contains(" kW")).count(),
        10,
        "{text}"
    );
    assert!(text.contains("saves less than a stage"), "{text}");
}

#[test]
fn batch_draws_its_run() {
    let dir = std::env::temp_dir().join(format!("stillwright-batch-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("run.svg");
    let args = [
        "batch",
        "benzene",
        "toluene",
        "--x0",
        "0.5",
        "--until",
        "0.2",
        "--svg",
        path.to_str().unwrap(),
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(text.contains("run drawn to"), "{text}");
    assert!(std::fs::read_to_string(&path)
        .unwrap()
        .contains("distillate"));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn rayleigh_boils_off_a_multicomponent_charge() {
    let args = [
        "rayleigh",
        "pentane=30",
        "hexane=40",
        "heptane=30",
        "--share",
        "0.4",
    ];
    let (code, text) = run(&args);
    assert_eq!(code, 0, "{text}");
    assert!(
        text.starts_with("simple still boiling off 40% of 100 kmol"),
        "{text}"
    );
    assert_eq!(text.lines().count(), 5, "{text}");
}

#[test]
fn packing_cost_and_recompression_follow_the_us_flag() {
    let (_, text) = run(&["--us", "packing", "examples/depentaniser.toml"]);
    assert!(text.contains(" ft above the feed"), "{text}");
    assert!(text.contains(" psi; "), "{text}");
    let (_, text) = run(&["packing", "examples/depentaniser.toml"]);
    assert!(
        text.contains(" m above the feed") && text.contains(" kPa; "),
        "{text}"
    );
    let (_, text) = run(&["--us", "cost", "examples/benzene-toluene.toml"]);
    assert!(text.contains(" ft across, "), "{text}");
    let (_, text) = run(&["--us", "heatpump", "examples/benzene-toluene.toml"]);
    assert!(
        text.contains("compress the overhead from 17.4 psia to "),
        "{text}"
    );
    let (_, text) = run(&[
        "--us", "mccabe", "benzene", "toluene", "--zf", "0.5", "--xd", "0.95", "--xb", "0.05",
    ]);
    assert!(
        text.starts_with("benzene from toluene at 14.7 psia"),
        "{text}"
    );
    let args = [
        "--us",
        "shortcut",
        "pentane=20",
        "hexane=30",
        "heptane=30",
        "octane=20",
        "--light",
        "hexane",
        "--heavy",
        "heptane",
    ];
    let (_, text) = run(&args);
    assert!(text.contains("at 14.7 psia, feed q"), "{text}");
}

#[test]
fn components_filters_by_boiling_range_and_prints_json() {
    let (code, text) = run(&["components", "--boils-between", "60C,120C"]);
    assert_eq!(code, 0, "{text}");
    assert!(
        text.contains("benzene") && !text.contains("n-pentane"),
        "{text}"
    );
    let (code, text) = run(&["components", "--json", "--boils-between", "75C,85C"]);
    assert_eq!(code, 0, "{text}");
    let v: serde_json::Value = serde_json::from_str(&text).unwrap();
    let names: Vec<&str> = v
        .as_array()
        .unwrap()
        .iter()
        .map(|r| r["name"].as_str().unwrap())
        .collect();
    assert!(
        names.contains(&"ethanol") && names.contains(&"benzene"),
        "{names:?}"
    );
    let (code, text) = run(&["components", "--boils-between", "60C"]);
    assert_eq!(code, 2);
    assert!(text.contains("two temperatures"), "{text}");
}

#[test]
fn compare_sets_trays_beside_packing() {
    let (code, text) = run(&["compare", "examples/benzene-toluene.toml"]);
    assert_eq!(code, 0, "{text}");
    assert!(
        text.lines().nth(2).unwrap().starts_with("sieve trays"),
        "{text}"
    );
    assert!(text.contains("packing loses "), "{text}");
    let vacuum = std::fs::read_to_string("examples/benzene-toluene.toml")
        .unwrap()
        .replace("pressure = \"1.2 bar\"", "pressure = \"30 kPa\"");
    let dir = std::env::temp_dir().join(format!("stillwright-cmp-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("vacuum.toml");
    std::fs::write(&path, vacuum).unwrap();
    let (_, text) = run(&["compare", path.to_str().unwrap()]);
    assert!(text.contains("under vacuum"), "{text}");
    std::fs::remove_dir_all(&dir).unwrap();
}
