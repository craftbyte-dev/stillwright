#![allow(dead_code)]

/// Run the command line and return the exit code and what it printed.
pub fn run(args: &[&str]) -> (u8, String) {
    let mut argv = vec!["stillwright".to_string()];
    argv.extend(args.iter().map(|a| a.to_string()));
    let mut out = Vec::new();
    let code = match stillwright::cli::run(&argv, &mut out) {
        Ok(code) => code,
        Err(e) => {
            out.extend_from_slice(format!("error: {e}\n").as_bytes());
            2
        }
    };
    (code, String::from_utf8(out).expect("output is text"))
}

/// Assert two numbers agree within a relative tolerance.
pub fn close(got: f64, want: f64, rel: f64) {
    let scale = want.abs().max(1e-12);
    assert!(
        (got - want).abs() <= rel * scale,
        "got {got}, wanted {want} within {rel}"
    );
}
