//! Comma separated tables for spreadsheets.

/// Quote a cell if it holds a comma, a quote or a line break.
pub fn cell(text: &str) -> String {
    if text.contains([',', '"', '\n', '\r']) {
        format!("\"{}\"", text.replace('"', "\"\""))
    } else {
        text.to_string()
    }
}

/// A table built row by row and written as CSV.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Csv {
    rows: Vec<String>,
    width: usize,
}

impl Csv {
    /// A table with the given header.
    pub fn new(header: &[String]) -> Self {
        Csv {
            rows: vec![header.iter().map(|h| cell(h)).collect::<Vec<_>>().join(",")],
            width: header.len(),
        }
    }

    /// Add a row of numbers, printed with enough figures to read back exactly enough.
    pub fn numbers(&mut self, values: &[f64]) {
        assert_eq!(values.len(), self.width, "a row must match the header");
        self.rows.push(
            values
                .iter()
                .map(|v| {
                    format!("{v:.8}")
                        .trim_end_matches('0')
                        .trim_end_matches('.')
                        .to_string()
                })
                .collect::<Vec<_>>()
                .join(","),
        );
    }

    /// The number of rows below the header.
    pub fn len(&self) -> usize {
        self.rows.len() - 1
    }

    /// True when the table has only its header.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The whole table with a closing newline.
    pub fn text(&self) -> String {
        self.rows.join("\n") + "\n"
    }
}

/// A rigorous profile as a table: stage, temperature, pressure, flows, then the liquid and
/// vapour fraction of each component.
pub fn profile(names: &[String], p: &crate::rigorous::Profile) -> Csv {
    let mut header: Vec<String> = ["stage", "t_c", "p_kpa", "l_kmol_h", "v_kmol_h"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    header.extend(names.iter().map(|n| format!("x {n}")));
    header.extend(names.iter().map(|n| format!("y {n}")));
    let mut t = Csv::new(&header);
    for j in 0..p.t.len() {
        let mut row = vec![
            (j + 1) as f64,
            p.t[j] - crate::units::ZERO_CELSIUS,
            p.p[j],
            p.l[j],
            p.v[j],
        ];
        row.extend(&p.x[j]);
        row.extend(&p.y[j]);
        t.numbers(&row);
    }
    t
}
