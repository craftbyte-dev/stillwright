//! Plain SVG drawings: a small plot with axes, and the diagrams built on it.

use crate::mccabe::{Design, Spec};

/// Escape text for an SVG text node or attribute.
pub fn escape(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

/// A two dimensional plot with linear axes.
pub struct Plot {
    width: f64,
    height: f64,
    margin: f64,
    x: (f64, f64),
    y: (f64, f64),
    body: Vec<String>,
}

/// Colours used across the drawings, chosen to read on white and in print.
pub const INK: &str = "#222222";
pub const GRID: &str = "#dddddd";
pub const BLUE: &str = "#1f5fa8";
pub const RED: &str = "#b8322a";
pub const GREEN: &str = "#2f7d32";
pub const GREY: &str = "#777777";

impl Plot {
    /// A plot of the given size in pixels covering the ranges given.
    pub fn new(width: f64, height: f64, x: (f64, f64), y: (f64, f64)) -> Self {
        Plot {
            width,
            height,
            margin: 56.0,
            x,
            y,
            body: Vec::new(),
        }
    }

    /// Screen coordinates of a data point.
    pub fn at(&self, x: f64, y: f64) -> (f64, f64) {
        let w = self.width - 2.0 * self.margin;
        let h = self.height - 2.0 * self.margin;
        let sx = self.margin + (x - self.x.0) / (self.x.1 - self.x.0) * w;
        let sy = self.height - self.margin - (y - self.y.0) / (self.y.1 - self.y.0) * h;
        (sx, sy)
    }

    /// A polyline through data points.
    pub fn line(&mut self, points: &[(f64, f64)], colour: &str, width: f64, dashed: bool) {
        if points.len() < 2 {
            return;
        }
        let path: Vec<String> = points
            .iter()
            .map(|&(x, y)| {
                let (a, b) = self.at(x, y);
                format!("{a:.1},{b:.1}")
            })
            .collect();
        let dash = if dashed {
            " stroke-dasharray=\"6 4\""
        } else {
            ""
        };
        self.body.push(format!(
            "<polyline points=\"{}\" fill=\"none\" stroke=\"{colour}\" stroke-width=\"{width}\"{dash}/>",
            path.join(" ")
        ));
    }

    /// A small filled circle at a data point.
    pub fn dot(&mut self, x: f64, y: f64, colour: &str) {
        let (a, b) = self.at(x, y);
        self.body.push(format!(
            "<circle cx=\"{a:.1}\" cy=\"{b:.1}\" r=\"3\" fill=\"{colour}\"/>"
        ));
    }

    /// A label at a data point.
    pub fn label(&mut self, x: f64, y: f64, text: &str, colour: &str) {
        let (a, b) = self.at(x, y);
        self.body.push(format!(
            "<text x=\"{a:.1}\" y=\"{b:.1}\" fill=\"{colour}\" font-size=\"12\">{}</text>",
            escape(text)
        ));
    }

    /// Axes with grid lines every `step` along each, and their names.
    pub fn axes(&mut self, step: (f64, f64), names: (&str, &str)) {
        let ticks = |lo: f64, hi: f64, s: f64| -> Vec<f64> {
            let first = (lo / s).ceil() as i64;
            let last = (hi / s).floor() as i64;
            (first..=last).map(|i| i as f64 * s).collect()
        };
        for v in ticks(self.x.0, self.x.1, step.0) {
            let (a, top) = self.at(v, self.y.1);
            let (_, bottom) = self.at(v, self.y.0);
            self.body.push(format!(
                "<line x1=\"{a:.1}\" y1=\"{top:.1}\" x2=\"{a:.1}\" y2=\"{bottom:.1}\" stroke=\"{GRID}\"/>\
                 <text x=\"{a:.1}\" y=\"{:.1}\" font-size=\"11\" text-anchor=\"middle\" fill=\"{INK}\">{}</text>",
                bottom + 16.0,
                trim(v)
            ));
        }
        for v in ticks(self.y.0, self.y.1, step.1) {
            let (left, b) = self.at(self.x.0, v);
            let (right, _) = self.at(self.x.1, v);
            self.body.push(format!(
                "<line x1=\"{left:.1}\" y1=\"{b:.1}\" x2=\"{right:.1}\" y2=\"{b:.1}\" stroke=\"{GRID}\"/>\
                 <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"11\" text-anchor=\"end\" fill=\"{INK}\">{}</text>",
                left - 6.0,
                b + 4.0,
                trim(v)
            ));
        }
        let (x0, y0) = self.at(self.x.0, self.y.0);
        let (x1, y1) = self.at(self.x.1, self.y.1);
        self.body.push(format!(
            "<rect x=\"{x0:.1}\" y=\"{y1:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"none\" stroke=\"{INK}\"/>",
            x1 - x0,
            y0 - y1
        ));
        self.body.push(format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"13\" text-anchor=\"middle\" fill=\"{INK}\">{}</text>",
            0.5 * (x0 + x1),
            self.height - 12.0,
            escape(names.0)
        ));
        self.body.push(format!(
            "<text x=\"16\" y=\"{:.1}\" font-size=\"13\" text-anchor=\"middle\" fill=\"{INK}\" transform=\"rotate(-90 16 {:.1})\">{}</text>",
            0.5 * (y0 + y1),
            0.5 * (y0 + y1),
            escape(names.1)
        ));
    }

    /// Tick labels down the right edge for a second scale running from `lo` at the bottom of
    /// the plot to `hi` at the top.
    pub fn right_axis(&mut self, lo: f64, hi: f64, step: f64, name: &str) {
        if !(hi > lo && step > 0.0) {
            return;
        }
        let first = (lo / step).ceil() as i64;
        let last = (hi / step).floor() as i64;
        for i in first..=last {
            let v = i as f64 * step;
            let frac = (v - lo) / (hi - lo);
            let y = self.y.0 + frac * (self.y.1 - self.y.0);
            let (right, b) = self.at(self.x.1, y);
            self.body.push(format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"11\" fill=\"{RED}\">{}</text>",
                right + 6.0,
                b + 4.0,
                trim(v)
            ));
        }
        let (right, top) = self.at(self.x.1, self.y.1);
        let (_, bottom) = self.at(self.x.1, self.y.0);
        let mid = 0.5 * (top + bottom);
        self.body.push(format!(
            "<text x=\"{x:.1}\" y=\"{mid:.1}\" font-size=\"13\" text-anchor=\"middle\" fill=\"{RED}\" transform=\"rotate(90 {x:.1} {mid:.1})\">{}</text>",
            escape(name),
            x = right + 40.0,
        ));
    }

    /// The finished document with a title across the top.
    pub fn finish(self, title: &str) -> String {
        format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\" font-family=\"sans-serif\">\n\
             <rect width=\"{w}\" height=\"{h}\" fill=\"white\"/>\n\
             <text x=\"{:.1}\" y=\"24\" font-size=\"15\" text-anchor=\"middle\" fill=\"{INK}\">{}</text>\n{}\n</svg>\n",
            self.width / 2.0,
            escape(title),
            self.body.join("\n"),
            w = self.width,
            h = self.height,
        )
    }
}

fn trim(v: f64) -> String {
    let s = format!("{v:.2}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// The McCabe Thiele diagram: equilibrium curve, diagonal, q line, both operating lines and
/// the stages stepped between them.
pub fn mccabe(curve: &[(f64, f64)], d: &Design, spec: &Spec, title: &str) -> String {
    let mut p = Plot::new(640.0, 640.0, (0.0, 1.0), (0.0, 1.0));
    p.axes((0.1, 0.1), ("liquid fraction x", "vapour fraction y"));
    p.line(&[(0.0, 0.0), (1.0, 1.0)], GREY, 1.0, false);
    p.line(curve, BLUE, 2.0, false);
    let (cx, cy) = d.cross;
    p.line(&[(spec.zf, spec.zf), (cx, cy)], GREEN, 1.5, true);
    p.line(&[(spec.xd, spec.xd), (cx, cy)], RED, 1.5, false);
    p.line(&[(spec.xb, spec.xb), (cx, cy)], RED, 1.5, false);
    let mut stairs = vec![(spec.xd, spec.xd)];
    for (i, &(x, y)) in d.steps.iter().enumerate() {
        stairs.push((x, y));
        // the vapour rising into the next stage comes off the stripping line from the feed
        // stage down, as in the stepping itself
        let below = if i + 1 < d.feed_stage {
            d.rectifying(x, spec.xd)
        } else {
            d.stripping(x, spec.xb)
        };
        stairs.push((x, below.max(x)));
    }
    p.line(&stairs, INK, 1.0, false);
    for (i, &(x, y)) in d.steps.iter().enumerate() {
        if (i + 1) % 5 == 0 || i + 1 == d.feed_stage {
            p.label(x - 0.035, y + 0.015, &format!("{}", i + 1), INK);
        }
    }
    for (x, label) in [(spec.xb, "xB"), (spec.zf, "zF"), (spec.xd, "xD")] {
        p.dot(x, x, INK);
        p.label(x + 0.01, x - 0.03, label, INK);
    }
    p.finish(title)
}

/// Colours for one line per component, cycled.
pub const SERIES: [&str; 6] = [BLUE, GREEN, "#8a4fb5", "#c27c0e", "#127a8a", GREY];

/// A column profile: liquid fraction of each component down the stages, with the stage
/// temperatures against a second scale on the right.
pub fn profile(names: &[String], x: &[Vec<f64>], t_celsius: &[f64], title: &str) -> String {
    let n = x.len();
    // stage 1 at the top: plot stage numbers downward by negating them
    let mut p = Plot::new(720.0, 560.0, (0.0, 1.0), (-(n as f64), -1.0));
    p.axes((0.1, 1.0e9), ("liquid mole fraction", "stage from the top"));
    for j in (0..n).step_by((n / 10).max(1)) {
        let (left, b) = p.at(0.0, -((j + 1) as f64));
        p.body.push(format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"11\" text-anchor=\"end\" fill=\"{INK}\">{}</text>",
            left - 6.0,
            b + 4.0,
            j + 1
        ));
    }
    for (i, name) in names.iter().enumerate() {
        let colour = SERIES[i % SERIES.len()];
        let pts: Vec<(f64, f64)> = (0..n).map(|j| (x[j][i], -((j + 1) as f64))).collect();
        p.line(&pts, colour, 2.0, false);
        let (lx, ly) = pts[n / 2];
        p.label(lx.clamp(0.02, 0.8), ly, name, colour);
    }
    let lo = t_celsius.iter().cloned().fold(f64::INFINITY, f64::min);
    let hi = t_celsius.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let (lo, hi) = if hi - lo < 1.0 {
        (lo - 1.0, hi + 1.0)
    } else {
        (lo, hi)
    };
    // temperature drawn on the composition axis: lo at the left edge, hi at the right
    let pts: Vec<(f64, f64)> = (0..n)
        .map(|j| ((t_celsius[j] - lo) / (hi - lo), -((j + 1) as f64)))
        .collect();
    p.line(&pts, RED, 1.5, true);
    p.label(0.82, -1.0 - 0.04 * n as f64, "temperature", RED);
    p.right_axis(-(n as f64), -1.0, 1.0e9, "stage");
    let step = ((hi - lo) / 5.0).max(1.0).round();
    let mut q = String::new();
    let mut v = (lo / step).ceil() * step;
    while v <= hi {
        let (sx, bottom) = p.at((v - lo) / (hi - lo), -(n as f64));
        q += &format!(
            "<text x=\"{sx:.1}\" y=\"{:.1}\" font-size=\"11\" text-anchor=\"middle\" fill=\"{RED}\">{} C</text>",
            bottom + 30.0,
            trim(v)
        );
        v += step;
    }
    p.body.push(q);
    p.finish(title)
}

/// Screen position of a ternary composition: the first component at the bottom left, the
/// second at the bottom right and the third at the top.
fn ternary(x: &[f64]) -> (f64, f64) {
    (x[1] + 0.5 * x[2], 0.866_025 * x[2])
}

/// A residue curve map on a triangle, with the nodes marked and the corners named.
pub fn triangle(
    names: &[String],
    curves: &[Vec<Vec<f64>>],
    nodes: &[Vec<f64>],
    title: &str,
) -> String {
    let mut p = Plot::new(640.0, 600.0, (-0.08, 1.08), (-0.08, 0.95));
    let corners = [(0.0, 0.0), (1.0, 0.0), (0.5, 0.866_025), (0.0, 0.0)];
    p.line(&corners, INK, 1.5, false);
    for (i, c) in curves.iter().enumerate() {
        let pts: Vec<(f64, f64)> = c.iter().map(|x| ternary(x)).collect();
        p.line(&pts, SERIES[i % 2], 1.0, false);
    }
    for n in nodes {
        let (a, b) = ternary(n);
        p.dot(a, b, RED);
    }
    p.label(-0.06, -0.05, &names[0], INK);
    p.label(0.98, -0.05, &names[1], INK);
    p.label(0.46, 0.89, &names[2], INK);
    p.finish(title)
}

/// One point of a binary equilibrium curve: liquid and vapour fractions of the first
/// component and the temperature in Celsius.
pub type VlePoint = (f64, f64, f64);

/// The T-x-y diagram of a binary: the bubble line against x and the dew line against y.
pub fn txy(curve: &[VlePoint], light: &str, title: &str) -> String {
    let lo = curve.iter().map(|c| c.2).fold(f64::INFINITY, f64::min);
    let hi = curve.iter().map(|c| c.2).fold(f64::NEG_INFINITY, f64::max);
    let pad = ((hi - lo) * 0.08).max(0.5);
    let step = nice_step(hi - lo);
    let mut p = Plot::new(640.0, 480.0, (0.0, 1.0), (lo - pad, hi + pad));
    p.axes(
        (0.1, step),
        (&format!("fraction of {light}"), "temperature C"),
    );
    let bubble: Vec<(f64, f64)> = curve.iter().map(|c| (c.0, c.2)).collect();
    let dew: Vec<(f64, f64)> = curve.iter().map(|c| (c.1, c.2)).collect();
    p.line(&bubble, BLUE, 2.0, false);
    p.line(&dew, RED, 2.0, false);
    let mid = curve[curve.len() / 2];
    p.label(mid.0 + 0.02, mid.2 - pad * 0.3, "bubble line", BLUE);
    p.label(mid.1 + 0.02, mid.2 + pad * 0.5, "dew line", RED);
    p.finish(title)
}

/// The x-y diagram of a binary with the diagonal, and measured points if there are any.
pub fn xy(curve: &[VlePoint], measured: &[(f64, f64)], light: &str, title: &str) -> String {
    let mut p = Plot::new(560.0, 560.0, (0.0, 1.0), (0.0, 1.0));
    p.axes(
        (0.1, 0.1),
        (&format!("liquid fraction of {light}"), "vapour fraction"),
    );
    p.line(&[(0.0, 0.0), (1.0, 1.0)], GREY, 1.0, false);
    let pts: Vec<(f64, f64)> = curve.iter().map(|c| (c.0, c.1)).collect();
    p.line(&pts, BLUE, 2.0, false);
    for &(x, y) in measured {
        p.dot(x, y, RED);
    }
    p.finish(title)
}

/// A round grid step giving about five to ten lines over a span.
pub fn nice_step(span: f64) -> f64 {
    if !(span.is_finite() && span > 0.0) {
        return 1.0;
    }
    let raw = span / 6.0;
    let mag = 10f64.powf(raw.log10().floor());
    let unit = raw / mag;
    let nice = if unit < 1.5 {
        1.0
    } else if unit < 3.5 {
        2.0
    } else if unit < 7.5 {
        5.0
    } else {
        10.0
    };
    nice * mag
}

/// A tray's performance diagram: vapour against liquid, bounded by flooding above, weeping
/// below and the downcomer to the right, with the operating line through the design point.
pub fn envelope(e: &crate::trays::Envelope, title: &str) -> String {
    let all = e
        .flood
        .iter()
        .chain(&e.weep)
        .chain(&e.backup)
        .chain(std::iter::once(&e.design));
    let (mut xmax, mut ymax) = (0.0f64, 0.0f64);
    for &(x, y) in all {
        xmax = xmax.max(x);
        ymax = ymax.max(y);
    }
    let (xmax, ymax) = (xmax * 1.05, ymax * 1.1);
    let mut p = Plot::new(640.0, 480.0, (0.0, xmax), (0.0, ymax));
    p.axes(
        (nice_step(xmax), nice_step(ymax)),
        ("liquid kg/s", "vapour kg/s"),
    );
    p.line(&e.flood, RED, 2.0, false);
    p.line(&e.weep, BLUE, 2.0, false);
    p.line(&e.backup, GREEN, 2.0, false);
    let (l0, v0) = e.design;
    let k = (xmax / l0).min(ymax / v0);
    p.line(&[(0.0, 0.0), (l0 * k, v0 * k)], GREY, 1.0, true);
    p.dot(l0, v0, INK);
    p.label(l0 * 1.03, v0, "design", INK);
    if let Some(&(x, y)) = e.flood.get(e.flood.len() / 3) {
        p.label(x, y * 1.03, "flooding", RED);
    }
    if let Some(&(x, y)) = e.weep.get(e.weep.len() / 3) {
        p.label(x, y * 0.85, "weeping", BLUE);
    }
    if let Some(&(x, y)) = e.backup.get(e.backup.len() / 2) {
        p.label(x * 0.9, y, "downcomer", GREEN);
    }
    p.finish(title)
}

/// What an elevation sketch of a column shows.
#[derive(Debug, Clone, PartialEq)]
pub struct Sketch {
    pub title: String,
    /// m
    pub diameter: f64,
    pub height: f64,
    /// Space above the top tray (or bed) and below the bottom one, m.
    pub top_space: f64,
    pub bottom_space: f64,
    /// Real trays and the feed tray from the top; ignored when there are beds.
    pub trays: usize,
    pub feed_tray: usize,
    /// Packed beds as heights from the top tangent, start and end, m.
    pub beds: Vec<(f64, f64)>,
    /// Where the feed enters, m below the top tangent, for a packed column.
    pub feed_depth: f64,
}

/// An elevation sketch: the shell to scale in height, its trays or beds, the feed, and the
/// condenser, reflux drum and reboiler around it.
pub fn column(k: &Sketch) -> String {
    let (w, h) = (520.0, 760.0);
    let top = 70.0;
    let scale = (h - 140.0) / k.height;
    let width = (k.diameter * scale).clamp(50.0, 140.0);
    let left = 170.0;
    let right = left + width;
    let y = |m: f64| top + m * scale;
    let mut b: Vec<String> = Vec::new();
    b.push(format!(
        "<rect x=\"{left:.1}\" y=\"{top:.1}\" width=\"{width:.1}\" height=\"{:.1}\" rx=\"{:.1}\" fill=\"#f4f6f8\" stroke=\"{INK}\" stroke-width=\"2\"/>",
        k.height * scale,
        width / 4.0
    ));
    if k.beds.is_empty() {
        let n = k.trays.max(1);
        let span = k.height - k.top_space - k.bottom_space;
        for i in 0..n {
            let at = k.top_space + span * i as f64 / (n.max(2) - 1) as f64;
            let colour = if i + 1 == k.feed_tray { RED } else { GREY };
            b.push(format!(
                "<line x1=\"{left:.1}\" y1=\"{yy:.1}\" x2=\"{right:.1}\" y2=\"{yy:.1}\" stroke=\"{colour}\"/>",
                yy = y(at)
            ));
        }
    } else {
        for &(a, z) in &k.beds {
            b.push(format!(
                "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"#dfe7ef\" stroke=\"{GREY}\"/>",
                left + 4.0,
                y(a),
                width - 8.0,
                (z - a) * scale
            ));
        }
    }
    let feed_y = if k.beds.is_empty() {
        let n = k.trays.max(2);
        let span = k.height - k.top_space - k.bottom_space;
        y(k.top_space + span * (k.feed_tray.max(1) - 1) as f64 / (n - 1) as f64)
    } else {
        y(k.feed_depth)
    };
    b.push(format!(
        "<line x1=\"60\" y1=\"{feed_y:.1}\" x2=\"{left:.1}\" y2=\"{feed_y:.1}\" stroke=\"{RED}\" stroke-width=\"2\"/>\
         <text x=\"60\" y=\"{:.1}\" font-size=\"12\" fill=\"{RED}\">feed</text>",
        feed_y - 6.0
    ));
    // overhead line, condenser and reflux drum
    let cx = right + 90.0;
    b.push(format!(
        "<polyline points=\"{mid:.1},{top:.1} {mid:.1},{t0:.1} {cx:.1},{t0:.1} {cx:.1},{t1:.1}\" fill=\"none\" stroke=\"{INK}\"/>\
         <circle cx=\"{cx:.1}\" cy=\"{t1:.1}\" r=\"16\" fill=\"white\" stroke=\"{BLUE}\" stroke-width=\"2\"/>\
         <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"12\" fill=\"{BLUE}\">condenser</text>\
         <rect x=\"{:.1}\" y=\"{:.1}\" width=\"60\" height=\"24\" rx=\"10\" fill=\"white\" stroke=\"{INK}\"/>\
         <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"12\" fill=\"{INK}\">drum</text>",
        cx + 22.0,
        top + 4.0,
        cx - 30.0,
        top + 40.0,
        cx - 14.0,
        top + 56.0,
        mid = 0.5 * (left + right),
        t0 = top - 30.0,
        t1 = top - 2.0,
    ));
    // reboiler at the foot
    let foot = top + k.height * scale;
    b.push(format!(
        "<polyline points=\"{mid:.1},{foot:.1} {mid:.1},{f1:.1} {rx:.1},{f1:.1} {rx:.1},{f2:.1} {right:.1},{f2:.1}\" fill=\"none\" stroke=\"{INK}\"/>\
         <circle cx=\"{rx:.1}\" cy=\"{f3:.1}\" r=\"16\" fill=\"white\" stroke=\"{RED}\" stroke-width=\"2\"/>\
         <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"12\" fill=\"{RED}\">reboiler</text>",
        right + 112.0,
        foot + 30.0,
        mid = 0.5 * (left + right),
        f1 = foot + 24.0,
        f2 = foot - 30.0,
        f3 = foot + 2.0,
        rx = right + 90.0,
    ));
    // dimensions
    b.push(format!(
        "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"12\" fill=\"{INK}\" text-anchor=\"end\">{}</text>\
         <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"12\" fill=\"{INK}\" text-anchor=\"middle\">{} m across</text>",
        left - 10.0,
        top + k.height * scale / 2.0,
        escape(&format!("{:.1} m", k.height)),
        0.5 * (left + right),
        foot + 60.0,
        trim(k.diameter)
    ));
    let what = if k.beds.is_empty() {
        format!("{} trays", k.trays)
    } else {
        format!("{} packed beds", k.beds.len())
    };
    b.push(format!(
        "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"12\" fill=\"{INK}\" text-anchor=\"middle\">{}</text>",
        0.5 * (left + right),
        foot + 76.0,
        escape(&what)
    ));
    format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\" font-family=\"sans-serif\">\n\
         <rect width=\"{w}\" height=\"{h}\" fill=\"white\"/>\n\
         <text x=\"{:.1}\" y=\"24\" font-size=\"15\" text-anchor=\"middle\" fill=\"{INK}\">{}</text>\n{}\n</svg>\n",
        w / 2.0,
        escape(&k.title),
        b.join("\n")
    )
}

/// Stages and reboiler duty against reflux, the duty on a second scale.
pub fn sweep(points: &[crate::sweep::Point], title: &str) -> String {
    let x0 = points.first().map_or(1.0, |p| p.reflux);
    let x1 = points.last().map_or(2.0, |p| p.reflux);
    let n_max = points.iter().map(|p| p.stages).fold(0.0, f64::max) * 1.1;
    let mut p = Plot::new(640.0, 480.0, (x0, x1), (0.0, n_max));
    p.axes(
        (nice_step(x1 - x0), nice_step(n_max)),
        ("reflux ratio", "equilibrium stages"),
    );
    let stages: Vec<(f64, f64)> = points.iter().map(|q| (q.reflux, q.stages)).collect();
    p.line(&stages, BLUE, 2.0, false);
    let q_lo = points
        .iter()
        .map(|q| q.reboiler)
        .fold(f64::INFINITY, f64::min);
    let q_hi = points
        .iter()
        .map(|q| q.reboiler)
        .fold(0.0, f64::max)
        .max(q_lo * 1.01);
    let duty: Vec<(f64, f64)> = points
        .iter()
        .map(|q| (q.reflux, (q.reboiler - q_lo) / (q_hi - q_lo) * n_max))
        .collect();
    p.line(&duty, RED, 1.5, true);
    p.right_axis(
        q_lo,
        q_hi + (q_hi - q_lo) * 0.1,
        nice_step(q_hi - q_lo),
        "reboiler kW",
    );
    p.label(x0 + 0.05 * (x1 - x0), n_max * 0.95, "stages", BLUE);
    p.label(x0 + 0.65 * (x1 - x0), n_max * 0.95, "reboiler duty", RED);
    p.finish(title)
}

/// A batch run: the still and distillate compositions against the share of the charge
/// distilled, with the reflux on a second scale when it changes.
pub fn batch(run: &crate::batch::Run, charge: f64, light: &str, title: &str) -> String {
    let mut p = Plot::new(640.0, 480.0, (0.0, 1.0), (0.0, 1.0));
    p.axes(
        (0.1, 0.1),
        (
            "share of the charge distilled",
            &format!("fraction of {light}"),
        ),
    );
    let off = |w: f64| 1.0 - w / charge;
    let still: Vec<(f64, f64)> = run
        .points
        .iter()
        .map(|q| (off(q.still), q.x_still))
        .collect();
    let top: Vec<(f64, f64)> = run
        .points
        .iter()
        .map(|q| (off(q.still), q.x_distillate))
        .collect();
    p.line(&still, BLUE, 2.0, false);
    p.line(&top, GREEN, 2.0, false);
    p.label(0.02, still[0].1 - 0.05, "still", BLUE);
    p.label(0.02, (top[0].1 + 0.03).min(0.97), "distillate", GREEN);
    let r_lo = run
        .points
        .iter()
        .map(|q| q.reflux)
        .fold(f64::INFINITY, f64::min);
    let r_hi = run.points.iter().map(|q| q.reflux).fold(0.0, f64::max);
    if r_hi > r_lo * 1.001 {
        let scaled: Vec<(f64, f64)> = run
            .points
            .iter()
            .map(|q| (off(q.still), q.reflux / r_hi))
            .collect();
        p.line(&scaled, RED, 1.5, true);
        p.right_axis(0.0, r_hi, nice_step(r_hi), "reflux ratio");
    }
    p.finish(title)
}
