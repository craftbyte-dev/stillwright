//! Short explanations of the methods behind each command, for `stillwright explain`.

/// A topic: its name, a one line summary and the text.
pub struct Topic {
    pub name: &'static str,
    pub summary: &'static str,
    pub text: &'static str,
}

/// Every topic, in the order a design usually meets them.
pub const TOPICS: &[Topic] = &[
    Topic {
        name: "equilibrium",
        summary: "how liquid and vapour compositions are tied together",
        text: "The vapour is an ideal gas and the liquid follows Raoult's law with an activity \
coefficient: y P = x gamma Psat. Vapour pressures come from Antoine constants, each fitted over \
a range of temperatures that `components NAME` shows; outside it they are extrapolated and \
`check` notes it. A known polar pair takes built in van Laar constants; three or more \
components take Wilson constants matched to those pairs at infinite dilution. A column file \
can give its own model under [model].",
    },
    Topic {
        name: "mccabe",
        summary: "stepping stages for a binary on the x-y diagram",
        text: "McCabe Thiele assumes equal molar overflow: as much vapour condenses on a stage as \
liquid boils, so the operating lines are straight. Stages are stepped from a total condenser \
down to a partial reboiler, which counts as a stage, switching to the stripping line at the \
first stage below where the lines cross: the optimum feed stage. The minimum reflux pinches \
either at the q line or, for curves like ethanol and water, on a tangent; both are searched. \
A Murphree efficiency below one steps on the pseudo equilibrium curve.",
    },
    Topic {
        name: "shortcut",
        summary: "Fenske, Underwood, Gilliland and Kirkbride for many components",
        text: "Fenske gives the minimum stages from the key recoveries and the mean relative \
volatility, the geometric mean of its values at the bubble points of the distillate and the \
bottoms, refined as the non keys settle. Underwood's feed equation has one root between each \
pair of neighbouring volatilities from the heavy to the light key; the largest reflux over \
the roots is the minimum. Gilliland's correlation in Molokanov's form gives the stages at the \
working reflux and Kirkbride's ratio splits them about the feed.",
    },
    Topic {
        name: "rigorous",
        summary: "stage by stage simulation by the bubble point method",
        text: "With the flows fixed, the component balances on all stages form one tridiagonal \
system per component, solved by the Thomas algorithm; the bubble points of the new liquids \
are the next temperatures. With energy balances on, the vapour leaving each stage then comes \
from the stage enthalpy balances and the liquid from the total balance. --meet adjusts the \
reflux ratio and distillate by Newton's method until both key recoveries are met.",
    },
    Topic {
        name: "trays",
        summary: "sieve tray flooding, layout, weeping and pressure drop",
        text: "Flooding uses Fair's correlation through Lygren and Kister's curve, corrected for \
surface tension and foaming, on the net area. The downcomer takes a tenth to a fifth of the \
area with the liquid load. Weeping follows Eduljee's weep point as given by Sinnott and is \
checked at the turndown; left alone, the open area is chosen as large as weeping allows. The \
tray pressure drop is the dry orifice head, the weir and its Francis crest, and a residual; \
the downcomer must back up less than half the spacing plus the weir and hold its liquid for \
three seconds. O'Connell's correlation gives the overall efficiency.",
    },
    Topic {
        name: "packing",
        summary: "packed beds: flooding, HETP and pressure drop",
        text: "Flooding is the lower of the Eckert curve in Leva's form and the velocity at which \
Robbins's pressure drop reaches Kister and Gill's pressure drop at flood; for light vapours \
the curve alone runs well past where a bed floods. HETP is 18 nominal sizes for random \
packing and 100 C / a + 0.1 m for structured, beds are split at 6 m (random) or 7.5 m, and a \
bed below its minimum wetting rate is flagged.",
    },
    Topic {
        name: "pressure",
        summary: "choosing the operating pressure",
        text: "The distillate's bubble pressure at the cooling water temperature plus an approach \
sets the condenser. Below 2 bar there is no gain in going lower; to 14.8 bar a total \
condenser serves, to 25.2 bar a partial one, and above that the overhead needs a refrigerant. \
The reboiler sits at the top pressure plus the condenser and tray drops; a limit on the \
bottoms temperature brings the whole column down until the bottoms boil at it.",
    },
    Topic {
        name: "batch",
        summary: "simple stills and batch columns",
        text: "Simple distillation follows Rayleigh's equation. A batch column at constant reflux \
finds the distillate that its stages make from each still composition and integrates the \
still down; one holding the distillate steady finds the reflux each still composition needs \
and integrates the boilup, R + 1 moles per mole of distillate.",
    },
    Topic {
        name: "residue",
        summary: "residue curve maps of three components",
        text:
            "A residue curve is the path of the liquid in a simple still, dx/dxi = x - y. Curves \
run from a lightest node (a pure component or a minimum boiling azeotrope) to a heaviest one, \
and a column's products cannot cross the boundaries between families of curves. End points \
are settled onto the azeotrope or pure component the curve was heading for.",
    },
    Topic {
        name: "swing",
        summary: "pressure swing distillation across a moving azeotrope",
        text:
            "When an azeotrope shifts with pressure, two columns at two pressures can step across \
it: the first strips the heavy component and sends a distillate just short of its azeotrope \
to the second, where that stream lies on the other side of the second azeotrope. The \
balances give the recycle between them, which grows as the two azeotropes draw together.",
    },
    Topic {
        name: "cost",
        summary: "capital, utilities and the optimum reflux",
        text:
            "The shell is sized by the ASME Section VIII formula at the larger of 10% and 170 kPa \
over the operating pressure, never thinner than a shop rolls. Trays and exchangers are priced \
by area, utilities by the tonne and the cubic metre, and the capital spread over the years by \
a capital charge. optimise sweeps the reflux and refines the cheapest point.",
    },
    Topic {
        name: "files",
        summary: "the column description file",
        text: "A TOML file with name and pressure at the top, then [feed] (flow, components, \
fractions and one of temperature, q or vapour_fraction), [column] (light_key, heavy_key, \
light_recovery, heavy_recovery, reflux as a ratio or as 1.3x the minimum, and an optional \
murphree) and an optional [model] (kind with its constants). The examples folder holds \
several to start from, and `new` writes one.",
    },
];

/// Find a topic by name or by the start of its name.
pub fn find(name: &str) -> Option<&'static Topic> {
    let want = name.trim().to_ascii_lowercase();
    TOPICS.iter().find(|t| t.name == want).or_else(|| {
        let matches: Vec<&Topic> = TOPICS
            .iter()
            .filter(|t| t.name.starts_with(&want))
            .collect();
        (matches.len() == 1).then(|| matches[0])
    })
}

/// Wrap text to lines of at most `width` characters.
pub fn wrap(text: &str, width: usize) -> String {
    let mut out = String::new();
    let mut line = String::new();
    for word in text.split_whitespace() {
        if !line.is_empty() && line.len() + 1 + word.len() > width {
            out += &line;
            out.push('\n');
            line.clear();
        }
        if !line.is_empty() {
            line.push(' ');
        }
        line += word;
    }
    if !line.is_empty() {
        out += &line;
        out.push('\n');
    }
    out
}
