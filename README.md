# stillwright

Design calculations for distillation columns, from the command line: equilibrium, flashes,
stage counts by McCabe Thiele and by the shortcut methods, stage by stage simulation, sieve
trays and packing, energy, utilities, cost, batch stills and residue curve maps.

stillwright reads quantities the way process engineers write them (`80 C`, `1.2 barg`,
`450 lbmol/h`) and works internally in kelvin, kPa absolute, kmol/h, metres and kW. Add
`--us` to any command to report in Fahrenheit, psia, lbmol/h, MMBtu/h and feet.

## Building

    cargo build --release

Rust 1.84 or later. The only dependencies are clap, serde, serde_json, toml and thiserror.

## A column file

Most commands read a column description in TOML; `stillwright new benzene=0.4 toluene=0.6`
writes one to start from, and `examples/` holds several.

    name = "Benzene toluene splitter"
    pressure = "1.2 bar"

    [feed]
    flow = "250 kmol/h"
    components = ["benzene", "toluene"]
    fractions = [0.44, 0.56]
    temperature = "85 C"

    [column]
    light_key = "benzene"
    heavy_key = "toluene"
    light_recovery = 0.99
    heavy_recovery = 0.985
    reflux = "1.3x"

Optional sections: `[model]` for an activity coefficient model, `[trays]` and `[packing]`
for the internals, `[utilities]` for site temperatures and prices. A feed may be given as
`flows` instead of a flow and fractions; `condenser = "partial"` and `stripping = "steam"`
change the column's ends.

## Commands

Equilibrium: `components`, `bubble`, `dew`, `vle`, `azeotrope`, `flash`, `feed`, `fit`,
`residue`, `swing`.

Design: `info`, `design`, `mccabe`, `shortcut`, `sweep`, `sequence`, `rigorous`, `control`.

Internals and energy: `trays`, `packing`, `pressure`, `utilities`, `heatpump`, `preheat`.

Money and paper: `cost`, `optimise`, `check`, `report`, `draw`.

Batch: `batch`, `rayleigh`.

Help: `explain` lists the method behind each command, and `--help` on any command lists its
options. Exit codes: 0 for an answer, 2 for an error, 3 when the answer has something to look
at.

## Examples

    stillwright design examples/depentaniser.toml
    stillwright trays examples/benzene-toluene.toml --svg envelope.svg
    stillwright rigorous examples/benzene-toluene.toml --meet --rate
    stillwright residue acetone methanol water --svg map.svg
    stillwright sequence pentane=20 hexane=30 heptane=30 octane=20
    stillwright report examples/benzene-toluene.toml --output report.md
