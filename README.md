# stillwright

Design calculations for distillation columns, from the command line.

stillwright reads quantities the way process engineers write them (`80 C`, `1.2 barg`,
`450 lbmol/h`) and works internally in kelvin, kPa absolute, kmol/h, metres and kW.

## Building

    cargo build --release

Rust 1.84 or later.

## Commands

    stillwright convert "100 C" F
