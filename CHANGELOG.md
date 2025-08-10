# Changelog

## 0.3.0

- Distillation sequences ranked by their vapour load, multicomponent simple stills and a
  reflux sweep showing where more reflux stops buying stages.
- Trays against packing for one column, a tray's operating envelope, an elevation sketch and
  a tray by tray rating of the simulated column.
- Live steam stripping and partial condensers from the column file, feeds given as component
  flows, and a second vapour pressure fit for water above its boiling point.
- The report now checks the design stage by stage, names a control tray and costs the column.
- A minimum reflux across an azeotrope is refused rather than reported as nonsense.

## 0.2.0

- Packed columns: a catalogue, flooding bounded by pressure drop, HETP, beds and Robbins
  pressure drop.
- Stage by stage simulation by the bubble point method, with energy balances, Murphree
  efficiency, a liquid side stream, a solve for the reflux and distillate that meet both key
  recoveries, tray by tray rating and a control tray choice.
- Batch distillation: simple stills, constant reflux and constant distillate composition.
- Residue curve maps, Wilson models built from the known binary pairs, pressure swing
  distillation and fitting of activity constants to measured data.
- Costing of the shell, trays and exchangers, the optimum reflux, vapour recompression and
  feed preheating against the bottoms.
- Column files may carry tray, packing and site settings; reports in US customary units.

## 0.1.0

- Unit parsing, the component library and ideal and non ideal equilibrium.
- Flash calculations, McCabe Thiele with minimum reflux and minimum stages, and the shortcut
  methods.
- Sieve tray sizing, O'Connell efficiency, condenser and reboiler duties and utilities.
