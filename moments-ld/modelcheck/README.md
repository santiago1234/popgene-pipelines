## Predictive checks

This pipeline performs predictive checks for demographic models inferred from
LD-based summaries, using *independent* statistics computed from inferred ARGs.

For each candidate model, we:

- simulate a tree sequence from the YAML specification (`modelcheck-simulate`)
- compute pair coalescence-rate summaries on the simulated TS
  (`modelcheck-coal-rates`)
- compute the same summaries on SINGER-inferred TSZ files (data)

These coalescence-rate summaries are not the targets used during LD inference;
they provide an independent, ARG-based validation of whether the model
reproduces the observed genealogical patterns.

Outputs include:
- within-population pair coalescence rates (`rate_AA`)
- cross-population pair coalescence rates (`rate_AB`) and RCCR: \[
  \mathrm{RCCR}(t) = \frac{2\,\lambda_{AB}(t)}{\lambda_{AA}(t) +
  \lambda_{BB}(t)} \]

All results are written to CSV under `data/coal_rates_*` and
`data/rccr_rates_*`.
