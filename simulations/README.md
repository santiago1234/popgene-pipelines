# Migration rate posterior predictive check

## Goal

Simulate under an inferred demographic model while varying the rate of
a specific migration event, and ask which rate value is most compatible
with the observed data — a posterior predictive check. The model and
the migration edge are configurable (see `config.yaml`); the current
example uses `Best_Hosler.yaml` and the Loja → NahuaWest migration
event (~1200-500 years ago), but the pipeline is meant to be reused
with other demographic models and other migration edges.

## Data

ARGs inferred with SINGER (`chr{chrn}.{rep}.tsz`), over a configurable
reference panel (query population + panel populations, see
`config.yaml`).

## Statistics

- **GNN** (genealogical nearest neighbours): trees are decapitated at a
  configurable time depth (currently ~9000 years, chosen to be recent
  enough post-dating the divergence of American lineages) to evaluate
  the statistic on recent genealogy only.
- **RCCR** (relative cross-coalescence rate): between a configurable
  pair of populations.

## Simulation

Under the demographic model, the rate of the target migration edge is
varied on a linear grid (`min`/`max`/`n_points`, configurable), and
`msprime` simulates ancestry matching the real sample sizes. The same
statistics (GNN, RCCR) are computed on the simulations and compared
against the observed data to evaluate which rate is consistent with it.
