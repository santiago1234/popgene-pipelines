# Fitted demographic models

Final demographic models inferred with [`moments.LD`](../moments-ld/), in
[`demes`](https://popsim-consortium.github.io/demes-spec-docs/) YAML format.
These are the exact parameter files behind the paper's demographic results
and are consumed downstream by [`simulations/`](../simulations/) (msprime
validation and GNN posterior predictive checks) and by
[`moments-sfs/`](../moments-sfs/).

Also distributed as Supplementary Data with the paper (Data S3-S5), alongside
the parameter tables (Supplementary Tables S1-S3) that report point estimates
and bootstrap confidence intervals for each.

| File | Model | Corresponds to |
|---|---|---|
| `mexico_base.yaml` | SM1, baseline | Three-lineage Mexico model (Tarahumara/Rarámuri, Mixe, Tzotzil) with post-divergence migration -- Table S1 |
| `caribbean.yaml` | SM2, Caribbean contact | Extends SM1 with Maya and Wayuu lineages -- Table S2 |
| `pacific.yaml` | SM3, Pacific contact | Extends SM1 with NahuaWest and Loja lineages -- Table S3 |

Numeric parameters (`epochs`, `migrations`, `pulses`, etc.) are the raw
optimizer output; do not hand-edit them. `description` fields are
free text describing what each population represents and are safe to edit
without affecting reproducibility.
