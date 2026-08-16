"""
Simulate toy per-chromosome VCFs for developing the projection ADMIXTURE
pipeline.

Demographic model: m6-All-admixture.yml (santiago1234/mxb-genomes), a demes model
with four reference/ancestral populations (YRI, IBS, CHB, MXB) and four admixed
Latin American populations (MXL, CLM, PEL, PUR) formed by pulses/continuous
migration from the reference populations.

This is used to build:
  - the PANEL (reference): individuals from YRI, IBS, CHB, MXB, with known
    population labels -> used to fit the ancestral allele-frequency (P) matrix.
  - the TARGET (query): individuals from MXL, CLM, PEL, PUR, unlabeled -> used
    to test projection (ADMIXTURE's .P.in mechanism) against a known truth.

Output is split by chromosome (simulated_chr1.vcf.gz, simulated_chr2.vcf.gz, ...)
-- each chromosome is its own independent coalescent simulation (same samples,
different seed), matching how real data arrives (one VCF per chromosome) and
exercising the pipeline's per-chromosome preprocessing + `bcftools concat` step.

Run (needs msprime + demes + pandas, all present in the `moments-ld` conda env):

    conda run -n moments-ld python simulate_test_data.py --outdir .
"""
import argparse
import subprocess
from pathlib import Path

import demes
import msprime
import pandas as pd

PANEL_POPS = ["YRI", "IBS", "CHB", "MXB"]
TARGET_POPS = ["MXL", "CLM", "PEL", "PUR"]

N_PANEL_PER_POP = 25   # diploid individuals per reference population
N_TARGET_PER_POP = 15  # diploid individuals per admixed population
N_CHROMS = 2            # independent "chromosomes" (separate coalescent sims)

SEQ_LENGTH = 20_000_000  # per chromosome
RECOMB_RATE = 1e-8
MUT_RATE = 1.5e-8


def build_demography(model_yaml: Path) -> tuple[msprime.Demography, demes.Graph]:
    graph = demes.load(model_yaml)
    return msprime.Demography.from_demes(graph), graph


def sample_counts() -> dict:
    samples = {pop: N_PANEL_PER_POP for pop in PANEL_POPS}
    samples.update({pop: N_TARGET_PER_POP for pop in TARGET_POPS})
    return samples


def simulate_chromosome(demography: msprime.Demography, seed: int) -> "tskit.TreeSequence":
    ts = msprime.sim_ancestry(
        samples=sample_counts(),
        demography=demography,
        sequence_length=SEQ_LENGTH,
        recombination_rate=RECOMB_RATE,
        random_seed=seed,
    )
    return msprime.sim_mutations(ts, rate=MUT_RATE, random_seed=seed)


def sample_metadata(ts: "tskit.TreeSequence") -> pd.DataFrame:
    """
    Individual -> population/group assignment is deterministic given
    `sample_counts()` (population insertion order + counts), independent of
    the random seed, so it is identical across chromosomes: build it once
    from any chromosome's tree sequence and reuse everywhere.
    """
    rows = []
    for ind in ts.individuals():
        (node,) = ind.nodes[:1]
        pop_id = ts.node(node).population
        pop_name = ts.population(pop_id).metadata["name"]
        group = "panel" if pop_name in PANEL_POPS else "target"
        rows.append(
            {
                "sample_id": f"{pop_name}_{ind.id}",
                "population": pop_name,
                "group": group,
            }
        )
    return pd.DataFrame(rows)


def write_vcf(ts: "tskit.TreeSequence", sample_ids: list, contig_id: str, outpath: Path) -> None:
    raw_vcf = outpath.with_suffix("")
    with open(raw_vcf, "w") as f:
        ts.write_vcf(f, individual_names=sample_ids, contig_id=contig_id)

    subprocess.run(["bcftools", "view", "-Oz", "-o", str(outpath), str(raw_vcf)], check=True)
    raw_vcf.unlink()
    subprocess.run(["bcftools", "index", "-t", "-f", str(outpath)], check=True)


def truth_admixture_proportions(graph: demes.Graph, outpath: Path) -> None:
    """
    Nominal founding admixture proportions for each admixed deme, taken directly
    from the demes model (the `ancestors`/`proportions` fields at formation time).

    Caveat: some admixed demes receive additional migration pulses / continuous
    migration *after* formation (see the model's `migrations`/`pulses` sections),
    so realized present-day ancestry can differ somewhat from these founding
    proportions. Treat this as an approximate, not exact, truth for sanity
    checking ADMIXTURE projection results.
    """
    rows = []
    for deme in graph.demes:
        if deme.name in TARGET_POPS:
            for anc, prop in zip(deme.ancestors, deme.proportions):
                rows.append(
                    {"admixed_population": deme.name, "source_population": anc, "founding_proportion": prop}
                )
    pd.DataFrame(rows).to_csv(outpath, sep="\t", index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", default=Path(__file__).parent / "m6-All-admixture.yml", type=Path)
    ap.add_argument("--outdir", default=Path(__file__).parent, type=Path)
    ap.add_argument("--n-chroms", default=N_CHROMS, type=int)
    ap.add_argument("--seed", default=42, type=int)
    args = ap.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)

    demography, graph = build_demography(args.model)

    meta = None
    total_sites = 0
    for chrom in range(1, args.n_chroms + 1):
        ts = simulate_chromosome(demography, seed=args.seed + chrom)
        if meta is None:
            meta = sample_metadata(ts)
            meta.to_csv(args.outdir / "sample_metadata.tsv", sep="\t", index=False)
        write_vcf(ts, meta["sample_id"].tolist(), str(chrom), args.outdir / f"simulated_chr{chrom}.vcf.gz")
        total_sites += ts.num_sites
        print(f"[ok] chr{chrom}: {ts.num_samples} haploid samples, {ts.num_sites} sites")

    truth_admixture_proportions(graph, args.outdir / "truth_admixture_proportions.tsv")
    print(f"[ok] {len(meta)} individuals, {total_sites} sites total across {args.n_chroms} chromosomes, "
          f"written to {args.outdir}")


if __name__ == "__main__":
    main()
