"""
Simulate a toy chr22 for testing the gnomix local-ancestry pipeline.

Demographic model: m2-Mexico-admixture.yml (santiago1234/mxb-genomes), a demes
model with four reference populations (YRI, IBS, CHB, MXB) and one admixed
population (MXL) formed ~16 generations ago from MXB + IBS, with later pulses
from YRI/CHB and continuous migration from MXB/IBS.

Outputs (all in --outdir), in the formats the pipeline's config expects:
  - simulated_chr22.vcf.gz (+ .tbi): phased VCF with references + query,
    CHROM = "chr22"
  - plink.chr22.map: genetic map in PLINK format (chr, id, cM, bp) -- the
    pipeline's `format_genetic_map` rule converts it to gnomix's format
  - reference-panel.txt: gnomix sample map ("#Sample<TAB>Panel" header)
  - query_samples.txt: one MXL sample id per line
  - truth_local_ancestry.tsv: true ancestry tracts for every MXL haplotype
    (sample, haplotype, spos, epos, ancestry), taken from a census at the
    time MXL is founded, so tracts are labelled by the source population
    (MXB, IBS, YRI, CHB) the lineage was in at that time.

Run (needs msprime + demes + pandas + bcftools, all in the `local-ancestry`
conda env):

    conda run -n local-ancestry python simulate_test_data.py --outdir .
"""
import argparse
import subprocess
from pathlib import Path

import demes
import msprime
import numpy as np
import pandas as pd

REF_POPS = ["IBS", "CHB", "YRI", "MXB"]
QUERY_POP = "MXL"
N_PER_POP = 30  # diploid individuals per population (references and query)

CHROM = "chr22"
SEQ_LENGTH = 50_818_468  # GRCh38 chr22
RECOMB_RATE = 1e-8       # uniform; 1 cM/Mb
MUT_RATE = 1.25e-8
MAP_STEP = 10_000        # bp between genetic-map markers


def build_demography(model_yaml: Path) -> tuple[msprime.Demography, float]:
    """
    Returns the msprime demography plus a census time (generations) placed
    just before MXL is founded, used to label the true local ancestry.
    """
    graph = demes.load(model_yaml)
    demography = msprime.Demography.from_demes(graph)
    mxl_start_gens = graph[QUERY_POP].start_time / graph.generation_time
    census_time = mxl_start_gens + 0.5
    demography.add_census(time=census_time)
    demography.sort_events()
    return demography, census_time


def simulate(demography: msprime.Demography, length: int, seed: int) -> "tskit.TreeSequence":
    samples = {pop: N_PER_POP for pop in REF_POPS + [QUERY_POP]}
    ts = msprime.sim_ancestry(
        samples=samples,
        demography=demography,
        sequence_length=length,
        recombination_rate=RECOMB_RATE,
        random_seed=seed,
    )
    # biallelic SNPs only, so the VCF looks like real (filtered) data
    biallelic = msprime.MatrixMutationModel(
        alleles=["A", "T"], root_distribution=[1, 0], transition_matrix=[[0, 1], [1, 0]]
    )
    return msprime.sim_mutations(ts, rate=MUT_RATE, model=biallelic, random_seed=seed)


def sample_metadata(ts: "tskit.TreeSequence") -> pd.DataFrame:
    rows = []
    for ind in ts.individuals():
        pop_name = ts.population(ts.node(ind.nodes[0]).population).metadata["name"]
        rows.append({"sample_id": f"{pop_name}_{ind.id}", "population": pop_name,
                     "nodes": tuple(ind.nodes)})
    return pd.DataFrame(rows)


def write_vcf(ts: "tskit.TreeSequence", sample_ids: list, outpath: Path) -> None:
    raw_vcf = outpath.with_suffix("")
    with open(raw_vcf, "w") as f:
        # tskit positions are 0-based; shift by one so no variant sits at POS=0
        ts.write_vcf(f, individual_names=sample_ids, contig_id=CHROM,
                     position_transform=lambda x: np.round(x).astype(int) + 1)
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(outpath), str(raw_vcf)], check=True)
    raw_vcf.unlink()
    subprocess.run(["bcftools", "index", "-t", "-f", str(outpath)], check=True)


def write_genetic_map(length: int, outpath: Path) -> None:
    pos = np.arange(1, length + 1, MAP_STEP)
    cm = (pos - 1) * RECOMB_RATE * 100
    pd.DataFrame({"chr": CHROM, "id": ".", "cM": cm, "bp": pos}).to_csv(
        outpath, sep=" ", header=False, index=False, float_format="%.6f"
    )


def truth_local_ancestry(ts: "tskit.TreeSequence", meta: pd.DataFrame) -> pd.DataFrame:
    query = meta[meta.population == QUERY_POP]
    node_to_hap = {node: (sid, h) for sid, nodes in zip(query.sample_id, query.nodes)
                   for h, node in enumerate(nodes)}
    census_nodes = np.where(ts.nodes_flags & msprime.NODE_IS_CEN_EVENT)[0]
    edges = ts.tables.link_ancestors(samples=list(node_to_hap), ancestors=census_nodes)

    pop_names = {p.id: p.metadata["name"] for p in ts.populations()}
    df = pd.DataFrame({
        "node": edges.child,
        "spos": edges.left.astype(int) + 1,
        "epos": edges.right.astype(int),
        "ancestry": [pop_names[ts.node(p).population] for p in edges.parent],
    })
    df["sample"] = [node_to_hap[n][0] for n in df.node]
    df["haplotype"] = [node_to_hap[n][1] for n in df.node]
    df = df.sort_values(["sample", "haplotype", "spos"])

    # merge adjacent edges that share the same ancestry into single tracts
    new_tract = (
        (df.ancestry != df.ancestry.shift())
        | (df["sample"] != df["sample"].shift())
        | (df.haplotype != df.haplotype.shift())
    ).cumsum()
    return (
        df.groupby(new_tract)
        .agg(sample=("sample", "first"), haplotype=("haplotype", "first"),
             spos=("spos", "min"), epos=("epos", "max"), ancestry=("ancestry", "first"))
        .reset_index(drop=True)
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", default=Path(__file__).parent / "m2-Mexico-admixture.yml", type=Path)
    ap.add_argument("--outdir", default=Path(__file__).parent, type=Path)
    ap.add_argument("--length", default=SEQ_LENGTH, type=int, help="bp to simulate")
    ap.add_argument("--seed", default=94305, type=int)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    demography, census_time = build_demography(args.model)
    ts = simulate(demography, args.length, args.seed)
    meta = sample_metadata(ts)

    write_vcf(ts, meta.sample_id.tolist(), args.outdir / f"simulated_{CHROM}.vcf.gz")
    write_genetic_map(args.length, args.outdir / f"plink.{CHROM}.map")

    refs = meta[meta.population.isin(REF_POPS)]
    with open(args.outdir / "reference-panel.txt", "w") as f:
        f.write("#Sample\tPanel\n")
        refs[["sample_id", "population"]].to_csv(f, sep="\t", header=False, index=False)
    meta.loc[meta.population == QUERY_POP, "sample_id"].to_csv(
        args.outdir / "query_samples.txt", header=False, index=False
    )

    truth = truth_local_ancestry(ts, meta)
    truth.to_csv(args.outdir / "truth_local_ancestry.tsv", sep="\t", index=False)

    bp = truth.assign(len=truth.epos - truth.spos + 1).groupby("ancestry")["len"].sum()
    print(f"[ok] {CHROM}: {ts.num_individuals} individuals, {ts.num_sites} sites, "
          f"census at {census_time:.2f} gens")
    print("[ok] true MXL ancestry proportions:", (bp / bp.sum()).round(3).to_dict())


if __name__ == "__main__":
    main()
