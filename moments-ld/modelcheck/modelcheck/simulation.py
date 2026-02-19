"""
neutral_simulation

Run a neutral msprime simulation (ancestry + mutations) from a YAML config and
write the resulting tskit TreeSequence to disk (.trees).

The simulation is defined by:
  - A Demes demographic model (YAML) converted to msprime.Demography
  - A recombination map file with columns:
      * pos : base-pair position (bp)
      * cM  : cumulative genetic position (centiMorgans)
    which is converted to per-interval recombination rates for msprime.RateMap
  - A sample specification mapping Population -> N diploid individuals (ploidy=2)

Expected YAML keys (root level)
------------------------------
mutation_rate: float
sequence_length: int
recombination_map_path: str
demes_graph_path: str
samples: {Population: N, ...}

Usage
-----
python neutral_simulation.py sim_params.yaml out_chr10.trees
"""

from importlib import resources

import argparse
import yaml
import numpy as np
import pandas as pd
import msprime
import demes
import tskit
import demesdraw


MODEL_REGISTRY: dict[str, str] = {
    "PL": "PL_top1.yaml",  # pacific model with late migration between west mexico and south america
}


def load_mdl(model_id: str) -> demes.Graph:
    """
    Load a packaged Demes model by ID from modelcheck/data/.

    Example:
        g = load_mdl("three_pop")
    """
    key = model_id.strip()
    if key not in MODEL_REGISTRY:
        suggestions = get_close_matches(key, MODEL_REGISTRY.keys(), n=5, cutoff=0.4)
        hint = f" Did you mean: {', '.join(suggestions)}?" if suggestions else ""
        raise ValueError(f"Unknown model_id: {model_id!r}.{hint} Available: {list_mdls()}")

    filename = MODEL_REGISTRY[key]
    data_path = resources.files("modelcheck") / "data" / filename

    # demes.load works great with a real path; as_file makes this wheel-safe
    with resources.as_file(data_path) as p:
        return demes.load(str(p))


def load_sim_params(opts_file):
    """Load simulation parameters from a YAML file."""
    with open(opts_file, "r") as f:
        return yaml.safe_load(f)


def _load_sim_options():
    data = resources.files("modelcheck") / "data" / "sim_options.yaml"
    return load_sim_params(data)


def make_rate_map(sim_params):
    """
    Build an msprime.RateMap from a genetic map file with columns:
      - pos (bp)
      - cM  (cumulative centiMorgans)

    sim_params must contain:
      - recombination_map_path
      - sequence_length
    """
    gmap_path = sim_params["recombination_map_path"]
    sequence_length = sim_params["sequence_length"]

    df = pd.read_csv(gmap_path, sep="\t").sort_values("pos").drop_duplicates("pos")
    pos = df["pos"].to_numpy(np.int64)
    cM  = df["cM"].to_numpy(float)

    # make sure it spans [0, sequence_length]
    if pos[0] != 0:
        pos = np.insert(pos, 0, 0)
        cM  = np.insert(cM, 0, 0.0)
    if pos[-1] < sequence_length:
        pos = np.append(pos, sequence_length)
        cM  = np.append(cM, cM[-1])
    elif pos[-1] > sequence_length:
        keep = pos <= sequence_length
        pos, cM = pos[keep], cM[keep]
        if pos[-1] != sequence_length:
            pos = np.append(pos, sequence_length)
            cM  = np.append(cM, cM[-1])

    # cM (cumulative) -> per-interval rates (per bp per generation)
    dpos = np.diff(pos).astype(float)
    dcM  = np.diff(cM)
    valid = dpos > 0

    pos_edges = np.concatenate(([pos[0]], pos[1:][valid]))
    cM_edges  = np.concatenate(([cM[0]],  cM[1:][valid]))

    dpos = np.diff(pos_edges).astype(float)
    dcM  = np.diff(cM_edges)
    rates = (dcM / 100.0) / dpos

    return msprime.RateMap(position=pos_edges.tolist(), rate=rates.tolist())


def make_demography(sim_params):
    """
    Build msprime.Demography from a Demes YAML graph path stored in sim_params.
    """
    if sim_params["demes_mdl"]:
        graph = load_mdl(sim_params["demes_mdl"])
    else:
        graph = demes.load(sim_params["demes_graph_path"])
    return msprime.Demography.from_demes(graph)


def make_samples(sim_params):
    """
    Create msprime.SampleSet list from sim_params['samples'] mapping pop -> N, with human ploidy=2.
    """
    return [
        msprime.SampleSet(n, population=pop, ploidy=2)
        for pop, n in sim_params["samples"].items()
    ]


def run_simulation(sim_params):
    """
    Run msprime simulation (ancestry + mutations) using the helper builders above.
    Returns a mutated tree sequence.
    """
    demography = make_demography(sim_params)
    rate_map   = make_rate_map(sim_params)
    samples    = make_samples(sim_params)

    evolution_model = [
        msprime.DiscreteTimeWrightFisher(duration=20),
        msprime.StandardCoalescent(),
    ]

    ts_anc = msprime.sim_ancestry(
        samples=samples,
        demography=demography,
        sequence_length=sim_params["sequence_length"],
        recombination_rate=rate_map,
        model=evolution_model,
    )

    ts = msprime.sim_mutations(
        ts_anc,
        rate=sim_params["mutation_rate"],
    )

    return ts


def save_tree_sequence(ts, out_path):
    """
    Save a tree sequence to disk (tskit native .trees format).
    """
    ts.dump(out_path)


def neutral_simulation():
    parser = argparse.ArgumentParser(
        description="Run an msprime simulation from a YAML config and save the tree sequence."
    )
    parser.add_argument("sim_yaml", help="Path to YAML file with simulation parameters.")
    parser.add_argument("out_trees", help="Output path for the simulated tree sequence (.trees).")
    args = parser.parse_args()

    sim_params = load_sim_params(args.sim_yaml)
    ts = run_simulation(sim_params)
    save_tree_sequence(ts, args.out_trees)

    print(f"Saved tree sequence to: {args.out_trees}")
    print(f"num_samples={ts.num_samples} num_trees={ts.num_trees} num_sites={ts.num_sites}")
