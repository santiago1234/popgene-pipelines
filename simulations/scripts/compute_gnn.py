#!/usr/bin/env python3
"""
CLI: compute bootstrap GNN on a tree sequence, generalized to work on
either real data (SINGER-inferred ARGs, with an accessibility mask
and a sample_map) or simulated data (msprime, no mask, populations
known directly from the demes model used to simulate).

Exactly one of --sample-map / --demes-model must be given -- that
choice determines both how population_nodes is derived and whether
an accessibility mask makes sense at all (real data only).

Example (real data)
--------------------
    python scripts/compute_gnn.py \\
        --tree-sequence data/chr22.1.tsz \\
        --accessible-mask data/chr22.inaccessible.p \\
        --sample-map data/sample_map.txt \\
        --populations NahuaWest Loja Tzotzil European \\
        --query-population NahuaWest \\
        --decapitate-at 310.3 \\
        --n-bootstrap 10 --seed 1 \\
        --output results/gnn/chr22.rep1.tsv

Example (simulated data)
-------------------------
    python scripts/compute_gnn.py \\
        --tree-sequence results/simulations/rate_0.sim_0.tsz \\
        --demes-model results/models/rate_0.yaml \\
        --populations NahuaWest Loja Tzotzil European \\
        --query-population NahuaWest \\
        --decapitate-at 310.3 \\
        --n-bootstrap 10 --seed 1 \\
        --output results/gnn/rate_0.sim_0.tsv
"""

import argparse

import pandas as pd

from simutils.io import load_tree_sequence
from simutils.samples import map_populations_to_individuals, individuals_to_nodes
from simutils.simulate import load_demes_graph, demography_from_graph, population_nodes_from_ts
from simutils.gnn import bootstrap_gnn, bootstrap_gnn_to_dataframe, summarize_gnn


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        "--tree-sequence", required=True,
        help="Path to the tree sequence (.tsz).",
    )
    parser.add_argument(
        "--accessible-mask", default=None,
        help="Path to the pickled inaccessible RateMap (real data only; "
             "omit for simulated data).",
    )

    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--sample-map", default=None,
        help="Path to sample_map.txt -- real data, maps individuals to "
             "populations via ts individual metadata 'name'.",
    )
    source.add_argument(
        "--demes-model", default=None,
        help="Path to the demes yaml used to simulate this tree sequence "
             "-- simulated data, maps populations directly via the "
             "demography (no sample_map needed).",
    )

    parser.add_argument(
        "--populations", required=True, nargs="+",
        help="Reference panel population names (gnn.panel).",
    )
    parser.add_argument(
        "--query-population", required=True,
        help="Query population name (gnn.query_population).",
    )
    parser.add_argument(
        "--decapitate-at", type=float, default=None,
        help="Time depth, in generations, to truncate the tree sequence "
             "before computing GNN. Omit to use the full ts.",
    )
    parser.add_argument("--n-bootstrap", type=int, default=100)
    parser.add_argument("--seed", type=int, default=None)
    parser.add_argument(
        "--output", required=True,
        help="Path to write the summarized GNN table (tsv).",
    )

    return parser.parse_args()


def get_population_nodes(ts, args):
    """
    Real data: map populations -> individuals -> nodes via sample_map
    and ts individual metadata (simutils.samples).

    Simulated data: map populations -> nodes directly via the
    demography used to simulate ts (simutils.simulate).
    """
    if args.sample_map is not None:
        sample_map = pd.read_csv(args.sample_map, sep=r"\s+")
        population_individuals = map_populations_to_individuals(ts, sample_map)
        return {
            pop: individuals_to_nodes(ts, individuals)
            for pop, individuals in population_individuals.items()
        }

    graph = load_demes_graph(args.demes_model)
    demography = demography_from_graph(graph)
    return population_nodes_from_ts(ts, demography, args.populations)


def main():
    args = parse_args()

    ts = load_tree_sequence(args.tree_sequence, inaccessible_mask=args.accessible_mask)

    population_nodes = get_population_nodes(ts, args)
    query_nodes = population_nodes[args.query_population]

    gnn = bootstrap_gnn(
        ts,
        query_nodes,
        population_nodes,
        args.populations,
        n_bootstrap=args.n_bootstrap,
        seed=args.seed,
        decapitate_at=args.decapitate_at,
    )

    df = bootstrap_gnn_to_dataframe(
        gnn, query_nodes, args.populations, sequence_length=ts.sequence_length
    )
    summary = summarize_gnn(
        df, value_cols=("proportion",), sequence_length=ts.sequence_length
    )

    summary.to_csv(args.output, sep="\t")
    print(f"Wrote {args.output}\n{summary}")


if __name__ == "__main__":
    main()
