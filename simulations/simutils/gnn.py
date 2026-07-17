import numpy as np
import pandas as pd


def compute_gnn(
    ts,
    query_nodes,
    reference_sets,
):
    """
    Compute genealogical nearest neighbours (GNN).

    Parameters
    ----------
    ts : tskit.TreeSequence
        Tree sequence.

    query_nodes : array-like
        Nodes of focal/query individuals.

    reference_sets : list of array-like
        Reference node sets. The order defines the
        columns of the output.

    Returns
    -------
    numpy.ndarray
        GNN matrix with shape:
        (num_query_individuals, num_reference_sets)
    """

    return ts.genealogical_nearest_neighbours(
        focal=query_nodes,
        sample_sets=reference_sets,
    )


def build_reference_sets(
    population_nodes,
    populations,
):
    """
    Build ordered reference sets from population nodes.

    Parameters
    ----------
    population_nodes : dict
        Population -> node IDs.

    populations : list
        Ordered list of population names.

    Returns
    -------
    list
        Ordered list of node sets.
    """

    return [
        population_nodes[pop]
        for pop in populations
    ]


def subsample_population_nodes(
    population_nodes,
    n_samples,
    rng,
):
    """
    Randomly subsample nodes from each population.

    Parameters
    ----------
    population_nodes : dict
        Population -> node IDs.

    n_samples : int
        Number of nodes sampled per population.

    rng : numpy.random.Generator
        Random generator.

    Returns
    -------
    dict
        Population -> sampled nodes.
    """

    sampled = {}

    for pop, nodes in population_nodes.items():

        nodes = np.asarray(nodes)

        if len(nodes) < n_samples:
            raise ValueError(
                f"Population {pop} has only "
                f"{len(nodes)} nodes, cannot sample {n_samples}"
            )

        sampled[pop] = rng.choice(
            nodes,
            size=n_samples,
            replace=False,
        )

    return sampled


def bootstrap_gnn(
    ts,
    query_nodes,
    population_nodes,
    populations,
    n_bootstrap=100,
    n_samples=None,
    seed=None,
    decapitate_at=None,
):
    """
    Bootstrap GNN by resampling reference populations.

    Parameters
    ----------
    ts : tskit.TreeSequence
        Tree sequence.
    query_nodes : array-like
        Query nodes.
    population_nodes : dict
        Population -> node IDs.
    populations : list
        Populations used as reference panel.
    n_bootstrap : int
        Number of bootstrap replicates.
    n_samples : int, optional
        Number of individuals sampled per population.
        If None, uses the smallest population size.
    seed : int, optional
        Random seed.
    decapitate_at : float, optional
        Time (in generations) at which to truncate the tree sequence
        before computing GNN, restricting the statistic to genealogy
        more recent than this time. If None, uses the full ts.

    Returns
    -------
    numpy.ndarray
        Shape:
        (n_bootstrap, n_query, n_populations)
        Values are GNN proportions multiplied by ts.sequence_length,
        so that results from multiple chromosomes can be summed and
        then normalized by total accessible genome length.
    """
    rng = np.random.default_rng(seed)

    if decapitate_at is not None:
        ts = ts.decapitate(decapitate_at)

    # Determine balanced sample size
    if n_samples is None:
        n_samples = min(
            len(population_nodes[p])
            for p in populations
        )

    results = []

    for i in range(n_bootstrap):

        sampled_nodes = subsample_population_nodes(
            {
                p: population_nodes[p]
                for p in populations
            },
            n_samples,
            rng,
        )

        reference_sets = build_reference_sets(
            sampled_nodes,
            populations,
        )

        gnn = compute_gnn(
            ts,
            query_nodes,
            reference_sets,
        )

        results.append(gnn)

    return np.stack(results) * ts.sequence_length


def bootstrap_gnn_to_dataframe(gnn, query_nodes, populations, sequence_length=None):
    """
    Convert bootstrap_gnn output into a tidy pandas DataFrame.

    Parameters
    ----------
    gnn : numpy.ndarray
        Output of bootstrap_gnn, with shape
        (n_bootstrap, n_query, n_populations). Values are expected to
        be GNN proportions multiplied by ts.sequence_length (as
        returned by bootstrap_gnn).
    query_nodes : array-like
        Query nodes, in the same order used to compute gnn.
    populations : list
        Reference populations, in the same order used to compute gnn.
    sequence_length : float, optional
        Sequence length used to scale gnn (ts.sequence_length). If
        given, an additional "proportion" column is included with
        the raw values divided back down to 0-1 proportions.

    Returns
    -------
    pandas.DataFrame
        One row per (bootstrap replicate, query node, reference
        population), with columns: bootstrap, node,
        reference_population, raw, and (if sequence_length is given)
        proportion.
    """
    n_bootstrap, n_query, n_populations = gnn.shape

    bootstrap_idx, node_idx, pop_idx = np.meshgrid(
        np.arange(n_bootstrap),
        np.arange(n_query),
        np.arange(n_populations),
        indexing="ij",
    )

    df = pd.DataFrame(
        {
            "bootstrap": bootstrap_idx.ravel(),
            "node": np.asarray(query_nodes)[node_idx.ravel()],
            "reference_population": np.asarray(populations)[pop_idx.ravel()],
            "raw": gnn.ravel(),
        }
    )

    if sequence_length is not None:
        df["proportion"] = df["raw"] / sequence_length

    return df


def summarize_gnn(df, value_cols=("raw", "proportion"), sequence_length=None):
    """
    Average a bootstrap_gnn_to_dataframe output over bootstrap
    replicates, returning a wide table: one row per node, with
    per-population columns.

    Parameters
    ----------
    df : pandas.DataFrame
        Output of bootstrap_gnn_to_dataframe.
    value_cols : tuple of str
        Which value columns in df to summarize (must be present).
        If a single column is given (e.g. just "proportion"), the
        output columns are flat (one per population). If more than
        one is given, columns are grouped by population, then by
        value type.
    sequence_length : float, optional
        If given, adds a constant "sequence_length" column (the same
        value repeated for every node) -- useful for later combining
        results across chromosomes, which each contribute their own
        sequence_length when weighting/summing.

    Returns
    -------
    pandas.DataFrame
        Wide table indexed by node.
    """
    value_cols = [c for c in value_cols if c in df.columns]

    tables = {}
    for col in value_cols:
        tables[col] = (
            df.groupby(["node", "reference_population"])[col]
            .mean()
            .reset_index()
            .pivot(index="node", columns="reference_population", values=col)
        )

    if len(value_cols) == 1:
        summary = tables[value_cols[0]]
    else:
        summary = pd.concat(tables, axis=1)
        summary = summary.swaplevel(axis=1).sort_index(axis=1, level=0)

    if sequence_length is not None:
        summary["sequence_length"] = sequence_length

    return summary
